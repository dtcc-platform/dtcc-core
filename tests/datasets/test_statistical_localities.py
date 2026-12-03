import json
from itertools import product
from typing import get_args
from unittest.mock import Mock

import geopandas as gpd
import pytest
import requests
from pyogrio import read_info
from shapely.geometry import MultiPolygon, Polygon, box, mapping, shape

import dtcc_core as dtcc
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.datasets.statistical_localities import StatisticalLocalitiesArgs
from dtcc_core.io.data import statistical_localities as source
from dtcc_core.model import Object

BOUNDS = (318000, 6397000, 318100, 6397100)
WHOLE = MultiPolygon(
    [
        box(317900, 6396900, 318200, 6397200, ccw=False),
        Polygon(
            [
                (319000, 6397000),
                (319300, 6397000),
                (319300, 6397300),
                (319000, 6397300),
            ],
            holes=[list(box(319100, 6397100, 319200, 6397200).exterior.coords)],
        ),
    ]
)
ENVELOPE_ONLY = MultiPolygon(
    [box(317700, 6397000, 317900, 6397100), box(318200, 6397000, 318300, 6397100)]
)


def _feature(geometry=WHOLE, code="1480TC108", **properties):
    return {
        "type": "Feature",
        "geometry": mapping(geometry),
        "properties": {
            "kod": code,
            "officielltnamn": "Göteborg",
            "befolkning": 684932,
            "referensperiod_fran": "2025-12-30T23:00:00Z",
            "landareal_varde": 21476.75,
            "landareal_enhet": "hektar",
            **properties,
        },
    }


def _page(features, *, total=None, **extra):
    return {
        "type": "FeatureCollection",
        "crs": {
            "type": "name",
            "properties": {"name": "urn:ogc:def:crs:EPSG::3006"},
        }
        if features
        else None,
        "features": features,
        "numberMatched": len(features) if total is None else total,
        "numberReturned": len(features),
        **extra,
    }


def _wfs(monkeypatch, *pages):
    get = Mock(side_effect=[Mock(**{"json.return_value": page}) for page in pages])
    monkeypatch.setattr(source.requests, "get", get)
    return get


def _polygon(child):
    return MultiPolygon(
        [part.to_polygon(simplify=0.0) for part in child.get_geometry("lod0").surfaces]
    )


def test_catalog_edition_choices_match_source():
    dataset = dtcc.datasets.statistical_localities
    assert dtcc.datasets.get_dataset("statistical_localities") is dataset
    assert (
        get_args(StatisticalLocalitiesArgs.model_fields["year"].annotation)
        == source.LOCALITY_YEARS
    )
    assert dataset.show_options()["properties"]["year"]["default"] == 2025


def test_intersection_retains_the_whole_locality_and_context(monkeypatch):
    get = _wfs(monkeypatch, _page([_feature(), _feature(ENVELOPE_ONLY, "other")]))
    result = dtcc.datasets.statistical_localities(bounds=BOUNDS)

    [child] = result.get_children(Object)
    assert child.id == "1480TC108"
    assert child.attributes == {
        "code": "1480TC108",
        "name": "Göteborg",
        "population": 684932,
        "year": 2025,
        "land_area_ha": 21476.75,
    }
    assert _polygon(child).equals(WHOLE)
    assert not box(*BOUNDS).covers(_polygon(child))
    context = result.dataset_context
    assert context.identity.name == "statistical_localities"
    assert context.metadata.crs == ["EPSG:3006"]
    assert "CC0" in context.metadata.license
    assert context.provenance.sources[0]["layer_pattern"] == "stat:Tatorter_{year}"
    assert context.request.bounds == list(BOUNDS)
    assert context.request.parameters["year"] == 2025
    assert context.presentation.limitations
    get.assert_called_once()
    params = get.call_args.kwargs["params"]
    assert params["bbox"] == "318000.0,6397000.0,318100.0,6397100.0,EPSG:3006"
    assert params["typeNames"] == "stat:Tatorter_2025"


def test_historical_edition_pages_and_nullable_land_area(monkeypatch):
    record = _feature(referensperiod_fran="1980-12-30T23:00:00Z", landareal_varde=None)
    other = _feature(code="other", referensperiod_fran="1980-12-30T23:00:00Z")
    get = _wfs(monkeypatch, _page([record], total=2), _page([other], total=2))
    localities = dtcc.datasets.statistical_localities(bounds=BOUNDS, year=1980)
    assert [call.kwargs["params"]["startIndex"] for call in get.call_args_list] == [
        0,
        1,
    ]
    assert all(
        call.kwargs["params"]["typeNames"] == "stat:Tatorter_1980"
        for call in get.call_args_list
    )
    first, second = localities.get_children(Object)
    assert first.attributes["land_area_ha"] is None
    assert second.attributes["land_area_ha"] == 21476.75
    assert first.attributes["year"] == second.attributes["year"] == 1980


@pytest.mark.parametrize("features", [[], [_feature(ENVELOPE_ONLY)]])
def test_empty_selection_has_context(monkeypatch, features):
    _wfs(monkeypatch, _page(features))
    result = dtcc.datasets.statistical_localities(bounds=BOUNDS)
    assert result.get_children(Object) == []
    assert result.transform.srs == "EPSG:3006"
    assert result.dataset_context.request.bounds == list(BOUNDS)


@pytest.mark.parametrize(
    ("pages", "message"),
    [
        ([_page([], total=1)], "reported 1 localities but returned 0"),
        (
            [_page([_feature()], total=2), _page([_feature(code="other")])],
            "count changed",
        ),
        (
            [_page([_feature()], total=2), _page([_feature()], total=2)],
            "more than once",
        ),
        ([_page([_feature()], crs=None)], "must use EPSG:3006"),
        (
            [_page([_feature(referensperiod_fran="2023-12-30T23:00:00Z")])],
            "invalid locality attributes",
        ),
    ],
)
def test_rejects_malformed_or_partial_wfs_results(monkeypatch, pages, message):
    _wfs(monkeypatch, *pages)
    with pytest.raises(DatasetUpstreamError, match=message) as error:
        dtcc.datasets.statistical_localities(bounds=BOUNDS)
    assert error.value.failure_class == "invalid_payload"


def test_provider_error_does_not_appear_as_an_empty_selection(monkeypatch):
    get = Mock(side_effect=requests.Timeout("timeout fixture"))
    monkeypatch.setattr(source.requests, "get", get)
    with pytest.raises(DatasetUpstreamError) as error:
        dtcc.datasets.statistical_localities(bounds=BOUNDS, strict_live=True)
    assert error.value.is_transient


@pytest.mark.parametrize("fmt", ["pb", "gpkg", "geojson"])
def test_dataset_export_retains_attributes_and_parts(monkeypatch, tmp_path, fmt):
    _wfs(monkeypatch, _page([_feature()]))
    dataset = dtcc.datasets.statistical_localities
    result = dataset.export(tmp_path / f"localities.{fmt}", bounds=BOUNDS, format=fmt)
    assert result.manifest["parameters"]["year"] == 2025
    if fmt == "pb":
        root = Object()
        root.from_proto(result.path.read_bytes())
        [child] = root.get_children(Object)
        assert child.attributes["population"] == 684932
        assert _polygon(child).equals(WHOLE)
    else:
        frame = gpd.read_file(result.path)
        assert frame.population.tolist() == [684932]
        assert frame.code.tolist() == ["1480TC108"]
        assert frame.land_area_ha.tolist() == [21476.75]
        if fmt == "gpkg":
            assert frame.crs.to_epsg() == 3006
            assert frame.geometry.iloc[0].equals(WHOLE)
        else:
            payload = json.loads(result.path.read_bytes())
            assert "crs" not in payload
            polygon = shape(payload["features"][0]["geometry"])
            assert len(polygon.geoms) == 2
            assert all(part.exterior.is_ccw for part in polygon.geoms)
            assert frame.to_crs(3006).geometry.iloc[0].hausdorff_distance(WHOLE) < 0.02


@pytest.mark.parametrize(
    "features", [[], [_feature(landareal_varde=None)], [_feature(landareal_varde=42)]]
)
def test_geopackage_keeps_numeric_schema_for_empty_or_nullable_selections(
    monkeypatch, tmp_path, features
):
    _wfs(monkeypatch, _page(features))
    target = tmp_path / "localities.gpkg"
    dtcc.datasets.statistical_localities.export(target, bounds=BOUNDS)

    info = read_info(target)
    types = dict(zip(info["fields"], info["dtypes"], strict=True))
    assert types["population"] == types["year"] == "int64"
    assert types["land_area_ha"] == "float64"
    assert info["geometry_type"] == "MultiPolygon"


def test_plot_distinguishes_selection_from_whole_localities(monkeypatch):
    _wfs(monkeypatch, _page([_feature()]))
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    dataset = dtcc.datasets.statistical_localities
    ax = dataset.plot(dataset(bounds=BOUNDS), label_count=1, show=False)
    try:
        assert "2025" in ax.get_title()
        assert [text.get_text() for text in ax.texts] == ["1"]
        assert [text.get_text() for text in ax.get_legend().get_texts()] == [
            "1. Göteborg · 684,932"
        ]
        [polygons] = ax.collections
        [first_part, second_part] = polygons.get_facecolors()
        assert tuple(first_part) == tuple(second_part)
        [selection] = ax.lines
        xmin, ymin, xmax, ymax = BOUNDS
        assert list(selection.get_xdata()) == [xmin, xmax, xmax, xmin, xmin]
        assert list(selection.get_ydata()) == [ymin, ymin, ymax, ymax, ymin]
        assert selection.get_linestyle() == "--"
        [selection_legend] = ax.artists
        assert [text.get_text() for text in selection_legend.get_texts()] == [
            "Area used to select localities"
        ]
    finally:
        plt.close(ax.figure)


def test_plot_empty_selection_still_shows_requested_bounds(monkeypatch):
    _wfs(monkeypatch, _page([]))
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    dataset = dtcc.datasets.statistical_localities
    ax = dataset.plot(dataset(bounds=BOUNDS), show=False)
    try:
        assert [text.get_text() for text in ax.texts] == [
            "No statistical localities in this area"
        ]
        assert len(ax.lines) == 1
        [selection_legend] = ax.artists
        assert [text.get_text() for text in selection_legend.get_texts()] == [
            "Area used to select localities"
        ]
    finally:
        plt.close(ax.figure)


def test_plot_can_list_all_sixteen_localities_in_distinct_colors(monkeypatch):
    features = [
        _feature(
            box(x, y, x + 100, y + 100),
            code=f"locality-{i}",
            officielltnamn=f"Locality {i}",
            befolkning=1000 + i,
        )
        for i, (x, y) in enumerate(
            product(range(318000, 318400, 100), range(6397000, 6397400, 100))
        )
    ]
    _wfs(monkeypatch, _page(features))
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    dataset = dtcc.datasets.statistical_localities
    bounds = (318000, 6397000, 318400, 6397400)
    ax = dataset.plot(dataset(bounds=bounds), label_count=None, show=False)
    try:
        legend = ax.get_legend()
        assert [text.get_text() for text in legend.get_texts()] == [
            f"{rank}. Locality {i} · {1000 + i:,}"
            for rank, i in enumerate(reversed(range(16)), start=1)
        ]
        [polygons] = ax.collections
        assert len({tuple(color) for color in polygons.get_facecolors()}) == 16
        assert [tuple(patch.get_facecolor()) for patch in legend.get_patches()] == [
            tuple(color) for color in polygons.get_facecolors()
        ]
        assert [text.get_text() for text in ax.texts] == [str(i) for i in range(1, 17)]
    finally:
        plt.close(ax.figure)
