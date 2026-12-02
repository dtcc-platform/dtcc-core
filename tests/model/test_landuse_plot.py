from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import Polygon, box, shape

from dtcc_core import io
from dtcc_core.io.data import urban_atlas
from dtcc_core.model import Landuse, LanduseClasses
from dtcc_core.model.geometry import MultiSurface, Surface
from dtcc_core.model.object.landuse import (
    LANDUSE_CLASS_COLORS,
    URBAN_ATLAS_CLASS_COLORS,
    URBAN_ATLAS_SHORT_NAMES,
)


@pytest.fixture
def plt():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    yield plt
    plt.close("all")


def _urban_atlas():
    rows = [
        ("14100", "Green urban areas", box(0, 0, 60, 100)),
        ("11100", "Continuous urban fabric (S.L. : > 80%)", box(60, 0, 100, 90)),
        ("12220", "Other roads and associated land", box(60, 90, 100, 100)),
    ]
    gdf = gpd.GeoDataFrame(
        [
            {"ua_code": c, "ua_class": n, "fua_name": "Göteborg", "geometry": g}
            for c, n, g in rows
        ],
        crs="EPSG:3006",
    )
    landuse = urban_atlas.landuse_from_urban_atlas(gdf)
    landuse.attributes["requested_bounds"] = [0.0, 0.0, 100.0, 100.0]
    return landuse


def _texts(ax):
    return [text.get_text() for text in ax.texts]


def test_every_urban_atlas_class_has_a_distinct_color_and_short_name():
    assert set(URBAN_ATLAS_CLASS_COLORS) == set(urban_atlas.URBAN_ATLAS_LANDUSE_MAP)
    assert set(URBAN_ATLAS_SHORT_NAMES) == set(urban_atlas.URBAN_ATLAS_LANDUSE_MAP)
    assert len(set(URBAN_ATLAS_CLASS_COLORS.values())) == 27
    assert set(LANDUSE_CLASS_COLORS) == {value.name for value in LanduseClasses}


def test_plot_colors_urban_atlas_classes_and_ranks_legend_by_area(plt):
    from matplotlib.colors import to_hex

    ax = _urban_atlas().plot(show=False)

    faces = [to_hex(patch.get_facecolor()) for patch in ax.patches]
    assert faces == [
        URBAN_ATLAS_CLASS_COLORS[c].lower() for c in ("14100", "11100", "12220")
    ]
    legend = [text.get_text() for text in ax.get_legend().get_texts()]
    assert legend == [
        "Green urban areas (60%)",
        "Continuous urban fabric (>80% sealed) (36%)",
        "Other roads (4%)",
    ]
    assert ax.get_title() == "Copernicus Urban Atlas 2012: Göteborg"
    assert any("Copernicus Land Monitoring Service" in t for t in _texts(ax))
    assert ax.get_aspect() == 1.0


def test_plot_groups_classes_beyond_the_legend_limit(plt, monkeypatch):
    import dtcc_core.model.object.landuse as landuse_module

    monkeypatch.setattr(landuse_module, "MAX_LEGEND_CLASSES", 2)

    ax = _urban_atlas().plot(show=False)

    legend = [text.get_text() for text in ax.get_legend().get_texts()]
    assert legend[-1] == "1 other classes (4%)"


def test_plot_outlines_requested_bounds_and_draws_scale_bar(plt):
    ax = _urban_atlas().plot(show=False)

    dashed = [line for line in ax.lines if line.get_linestyle() == "--"]
    assert list(dashed[0].get_xdata()) == [0.0, 100.0, 100.0, 0.0, 0.0]
    assert any(t.endswith(" m") for t in _texts(ax))


def test_plot_without_urban_atlas_codes_uses_landuse_classes(plt):
    from matplotlib.colors import to_hex

    landuse = Landuse(landuses=[LanduseClasses.WATER, LanduseClasses.FOREST])
    surfaces = MultiSurface()
    surfaces.surfaces = [
        Surface().from_polygon(box(0, 0, 1, 1), 0),
        Surface().from_polygon(box(1, 0, 3, 1), 0),
    ]
    landuse.add_geometry(surfaces, "MULTISURFACE")

    ax = landuse.plot(show=False)

    assert [to_hex(p.get_facecolor()) for p in ax.patches] == ["#3b82c4", "#2e7d32"]
    assert [t.get_text() for t in ax.get_legend().get_texts()] == [
        "Forest (67%)",
        "Water (33%)",
    ]


def test_plot_empty_urban_atlas_result_explains_coverage(plt):
    landuse = urban_atlas.landuse_from_urban_atlas(
        urban_atlas.empty_urban_atlas_geodataframe()
    )
    landuse.attributes["requested_bounds"] = [0.0, 0.0, 100.0, 100.0]

    ax = landuse.plot(show=False)

    assert any("Functional Urban Areas only" in t for t in _texts(ax))
    assert ax.get_legend() is None


def test_plot_failed_download_says_so(plt):
    landuse = urban_atlas.landuse_from_urban_atlas(
        urban_atlas.empty_urban_atlas_geodataframe()
    )
    landuse.attributes["partial_result"] = True

    ax = landuse.plot(show=False)

    assert any("download failed" in t for t in _texts(ax))


@pytest.mark.parametrize(
    "crs,xlabel,ylabel,unit",
    [
        ("EPSG:3006", "x (m, EPSG:3006)", "y (m, EPSG:3006)", "m"),
        (
            "EPSG:2263",
            "x (US survey foot, EPSG:2263)",
            "y (US survey foot, EPSG:2263)",
            "US survey foot",
        ),
        ("EPSG:4326", "longitude (degree)", "latitude (degree)", None),
        ("", "x", "y", None),
    ],
)
def test_plot_uses_geometry_crs(plt, crs, xlabel, ylabel, unit):
    surface = Surface().from_polygon(box(11.9, 57.65, 11.91, 57.66))
    surface.transform.srs = crs
    landuse = Landuse(landuses=[LanduseClasses.FOREST])
    landuse.add_geometry(MultiSurface(surfaces=[surface]), "MULTISURFACE")
    ax = landuse.plot(show=False)
    assert (ax.get_xlabel(), ax.get_ylabel()) == (xlabel, ylabel)
    if unit:
        assert any(text.endswith(f" {unit}") for text in _texts(ax))
    else:
        assert _texts(ax) == []


def test_reprojected_urban_atlas_plot_keeps_polygons_in_view(plt):
    from dtcc_core.reproject.reproject import reproject_object

    bounds = (319000.0, 6399000.0, 319100.0, 6399100.0)
    gdf = gpd.GeoDataFrame(
        [
            {
                "ua_code": "14100",
                "ua_class": "Green urban areas",
                "fua_name": "Göteborg",
                "geometry": box(*bounds),
            }
        ],
        crs="EPSG:3006",
    )
    landuse = urban_atlas.landuse_from_urban_atlas(gdf)
    landuse.attributes["requested_bounds"] = list(bounds)
    geographic = reproject_object(landuse, "EPSG:3006", "EPSG:4326")
    ax = geographic.plot(show=False)
    west, south, east, north = geographic.surfaces[0].to_polygon(simplify=0).bounds
    assert 11 < ax.get_xlim()[0] < west < east < ax.get_xlim()[1] < 13
    assert 57 < ax.get_ylim()[0] < south < north < ax.get_ylim()[1] < 59


def test_cityjson_landuse_plot_and_export_use_the_same_lod(plt):
    fixture = (
        Path(__file__).resolve().parents[2]
        / "sandbox/model_profiles/fixtures/mixed-city.city.json"
    )
    park = io.load_city(fixture, strict=True).get_children(Landuse)[0]
    original = park.lod0.surfaces[0].to_polygon(simplify=0)
    assert original.area == 360
    assert park.surfaces == park.lod0.surfaces
    features = park.to_geojson()["features"]
    assert len(features) == 1
    assert shape(features[0]["geometry"]).equals(original)
    ax = park.plot(show=False)
    assert len(ax.patches) == 1
    np.testing.assert_allclose(
        ax.patches[0].get_path().get_extents().extents, original.bounds
    )


def test_landuse_selects_one_lod_and_preserves_native_surface_order():
    model = Landuse()
    model.transform.srs = "EPSG:3006"
    for index, lod in enumerate(("0", "2.1", "2.1", "1")):
        model.add_geometry(
            MultiSurface(
                surfaces=[Surface().from_polygon(box(index, 0, index + 1, 1))]
            ),
            id=f"cityjson-{index}",
            lod=lod,
        )
    assert [shape(f["geometry"]).bounds[0] for f in model.to_geojson()["features"]] == [
        1,
        2,
    ]
    native = MultiSurface(surfaces=[Surface().from_polygon(box(10, 0, 11, 1))])
    model.add_geometry(native)
    assert model.surfaces is native.surfaces
    assert len(model.to_geojson()["features"]) == 1


def test_plot_applies_root_affine_once_including_holes(plt):
    polygon = Polygon(
        box(0, 0, 10, 20).exterior.coords, [box(2, 2, 4, 6).exterior.coords]
    )
    surface = Surface().from_polygon(polygon)
    local_vertices = surface.vertices.copy()
    model = Landuse(landuses=[LanduseClasses.GRASS])
    model.add_geometry(MultiSurface(surfaces=[surface]))
    model.transform.srs = "EPSG:3006"
    model.transform.affine[:2, :2] = [[0, -2], [3, 0]]
    model.transform.set_translation(319000, 6399000, 0)
    ax = model.plot(show=False)
    path = ax.patches[0].get_path()
    np.testing.assert_allclose(
        path.get_extents().extents, (318960, 6399000, 319000, 6399030)
    )
    rings = path.to_polygons()
    displayed = Polygon(rings[0], rings[1:])
    assert len(displayed.interiors) == 1
    assert displayed.equals(shape(model.to_geojson()["features"][0]["geometry"]))
    np.testing.assert_array_equal(surface.vertices, local_vertices)


@pytest.mark.parametrize(
    "with_hole, expected",
    [(False, ["Forest (65%)", "Water (35%)"]), (True, ["Water (60%)", "Forest (40%)"])],
)
def test_geographic_legend_uses_ellipsoid_and_subtracts_holes(plt, with_hole, expected):
    # The optional hole has the same winding as its exterior.
    polygons = [
        Polygon(
            box(10, lat, 11, lat + 1).exterior.coords,
            [box(10.1, lat + 0.1, 10.9, lat + 0.9).exterior.coords]
            if with_hole and lat == 40
            else [],
        )
        for lat in (40, 65)
    ]
    model = Landuse(landuses=[LanduseClasses.FOREST, LanduseClasses.WATER])
    model.transform.srs = "EPSG:4326"
    model.add_geometry(
        MultiSurface(surfaces=[Surface().from_polygon(p) for p in polygons])
    )
    ax = model.plot(show=False)
    assert [t.get_text() for t in ax.get_legend().get_texts()] == expected


@pytest.mark.parametrize(
    "attributes, landuses",
    [
        ({}, [LanduseClasses.WATER] * 4),
        ({"ua_code": ["14100", "11100", "12220"], "ua_class": ["A", "B"]}, []),
    ],
)
def test_plot_tolerates_class_lists_not_aligned_with_surfaces(
    plt, attributes, landuses
):
    landuse = Landuse(landuses=landuses)
    surfaces = MultiSurface()
    surfaces.surfaces = [
        Surface().from_polygon(box(i, 0, i + 1, 1), 0) for i in range(3)
    ]
    landuse.add_geometry(surfaces, "MULTISURFACE")
    landuse.attributes.update(attributes)

    ax = landuse.plot(show=False)

    assert len(ax.patches) == 3


def test_plot_into_caller_axes_uses_the_plain_legend(plt, monkeypatch):
    from dtcc_core import datasets

    monkeypatch.setattr(
        "dtcc_core.io.data.download_urban_atlas", lambda bounds, year: _urban_atlas()
    )
    landuse = datasets.urban_atlas(bounds=(0.0, 0.0, 100.0, 100.0))
    assert landuse.dataset_context is not None
    fig, ax = plt.subplots()

    landuse.plot(ax=ax, show=False)

    # The panel layout (smaller font, axes shrunk for legend rows) needs panel axes.
    assert ax.get_legend().get_texts()[0].get_fontsize() == 7


def test_scale_bar_just_below_a_power_of_ten(plt):
    from dtcc_core.model.object.landuse import _draw_scale_bar
    from dtcc_core.plotting.style import get_theme

    fig, ax = plt.subplots()
    ax.set_xlim(0, 5 * (1000 - 1e-13))
    ax.set_ylim(0, 1)

    _draw_scale_bar(ax, get_theme(None), "m")

    assert [t.get_text() for t in ax.texts] == ["500 m"]
