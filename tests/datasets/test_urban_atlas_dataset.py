import importlib
import json

import geopandas as gpd
import pyogrio
import pytest
from pydantic import ValidationError
from shapely.geometry import box

import dtcc_core.datasets as datasets
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.io.data import urban_atlas
from dtcc_core.model import Bounds, Landuse

urban_atlas_dataset = importlib.import_module("dtcc_core.datasets.urban_atlas")


def _gdf():
    return gpd.GeoDataFrame(
        [
            {
                "ua_code": "14100",
                "ua_class": "Green urban areas",
                "fua_name": "Göteborg",
                "geometry": box(0.0, 0.0, 2.0, 1.0),
            }
        ],
        crs="EPSG:3006",
    )


def test_urban_atlas_dataset_registered():
    assert "urban_atlas" in datasets.list()
    assert callable(datasets.urban_atlas)


def test_urban_atlas_dataset_returns_landuse(monkeypatch):
    calls = []

    def fake_download(bounds, year=2012):
        calls.append((bounds, year))
        return urban_atlas.landuse_from_urban_atlas(_gdf(), year=year)

    monkeypatch.setattr("dtcc_core.io.data.download_urban_atlas", fake_download)

    landuse = datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0))

    assert isinstance(landuse, Landuse)
    assert landuse.attributes["ua_code"] == ["14100"]
    assert isinstance(calls[0][0], Bounds)
    assert calls[0][1] == 2012


@pytest.mark.parametrize("empty", [False, True])
def test_urban_atlas_public_vector_exports(monkeypatch, tmp_path, empty):
    bounds = (319000, 6399000, 319100, 6399100)
    frame = _gdf()
    frame.geometry = [box(*bounds)]
    if empty:
        frame = frame.iloc[:0]
    monkeypatch.setattr(
        urban_atlas,
        "download_urban_atlas_geodataframe",
        lambda bounds, year=2012, use_cache=True: frame,
    )
    model = datasets.urban_atlas(bounds=bounds)
    data = json.loads(datasets.urban_atlas(bounds=bounds, format="geojson"))
    assert data == model.to_geojson(crs="EPSG:4326")
    assert "crs" not in data
    if not empty:
        x, y = data["features"][0]["geometry"]["coordinates"][0][0]
        assert 11 < x < 13 and 57 < y < 59
    assert data["metadata"]["doi"] in data["metadata"]["attribution"]
    path = tmp_path / "urban_atlas.gpkg"
    path.write_bytes(datasets.urban_atlas(bounds=bounds, format="gpkg"))
    info = pyogrio.read_info(path, layer="urban_atlas")
    assert info["crs"] == "EPSG:3006"
    for key in ("partial_result", "upstream_error_count", "upstream_errors"):
        assert json.loads(info["layer_metadata"][key]) == data["metadata"][key]
    for key in ("doi", "attribution", "source", "year"):
        assert info["layer_metadata"][key] == str(data["metadata"][key])
    assert gpd.read_file(path)["ua_code"].tolist() == frame["ua_code"].tolist()


def test_urban_atlas_dataset_protobuf(monkeypatch):
    monkeypatch.setattr(
        "dtcc_core.io.data.download_urban_atlas",
        lambda bounds, year=2012: urban_atlas.landuse_from_urban_atlas(_gdf()),
    )

    payload = datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0), format="pb")
    restored = Landuse()
    restored.from_proto(payload)

    assert restored.attributes["ua_code"] == ["14100"]


def _failing(*args, **kwargs):
    raise DatasetUpstreamError(
        dataset="urban_atlas",
        operation="query_features",
        target="https://example",
        failure_class="timeout",
        message="Urban Atlas 2012 query failed: read timed out",
    )


def test_strict_live_raises_typed_upstream_error(monkeypatch):
    monkeypatch.setattr("dtcc_core.io.data.download_urban_atlas", _failing)

    with pytest.raises(DatasetUpstreamError) as error:
        datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0), strict_live=True)

    assert error.value.failure_class == "timeout"


def test_non_strict_failure_warns_and_returns_empty_partial_landuse(monkeypatch):
    warnings = []
    monkeypatch.setattr("dtcc_core.io.data.download_urban_atlas", _failing)
    monkeypatch.setattr(urban_atlas_dataset, "warning", warnings.append)

    landuse = datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0))

    assert isinstance(landuse, Landuse)
    assert landuse.surfaces == []
    assert landuse.attributes["partial_result"] is True
    assert landuse.attributes["upstream_error_count"] == 1
    assert landuse.attributes["upstream_errors"][0]["failure_class"] == "timeout"
    assert landuse.attributes["requested_bounds"] == [0.0, 0.0, 2.0, 1.0]
    assert "read timed out" in warnings[0] and "strict_live=True" in warnings[0]


def test_non_strict_failure_exports_empty_geojson(monkeypatch, tmp_path):
    monkeypatch.setattr(urban_atlas, "download_urban_atlas_geodataframe", _failing)
    monkeypatch.setattr(urban_atlas_dataset, "warning", lambda message: None)

    payload = datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0), format="geojson")
    path = tmp_path / "ua.geojson"
    path.write_bytes(payload)

    assert len(gpd.read_file(path)) == 0


def test_strict_live_raises_for_vector_export(monkeypatch):
    monkeypatch.setattr(urban_atlas, "download_urban_atlas_geodataframe", _failing)

    with pytest.raises(DatasetUpstreamError):
        datasets.urban_atlas(
            bounds=(0.0, 0.0, 2.0, 1.0), format="gpkg", strict_live=True
        )


def test_successful_result_is_not_partial(monkeypatch):
    monkeypatch.setattr(
        "dtcc_core.io.data.download_urban_atlas",
        lambda bounds, year=2012: urban_atlas.landuse_from_urban_atlas(
            _gdf(), year=year
        ),
    )

    landuse = datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0))

    assert landuse.attributes["partial_result"] is False
    assert landuse.attributes["upstream_errors"] == []


def test_urban_atlas_rejects_unsupported_year():
    with pytest.raises(ValidationError, match="year"):
        datasets.urban_atlas(bounds=(0.0, 0.0, 2.0, 1.0), year=2021)


def test_failed_gpkg_records_the_same_health_as_geojson(monkeypatch, tmp_path):
    monkeypatch.setattr(urban_atlas, "download_urban_atlas_geodataframe", _failing)
    bounds = (319000, 6399000, 319100, 6399100)
    path = tmp_path / "failed.gpkg"
    path.write_bytes(datasets.urban_atlas(bounds=bounds, format="gpkg"))
    info = pyogrio.read_info(path, layer="urban_atlas")
    tags = info["layer_metadata"]
    assert info["features"] == 0
    assert json.loads(tags["partial_result"]) is True
    assert json.loads(tags["upstream_error_count"]) == 1
    errors = json.loads(tags["upstream_errors"])
    assert (
        errors
        == json.loads(datasets.urban_atlas(bounds=bounds, format="geojson"))[
            "metadata"
        ]["upstream_errors"]
    )
    assert errors[0]["failure_class"] == "timeout"
    assert tags["doi"] in tags["attribution"]
