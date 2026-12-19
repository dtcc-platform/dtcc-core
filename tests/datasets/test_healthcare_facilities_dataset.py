"""Public healthcare dataset selection, source normalization and export."""

import json
from contextlib import contextmanager

import pytest

import dtcc_core as dtcc
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.io._http import Request, Response
from dtcc_core.io.data import healthcare_facilities as source
from tests.datasets.export_fixtures import vgr_http_client

BOUNDS = (319000, 6399000, 320000, 6400000)


def test_facilities_selected_in_easting_northing_order(monkeypatch, no_network):
    monkeypatch.setattr(source, "http_client", vgr_http_client)
    dataset = dtcc.datasets.get_dataset("healthcare_facilities")
    assert dataset is dtcc.datasets.healthcare_facilities
    facilities = dataset(
        bounds=dtcc.Bounds(*BOUNDS), source="vgr", facility_type="primary_care_centre"
    )

    assert isinstance(facilities, dtcc.model.HealthcareFacilityCollection)
    assert facilities.bounds.tuple == (319000, 6399000, 319700, 6399700)
    facility, missing_ids = facilities.facilities()
    point = facility.get_geometry(id="location")
    assert isinstance(point, dtcc.model.Point)
    assert (point.x, point.y) == (319000, 6399000)  # On the query boundary.
    assert facility.attributes == {
        "name": "Vårdcentral Ängen",
        "facility_type": "primary_care_centre",
        "source_id": "001",
        "hsa_id": "SE123-ABC",
    }
    assert missing_ids.attributes["source_id"] is None
    assert missing_ids.attributes["hsa_id"] is None
    info = facilities.info(print=False)
    assert "Vårdcentral Ängen" in info and "primary_care_centre" in info

    context = facilities.dataset_context
    assert facilities.transform.srs == "EPSG:3006"
    assert context.metadata.crs == ["EPSG:3006"]
    assert context.metadata.license == "CC0-1.0"
    assert context.metadata.provider[0]["slug"] == "vgr"
    assert "Västra Götaland" in context.metadata.geographic_coverage
    assert context.metadata.collection_period == {
        "source_modified_at": "2026-12-01T08:30:24+00:00"
    }


@pytest.mark.parametrize(
    ("bounds", "status", "message"),
    [
        ((319010, 6399010, 319020, 6399020), "no_matches", "No published"),
        ((670000, 6570000, 680000, 6590000), "outside_source_extent", "outside"),
    ],
)
def test_empty_result(bounds, status, message, monkeypatch, no_network):
    monkeypatch.setattr(source, "http_client", vgr_http_client)
    dataset = dtcc.datasets.healthcare_facilities
    result = dataset(bounds=bounds, strict_live=True)
    assert result.facilities() == []
    assert result.attributes["status"] == status
    assert message in result.attributes["message"]
    payload = json.loads(dataset(bounds=bounds, format="geojson"))
    assert payload["features"] == []
    assert payload["metadata"]["status"] == status


def test_geojson_export(tmp_path, monkeypatch, no_network):
    monkeypatch.setattr(source, "http_client", vgr_http_client)
    dataset = dtcc.datasets.healthcare_facilities
    exported = dataset.export(tmp_path / "facilities.geojson", bounds=BOUNDS)
    payload = json.loads(exported.path.read_bytes())
    assert payload == json.loads(dataset(bounds=BOUNDS, format="geojson"))
    assert payload["type"] == "FeatureCollection"
    assert "crs" not in payload
    first, second = payload["features"]
    assert first["id"] == "001"
    assert first["properties"]["hsa_id"] == "SE123-ABC"
    assert first["geometry"]["type"] == "Point"
    assert first["geometry"]["coordinates"] == pytest.approx((11.9628935, 57.6967012))
    assert "id" not in second
    assert second["properties"]["hsa_id"] is None
    assert exported.manifest["source_crs"] == "EPSG:3006"
    assert exported.manifest["source_modified_at"] == "2026-12-01T08:30:24+00:00"


def test_facilities_without_identifier_columns_or_source_date(monkeypatch, no_network):
    @contextmanager
    def client(**kwargs):
        class FacilityClient:
            def request(self, url, **options):
                return Response(
                    200,
                    url,
                    {},
                    b"namn,x,y\nVardcentralen,6399000,319000\n",
                    Request("GET", url),
                )

        yield FacilityClient()

    monkeypatch.setattr(source, "http_client", client)
    result = dtcc.datasets.healthcare_facilities(bounds=BOUNDS)
    (facility,) = result.facilities()
    assert facility.attributes["source_id"] is None
    assert facility.attributes["hsa_id"] is None
    assert "source_modified_at" not in result.attributes


@pytest.mark.parametrize(
    ("body", "message"),
    [
        (b"<html/>", "missing namn"),
        (
            b"namn,x,y\nVardcentralen,319000,6399000\n",
            "outside the plausible VGR extent",
        ),
        (b"namn,x,y\nVardcentralen,6399000,1e20\n", "outside the plausible VGR extent"),
    ],
)
def test_bad_distribution_has_distinct_failure_status(
    body, message, monkeypatch, no_network
):
    monkeypatch.setattr(
        source, "http_client", lambda **kwargs: vgr_http_client(body=body)
    )
    dataset = dtcc.datasets.healthcare_facilities
    with pytest.raises(DatasetUpstreamError, match=message):
        dataset(bounds=BOUNDS, strict_live=True, format="geojson")
    result = dataset(bounds=BOUNDS)
    assert result.attributes["status"] == "upstream_error"
    assert result.dataset_context.health["partial_result"]
    assert result.dataset_context.health["upstream_errors"][0]["failure_class"] == (
        "invalid_response"
    )


def test_plot_uses_facility_coordinates(monkeypatch, no_network):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(source, "http_client", vgr_http_client)
    result = dtcc.datasets.healthcare_facilities(bounds=BOUNDS)
    ax = result.plot(show=False)
    try:
        assert ax.collections[0].get_offsets().tolist() == [
            [319000.0, 6399000.0],
            [319700.0, 6399700.0],
        ]
    finally:
        plt.close(ax.figure)


def test_canonical_exchange_rejects_malformed_facility(monkeypatch, no_network):
    from dtcc_core.model import exchange

    monkeypatch.setattr(source, "http_client", vgr_http_client)
    result = dtcc.datasets.healthcare_facilities(bounds=BOUNDS)
    payload = result.to_proto()
    del payload.object.children[0].representations[:]
    with pytest.raises(ValueError, match="requires a 'location' Point"):
        exchange.loads(payload.SerializeToString())

    result.add_child(dtcc.model.Object(attributes={"name": "Missing location"}))
    with pytest.raises(ValueError, match="requires a 'location' Point"):
        exchange.dumps(result)


@pytest.mark.parametrize("key", ["source_id", "hsa_id"])
def test_facility_exports_require_string_identifiers(key, monkeypatch, no_network):
    from dtcc_core.model import exchange

    monkeypatch.setattr(source, "http_client", vgr_http_client)
    result = dtcc.datasets.healthcare_facilities(bounds=BOUNDS)
    result.facilities()[0].attributes[key] = {"value": "001"}

    with pytest.raises(ValueError, match=f"requires a string '{key}'"):
        exchange.dumps(result)
    with pytest.raises(ValueError, match=f"requires a string '{key}'"):
        result.to_geojson()
