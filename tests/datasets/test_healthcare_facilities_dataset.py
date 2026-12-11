"""Public healthcare dataset selection, source normalization and export."""

import json
from contextlib import contextmanager

import pytest

import dtcc_core as dtcc
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.io._http import HttpTransportError, Request, Response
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


HOSPITAL_URL = "https://vgregion.entryscape.net/store/7/resource/39"
HOSPITAL_DATE = "2024-06-28T08:45:37+00:00"
HOSPITAL_BOUNDS = (320367.830, 6460000, 350000, 6480000)
HOSPITAL_CSV = (
    "id,namn,hsaid,xkoord,ykoord\r\n"
    "012,Norra Älvsborgs Länssjukhus (NÄL),SE123-ABC,6467314.83,339862.852\r\n"
    ",Uddevalla sjukhus,,6472467.873,320367.830\r\n"
    "3,Utanför sjukhus,,6500000,355000\r\n"
).encode("utf-8-sig")


@contextmanager
def _hospital_http_client(*, body=HOSPITAL_CSV, status=None, **_):
    class Client:
        def request(self, url, *, headers):
            assert url == HOSPITAL_URL
            assert headers == {"Accept": "text/csv"}
            request = Request("GET", url)
            if status is not None:
                raise HttpTransportError(request, "http_status", status=status)
            return Response(
                200,
                url,
                {"last-modified": "Fri, 28 Jun 2024 08:45:37 GMT"},
                body,
                request,
            )

    yield Client()


@pytest.fixture
def hospitals(monkeypatch, no_network):
    monkeypatch.setattr(source, "http_client", _hospital_http_client)
    return dtcc.datasets.healthcare_facilities(
        bounds=HOSPITAL_BOUNDS, source="vgr", facility_type="hospital", strict_live=True
    )


def test_hospital_selection_and_metadata(hospitals):
    nal, uddevalla = hospitals.facilities()
    point = nal.get_geometry(id="location")
    assert (point.x, point.y) == pytest.approx((339862.852, 6467314.83))
    assert nal.attributes["facility_type"] == "hospital"
    assert nal.attributes["source_id"] == "012"
    assert nal.attributes["hsa_id"] is None
    assert uddevalla.get_geometry(id="location").x == HOSPITAL_BOUNDS[0]
    assert uddevalla.attributes["source_id"] is None
    assert uddevalla.attributes["hsa_id"] is None
    assert hospitals.attributes["source_name"] == "Sjukhus"
    assert hospitals.attributes["distribution_url"] == HOSPITAL_URL
    assert hospitals.attributes["source_modified_at"] == HOSPITAL_DATE
    context = hospitals.dataset_context
    assert context.metadata.source[0]["name"] == "Sjukhus"
    assert context.provenance.sources[0]["distribution_url"] == HOSPITAL_URL
    assert "published hospital locations" in context.metadata.geographic_coverage
    assert context.metadata.license == "CC0-1.0"
    assert context.metadata.collection_period == {"source_modified_at": HOSPITAL_DATE}


@pytest.mark.parametrize(
    ("bounds", "status"),
    [
        ((330000, 6468000, 331000, 6469000), "no_matches"),
        ((670000, 6570000, 680000, 6590000), "outside_source_extent"),
    ],
)
def test_empty_hospital_selection(bounds, status, monkeypatch, no_network):
    monkeypatch.setattr(source, "http_client", _hospital_http_client)
    result = dtcc.datasets.healthcare_facilities(
        bounds=bounds, facility_type="hospital", strict_live=True
    )
    assert result.facilities() == []
    assert result.attributes["status"] == status
    assert result.attributes["distribution_url"] == HOSPITAL_URL


@pytest.mark.parametrize(
    ("body", "http_status", "failure_class", "message"),
    [
        (
            b"namn,xkoord,ykoord\nSjukhuset,339862,6467314\n",
            None,
            "invalid_response",
            "outside the plausible",
        ),
        (
            b"namn,xkoord,ykoord\nSjukhuset,6467314,nan\n",
            None,
            "invalid_response",
            "outside the plausible",
        ),
        (b"", 503, "http_5xx", "HTTP 503"),
    ],
)
def test_hospital_errors_identify_distribution(
    body, http_status, failure_class, message, monkeypatch, no_network
):
    monkeypatch.setattr(
        source,
        "http_client",
        lambda **kw: _hospital_http_client(body=body, status=http_status, **kw),
    )
    dataset = dtcc.datasets.healthcare_facilities
    args = {"bounds": HOSPITAL_BOUNDS, "facility_type": "hospital"}
    with pytest.raises(DatasetUpstreamError, match=message) as exc:
        dataset(**args, strict_live=True)
    assert exc.value.target == HOSPITAL_URL
    assert exc.value.failure_class == failure_class
    assert exc.value.status_code == http_status
    assert "Sjukhus" in str(exc.value) and "CC0-1.0" in str(exc.value)

    result = dataset(**args)
    assert result.attributes["status"] == "upstream_error"
    assert result.dataset_context.health["upstream_errors"][0]["target"] == HOSPITAL_URL
    if http_status is None:
        assert HOSPITAL_DATE in str(exc.value)
        assert result.attributes["source_modified_at"] == HOSPITAL_DATE


def test_hospital_exports(hospitals, tmp_path):
    dataset = dtcc.datasets.healthcare_facilities
    result = dataset.export(
        tmp_path / "hospitals.geojson", facility_type="hospital", bounds=HOSPITAL_BOUNDS
    )
    payload = json.loads(result.path.read_bytes())
    first, second = payload["features"]
    assert first["geometry"]["coordinates"] == pytest.approx((12.26612167, 58.31753090))
    assert second["geometry"]["coordinates"] == pytest.approx(
        (11.92980997, 58.35620873)
    )
    assert "crs" not in payload
    for metadata in (payload["metadata"], result.manifest):
        assert metadata["source_name"] == "Sjukhus"
        assert metadata["distribution_url"] == HOSPITAL_URL
        assert metadata["license"] == "CC0-1.0"
        assert metadata["source_modified_at"] == HOSPITAL_DATE

    package = hospitals.export(
        tmp_path / "hospitals.dtccpkg", canonical=True, format="geojson"
    )
    restored = dtcc.datasets.load_model_package(package.path)
    assert isinstance(restored, dtcc.model.HealthcareFacilityCollection)
    assert restored.dataset_context == hospitals.dataset_context
    assert restored.to_geojson(crs="EPSG:4326") == payload


def _map_features(html):
    collection, _ = json.JSONDecoder().raw_decode(html.rpartition("_add(")[2])
    return collection["features"]


@pytest.fixture
def hospital_campuses(monkeypatch):
    from io import BytesIO

    import numpy as np
    from affine import Affine
    from PIL import Image

    from dtcc_core.io import _http_client

    @contextmanager
    def map_client(**kwargs):
        class MapClient:
            def bytes(self, url, *, params, headers):
                map_requests.append(params)
                assert params["REQUEST"] == "GetMap"
                assert params["SRS"] == "EPSG:3857"
                width, height = int(params["WIDTH"]), int(params["HEIGHT"])
                image = Image.new("RGB", (width, height), "blue")
                image.paste("green", (0, height // 2, width, height))
                with BytesIO() as data:
                    image.save(data, format="PNG")
                    return data.getvalue()

        yield MapClient()

    def campus_city(*, bounds, lod):
        assert lod == "lod2"
        requested.append(bounds)
        xmin, ymin, xmax, ymax = bounds.tuple
        x, y = (xmin + xmax) / 2, (ymin + ymax) / 2
        terrain = dtcc.model.Terrain()
        terrain.add_geometry(
            dtcc.model.Mesh(
                vertices=np.array(
                    [
                        [xmin, ymin, 10],
                        [xmax, ymin, 10],
                        [xmax, ymax, 10],
                        [xmin, ymax, 10],
                    ]
                ),
                faces=np.array([[0, 1, 2], [0, 2, 3]]),
            )
        )
        terrain.add_geometry(
            dtcc.model.Raster(
                data=np.full((2, 2), 10.0),
                georef=Affine((xmax - xmin) / 2, 0, xmin, 0, (ymin - ymax) / 2, ymax),
                crs="EPSG:3006",
            )
        )
        building = dtcc.model.Building()
        building.add_geometry(
            dtcc.model.Surface(
                vertices=np.array(
                    [
                        [x - 40, y + 35, 24],
                        [x + 40, y + 35, 24],
                        [x + 40, y + 115, 24],
                        [x - 40, y + 115, 24],
                    ]
                ),
                holes=[
                    np.array(
                        [
                            [x - 15, y + 60, 24],
                            [x + 15, y + 60, 24],
                            [x + 15, y + 90, 24],
                            [x - 15, y + 90, 24],
                        ]
                    )
                ],
            ),
            dtcc.model.GeometryType.LOD2,
        )
        city = dtcc.model.City()
        city.add_terrain(terrain)
        city.add_building(building)
        return city

    requested = []
    map_requests = []
    monkeypatch.setattr(dtcc.datasets, "city", campus_city)
    monkeypatch.setattr(_http_client, "http_client", map_client)
    return requested, map_requests


def _assert_bitmap_and_courtyard(ax, x, y):
    import numpy as np
    from mpl_toolkits.mplot3d import proj3d

    def rgb_at(x, y, z):
        screen = proj3d.proj_transform(x, y, z, ax.get_proj())[:2]
        col, row = np.floor(ax.transData.transform(screen)).astype(int)
        return tuple(rgba[rgba.shape[0] - 1 - row, col, :3])

    for elevation, azimuth in [(90, -90), (42, -70)]:
        ax.view_init(elev=elevation, azim=azimuth)
        canvas = ax.figure.canvas
        canvas.draw()
        rgba = np.asarray(canvas.buffer_rgba())
        assert rgb_at(x + 135, y + 60, 10) == (0, 0, 255)
        assert rgb_at(x + 135, y - 60, 10) == (0, 128, 0)
        assert rgb_at(x + 25, y + 75, 24) == (230, 204, 121)
        assert rgb_at(x, y + 75, 24) == (0, 0, 255)


def test_hospital_demo_shows_plot_and_saves_map(
    hospitals, hospital_campuses, tmp_path, monkeypatch, capsys
):
    import runpy
    from pathlib import Path

    import matplotlib.pyplot as plt
    from matplotlib.image import BboxImage
    from pyproj import Transformer

    shown = []
    requested, map_requests = hospital_campuses
    monkeypatch.setattr(plt, "show", lambda: shown.append(plt.gcf()))
    monkeypatch.chdir(tmp_path)
    demo = Path(__file__).resolve().parents[2] / "demos" / "dataset_hospitals.py"
    runpy.run_path(str(demo), run_name="__main__")
    (figure,) = shown
    try:
        figure.canvas.draw()
        project = Transformer.from_crs(3006, 3857, always_xy=True)
        for ax, facility, bounds, params in zip(
            figure.axes, hospitals.facilities(), requested, map_requests, strict=True
        ):
            point = facility.get_geometry(id="location")
            assert bounds.tuple == pytest.approx(
                (point.x - 280, point.y - 260, point.x + 280, point.y + 260)
            )
            assert tuple(map(float, params["BBOX"].split(","))) == pytest.approx(
                project.transform_bounds(*bounds.tuple)
            )
            assert ax.name == "3d"
            assert ax.get_title() == facility.attributes["name"]
            (marker,) = ax.lines
            x, y, z = marker.get_data_3d()
            assert tuple(x) == (point.x, point.x)
            assert tuple(y) == (point.y, point.y)
            assert z[0] == 10 and z[1] > 24
            assert marker.get_marker() == "P"
            assert len(ax.findobj(match=BboxImage)) == 1
            _assert_bitmap_and_courtyard(ax, point.x, point.y)
            assert any("TopPlusOpen" in text.get_text() for text in ax.texts)
    finally:
        plt.close(figure)

    path = tmp_path / "output" / "hospitals.html"
    html = path.read_text(encoding="utf-8")
    assert "output/hospitals.html" in capsys.readouterr().out.replace("\\", "/")
    assert "fitBounds" in html and "bindPopup" in html
    nal, uddevalla = _map_features(html)
    assert nal["properties"]["name"] == "Norra Älvsborgs Länssjukhus (NÄL)"
    assert uddevalla["properties"]["name"] == "Uddevalla sjukhus"
    assert "VGR · Sjukhus · 2024-06-28" in html


def test_hospital_map_escapes_metadata(hospitals, tmp_path):
    hospitals.facilities()[0].attributes["name"] = "</script><b>Hospital</b>"
    hospitals.attributes["source_name"] = "{{ 7 * 7 }}"
    path = hospitals.save_map(tmp_path / "hospitals.html")
    html = path.read_text(encoding="utf-8")
    assert _map_features(html)[0]["properties"]["name"] == (
        "&lt;/script&gt;&lt;b&gt;Hospital&lt;/b&gt;"
    )
    assert "VGR · {{ 7 * 7 }} · 2024-06-28" in html


def test_default_distribution_preserves_http_decoding_error(monkeypatch, no_network):
    monkeypatch.setattr(
        source, "http_client", lambda **kwargs: vgr_http_client(body=b"\xff")
    )
    with pytest.raises(DatasetUpstreamError) as exc:
        dtcc.datasets.healthcare_facilities(bounds=BOUNDS, strict_live=True)
    assert exc.value.failure_class == "decoding"
    assert exc.value.status_code == 200
    assert "Vårdcentraler i Vårdval vårdcentral" in str(exc.value)
