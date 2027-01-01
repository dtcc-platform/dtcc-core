import importlib
import traceback

import numpy as np
import pytest
from pydantic import ValidationError

import dtcc_core.datasets as datasets
from dtcc_core.datasets import attach_dataset_context
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.datasets.transit_vehicles import (
    TransitVehiclesArgs,
    TransitVehiclesDataset,
)
from dtcc_core.datasets.transport.base import TransportProviderResult, VehicleRecord
from dtcc_core.model import exchange
from dtcc_core.model.geometry import Point
from dtcc_core.model.object import Object, VehicleCollection


def test_transit_vehicles_registered():
    assert callable(datasets.transit_vehicles)
    assert callable(datasets.buses)
    assert callable(datasets.trams)
    assert callable(datasets.trains)
    assert callable(datasets.metros)
    assert callable(datasets.ferries)


def test_transit_vehicles_metadata():
    metadata = datasets.transit_vehicles.describe()

    assert metadata["name"] == "transit_vehicles"
    assert metadata["data_category"] == "raw"
    assert metadata["result_kind"] == "vehicle_collection"
    assert metadata["python_return_type"] == "dtcc_core.model.VehicleCollection"
    assert "Planera Resa v4" in metadata["description"]
    assert "VASTTRAFIK_AUTHENTICATION_KEY" in metadata["description"]
    assert "pb" in metadata["supported_formats"]
    assert (
        "Planera Resa v4"
        in metadata["args_schema"]["properties"]["vasttrafik_authentication_key"][
            "description"
        ]
    )


def test_transit_vehicles_context_metadata_and_presentation():
    dataset = TransitVehiclesDataset()
    context = dataset.create_context(
        dataset.validate({"bounds": (17.9, 59.2, 18.2, 59.4)})
    )
    manifest = context.manifest()

    assert manifest.identity.title == "Live Transit Vehicles"
    assert {item["name"] for item in manifest.metadata.provider} == {
        "Trafiklab",
        "Västtrafik",
    }
    assert manifest.metadata.source[0]["service"] == "gtfs-rt"
    assert manifest.metadata.source[1]["service"] == "planera-resa-v4"
    assert "TRAFIKLAB_API_KEY" in manifest.metadata.source[0]["credential_env"]
    assert (
        "VASTTRAFIK_AUTHENTICATION_KEY"
        in (manifest.metadata.source[1]["credential_env"])
    )
    assert manifest.metadata.collection_period.startswith("Live snapshot")
    assert "vehicle_collection" in manifest.metadata.data_types
    assert manifest.presentation.headline == "Live Public Transport Vehicles"
    assert manifest.presentation.legend["title"] == "Transit vehicle attributes"
    assert manifest.presentation.view_hints["table_role"] == "live_mobility"
    assert manifest.presentation.warnings
    assert manifest.presentation.limitations


def test_vehicle_collection_plot_uses_presentation_panel_by_default():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)

    collection = VehicleCollection()
    vehicle = Object()
    vehicle.attributes = {"mode": "bus", "bearing": 90.0}
    vehicle.add_geometry(Point(x=18.0, y=59.3, z=0.0), "position")
    collection.add_vehicle(vehicle)
    context = TransitVehiclesDataset().create_context(
        TransitVehiclesDataset().validate({"bounds": (17.9, 59.2, 18.2, 59.4)})
    )
    attach_dataset_context(collection, context)

    ax = collection.plot(show=False)
    simple_ax = collection.plot(show=False, presentation=False)

    assert len(ax.figure.axes) >= 2
    assert len(simple_ax.figure.axes) == 1


@pytest.mark.parametrize(
    ("dataset_name", "mode", "title"),
    [
        ("buses", "bus", "Buses"),
        ("trams", "tram", "Trams"),
        ("trains", "train", "Trains"),
        ("metros", "metro", "Metros"),
        ("ferries", "ferry", "Ferries"),
    ],
)
def test_shortcut_context_documents_mode_preset(dataset_name, mode, title):
    dataset = datasets.get_dataset(dataset_name)
    context = dataset.create_context(
        dataset.validate({"bounds": (17.9, 59.2, 18.2, 59.4)})
    )
    manifest = context.manifest()

    assert manifest.identity.name == dataset_name
    assert manifest.identity.title == title
    assert f"modes=('{mode}',)" in manifest.metadata.description
    assert manifest.presentation.headline == f"Live {title}"
    assert manifest.request.parameters["modes"] is None


def test_args_accept_modes():
    args = TransitVehiclesArgs(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        modes=("bus", "tram"),
    )
    assert args.modes == ("bus", "tram")


def test_dataset_builds_vehicle_collection(monkeypatch):
    def fake_fetch(**kwargs):
        assert kwargs["requested_modes"] == ("bus",)
        return TransportProviderResult(
            records=[
                VehicleRecord(
                    vehicle_id="vehicle-1",
                    lon=18.0,
                    lat=59.3,
                    provider="trafiklab",
                    mode="bus",
                    route_id="1",
                    line="1",
                    speed=7.5,
                    bearing=90.0,
                )
            ],
            metadata={"provider": "trafiklab", "operators": ["sl"]},
        )

    module = importlib.import_module("dtcc_core.datasets.transit_vehicles")
    monkeypatch.setattr(module, "fetch_trafiklab_gtfs_vehicles", fake_fetch)

    vehicles = datasets.transit_vehicles(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
        modes=("bus",),
    )

    assert isinstance(vehicles, VehicleCollection)
    assert len(vehicles.vehicles()) == 1
    assert vehicles.attributes["dataset"] == "transit_vehicles"
    assert vehicles.attributes["provider_selection"] == "trafiklab"
    assert vehicles.attributes["providers"] == [
        {"provider": "trafiklab", "operators": ["sl"]}
    ]
    assert vehicles.attributes["modes"] == ["bus"]
    assert vehicles.attributes["fetched_parameters"] == ["bus"]
    vehicle = vehicles.vehicles()[0]
    assert vehicle.attributes["mode"] == "bus"
    assert vehicle.attributes["line"] == "1"
    assert {field.name for field in vehicle.get_geometry("location").fields} == {
        "speed",
        "bearing",
    }
    assert vehicle.get_geometry("location").x == pytest.approx(18.0)
    assert vehicle.get_geometry("location").y == pytest.approx(59.3)


def test_vehicle_collection_canonical_round_trip(
    monkeypatch, no_network, canonical_round_trip
):
    def fake_fetch(**kwargs):
        return TransportProviderResult(
            records=[
                VehicleRecord(
                    vehicle_id="vehicle-1",
                    lon=18.0,
                    lat=59.3,
                    provider="trafiklab",
                    mode="bus",
                    route_id="1",
                    line="1",
                    speed=7.5,
                    bearing=90.0,
                ),
                VehicleRecord(
                    vehicle_id="vehicle-2",
                    lon=18.1,
                    lat=59.31,
                    provider="trafiklab",
                    mode="bus",
                    route_id="2",
                    line="2",
                ),
            ],
            metadata={"provider": "trafiklab", "operators": ["sl"]},
        )

    module = importlib.import_module("dtcc_core.datasets.transit_vehicles")
    monkeypatch.setattr(module, "fetch_trafiklab_gtfs_vehicles", fake_fetch)

    result = datasets.transit_vehicles(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
        modes=("bus",),
    )
    exchange.validate(result)

    restored = canonical_round_trip("transit_vehicles", result)

    def by_id(collection):
        return {v.attributes["vehicle_id"]: v for v in collection.vehicles()}

    expected, actual = by_id(result), by_id(restored)
    assert set(actual) == set(expected) == {"vehicle-1", "vehicle-2"}
    for vehicle_id, vehicle in expected.items():
        got = actual[vehicle_id]
        assert got.attributes == vehicle.attributes
        want_fields = vehicle.get_geometry("location").fields
        got_fields = got.get_geometry("location").fields
        assert [f.name for f in got_fields] == [f.name for f in want_fields]
        for want, have in zip(want_fields, got_fields, strict=True):
            assert have.unit == want.unit
            assert have.association == "sample"
            np.testing.assert_array_equal(have.values, want.values)
    assert actual["vehicle-2"].get_geometry("location").fields == []


def test_vehicle_collection_canonical_geojson_round_trip(
    monkeypatch, no_network, tmp_path
):
    import json

    from dtcc_core.datasets import load_model_package

    calls = []

    def fake_fetch(**kwargs):
        calls.append(kwargs)
        return TransportProviderResult(
            records=[
                VehicleRecord(
                    vehicle_id="vehicle-1",
                    lon=18.0,
                    lat=59.3,
                    provider="trafiklab",
                    mode="bus",
                    line="1",
                    speed=7.5,
                    bearing=90.0,
                ),
                VehicleRecord(
                    vehicle_id="vehicle-2",
                    lon=18.1,
                    lat=59.31,
                    provider="trafiklab",
                    mode="bus",
                    line="2",
                ),
            ],
            metadata={"provider": "trafiklab", "operators": ["sl"]},
        )

    module = importlib.import_module("dtcc_core.datasets.transit_vehicles")
    monkeypatch.setattr(module, "fetch_trafiklab_gtfs_vehicles", fake_fetch)

    result = datasets.transit_vehicles(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
        modes=("bus",),
    )
    assert len(calls) == 1

    package = result.export(tmp_path / "p", canonical=True, format="geojson")
    restored = load_model_package(package.path)
    again = restored.export(tmp_path / "q", canonical=True, format="geojson")
    assert len(calls) == 1

    canonical, derived = package.artifacts
    assert canonical.path == "artifacts/model.dtcc"
    assert derived.path.endswith(".geojson")
    assert derived.role == "derived"
    assert derived.derived_from == "artifacts/model.dtcc"
    assert derived.crs == "EPSG:4326"
    assert derived.bounds == pytest.approx([18.0, 59.3, 0.0, 18.1, 59.31, 0.0])
    payload = json.loads((package.path / derived.path).read_text())
    assert payload == json.loads((again.path / again.artifacts[1].path).read_text())
    assert "crs" not in payload
    features = {f["id"]: f for f in payload["features"]}
    assert features["vehicle-1"]["geometry"]["coordinates"] == pytest.approx(
        [18.0, 59.3, 0.0], abs=1e-9
    )
    assert features["vehicle-1"]["properties"]["speed"] == 7.5
    assert features["vehicle-1"]["properties"]["speed_unit"] == "m/s"
    assert features["vehicle-2"]["properties"]["speed"] is None
    assert features["vehicle-2"]["properties"]["bearing_unit"] == "degrees"


def test_shortcut_sets_default_mode(monkeypatch):
    seen = {}

    def fake_fetch(**kwargs):
        seen["requested_modes"] = kwargs["requested_modes"]
        return TransportProviderResult()

    module = importlib.import_module("dtcc_core.datasets.transit_vehicles")
    monkeypatch.setattr(module, "fetch_trafiklab_gtfs_vehicles", fake_fetch)

    datasets.buses(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
    )

    assert seen["requested_modes"] == ("bus",)


def test_shortcut_result_records_dataset_and_default_modes(monkeypatch):
    def fake_fetch(**kwargs):
        return TransportProviderResult(
            records=[
                VehicleRecord(
                    vehicle_id="vehicle-1",
                    lon=18.0,
                    lat=59.3,
                    provider="trafiklab",
                    mode="bus",
                )
            ],
            metadata={"provider": "trafiklab", "operators": ["sl"]},
        )

    module = importlib.import_module("dtcc_core.datasets.transit_vehicles")
    monkeypatch.setattr(module, "fetch_trafiklab_gtfs_vehicles", fake_fetch)

    vehicles = datasets.buses(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
    )

    assert vehicles.attributes["dataset"] == "buses"
    assert vehicles.attributes["default_modes"] == ["bus"]
    assert vehicles.attributes["modes"] == ["bus"]


def test_shortcut_rejects_conflicting_modes():
    with pytest.raises(ValueError):
        datasets.buses(
            bounds=(17.9, 59.2, 18.2, 59.4),
            crs="EPSG:4326",
            provider="trafiklab",
            modes=("tram",),
        )


def test_invalid_provider_fails_validation():
    with pytest.raises(ValidationError, match="provider"):
        TransitVehiclesArgs(
            bounds=(17.9, 59.2, 18.2, 59.4),
            provider="not-a-provider",
        )


def test_auto_provider_unsupported_region_degrades():
    vehicles = datasets.transit_vehicles(
        bounds=(0.0, 0.0, 1.0, 1.0),
        crs="EPSG:4326",
        provider="auto",
    )

    assert isinstance(vehicles, VehicleCollection)
    assert len(vehicles.vehicles()) == 0
    assert vehicles.attributes["partial_result"] is True
    assert vehicles.attributes["upstream_errors"][0]["failure_class"] == (
        "unsupported_region"
    )


def test_auto_provider_unsupported_region_strict_raises():
    with pytest.raises(DatasetUpstreamError) as exc:
        datasets.transit_vehicles(
            bounds=(0.0, 0.0, 1.0, 1.0),
            crs="EPSG:4326",
            provider="auto",
            strict_live=True,
        )

    assert exc.value.failure_class == "unsupported_region"


def test_missing_trafiklab_key_degrades(monkeypatch):
    monkeypatch.delenv("TRAFIKLAB_API_KEY", raising=False)
    monkeypatch.delenv("SAMTRAFIKEN_API_KEY", raising=False)

    vehicles = datasets.transit_vehicles(
        bounds=(17.9, 59.2, 18.2, 59.4),
        crs="EPSG:4326",
        provider="trafiklab",
        modes=("bus",),
    )

    assert isinstance(vehicles, VehicleCollection)
    assert len(vehicles.vehicles()) == 0
    assert vehicles.attributes["partial_result"] is True
    assert vehicles.attributes["upstream_error_count"] == 1
    assert "TRAFIKLAB_API_KEY" in vehicles.info(print=False)


def test_missing_vasttrafik_credentials_degrades(monkeypatch):
    monkeypatch.delenv("VASTTRAFIK_AUTHENTICATION_KEY", raising=False)

    vehicles = datasets.buses(
        bounds=(11.9, 57.6, 12.1, 57.8),
        crs="EPSG:4326",
        provider="vasttrafik",
    )

    assert isinstance(vehicles, VehicleCollection)
    assert len(vehicles.vehicles()) == 0
    assert vehicles.attributes["partial_result"] is True
    assert vehicles.attributes["upstream_error_count"] == 1
    assert "VASTTRAFIK_AUTHENTICATION_KEY" in vehicles.info(print=False)


def test_missing_vasttrafik_credentials_strict_raises(monkeypatch):
    monkeypatch.delenv("VASTTRAFIK_AUTHENTICATION_KEY", raising=False)

    with pytest.raises(DatasetUpstreamError) as exc:
        datasets.buses(
            bounds=(11.9, 57.6, 12.1, 57.8),
            crs="EPSG:4326",
            provider="vasttrafik",
            strict_live=True,
        )

    assert exc.value.failure_class == "configuration"
    assert "VASTTRAFIK_AUTHENTICATION_KEY" in exc.value.message


def test_vasttrafik_portal_credential_names_are_used():
    seen = {}

    def fake_post(url, data=None, headers=None, auth=None, timeout=None):
        seen["headers"] = headers
        seen["auth"] = auth

        class Response:
            def raise_for_status(self):
                pass

            def json(self):
                return {"access_token": "token"}

        return Response()

    fake_requests = type(
        "Requests",
        (),
        {"post": staticmethod(fake_post)},
    )

    module = importlib.import_module("dtcc_core.datasets.transport.vasttrafik")
    module._fetch_token(
        fake_requests,
        authentication_key=module._resolve_authentication_key(
            "Authorization: Basic copied-from-portal"
        ),
        timeout_s=1.0,
    )

    assert seen["headers"] == {"Authorization": "Basic copied-from-portal"}
    assert seen["auth"] is None


def test_vasttrafik_v4_positions_are_parsed():
    module = importlib.import_module("dtcc_core.datasets.transport.vasttrafik")

    records = module._parse_positions(
        [
            {
                "detailsReference": "journey-1",
                "line": {
                    "name": "16",
                    "detailName": "Rosa Express",
                    "transportMode": "bus",
                },
                "name": "16",
                "direction": "Sahlgrenska",
                "latitude": 57.7,
                "longitude": 11.98,
            }
        ]
    )

    assert len(records) == 1
    assert records[0].vehicle_id == "journey-1"
    assert records[0].mode == "bus"
    assert records[0].line == "16"
    assert records[0].destination == "Sahlgrenska"


def test_trafiklab_gtfs_rt_vehicle_position_payload_is_parsed():
    from google.transit import gtfs_realtime_pb2

    module = importlib.import_module("dtcc_core.datasets.transport.trafiklab_gtfs")

    feed = gtfs_realtime_pb2.FeedMessage()
    feed.header.gtfs_realtime_version = "2.0"
    feed.header.timestamp = 1_735_689_600
    entity = feed.entity.add()
    entity.id = "entity-1"
    vehicle = entity.vehicle
    vehicle.trip.route_id = "route-1"
    vehicle.trip.trip_id = "trip-1"
    vehicle.vehicle.id = "vehicle-1"
    vehicle.position.latitude = 59.3
    vehicle.position.longitude = 18.0
    vehicle.position.speed = 7.5
    vehicle.position.bearing = 90.0
    vehicle.timestamp = 1_735_689_660

    records = module._parse_vehicle_positions(
        feed.SerializeToString(),
        operator="sl",
        route_metadata={
            "route-1": {
                "route_type": "3",
                "mode": "bus",
                "line": "1",
                "route_short_name": "1",
                "route_long_name": "Centralen",
            }
        },
    )

    assert len(records) == 1
    assert records[0].provider == "trafiklab"
    assert records[0].vehicle_id == "vehicle-1"
    assert records[0].trip_id == "trip-1"
    assert records[0].mode == "bus"
    assert records[0].line == "1"
    assert records[0].timestamp == "2025-01-01T00:01:00+00:00"
    assert records[0].speed == pytest.approx(7.5)
    assert records[0].bearing == pytest.approx(90.0)


def test_trafiklab_static_route_metadata_normalizes_modes():
    module = importlib.import_module("dtcc_core.datasets.transport.trafiklab_gtfs")

    routes = module._read_routes_csv(
        "route_id,route_short_name,route_long_name,route_type,route_color,"
        "route_text_color\n"
        "bus-1,1,Centralen,3,0055aa,ffffff\n"
        "tram-1,7,Spårvagn,0,aa5500,000000\n"
    )

    assert routes["bus-1"]["mode"] == "bus"
    assert routes["bus-1"]["line"] == "1"
    assert routes["tram-1"]["mode"] == "tram"


def test_vasttrafik_positions_403_explains_subscription(monkeypatch):
    import requests

    module = importlib.import_module("dtcc_core.datasets.transport.vasttrafik")
    response = requests.Response()
    response.status_code = 403
    monkeypatch.setattr(requests, "get", lambda url, **kwargs: response)

    error = _isolated_upstream_error(
        _vasttrafik_fetches(module, requests, "s3cr3t")["positions"], "s3cr3t"
    )

    assert error.status_code == 403
    assert "Planera Resa v4" in error.message
    assert "Subscribe" in error.message


def test_missing_trafiklab_key_strict_raises(monkeypatch):
    monkeypatch.delenv("TRAFIKLAB_API_KEY", raising=False)
    monkeypatch.delenv("SAMTRAFIKEN_API_KEY", raising=False)

    with pytest.raises(DatasetUpstreamError):
        datasets.transit_vehicles(
            bounds=(17.9, 59.2, 18.2, 59.4),
            crs="EPSG:4326",
            provider="trafiklab",
            modes=("bus",),
            strict_live=True,
        )


def _isolated_upstream_error(fetch, secret):
    """Fail ``fetch`` alone, then inside a caller's handler; return the first error.

    Neither traceback may show ``secret`` or the exception the caller is handling.
    """
    with pytest.raises(DatasetUpstreamError) as alone:
        fetch()
    assert alone.value.__cause__ is None
    assert alone.value.__context__ is None

    try:
        raise RuntimeError("caller-secret")
    except RuntimeError:
        with pytest.raises(DatasetUpstreamError) as nested:
            fetch()

    for error in (alone.value, nested.value):
        rendered = "".join(traceback.format_exception(error))
        assert secret not in rendered
        assert "caller-secret" not in rendered
    return alone.value


@pytest.mark.parametrize("fetch", ["_fetch_realtime_payload", "_fetch_route_metadata"])
def test_trafiklab_request_errors_do_not_expose_the_api_key(
    fetch, tmp_path, monkeypatch
):
    import requests

    module = importlib.import_module("dtcc_core.datasets.transport.trafiklab_gtfs")
    monkeypatch.setattr(
        module, "_cached_routes_path", lambda operator, feed: tmp_path / "routes.csv"
    )

    secret = "s3cr3t-key"

    def get(url, params=None, timeout=None):
        assert params == {"key": secret}
        prepared = requests.Request("GET", url, params=params).prepare()
        response = requests.Response()
        response.status_code = 403
        response.url = prepared.url
        response.reason = "Forbidden"
        return response

    monkeypatch.setattr(requests, "get", get)

    error = _isolated_upstream_error(
        lambda: getattr(module, fetch)(
            requests, operator="sl", feed="sl", api_key=secret, timeout_s=1.0
        ),
        secret,
    )

    assert error.status_code == 403
    assert "key=REDACTED" in str(error)


def test_trafiklab_certificate_failure_is_not_transient(tmp_path, monkeypatch):
    import requests

    from tests.datasets.live.live_policy import is_transient_live_failure

    module = importlib.import_module("dtcc_core.datasets.transport.trafiklab_gtfs")

    def get(url, params=None, timeout=None):
        raise requests.exceptions.SSLError("certificate verify failed")

    monkeypatch.setattr(requests, "get", get)

    with pytest.raises(DatasetUpstreamError) as exc:
        module._fetch_realtime_payload(
            requests, operator="sl", feed="sl", api_key="key", timeout_s=1.0
        )

    assert exc.value.failure_class == "tls"
    assert not exc.value.is_transient
    assert not is_transient_live_failure(exc.value)


def _vasttrafik_fetches(module, requests, secret):
    """Call each Västtrafik request helper with ``secret`` as its credential."""
    return {
        "token": lambda: module._fetch_token(
            requests, authentication_key=secret, timeout_s=1.0
        ),
        "positions": lambda: module._fetch_positions(
            requests,
            token=secret,
            bounds_wgs84=(11.9, 57.6, 12.1, 57.8),
            requested_modes=("bus",),
            timeout_s=1.0,
        ),
    }


@pytest.mark.parametrize("fetch", ["token", "positions"])
@pytest.mark.parametrize(
    "separator, error_name",
    [("\n", "InvalidHeader"), ("\u2019", "UnicodeEncodeError")],
    ids=["newline", "non_latin1"],
)
def test_vasttrafik_request_errors_do_not_expose_the_credential(
    fetch, separator, error_name, monkeypatch
):
    import requests

    module = importlib.import_module("dtcc_core.datasets.transport.vasttrafik")
    # Both header values are rejected before a plain HTTP connection is opened,
    # and the resulting exception holds the value.
    monkeypatch.setattr(module, "TOKEN_URL", "http://vasttrafik.invalid/token")
    monkeypatch.setattr(module, "POSITIONS_URL", "http://vasttrafik.invalid/positions")
    secret = "s3cr3t-credential"

    error = _isolated_upstream_error(
        _vasttrafik_fetches(module, requests, f"fake{separator}{secret}")[fetch],
        secret,
    )

    assert error_name in str(error)
    assert error.failure_class == "request"


def test_vasttrafik_strict_failure_does_not_expose_the_key(monkeypatch):
    monkeypatch.delenv("VASTTRAFIK_AUTHENTICATION_KEY", raising=False)
    module = importlib.import_module("dtcc_core.datasets.transport.vasttrafik")

    with pytest.raises(DatasetUpstreamError) as exc:
        module.fetch_vasttrafik_vehicles(
            dataset_name="transit_vehicles",
            bounds_wgs84=(11.9, 57.6, 12.1, 57.8),
            requested_modes=("bus",),
            authentication_key="fake\ns3cr3t-credential",
            timeout_s=1.0,
            include_unknown_modes=False,
            strict_live=True,
        )

    assert "s3cr3t-credential" not in "".join(traceback.format_exception(exc.value))
