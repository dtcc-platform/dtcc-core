from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import httpx2
import pytest
from shapely.geometry import box, mapping

from dtcc_core import datasets
from dtcc_core.datasets.dataset import DatasetUpstreamError
from dtcc_core.io import Timeout, http_client
from dtcc_core.io.data import urban_atlas
from dtcc_core.model import Bounds, Landuse, LanduseClasses

BOUNDS = Bounds(0.0, 0.0, 100.0, 100.0)


def _feature(code, label, geometry):
    return {
        "type": "Feature",
        "properties": {"code_2012": code, "class_2012": label, "fua_name": "Göteborg"},
        "geometry": mapping(geometry),
    }


@pytest.fixture
def serve(monkeypatch, tmp_path):
    """Run the shared client against an in-memory EEA endpoint."""
    monkeypatch.setattr(urban_atlas, "cache_dir", tmp_path)

    def install(handler, **overrides):
        clients = []

        def create(**options):
            assert options["timeout"] == Timeout(
                connect=urban_atlas.URBAN_ATLAS_CONNECT_TIMEOUT_SECONDS,
                read=urban_atlas.URBAN_ATLAS_READ_TIMEOUT_SECONDS,
            )
            assert options["trust_env"] and options["retries"] == 0
            client = http_client(**options, **overrides)
            client._backend._client = httpx2.Client(
                transport=httpx2.MockTransport(handler)
            )
            clients.append(client)
            return client

        monkeypatch.setattr(urban_atlas, "http_client", create)
        return clients

    return install


@pytest.fixture
def fake_service(serve):
    """Serve three pages of non-road features and one road feature."""
    calls = []
    # Keyed by record offset. The service returns fewer records than requested
    # (its own maxRecordCount), so the second page starts at offset 1.
    pages = {
        0: {
            "features": [
                _feature("11210", "Discontinuous dense urban fabric", box(0, 0, 50, 50))
            ],
            "properties": {"exceededTransferLimit": True},
        },
        1: {"features": [_feature("14100", "Green urban areas", box(50, 0, 150, 50))]},
    }
    road = {"features": [_feature("12220", "Other roads", box(-500, 50, 500, 60))]}

    def handler(request):
        params = request.url.params
        calls.append(dict(params))
        if params["where"].endswith("= '12220'"):
            return httpx2.Response(200, json=road)
        return httpx2.Response(200, json=pages[int(params["resultOffset"])])

    serve(handler)
    return calls


def test_download_paginates_clips_and_fetches_road_separately(fake_service):
    gdf = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert gdf["ua_code"].tolist() == ["11210", "14100", "12220"]
    assert gdf.crs.to_epsg() == 3006
    # Everything is clipped to the requested bounds.
    assert gdf.total_bounds.tolist() == [0.0, 0.0, 100.0, 60.0]
    assert gdf.area.tolist() == pytest.approx([2500.0, 2500.0, 1000.0])

    non_road = [c for c in fake_service if c["where"].endswith("<> '12220'")]
    road = [c for c in fake_service if c["where"].endswith("= '12220'")]
    assert [c["resultOffset"] for c in non_road] == ["0", "1"]
    assert "maxAllowableOffset" not in non_road[0]
    assert (
        float(road[0]["maxAllowableOffset"]) == urban_atlas.URBAN_ATLAS_ROAD_SIMPLIFY_M
    )
    assert non_road[0]["inSR"] == "3006" and non_road[0]["outSR"] == "3006"


def test_download_uses_cache_on_second_call(fake_service, monkeypatch):
    urban_atlas.download_urban_atlas_geodataframe(BOUNDS)
    call_count = len(fake_service)
    monkeypatch.setattr(
        urban_atlas,
        "http_client",
        lambda **kw: pytest.fail("cache hit opened a client"),
    )

    cached = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert len(fake_service) == call_count
    assert cached["ua_code"].tolist() == ["11210", "14100", "12220"]


def test_download_urban_atlas_returns_landuse_with_codes(fake_service):
    landuse = urban_atlas.download_urban_atlas(BOUNDS)

    assert isinstance(landuse, Landuse)
    assert len(landuse.surfaces) == 3
    assert landuse.landuses == [
        LanduseClasses.URBAN,
        LanduseClasses.GRASS,
        LanduseClasses.ROAD,
    ]
    assert landuse.attributes["ua_code"] == ["11210", "14100", "12220"]
    assert landuse.attributes["ua_class"][1] == "Green urban areas"
    assert landuse.attributes["fua_name"] == ["Göteborg"] * 3
    assert landuse.attributes["year"] == 2012
    assert "Copernicus" in landuse.attributes["attribution"]


def test_landuse_keeps_holes():
    import geopandas as gpd

    block = box(0, 0, 10, 10).difference(box(4, 4, 6, 6))
    gdf = gpd.GeoDataFrame(
        [
            {
                "ua_code": "11100",
                "ua_class": "Continuous urban fabric",
                "fua_name": "X",
                "geometry": block,
            }
        ],
        crs="EPSG:3006",
    )

    landuse = urban_atlas.landuse_from_urban_atlas(gdf)

    assert landuse.landuses == [LanduseClasses.HEAVY_URBAN]
    assert len(landuse.surfaces[0].holes) == 1


def test_every_urban_atlas_class_is_mapped():
    assert len(urban_atlas.URBAN_ATLAS_LANDUSE_MAP) == 27
    assert LanduseClasses.UNKNOWN not in urban_atlas.URBAN_ATLAS_LANDUSE_MAP.values()


def test_empty_area_warns(monkeypatch, serve):
    warnings = []
    serve(lambda req: httpx2.Response(200, json={"features": []}))
    monkeypatch.setattr(urban_atlas, "warning", warnings.append)

    gdf = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert len(gdf) == 0
    assert "Functional Urban Areas" in warnings[0]


@pytest.mark.parametrize(
    "reply, failure_class, status_code",
    [
        (
            httpx2.Response(200, json={"error": {"code": 500, "message": "boom"}}),
            "http_5xx",
            500,
        ),
        (
            httpx2.Response(200, json={"error": {"code": 400, "message": "bad where"}}),
            "invalid_payload",
            400,
        ),
        (httpx2.ReadTimeout("read timed out"), "timeout", None),
        (httpx2.ConnectError("no route"), "connection", None),
        (httpx2.Response(503), "http_5xx", 503),
        (httpx2.Response(404), "http_4xx", 404),
        (httpx2.Response(200, content=b"bad"), "invalid_json", 200),
        (
            httpx2.Response(200, json={"type": "FeatureCollection"}),
            "invalid_payload",
            None,
        ),
        (httpx2.Response(200, json=[]), "invalid_payload", None),
        (
            httpx2.Response(
                200, json={"features": [{"properties": {}, "geometry": {}}]}
            ),
            "invalid_payload",
            None,
        ),
        (
            httpx2.Response(
                200,
                json={
                    "features": [
                        {"properties": {"code_2012": "11100"}, "geometry": None}
                    ]
                },
            ),
            "invalid_payload",
            None,
        ),
    ],
)
def test_upstream_failures_raise_typed_errors_and_are_not_cached(
    serve, tmp_path, reply, failure_class, status_code
):
    def handler(request):
        if isinstance(reply, Exception):
            raise reply
        return reply

    serve(handler)
    with pytest.raises(DatasetUpstreamError) as error:
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert error.value.dataset == "urban_atlas"
    assert error.value.failure_class == failure_class
    assert error.value.status_code == status_code
    assert list(tmp_path.rglob("*.gpkg")) == []


def test_empty_page_with_more_results_is_an_upstream_error(serve, tmp_path):
    page = {"features": [], "exceededTransferLimit": True}
    serve(lambda req: httpx2.Response(200, json=page))

    with pytest.raises(DatasetUpstreamError, match="empty page") as error:
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert error.value.failure_class == "invalid_payload"
    assert list(tmp_path.rglob("*.gpkg")) == []


def test_clipping_drops_lines_left_by_geometry_repair():
    # The spike from (1, 2) to (1, 3) becomes a LineString after make_valid.
    spike = {
        "type": "Polygon",
        "coordinates": [
            [[0, 0], [2, 0], [2, 2], [1, 2], [1, 3], [1, 2], [0, 2], [0, 0]]
        ],
    }

    clipped = urban_atlas._clip_polygon(spike, box(0, 0, 4, 4))

    assert clipped.geom_type in ("Polygon", "MultiPolygon")
    assert clipped.area == pytest.approx(4.0)


def test_paging_stops_after_the_page_limit(monkeypatch, serve):
    monkeypatch.setattr(urban_atlas, "URBAN_ATLAS_MAX_PAGES", 3)
    page = {
        "features": [_feature("11100", "X", box(0, 0, 1, 1))],
        "exceededTransferLimit": True,
    }
    calls = []
    serve(lambda req: calls.append(req) or httpx2.Response(200, json=page))

    with pytest.raises(DatasetUpstreamError, match="after 3 pages") as error:
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    assert error.value.failure_class == "invalid_payload"
    assert len(calls) == 3


def test_nearby_bounds_do_not_share_a_cache_entry(fake_service):
    # These round to the same whole metres; the cached clip must not be reused.
    first = urban_atlas.download_urban_atlas_geodataframe(Bounds(0.0, 0.0, 99.6, 100.0))
    calls = len(fake_service)

    second = urban_atlas.download_urban_atlas_geodataframe(
        Bounds(0.0, 0.0, 100.4, 100.0)
    )

    assert len(fake_service) > calls
    assert first.total_bounds[2] == pytest.approx(99.6)
    assert second.total_bounds[2] == pytest.approx(100.4)


def test_empty_result_round_trips_through_the_cache(monkeypatch, serve):
    serve(lambda req: httpx2.Response(200, json={"features": []}))
    urban_atlas.download_urban_atlas_geodataframe(BOUNDS)
    monkeypatch.setattr(
        urban_atlas, "http_client", lambda **kw: pytest.fail("cache not used")
    )

    cached = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)
    landuse = urban_atlas.landuse_from_urban_atlas(cached)

    assert len(cached) == 0
    assert list(cached.columns) == urban_atlas.URBAN_ATLAS_COLUMNS
    assert landuse.surfaces == [] and landuse.attributes["ua_code"] == []


def test_landuse_records_requested_bounds(fake_service):
    landuse = urban_atlas.download_urban_atlas(BOUNDS)

    assert landuse.attributes["requested_bounds"] == [0.0, 0.0, 100.0, 100.0]


def test_bounds_accept_four_or_six_values():
    assert urban_atlas._ensure_bounds([0, 1, 2, 3]).tuple == (0, 1, 2, 3)
    assert urban_atlas._ensure_bounds([0, 1, -5, 2, 3, 50]).tuple == (0, 1, 2, 3)
    with pytest.raises(ValueError, match="got 5 values"):
        urban_atlas._ensure_bounds([0, 1, 2, 3, 4])


def test_unsupported_year_raises():
    with pytest.raises(ValueError, match="Unsupported Urban Atlas year"):
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS, year=2021)


@pytest.mark.parametrize(
    "geometry",
    [
        {"type": "Polygon", "coordinates": [[["bad", "value"]] * 4]},
        {"type": "Point", "coordinates": [1, 2]},
        {"type": "MultiPolygon", "coordinates": [[]]},
    ],
)
def test_invalid_road_geometry_discards_the_download(serve, tmp_path, geometry):
    def handler(request):
        feature = _feature("11100", "X", box(0, 0, 1, 1))
        if request.url.params["where"].endswith("= '12220'"):
            feature["geometry"] = geometry
        return httpx2.Response(200, json={"features": [feature]})

    serve(handler)
    with pytest.raises(DatasetUpstreamError) as exc:
        datasets.urban_atlas(bounds=BOUNDS.tuple, strict_live=True)
    assert exc.value.failure_class == "invalid_payload"
    result = datasets.urban_atlas(bounds=BOUNDS.tuple)
    assert not result.surfaces and result.attributes["partial_result"]
    assert not list(tmp_path.rglob("*.gpkg"))


def test_shared_download_budget_spans_both_queries(serve, tmp_path):
    payload = b'{"features":[]}'
    clients = serve(
        lambda req: httpx2.Response(200, content=payload),
        max_download_bytes=len(payload),
    )
    with pytest.raises(DatasetUpstreamError) as error:
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS)
    assert error.value.failure_class == "resource_limit"
    assert len(clients) == 1 and clients[0].counters.logical_requests == 2
    assert not list(tmp_path.rglob("*.gpkg"))


def test_concurrent_cache_publication(fake_service, monkeypatch):
    barrier = Barrier(2, timeout=10)
    replace = urban_atlas.os.replace

    def publish(source, target):
        barrier.wait()
        replace(source, target)

    monkeypatch.setattr(urban_atlas.os, "replace", publish)
    with ThreadPoolExecutor(2) as pool:
        frames = list(
            pool.map(urban_atlas.download_urban_atlas_geodataframe, [BOUNDS, BOUNDS])
        )
    cached = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)
    assert all(frame.equals(cached) for frame in frames)


def test_failed_refresh_preserves_existing_cache(fake_service, monkeypatch, tmp_path):
    good = urban_atlas.download_urban_atlas_geodataframe(BOUNDS)

    def fail_write(frame, path, **options):
        Path(path).write_bytes(b"incomplete")
        raise OSError("write failed")

    monkeypatch.setattr(type(good), "to_file", fail_write)
    with pytest.raises(OSError, match="write failed"):
        urban_atlas.download_urban_atlas_geodataframe(BOUNDS, use_cache=False)
    assert good.equals(urban_atlas.download_urban_atlas_geodataframe(BOUNDS))
    assert len(list(tmp_path.rglob("*.gpkg"))) == 1
