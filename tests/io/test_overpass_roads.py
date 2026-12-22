import os
import time
from urllib.parse import urlparse

import geopandas as gpd
import pytest

from dtcc_core.io.data import overpass, wrapper
from dtcc_core.model import Bounds


def test_overpass_failover_does_not_warn_when_fallback_succeeds(monkeypatch):
    warnings = []

    class Response:
        def __init__(self, status_code, payload=None):
            self.status_code = status_code
            self._payload = payload or {}

        def json(self):
            return self._payload

    class Session:
        def __init__(self):
            self.responses = [
                Response(406),
                Response(200, {"elements": []}),
            ]

        def post(self, endpoint, data, timeout):
            return self.responses.pop(0)

    session = Session()
    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", ["endpoint-1", "endpoint-2"])
    monkeypatch.setattr(overpass, "create_retry_session", lambda: session)
    monkeypatch.setattr(overpass, "warning", lambda message: warnings.append(message))

    data = overpass.query_overpass_with_failover("[out:json];")

    assert data["elements"] == []
    assert data[overpass.OVERPASS_ENDPOINT_METADATA_KEY] == "endpoint-2"
    assert warnings == []


def test_overpass_uses_bounded_connect_and_read_timeouts(monkeypatch):
    timeouts = []

    class Response:
        status_code = 200

        def json(self):
            return {"elements": []}

    class Session:
        def post(self, endpoint, data, timeout):
            timeouts.append(timeout)
            return Response()

    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", ["endpoint-1"])
    monkeypatch.setattr(overpass, "create_retry_session", lambda: Session())

    data = overpass.query_overpass_with_failover(
        "[out:json];",
        connect_timeout=2.5,
        read_timeout=7.5,
    )

    assert data["elements"] == []
    assert timeouts == [(2.5, 7.5)]


def _slow_server_session(seconds_to_answer, timeouts):
    """Fake session whose server answers after ``seconds_to_answer``."""
    import requests

    class Response:
        status_code = 200

        def json(self):
            return {"elements": []}

    class Session:
        def post(self, endpoint, data, timeout):
            timeouts.append(timeout)
            if timeout[1] < seconds_to_answer:
                raise requests.exceptions.ReadTimeout("Read timed out.")
            return Response()

    return Session()


def test_overpass_waits_for_a_server_slower_than_30_seconds(monkeypatch):
    timeouts = []
    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", ["endpoint-1"])
    monkeypatch.setattr(overpass, "OVERPASS_READ_TIMEOUT_SECONDS", None)
    monkeypatch.setattr(
        overpass, "create_retry_session", lambda: _slow_server_session(43, timeouts)
    )

    data = overpass.query_overpass_with_failover(
        f"[out:json][timeout:{overpass.OVERPASS_SERVER_TIMEOUT_SECONDS}];node(1);out;"
    )

    assert data["elements"] == []
    assert len(timeouts) == 1


@pytest.mark.parametrize(
    "query, server_timeout",
    [
        ("[out:json][timeout:25];node(1);out;", 25),
        ("[out:json] [ timeout : 120 ];node(1);out;", 120),
        ("[out:json];node(1);out;", 180),  # Overpass server default
        # Overpass reads settings only from the statement that starts the query.
        ("/* formerly [timeout:1] */ [out:json][timeout:120];node(1);out;", 120),
        ("// was [timeout:1]\n[out:json][timeout:120];node(1);out;", 120),
        ("\n    [out:json][timeout:25];\n    node(1);out;", 25),
        ('[out:json];node["note"="[timeout:5]"];out;', 180),
        ("[out:json] /* long query */ [timeout:600];node(1);out;", 600),
    ],
)
def test_overpass_read_timeout_follows_query_timeout(
    monkeypatch, query, server_timeout
):
    monkeypatch.setattr(overpass, "OVERPASS_READ_TIMEOUT_SECONDS", None)
    monkeypatch.setattr(overpass, "OVERPASS_QUEUE_ALLOWANCE_SECONDS", 60.0)

    assert overpass._overpass_read_timeout(query) == server_timeout + 60.0


def test_overpass_read_timeout_of_a_query_without_settings_is_quick(monkeypatch):
    # Leading whitespace with no settings statement must not make the match
    # backtrack through every way of splitting the whitespace.
    monkeypatch.setattr(overpass, "OVERPASS_READ_TIMEOUT_SECONDS", None)
    monkeypatch.setattr(overpass, "OVERPASS_QUEUE_ALLOWANCE_SECONDS", 60.0)
    query = "\n" + "  \n" * 200 + "node(1);out;"

    started = time.perf_counter()
    assert overpass._overpass_read_timeout(query) == 180 + 60.0
    assert time.perf_counter() - started < 1.0


def test_overpass_read_timeout_environment_override_is_kept(monkeypatch):
    timeouts = []
    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", ["endpoint-1"])
    monkeypatch.setattr(overpass, "OVERPASS_READ_TIMEOUT_SECONDS", 12.0)
    monkeypatch.setattr(
        overpass, "create_retry_session", lambda: _slow_server_session(0, timeouts)
    )

    overpass.query_overpass_with_failover("[out:json][timeout:25];node(1);out;")

    assert timeouts == [(overpass.OVERPASS_CONNECT_TIMEOUT_SECONDS, 12.0)]


def test_overpass_endpoints_are_distinct_servers():
    hosts = [urlparse(endpoint).hostname for endpoint in overpass.OVERPASS_ENDPOINTS]

    assert len(hosts) == len(set(hosts))
    # DNS alias of overpass.private.coffee.
    assert "overpass.kumi.systems" not in hosts


class _FakeClock:
    """Stands in for the ``time`` module so tests never really wait."""

    def __init__(self):
        self.now = 0.0
        self.sleeps = []

    def monotonic(self):
        return self.now

    def sleep(self, seconds):
        self.sleeps.append(seconds)
        self.now += seconds


def _scripted_session(clock, answers, posts):
    """Fake session that answers each endpoint from a script.

    ``answers`` maps an endpoint to a list of ``(status, seconds)`` pairs,
    ``(status, seconds, headers)`` triples, or ``"timeout"`` for a read timeout
    that uses the whole read timeout, taken in order.
    """
    import requests

    class Response:
        def __init__(self, status_code, headers):
            self.status_code = status_code
            self.headers = headers

        def json(self):
            return {"elements": []}

    class Session:
        def post(self, endpoint, data, timeout):
            posts.append(endpoint)
            answer = answers[endpoint].pop(0)
            if answer == "timeout":
                clock.now += timeout[1]
                raise requests.exceptions.ReadTimeout("Read timed out.")
            status, seconds, *headers = answer
            clock.now += seconds
            return Response(status, headers[0] if headers else {})

    return Session()


def _install_scripted_session(monkeypatch, answers):
    clock = _FakeClock()
    posts = []
    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", list(answers))
    monkeypatch.setattr(overpass, "OVERPASS_RETRIES", 2)
    monkeypatch.setattr(overpass, "OVERPASS_QUICK_FAILURE_SECONDS", 10.0)
    monkeypatch.setattr(overpass, "time", clock)
    monkeypatch.setattr(
        overpass,
        "create_retry_session",
        lambda: _scripted_session(clock, answers, posts),
    )
    return clock, posts


def test_overpass_retries_a_quick_502_on_the_same_endpoint(monkeypatch):
    clock, posts = _install_scripted_session(
        monkeypatch,
        {"endpoint-1": [(502, 0.3), (200, 42.8)], "endpoint-2": []},
    )

    data = overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert data[overpass.OVERPASS_ENDPOINT_METADATA_KEY] == "endpoint-1"
    assert posts == ["endpoint-1", "endpoint-1"]
    assert clock.sleeps == [1.0]


@pytest.mark.parametrize(
    "first_answer",
    [(504, 80.0), "timeout"],
    ids=["slow 504", "read timeout"],
)
def test_overpass_moves_on_after_a_slow_failure(monkeypatch, first_answer):
    clock, posts = _install_scripted_session(
        monkeypatch,
        {"endpoint-1": [first_answer], "endpoint-2": [(200, 1.0)]},
    )

    data = overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert data[overpass.OVERPASS_ENDPOINT_METADATA_KEY] == "endpoint-2"
    assert posts == ["endpoint-1", "endpoint-2"]
    assert clock.sleeps == []


def test_overpass_gives_up_after_the_retry_limit(monkeypatch):
    clock, posts = _install_scripted_session(
        monkeypatch,
        {"endpoint-1": [(502, 0.3)] * 3, "endpoint-2": [(429, 0.2)] * 3},
    )

    with pytest.raises(RuntimeError, match="HTTP 429"):
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert posts == ["endpoint-1"] * 3 + ["endpoint-2"] * 3
    assert clock.sleeps == [1.0, 2.0, 1.0, 2.0]


def test_overpass_honours_a_short_retry_after(monkeypatch):
    clock, posts = _install_scripted_session(
        monkeypatch,
        {
            "endpoint-1": [(429, 0.2, {"Retry-After": "5"}), (200, 3.0)],
            "endpoint-2": [],
        },
    )

    data = overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert data[overpass.OVERPASS_ENDPOINT_METADATA_KEY] == "endpoint-1"
    assert posts == ["endpoint-1", "endpoint-1"]
    assert clock.sleeps == [5.0]


def test_overpass_moves_on_when_retry_after_exceeds_the_cap(monkeypatch):
    monkeypatch.setattr(overpass, "OVERPASS_RETRY_AFTER_CAP_SECONDS", 10.0)
    clock, posts = _install_scripted_session(
        monkeypatch,
        {
            "endpoint-1": [(503, 0.2, {"Retry-After": "120"})],
            "endpoint-2": [(502, 0.2)] * 3,
        },
    )

    with pytest.raises(RuntimeError) as info:
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert posts == ["endpoint-1"] + ["endpoint-2"] * 3
    assert clock.sleeps == [1.0, 2.0]
    assert "- endpoint-1: HTTP 503 (asked to retry after 120s)" in str(info.value)


@pytest.mark.parametrize(
    "header, expected",
    [
        ("7", 7.0),
        ("Wed, 21 Oct 2015 07:28:00 GMT", 0.0),  # a date in the past
        ("soon", None),
        ("\u00b2", None),  # a digit that float() does not accept
        ("Sun Nov  6 08:49:37 1994", 0.0),  # obsolete asctime form, in UTC
        (None, None),
    ],
)
def test_overpass_reads_retry_after_seconds_and_dates(header, expected):
    class Response:
        headers = {} if header is None else {"Retry-After": header}

    assert overpass._retry_after_seconds(Response()) == expected


def test_overpass_retry_after_date_in_the_future_is_a_wait():
    from datetime import UTC, datetime, timedelta
    from email.utils import format_datetime

    class Response:
        headers = {
            "Retry-After": format_datetime(
                datetime.now(UTC) + timedelta(seconds=30), usegmt=True
            )
        }

    assert 25.0 < overpass._retry_after_seconds(Response()) <= 30.0


def test_overpass_stops_at_the_total_time_limit(monkeypatch):
    monkeypatch.setattr(overpass, "OVERPASS_FAILOVER_ALLOWANCE_SECONDS", 60.0)
    clock, posts = _install_scripted_session(
        monkeypatch,
        {"endpoint-1": [(504, 80.0)], "endpoint-2": ["timeout"]},
    )

    with pytest.raises(RuntimeError, match="Read timed out"):
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    # Read timeout 85 s plus 60 s: the second endpoint gets the 65 s left.
    assert posts == ["endpoint-1", "endpoint-2"]
    assert clock.now == pytest.approx(145.0)


def test_overpass_lists_endpoints_not_reached_in_time(monkeypatch):
    monkeypatch.setattr(overpass, "OVERPASS_FAILOVER_ALLOWANCE_SECONDS", 60.0)
    clock, posts = _install_scripted_session(
        monkeypatch,
        {
            "endpoint-1": ["timeout"],
            "endpoint-2": ["timeout"],
            "endpoint-3": [(200, 1.0)],
        },
    )

    with pytest.raises(RuntimeError) as info:
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert posts == ["endpoint-1", "endpoint-2"]
    assert "Not tried within the 145s time limit: endpoint-3" in str(info.value)


def test_overpass_does_not_start_a_request_with_under_a_second_left(monkeypatch):
    # An 85.5 s limit: the first endpoint's 85 s read timeout leaves 0.5 s.
    monkeypatch.setattr(overpass, "OVERPASS_FAILOVER_ALLOWANCE_SECONDS", 0.5)
    clock, posts = _install_scripted_session(
        monkeypatch,
        {"endpoint-1": ["timeout"], "endpoint-2": [(200, 0.1)]},
    )

    with pytest.raises(RuntimeError) as info:
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    assert posts == ["endpoint-1"]
    assert "Not tried within the 85.5s time limit: endpoint-2" in str(info.value)


def test_overpass_skips_a_retry_that_would_pass_the_time_limit(monkeypatch):
    # A 45 s limit: the 85 s read timeout minus 40 s.
    monkeypatch.setattr(overpass, "OVERPASS_FAILOVER_ALLOWANCE_SECONDS", -40.0)
    clock, posts = _install_scripted_session(
        monkeypatch,
        {
            "endpoint-1": [(504, 9.0)] * 3,
            "endpoint-2": [(502, 9.0, {"Retry-After": "10"}), (200, 1.0)],
        },
    )

    with pytest.raises(RuntimeError, match="HTTP 502"):
        overpass.query_overpass_with_failover("[out:json][timeout:25];")

    # The first endpoint uses 9 + 1 + 9 + 2 + 9 = 30 s. The second answers at
    # 39 s, and its 10 s Retry-After wait would end at 49 s, past the limit.
    assert posts == ["endpoint-1"] * 3 + ["endpoint-2"]
    assert clock.sleeps == [1.0, 2.0]


def test_overpass_session_leaves_retries_to_the_failover_loop():
    session = overpass.create_retry_session()

    assert session.get_adapter("https://example.org").max_retries.total == 0


def test_overpass_retry_session_sets_user_agent():
    session = overpass.create_retry_session()

    assert session.headers["User-Agent"] == overpass.OVERPASS_USER_AGENT
    assert session.headers["Accept"] == "application/json"


def test_overpass_roads_are_segmented_with_traffic_attributes(monkeypatch):
    def fake_query(query):
        assert f"[timeout:{overpass.OVERPASS_SERVER_TIMEOUT_SECONDS}]" in query
        return {
            overpass.OVERPASS_ENDPOINT_METADATA_KEY: "endpoint-2",
            "elements": [
                {"type": "node", "id": 1, "lat": 57.7000, "lon": 11.9700},
                {"type": "node", "id": 2, "lat": 57.7005, "lon": 11.9705},
                {"type": "node", "id": 3, "lat": 57.7010, "lon": 11.9710},
                {
                    "type": "way",
                    "id": 100,
                    "nodes": [1, 2, 3],
                    "tags": {
                        "highway": "residential",
                        "name": "Testgatan",
                        "lanes": "2",
                        "maxspeed": "30 mph",
                        "oneway": "-1",
                        "bridge": "yes",
                        "tunnel": "no",
                        "junction": "roundabout",
                        "surface": "asphalt",
                        "lit": "yes",
                        "sidewalk:left": "separate",
                        "cycleway:right": "track",
                        "width": "7",
                        "access": "destination",
                    },
                },
                {
                    "type": "node",
                    "id": 2,
                    "lat": 57.7005,
                    "lon": 11.9705,
                    "tags": {"highway": "crossing", "crossing": "marked"},
                },
            ],
        }

    monkeypatch.setattr(overpass, "query_overpass_with_failover", fake_query)

    roads = overpass.download_overpass_roads((319900.0, 6398900.0, 320100.0, 6399100.0))

    assert len(roads) == 2
    assert roads["osm_way_id"].tolist() == [100, 100]
    assert roads["osm_start_node_id"].tolist() == [3, 2]
    assert roads["osm_end_node_id"].tolist() == [2, 1]
    assert roads["segment_index"].tolist() == [0, 1]
    assert roads["highway"].tolist() == ["residential", "residential"]
    assert roads["name"].tolist() == ["Testgatan", "Testgatan"]
    assert roads["lanes"].tolist() == ["2", "2"]
    assert roads["maxspeed"].tolist() == ["30 mph", "30 mph"]
    assert roads["maxspeed_kmh"].iloc[0] == pytest.approx(48.28032)
    assert roads["oneway"].tolist() == [True, True]
    assert roads["oneway_raw"].tolist() == ["-1", "-1"]
    assert roads["bridge"].tolist() == ["yes", "yes"]
    assert roads["tunnel"].tolist() == ["no", "no"]
    assert roads["junction"].tolist() == ["roundabout", "roundabout"]
    assert roads["surface"].tolist() == ["asphalt", "asphalt"]
    assert roads["lit"].tolist() == ["yes", "yes"]
    assert roads["sidewalk_left"].tolist() == ["separate", "separate"]
    assert roads["cycleway_right"].tolist() == ["track", "track"]
    assert roads["width"].tolist() == ["7", "7"]
    assert roads["access"].tolist() == ["destination", "destination"]
    assert roads["sidewalk"].isna().all()
    assert roads["service"].isna().all()
    # Segments run 3->2 and 2->1 because of oneway=-1; node 2 is a crossing.
    assert roads["end_node_highway"].fillna("").tolist() == ["crossing", ""]
    assert roads["end_node_crossing"].fillna("").tolist() == ["marked", ""]
    assert roads["start_node_highway"].fillna("").tolist() == ["", "crossing"]
    assert roads["source_endpoint"].tolist() == ["endpoint-2", "endpoint-2"]
    assert roads.attrs["source_endpoint"] == "endpoint-2"


@pytest.mark.parametrize(
    ("tags", "expected"),
    [
        ({"highway": "motorway"}, True),
        ({"highway": "motorway", "oneway": "no"}, False),
        ({"highway": "motorway_link"}, False),
        ({"junction": "roundabout", "oneway": "no"}, False),
    ],
)
def test_overpass_oneway_defaults(tags, expected):
    assert overpass._is_oneway(tags) is expected


def test_overpass_roads_parse_direct_geometry_payload(monkeypatch):
    def fake_query(query):
        assert "out geom;" in query
        return {
            overpass.OVERPASS_ENDPOINT_METADATA_KEY: "endpoint-1",
            "elements": [
                {
                    "type": "way",
                    "id": 101,
                    "nodes": [10, 11],
                    "geometry": [
                        {"lat": 57.7000, "lon": 11.9700},
                        {"lat": 57.7005, "lon": 11.9705},
                    ],
                    "tags": {
                        "highway": "primary",
                        "oneway": "yes",
                    },
                },
            ],
        }

    monkeypatch.setattr(overpass, "query_overpass_with_failover", fake_query)

    roads = overpass.download_overpass_roads((319900.0, 6398900.0, 320100.0, 6399100.0))

    assert len(roads) == 1
    assert roads["osm_start_node_id"].tolist() == [10]
    assert roads["osm_end_node_id"].tolist() == [11]
    assert roads["highway"].tolist() == ["primary"]
    assert roads["oneway"].tolist() == [True]


def test_road_cache_ignores_legacy_records(monkeypatch):
    saved_records = []

    class FakeRoads:
        attrs = {"source_endpoint": "endpoint-2"}

        def __len__(self):
            return 0

        def to_file(self, filename, layer, driver):
            return None

    def fake_find_superset_record(bbox, records):
        assert records == [
            {
                "type": "roads",
                "version": overpass.ROAD_CACHE_VERSION,
                "bbox": [0.0, 0.0, 10.0, 10.0],
                "filepath": "current.gpkg",
                "layer": "roads",
            }
        ]
        return None

    monkeypatch.setattr(
        overpass,
        "load_cache_metadata",
        lambda: [
            {
                "type": "roads",
                "bbox": [0.0, 0.0, 10.0, 10.0],
                "filepath": "legacy.gpkg",
                "layer": "roads",
            },
            {
                "type": "roads",
                "version": overpass.ROAD_CACHE_VERSION,
                "bbox": [0.0, 0.0, 10.0, 10.0],
                "filepath": "current.gpkg",
                "layer": "roads",
            },
        ],
    )
    monkeypatch.setattr(overpass, "find_superset_record", fake_find_superset_record)
    monkeypatch.setattr(overpass, "download_overpass_roads", lambda bbox: FakeRoads())
    monkeypatch.setattr(
        overpass,
        "save_cache_metadata",
        lambda records: saved_records.extend(records),
    )

    overpass.get_roads_for_bbox((20.0, 20.0, 30.0, 30.0))

    assert saved_records[-1]["version"] == overpass.ROAD_CACHE_VERSION
    assert saved_records[-1]["source_endpoint"] == "endpoint-2"


def test_road_cache_downloads_again_over_a_previous_version_file(monkeypatch, tmp_path):
    payload = {
        overpass.OVERPASS_ENDPOINT_METADATA_KEY: "endpoint-1",
        "elements": [
            {
                "type": "way",
                "id": 200,
                "nodes": [20, 21],
                "geometry": [
                    {"lat": 57.7000, "lon": 11.9700},
                    {"lat": 57.7005, "lon": 11.9705},
                ],
                "tags": {"highway": "motorway"},
            },
        ],
    }
    downloads = []

    def fake_query(query):
        downloads.append(query)
        return payload

    monkeypatch.setattr(overpass, "query_overpass_with_failover", fake_query)
    fresh = overpass.download_overpass_roads((0.0, 0.0, 1.0, 1.0))
    downloads.clear()
    xmin, ymin, xmax, ymax = (float(value) for value in fresh.total_bounds)
    bbox = (xmin - 10.0, ymin - 10.0, xmax + 10.0, ymax + 10.0)

    cache_dir = tmp_path / "downloaded_osm"
    cache_dir.mkdir()
    meta_path = str(tmp_path / "cache_metadata.json")
    load, save = overpass.load_cache_metadata, overpass.save_cache_metadata
    monkeypatch.setattr(overpass, "BASE_CACHE_DIR", str(tmp_path))
    monkeypatch.setattr(overpass, "CACHE_DIR", str(cache_dir))
    monkeypatch.setattr(overpass, "load_cache_metadata", lambda: load(meta_path))
    monkeypatch.setattr(
        overpass, "save_cache_metadata", lambda records: save(records, meta_path)
    )

    # A version-4 file for the same bounds, named as version 4 named it, in
    # which the untagged motorway is stored as two-way.
    old_path = str(cache_dir / f"roads_{bbox[0]}_{bbox[1]}_{bbox[2]}_{bbox[3]}.gpkg")
    stale = fresh.copy()
    stale["oneway"] = False
    stale.to_file(old_path, layer="roads", driver="GPKG")
    old_record = {
        "type": "roads",
        "version": 4,
        "bbox": list(bbox),
        "filepath": os.path.relpath(old_path, tmp_path),
        "layer": "roads",
    }
    save([old_record], meta_path)

    roads, filename = overpass.get_roads_for_bbox(bbox)

    assert len(downloads) == 1
    assert roads["oneway"].tolist() == [True]
    assert filename != old_path
    assert os.path.basename(filename).startswith(
        f"roads_v{overpass.ROAD_CACHE_VERSION}_"
    )
    assert gpd.read_file(old_path, layer="roads")["oneway"].tolist() == [False]
    records = load(meta_path)
    assert old_record in records
    new_records = [r for r in records if r != old_record]
    assert [r["filepath"] for r in new_records] == [os.path.relpath(filename, tmp_path)]
    assert new_records[0]["version"] == overpass.ROAD_CACHE_VERSION

    again, again_filename = overpass.get_roads_for_bbox(bbox)

    assert len(downloads) == 1
    assert again["oneway"].tolist() == [True]
    assert again_filename == filename


def test_download_roadnetwork_defaults_to_osm(monkeypatch):
    calls = []
    bounds = Bounds(0.0, 0.0, 1.0, 1.0)

    def fake_download_data(data_type, provider, bounds, epsg="3006"):
        calls.append((data_type, provider, bounds, epsg))
        return "roads"

    monkeypatch.setattr(wrapper, "download_data", fake_download_data)

    assert wrapper.download_roadnetwork(bounds) == "roads"
    assert calls == [("roads", "OSM", bounds, "3006")]


def test_overpass_failure_lists_every_endpoint(monkeypatch):
    import requests

    class Response:
        status_code = 400

    class Session:
        def post(self, endpoint, data, timeout):
            if endpoint == "endpoint-3":
                raise requests.Timeout("Read timed out.")
            return Response()

    monkeypatch.setattr(
        overpass, "OVERPASS_ENDPOINTS", ["endpoint-1", "endpoint-2", "endpoint-3"]
    )
    monkeypatch.setattr(overpass, "create_retry_session", lambda: Session())

    with pytest.raises(RuntimeError) as info:
        overpass.query_overpass_with_failover("[out:json];")

    message = str(info.value)
    assert message.startswith(
        "All Overpass endpoints failed. Last error: Read timed out."
    )
    assert "- endpoint-1: HTTP 400" in message
    assert "- endpoint-2: HTTP 400" in message
    assert "- endpoint-3: Read timed out." in message


def overpass_error_page(*errors):
    """Overpass's HTML error page, as sent with HTTP 200 instead of JSON."""
    lines = "\n".join(
        f'<p><strong style="color:#FF0000">Error</strong>: {error} </p>'
        for error in errors
    )
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n<html lang="en"><head>\n'
        '  <meta http-equiv="content-type" content="text/html; charset=utf-8"/>\n'
        "  <title>OSM3S Response</title>\n</head>\n<body>\n\n"
        "<p>The data included in this document is from www.openstreetmap.org. "
        "The data is made available under ODbL.</p>\n"
        f"{lines}\n\n</body>\n</html>\n"
    )


def page_session(pages):
    """A session whose endpoints answer HTTP 200 with the given bodies."""

    class Response:
        status_code = 200
        headers = {"Content-Type": "text/html; charset=utf-8"}

        def __init__(self, text):
            self.text = text

        def json(self):
            raise ValueError("Expecting value: line 1 column 1 (char 0)")

    class Session:
        def post(self, endpoint, data, timeout):
            return Response(pages[endpoint])

    return Session()


def failure_for_pages(monkeypatch, pages):
    monkeypatch.setattr(overpass, "OVERPASS_ENDPOINTS", list(pages))
    monkeypatch.setattr(overpass, "create_retry_session", lambda: page_session(pages))
    with pytest.raises(RuntimeError) as info:
        overpass.query_overpass_with_failover("[out:json];")
    return str(info.value)


def test_overpass_failure_reports_the_error_page_text(monkeypatch):
    socket = (
        "runtime error: open64: 2 No such file or directory "
        "/opt/osm/db//osm3s_osm_base Unix_Socket::7"
    )
    message = failure_for_pages(
        monkeypatch, {"endpoint-1": overpass_error_page(socket)}
    )

    [entry] = [line for line in message.splitlines() if line.startswith("- ")]
    assert entry == (
        "- endpoint-1: invalid JSON from endpoint-1: Expecting value: line 1 "
        f"column 1 (char 0); server said: Error: {socket}"
    )


def test_overpass_error_page_text_is_one_line_and_unescaped(monkeypatch):
    message = failure_for_pages(
        monkeypatch,
        {
            "endpoint-1": overpass_error_page(
                "runtime error: Query timed out in &quot;query&quot;\n at line 1",
                "runtime error: second  problem",
            )
        },
    )

    [entry] = [line for line in message.splitlines() if line.startswith("- ")]
    assert entry.endswith(
        'server said: Error: runtime error: Query timed out in "query" at line 1 '
        "Error: runtime error: second problem"
    )


def test_overpass_error_page_text_is_shortened(monkeypatch):
    message = failure_for_pages(
        monkeypatch, {"endpoint-1": overpass_error_page("x" * 1000)}
    )

    [entry] = [line for line in message.splitlines() if line.startswith("- ")]
    said = entry.split("server said: ", 1)[1]
    assert len(said) == overpass.OVERPASS_ERROR_TEXT_LIMIT
    assert said.endswith("...")


@pytest.mark.parametrize(
    "body",
    ["", "<html><body><h1>Bad gateway</h1></body></html>", "not json"],
    ids=["empty", "html_without_error", "plain_text"],
)
def test_overpass_page_without_error_text_keeps_the_plain_error(monkeypatch, body):
    message = failure_for_pages(monkeypatch, {"endpoint-1": body})

    [entry] = [line for line in message.splitlines() if line.startswith("- ")]
    assert entry == (
        "- endpoint-1: invalid JSON from endpoint-1: Expecting value: line 1 "
        "column 1 (char 0)"
    )


def test_overpass_error_page_text_drops_control_characters(monkeypatch):
    message = failure_for_pages(
        monkeypatch,
        {"endpoint-1": overpass_error_page("bad\x1b[31m red\x00\u2028 end")},
    )

    [entry] = [line for line in message.splitlines() if line.startswith("- ")]
    assert entry.endswith("server said: Error: bad [31m red end")


@pytest.mark.parametrize(
    "body",
    [
        # Hostile pages inside the scanned prefix, each ending in </p>.
        "<p>" * 6_600 + "</p>",
        "<p<p" * 4_990 + "</p>",
        "<pre" * 4_990 + "</p>",
        "<p>" + "<" * 19_900 + "</p>",
        "</p>" * 4_990,
    ],
    ids=[
        "bare_paragraphs",
        "repeated_p",
        "pre_tags",
        "many_angles",
        "closing_tags",
    ],
)
def test_overpass_error_page_search_is_fast_on_hostile_pages(body):
    class Response:
        text = body

    started = time.perf_counter()
    said = overpass._error_page_text(Response())

    assert time.perf_counter() - started < 0.1
    assert said == ""


def test_overpass_error_page_search_reads_only_the_scanned_prefix(monkeypatch):
    class Response:
        text = ("<p<p" * 999 + "</p>") * 500

    parsed = []
    parse = overpass._paragraph_text

    def counting(chunk):
        parsed.append(len(chunk))
        return parse(chunk)

    monkeypatch.setattr(overpass, "_paragraph_text", counting)

    assert overpass._error_page_text(Response()) == ""
    assert len(Response.text) > 50 * overpass.OVERPASS_ERROR_PAGE_SCAN
    assert 0 < sum(parsed) <= overpass.OVERPASS_ERROR_PAGE_SCAN


def test_overpass_error_text_past_the_scanned_prefix_is_ignored():
    class Response:
        text = " " * overpass.OVERPASS_ERROR_PAGE_SCAN + overpass_error_page("late")

    assert overpass._error_page_text(Response()) == ""
