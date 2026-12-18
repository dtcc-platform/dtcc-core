"""SMHI station selection and historical metobs CSV observations."""

import csv
import io

import numpy as np
from pyproj import Geod

from ._weather_history import (
    _HOUR,
    NoMatchingStation,
    _guard,
    _link,
    _ns,
    _output_point,
    _stamp,
    _store,
)
from .dataset import DatasetUpstreamError

_ROOT = "https://opendata-download-metobs.smhi.se/api/version/latest.json"
_PARAMETERS = {
    "air_temperature": (1, "celsius", "celsius"),
    "wind_speed": (4, "meter per sekund", "m/s"),
    "wind_direction": (3, "grader", "degrees"),
}
_MS = 1_000_000
# Upper bound on how far an SMHI station has moved from its catalogue position.
# As of December 2026, the largest move in the metobs position histories is
# 15.1 km (Eskilstuna A, 96190).
RELOCATION_MARGIN_M = 20_000


def _interval(resource):
    # SMHI timestamps are whole seconds and "to" includes its whole last second.
    return int(resource["from"]) * _MS, (int(resource["to"]) + 1000) * _MS


def _coverage_bounds(start, end):
    first_hour = -(-start // _HOUR) * _HOUR
    last_hour = ((end - 1) // _HOUR) * _HOUR
    if first_hour <= last_hour:
        return first_hour, last_hour + 1
    return start, end


def _covers(intervals, start, end):
    cursor = start
    for left, right in sorted(intervals):
        if left > cursor:
            break
        cursor = max(cursor, right)
        if cursor >= end:
            return True
    return False


def _positions(station, start, end, lon, lat, geod):
    segments = []
    for position in station["position"]:
        left, right = _interval(position)
        if left >= end or right <= start:
            continue
        x, y, z = (float(position[key]) for key in ("longitude", "latitude", "height"))
        if (
            not np.isfinite([x, y, z]).all()
            or not -180 <= x <= 180
            or not -90 <= y <= 90
        ):
            raise ValueError("Invalid station position")
        distance = float(geod.inv(lon, lat, x, y)[2])
        segments.append(
            (
                left,
                {
                    "start": max(left, start),
                    "end": min(right, end),
                    "longitude": x,
                    "latitude": y,
                    "height": z,
                    "distance_m": distance,
                },
            )
        )
    cover_start, cover_end = _coverage_bounds(start, end)
    if not _covers(
        [(p["start"], p["end"]) for _left, p in segments], cover_start, cover_end
    ):
        return None
    segments.sort(
        key=lambda item: (
            item[1]["start"],
            item[0],
            item[1]["end"],
            item[1]["longitude"],
            item[1]["latitude"],
            item[1]["height"],
        )
    )
    return [segment for _left, segment in segments]


def _consistent_positions(first, second, geod):
    cuts = sorted(
        {p["start"] for p in first}
        | {p["end"] for p in first}
        | {p["start"] for p in second}
        | {p["end"] for p in second}
    )
    for left, right in zip(cuts, cuts[1:], strict=False):
        a_active = [p for p in first if p["start"] <= left and right <= p["end"]]
        b_active = [p for p in second if p["start"] <= left and right <= p["end"]]
        if not a_active or not b_active:
            continue
        for group, other in ((a_active, b_active), (b_active, a_active)):
            for a in group:
                if not any(
                    geod.inv(
                        a["longitude"], a["latitude"], b["longitude"], b["latitude"]
                    )[2]
                    <= 1
                    for b in other
                ):
                    raise ValueError("Inconsistent station positions across parameters")


def _periods(station, start, end, client):
    result = []
    available = {item["key"]: item for item in station["period"]}
    for name in ("latest-months", "corrected-archive"):
        if name not in available:
            continue
        period = client.json(_link(available[name], "period", "application/json"))
        left, right = _interval(period)
        if left < end and right > start:
            result.append((name, period))
    return result


def _catalogue_distance(entries, station_id, lon, lat, geod):
    """Return the shortest distance to a station's catalogue positions.

    Raises ``ValueError`` for a catalogue position that is not a finite WGS84
    longitude and latitude.
    """
    distances = []
    for items in entries.values():
        x = float(items[station_id]["longitude"])
        y = float(items[station_id]["latitude"])
        if not np.isfinite([x, y]).all() or not -180 <= x <= 180 or not -90 <= y <= 90:
            raise ValueError("Invalid station catalogue position")
        distances.append(float(geod.inv(lon, lat, x, y)[2]))
    return min(distances)


def _outside_margin(args, entries, station_id, query):
    """Return whether to skip a station without reading its position history.

    A station is skipped when its nearest catalogue position is farther than
    max_distance_m plus RELOCATION_MARGIN_M. No station is skipped with
    include_historical_locations, or when a catalogue position cannot be read;
    the station's position history then decides, as for any other station.
    """
    if args.include_historical_locations:
        return False
    _start, _end, lon, lat, geod = query
    try:
        nearest = _catalogue_distance(entries, station_id, lon, lat, geod)
    except (KeyError, TypeError, ValueError, OverflowError):
        return False
    return nearest > args.max_distance_m + RELOCATION_MARGIN_M


def _station_failed(args, excluded, errors, station_id, name, exc):
    if args.strict_live:
        raise exc
    invalid = exc.failure_class == "invalid_payload"
    excluded.append(
        {
            "station_id": station_id,
            "parameter": name,
            "reason": "invalid_metadata" if invalid else "fetch_failed",
        }
    )
    errors.append(exc)


def _station_documents(args, client, entries, station_id, query, excluded, errors):
    """Collect an eligible station's metadata and maximum historical distance."""
    start, end, lon, lat, geod = query
    documents, position_history = {}, []
    seen_positions = []
    distance = 0.0
    for name in sorted(args.parameter_names):
        try:
            with _guard(_ROOT):
                url = _link(entries[name][station_id], "station", "application/json")
            with _guard(url):
                station = client.json(url)
                current = _positions(station, start, end, lon, lat, geod)
                if current is not None:
                    farthest = max(p["distance_m"] for p in current)
                    if farthest > args.max_distance_m:
                        return None
                    for prior in seen_positions:
                        _consistent_positions(prior, current, geod)
                    title = station["title"]
                    if not isinstance(title, str) or not title.strip():
                        raise ValueError("Missing SMHI station title")
        except DatasetUpstreamError as exc:
            _station_failed(args, excluded, errors, station_id, name, exc)
            return None
        if current is None:
            excluded.append(
                {
                    "station_id": station_id,
                    "parameter": name,
                    "reason": "position_coverage",
                }
            )
            return None
        position_history = position_history or current
        seen_positions.append(current)
        distance = max(distance, farthest)
        documents[name] = station
    return documents, position_history, distance


def _select(args, client, lon, lat, excluded, errors):
    start, end = _ns(args.start), _ns(args.end)
    cover_start, cover_end = _coverage_bounds(start, end)
    geod = Geod(ellps="WGS84")
    version = client.json(_ROOT)
    resources = {int(item["key"]): item for item in version["resource"]}
    catalogs, entries = {}, {}
    for name in args.parameter_names:
        pid, expected_unit, _unit = _PARAMETERS[name]
        url = _link(resources[pid], "parameter", "application/json")
        with _guard(url):
            catalog = client.json(url)
            if catalog["valueType"] != "SAMPLING" or catalog["unit"] != expected_unit:
                raise ValueError("Unsupported SMHI measurement semantics or unit")
            summary = catalog["summary"]
            if not isinstance(summary, str) or not summary.strip():
                raise ValueError("Missing SMHI parameter summary")
            entries[name] = {
                int(item["key"]): item
                for item in catalog["station"]
                if _covers([_interval(item)], cover_start, cover_end)
            }
        catalogs[name] = catalog
    common = set.intersection(*(set(items) for items in entries.values()))
    query = (start, end, lon, lat, geod)
    ranked = []
    for station_id in sorted(common):
        if _outside_margin(args, entries, station_id, query):
            continue
        found = _station_documents(
            args, client, entries, station_id, query, excluded, errors
        )
        if found is not None:
            documents, positions, distance = found
            ranked.append((distance, station_id, documents, positions))
    for distance, station_id, documents, positions in sorted(
        ranked, key=lambda row: row[:2]
    ):
        periods, name = {}, None
        try:
            for name, station in documents.items():
                with _guard(_ROOT):
                    periods[name] = _periods(station, start, end, client)
            if not all(
                _covers(
                    [_interval(period) for _key, period in items],
                    cover_start,
                    cover_end,
                )
                for items in periods.values()
            ):
                continue
            name = next(iter(documents))
            url = _link(entries[name][station_id], "station", "application/json")
            with _guard(url):
                for position in positions:
                    position["point"] = _output_point(
                        position["longitude"],
                        position["latitude"],
                        position["height"],
                        args.crs,
                    )
        except DatasetUpstreamError as exc:
            _station_failed(args, excluded, errors, station_id, name, exc)
            continue
        return station_id, distance, positions, documents, periods, catalogs
    return None


def _csv_header(reader, unit):
    description = ""
    height = None
    for row in reader:
        if row[:1] == ["Stationsnamn"]:
            station = next(reader)
            if len(station) > 3 and station[3].strip():
                height = float(station[3])
                if not np.isfinite(height):
                    raise ValueError("Invalid measurement height")
        if row[:1] == ["Parameternamn"]:
            parameter = next(reader)
            if parameter[2].strip() != unit:
                raise ValueError("SMHI CSV unit differs from catalogue")
            description = parameter[1]
        if row[:2] == ["Datum", "Tid (UTC)"]:
            if not description or row[3] != "Kvalitet":
                raise ValueError("Invalid SMHI history CSV header")
            return description, height
    raise ValueError("Missing SMHI history CSV header")


def _parse_csv(text, unit, args, client):
    """Read station histories, preserving per-reading quality and missing values."""
    reader = csv.reader(io.StringIO(text.lstrip("\ufeff")), delimiter=";")
    description, height = _csv_header(reader, unit)
    records = {}
    start, end = _stamp(args.start), _stamp(args.end)
    first_day, last_day = str(start)[:10], str(end)[:10]
    for row in reader:
        if not row or not any(row):
            continue
        if len(row) < 4:
            raise ValueError("Incomplete SMHI observation")
        # Full archives can span decades; convert times only in the requested days.
        if not first_day <= row[0] <= last_day:
            continue
        stamp = _stamp(f"{row[0]}T{row[1]}Z")
        if not start <= stamp < end:
            continue
        key = str(stamp)
        if key in records:
            raise ValueError("Duplicate timestamp within a SMHI period")
        value = float(row[2]) if row[2].strip() else float("nan")
        if np.isinf(value):
            raise ValueError("Infinite SMHI observation")
        client.count_observation()
        records[key] = {"value": value, "quality": row[3].strip()}
    return records, description, height


def _build_smhi(args, result, client, lon, lat, errors):
    selection = {
        "status": "no_matching_station",
        "method": "nearest_common_station",
        "requested_point": result.attributes["requested_point"],
        "crs": args.crs,
        "requested_wgs84": {"longitude": lon, "latitude": lat},
        "max_distance_m": args.max_distance_m,
        "distance_reference": "maximum_over_requested_interval",
        "spatial_scope": (
            "position_history"
            if args.include_historical_locations
            else "catalogue_positions_with_margin"
        ),
        "relocation_margin_m": (
            None if args.include_historical_locations else RELOCATION_MARGIN_M
        ),
        "excluded_stations": [],
    }
    result.attributes["selection"] = selection
    try:
        with _guard(_ROOT):
            selected = _select(
                args, client, lon, lat, selection["excluded_stations"], errors
            )
    except DatasetUpstreamError as exc:
        selection["status"] = "discovery_failed"
        if args.strict_live:
            raise
        errors.append(exc)
        return
    if selected is None:
        if errors:
            # A station that failed might have matched.
            selection["status"] = "discovery_failed"
        elif args.strict_live:
            raise NoMatchingStation(
                f"No station offers {args.parameter_names} for [{args.start}, {args.end}) "
                f"within {args.max_distance_m:g} m"
            )
        return
    station_id, distance, positions, documents, periods, catalogs = selected
    station = next(iter(documents.values()))
    position = positions[0]
    point = position["point"]
    history = [
        {
            "from": str(np.datetime64(p["start"], "ns")),
            "to_exclusive": str(np.datetime64(p["end"], "ns")),
            **{
                key: p[key]
                for key in ("longitude", "latitude", "height", "distance_m", "point")
            },
        }
        for p in positions
    ]
    selection.update(
        status="matched",
        station_id=station_id,
        station_name=station["title"],
        station_location=point,
        distance_m=distance,
        longitude=position["longitude"],
        latitude=position["latitude"],
        position_history=history,
    )
    location_id = f"smhi:{station_id}"
    result.locations[location_id] = {
        **selection,
        "point": point,
        "kind": "station",
        "elevation": position["height"],
    }
    for name in args.parameter_names:
        pid, source_unit, unit = _PARAMETERS[name]
        records, sources = {}, []
        description, measurement_height = catalogs[name]["summary"], None
        for period_name, period in periods[name]:
            target = _ROOT
            try:
                with _guard(_ROOT):
                    target = next(
                        _link(data, "data", "text/plain")
                        for data in period["data"]
                        if any(
                            link["rel"] == "data" and link["type"] == "text/plain"
                            for link in data["link"]
                        )
                    )
                with _guard(target):
                    text = client.text(target, cache_token=period["updated"])
                    incoming, description, measurement_height = _parse_csv(
                        text, source_unit, args, client
                    )
                    for reading in incoming.values():
                        reading.update(source_period=period_name, source_url=target)
                    # Corrected records replace provisional values and ancillary data together.
                    records.update(incoming)
                    sources.append({"url": target, "updated": period["updated"]})
            except DatasetUpstreamError as exc:
                if args.strict_live:
                    raise
                errors.append(exc)
        if sources:
            ordered = sorted(records)
            _store(
                result,
                (location_id, name),
                np.array(ordered, dtype="datetime64[ns]"),
                [records[t]["value"] for t in ordered],
                unit,
                "observed",
                {
                    "source": "smhi",
                    "data_kind": "observation",
                    "parameter_id": pid,
                    "source_unit": source_unit,
                    "description": description,
                    "sources": sources,
                    "height_above_ground_m": measurement_height,
                    "temporal_semantics": catalogs[name]["summary"],
                    "quality_available": True,
                },
                {
                    t: {k: v for k, v in records[t].items() if k != "value"}
                    for t in ordered
                },
                args,
            )
