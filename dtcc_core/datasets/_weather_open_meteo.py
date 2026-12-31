"""Hourly series from Open-Meteo's archive and forecast APIs."""

from dataclasses import dataclass

import numpy as np

from ._weather_common import _DAY, _guard, _ns, _output_point, _store
from .dataset import DatasetUpstreamError

_VARIABLES = {
    "air_temperature": ("temperature_2m", "°C", 2),
    "wind_speed": ("wind_speed_10m", "m/s", 10),
    "wind_direction": ("wind_direction_10m", "°", 10),
}


@dataclass(frozen=True)
class _OpenMeteoProduct:
    name: str
    role: str
    attribution: str
    documentation: str
    endpoint: str
    explicit_model: bool
    description_template: str

    @property
    def source(self):
        return {"name": self.name, "service": "open_meteo", "url": self.documentation}


_ERA5 = _OpenMeteoProduct(
    name="Open-Meteo ERA5",
    role="reanalysis",
    attribution="Open-Meteo and ECMWF ERA5",
    documentation="https://open-meteo.com/en/docs/historical-weather-api",
    endpoint="archive-api.open-meteo.com/v1/archive",
    explicit_model=True,
    description_template="ERA5 {variable} sampled through Open-Meteo",
)
_BEST_MATCH = _OpenMeteoProduct(
    name="Open-Meteo Weather Forecast",
    role="forecast",
    attribution="Open-Meteo",
    documentation="https://open-meteo.com/en/docs",
    endpoint="api.open-meteo.com/v1/forecast",
    explicit_model=False,
    description_template="Open-Meteo Best Match forecast of {variable}",
)


def _build_open_meteo(args, result, client, lon, lat, errors):
    product = args._open_meteo
    prefix = "customer-" if args.api_key else ""
    endpoint = f"https://{prefix}{product.endpoint}"
    location_id = "open_meteo:location"
    records = {name: {} for name in args.parameter_names}
    successful = False
    returned_location = None
    grid_point = None
    left, end = _ns(args.start), _ns(args.end)
    while left < end:
        right = min(end, left + args.chunk_days * _DAY)
        query = {
            "latitude": lat,
            "longitude": lon,
            "start_date": str(np.datetime64(left, "ns").astype("datetime64[D]")),
            "end_date": str(np.datetime64(right - 1, "ns").astype("datetime64[D]")),
            "hourly": ",".join(_VARIABLES[name][0] for name in args.parameter_names),
            "temperature_unit": "celsius",
            "wind_speed_unit": "ms",
            "timeformat": "unixtime",
            "timezone": "GMT",
        }
        if product.explicit_model:
            query["models"] = args.model
        if args.api_key:
            query["apikey"] = args.api_key
        try:
            payload = client.json(endpoint, query)
            with _guard(endpoint, client):
                parsed, location = _parse(
                    payload, args.parameter_names, left, right, client
                )
                if returned_location is not None and returned_location != location:
                    raise ValueError("Open-Meteo changed grid location between chunks")
                if returned_location is None:
                    grid_point = _output_point(*location, args.crs)
                returned_location = location
                for name, readings in parsed.items():
                    if records[name].keys() & readings.keys():
                        raise ValueError("Overlapping Open-Meteo chunks")
                    records[name].update(readings)
                successful = True
        except DatasetUpstreamError as exc:
            if args.strict_live:
                raise
            errors.append(exc)
        left = right
    if not successful:
        return
    grid_lon, grid_lat, elevation = returned_location
    result.locations[location_id] = {
        "kind": "model_sample",
        "crs": args.crs,
        "requested_point": result.attributes["requested_point"],
        "point": grid_point,
        "latitude": grid_lat,
        "longitude": grid_lon,
        "elevation": elevation,
        "requested_wgs84": {"longitude": lon, "latitude": lat},
        "elevation_policy": "provider_default_downscaling",
    }
    for name, readings in records.items():
        variable, source_unit, height = _VARIABLES[name]
        ordered = sorted(readings)
        _store(
            result,
            (location_id, name),
            np.array(ordered, dtype="datetime64[ns]"),
            [readings[time] for time in ordered],
            product.role,
            {
                "source": "open_meteo",
                "data_kind": product.role,
                "model": args.model if product.explicit_model else None,
                "model_requested": args.model,
                "variable": variable,
                "source_unit": source_unit,
                "height_above_ground_m": height,
                "temporal_semantics": "instantaneous",
                "description": product.description_template.format(variable=variable),
                "quality_available": False,
                "endpoint": endpoint,
            },
            {},
            args,
        )


def _parse(payload, parameters, left, right, client):
    hourly, units = payload["hourly"], payload["hourly_units"]
    if payload["utc_offset_seconds"] != 0 or units["time"] != "unixtime":
        raise ValueError("Expected UTC Unix seconds")
    seconds = np.asarray(hourly["time"])
    if seconds.ndim != 1 or (seconds.size and seconds.dtype.kind not in "iu"):
        raise ValueError("Expected integer Unix seconds")
    if (
        seconds.size
        and seconds.dtype.kind == "u"
        and seconds.max() > np.iinfo(np.int64).max
    ):
        raise ValueError("Unix seconds exceed the signed integer range")
    times = seconds.astype("datetime64[s]")
    # TimeSeries' converter checks datetime range before converting to nanoseconds.
    from ..model.values.time_series import _to_times

    times = _to_times(times)[0]
    if len(times) > 1 and not (times[1:] > times[:-1]).all():
        raise ValueError("Unsorted or duplicated timestamps")
    ticks = times.astype(np.int64)
    mask = (ticks >= left) & (ticks < right)
    parsed = {}
    for name in parameters:
        variable, expected_unit, _height = _VARIABLES[name]
        if units[variable] != expected_unit:
            raise ValueError(f"Unexpected unit for {variable}")
        values = np.asarray(hourly[variable], dtype=float)
        if values.shape != times.shape or np.isinf(values).any():
            raise ValueError("Invalid observation array")
        parsed[name] = dict(
            zip(ticks[mask].tolist(), values[mask].tolist(), strict=True)
        )
        for _ in parsed[name]:
            client.count_observation()
    longitude, latitude, elevation = (
        float(payload[key]) for key in ("longitude", "latitude", "elevation")
    )
    if (
        not all(np.isfinite(value) for value in (longitude, latitude, elevation))
        or not -180 <= longitude <= 180
        or not -90 <= latitude <= 90
    ):
        raise ValueError("Invalid returned grid location")
    return parsed, (longitude, latitude, elevation)
