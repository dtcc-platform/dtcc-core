"""Located hourly forecasts from Open-Meteo."""

from datetime import UTC, datetime, timedelta
from typing import ClassVar, Literal

from pydantic import Field, model_validator

from ._weather_dataset import (
    _validate_without_credential_input,
    _WeatherDataset,
    _WeatherQueryArgs,
    _WeatherTime,
)
from ._weather_history import WeatherForecastLimitError, _ns, _stamp
from ._weather_history_open_meteo import _build_open_meteo
from .providers import provider_entry

_DOCUMENTATION = "https://open-meteo.com/en/docs"
_FORECAST_DAYS = 16


def _forecast_window(now):
    start = now.replace(hour=0, minute=0, second=0, microsecond=0)
    return start, start + timedelta(days=_FORECAST_DAYS)


class _WeatherForecastQueryArgs(_WeatherQueryArgs):
    source: Literal["open_meteo"] = "open_meteo"
    model: Literal["best_match"] = "best_match"


class WeatherForecastDatasetArgs(_WeatherForecastQueryArgs):
    """Hourly forecasts at a point over a half-open UTC interval."""

    start: _WeatherTime = Field(description="First valid time to include, in UTC")
    end: _WeatherTime = Field(description="Exclusive UTC end of the forecast interval")
    max_observations: int = Field(2_000_000, gt=0)
    chunk_days: ClassVar[int] = _FORECAST_DAYS

    @model_validator(mode="after")
    def _request(self):
        if self.api_key is not None and not self.api_key.strip():
            raise ValueError("api_key must be non-empty when supplied")
        start, end = _ns(self.start), _ns(self.end)
        if start >= end:
            raise ValueError("Expected start < end")
        first, last = _forecast_window(datetime.now(UTC))
        if start < _ns(first) or end > _ns(last):
            raise ValueError(
                f"Forecast interval must lie within [{first.isoformat()}, "
                f"{last.isoformat()})"
            )
        return self

    _redact_api_key = model_validator(mode="wrap")(_validate_without_credential_input)


class WeatherForecastDataset(_WeatherDataset):
    """Open-Meteo Best Match forecasts at a tuple, Point or Bounds center."""

    name = "weather_forecast"
    title = "Weather Forecast"
    description = "Hourly forecasts of temperature, wind speed and wind direction."
    ArgsModel = WeatherForecastDatasetArgs
    provider = [provider_entry("open-meteo")]
    source = [
        {
            "name": "Open-Meteo Weather Forecast",
            "service": "open_meteo",
            "url": _DOCUMENTATION,
        }
    ]
    license = "CC BY 4.0 data with attribution. Hosted API access has separate terms."
    data_types = ["time_series", "time_series_collection", "weather_forecast"]
    update_frequency = "Provider-specific model updates. Fetched on demand."
    geographic_coverage = "Global forecasts through Open-Meteo Best Match"
    collection_period = "Up to 16 days starting at midnight UTC today"
    processing_steps = [
        "Use a tuple or Point, or the center of Bounds, in the supplied CRS",
        "Query Open-Meteo Best Match at the WGS84 location",
        "Filter the forecast to the requested half-open UTC interval",
        "Return one TimeSeries per parameter with output-CRS location metadata",
    ]

    def availability(
        self,
        *,
        location,
        source="open_meteo",
        crs="EPSG:3006",
        parameters=None,
    ):
        """Describe the advertised forecast window without fetching a forecast."""
        from ._weather_history_availability import _availability_result

        options = {} if parameters is None else {"parameters": parameters}
        args = _WeatherForecastQueryArgs(
            source=source, location=location, crs=crs, **options
        )
        now = datetime.now(UTC)
        result = _availability_result(
            args,
            now=now,
            spatial_scope="global_model_documentation",
            data_kind="forecast",
            notes=[
                "The forecast horizon follows Open-Meteo's documentation. "
                "Coverage at the requested location is unverified."
            ],
        )
        first, last = _forecast_window(now)
        for parameter in result["parameters"].values():
            parameter["candidates"].append(
                dict(
                    model=args.model,
                    spatial_coverage="global",
                    grid_point_verified=False,
                    source_url=_DOCUMENTATION,
                    periods=[
                        dict(
                            start=str(_stamp(first)),
                            end_exclusive=str(_stamp(last)),
                            coverage_kind="advertised",
                            observations_verified=False,
                            gap_free=None,
                        )
                    ],
                )
            )
            parameter["status"] = "advertised"
        return result

    def build(self, args):
        return self._build_result(
            args, _build_open_meteo, role="forecast", attribution="Open-Meteo"
        )


__all__ = [
    "WeatherForecastDataset",
    "WeatherForecastDatasetArgs",
    "WeatherForecastLimitError",
]
