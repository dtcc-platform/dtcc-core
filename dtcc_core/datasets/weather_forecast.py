"""Located hourly forecasts from Open-Meteo."""

from datetime import UTC, datetime, timedelta
from typing import ClassVar, Literal

from pydantic import Field

from ._weather_dataset import (
    _WeatherDataset,
    _WeatherQueryArgs,
    _WeatherRequestArgs,
)
from ._weather_history import WeatherForecastLimitError, _ns, _stamp
from ._weather_history_open_meteo import _BEST_MATCH
from .providers import provider_entry

_FORECAST_DAYS = 16


def _forecast_window(now):
    start = now.replace(hour=0, minute=0, second=0, microsecond=0)
    return start, start + timedelta(days=_FORECAST_DAYS)


class _WeatherForecastQueryArgs(_WeatherQueryArgs):
    _open_meteo: ClassVar = _BEST_MATCH
    source: Literal["open_meteo"] = "open_meteo"
    model: Literal["best_match"] = "best_match"


class WeatherForecastDatasetArgs(_WeatherRequestArgs, _WeatherForecastQueryArgs):
    """Hourly forecasts at a point over a half-open UTC interval."""

    start: str = Field(description="First valid time to include, in UTC")
    end: str = Field(description="Exclusive UTC end of the forecast interval")
    chunk_days: ClassVar[int] = _FORECAST_DAYS

    def _check_window(self, start, end):
        first, last = _forecast_window(datetime.now(UTC))
        if start < _ns(first) or end > _ns(last):
            raise ValueError(
                f"Forecast interval must lie within [{first.isoformat()}, "
                f"{last.isoformat()})"
            )


class WeatherForecastDataset(_WeatherDataset):
    """Open-Meteo Best Match forecasts at a tuple, Point or Bounds center."""

    name = "weather_forecast"
    title = "Weather Forecast"
    description = "Hourly forecasts of temperature, wind speed and wind direction."
    ArgsModel = WeatherForecastDatasetArgs
    provider = [provider_entry("open-meteo")]
    source = [_BEST_MATCH.source]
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
        from ._weather_history_availability import _open_meteo_availability

        args = _WeatherForecastQueryArgs._for_availability(
            source=source, location=location, crs=crs, parameters=parameters
        )
        now = datetime.now(UTC)
        first, last = _forecast_window(now)
        return _open_meteo_availability(
            args,
            now=now,
            start=str(_stamp(first)),
            end_exclusive=str(_stamp(last)),
            notes=[
                "The forecast horizon follows Open-Meteo's documentation. "
                "Coverage at the requested location is unverified."
            ],
        )


__all__ = [
    "WeatherForecastDataset",
    "WeatherForecastDatasetArgs",
    "WeatherForecastLimitError",
]
