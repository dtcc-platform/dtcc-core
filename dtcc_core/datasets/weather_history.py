"""Located historical weather from SMHI stations or Open-Meteo ERA5."""

from typing import Literal

from pydantic import Field, FiniteFloat, model_validator

from ._weather_dataset import (
    _validate_without_credential_input,
    _WeatherDataset,
    _WeatherQueryArgs,
    _WeatherTime,
)
from ._weather_dataset import (
    _WeatherTimeSeries as _WeatherTimeSeries,
)
from ._weather_history import _DAY, NoMatchingStation, WeatherHistoryLimitError, _ns
from ._weather_history_open_meteo import _build_open_meteo
from ._weather_history_smhi import _build_smhi
from .providers import provider_entry


class _WeatherHistoryQueryArgs(_WeatherQueryArgs):
    """Provider settings shared by historical weather fetching and discovery."""

    source: Literal["smhi", "open_meteo"]
    max_distance_m: FiniteFloat | None = Field(None, gt=0)
    model: Literal["era5"] | None = None

    @model_validator(mode="after")
    def _source(self):
        if self.source == "smhi":
            if self.max_distance_m is None:
                raise ValueError("SMHI requires max_distance_m")
            if self.model is not None or self.api_key is not None:
                raise ValueError("model and api_key apply only to Open-Meteo")
        else:
            if self.max_distance_m is not None:
                raise ValueError("max_distance_m applies only to SMHI")
            self.model = "era5"
            if self.api_key is not None and not self.api_key.strip():
                raise ValueError("api_key must be non-empty when supplied")
        return self


class WeatherHistoryDatasetArgs(_WeatherHistoryQueryArgs):
    """Historical weather at a point, with a half-open UTC time range.

    Locations use SWEREF99 TM by default; Bounds use their center and Z is ignored.
    SMHI selects one station for all parameters within max_distance_m. Open-Meteo
    samples ERA5. A parameter string selects a TimeSeries; lists/tuples select a
    collection. Naive times mean UTC and nanosecond precision is retained.
    """

    start: _WeatherTime
    end: _WeatherTime
    max_days: int = Field(3660, gt=0)
    max_observations: int = Field(2_000_000, gt=0)
    chunk_days: int = Field(31, ge=1, le=366)

    @model_validator(mode="after")
    def _request(self):
        duration = _ns(self.end) - _ns(self.start)
        if duration <= 0:
            raise ValueError("Expected start < end")
        if duration > self.max_days * _DAY:
            raise ValueError("Historical weather exceeded max_days")
        return self

    _redact_api_key = model_validator(mode="wrap")(_validate_without_credential_input)


class WeatherHistoryDataset(_WeatherDataset):
    """Historical station observations or ERA5 series at a query location.

    A parameter string returns a TimeSeries; a list returns a TimeSeriesCollection.
    Collection keys are ("smhi:<station_id>", parameter) or
    ("open_meteo:location", parameter). SMHI selection metadata reports the actual
    station location and maximum geodesic distance over the requested interval.
    """

    name = "weather_history"
    title = "Historical Weather"
    description = (
        "SMHI station observations or Open-Meteo ERA5 histories as located TimeSeries."
    )
    ArgsModel = WeatherHistoryDatasetArgs
    provider = [provider_entry("smhi"), provider_entry("open-meteo")]
    source = [
        {
            "name": "SMHI metobs",
            "service": "smhi",
            "url": "https://opendata.smhi.se/metobs/examples",
        },
        {
            "name": "Open-Meteo ERA5",
            "service": "open_meteo",
            "url": "https://open-meteo.com/en/docs/historical-weather-api",
        },
    ]
    license = "CC BY 4.0 data with attribution; Open-Meteo hosted API access has separate usage terms."
    data_types = ["time_series", "time_series_collection", "weather_history"]
    update_frequency = "Provider-specific archive updates; fetched on demand"
    geographic_coverage = (
        "Swedish SMHI stations; global ERA5 grid sampling through Open-Meteo"
    )
    collection_period = (
        "Requested UTC [start, end); availability depends on station or model coverage"
    )
    processing_steps = [
        "Use a tuple/Point or Bounds center in the supplied CRS, default EPSG:3006",
        "Reproject the query to WGS84 for provider requests and geodesic distances",
        "Select one SMHI station offering every requested parameter within max_distance_m, or sample ERA5",
        "Preserve source provenance and quality; filter observations to the requested half-open UTC interval",
        "Return one TimeSeries per parameter with output-CRS location metadata",
    ]

    def availability(
        self,
        *,
        source,
        location,
        crs="EPSG:3006",
        max_distance_m=None,
        parameters=None,
        include_historical_locations=False,
        strict_live=False,
        timeout_s=30,
        max_requests=2000,
        max_download_bytes=100 * 1024 * 1024,
        cache_ttl_s=300,
    ):
        """Discover advertised parameter periods at a point as JSON-safe dictionaries.

        SMHI uses catalogue-position candidates within max_distance_m, then clips
        archive periods to station position history. include_historical_locations
        scans every station's history, including stations now outside the radius.
        Open-Meteo reports documented global ERA5 coverage with an unknown latest
        endpoint. No observations are downloaded or verified. Transport/parse
        failures mark results incomplete unless strict_live raises; limits raise.
        """
        from ._weather_history_availability import _availability

        if type(include_historical_locations) is not bool:
            raise ValueError("include_historical_locations must be a boolean")
        if source != "smhi" and include_historical_locations:
            raise ValueError("include_historical_locations applies only to SMHI")
        options = {} if parameters is None else {"parameters": parameters}
        args = _WeatherHistoryQueryArgs(
            source=source,
            location=location,
            crs=crs,
            max_distance_m=max_distance_m,
            strict_live=strict_live,
            timeout_s=timeout_s,
            max_requests=max_requests,
            max_download_bytes=max_download_bytes,
            cache_ttl_s=cache_ttl_s,
            **options,
        )
        return _availability(args, include_historical_locations)

    def build(self, args):
        if args.source == "smhi":
            return self._build_result(
                args, _build_smhi, role="observed", attribution="SMHI"
            )
        return self._build_result(
            args,
            _build_open_meteo,
            role="reanalysis",
            attribution="Open-Meteo and ECMWF ERA5",
        )


__all__ = [
    "WeatherHistoryDataset",
    "WeatherHistoryDatasetArgs",
    "NoMatchingStation",
    "WeatherHistoryLimitError",
]
