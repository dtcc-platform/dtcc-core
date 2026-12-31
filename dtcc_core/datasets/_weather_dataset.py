"""Shared request and result handling for point weather datasets."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from datetime import UTC, datetime

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    FiniteFloat,
    PrivateAttr,
    ValidationError,
    field_validator,
    model_validator,
)
from pyproj import CRS

from ..model import Bounds, Point, TimeSeries, TimeSeriesCollection
from ..reproject.reproject import reproject_array
from ._weather_common import _UNITS, _Client, _finish_health, _ns, _stamp
from .dataset import DatasetDescriptor
from .providers import provider_entry
from .weather import PARAMETER_NAMES, _resolve_parameter


@dataclass(init=False, repr=False, eq=False)
class _WeatherTimeSeries(TimeSeries):
    """A single weather series with request and observation metadata."""

    attributes: dict = field(default_factory=dict, kw_only=True)

    def __init__(self, *args, attributes=None, **kwargs):
        super().__init__(*args, **kwargs)
        self.attributes = {} if attributes is None else dict(attributes)


def _sanitize_validation_error(exc, data):
    if isinstance(data, Mapping) and "api_key" not in data:
        return exc
    # Model-level errors can attach the whole request as input.
    return ValidationError.from_exception_data(
        exc.title, exc.errors(include_input=False, include_url=False)
    )


class _WeatherQueryArgs(BaseModel):
    """Point, parameter and transport settings shared by fetching and discovery."""

    model_config = ConfigDict(extra="forbid")

    source: str
    location: tuple[FiniteFloat, FiniteFloat] = Field(
        description="Coordinate tuple, Point or Bounds center, interpreted in crs (default SWEREF99 TM)"
    )
    crs: str = "EPSG:3006"
    parameters: str | list[str] = Field(default_factory=lambda: list(_UNITS))
    strict_live: bool = False
    timeout_s: FiniteFloat = Field(30.0, gt=0)
    max_requests: int = Field(2000, gt=0)
    max_download_bytes: int = Field(100 * 1024 * 1024, gt=0)
    cache_ttl_s: FiniteFloat = Field(300.0, ge=0)
    api_key: str | None = Field(None, exclude=True, repr=False)
    _wgs84: tuple[float, float] = PrivateAttr()

    def __init__(self, /, **data):
        try:
            super().__init__(**data)
        except ValidationError as exc:
            sanitized = _sanitize_validation_error(exc, data)
            if sanitized is exc:
                raise
            raise sanitized from None

    @classmethod
    def model_validate(cls, obj, *args, **kwargs):
        try:
            return super().model_validate(obj, *args, **kwargs)
        except ValidationError as exc:
            sanitized = _sanitize_validation_error(exc, obj)
            if sanitized is exc:
                raise
            raise sanitized from None

    @model_validator(mode="before")
    @classmethod
    def _check_point_crs(cls, values):
        if not isinstance(values, Mapping):
            return values
        location = values.get("location")
        if isinstance(location, Point) and location.transform.srs.strip():
            try:
                point_crs = CRS.from_user_input(location.transform.srs)
            except Exception as exc:
                raise ValueError("Invalid Point CRS") from exc
            raw_crs = values.get("crs")
            try:
                request_crs = CRS.from_user_input(
                    "EPSG:3006" if raw_crs is None else raw_crs
                )
            except Exception:
                return values
            if point_crs != request_crs:
                raise ValueError(
                    f"Point CRS ({location.transform.srs}) conflicts with crs ({request_crs.to_string()})"
                )
        return values

    @field_validator("location", mode="before")
    @classmethod
    def _location(cls, value):
        if isinstance(value, Bounds):
            if value.xmin > value.xmax or value.ymin > value.ymax:
                raise ValueError("Location Bounds must be ordered")
            value = value.center
        elif isinstance(value, Point):
            if not np.array_equal(value.transform.affine, np.eye(4)):
                raise ValueError("Apply the Point's local transform before querying")
            value = (value.x, value.y)
        if not isinstance(value, (tuple, list)) or len(value) not in (2, 3):
            raise ValueError("location must be a coordinate tuple, Point, or Bounds")
        try:
            if not np.isfinite(np.asarray(value, dtype=float)).all():
                raise ValueError("location must contain finite coordinates")
        except (TypeError, ValueError) as exc:
            raise ValueError("location must contain finite coordinates") from exc
        return tuple(value[:2])

    @field_validator("crs", mode="before")
    @classmethod
    def _crs(cls, value):
        try:
            crs = CRS.from_user_input("EPSG:3006" if value is None else value)
        except Exception as exc:
            raise ValueError("Invalid location CRS") from exc
        if len(crs.axis_info) != 2 or not (crs.is_projected or crs.is_geographic):
            raise ValueError("Use a horizontal projected or geographic CRS")
        return crs.to_string()

    @field_validator("parameters", mode="before")
    @classmethod
    def _parameters(cls, value):
        scalar = isinstance(value, str)
        items = [value] if scalar else value
        if not isinstance(items, (list, tuple)) or not items:
            raise ValueError("parameters must be a parameter string or non-empty list")
        names = []
        for item in items:
            if isinstance(item, (bool, np.bool_)):
                raise ValueError("Weather parameter IDs cannot be booleans")
            name = PARAMETER_NAMES.get(_resolve_parameter(item))
            if name not in _UNITS:
                raise ValueError(f"Weather supports {', '.join(_UNITS)}")
            if name not in names:
                names.append(name)
        return names[0] if scalar else names

    @property
    def parameter_names(self):
        """Normalized parameter names for provider iteration, regardless of return type."""
        return (
            [self.parameters] if isinstance(self.parameters, str) else self.parameters
        )

    @classmethod
    def _for_availability(cls, *, parameters, **kwargs):
        if parameters is not None:
            kwargs["parameters"] = parameters
        return cls(**kwargs)

    @model_validator(mode="after")
    def _query(self):
        if (
            self.source == "open_meteo"
            and self.api_key is not None
            and not self.api_key.strip()
        ):
            raise ValueError("api_key must be non-empty when supplied")
        xy = reproject_array(np.array([[*self.location, 0.0]]), self.crs, "EPSG:4326")[
            0
        ]
        lon, lat = float(xy[0]), float(xy[1])
        if (
            not np.isfinite([lon, lat]).all()
            or not -180 <= lon <= 180
            or not -90 <= lat <= 90
        ):
            raise ValueError(
                "location cannot be transformed to valid WGS84 coordinates"
            )
        self._wgs84 = (lon, lat)
        return self


class _WeatherRequestArgs(BaseModel):
    """Time interval and observation budget added to each provider query."""

    start: str = Field(description="Inclusive UTC start of the interval")
    end: str = Field(description="Exclusive UTC end of the interval")
    max_observations: int = Field(2_000_000, gt=0)

    @field_validator("start", "end", mode="before")
    @classmethod
    def _time(cls, value):
        try:
            stamp = _stamp(value)
            if np.isnat(stamp):
                raise ValueError("NaT is not a request boundary")
            return str(stamp)
        except (TypeError, ValueError) as exc:
            raise ValueError("Expected a finite UTC-compatible datetime") from exc

    @model_validator(mode="after")
    def _request(self):
        start, end = _ns(self.start), _ns(self.end)
        if start >= end:
            raise ValueError("Expected start < end")
        self._check_window(start, end)
        return self

    def _check_window(self, start, end):
        raise NotImplementedError


class _WeatherDataset(DatasetDescriptor, register=False):
    data_category = "raw"
    result_kind = "time_series_collection"
    python_return_type = (
        "dtcc_core.model.TimeSeries | dtcc_core.model.TimeSeriesCollection"
    )
    export_capabilities = [
        {
            "product": None,
            "canonical": False,
            "web_formats": [],
            "constraints": {},
            "options": {},
            "exclusions": [
                {
                    "formats": ["geojson", "png", "tif"],
                    "reason": "Temporal collection location and observation metadata have no exchange representation",
                }
            ],
        }
    ]
    default_crs = "EPSG:3006"

    def describe(self):
        descriptor = super().describe()
        descriptor["serialization"]["python_only"] = True
        return descriptor

    def create_context(self, args):
        context = super().create_context(args)
        selected = [
            dict(item) for item in self.source if item["service"] == args.source
        ]
        context.metadata.source = selected
        context.metadata.provider = [provider_entry(args.source)]
        context.provenance.sources = [dict(item) for item in selected]
        scalar = isinstance(args.parameters, str)
        kind = "time_series" if scalar else "time_series_collection"
        context.metadata.result_kind = kind
        context.metadata.python_return_type = (
            "dtcc_core.model.TimeSeries"
            if scalar
            else "dtcc_core.model.TimeSeriesCollection"
        )
        context.metadata.data_types = [kind, self.name]
        return context

    def _provider(self, args):
        raise NotImplementedError

    def build(self, args):
        builder, role, attribution = self._provider(args)
        point = Point(x=args.location[0], y=args.location[1])
        point.transform.srs = args.crs
        result = TimeSeriesCollection(
            attributes={
                "dataset": self.name,
                "source": args.source,
                "crs": args.crs,
                "requested_point": point,
                "requested_start": args.start,
                "requested_end_exclusive": args.end,
                "retrieval_time": datetime.now(UTC).isoformat(),
                "attribution": attribution,
            }
        )
        errors = []
        with _Client(args, dataset=self.name) as client:
            builder(args, result, client, *args._wgs84, errors)
            result.attributes["requests"] = client.requests
            result.attributes["download_bytes"] = client.bytes
        _finish_health(result, errors, args.parameter_names)
        return (
            self._single_series(result, args, role)
            if isinstance(args.parameters, str)
            else result
        )

    @staticmethod
    def _single_series(result, args, role):
        if len(result) > 1 or len(result.locations) > 1:
            raise ValueError(
                "A scalar weather request requires at most one series and location"
            )
        location_id, location = next(iter(result.locations.items()), (None, None))
        key = (location_id, args.parameters)
        series = result.series.get(key)
        attributes = {
            **result.attributes,
            "location_id": location_id,
            "location": location,
            "series_metadata": result.series_metadata.get(key, {}),
            "observations": result.observations.get(key, {}),
        }
        if series is None:
            return _WeatherTimeSeries(
                name=args.parameters,
                unit=_UNITS[args.parameters],
                association="sample",
                role=role,
                times=[],
                values=np.empty((0, 1)),
                attributes=attributes,
            )
        return _WeatherTimeSeries(
            name=series.name,
            unit=series.unit,
            description=series.description,
            times=series.times,
            values=series.values,
            dim=series.dim,
            association=series.association,
            role=series.role,
            attributes=attributes,
        )
