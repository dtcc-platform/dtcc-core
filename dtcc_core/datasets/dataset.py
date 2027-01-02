import copy
import json
import re
import tempfile
from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import dataclass
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any, get_args

from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator
from pydantic_core import ErrorType, PydanticCustomError, core_schema

from dtcc_core.model import Bounds
from dtcc_core.model import Geometry as DTCCGeometry
from dtcc_core.model import Object as DTCCObject

from .context import attach_dataset_context
from .schema import (
    DatasetContext,
    DatasetIdentity,
    DatasetMetadata,
    DatasetPresentation,
    DatasetProvenance,
    DatasetRequest,
)

_FORMAT_KIND_MAP = {
    "tif": "raster",
    "tiff": "raster",
    "asc": "raster",
    "png": "raster",
    "jpg": "raster",
    "jpeg": "raster",
    "mp4": "video",
    "geojson": "vector",
    "gpkg": "vector",
    "shp.zip": "vector",
    "obj": "mesh",
    "stl": "mesh",
    "ply": "mesh",
    "vtk": "mesh",
    "vtu": "mesh",
    "xdmf": "mesh",
    "inp": "mesh",
    "bdf": "mesh",
    "glb": "mesh",
    "las": "point_cloud",
    "laz": "point_cloud",
    "copc": "point_cloud",
    "cityjson": "city_model",
    "city.json": "city_model",
    "json.zip": "city_model",
    "dtcc": "model",
}


_FORMAT_MEDIA_TYPE_MAP = {
    "png": "image/png",
    "jpg": "image/jpeg",
    "jpeg": "image/jpeg",
    "mp4": "video/mp4",
    "tif": "image/tiff",
    "tiff": "image/tiff",
    "geojson": "application/geo+json",
    "gpkg": "application/geopackage+sqlite3",
    "shp.zip": "application/zip",
    "obj": "model/obj",
    "stl": "model/stl",
    "glb": "model/gltf-binary",
    "vtk": "application/vnd.vtk",
    "vtu": "application/vnd.vtk.vtu+xml",
    "xdmf": "application/x-xdmf",
    "cityjson": "application/json",
    "city.json": "application/json",
    "json": "application/json",
    "json.zip": "application/zip",
    "tar.gz": "application/gzip",
    "dtcc": "application/vnd.dtcc.model+protobuf",
}


_FORMAT_EXTENSION_MAP = {
    "cityjson": "city.json",
    "glb": "glb",
}


class DatasetBaseArgs(BaseModel):
    """Arguments shared by all datasets: bounds and live-fetch strictness."""

    model_config = ConfigDict(extra="forbid")

    bounds: Sequence[float] = Field(
        ...,
        description="Bounding box [minx, miny, maxx, maxy] or [minx, miny, minz, maxx, maxy, maxz]",
    )
    strict_live: bool = Field(
        False,
        description=(
            "Raise a typed upstream error instead of silently degrading to "
            "partial or empty results when live network fetches fail."
        ),
    )

    @field_validator("bounds")
    @classmethod
    def validate_bounds(cls, v: Sequence[float]):
        """Validate bounds length and order."""
        if len(v) not in (4, 6):
            raise ValueError("Bounds must be 4 or 6 floats")

        # Validate order
        if len(v) == 4:
            if v[0] >= v[2] or v[1] >= v[3]:
                raise ValueError("Invalid bounds: xmin < xmax, ymin < ymax")
        elif len(v) == 6:
            if v[0] >= v[3] or v[1] >= v[4] or v[2] >= v[5]:
                raise ValueError("Invalid bounds: min < max for all dimensions")
        return v


_BUILTIN_ERROR_TYPES = frozenset(get_args(ErrorType))


class _CredentialArgs(BaseModel):
    """Mixin for arguments that hold a credential: validation errors omit all input.

    Declare each credential field as ``SecretStr`` with ``exclude=True``.
    """

    # Applies to str(exc) only; _without_input covers exc.errors() and exc.json().
    model_config = ConfigDict(hide_input_in_errors=True)

    @classmethod
    def __get_pydantic_core_schema__(cls, source, handler):
        # An inherited wrap validator would run inside a subclass's own model
        # validators and miss their errors, so the whole schema is wrapped.
        return core_schema.no_info_wrap_validator_function(
            cls._without_input, handler(source)
        )

    @staticmethod
    def _without_input(values, handler):
        try:
            return handler(values)
        except ValidationError as exc:
            # The input can be the whole request, or a credential under a wrong name.
            title = exc.title
            errors = exc.errors(include_input=False, include_url=False)
        for error in errors:
            # from_exception_data accepts any other type only as a PydanticCustomError.
            if error["type"] not in _BUILTIN_ERROR_TYPES:
                error["type"] = PydanticCustomError(
                    error["type"], error["msg"], error.get("ctx")
                )
        raise ValidationError.from_exception_data(title, errors)


# Query parameters that carry credentials, such as Trafiklab's ``?key=``. The
# secret word must start the name or follow a separator or a known prefix, so
# ``api_key``, ``apikey`` and ``X-Amz-Signature`` match but ``monkey`` does not.
_SECRET_QUERY_PARAM = re.compile(
    r"([?&](?:[a-z0-9]+[_-])*"
    r"(?:api|access|client|private|refresh|secret|session|subscription)?"
    r"(?:key|token|secret|password|passwd|signature|credential|auth|authorization"
    r"|sig)=)[^&#\s'\")]+",
    re.IGNORECASE,
)


def redact_url_secrets(text: str) -> str:
    """Replace the values of credential query parameters in ``text``."""
    return _SECRET_QUERY_PARAM.sub(r"\1REDACTED", text)


class DatasetUpstreamError(RuntimeError):
    """Typed error for live upstream failures.

    Live test suites can use ``failure_class`` to distinguish transient
    upstream outages (connection, timeout, HTTP 5xx) from hard failures such
    as HTTP 4xx or invalid upstream payloads.
    """

    def __init__(
        self,
        *,
        dataset: str,
        operation: str,
        target: str,
        failure_class: str,
        status_code: int | None = None,
        message: str,
    ):
        super().__init__(message)
        self.dataset = dataset
        self.operation = operation
        self.target = target
        self.failure_class = failure_class
        self.status_code = status_code
        self.message = message

    @property
    def is_transient(self) -> bool:
        """Whether the error represents a likely transient upstream issue."""
        return self.failure_class in {"connection", "timeout", "http_5xx"}


@dataclass(frozen=True)
class DatasetExportResult:
    """Result returned by :meth:`DatasetDescriptor.export`."""

    path: Path
    manifest_path: Path | None
    manifest: dict[str, Any] | None
    files: tuple[Path, ...] = ()
    format: str = ""

    def __post_init__(self):
        if not self.files:
            object.__setattr__(self, "files", (Path(self.path),))
        if not self.format:
            object.__setattr__(
                self, "format", self._infer_format_from_export_path(self.path)
            )

    @staticmethod
    def _infer_format_from_export_path(path: Path) -> str:
        # Direct DatasetExportResult construction has no descriptor context.
        # Use only global extension metadata as a compatibility fallback.
        format_extensions = {
            format_name: format_name
            for format_name in {*_FORMAT_KIND_MAP, *_FORMAT_MEDIA_TYPE_MAP}
        }
        for format_name, extension in _FORMAT_EXTENSION_MAP.items():
            format_extensions[extension] = format_name

        path_name = Path(path).name.lower()
        for extension, format_name in sorted(
            format_extensions.items(), key=lambda item: len(item[0]), reverse=True
        ):
            if path_name.endswith(f".{extension.lower()}"):
                return format_name
        return ""

    def publish(
        self,
        *,
        dataset_key: str,
        uploader=None,
        upload_url: str | None = None,
        token: str | None = None,
        idempotency_key: str | None = None,
    ):
        from dtcc_core.datasets.publish import DatasetPackageError, DatasetUploadClient

        if self.manifest_path is None or self.manifest is None:
            raise DatasetPackageError(
                "Cannot publish an export result without a manifest.",
                failure_class="invalid_package",
            )

        resolved_uploader = uploader or DatasetUploadClient.from_config(
            upload_url=upload_url, token=token
        )
        return resolved_uploader.upload_package(
            dataset_key=dataset_key,
            manifest_path=self.manifest_path,
            files=self.files,
            manifest=self.manifest,
            idempotency_key=idempotency_key,
        )


class DatasetDescriptor(ABC):
    """Callable, self-describing dataset."""

    name: str
    title: str | None = None
    description: str = ""
    ArgsModel: BaseModel
    data_category: str = "unknown"
    result_kind: str = "unknown"
    python_return_type: str = "object"
    timeout_hint: int | None = None
    multi_file_formats: Sequence[str] = ()
    # One entry per product: canonical package support, the web formats of
    # export(canonical=True, format=...), their Dataset argument and data
    # precondition constraints, export options, and exclusions with reasons.
    export_capabilities: Sequence[dict[str, Any]] = ()
    # True when a negative face marker of the Dataset's Mesh means ground and
    # a non-negative one a building; its GLB then has terrain and buildings
    # nodes. Markers are free labels otherwise.
    glb_ground_markers: bool = False

    def __init_subclass__(cls, register=True, **kwargs):
        """
        Auto-register dataset subclasses when they're defined.

        Parameters
        ----------
        register
            Whether to auto-register this dataset (default: True). Set to False
            for abstract base classes.
        **kwargs
            Additional keyword arguments passed to super().__init_subclass__
        """
        super().__init_subclass__(**kwargs)

        # Only register if:
        # - registration is enabled (register=True)
        # - class has a name attribute
        # - name is not empty
        if register and hasattr(cls, "name") and cls.name:
            from dtcc_core.datasets.registry import _register_dataset_class

            _register_dataset_class(cls.name, cls)

    def __call__(self, **kwargs):
        args = self.validate(kwargs)
        self._reject_multi_file_bytes_format(getattr(args, "format", None))
        result = self.build(args)
        result = self.prepare_result(result, args)
        context = self._context_for_result(result, args)
        return attach_dataset_context(result, context)

    def validate(self, kwargs):
        if isinstance(kwargs.get("bounds"), Bounds):
            kwargs["bounds"] = kwargs["bounds"].tuple
        args = self.ArgsModel(**kwargs)
        return args

    @abstractmethod
    def build(self, validated_args):
        """Resolve the dataset and return the result."""
        raise NotImplementedError

    def prepare_result(self, result, validated_args):
        """Adapt a public dataset-call result before context is attached.

        Subclasses can override this to migrate selected bare list/dict
        returns to semantic model objects or transitional Dataset v2
        containers without changing internal build/export code paths.
        """
        return result

    def _context_for_result(self, result, args) -> DatasetContext:
        """Build context for a realized result and its validated request."""
        return self.create_context(args)

    # TODO(Dataset v2): keep DatasetDescriptor during migration; Dataset is a
    # public alias below so new code can use the Dataset name without breaking
    # existing registrations.
    def create_context(self, args) -> DatasetContext:
        """Build initial Dataset v2 context from descriptor metadata."""
        parameters = args.model_dump(mode="json")
        descriptor = self.describe()
        title = descriptor.get("title") or self._title_from_identifier(self.name)
        bounds = parameters.get("bounds")
        crs_values = self._context_crs_values(parameters)
        if not crs_values:
            crs_values = self._dedupe_strings(
                self._context_list_attr("default_crs", "crs_values")
            )
        data_category = descriptor.get("data_category")
        result_kind = descriptor.get("result_kind")
        default_processing_step = f"Build dataset '{self.name}'"
        processing_steps = self._context_list_attr("processing_steps")
        if default_processing_step not in processing_steps:
            processing_steps.append(default_processing_step)
        lod = self._context_optional_string(
            parameters.get("lod")
        ) or self._context_attr(
            "lod",
            "level_of_detail",
        )

        return DatasetContext(
            identity=DatasetIdentity(
                name=self.name,
                title=title,
                version=getattr(self, "version", None),
            ),
            metadata=DatasetMetadata(
                description=descriptor.get("description") or "",
                provider=self._context_list_attr("provider", "providers"),
                source=self._context_list_attr("source", "sources", "source_service"),
                license=self._context_attr("license", "license_info"),
                collection_period=self._context_attr("collection_period"),
                crs=crs_values,
                lod=lod,
                data_types=self._dedupe_strings(
                    item
                    for item in (
                        *self._context_list_attr("data_types"),
                        result_kind,
                    )
                    if item
                ),
                formats=list(descriptor.get("supported_formats") or ()),
                geographic_coverage=self._context_attr("geographic_coverage"),
                update_frequency=self._context_attr("update_frequency"),
                data_category=str(data_category) if data_category else None,
                result_kind=str(result_kind) if result_kind else None,
                python_return_type=descriptor.get("python_return_type"),
            ),
            provenance=DatasetProvenance(
                sources=self._context_list_attr("source", "sources", "source_service"),
                processing_steps=processing_steps,
                generated_by=self._context_attr("generated_by")
                or {
                    "package": "dtcc-core",
                    "version": self._package_version(),
                },
                generated_at=self._context_attr("generated_at"),
                derived_from=self._context_list_attr("derived_from"),
            ),
            presentation=self._context_presentation(descriptor, title),
            request=DatasetRequest(
                dataset_name=self.name,
                parameters=parameters,
                bounds=bounds,
            ),
        )

    def _context_presentation(
        self,
        descriptor: dict[str, Any],
        title: str,
    ) -> DatasetPresentation:
        values: dict[str, Any] = {
            "headline": self._context_attr("presentation_headline") or title,
            "summary": self._context_attr("presentation_summary")
            or descriptor.get("description")
            or None,
            "narrative": self._context_list_attr("presentation_narrative"),
            "key_points": self._dedupe_strings(
                self._context_list_attr("key_points", "presentation_key_points")
            ),
            "legend": self._context_attr("legend", "presentation_legend"),
            "annotations": self._context_list_attr("annotations"),
            "view_hints": self._context_attr("view_hints", "presentation_view_hints"),
            "warnings": self._dedupe_strings(
                self._context_list_attr("warnings", "presentation_warnings")
            ),
            "limitations": self._dedupe_strings(
                self._context_list_attr("limitations", "presentation_limitations")
            ),
        }

        presentation = descriptor.get("presentation")
        if presentation is None:
            return DatasetPresentation(**values)
        if not isinstance(presentation, dict):
            raise ValueError(
                f"Dataset '{self.name}' descriptor presentation must be a mapping."
            )

        allowed = set(DatasetPresentation.model_fields)
        unknown = sorted(set(presentation) - allowed)
        if unknown:
            raise ValueError(
                f"Dataset '{self.name}' descriptor presentation has unsupported "
                f"field {unknown[0]!r}."
            )

        for key, value in presentation.items():
            if value is not None:
                values[key] = value

        if not values.get("headline"):
            values["headline"] = title
        if not values.get("summary"):
            values["summary"] = descriptor.get("description") or None
        return DatasetPresentation(**values)

    @staticmethod
    def _dedupe_strings(values) -> list[str]:
        strings: list[str] = []
        for value in values:
            if value is None:
                continue
            text = str(value)
            if text and text not in strings:
                strings.append(text)
        return strings

    @staticmethod
    def _context_optional_string(value: Any) -> str | None:
        if value is None:
            return None
        if hasattr(value, "name"):
            return str(value.name)
        return str(value)

    @classmethod
    def _context_crs_values(cls, parameters: dict[str, Any]) -> list[str]:
        crs = parameters.get("crs")
        if crs is None:
            return []
        if isinstance(crs, (list, tuple, set)):
            return cls._dedupe_strings(crs)
        return cls._dedupe_strings((crs,))

    def _context_attr(self, *names: str) -> Any | None:
        for name in names:
            value = getattr(self, name, None)
            if value is not None:
                return value
        return None

    def _context_list_attr(self, *names: str) -> list[Any]:
        values: list[Any] = []
        for name in names:
            value = getattr(self, name, None)
            if value is None:
                continue
            if isinstance(value, (list, tuple, set)):
                values.extend(value)
            else:
                values.append(value)

        deduped: list[Any] = []
        seen: set[str] = set()
        for value in values:
            marker = (
                json.dumps(value, sort_keys=True)
                if isinstance(value, dict)
                else str(value)
            )
            if marker not in seen:
                deduped.append(value)
                seen.add(marker)
        return deduped

    def show_options(self):
        return self.ArgsModel.model_json_schema()

    @staticmethod
    def _normalize_format_values(value: Any) -> list[str]:
        if value is None:
            return []
        if not isinstance(value, list):
            value = [value]
        formats = []
        for item in value:
            if item is None:
                continue
            fmt = str(item).strip().lower()
            if fmt and fmt not in {"none", "null"} and fmt not in formats:
                formats.append(fmt)
        return formats

    @classmethod
    def extract_supported_formats_from_schema(cls, schema: dict[str, Any]) -> list[str]:
        """Extract supported ``format`` values from a Pydantic JSON schema."""
        properties = schema.get("properties", {}) if isinstance(schema, dict) else {}
        format_prop = (
            properties.get("format", {}) if isinstance(properties, dict) else {}
        )
        if not isinstance(format_prop, dict):
            return []

        formats = []
        formats.extend(cls._normalize_format_values(format_prop.get("enum")))
        if "const" in format_prop:
            formats.extend(cls._normalize_format_values(format_prop.get("const")))

        any_of = format_prop.get("anyOf")
        if isinstance(any_of, list):
            for variant in any_of:
                if not isinstance(variant, dict):
                    continue
                formats.extend(cls._normalize_format_values(variant.get("enum")))
                if "const" in variant:
                    formats.extend(cls._normalize_format_values(variant.get("const")))

        if not formats:
            formats.extend(cls._normalize_format_values(format_prop.get("default")))

        deduped = []
        for fmt in formats:
            if fmt not in deduped:
                deduped.append(fmt)
        return deduped

    def list_supported_formats(self) -> list[str]:
        """Return serialized output formats supported by this dataset."""
        explicit_formats = getattr(self, "supported_formats", None)
        if explicit_formats is not None and not callable(explicit_formats):
            return self._normalize_format_values(explicit_formats)
        return self.extract_supported_formats_from_schema(self.show_options())

    @staticmethod
    def format_kind(format: str) -> str:
        """Return a coarse data kind for a serialized output format."""
        return _FORMAT_KIND_MAP.get(str(format).lower(), "unknown")

    @staticmethod
    def format_media_type(format: str) -> str:
        """Return the default HTTP media type for a serialized output format."""
        return _FORMAT_MEDIA_TYPE_MAP.get(
            str(format).lower(), "application/octet-stream"
        )

    @staticmethod
    def format_extension(format: str) -> str:
        """Return the recommended filename extension for a format value."""
        fmt = str(format).lower()
        return _FORMAT_EXTENSION_MAP.get(fmt, fmt)

    def format_metadata(self) -> list[dict[str, Any]]:
        """Return JSON-safe metadata for each supported serialized format."""
        multi_file_formats = {
            str(fmt).lower() for fmt in getattr(self, "multi_file_formats", ())
        }
        return [
            {
                "format": fmt,
                "extension": self.format_extension(fmt),
                "media_type": self.format_media_type(fmt),
                "data_kind": self.format_kind(fmt),
                "multi_file": fmt in multi_file_formats,
            }
            for fmt in self.list_supported_formats()
        ]

    @staticmethod
    def _title_from_identifier(identifier: str) -> str:
        return str(identifier).replace("_", " ").replace("-", " ").title()

    @staticmethod
    def _package_version() -> str:
        try:
            return version("dtcc-core")
        except PackageNotFoundError:
            return "0.9.9dev"

    def describe(self) -> dict[str, Any]:
        """Return the dataset contract used by Python clients and web services."""
        args_schema = self.show_options()
        formats = self.list_supported_formats()
        schema_properties = (
            args_schema.get("properties", {}) if isinstance(args_schema, dict) else {}
        )
        return {
            "name": self.name,
            "title": getattr(self, "title", None)
            or self._title_from_identifier(self.name),
            "description": self.description,
            "data_category": getattr(self, "data_category", "unknown"),
            "result_kind": getattr(self, "result_kind", "unknown"),
            "python_return_type": getattr(self, "python_return_type", "object"),
            "args_schema": args_schema,
            "supported_formats": formats,
            "formats": self.format_metadata(),
            "multi_file_formats": list(getattr(self, "multi_file_formats", ())),
            "export": copy.deepcopy(list(self.export_capabilities)),
            "timeout_hint": getattr(self, "timeout_hint", None),
            "serialization": {
                "python_object_when_format_omitted": True,
                "bytes_when_format_is_set": bool(formats),
                "format_parameter": "format" in schema_properties,
            },
        }

    def _infer_format_from_path(self, path: Path) -> str:
        """Infer a dataset format from a path suffix."""
        candidates = sorted(
            (
                (item["extension"], item["format"])
                for item in self.format_metadata()
                if item.get("extension") and item.get("format")
            ),
            key=lambda item: len(item[0]),
            reverse=True,
        )
        path_name = path.name.lower()
        for extension, format_name in candidates:
            if path_name.endswith(f".{extension.lower()}"):
                return format_name

        supported_formats = ", ".join(self.list_supported_formats()) or "none"
        raise ValueError(
            f"Could not infer export format from '{path}'. "
            f"Pass format explicitly. Supported formats: {supported_formats}"
        )

    def _build_manifest(
        self,
        args,
        path: Path,
        *,
        manifest_id: str | None = None,
        title: str | None = None,
        description: str | None = None,
    ) -> dict[str, Any]:
        """Build a manifest for a concrete exported dataset request."""
        manifest = self.describe()
        manifest["manifest_schema_version"] = "dtcc-dataset-manifest-v1"
        manifest["created_by"] = {
            "package": "dtcc-core",
            "version": self._package_version(),
        }
        parameters = args.model_dump(mode="json")
        product = getattr(args, "product", None)

        if manifest_id is not None:
            manifest["id"] = manifest_id
        if title is not None:
            manifest["title"] = title
        if description is not None:
            manifest["description"] = description

        manifest["file"] = path.name
        manifest["format"] = getattr(args, "format", None)
        if manifest["format"] is not None:
            manifest["media_type"] = self.format_media_type(manifest["format"])
            manifest["data_kind"] = self.format_kind(manifest["format"])
        if product is not None:
            manifest["product"] = product
        manifest["bounds"] = list(parameters["bounds"])
        manifest["parameters"] = parameters
        manifest.update(self.export_manifest_metadata(args, path))
        return manifest

    def export_manifest_metadata(self, args, path: Path) -> dict[str, Any]:
        """Return dataset-specific metadata for an exported artifact."""
        return {}

    def _export_payload(self, args) -> tuple[Any, dict[str, Any]]:
        """Return the payload and extra sidecar fields for one export.

        The payload is serialized bytes or text, except for a multi-file
        format, where it is the built object that :meth:`export` saves
        straight to the destination. The default builds the payload and adds
        nothing. A dataset whose manifest needs the realization's results
        overrides this to build once.
        """
        if self._is_multi_file_format(args.format):
            return self.build(args.model_copy(update={"format": None})), {}
        return self.build(args), {}

    def _is_multi_file_format(self, format: str | None) -> bool:
        """Return whether ``format`` is saved as a main file plus companions."""
        if format is None:
            return False
        multi_file_formats = {
            str(fmt).lower() for fmt in getattr(self, "multi_file_formats", ())
        }
        return str(format).lower() in multi_file_formats

    def _reject_multi_file_bytes_format(self, format: str | None) -> None:
        """Raise when a multi-file format is requested as a single bytes payload.

        Bytes hold one file, so the companion files of a multi-file format,
        such as the ``.h5`` file an ``.xdmf`` file points to, would be lost.
        """
        if self._is_multi_file_format(format):
            raise ValueError(
                f"Format {format!r} writes more than one file and cannot be "
                f"returned as bytes. Use {self.name}.export(path) to write all "
                f"files, or call {self.name}() without format and save the "
                f"result with .save(path)."
            )

    def _save_multi_file_payload(self, payload: Any, output_path: Path) -> tuple:
        """Save ``payload`` with its companion files next to ``output_path``.

        The object is saved in a temporary folder beside the destination, so
        the companion files keep the names the main file refers to. The
        companions are then moved into place, and the main file last, so it
        never appears without them. Returns the main file followed by its
        companions.
        """
        if not hasattr(payload, "save"):
            raise TypeError(
                f"Multi-file export requires an object with save(), "
                f"got {type(payload).__name__}."
            )
        with tempfile.TemporaryDirectory(dir=output_path.parent) as tmpdir:
            staged_main = Path(tmpdir) / output_path.name
            payload.save(staged_main)
            staged_files = sorted(
                item for item in Path(tmpdir).iterdir() if item.is_file()
            )
            if staged_main not in staged_files:
                raise RuntimeError(f"Saving {output_path.name} wrote no main file.")
            companions = []
            for staged in staged_files:
                if staged != staged_main:
                    destination = output_path.parent / staged.name
                    staged.replace(destination)
                    companions.append(destination)
            staged_main.replace(output_path)
        return (output_path, *companions)

    @staticmethod
    def _sanitize_publish_filename(value: str) -> str:
        filename = str(value).strip().replace(" ", "_").replace("-", "_").lower()
        sanitized = "".join(
            char if char.isalnum() or char in {"_", "."} else "_" for char in filename
        )
        while "__" in sanitized:
            sanitized = sanitized.replace("__", "_")
        return sanitized.strip("_")

    def _default_publish_filename(
        self, *, format: str | None, kwargs: dict[str, Any]
    ) -> str:
        if format is None:
            raise ValueError("publish() requires format when filename is omitted")

        extension = self.format_extension(format)
        product = kwargs.get("product")
        stem = self.name if product in {None, "", "field"} else f"{self.name}_{product}"
        filename = f"{self._sanitize_publish_filename(stem)}.{extension}"
        if (
            filename.startswith(".")
            or filename.startswith("/")
            or filename.startswith("\\")
            or ".." in filename
        ):
            raise ValueError(f"Unsafe generated publish filename: {filename!r}")
        return filename

    @staticmethod
    def _validate_publish_filename(value: str | Path) -> Path:
        filename = str(value)
        path = Path(filename)
        if (
            not filename
            or path.is_absolute()
            or path.name != filename
            or filename in {".", ".."}
            or filename.startswith(".")
            or "/" in filename
            or "\\" in filename
            or ".." in filename
        ):
            raise ValueError(f"Unsafe publish filename: {filename!r}")
        return path

    def _reject_multi_file_publish_format(self, format: str) -> None:
        if self._is_multi_file_format(format):
            from dtcc_core.datasets.publish import DatasetPackageError

            raise DatasetPackageError(
                f"publish() does not support multi-file format {format!r}.",
                failure_class="invalid_package",
            )

    def export(
        self,
        path: str | Path,
        *,
        format: str | None = None,
        manifest: bool = True,
        manifest_path: str | Path | None = None,
        manifest_id: str | None = None,
        title: str | None = None,
        description: str | None = None,
        **kwargs,
    ) -> DatasetExportResult:
        """Export a serialized dataset artifact and optional manifest to disk.

        Parameters
        ----------
        path
            Output path for the serialized dataset file. A multi-file format
            such as ``xdmf`` also writes its companion files, such as the
            ``.h5`` file, next to it.
        format
            Dataset format. If omitted, inferred from ``path``.
        manifest
            Whether to write an Atlas-style manifest sidecar.
        manifest_path
            Optional manifest output path. Defaults to ``path`` with
            ``.manifest.json`` as suffix.
        manifest_id
            Optional manifest ``id`` value to include.
        title
            Optional manifest title override.
        description
            Optional manifest description override.
        **kwargs
            Dataset arguments passed to the dataset build call.

        Returns
        -------
        DatasetExportResult
            Paths and manifest data for the exported artifact.
        """
        output_path = Path(path)
        output_format = format or self._infer_format_from_path(output_path)

        request_kwargs = dict(kwargs)
        request_kwargs["format"] = output_format
        args = self.validate(request_kwargs)
        if self._is_multi_file_format(output_format):
            extension = self.format_extension(output_format)
            if output_path.suffix != f".{extension}":
                raise ValueError(
                    f"Format {output_format!r} writes companion files that the "
                    f"main file refers to by name, so the path must end in "
                    f".{extension}, got {output_path.name!r}."
                )
        payload, manifest_extra = self._export_payload(args)

        output_path.parent.mkdir(parents=True, exist_ok=True)
        files: tuple[Path, ...] = (output_path,)
        if self._is_multi_file_format(output_format):
            files = self._save_multi_file_payload(payload, output_path)
        elif isinstance(payload, str):
            output_path.write_text(payload, encoding="utf-8")
        elif isinstance(payload, (bytes, bytearray)):
            output_path.write_bytes(payload)
        else:
            raise TypeError(
                f"Dataset export requires a serialized bytes or string payload, "
                f"got {type(payload).__name__}. Pass a supported format."
            )

        exported_manifest = None
        exported_manifest_path = None
        if manifest:
            exported_manifest_path = (
                Path(manifest_path)
                if manifest_path is not None
                else output_path.with_suffix(".manifest.json")
            )
            exported_manifest = self._build_manifest(
                args,
                output_path,
                manifest_id=manifest_id,
                title=title,
                description=description,
            )
            exported_manifest.update(manifest_extra)
            exported_manifest_path.parent.mkdir(parents=True, exist_ok=True)
            exported_manifest_path.write_text(
                json.dumps(exported_manifest, indent=2) + "\n",
                encoding="utf-8",
            )

        return DatasetExportResult(
            path=output_path,
            manifest_path=exported_manifest_path,
            manifest=exported_manifest,
            files=files,
            format=output_format,
        )

    def publish(
        self,
        *,
        dataset_key: str,
        format: str | None = None,
        filename: str | Path | None = None,
        output_dir: str | Path | None = None,
        keep_export: bool = False,
        manifest_id: str | None = None,
        title: str | None = None,
        description: str | None = None,
        upload_url: str | None = None,
        token: str | None = None,
        idempotency_key: str | None = None,
        uploader=None,
        **kwargs,
    ):
        if filename is None:
            output_filename = Path(
                self._default_publish_filename(format=format, kwargs=kwargs)
            )
        else:
            output_filename = self._validate_publish_filename(filename)

        output_format = format or self._infer_format_from_path(output_filename)
        self._reject_multi_file_publish_format(output_format)

        if keep_export:
            package_dir = Path(output_dir) if output_dir is not None else Path(".")
            package_dir.mkdir(parents=True, exist_ok=True)
            package = self.export(
                package_dir / output_filename,
                format=output_format,
                manifest_id=manifest_id,
                title=title,
                description=description,
                **kwargs,
            )
            return package.publish(
                dataset_key=dataset_key,
                uploader=uploader,
                upload_url=upload_url,
                token=token,
                idempotency_key=idempotency_key,
            )

        with tempfile.TemporaryDirectory() as tmpdir:
            package = self.export(
                Path(tmpdir) / output_filename,
                format=output_format,
                manifest_id=manifest_id,
                title=title,
                description=description,
                **kwargs,
            )
            return package.publish(
                dataset_key=dataset_key,
                uploader=uploader,
                upload_url=upload_url,
                token=token,
                idempotency_key=idempotency_key,
            )

    def __repr__(self):
        from dtcc_core.common._display import format_repr

        return format_repr(
            type(self).__name__,
            [
                ("name", self.name),
                ("result_kind", self.result_kind),
                ("return_type", self.python_return_type),
            ],
        )

    def __str__(self):
        return repr(self)

    def info(self, print: bool = True) -> str | None:
        """Print dataset description and parameter help; return text with print=False."""
        import builtins

        from dtcc_core.common._display import format_info

        schema = self.show_options()
        required = schema.get("required", [])
        rows = [
            (
                "*" if name in required else "",
                name,
                self._schema_type_label(param),
                self._schema_default_label(param, name in required),
                param.get("description", ""),
            )
            for name, param in schema.get("properties", {}).items()
        ]
        sections = []
        if self.description:
            sections.append(("Description", None, self.description))
        sections.append(
            (
                "Available parameters",
                ("", "Parameter", "Type", "Default", "Description"),
                rows or [("", "No parameters defined", "", "", "")],
            )
        )
        sections.append(("", None, "* = required parameter"))
        summary = format_info(f"Dataset: {self.name}", sections)
        if print:
            builtins.print(summary)
            return None
        return summary

    @staticmethod
    def _schema_type_label(param_info: dict[str, Any]) -> str:
        if "anyOf" in param_info:
            types = [
                DatasetDescriptor._schema_type_label(item)
                for item in param_info["anyOf"]
            ]
            return " | ".join(types)
        if "items" in param_info:
            item_type = param_info["items"].get("type", "any")
            return f"array of {item_type}"
        return str(param_info.get("type", "any"))

    @staticmethod
    def _schema_default_label(param_info: dict[str, Any], is_required: bool) -> str:
        if is_required or "default" not in param_info:
            return ""
        default_val = param_info["default"]
        if default_val is None:
            return ""
        if isinstance(default_val, str):
            return default_val
        try:
            return json.dumps(default_val, sort_keys=True)
        except TypeError:
            return str(default_val)

    @staticmethod
    def parse_bounds(bounds: Sequence[float]) -> Bounds:
        """Convert bounds list to a Bounds object.

        Parameters
        ----------
        bounds
            [minx, miny, maxx, maxy] or [minx, miny, minz, maxx, maxy, maxz]

        Returns
        -------
        Bounds
            Bounds object
        """
        if len(bounds) == 4:
            return Bounds(
                xmin=bounds[0], ymin=bounds[1], xmax=bounds[2], ymax=bounds[3]
            )
        elif len(bounds) == 6:
            return Bounds(
                xmin=bounds[0],
                ymin=bounds[1],
                zmin=bounds[2],
                xmax=bounds[3],
                ymax=bounds[4],
                zmax=bounds[5],
            )
        else:
            raise ValueError(f"Bounds must be 4 or 6 floats, got {len(bounds)}")

    @staticmethod
    def point_within_bounds(
        x: float, y: float, bounds: Bounds, tol: float = 1e-6
    ) -> bool:
        """Check whether a 2D point lies within bounds in the same CRS."""
        return (
            bounds.xmin - tol <= x <= bounds.xmax + tol
            and bounds.ymin - tol <= y <= bounds.ymax + tol
        )

    @staticmethod
    def build_upstream_error(
        dataset: str,
        operation: str,
        target: str,
        exc: Exception,
        *,
        include_error_text: bool = True,
    ) -> DatasetUpstreamError:
        """Classify request-layer failures into a typed upstream error.

        Credential query values in the message are redacted. A request that
        sends its credential in a header passes ``include_error_text=False``:
        ``requests`` can repeat header values in its error text, so the message
        then names only the error type and HTTP status.
        """
        try:
            import requests
        except ImportError:
            requests = None

        failure_class = "request"
        status_code = None

        if requests is not None:
            if isinstance(exc, requests.Timeout):
                failure_class = "timeout"
            # SSLError subclasses ConnectionError, but a certificate or TLS
            # failure is not a transient outage.
            elif isinstance(exc, requests.exceptions.SSLError):
                failure_class = "tls"
            elif isinstance(exc, requests.ConnectionError):
                failure_class = "connection"
            elif isinstance(exc, requests.HTTPError):
                response = getattr(exc, "response", None)
                status_code = getattr(response, "status_code", None)
                if status_code is not None and 500 <= status_code <= 599:
                    failure_class = "http_5xx"
                elif status_code is not None and 400 <= status_code <= 499:
                    failure_class = "http_4xx"
                else:
                    failure_class = "http_error"
            elif isinstance(exc, requests.RequestException):
                failure_class = "request"

        if include_error_text:
            detail = str(exc)
        else:
            detail = type(exc).__name__
            if status_code is not None:
                detail += f" (HTTP {status_code})"
        # requests puts the full URL, query string included, in its errors.
        message = redact_url_secrets(
            f"{dataset} {operation} failed for {target}: {detail}"
        )
        return DatasetUpstreamError(
            dataset=dataset,
            operation=operation,
            target=target,
            failure_class=failure_class,
            status_code=status_code,
            message=message,
        )

    @staticmethod
    def serialize_upstream_error(exc: DatasetUpstreamError) -> dict[str, Any]:
        """Convert a typed upstream error into JSON-safe metadata."""
        return {
            "dataset": exc.dataset,
            "operation": exc.operation,
            "target": exc.target,
            "failure_class": exc.failure_class,
            "status_code": exc.status_code,
            "message": exc.message,
            "is_transient": exc.is_transient,
        }

    @classmethod
    def apply_result_health_metadata(
        cls,
        attributes: dict[str, Any],
        *,
        upstream_errors: Sequence[DatasetUpstreamError],
        stations_skipped_upstream: int = 0,
        requested_parameters: Sequence[Any] | None = None,
        fetched_parameters: Sequence[Any] | None = None,
    ) -> None:
        """Attach a uniform graceful-degradation contract to result metadata."""
        serialized_errors = [
            cls.serialize_upstream_error(exc) for exc in upstream_errors
        ]
        attributes["partial_result"] = bool(serialized_errors)
        attributes["upstream_error_count"] = len(serialized_errors)
        attributes["upstream_errors"] = serialized_errors
        attributes["stations_skipped_upstream"] = stations_skipped_upstream

        if requested_parameters is not None:
            attributes["requested_parameters"] = list(requested_parameters)
        if fetched_parameters is not None:
            attributes["fetched_parameters"] = list(fetched_parameters)

    @staticmethod
    def export_to_bytes(
        obj: DTCCObject | DTCCGeometry | list[DTCCObject] | list[DTCCGeometry],
        format: str,
        save_callable=None,
        **save_kwargs,
    ) -> bytes:
        """Export object to bytes.

        Parameters
        ----------
        obj
            Object with .save() method
        format
            File format extension
        save_callable
            Custom save function
        **save_kwargs
            Passed to obj.save()

        Returns
        -------
        bytes
            File contents as bytes
        """
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpfile = Path(tmpdir) / f"data.{format}"
            if save_callable is not None:
                save_callable(obj, tmpfile, **save_kwargs)
            else:
                obj.save(tmpfile, **save_kwargs)
            return Path(tmpfile).read_bytes()


def geojson_bytes(model, **options) -> bytes:
    """Serialize ``model.to_geojson(crs="EPSG:4326", **options)`` as compact JSON."""
    payload = model.to_geojson(crs="EPSG:4326", **options)
    return json.dumps(payload, separators=(",", ":"), allow_nan=False).encode("utf-8")


Dataset = DatasetDescriptor
