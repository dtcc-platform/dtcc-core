"""Legacy v2 and canonical v3 Dataset Package I/O."""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import tempfile
import warnings
import zipfile
from dataclasses import dataclass, replace
from inspect import signature
from pathlib import Path

from dtcc_core.datasets._glb import (
    _SAMPLED_POINTS,
    _SHORT_STREAMLINES,
    _UNMESHABLE_SURFACES,
    _UNMESHED_BUILDINGS,
    _GlbArtifact,
    _prepare_glb_artifact,
    _write_glb_artifact,
)
from dtcc_core.datasets.dataset import DatasetDescriptor
from dtcc_core.datasets.schema import (
    DatasetArtifact,
    DatasetContext,
    DatasetManifest,
    RasterPlacement,
    RasterRendering,
)

CANONICAL_MANIFEST_VERSION = "dtcc-dataset-manifest-v3"
CANONICAL_ARTIFACT = "artifacts/model.dtcc"


@dataclass(frozen=True)
class DatasetPackage:
    """Object-first Dataset export package."""

    path: Path
    manifest_path: Path
    manifest: DatasetManifest
    artifacts: tuple[DatasetArtifact, ...]
    files: tuple[Path, ...]
    package_format: str

    def publish(
        self,
        *,
        dataset_key: str,
        uploader=None,
        upload_url: str | None = None,
        token: str | None = None,
        idempotency_key: str | None = None,
    ):
        """Publish an artifact or canonical model package through dtcc-upload.

        A RasterTileCollection package, empty or not, is refused before any
        upload configuration is read or an uploader is used.
        """
        if any(
            artifact.role == "canonical_model"
            and artifact.model_type == "RasterTileCollection"
            for artifact in self.artifacts
        ):
            raise NotImplementedError(
                "Publishing a RasterTileCollection package is not supported."
            )
        from dtcc_core.datasets.publish import DatasetUploadClient

        resolved_uploader = uploader or DatasetUploadClient.from_config(
            upload_url=upload_url,
            token=token,
        )
        manifest_payload = self.manifest.model_dump(mode="json")

        if self.package_format == "directory":
            artifact_files = self._directory_artifact_files()
            return resolved_uploader.upload_package(
                dataset_key=dataset_key,
                manifest_path=self.manifest_path,
                files=artifact_files,
                manifest=manifest_payload,
                idempotency_key=idempotency_key,
            )

        if self.package_format == "dtccpkg":
            with tempfile.TemporaryDirectory() as tmpdir:
                package_dir = Path(tmpdir) / _safe_stem(self.path.stem)
                manifest_path, artifact_files = self._extract_archive_package(
                    package_dir
                )
                return resolved_uploader.upload_package(
                    dataset_key=dataset_key,
                    manifest_path=manifest_path,
                    files=artifact_files,
                    manifest=manifest_payload,
                    idempotency_key=idempotency_key,
                )

        raise ValueError(f"Unsupported Dataset package format: {self.package_format}")

    def _directory_artifact_files(self) -> tuple[Path, ...]:
        package_dir = self.manifest_path.parent
        artifact_files = tuple(
            package_dir / artifact.path for artifact in self.artifacts
        )
        missing = [path for path in artifact_files if not path.is_file()]
        if missing:
            raise ValueError(
                f"Dataset package artifact file does not exist: {missing[0]}"
            )
        return artifact_files

    def _extract_archive_package(
        self, package_dir: Path
    ) -> tuple[Path, tuple[Path, ...]]:
        if not self.path.is_file():
            raise ValueError(f"Dataset package archive does not exist: {self.path}")
        package_dir.mkdir(parents=True, exist_ok=False)
        with zipfile.ZipFile(self.path) as archive:
            if self.manifest.schema_version == CANONICAL_MANIFEST_VERSION:
                from .publish import _validate_package_path

                entries = archive.infolist()
                expected = {
                    "manifest.json",
                    *(_validate_package_path(a.path) for a in self.artifacts),
                }
                names = [entry.filename for entry in entries]
                if len(names) != len(set(names)) or set(names) != expected:
                    raise ValueError(
                        "Canonical archive members must match the manifest exactly"
                    )
                if archive.getinfo("manifest.json").file_size > 4 * 1024 * 1024:
                    raise ValueError("Package manifest exceeds 4 MiB limit")
                for artifact in self.artifacts:
                    if archive.getinfo(artifact.path).file_size != artifact.size:
                        raise ValueError("Artifact size does not match manifest")
            manifest_path = package_dir / "manifest.json"
            _extract_zip_member(archive, "manifest.json", manifest_path)
            artifact_files = []
            for artifact in self.artifacts:
                artifact_path = package_dir / artifact.path
                _extract_zip_member(archive, artifact.path, artifact_path)
                artifact_files.append(artifact_path)
        return manifest_path, tuple(artifact_files)


def export_model_package(
    obj,
    path: str | Path,
    *,
    format: str | None = None,
    canonical: bool = False,
    validate_schema: bool = True,
    field: str | None = None,
    band: int | None = None,
    colormap: str | None = None,
    value_range=None,
    unit: str | None = None,
) -> DatasetPackage:
    """Export a dataset realization; canonical=True opts into the v3 contract.

    In canonical mode, format selects an optional supplemental artifact. With no
    format, only the canonical model is written. Legacy v2 export remains the
    default until its producers and consumers have migrated.
    Canonical exports validate the standard semantic schema by default. Set
    validate_schema=False to bypass semantics while retaining native admission.

    Canonical format="png" or "tif" writes a map-placed image or GeoTIFF of a
    Raster, or of the Raster returned by the model's to_raster(field=None)
    hook. field selects what the hook renders; band, colormap and value_range
    (two finite ordered numbers) control the PNG colours; unit overrides the
    recorded unit. An option that does not apply raises before anything is
    written.

    Canonical format="glb" writes a placed GLB of a Mesh, a
    BuildingCollection, a City, a PointCloud or a StreamlineCollection, the
    types that admit it, in a projected CRS in metres (a compound CRS by its
    horizontal part, with a vertical axis in metres). Positions are float32
    relative to the placement origin recorded in the manifest. A Mesh from a
    Dataset that declares ``glb_ground_markers``, with both negative (ground)
    and non-negative face markers, is split into ``terrain`` and
    ``buildings`` child nodes of the root. A
    BuildingCollection gives one child node per building with LOD1, LOD2 or
    LOD3 MultiSurface geometry, named by the building id, with the id and
    the attributes as node extras; the manifest warnings count the
    buildings left out, and name each building with surfaces that could not
    be meshed as given, which are cleaned and meshed again or left out. A City gives a ``terrain`` child node with its
    terrain mesh, then a ``buildings`` child node holding those building
    nodes. A PointCloud gives one POINTS primitive of at most 5,000,000
    rows by default, or as many as the ``DTCC_GLB_POINT_CAP`` environment
    variable sets, with their classification and intensity as raw
    attributes and colours from their classes; a larger cloud is sampled to
    that many distinct rows, and the manifest warnings count the rest. A
    StreamlineCollection gives one LINES primitive of its lines of two or
    more vertices; the manifest warnings count the others. A count describes
    its own GLB: every canonical export leaves out the counts its model's
    context carries. On a Mesh or StreamlineCollection with Fields, field
    (else the only Field, else the
    glb ``field`` default of the Dataset's export entry) selects the Field
    written as a raw vertex attribute and as colours, which colormap,
    value_range and unit control as for PNG; band does not apply. Legacy
    packages refuse glb.
    """
    options = dict(
        field=field, band=band, colormap=colormap, value_range=value_range, unit=unit
    )
    context = getattr(obj, "dataset_context", None)
    if context is None:
        raise ValueError(
            "Cannot export Dataset package: this object has no DatasetContext."
        )
    if canonical:
        return _export_canonical_package(
            obj, Path(path), _normalize_format(format), validate_schema, options
        )
    if context.identity.name == "printable_city_tiles":
        raise ValueError(
            "Use export(path, canonical=True) for a printable city tiles package "
            "or export_stl(folder=...) for STLs"
        )

    if validate_schema is not True:
        raise ValueError(
            "validate_schema applies to canonical packages; pass canonical=True"
        )
    given = [name for name, value in options.items() if value is not None]
    if given:
        raise ValueError(
            f"{', '.join(given)} applies to canonical PNG/GeoTIFF/GLB packages; "
            "pass canonical=True"
        )

    target_path = Path(path)
    package_format = (
        "dtccpkg" if target_path.suffix.lower() == ".dtccpkg" else "directory"
    )
    artifact_format = _normalize_format(format) or _default_format(obj)
    if artifact_format is None:
        raise ValueError(
            f"Cannot infer a safe export format for {type(obj).__name__}. "
            "Pass format= explicitly when a serializer is available."
        )
    if artifact_format == "glb":
        raise ValueError(
            'format="glb" applies to canonical packages; pass canonical=True'
        )
    _warn_if_health_is_dropped(context)

    if package_format == "directory":
        package_dir = target_path
        if package_dir.exists() and package_dir.is_file():
            raise ValueError(f"Dataset package path is a file: {package_dir}")
        if package_dir.exists() and any(package_dir.iterdir()):
            raise ValueError(
                f"Dataset package directory already exists and is not empty: "
                f"{package_dir}"
            )
        return _write_directory_package(
            obj,
            package_dir,
            artifact_format=artifact_format,
            package_path=package_dir,
            package_format=package_format,
        )

    target_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmpdir:
        package_dir = Path(tmpdir) / _safe_stem(target_path.stem)
        package = _write_directory_package(
            obj,
            package_dir,
            artifact_format=artifact_format,
            package_path=target_path,
            package_format=package_format,
        )
        with zipfile.ZipFile(target_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for file_path in package.files:
                zf.write(file_path, file_path.relative_to(package_dir).as_posix())
        return DatasetPackage(
            path=target_path,
            manifest_path=Path("manifest.json"),
            manifest=package.manifest,
            artifacts=package.artifacts,
            files=(target_path,),
            package_format=package_format,
        )


def _warn_if_health_is_dropped(context: DatasetContext) -> None:
    """Warn that a legacy v2 package drops health that is not complete."""
    health = context.health
    if health is None or health.get("status") == "complete":
        return
    warnings.warn(
        f"A legacy v2 Dataset package does not record DatasetContext health "
        f"(status {health.get('status')!r}); pass canonical=True to keep it.",
        UserWarning,
        stacklevel=4,
    )


def _write_directory_package(
    obj,
    package_dir: Path,
    *,
    artifact_format: str | None,
    package_path: Path,
    package_format: str,
    canonical_data: bytes | None = None,
    raster_artifact: tuple | None = None,
    mesh_artifact: _GlbArtifact | None = None,
    tiles: list | None = None,
    print_tiles: bool = False,
) -> DatasetPackage:
    artifact_dir = package_dir / "artifacts"
    artifact_dir.mkdir(parents=True, exist_ok=True)

    context = obj.dataset_context
    canonical_path = package_dir / CANONICAL_ARTIFACT
    if canonical_data is not None:
        canonical_path.write_bytes(canonical_data)
    artifact_path = canonical_path
    web_bounds = placement = None
    if print_tiles:
        from .printable_city_tiles import _print_preview, _write_print_files

        _write_print_files(obj, artifact_dir)
        web_bounds = _write_geojson_payload(
            _print_preview(obj), artifact_dir / "preview.geojson"
        )
    if artifact_format is not None:
        extension = DatasetDescriptor.format_extension(artifact_format)
        artifact_stem = _artifact_stem(obj, context)
        artifact_path = artifact_dir / f"{artifact_stem}.{extension}"
        if canonical_data is not None and artifact_path == canonical_path:
            raise ValueError(
                "Supplemental artifact collides with the canonical model path"
            )
        if canonical_data is not None and artifact_format == "geojson":
            web_bounds = _write_web_geojson(obj, artifact_path)
        elif raster_artifact is not None:
            placement = RasterPlacement(
                **_write_raster_artifact(
                    artifact_path, artifact_format, *raster_artifact
                )
            )
        elif mesh_artifact is not None:
            placement = _write_glb_artifact(
                artifact_path,
                mesh_artifact.mesh,
                mesh_artifact.crs,
                mesh_artifact.attributes,
                mesh_artifact.parts,
            )
        else:
            _write_artifact(obj, artifact_path, artifact_format, crs=_crs_value(obj))

    tile_files = []
    if tiles is not None:
        from ..model.exchange import _tile_reference

        for index, tile in enumerate(tiles):
            reference = _tile_reference(index, tile.collection, tile.id)
            tile_files.append(_copy_tile(tile, package_dir / reference))
    artifact_files = (*_artifact_files(artifact_dir, artifact_path), *tile_files)
    artifacts = tuple(
        _artifact_metadata(
            file_path,
            package_dir=package_dir,
            requested_format=artifact_format if file_path == artifact_path else None,
            obj=obj,
        )
        for file_path in artifact_files
    )
    manifest = context.manifest(artifacts=list(artifacts))
    if canonical_data is not None:
        from ..model.exchange import VERSION

        manifest.schema_version = CANONICAL_MANIFEST_VERSION
        manifest.health = context.health
        # A restored context can carry the notes of an earlier GLB; only this
        # export's own GLB notes are written.
        counts = "|".join(
            map(re.escape, (_UNMESHED_BUILDINGS, _SHORT_STREAMLINES, _SAMPLED_POINTS))
        )
        surfaces = re.escape(_UNMESHABLE_SURFACES)
        manifest.warnings = [
            text
            for text in context.warnings
            if not re.fullmatch(rf"\d+ of \d+(?:{counts})", text)
            and not re.fullmatch(
                rf"building .*: \d+ of \d+ LOD[123]{surfaces}"
                r" \(\d+ repaired, \d+ left out\)",
                text,
                flags=re.DOTALL,
            )
        ]
        if mesh_artifact is not None:
            manifest.warnings += mesh_artifact.warnings
        for artifact in artifacts:
            if artifact.path == CANONICAL_ARTIFACT:
                artifact.role = "canonical_model"
                artifact.format = "dtcc"
                artifact.media_type = "application/vnd.dtcc.model+protobuf"
                artifact.data_kind = "model"
                artifact.model_type = type(obj).__name__
                artifact.model_schema_version = VERSION
                artifact.crs = (
                    getattr(getattr(obj, "transform", None), "srs", "") or None
                )
                # Object/geometry transforms may differ; do not invent aggregate
                # global bounds from the request or from local cached bounds.
                artifact.bounds = None
            elif package_dir / artifact.path in tile_files:
                artifact.role = "tile"
                artifact.crs = artifact.bounds = None
            else:
                artifact.role = "derived"
                artifact.derived_from = CANONICAL_ARTIFACT
                web = artifact.format == "geojson"
                artifact.bounds = web_bounds if web else None
                artifact.crs = "EPSG:4326" if web else None
                if placement is not None:
                    artifact.placement = placement
                if raster_artifact is not None:
                    artifact.rendering = raster_artifact[1]
                if mesh_artifact is not None:
                    artifact.rendering = mesh_artifact.rendering
    manifest_path = package_dir / "manifest.json"
    manifest_path.write_text(
        manifest.model_dump_json(indent=2) + "\n", encoding="utf-8"
    )

    return DatasetPackage(
        path=package_path,
        manifest_path=manifest_path,
        manifest=manifest,
        artifacts=artifacts,
        files=(manifest_path, *artifact_files),
        package_format=package_format,
    )


def _write_web_geojson(obj, path: Path) -> list[float] | None:
    """Write RFC 7946 GeoJSON and return its WGS84 bounds, None when empty."""
    return _write_geojson_payload(obj.to_geojson(crs="EPSG:4326"), path)


def _write_geojson_payload(payload, path: Path) -> list[float] | None:
    path.write_text(
        json.dumps(payload, separators=(",", ":"), sort_keys=True, allow_nan=False)
        + "\n",
        encoding="utf-8",
    )
    found = []

    def collect(coordinates):
        if coordinates and isinstance(coordinates[0], (int, float)):
            found.append(coordinates)
        else:
            for item in coordinates:
                collect(item)

    for feature in payload["features"]:
        collect((feature.get("geometry") or {}).get("coordinates") or [])
    if not found:
        return None
    lon = [float(p[0]) for p in found]
    lat = [float(p[1]) for p in found]
    z = [float(p[2]) for p in found if len(p) > 2]
    if not z:
        return [min(lon), min(lat), max(lon), max(lat)]
    return [min(lon), min(lat), min(z), max(lon), max(lat), max(z)]


def _write_raster_artifact(path: Path, fmt: str, raster, rendering: RasterRendering):
    from ..io.raster import write_georeferenced_tif, write_placed_png

    if fmt == "png":
        return write_placed_png(
            raster,
            path,
            band=rendering.band,
            value_range=rendering.value_range,
            colormap=rendering.colormap,
        )
    return write_georeferenced_tif(
        raster, path, unit=rendering.unit, description=rendering.field
    )


def _prepare_raster_artifact(obj, fmt, field, band, colormap, value_range, unit):
    """Return the Raster and rendering of a canonical PNG/GeoTIFF artifact.

    Every option is checked against what it applies to, so a bad option
    raises before anything is written.
    """
    import numpy as np

    from ..io.raster import valid_pixels
    from ..model import Raster

    if fmt == "tif":
        renderer = (
            ("band", band),
            ("colormap", colormap),
            ("value_range", value_range),
        )
        for name, value in renderer:
            if value is not None:
                raise ValueError(f'{name} applies to format="png", not "tif"')
    if isinstance(obj, Raster):
        if field is not None:
            raise ValueError(
                "field applies to models with a to_raster hook, not to a Raster"
            )
        raster, rendering = obj, {}
    elif callable(getattr(obj, "to_raster", None)):
        if band is not None:
            raise ValueError(
                "band applies to a plain multi-band Raster, not to a raster "
                "produced by to_raster"
            )
        result = obj.to_raster(field=field)
        if (
            not isinstance(result, tuple)
            or len(result) != 2
            or not isinstance(result[0], Raster)
            or not isinstance(result[1], dict)
        ):
            raise ValueError("to_raster must return a (Raster, rendering) pair")
        raster, rendering = result[0], dict(result[1])
    else:
        raise ValueError(
            f"Canonical {fmt.upper()} export is not available for "
            f"{type(obj).__name__}: it is not a Raster and has no "
            'to_raster(field=None) hook; use the Dataset-level format="png" '
            "path for a presentation image"
        )
    if raster.height == 0 or raster.width == 0:
        raise ValueError(f"Cannot write an empty Raster as a canonical {fmt.upper()}")
    if not raster.crs or raster.crs == "None":
        raise ValueError(f"Canonical {fmt.upper()} export requires a Raster with a CRS")

    hints = obj.dataset_context.presentation.view_hints or {}
    if unit is None:
        unit = rendering.get("unit")
    if unit is None:
        unit = hints.get("value_units")
    rendering["unit"] = unit
    rendering["transparent_nodata"] = fmt == "png"
    channels = raster.channels
    rgb = raster.data.dtype == np.uint8 and channels in (3, 4)
    if fmt == "tif":
        if isinstance(obj, Raster):
            rendering["bands"] = list(range(channels))
        return raster, RasterRendering(**rendering)

    if band is not None:
        if channels < 2 or rgb:
            raise ValueError(
                "band applies to a multi-band Raster that is not uint8 RGB(A)"
            )
        if (
            isinstance(band, bool)
            or not isinstance(band, int | np.integer)
            or not 0 <= band < channels
        ):
            raise ValueError(f"band must be an integer in 0..{channels - 1}")
    if rgb:
        if colormap is not None or value_range is not None:
            raise ValueError(
                "colormap and value_range apply to single-band data, not to "
                "uint8 RGB(A)"
            )
        data = raster.data
        rendering["bands"] = list(range(channels))
    else:
        rendering["band"] = 0 if band is None else int(band)
        data = raster.data
        if data.ndim == 3:
            data = data[..., rendering["band"]]
        rendering["colormap"] = _colormap(colormap)
    valid = valid_pixels(data, raster.nodata)
    if not valid.any():
        raise ValueError("Cannot render a Raster with no valid pixels as a PNG")
    if not rgb:
        low, high = data[valid].min(), data[valid].max()
        if data.dtype.kind in "iu" and not (
            -(2**53) <= int(low) and int(high) <= 2**53
        ):
            raise ValueError(
                "PNG rendering needs integer values within [-2**53, 2**53], "
                "the range float64 holds exactly"
            )
        rendering["value_range"] = _value_range(value_range, low, high)
    return raster, RasterRendering(**rendering)


def _colormap(colormap):
    """Return ``colormap``, viridis by default, refusing unknown names."""
    import matplotlib

    colormap = "viridis" if colormap is None else colormap
    if not isinstance(colormap, str) or colormap not in matplotlib.colormaps:
        raise ValueError(f"colormap must name a matplotlib colormap: {colormap!r}")
    return colormap


def _value_range(value_range, low, high):
    """Return ``value_range`` as two floats, ``[low, high]`` by default."""
    import numbers

    if value_range is None:
        return [float(low), float(high)]
    if (
        not isinstance(value_range, list | tuple)
        or len(value_range) != 2
        or not all(
            isinstance(value, numbers.Real) and not isinstance(value, bool)
            for value in value_range
        )
        or not all(math.isfinite(value) for value in value_range)
        or value_range[0] > value_range[1]
    ):
        raise ValueError("value_range must be two finite ordered numbers")
    return [float(value) for value in value_range]


def _valid_bounds(bounds: list[float]) -> bool:
    half = len(bounds) // 2
    return (
        len(bounds) in (4, 6)
        and all(math.isfinite(value) for value in bounds)
        and all(bounds[i] <= bounds[i + half] for i in range(half))
    )


def _write_artifact(
    obj,
    path: Path,
    artifact_format: str,
    *,
    crs: str | None = None,
) -> None:
    fmt = _normalize_format(artifact_format)
    write_artifact = getattr(obj, "write_artifact", None)
    if callable(write_artifact):
        write_artifact(path, format=fmt)
        return

    if fmt == "geojson" and hasattr(obj, "to_geojson"):
        to_geojson = obj.to_geojson
        parameters = signature(to_geojson).parameters
        if "crs" in parameters:
            payload = to_geojson(crs=crs)
        else:
            payload = to_geojson()
        path.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        return

    try:
        import dtcc_core.io  # noqa: F401  Registers save methods lazily.
    except Exception as exc:  # pragma: no cover - defensive import guard
        raise RuntimeError(f"Could not import dtcc_core.io serializers: {exc}") from exc

    save = getattr(obj, "save", None)
    if save is None:
        raise ValueError(
            f"Object type {type(obj).__name__} does not support Dataset v2 "
            f"artifact export in format {fmt!r}."
        )
    try:
        save(path)
    except Exception as exc:
        raise ValueError(
            f"Could not export {type(obj).__name__} as {fmt!r}: {exc}"
        ) from exc


def _artifact_metadata(
    path: Path,
    *,
    package_dir: Path,
    requested_format: str | None,
    obj,
) -> DatasetArtifact:
    fmt = requested_format or _format_from_path(path)
    relative_path = path.relative_to(package_dir).as_posix()
    return DatasetArtifact(
        path=relative_path,
        role="primary",
        format=fmt,
        media_type=DatasetDescriptor.format_media_type(fmt),
        data_kind=DatasetDescriptor.format_kind(fmt),
        crs=_crs_value(obj),
        bounds=_bounds_value(obj),
        size=path.stat().st_size,
        sha256=_sha256_file(path),
    )


def _artifact_files(artifact_dir: Path, primary_path: Path) -> tuple[Path, ...]:
    files = sorted(path for path in artifact_dir.iterdir() if path.is_file())
    if primary_path not in files:
        files.insert(0, primary_path)
    return tuple(files)


def _format_from_path(path: Path) -> str:
    suffixes = [suffix[1:].lower() for suffix in path.suffixes if suffix]
    if len(suffixes) >= 2 and suffixes[-2:] == ["json", "zip"]:
        return "json.zip"
    if not suffixes:
        return "unknown"
    return suffixes[-1]


def _default_format(obj) -> str | None:
    default_artifact_format = getattr(obj, "default_artifact_format", None)
    if callable(default_artifact_format):
        return _normalize_format(default_artifact_format())
    if isinstance(default_artifact_format, str):
        return _normalize_format(default_artifact_format)

    type_name = type(obj).__name__
    defaults = {
        "City": "json",
        "Mesh": "vtu",
        "VolumeMesh": "vtu",
        "PointCloud": "dtcc",
        "Raster": "tif",
        "FootprintCollection": "geojson",
        "CalibrationGrid": "geojson",
    }
    return defaults.get(type_name)


def _artifact_stem(obj, context) -> str:
    """Return a safe package artifact stem for a dataset-produced object.

    Object-first export prefers product/model-specific names when available:
    ``dataset_artifact_stem()``, then ``artifact_stem``, then ``name``. The
    dataset identity remains authoritative in the manifest and is used as the
    fallback stem. All candidates are sanitized through ``_safe_stem`` before
    being used under ``artifacts/``.
    """
    candidate = None
    dataset_artifact_stem = getattr(obj, "dataset_artifact_stem", None)
    if callable(dataset_artifact_stem):
        candidate = dataset_artifact_stem()
    elif isinstance(getattr(obj, "artifact_stem", None), str):
        candidate = obj.artifact_stem
    elif isinstance(getattr(obj, "name", None), str):
        candidate = obj.name
    return _safe_stem(candidate or context.identity.name)


def _bounds_value(obj) -> list[float] | None:
    context = getattr(obj, "dataset_context", None)
    if context is not None and context.request.bounds is not None:
        return list(context.request.bounds)

    bounds = getattr(obj, "bounds", None)
    if bounds is None:
        return None
    try:
        return [
            float(bounds.xmin),
            float(bounds.ymin),
            float(bounds.xmax),
            float(bounds.ymax),
        ]
    except AttributeError:
        return None


def _crs_value(obj) -> str | None:
    context = getattr(obj, "dataset_context", None)
    if context is not None and context.metadata.crs:
        return str(context.metadata.crs[0])

    transform = getattr(obj, "transform", None)
    srs = getattr(transform, "srs", None)
    return str(srs) if srs else None


def _safe_stem(value: str) -> str:
    stem = str(value).strip().replace(" ", "_").replace("-", "_").lower()
    sanitized = "".join(char if char.isalnum() or char == "_" else "_" for char in stem)
    while "__" in sanitized:
        sanitized = sanitized.replace("__", "_")
    return sanitized.strip("_") or "dataset"


def _normalize_format(format: str | None) -> str | None:
    if format is None:
        return None
    return str(format).lower().lstrip(".")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _extract_zip_member(archive: zipfile.ZipFile, member: str, target: Path) -> None:
    try:
        info = archive.getinfo(member)
    except KeyError as error:
        raise ValueError(f"Dataset package archive is missing {member!r}.") from error
    if info.is_dir():
        raise ValueError(f"Dataset package archive member is a directory: {member!r}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with archive.open(info) as source, target.open("wb") as destination:
        shutil.copyfileobj(source, destination)


def _copy_tile(tile, target: Path) -> Path:
    """Copy a tile's file to target; archive members are read through zipfile."""
    from ..io.raster_tiles import _tile_location

    archive, name = _tile_location(tile)
    if archive is not None:
        with zipfile.ZipFile(archive) as source:
            _extract_zip_member(source, name, target)
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(name, target)
    return target


def _export_canonical_package(obj, path, supplemental_format, validate_schema, options):
    """Stage the existing package writer and publish the local snapshot atomically.

    A RasterTileCollection package carries each tile file as an artifact with
    role "tile" at its reference; archive tile members are stored uncompressed.
    """
    from ..model import exchange
    from ..model.values.raster_tiles import RasterTileCollection

    tiles = obj.tiles if isinstance(obj, RasterTileCollection) else None
    if tiles is not None and supplemental_format is not None:
        raise ValueError(
            "A RasterTileCollection package carries its tile files; "
            f"format={supplemental_format!r} is not supported"
        )
    if supplemental_format == "tiff":
        supplemental_format = "tif"
    if not isinstance(obj.dataset_context, DatasetContext):
        raise ValueError("Canonical package export requires a DatasetContext")
    print_tiles = obj.dataset_context.identity.name == "printable_city_tiles"
    if print_tiles:
        if supplemental_format not in (None, "dtcc", "geojson"):
            raise ValueError(
                "Printable city tile packages include STL and GeoJSON artifacts"
            )
        supplemental_format = None
    if supplemental_format not in (None, "png", "tif") and (
        DatasetDescriptor.format_kind(supplemental_format) == "raster"
    ):
        raise ValueError(
            'Canonical packages place raster formats only as format="png" or '
            f'format="tif", not {supplemental_format!r}'
        )
    if (
        supplemental_format == "geojson"
        and getattr(type(obj), "web_geojson", False) is not True
    ):
        raise ValueError(
            f"Canonical GeoJSON export is not available for {type(obj).__name__}: "
            "its GeoJSON writer does not produce RFC 7946 WGS84 coordinates"
        )
    if (
        supplemental_format == "glb"
        and getattr(type(obj), "web_glb", False) is not True
    ):
        raise ValueError(
            f"Canonical GLB export is not available for {type(obj).__name__}"
        )

    from ..model.object.object import _validate_attributes

    _validate_attributes(
        obj.dataset_context.model_dump(mode="python"), max_depth=exchange.MAX_DEPTH
    )
    raster_artifact = mesh_artifact = None
    if supplemental_format in ("png", "tif"):
        raster_artifact = _prepare_raster_artifact(obj, supplemental_format, **options)
    elif supplemental_format == "glb":
        mesh_artifact = _prepare_glb_artifact(obj, **options)
    elif any(value is not None for value in options.values()):
        given = ", ".join(name for name, value in options.items() if value is not None)
        raise ValueError(
            f'{given} applies to canonical format="png", "tif" or "glb" only'
        )
    data = exchange.dumps(
        obj, validate_schema=validate_schema
    )  # Fail before touching the destination.
    if supplemental_format == "dtcc":
        supplemental_format = None
    archive = path.suffix.lower() == ".dtccpkg"
    if not archive and path.exists() and (not path.is_dir() or any(path.iterdir())):
        raise ValueError("Canonical package directory must be absent or empty")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        dir=path.parent, prefix=".dtcc-package-"
    ) as temporary:
        stage = Path(temporary) / "package"
        package = _write_directory_package(
            obj,
            stage,
            artifact_format=supplemental_format,
            package_path=stage,
            package_format="directory",
            canonical_data=data,
            raster_artifact=raster_artifact,
            mesh_artifact=mesh_artifact,
            tiles=tiles,
            print_tiles=print_tiles,
        )
        if (
            len(package.artifacts) > 9999
            or package.manifest_path.stat().st_size > 4 * 1024 * 1024
        ):
            raise ValueError("Canonical package exceeds artifact or manifest limits")
        if archive:
            staged_archive = Path(temporary) / "package.dtccpkg"
            with zipfile.ZipFile(
                staged_archive, "w", compression=zipfile.ZIP_DEFLATED
            ) as zf:
                stored = {a.path for a in package.artifacts if a.role == "tile"}
                for file in package.files:
                    name = file.relative_to(stage).as_posix()
                    zf.write(
                        file,
                        name,
                        compress_type=zipfile.ZIP_STORED if name in stored else None,
                    )
            os.replace(staged_archive, path)
            return DatasetPackage(
                path,
                Path("manifest.json"),
                package.manifest,
                package.artifacts,
                (path,),
                "dtccpkg",
            )
        os.replace(stage, path)
    manifest_path = path / "manifest.json"
    files = (manifest_path, *(path / artifact.path for artifact in package.artifacts))
    return DatasetPackage(
        path, manifest_path, package.manifest, package.artifacts, files, "directory"
    )


def load_model_package(path, *, validate_schema=True, max_bytes=None):
    """Read a canonical v3 directory/archive and restore its model and Context.

    All declared artifacts are integrity-checked. No archive extraction or network
    access occurs. Each tile reference of a RasterTileCollection is bound to its
    verified manifest artifact with role "tile": in a directory the tile path is
    the artifact file; in an archive it is the member name, and the tile's
    archive is the package path. Legacy v2 packages require their existing
    consumers.
    validate_schema=False bypasses semantic evaluation, not integrity/admission.
    max_bytes optionally bounds the total uncompressed artifact bytes before
    reading artifacts. The default has no package byte cap; the native model
    must still fit in one Protobuf message smaller than 2 GiB. Applications
    accepting untrusted packages should supply a budget appropriate to them.
    """
    from contextlib import ExitStack

    from ..model import exchange
    from ..model.values.raster_tiles import RasterTileCollection
    from .publish import _validate_package_path

    if max_bytes is not None and (type(max_bytes) is not int or max_bytes < 1):
        raise ValueError("max_bytes must be a positive integer or None")
    path = Path(path)
    with ExitStack() as stack:
        if path.is_dir():
            root = path.resolve()

            def member_path(name):
                member = (root / _validate_package_path(name)).resolve()
                if not member.is_relative_to(root):
                    raise ValueError("Package artifact resolves outside its directory")
                return member

            def open_member(name):
                return member_path(name).open("rb")

            archive_names = None
        else:
            archive = stack.enter_context(zipfile.ZipFile(path))
            infos = archive.infolist()
            archive_names = [entry.filename for entry in infos]
            if len(infos) > 10000 or len(set(archive_names)) != len(archive_names):
                raise ValueError("Package archive has too many or duplicate members")
            for entry in infos:
                _validate_package_path(entry.filename)
                if entry.is_dir():
                    raise ValueError("Package archive contains a directory member")
            open_member = archive.open
        with open_member("manifest.json") as stream:
            manifest_bytes = stream.read(4 * 1024 * 1024 + 1)
        if len(manifest_bytes) > 4 * 1024 * 1024:
            raise ValueError("Package manifest exceeds 4 MiB limit")

        def unique_pairs(pairs):
            value = {}
            for key, item in pairs:
                if key in value:
                    raise ValueError(f"Duplicate manifest key {key!r}")
                value[key] = item
            return value

        def invalid_constant(value):
            raise ValueError(f"Invalid manifest number {value}")

        payload = json.loads(
            manifest_bytes,
            object_pairs_hook=unique_pairs,
            parse_constant=invalid_constant,
        )
        from ..model.object.object import _validate_attributes

        _validate_attributes(payload, max_depth=exchange.MAX_DEPTH)
        manifest = DatasetManifest.model_validate(payload, strict=True)
        if manifest.schema_version != CANONICAL_MANIFEST_VERSION:
            raise ValueError(
                "Unsupported package version; expected canonical manifest v3"
            )
        if not manifest.artifacts or len(manifest.artifacts) > 9999:
            raise ValueError(
                "Canonical package requires a bounded, nonempty artifact list"
            )
        paths = [
            _validate_package_path(artifact.path) for artifact in manifest.artifacts
        ]
        if len(set(paths)) != len(paths) or "manifest.json" in paths:
            raise ValueError("Duplicate or reserved package artifact path")
        if archive_names is not None and set(archive_names) != {
            "manifest.json",
            *paths,
        }:
            raise ValueError("Archive members do not match the manifest")
        canonical = [x for x in manifest.artifacts if x.role == "canonical_model"]
        if len(canonical) != 1:
            raise ValueError(
                "Package must contain exactly one canonical model artifact"
            )
        canonical = canonical[0]
        total = 0
        for artifact in manifest.artifacts:
            if artifact.size is None or artifact.size < 0 or artifact.sha256 is None:
                raise ValueError("Canonical packages require artifact size and sha256")
            if artifact.role == "tile" and (
                artifact.format != "tif"
                or any(
                    getattr(artifact, name) is not None
                    for name in (
                        "crs",
                        "bounds",
                        "derived_from",
                        "model_type",
                        "model_schema_version",
                        "placement",
                        "rendering",
                    )
                )
            ):
                raise ValueError(
                    "Tile artifact must be a tif with no crs, bounds, derived_from, "
                    "model, placement or rendering metadata"
                )
            total += artifact.size
            if (
                archive_names is not None
                and archive.getinfo(artifact.path).file_size != artifact.size
            ):
                raise ValueError("Artifact size does not match manifest")
        if max_bytes is not None and total > max_bytes:
            raise ValueError(f"Package artifacts exceed max_bytes={max_bytes}")
        if canonical.size > exchange.MAX_PROTOBUF_BYTES:
            raise ValueError("Canonical Protobuf message must be smaller than 2 GiB")
        data = None
        for artifact in manifest.artifacts:
            if (
                artifact is not canonical
                and artifact.role != "tile"
                and (
                    artifact.role != "derived"
                    or artifact.derived_from != canonical.path
                    or artifact.model_type is not None
                    or artifact.model_schema_version is not None
                )
            ):
                raise ValueError(
                    "Supplemental artifact must identify its canonical source"
                )
            if artifact is not canonical and (
                (artifact.crs is not None and not artifact.crs.strip())
                or (artifact.bounds is not None and not _valid_bounds(artifact.bounds))
            ):
                raise ValueError(
                    "Derived artifact crs must be nonempty and bounds four or six "
                    "finite ordered numbers"
                )
            digest, size, chunks = hashlib.sha256(), 0, []
            with open_member(artifact.path) as stream:
                while chunk := stream.read(1024 * 1024):
                    size += len(chunk)
                    if size > artifact.size:
                        raise ValueError("Artifact size does not match manifest")
                    digest.update(chunk)
                    if artifact is canonical:
                        chunks.append(chunk)
            if size != artifact.size or digest.hexdigest() != artifact.sha256:
                raise ValueError("Artifact size/sha256 does not match manifest")
            if artifact is canonical:
                data = b"".join(chunks)
        model, model_version = exchange._decode_model(
            data, validate_schema=validate_schema
        )
        if (
            canonical.format != "dtcc"
            or canonical.model_schema_version != model_version
            or canonical.model_type != type(model).__name__
            or canonical.media_type != "application/vnd.dtcc.model+protobuf"
            or canonical.data_kind != "model"
            or canonical.derived_from is not None
        ):
            raise ValueError("Canonical artifact metadata does not match payload")
        crs = getattr(getattr(model, "transform", None), "srs", "") or None
        if canonical.crs != crs or canonical.bounds is not None:
            raise ValueError(
                "Canonical spatial metadata does not match payload contract"
            )
        references = (
            [tile.path.as_posix() for tile in model.tiles]
            if isinstance(model, RasterTileCollection)
            else []
        )
        tile_paths = {x.path for x in manifest.artifacts if x.role == "tile"}
        if unmanifested := set(references) - tile_paths:
            raise ValueError(
                f"Tile reference {min(unmanifested)!r} has no manifest artifact "
                "with role 'tile'"
            )
        if unreferenced := tile_paths - set(references):
            raise ValueError(
                f"Manifest tile artifact {min(unreferenced)!r} is not referenced "
                "by the canonical model"
            )
        archive_path = path.resolve() if archive_names is not None else None
        # GDAL's braced /vsizip/{archive}/member form cannot hold a brace.
        if (
            archive_path is not None
            and references
            and any(brace in str(archive_path) for brace in "{}")
        ):
            raise ValueError(
                f"Raster tile archive {str(archive_path)!r} must be a local "
                "file path without braces."
            )
        if references:
            # Every manifest artifact passed its size and sha256 checks above.
            model.tiles = [
                replace(
                    tile,
                    path=Path(reference)
                    if archive_names is not None
                    else member_path(reference),
                    archive=archive_path,
                    _unbound=False,
                )
                for tile, reference in zip(model.tiles, references, strict=True)
            ]
        model.dataset_context = DatasetContext(
            identity=manifest.identity,
            metadata=manifest.metadata,
            provenance=manifest.provenance,
            presentation=manifest.presentation,
            request=manifest.request,
            health=manifest.health,
            warnings=manifest.warnings or [],
        )
        return model
