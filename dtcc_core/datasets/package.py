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
from typing import NamedTuple

from dtcc_core.datasets.dataset import DatasetDescriptor
from dtcc_core.datasets.schema import (
    DatasetArtifact,
    DatasetContext,
    DatasetManifest,
    MeshPlacement,
    MeshRendering,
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
    relative to the placement origin recorded in the manifest. A Mesh with both
    negative (ground) and non-negative face markers is split into
    ``terrain`` and ``buildings`` child nodes of the root. A
    BuildingCollection gives one child node per building with LOD1, LOD2 or
    LOD3 MultiSurface geometry, named by the building id, with the id and
    the attributes as node extras; the manifest warnings count the
    buildings left out. A City gives a ``terrain`` child node with its
    terrain mesh, then a ``buildings`` child node holding those building
    nodes. A PointCloud of at most 2,000,000 points gives one POINTS
    primitive, with its classification and intensity as raw attributes and
    colours from its classes. A StreamlineCollection gives one LINES
    primitive of its lines of two or more vertices; the manifest warnings
    count the others. A count describes its own GLB: every canonical export
    leaves out the counts its model's context carries. On a Mesh or
    StreamlineCollection with Fields, field (else the only Field, else the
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
        # A restored context can carry the counts of an earlier GLB; only this
        # export's own GLB counts are written.
        counts = "|".join(map(re.escape, (_UNMESHED_BUILDINGS, _SHORT_STREAMLINES)))
        manifest.warnings = [
            text
            for text in context.warnings
            if not re.fullmatch(rf"\d+ of \d+(?:{counts})", text)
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


class _GlbArtifact(NamedTuple):
    """What ``_prepare_glb_artifact`` returns, for ``_write_glb_artifact``
    and the manifest."""

    mesh: object
    crs: str
    attributes: dict
    rendering: MeshRendering | None
    parts: list | None
    warnings: list[str]


def _prepare_glb_artifact(obj, field, band, colormap, value_range, unit):
    """Return the mesh, CRS, extra vertex attributes, rendering, parts and
    manifest warnings of a GLB.

    The mesh is in its exported frame. A BuildingCollection is merged into one
    mesh with one part per building, from ``_glb_building_parts``, and is
    geometry only; the buildings it leaves out are counted in one warning.
    A City is merged the same way, with its terrain mesh, into the parts of
    ``_glb_city_parts``, and is geometry only. A Mesh has no parts here.
    A PointCloud of at most ``_GLB_POINT_CAP`` points takes the attributes
    of ``_glb_point_attributes`` and has no rendering; a larger one raises
    first. A StreamlineCollection becomes the lines and joined vertex Fields
    of ``_glb_lines``, and its lines left out are counted in one warning, as
    buildings are; its Fields are written as a Mesh's vertex Fields are.
    Without Fields the GLB of a Mesh or StreamlineCollection is geometry
    only, with no attributes and no rendering. Otherwise one Field is
    written as ``_glb_field_attributes`` selects and writes it. The CRS must
    be projected, alone or as the horizontal part of a compound CRS, with
    every axis it declares in metres. An empty mesh, collection or City, a
    StreamlineCollection without a line of two or more vertices, or without
    a segment between two finite values of the Field, non-finite vertices,
    any other CRS and an option that does not apply raise before anything
    is written. Under a reflecting root transform, the vertex order of each
    triangle of a Mesh, and of a City's terrain meshes, is reversed, so the
    triangles keep the side they face.
    """
    import numpy as np
    from pyproj import CRS

    from ..io.geojson import exported_coordinates, resolve_source_crs
    from ..model import (
        BuildingCollection,
        City,
        Mesh,
        PointCloud,
        StreamlineCollection,
        Terrain,
    )

    if band is not None:
        raise ValueError('band applies to format="png", not "glb"')
    points = isinstance(obj, PointCloud)
    if points and len(obj.points) > _GLB_POINT_CAP:
        raise ValueError(
            f"Canonical GLB export takes at most {_GLB_POINT_CAP:,} points; "
            f"this PointCloud has {len(obj.points):,}"
        )
    model = exported_coordinates(obj)
    # A reflecting root transform, baked into the vertices, reverses each
    # triangle's winding: reverse its vertex order back. Buildings are meshed
    # after the transform, so their winding is right already.
    if (
        isinstance(model, (Mesh, City))
        and np.linalg.det(obj.transform.affine[:3, :3]) < 0
    ):
        meshes = [model]
        if isinstance(model, City):
            meshes = [terrain.mesh for terrain in model.children.get(Terrain, [])]
        for item in meshes:
            if item is not None:
                item.faces = np.asarray(item.faces).reshape(-1, 3)[:, ::-1].copy()
    mesh, parts, sources, notes = model, None, [], []
    lines = isinstance(model, StreamlineCollection)
    if isinstance(model, (BuildingCollection, City)):
        mesh, parts, sources = _glb_building_parts(model.buildings)
        if len(parts) < len(model.buildings):
            count = len(model.buildings)
            notes = [f"{count - len(parts)} of {count}{_UNMESHED_BUILDINGS}"]
    if isinstance(model, City):
        mesh, parts, terrain_sources = _glb_city_parts(model, mesh, parts)
        sources += terrain_sources
    if lines:
        # Every line declares its CRS, written or not, as for GeoJSON.
        sources = model.lines
        mesh, fields, notes = _glb_lines(model)
        coordinates = np.vstack([np.empty((0, 3)), *(m.vertices for m in mesh.lines)])
    else:
        fields = [] if points else mesh.fields
        coordinates = model.points if points else mesh.vertices
    if len(coordinates) == 0 or (not points and not lines and len(mesh.faces) == 0):
        reason = (
            ""
            if parts is None
            else ": no building has LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"
        )
        if isinstance(model, City):
            reason = ": it has no terrain mesh, and" + reason[1:]
        if lines:
            reason = ": no streamline has two or more vertices"
        raise ValueError(
            f"Cannot write an empty {type(obj).__name__} as a canonical GLB{reason}"
        )
    if not np.isfinite(coordinates).all():
        raise ValueError("Canonical GLB export requires finite vertex coordinates")
    crs = resolve_source_crs(model, sources)
    parsed = CRS.from_user_input(crs)
    # glTF is in metres on every axis; a compound CRS lists its vertical axis.
    if not parsed.is_projected or any(
        axis.unit_conversion_factor != 1.0 for axis in parsed.axis_info
    ):
        raise ValueError(
            f"Canonical GLB export requires a projected CRS in metres, not {crs!r}"
        )
    kind = type(obj).__name__
    if not fields:
        options = dict(
            field=field, colormap=colormap, value_range=value_range, unit=unit
        )
        given = [name for name, value in options.items() if value is not None]
        if given:
            reason = (
                f"this {kind} has none"
                if isinstance(model, (Mesh, StreamlineCollection))
                else f"a GLB of a {kind} has no Field colouring"
            )
            raise ValueError(
                f"{', '.join(given)} applies to a GLB of a Mesh or "
                f"StreamlineCollection with Fields; {reason}"
            )
        attributes = _glb_point_attributes(model) if points else {}
        return _GlbArtifact(mesh, crs, attributes, None, parts, notes)
    mesh, attributes, rendering = _glb_field_attributes(
        obj, mesh, fields, len(coordinates), field, colormap, value_range, unit
    )
    return _GlbArtifact(mesh, crs, attributes, rendering, None, notes)


def _glb_field_attributes(
    obj, mesh, fields, vertex_count, field, colormap, value_range, unit
):
    """Return the mesh, extra vertex attributes and rendering of one Field.

    ``mesh`` is the Mesh or StreamlineCollection that ``_prepare_glb_artifact``
    writes for ``obj``, ``fields`` its Fields and ``vertex_count`` its number
    of vertices. One Field, selected by ``field`` as for PNG, is written as a
    raw float32 attribute ``_<NAME>`` and as ``COLOR_0``, mapped through
    ``colormap`` over ``value_range`` (as for PNG) with sRGB converted to
    linear. Without ``field`` the only Field is taken by its full name; with
    several Fields, the glb ``field`` default of the Dataset's export entry,
    if it names one. ``unit`` defaults to the Field's unit, then to the
    Dataset's ``value_units`` view hint, else null. A face Field unwelds the
    mesh: each triangle gets its own three vertices carrying its value, and
    keeps its marker. A whole 2- or 3-component Field is coloured by its
    magnitude; three components are stored in glTF's y-up node frame, as
    POSITION is, and two stay ``(east, north)`` in the model frame.
    Non-finite values are written as 0.0 with ``COLOR_0`` alpha 0; a vector
    with any non-finite component is written as 0.0 in every component, and
    a line segment that touches it is not written. A selection or Field that
    cannot be written raises.
    """
    import matplotlib
    import numpy as np

    from ..io.meshes import _Z_UP_TO_Y_UP, _gltf_geometry
    from ..model import Mesh, StreamlineCollection
    from ..model.geometry.field_slice import _field_labels, _field_rows

    kind = type(obj).__name__
    lines = isinstance(mesh, StreamlineCollection)
    names = [item.name for item in fields]
    if field is None and len(names) > 1:
        field = _glb_field_default(obj, names)
    if field is None:
        if len(names) > 1:
            raise ValueError(f"field is required for a {kind} with Fields {names}")
        # The only Field is taken by its full name, even one containing ":".
        field = name = names[0]
        separator = component = ""
    elif not isinstance(field, str):
        raise ValueError(f"field must be a string, got {type(field).__name__}")
    else:
        name, separator, component = field.partition(":")
    if not field:
        raise ValueError("A GLB attribute is named after the Field; its name is empty")
    if name not in names:
        raise ValueError(f"{kind} has no field named {name!r}.")
    item = fields[names.index(name)]
    counts = {"vertex": vertex_count}
    if not lines:
        counts["face"] = len(mesh.faces)
    if item.association not in counts:
        raise ValueError(
            f"Field '{name}' has association {item.association!r}; "
            f"a GLB takes a {' or '.join(counts)} Field"
        )
    # A StreamlineCollection has no root transform.
    linear = np.eye(3) if lines else obj.transform.affine[:3, :3]
    linear = None if np.array_equal(linear, np.eye(3)) else linear
    rows = _field_rows(item, counts[item.association], item.association, linear)
    labels = _field_labels(item).get(f"{name}_components", [])
    if separator:
        if component not in labels:
            raise ValueError(f"Field '{name}' has no component {component!r}.")
        rows = rows[:, [labels.index(component)]]
    elif item.dim > 3:
        raise ValueError(
            f"Field '{name}' is a vector Field and needs a component, "
            f"for example '{name}:{labels[0]}'."
        )
    finite = np.isfinite(rows)
    if (np.abs(rows[finite]) > np.finfo(np.float32).max).any():
        raise ValueError(f"Field '{name}' has values beyond float32, as a GLB stores")
    valid = finite.all(axis=1)
    if not valid.any():
        raise ValueError("Cannot colour a Field with no finite values as a GLB")
    # A row with any non-finite component is invalid as a whole.
    values = np.where(valid[:, None], rows, 0.0)
    # A whole 2- or 3-component Field is coloured by its magnitude.
    scalar = values[:, 0] if values.shape[1] == 1 else np.linalg.norm(values, axis=1)
    colormap = _colormap(colormap)
    value_range = _value_range(value_range, scalar[valid].min(), scalar[valid].max())
    if unit is None:
        hints = obj.dataset_context.presentation.view_hints or {}
        unit = item.unit or hints.get("value_units")
    attribute = "_" + re.sub(r"[^A-Z0-9_]", "_", field.upper())
    rendering = MeshRendering(
        field=field,
        unit=unit,
        value_range=value_range,
        colormap=colormap,
        attribute=attribute,
    )

    low, high = value_range
    if high > low:
        scaled = np.clip((scalar - low) / (high - low), 0.0, 1.0)
    else:
        scaled = np.zeros_like(scalar)
    srgb = matplotlib.colormaps[colormap](scaled)[:, :3]
    linear_rgb = _linear_rgb(srgb)
    colours = np.zeros((len(rows), 4), dtype=np.uint8)
    colours[valid, :3] = np.rint(linear_rgb[valid] * 255)
    colours[valid, 3] = 255
    if lines and len(_gltf_geometry(mesh, colours)[1]) == 0:
        raise ValueError(
            f"Cannot draw Field '{name}' on the streamlines as a GLB: every "
            "segment has a vertex with a non-finite value"
        )
    if values.shape[1] == 3:
        # A whole 3-component vector is stored in the node frame, as POSITION
        # is; a 2-component one stays (east, north) in the model frame.
        values = values @ _Z_UP_TO_Y_UP.T
    raw = values.astype(np.float32)
    if item.association == "face":
        faces = np.asarray(mesh.faces)
        mesh = Mesh(
            vertices=np.asarray(mesh.vertices)[faces].reshape(-1, 3),
            faces=np.arange(faces.size).reshape(-1, 3),
            markers=mesh.markers,
        )
        raw, colours = np.repeat(raw, 3, axis=0), np.repeat(colours, 3, axis=0)
    return mesh, {attribute: raw, "COLOR_0": colours}, rendering


def _linear_rgb(srgb):
    """Return sRGB components in [0, 1] as linear RGB, per IEC 61966-2-1."""
    import numpy as np

    return np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)


# Ends the manifest warning that counts the buildings a GLB leaves out.
_UNMESHED_BUILDINGS = (
    " buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"
)

# Ends the manifest warning that counts the streamlines a GLB leaves out.
_SHORT_STREAMLINES = " streamlines have fewer than two vertices"

# The most points a canonical GLB of a PointCloud holds: the point_cloud
# Dataset's point_count_within_cap precondition.
_GLB_POINT_CAP = 2_000_000

# sRGB colours of the ASPRS LAS 1.4 standard point classes in a GLB; any other
# class value takes _OTHER_POINT_CLASS.
_POINT_CLASSES = {
    0: "#9e9e9e",  # created, never classified
    1: "#bdbdbd",  # unclassified
    2: "#a0522d",  # ground
    3: "#b5dd7a",  # low vegetation
    4: "#5fae3d",  # medium vegetation
    5: "#2e7d32",  # high vegetation
    6: "#e6cc79",  # building
    7: "#ff00ff",  # low point (noise)
    9: "#1e88e5",  # water
    10: "#212121",  # rail
    11: "#616161",  # road surface
    13: "#fff176",  # wire, guard (shield)
    14: "#ffca28",  # wire, conductor (phase)
    15: "#ff7043",  # transmission tower
    16: "#ffa726",  # wire-structure connector (insulator)
    17: "#3949ab",  # bridge deck
    18: "#d500f9",  # high noise
}
_OTHER_POINT_CLASS = "#00bcd4"


def _glb_point_attributes(cloud):
    """Return the extra GLB vertex attributes of the PointCloud ``cloud``.

    Its ``classification`` and ``intensity``, when not empty, are written as
    float32 SCALAR ``_CLASSIFICATION`` and ``_INTENSITY``. With a
    classification, ``COLOR_0`` gives each point the colour of its class in
    ``_POINT_CLASSES``, or ``_OTHER_POINT_CLASS``, in linear RGB and opaque.
    ``return_number`` and ``num_returns`` are not written. The arrays are
    not checked here: canonical export admits only one nonnegative integer
    per point, before anything is written.
    """
    import numpy as np
    from matplotlib.colors import to_rgb

    attributes = {}
    for name in ("classification", "intensity"):
        values = np.asarray(getattr(cloud, name))
        if values.size:
            attributes["_" + name.upper()] = values.astype(np.float32).reshape(-1, 1)
    if "_CLASSIFICATION" in attributes:
        codes = attributes["_CLASSIFICATION"][:, 0]
        srgb = np.array(
            [to_rgb(c) for c in (_OTHER_POINT_CLASS, *_POINT_CLASSES.values())]
        )
        rgb = np.rint(_linear_rgb(srgb) * 255).astype(np.uint8)
        colours = np.full((len(codes), 4), 255, dtype=np.uint8)
        colours[:, :3] = rgb[0]
        for code, colour in zip(_POINT_CLASSES, rgb[1:], strict=True):
            colours[codes == code, :3] = colour
        attributes["COLOR_0"] = colours
    return attributes


def _glb_building_parts(buildings):
    """Return the merged mesh, GLB parts and CRS sources of ``buildings``.

    The buildings are in their exported frame. Each building is meshed from
    the first of its LOD3, LOD2 and LOD1 geometries, flattened over its
    parts, that is a MultiSurface, with ``mesh(weld=True, snap=0.005)`` as the
    buildings Dataset meshes LOD1. Its semantic regions are not written, so
    the surfaces are meshed without them. A building without such a
    geometry, or whose mesh has no faces, is left out. The parts, for
    ``_write_gltf``, are one ``(id, face indices, extras)`` per meshed
    building, in order. The extras are the attributes, checked as canonical
    export checks them, and ``id``, the building id, which replaces an
    attribute ``id``; keys are sorted at every level. The CRS sources, for
    ``resolve_source_crs``, are the LOD0 geometry of every building and
    descendant object, meshed or not, as GeoJSON places them, and for a
    meshed building also the building and each descendant object and their
    geometry of the meshed LOD; each geometry comes with its surfaces.
    """
    import numpy as np

    from ..model import GeometryType, Mesh, MultiSurface
    from ..model.exchange import MAX_DEPTH
    from ..model.object.dataset_collections import _descendants
    from ..model.object.object import _validate_attributes

    vertices, faces, parts, sources = [], [], [], []
    vertex_count = face_count = 0
    for building in buildings:
        nodes = (building, *_descendants(building))
        # GeoJSON places every footprint, so each declares, meshed or not.
        for node in nodes:
            footprint = node.get_geometry(GeometryType.LOD0)
            sources += [footprint, *getattr(footprint, "surfaces", [])]
        # Most detailed first.
        for lod in (GeometryType.LOD3, GeometryType.LOD2, GeometryType.LOD1):
            geometry = building.flatten_geometry(lod)
            if isinstance(geometry, MultiSurface):
                break
        else:
            continue
        surfaces = MultiSurface(
            surfaces=geometry.surfaces, transform=geometry.transform
        )
        part = surfaces.mesh(weld=True, snap=0.005)
        if len(part.faces) == 0:
            continue
        vertices.append(np.asarray(part.vertices, dtype=np.float64))
        faces.append(np.asarray(part.faces) + vertex_count)
        _validate_attributes(building.attributes, max_depth=MAX_DEPTH)
        # Sorted as for GeoJSON: the canonical model keeps no key order.
        extras = json.loads(
            json.dumps(
                {**building.attributes, "id": building.id},
                sort_keys=True,
                allow_nan=False,
            )
        )
        indices = np.arange(face_count, face_count + len(part.faces))
        parts.append((building.id, indices, extras))
        vertex_count += len(part.vertices)
        face_count += len(part.faces)
        for node in nodes:
            declared = node.get_geometry(lod)
            sources += [node, declared, *getattr(declared, "surfaces", [])]
    sources = [source for source in sources if source is not None]
    if not parts:
        return Mesh(), [], sources
    mesh = Mesh(vertices=np.vstack(vertices), faces=np.vstack(faces))
    return mesh, parts, sources


def _glb_city_parts(city, buildings, parts):
    """Return the merged mesh, GLB parts and terrain CRS sources of ``city``.

    ``buildings`` and ``parts`` are what ``_glb_building_parts`` returns for
    the city's buildings. The terrain mesh is the mesh of the first terrain
    whose mesh has faces. The parts are ``terrain``, all its faces, when
    there is one, then ``buildings``, a group of the building parts, when
    there is one. The merged mesh holds the terrain mesh first, then the
    buildings. The CRS sources, for ``resolve_source_crs`` after those of
    the buildings, are that terrain object and its mesh. Trees, any other
    children, other terrains and terrain rasters are not written.
    """
    import numpy as np

    from ..model import Mesh, Terrain

    written = [
        (node, node.mesh)
        for node in city.children.get(Terrain, [])
        if node.mesh is not None and len(node.mesh.faces) > 0
    ]
    terrain, sources = Mesh(), []
    if written:
        sources = list(written[0])
        terrain = written[0][1]
    vertex_count, face_count = len(terrain.vertices), len(terrain.faces)
    groups = [("terrain", np.arange(face_count), {})] if face_count else []
    if parts:
        shifted = [(name, faces + face_count, extras) for name, faces, extras in parts]
        groups.append(("buildings", shifted, {}))
    if not groups:
        return Mesh(), [], sources
    vertices = [np.asarray(m.vertices, dtype=np.float64) for m in (terrain, buildings)]
    # int64 throughout: uint64 terrain faces and int64 ones would stack as float.
    faces = [np.asarray(m.faces, dtype=np.int64) for m in (terrain, buildings)]
    faces[1] = faces[1] + vertex_count
    mesh = Mesh(
        vertices=np.vstack([v.reshape(-1, 3) for v in vertices]),
        faces=np.vstack([f.reshape(-1, 3) for f in faces]),
    )
    return mesh, groups, sources


def _glb_lines(collection):
    """Return the written lines of ``collection``, their Fields and warnings.

    The collection is in its exported frame. The lines written are those
    with two or more vertices, returned as a StreamlineCollection holding
    only them; the others are counted in one warning. Each written line must
    have 3-D vertices and carry the same Fields, in the same order, with the
    same name, ``dim``, association and unit. Each vertex Field is returned
    with its values joined in line order; any other Field is returned
    without values, for selection to refuse.
    """
    import numpy as np

    from ..model import Field, StreamlineCollection
    from ..model.geometry.field_slice import _field_rows

    written, signatures, notes = [], [], []
    for index, line in enumerate(collection.lines):
        if len(line.vertices) < 2:
            continue
        if np.ndim(line.vertices) != 2 or np.shape(line.vertices)[1] != 3:
            raise ValueError(
                "Canonical GLB export requires 3-D streamline vertices; "
                f"line {index} has vertices of shape {np.shape(line.vertices)}"
            )
        signatures.append([(f.name, f.dim, f.association, f.unit) for f in line.fields])
        if signatures[-1] != signatures[0]:
            raise ValueError(
                "Canonical GLB export requires every streamline to carry the same "
                f"Fields (name, dim, association and unit); line {index} has "
                f"{signatures[-1]}, not {signatures[0]}"
            )
        written.append(line)
    count = len(collection.lines)
    if len(written) < count:
        notes = [f"{count - len(written)} of {count}{_SHORT_STREAMLINES}"]
    fields = []
    for index, item in enumerate(written[0].fields if written else []):
        values = np.empty(0)
        if item.association == "vertex":
            values = np.vstack(
                [
                    _field_rows(line.fields[index], len(line.vertices), "vertex")
                    for line in written
                ]
            )
        fields.append(
            Field(
                name=item.name,
                unit=item.unit,
                values=values,
                dim=item.dim,
                association=item.association,
            )
        )
    return StreamlineCollection(lines=written), fields, notes


def _glb_field_default(obj, names):
    """Return the glb ``field`` default of ``obj``'s Dataset export entry.

    The entry is the one for the requested product. Returns None when there
    is no such entry or default, or the default names none of ``names``.
    """
    from .registry import get_dataset

    try:
        context = obj.dataset_context
        entries = get_dataset(context.identity.name).export_capabilities
        product = context.request.parameters.get("product")
    except (AttributeError, KeyError):
        return None
    for entry in entries:
        option = entry.get("options", {}).get("field", {})
        default = option.get("default")
        if (
            entry.get("product") == product
            and "glb" in option.get("formats", ())
            and isinstance(default, str)
            and default.partition(":")[0] in names
        ):
            return default
    return None


def _write_glb_artifact(
    path: Path, mesh, crs: str, attributes, parts=None
) -> MeshPlacement:
    """Write ``mesh`` with extra vertex ``attributes`` as GLB.

    ``parts``, as for ``_write_gltf``, gives the child nodes of the root.
    Without them, a mesh with one marker per face, some negative (ground) and
    some not, is split into two child nodes: ``terrain``, the faces with
    negative markers, then ``buildings``, the rest. Any other mesh is one
    node. A PointCloud ``mesh`` is written as points, and a
    StreamlineCollection as lines. Returns the placement in ``crs``, spelled
    as pyproj writes it (``EPSG:3006`` for ``epsg:3006``): ``bounds`` and
    ``bounds_wgs84`` cover the vertices that faces or written line segments
    use, or every point, and ``origin``, the root translation, is the centre
    of ``bounds``.
    """
    import numpy as np
    from pyproj import CRS
    from rasterio.warp import transform_bounds

    from ..io.meshes import _gltf_geometry, _write_gltf
    from ..model import PointCloud, StreamlineCollection

    if isinstance(mesh, PointCloud):
        origin = _write_gltf(mesh, path, attributes, drawn_origin=True)
        vertices = np.asarray(mesh.points, dtype=np.float64)
    elif isinstance(mesh, StreamlineCollection):
        origin = _write_gltf(mesh, path, attributes, drawn_origin=True)
        vertices, pairs, _ = _gltf_geometry(mesh, attributes.get("COLOR_0"))
        vertices = vertices[np.unique(pairs)]
    else:
        markers = np.asarray(mesh.markers)
        ground = markers < 0
        if (
            parts is None
            and len(markers) == len(mesh.faces)
            and ground.any()
            and not ground.all()
        ):
            parts = [
                ("terrain", np.flatnonzero(ground), {}),
                ("buildings", np.flatnonzero(~ground), {}),
            ]
        origin = _write_gltf(mesh, path, attributes, parts, drawn_origin=True)
        used = np.unique(np.asarray(mesh.faces))
        vertices = np.asarray(mesh.vertices, dtype=np.float64)[used]
    low, high = vertices.min(axis=0), vertices.max(axis=0)
    return MeshPlacement(
        crs=CRS.from_user_input(crs).to_string(),
        origin=origin.tolist(),
        bounds=[*low.tolist(), *high.tolist()],
        bounds_wgs84=list(
            transform_bounds(crs, "EPSG:4326", low[0], low[1], high[0], high[1])
        ),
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
