"""Preparing and writing the GLB derived artifact of a canonical package:
turning a Mesh, BuildingCollection, City, PointCloud or StreamlineCollection
into the mesh, vertex attributes, rendering and parts of a GLB, checking the
options that apply to it, and writing it with its placement.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import NamedTuple

from dtcc_core.datasets.schema import MeshPlacement, MeshRendering


class _GlbArtifact(NamedTuple):
    """What ``_prepare_glb_artifact`` returns, for ``_write_glb_artifact``
    and the manifest."""

    mesh: object
    crs: str
    attributes: dict
    rendering: MeshRendering | None
    parts: list | None
    warnings: list[str]


class _GlbGeometry(NamedTuple):
    """What ``_glb_geometry`` returns, for ``_prepare_glb_artifact``."""

    mesh: object
    parts: list | None
    sources: list
    notes: list[str]
    fields: list
    coordinates: object


def _prepare_glb_artifact(obj, field, band, colormap, value_range, unit):
    """Return the mesh, CRS, extra vertex attributes, rendering, parts and
    manifest warnings of a GLB.

    The mesh is in its exported frame. A BuildingCollection is merged into one
    mesh with one part per building, from ``_glb_building_parts``, and is
    geometry only; the buildings it leaves out are counted in one warning.
    A City is merged the same way, with its terrain mesh, into the parts of
    ``_glb_city_parts``, and is geometry only. A Mesh has no parts here.
    A PointCloud takes the attributes of ``_glb_point_attributes`` and has no
    rendering; one of more points than the cap of ``_glb_point_sample`` is
    validated and sampled to that many rows, and the rows it leaves out are
    counted in one warning. The check of finite vertices applies to
    the rows drawn, after the root transform. A StreamlineCollection becomes
    the lines and joined vertex Fields of ``_glb_lines``, and its lines left
    out are counted in one warning, as buildings are; its Fields are written
    as a Mesh's vertex Fields are.
    Without Fields the GLB of a Mesh or StreamlineCollection is geometry
    only, with no attributes and no rendering. Otherwise one Field is
    written as ``_glb_field_attributes`` selects and writes it. The CRS must
    be projected, alone or as the horizontal part of a compound CRS, with
    every axis it declares in metres. An empty mesh, collection or City, a
    StreamlineCollection without a line of two or more vertices, or without
    a segment between two finite values of the Field, non-finite vertices,
    any other CRS and an option that does not apply raise before anything
    is written. Triangles and surfaces keep the side they face under the root
    transform, as ``exported_coordinates`` keeps it.
    """
    import numpy as np
    from pyproj import CRS

    from ..io.geojson import exported_coordinates, resolve_source_crs
    from ..model import City, Mesh, PointCloud, StreamlineCollection

    if band is not None:
        raise ValueError('band applies to format="png", not "glb"')
    points = isinstance(obj, PointCloud)
    sampled = []
    if points:
        obj, sampled = _glb_point_sample(obj)
    model = exported_coordinates(obj)
    lines = isinstance(model, StreamlineCollection)
    geometry = _glb_geometry(model, points, lines)
    if len(geometry.coordinates) == 0 or (
        not points and not lines and len(geometry.mesh.faces) == 0
    ):
        reason = (
            ""
            if geometry.parts is None
            else ": no building has LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"
        )
        if isinstance(model, City):
            reason = ": it has no terrain mesh, and" + reason[1:]
        if lines:
            reason = ": no streamline has two or more vertices"
        raise ValueError(
            f"Cannot write an empty {type(obj).__name__} as a canonical GLB{reason}"
        )
    if not np.isfinite(geometry.coordinates).all():
        raise ValueError("Canonical GLB export requires finite vertex coordinates")
    crs = resolve_source_crs(model, geometry.sources)
    parsed = CRS.from_user_input(crs)
    # glTF is in metres on every axis; a compound CRS lists its vertical axis.
    if not parsed.is_projected or any(
        axis.unit_conversion_factor != 1.0 for axis in parsed.axis_info
    ):
        raise ValueError(
            f"Canonical GLB export requires a projected CRS in metres, not {crs!r}"
        )
    kind = type(obj).__name__
    if not geometry.fields:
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
        mesh, rendering = geometry.mesh, None
    else:
        mesh, attributes, rendering = _glb_field_attributes(
            obj,
            geometry.mesh,
            geometry.fields,
            len(geometry.coordinates),
            field,
            colormap,
            value_range,
            unit,
        )
    parts = _glb_ground_parts(obj, mesh) if isinstance(model, Mesh) else None
    return _GlbArtifact(
        mesh,
        crs,
        attributes,
        rendering,
        geometry.parts or parts,
        [*geometry.notes, *sampled],
    )


def _glb_point_sample(cloud):
    """Return the PointCloud a GLB of ``cloud`` writes, and its manifest
    warnings.

    The cap is the environment variable ``DTCC_GLB_POINT_CAP``, read at each
    call, else ``_GLB_POINT_CAP``; a value that is not a positive integer is
    ignored with a warning. At most the cap, ``cloud`` itself and no
    warning. Over it, ``cloud`` is first validated as canonical export
    validates it, then its ``n`` rows are cut into as many blocks of
    consecutive rows as the cap and one row of each block is drawn with a
    generator seeded with ``_GLB_POINT_SEED``: the same ordered input, in
    the same software environment, with the same cap, gives the same rows,
    distinct and in input order. The
    sample is a shallow copy with the drawn rows of ``points`` and of a
    nonempty ``classification`` and ``intensity``, without returns, Fields,
    TimeSeries or regions, none of which a points GLB writes; ``cloud`` is
    not changed. One warning counts the rows left out.
    """
    import copy

    import numpy as np

    from ..io.data.lidar import _env_int
    from ..model import exchange

    n = len(cloud.points)
    cap = _env_int("DTCC_GLB_POINT_CAP", _GLB_POINT_CAP, minimum=1)
    if n <= cap:
        return cloud, []
    exchange.validate(cloud)
    rng = np.random.default_rng(_GLB_POINT_SEED)
    edges = np.arange(cap + 1) * n // cap
    rows = rng.integers(edges[:-1], edges[1:])
    sample = copy.copy(cloud)
    sample.points = cloud.points[rows]
    for name in ("classification", "intensity"):
        values = getattr(cloud, name)
        if values.size:
            setattr(sample, name, values[rows])
    sample.return_number = sample.num_returns = np.empty(0)
    sample.fields, sample.time_series, sample.regions = [], [], []
    sample.calculate_bounds()
    return sample, [f"{n - cap} of {n}{_SAMPLED_POINTS}"]


def _glb_ground_parts(obj, mesh):
    """Return the ``terrain`` and ``buildings`` parts of the Mesh ``mesh``,
    or None.

    Only a Dataset that declares ``glb_ground_markers`` guarantees that a
    negative face marker means ground; markers are free labels otherwise.
    With that declaration and one marker per face, some negative and some
    not, ``terrain`` holds the faces with negative markers and ``buildings``
    the rest.
    """
    import numpy as np

    from .registry import get_dataset

    try:
        declared = get_dataset(obj.dataset_context.identity.name).glb_ground_markers
    except (AttributeError, KeyError):
        return None
    markers = np.asarray(mesh.markers)
    # Markers that are not numbers are left to canonical validation to refuse.
    if not declared or markers.dtype.kind not in "iuf":
        return None
    ground = markers < 0
    if len(markers) != len(mesh.faces) or ground.all() or not ground.any():
        return None
    return [
        ("terrain", np.flatnonzero(ground), {}),
        ("buildings", np.flatnonzero(~ground), {}),
    ]


def _glb_geometry(model, points, lines):
    """Return the ``_GlbGeometry`` of ``model``: the mesh, parts, CRS
    sources, warnings, Fields and vertex coordinates of its GLB, in its
    exported frame.

    ``points`` and ``lines`` say whether ``model`` is a PointCloud or a
    StreamlineCollection. The mesh is ``model`` itself, the merged buildings
    of a BuildingCollection, the merged terrain and buildings of a City, or
    the written lines of a StreamlineCollection.
    """
    import numpy as np

    from ..model import BuildingCollection, City

    mesh, parts, sources, notes = model, None, [], []
    if isinstance(model, (BuildingCollection, City)):
        mesh, parts, sources, notes = _glb_building_parts(model.buildings)
        if len(parts) < len(model.buildings):
            count = len(model.buildings)
            notes.append(f"{count - len(parts)} of {count}{_UNMESHED_BUILDINGS}")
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
    return _GlbGeometry(mesh, parts, sources, notes, fields, coordinates)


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
    import numpy as np

    from ..io.meshes import _Z_UP_TO_Y_UP, _gltf_geometry
    from ..model import Mesh, StreamlineCollection
    from ..model.geometry.field_slice import _field_labels, _field_rows

    lines = isinstance(mesh, StreamlineCollection)
    field, name, separator, component, item = _glb_select_field(obj, fields, field)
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
    drawn = None
    if lines:
        # The writer's own rule: a segment is drawn when both its vertices
        # have finite values (COLOR_0 alpha 255).
        validity = np.zeros((len(rows), 4))
        validity[:, 3] = 255 * np.isfinite(rows).all(axis=1)
        pairs = _gltf_geometry(mesh, validity)[1]
        if len(pairs) == 0:
            raise ValueError(
                f"Cannot draw Field '{name}' on the streamlines as a GLB: every "
                "segment has a vertex with a non-finite value"
            )
        drawn = np.isin(np.arange(len(rows)), pairs)
    elif item.association == "vertex":
        # As for placement, only vertices a face uses count.
        drawn = np.isin(np.arange(len(rows)), np.asarray(mesh.faces))
    values, colours, rendering = _glb_field_colours(
        obj, item, name, field, rows, drawn, colormap, value_range, unit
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
    return mesh, {rendering.attribute: raw, "COLOR_0": colours}, rendering


def _glb_select_field(obj, fields, field):
    """Return the selection, name, ``:`` separator, component and Field that
    ``field`` selects among ``fields``, the Fields of ``obj``.

    The separator and component are empty when the selection names no
    component. It raises when there are several Fields and neither ``field``
    nor a declared default that names one of them, when ``field`` is not a
    string, when the selection is empty, and when it names no Field of
    ``fields``.
    """
    kind = type(obj).__name__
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
    return field, name, separator, component, fields[names.index(name)]


def _glb_field_colours(
    obj, item, name, field, rows, drawn, colormap, value_range, unit
):
    """Return the values, ``COLOR_0`` colours and rendering of the ``rows``
    selected by ``field`` from the Field ``item`` of ``obj``.

    ``drawn`` marks the rows a face uses, or is None when every row is
    drawn; only those need a finite value and set the default
    ``value_range``.

    The values are ``rows`` with each invalid row set to 0.0, in the model
    frame and not yet cast to float32.

    A row with any non-finite component is written as 0.0 in every component
    and is transparent. Values beyond float32, no finite drawn row, and a
    ``colormap`` or ``value_range`` that cannot be used raise.
    """
    import matplotlib
    import numpy as np

    from .package import _colormap, _value_range

    finite = np.isfinite(rows)
    if (np.abs(rows[finite]) > np.finfo(np.float32).max).any():
        raise ValueError(f"Field '{name}' has values beyond float32, as a GLB stores")
    valid = finite.all(axis=1)
    counted = valid if drawn is None else valid & drawn
    if not counted.any():
        raise ValueError(
            "Cannot colour a Field with no finite values on drawn vertices as a GLB"
        )
    # A row with any non-finite component is invalid as a whole.
    values = np.where(valid[:, None], rows, 0.0)
    # A whole 2- or 3-component Field is coloured by its magnitude.
    scalar = values[:, 0] if values.shape[1] == 1 else np.linalg.norm(values, axis=1)
    colormap = _colormap(colormap)
    value_range = _value_range(
        value_range, scalar[counted].min(), scalar[counted].max()
    )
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
    return values, colours, rendering


def _linear_rgb(srgb):
    """Return sRGB components in [0, 1] as linear RGB, per IEC 61966-2-1."""
    import numpy as np

    return np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)


# Ends the manifest warning that counts the buildings a GLB leaves out.
_UNMESHED_BUILDINGS = (
    " buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"
)

# Part of the manifest warning that names a building whose surfaces a GLB
# repaired or left out.
_UNMESHABLE_SURFACES = " surfaces could not be meshed as given"

# Ends the manifest warning that counts the streamlines a GLB leaves out.
_SHORT_STREAMLINES = " streamlines have fewer than two vertices"

# The most points a canonical GLB of a PointCloud writes, unless
# DTCC_GLB_POINT_CAP sets it; a larger cloud is sampled to that many rows.
_GLB_POINT_CAP = 5_000_000

# The seed of the draw that samples a PointCloud over the cap.
_GLB_POINT_SEED = 0

# Ends the manifest warning that counts the points a GLB leaves out.
_SAMPLED_POINTS = " points left out of the GLB to meet its point cap"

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
    """Return the merged mesh, GLB parts, CRS sources and notes of ``buildings``.

    The buildings are in their exported frame. Each building is meshed from
    the first of its LOD3, LOD2 and LOD1 geometries, flattened over its
    parts, that is a MultiSurface whose mesh has faces, with
    ``mesh(weld=True, snap=0.005)`` as the buildings Dataset meshes LOD1. Its
    fields, time series and semantic regions are not written, so a
    geometry-only copy is meshed. A surface that cannot be meshed as given is
    repaired or left out (``_glb_mesh_lod``), and a note names the building,
    the LoD and the counts. A building without such a geometry is left
    out. The
    parts, for ``_write_gltf``, are one ``(id, face indices, extras)`` per
    meshed building, in order. The extras are the attributes, checked as canonical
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

    vertices, faces, parts, sources, notes = [], [], [], [], []
    vertex_count = face_count = 0
    for building in buildings:
        nodes = (building, *_descendants(building))
        # GeoJSON places every footprint, so each declares, meshed or not.
        for node in nodes:
            footprint = node.get_geometry(GeometryType.LOD0)
            sources += [footprint, *getattr(footprint, "surfaces", [])]
        # Most detailed first; one that meshes to nothing, such as an empty
        # LOD2, gives way to the next.
        for lod in (GeometryType.LOD3, GeometryType.LOD2, GeometryType.LOD1):
            geometry = building.flatten_geometry(lod)
            if not isinstance(geometry, MultiSurface):
                continue
            part, failed, repaired = _glb_mesh_lod(geometry)
            if failed:
                notes.append(
                    f"building {building.id}: {failed} of {len(geometry.surfaces)} "
                    f"{lod.name}{_UNMESHABLE_SURFACES} ({repaired} repaired, "
                    f"{failed - repaired} left out)"
                )
            if len(part.faces) > 0:
                break
        else:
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
        return Mesh(), [], sources, notes
    mesh = Mesh(vertices=np.vstack(vertices), faces=np.vstack(faces))
    return mesh, parts, sources, notes


def _glb_mesh_lod(geometry):
    """Return the mesh of one building LoD and its failed and repaired counts.

    ``geometry`` is meshed as a geometry-only copy with
    ``mesh(weld=True, snap=0.005)``. When that raises, each surface is meshed
    on its own: one that fails is cleaned with ``clean_surface``, which keeps
    its largest valid part, and meshed again (repaired), or else left out.
    A failing surface with non-finite coordinates raises, and so does the
    original error when no surface fails on its own.
    """
    import contextlib

    import numpy as np

    from ..builder.meshing.backends import resolve_2d_mesher
    from ..builder.meshing.meshing import (
        _mesh_surface_local,
        _with_transform,
        merge_meshes,
    )
    from ..builder.meshing.orientation import orient_faces_consistently
    from ..builder.polygons.surface import clean_surface
    from ..model import Mesh

    copy = geometry.copy(geometry_only=True)
    try:
        return copy.mesh(weld=True, snap=0.005), 0, 0
    except (ValueError, RuntimeError) as error:
        failure = error
    # Outside the per-surface catch: an unknown backend name still raises.
    mesher = resolve_2d_mesher()
    meshes, failed, repaired = [], 0, 0
    for surface in copy.surfaces:
        try:
            meshes.append(_mesh_surface_local(surface, None, mesher))
            continue
        except (ValueError, RuntimeError):
            rings = [surface.vertices, *surface.holes]
            if not all(np.isfinite(ring).all() for ring in rings):
                raise
        failed += 1
        with contextlib.suppress(ValueError, RuntimeError):
            cleaned = clean_surface(surface)
            if cleaned is not None:
                meshes.append(_mesh_surface_local(cleaned, None, mesher))
                repaired += 1
    if not failed:
        raise failure
    meshes = [mesh for mesh in meshes if len(mesh.faces) > 0]
    # As mesh_multisurface assembles the surfaces it meshes one by one.
    mesh = (
        orient_faces_consistently(merge_meshes(meshes, weld=True, snap=0.005))
        if meshes
        else Mesh()
    )
    return _with_transform(mesh, copy), failed, repaired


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

    ``parts``, as for ``_write_gltf``, gives the child nodes of the root;
    without them the mesh is one node. A PointCloud ``mesh`` is written as points, and a
    StreamlineCollection as lines. Returns the placement in ``crs``, spelled
    as pyproj writes it (``EPSG:3006`` for ``epsg:3006``): ``bounds`` and
    ``bounds_wgs84`` cover the vertices that faces or written line segments
    use, or every point drawn, and ``origin``, the root translation, is the
    centre of ``bounds``.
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
