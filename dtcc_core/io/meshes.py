# Copyright(C) 2023 Anders Logg and Dag Wästberg
# Licensed under the MIT License

import json
import re
from copy import copy as _shallow_copy
from functools import partial
from os.path import basename, splitext
from pathlib import Path
from xml.sax.saxutils import quoteattr

import h5py
import meshio
import numpy as np
import pygltflib

from ..builder.geometry.multisurface import merge_coplanar
from ..builder.meshing import disjoint_meshes, merge_meshes
from ..model import (
    Bounds,
    Building,
    City,
    Field,
    GeometryType,
    Mesh,
    PointCloud,
    StreamlineCollection,
    Transform,
    VolumeMesh,
)
from . import generic
from .logging import error, warning
from .model import load_model, save_model
from .xdmf import XDMF_SURFACE_TEMPLATE, XDMF_VOLUME_TEMPLATE

_XDMF_FIELD_GROUP = "Mesh/mesh/fields"

try:
    import pyassimp

    HAS_ASSIMP = True
except:
    HAS_ASSIMP = False


def has_assimp():
    """
    Check whether pyassimp is available for mesh I/O.

    Returns
    -------
    bool
        ``True`` if pyassimp was imported successfully; otherwise ``False``.
    """
    return HAS_ASSIMP


def _load_meshio_mesh(path):
    mesh = meshio.read(path)
    vertices = mesh.points[:, :3]
    tri_faces = mesh.cells_dict.get("triangle", np.empty((0, 3), dtype=np.int64))
    quad_faces = mesh.cells_dict.get("quad", np.empty((0, 4), dtype=np.int64))
    if len(quad_faces) > 0:
        warning("Mesh contains quads. Converting quads to triangles")
    for f in quad_faces:
        # triangulate quads
        if len(f) == 4:
            tri_faces = np.vstack(
                [
                    tri_faces,
                    [f[0], f[1], f[2]],
                    [f[0], f[2], f[3]],
                ]
            )

    # FIXME: What about normals?
    return Mesh(vertices=vertices, faces=tri_faces)


def _load_meshio_volume_mesh(path):
    mesh = meshio.read(path)
    vertices = mesh.points[:, :3]
    cells = mesh.cells[0].data.astype(np.int64)
    return VolumeMesh(vertices=vertices, cells=cells)


def _load_xdmf_volume_mesh(path):
    path = Path(path)
    h5_path = path.with_suffix(".h5")
    if not h5_path.exists():
        return _load_meshio_volume_mesh(path)

    try:
        with h5py.File(h5_path, "r") as h5_file:
            mesh_grp = h5_file["Mesh/mesh"]
            vertices = np.asarray(mesh_grp["geometry"], dtype=np.float64)
            cells = np.asarray(mesh_grp["topology"], dtype=np.int64)
            volume_mesh = VolumeMesh(vertices=vertices, cells=cells)

            tags_grp = h5_file.get("MeshTags/boundary_markers")
            if tags_grp is not None:
                boundary_faces = np.asarray(tags_grp["topology"], dtype=np.int64)
                boundary_markers = np.asarray(tags_grp["values"], dtype=np.int64)
                if len(boundary_markers) > 0:
                    volume_mesh.boundary_faces = boundary_faces
                    volume_mesh.boundary_markers = boundary_markers

            volume_mesh.fields = _load_native_xdmf_fields(h5_file)
            return volume_mesh
    except (OSError, KeyError, TypeError, ValueError) as exc:
        warning(
            "Falling back to meshio volume-mesh loading for %s after native XDMF/HDF5 load failed: %s",
            path,
            exc,
        )
        return _load_meshio_volume_mesh(path)


def _load_meshio_city_mesh(
    path, lod=GeometryType.LOD1, merge_coplanar_surfaces=True
) -> City:
    city = City()

    mesh = _load_meshio_mesh(path)
    disjointed_mesh = disjoint_meshes(mesh)

    buildings = []
    for m in disjointed_mesh:
        b = Building()
        building_ms = m.to_multisurface()
        if merge_coplanar_surfaces:
            building_ms = merge_coplanar(building_ms)
        b.add_geometry(building_ms, lod)
        buildings.append(b)
    city.add_buildings(buildings)
    city.calculate_bounds()
    return city


def _meshio_data_from_fields(mesh, cell_count):
    point_data = {}
    cell_data = {}
    fields = getattr(mesh, "fields", []) or []
    for index, field in enumerate(fields):
        values = np.asarray(field.values)
        if values.size == 0:
            continue

        dim = int(getattr(field, "dim", 1) or 1)
        if dim > 1:
            if values.ndim == 1:
                if values.size % dim != 0:
                    warning(
                        "Skipping field %s during mesh export: values do not match dim=%s",
                        field.name,
                        dim,
                    )
                    continue
                values = values.reshape((-1, dim))
            elif values.ndim == 2 and values.shape[1] != dim:
                if values.size % dim != 0:
                    warning(
                        "Skipping field %s during mesh export: values do not match dim=%s",
                        field.name,
                        dim,
                    )
                    continue
                values = values.reshape((-1, dim))
        else:
            values = values.reshape((-1,))

        name = field.name or f"field_{index}"
        if len(values) == len(mesh.vertices):
            point_data[name] = values
        elif len(values) == cell_count:
            cell_data[name] = [values]
        else:
            warning(
                "Skipping field %s during mesh export: %s values do not match "
                "%s vertices or %s cells",
                name,
                len(values),
                len(mesh.vertices),
                cell_count,
            )

    return point_data, cell_data


def _decode_hdf5_attr(value, default=""):
    if value is None:
        return default
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return value


def _raise_xdmf_field_value_error(
    field_name,
    dim,
    actual_shape,
    actual_count,
    vertex_count,
    cell_count,
    reason,
):
    raise ValueError(
        f"Cannot serialize VolumeMesh field {field_name!r} to XDMF: {reason}; "
        f"dim={dim}, actual shape={actual_shape}, actual entry count={actual_count}, "
        f"expected vertex count={vertex_count}, expected cell count={cell_count}."
    )


def _sanitize_hdf5_field_name(name, index, used_names):
    fallback = f"field_{index}"
    raw_name = str(name) if name else fallback
    candidate = re.sub(r"[^0-9A-Za-z_.-]+", "_", raw_name).strip("_")
    if not candidate:
        candidate = fallback

    base = candidate
    suffix = 2
    while candidate in used_names:
        candidate = f"{base}_{suffix}"
        suffix += 1
    used_names.add(candidate)
    return candidate


def _xdmf_number_type_and_precision(dtype):
    if np.issubdtype(dtype, np.integer):
        return "Int", np.dtype(dtype).itemsize
    if np.issubdtype(dtype, np.floating):
        return "Float", np.dtype(dtype).itemsize
    raise TypeError(f"Unsupported XDMF field dtype {np.dtype(dtype)}")


def _normalize_xdmf_field(field, index, vertex_count, cell_count, used_dataset_names):
    field_name = getattr(field, "name", "") or f"field_{index}"
    raw_values = np.asarray(getattr(field, "values", np.empty(0)))
    actual_shape = raw_values.shape

    try:
        dim = int(getattr(field, "dim", 1) or 1)
    except (TypeError, ValueError):
        _raise_xdmf_field_value_error(
            field_name,
            getattr(field, "dim", None),
            actual_shape,
            raw_values.size,
            vertex_count,
            cell_count,
            "field dim must be an integer",
        )

    if dim not in (1, 2, 3):
        _raise_xdmf_field_value_error(
            field_name,
            dim,
            actual_shape,
            raw_values.size,
            vertex_count,
            cell_count,
            "field dim must be 1, 2, or 3",
        )

    if raw_values.size == 0:
        _raise_xdmf_field_value_error(
            field_name,
            dim,
            actual_shape,
            0,
            vertex_count,
            cell_count,
            "field values are empty",
        )

    if np.issubdtype(raw_values.dtype, np.complexfloating) or not (
        np.issubdtype(raw_values.dtype, np.integer)
        or np.issubdtype(raw_values.dtype, np.floating)
    ):
        _raise_xdmf_field_value_error(
            field_name,
            dim,
            actual_shape,
            raw_values.size,
            vertex_count,
            cell_count,
            f"field values must be real numeric data, got dtype {raw_values.dtype}",
        )

    if dim == 1:
        values = raw_values.reshape(-1)
    elif raw_values.ndim == 1:
        if raw_values.size % dim != 0:
            _raise_xdmf_field_value_error(
                field_name,
                dim,
                actual_shape,
                raw_values.size,
                vertex_count,
                cell_count,
                "flat field values cannot be reshaped by dim",
            )
        values = raw_values.reshape((-1, dim))
    elif raw_values.ndim == 2 and raw_values.shape[1] == dim:
        values = raw_values
    else:
        _raise_xdmf_field_value_error(
            field_name,
            dim,
            actual_shape,
            raw_values.shape[0] if raw_values.ndim > 0 else raw_values.size,
            vertex_count,
            cell_count,
            "field values shape is inconsistent with dim",
        )

    actual_count = len(values)
    if actual_count == vertex_count:
        center = "Node"
    elif actual_count == cell_count:
        center = "Cell"
    else:
        _raise_xdmf_field_value_error(
            field_name,
            dim,
            actual_shape,
            actual_count,
            vertex_count,
            cell_count,
            "field value count does not match vertices or cells",
        )

    number_type, precision = _xdmf_number_type_and_precision(values.dtype)
    dataset_name = _sanitize_hdf5_field_name(field_name, index, used_dataset_names)

    return {
        "name": str(field_name),
        "dataset_name": dataset_name,
        "values": values,
        "dim": dim,
        "center": center,
        "attribute_type": "Scalar" if dim == 1 else "Vector",
        "number_type": number_type,
        "precision": precision,
        "unit": str(getattr(field, "unit", "") or ""),
        "description": str(getattr(field, "description", "") or ""),
        "index": index,
    }


def _normalize_xdmf_fields(mesh):
    used_dataset_names = set()
    vertex_count = len(mesh.vertices)
    cell_count = len(mesh.cells)
    fields = getattr(mesh, "fields", []) or []
    return [
        _normalize_xdmf_field(
            field, index, vertex_count, cell_count, used_dataset_names
        )
        for index, field in enumerate(fields)
    ]


def _write_xdmf_fields(h5_file, field_specs):
    if not field_specs:
        return

    fields_group = h5_file.require_group(_XDMF_FIELD_GROUP)
    for field_spec in field_specs:
        dataset = fields_group.create_dataset(
            field_spec["dataset_name"], data=field_spec["values"]
        )
        dataset.attrs["name"] = field_spec["name"]
        dataset.attrs["unit"] = field_spec["unit"]
        dataset.attrs["description"] = field_spec["description"]
        dataset.attrs["dim"] = field_spec["dim"]
        dataset.attrs["center"] = field_spec["center"]
        dataset.attrs["index"] = field_spec["index"]


def _xdmf_data_dimensions(field_spec):
    if field_spec["dim"] == 1:
        return str(len(field_spec["values"]))
    return f"{len(field_spec['values'])} {field_spec['dim']}"


def _xdmf_field_attributes(field_specs, h5_filename):
    if not field_specs:
        return ""

    attributes = []
    for field_spec in field_specs:
        hdf5_path = f"{h5_filename}:/{_XDMF_FIELD_GROUP}/{field_spec['dataset_name']}"
        attributes.append(
            f"""      <Attribute Name={quoteattr(field_spec["name"])}
                 AttributeType="{field_spec["attribute_type"]}"
                 Center="{field_spec["center"]}">
        <DataItem Format="HDF"
                  NumberType="{field_spec["number_type"]}"
                  Precision="{field_spec["precision"]}"
                  Dimensions="{_xdmf_data_dimensions(field_spec)}">
          {hdf5_path}
        </DataItem>
      </Attribute>"""
        )
    return "\n".join(attributes)


def _load_native_xdmf_fields(h5_file):
    fields_group = h5_file.get(_XDMF_FIELD_GROUP)
    if fields_group is None:
        return []

    datasets = sorted(
        fields_group.values(),
        key=lambda dataset: int(dataset.attrs.get("index", 0)),
    )
    fields = []
    for dataset in datasets:
        dim = int(dataset.attrs.get("dim", 1))
        values = np.asarray(dataset)
        if dim == 1:
            values = values.reshape((-1, 1))
        else:
            values = values.reshape((-1, dim))

        fields.append(
            Field(
                name=str(_decode_hdf5_attr(dataset.attrs.get("name"), "")),
                unit=str(_decode_hdf5_attr(dataset.attrs.get("unit"), "")),
                description=str(
                    _decode_hdf5_attr(dataset.attrs.get("description"), "")
                ),
                values=values,
                dim=dim,
            )
        )
    return fields


def _save_meshio_mesh(mesh, path):
    point_data, cell_data = _meshio_data_from_fields(mesh, len(mesh.faces))
    if mesh.markers is not None and len(mesh.markers) > 0:
        cell_data["markers"] = [mesh.markers]
    _mesh = meshio.Mesh(
        mesh.vertices,
        [("triangle", mesh.faces)],
        point_data=point_data,
        cell_data=cell_data,
    )
    kwargs = {}
    if path.suffix.lower() == ".stl":
        kwargs["binary"] = True
    meshio.write(path, _mesh, **kwargs)


def _save_meshio_volume_mesh(mesh, path):
    point_data, cell_data = _meshio_data_from_fields(mesh, len(mesh.cells))
    if mesh.markers is not None and len(mesh.markers) > 0:
        cell_data["markers"] = [mesh.markers]
    _mesh = meshio.Mesh(
        mesh.vertices,
        [("tetra", mesh.cells)],
        point_data=point_data,
        cell_data=cell_data,
    )
    meshio.write(path, _mesh)


def _save_xdmf_mesh(mesh, path):
    """Save a surface Mesh to XDMF/HDF5 in a FEniCSx-compatible layout."""
    base, ext = splitext(path)
    h5_path = base + ".h5"
    with h5py.File(h5_path, "w") as h5_file:
        mesh_grp = h5_file.require_group("Mesh/mesh")
        mesh_grp.create_dataset("geometry", data=mesh.vertices, dtype="float64")
        mesh_grp.create_dataset("topology", data=mesh.faces, dtype="int64")

        if mesh.markers is not None and len(mesh.markers) > 0:
            tags_grp = h5_file.require_group("MeshTags/boundary_markers")
            tags_grp.create_dataset("topology", data=mesh.faces, dtype="int64")
            tags_grp.create_dataset("values", data=mesh.markers, dtype="int32")

    xdmf_content = XDMF_SURFACE_TEMPLATE.format(
        h5file=basename(h5_path),
        n_triangles=len(mesh.faces),
        n_pts=len(mesh.vertices),
    )

    with open(path, "w") as xdmf_file:
        xdmf_file.write(xdmf_content)


def _save_xdmf_volume_mesh(mesh, path):
    path = Path(path)
    base, ext = splitext(path)
    h5_path = base + ".h5"
    marker_sidecar_path = path.with_name(f"{path.stem}_boundary_markers{path.suffix}")
    field_specs = _normalize_xdmf_fields(mesh)

    if not hasattr(mesh, "boundary_markers") or mesh.boundary_markers is None:
        facet_cells = np.empty((0, 3), dtype=int)
        facet_markers = np.empty(0, dtype=int)
    elif len(mesh.boundary_markers) == 0:
        facet_cells = np.empty((0, 3), dtype=int)
        facet_markers = np.empty(0, dtype=int)
    else:
        if type(mesh.boundary_markers) is dict:
            facets = np.array(list(mesh.boundary_markers.keys()), dtype=int)
            markers = np.array(list(mesh.boundary_markers.values()), dtype=int)
        else:
            facets = np.array(mesh.boundary_faces, dtype=int)
            markers = np.array(mesh.boundary_markers, dtype=int)
        ids = np.sort(facets, axis=1)
        idx = np.lexsort(ids.T)
        facet_cells = facets[idx]
        facet_markers = markers[idx]

    with h5py.File(h5_path, "w") as h5_file:
        mesh_grp = h5_file.require_group("Mesh/mesh")
        mesh_grp.create_dataset("geometry", data=mesh.vertices, dtype="float64")
        mesh_grp.create_dataset("topology", data=mesh.cells, dtype="int64")

        tags_grp = h5_file.require_group("MeshTags/boundary_markers")
        tags_grp.create_dataset("topology", data=facet_cells, dtype="int64")
        tags_grp.create_dataset("values", data=facet_markers, dtype="int32")
        _write_xdmf_fields(h5_file, field_specs)

    xdmf_content = XDMF_VOLUME_TEMPLATE.format(
        h5file=basename(h5_path),
        n_tets=len(mesh.cells),
        n_pts=len(mesh.vertices),
        n_facets=len(facet_markers),
        field_attributes=_xdmf_field_attributes(field_specs, basename(h5_path)),
    )

    with open(path, "w") as xdmf_file:
        xdmf_file.write(xdmf_content)
    if marker_sidecar_path.exists():
        marker_sidecar_path.unlink()


# glTF is y-up and DTCC is z-up: (x, y, z) maps to (x, z, -y), a proper
# rotation that keeps triangle winding.
_Z_UP_TO_Y_UP = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]])


class _GLTF2(pygltflib.GLTF2):
    """A pygltflib GLTF2 that writes each node's ``extras`` as given.

    pygltflib leaves out every null and empty value (``None``, ``""``, ``[]``
    and ``{}``) when it writes JSON, also inside ``extras``. Node ``extras``
    are written again here, in full; all other output is pygltflib's.
    """

    def to_json(self, **kwargs):
        text = super().to_json(**kwargs)
        if not any(node.extras for node in self.nodes):
            return text
        data = json.loads(text)
        for node, written in zip(self.nodes, data["nodes"], strict=True):
            if node.extras:
                written["extras"] = node.extras
        return json.dumps(data, **kwargs)


def _add_gltf_parts(model, faces, pieces, parts):
    """Append one node per part of ``parts`` to ``model``; return their indices.

    A part with face indices (an array) gets the next mesh index, and its
    faces, re-indexed, and the vertices they use are appended to ``pieces``.
    A group (a list of parts) gets no mesh; its parts become its children.
    """
    indices = []
    for name, part, extras in parts:
        node = pygltflib.Node(name=name, extras=extras)
        indices.append(len(model.nodes))
        model.nodes.append(node)
        if isinstance(part, list):
            node.children = _add_gltf_parts(model, faces, pieces, part)
        else:
            node.mesh = len(pieces)
            used, inverse = np.unique(faces[part], return_inverse=True)
            pieces.append((inverse.reshape(-1, 3), used))
    return indices


def _gltf_geometry(mesh, colours=None):
    """Return the float64 vertices, index rows and primitive mode of ``mesh``.

    A Mesh gives its vertices and faces, as TRIANGLES. A PointCloud gives its
    points and no index rows (None), as POINTS. A StreamlineCollection gives
    the vertices of its lines in line order and one row ``(i, i + 1)`` per
    pair of consecutive vertices of a line, as LINES, leaving out each pair
    with a vertex whose alpha in ``colours`` (its ``COLOR_0``) is below 255.
    """
    if isinstance(mesh, PointCloud):
        return np.asarray(mesh.points, dtype=np.float64), None, pygltflib.POINTS
    if isinstance(mesh, StreamlineCollection):
        vertices = np.vstack(
            [np.asarray(line.vertices, dtype=np.float64) for line in mesh.lines]
        )
        ends = np.cumsum([len(line.vertices) for line in mesh.lines]) - 1
        # Every vertex but the last of its line starts a segment.
        starts = np.setdiff1d(np.arange(len(vertices)), ends)
        pairs = np.column_stack([starts, starts + 1])
        if colours is not None:
            pairs = pairs[(colours[pairs, 3] == 255).all(axis=1)]
        return vertices, pairs, pygltflib.LINES
    vertices = np.asarray(mesh.vertices, dtype=np.float64)
    return vertices, np.asarray(mesh.faces), pygltflib.TRIANGLES


def _save_gltf_mesh(mesh, path):
    """The ``save()`` handler for .gltf and .glb: ``_write_gltf`` with geometry
    only, centred on every vertex."""
    _write_gltf(mesh, path)


def _write_gltf(mesh, path, attributes=None, parts=None, drawn_origin=False):
    """Save a triangle mesh as glTF 2.0 (.gltf with a .bin file, or .glb).

    Indices are written as uint32 and positions as float32, matching the
    accessor types. Positions are stored relative to the centre of the
    bounding box, which goes in the node translation, so projected
    coordinates such as SWEREF 99 TM northings keep float32 precision. The
    box is that of every vertex, or with ``drawn_origin`` that of the
    vertices the index rows use (every point of a PointCloud). The mesh is
    rotated from z-up to glTF's y-up. Returns that centre in the mesh's own
    z-up frame.

    ``attributes`` maps extra vertex attribute names to float32 arrays of
    shape (vertices, 1 to 4), written as they are, and ``COLOR_0`` to a
    uint8 array of shape (vertices, 4), written as normalized integers. These
    are the only kinds supported, and nothing checks for others. With ``COLOR_0`` the
    primitive gets a non-metallic, fully rough material, so the colours show
    as they are; its ``alphaMode`` is ``MASK`` when a ``COLOR_0`` alpha is
    below 255, so the surface around those vertices is not drawn.

    Without ``parts`` the scene has one node, with the translation and the
    mesh. ``parts`` is a list of ``(name, face indices, extras)``: the root
    node then keeps the translation and has no mesh, and each part becomes a
    child node, in order, named ``name``, with ``extras`` (a JSON-compatible
    dict, written as given; empty for none) and its own mesh of those faces.
    Face indices are an array. A part whose second item is a Python list is
    a group instead: the list holds parts, and the group becomes a node with
    no mesh whose children are those parts, in order. A part holds
    only the vertices its faces use, re-indexed, with the attributes sliced
    to them, so a vertex shared by two parts is written in
    both. All parts are relative to the same translation and share the one
    material.

    A PointCloud, given as ``mesh``, is written the same way as one POINTS
    primitive (mode 0) of its ``points``, with no indices, no ``parts`` and
    no material: three.js colours points from ``COLOR_0`` without one.

    A StreamlineCollection, given as ``mesh``, is written the same way as one
    LINES primitive (mode 1) of the vertices of its ``lines``, in line order,
    with no ``parts``. Its uint32 indices are pairs ``(i, i + 1)`` joining
    consecutive vertices of each line, never two lines, and no pair touches a
    vertex whose ``COLOR_0`` alpha is below 255; such a vertex stays in
    POSITION and the attributes. Lines have no material: three.js draws them
    unlit and colours them from ``COLOR_0`` without one.
    """
    vertices, faces, mode = _gltf_geometry(mesh, (attributes or {}).get("COLOR_0"))
    points = faces is None
    if not points and faces.size == 0:
        raise ValueError(f"Unable to save mesh to {path}: the mesh has no faces.")
    if not points and (faces.min() < 0 or faces.max() >= len(vertices)):
        raise ValueError(
            f"Unable to save mesh to {path}: face indices must be in "
            f"[0, {len(vertices) - 1}], the range of the mesh vertices."
        )
    vertices = vertices @ _Z_UP_TO_Y_UP.T
    drawn = vertices[np.unique(faces)] if drawn_origin and not points else vertices
    origin = (drawn.min(axis=0) + drawn.max(axis=0)) / 2.0
    positions = (vertices - origin).astype(np.float32)
    extra = attributes or {}

    model = _GLTF2()
    model.scenes.append(pygltflib.Scene(nodes=[0]))
    model.scene = 0
    if parts is None:
        model.nodes.append(pygltflib.Node(mesh=0, translation=origin.tolist()))
        pieces = [(faces, slice(None))]
    else:
        model.nodes.append(pygltflib.Node(translation=origin.tolist()))
        pieces = []
        model.nodes[0].children = _add_gltf_parts(model, faces, pieces, parts)
    if "COLOR_0" in extra and mode == pygltflib.TRIANGLES:
        masked = (extra["COLOR_0"][:, 3] < 255).any()
        model.materials.append(
            pygltflib.Material(
                pbrMetallicRoughness=pygltflib.PbrMetallicRoughness(
                    metallicFactor=0, roughnessFactor=1
                ),
                alphaMode=pygltflib.MASK if masked else pygltflib.OPAQUE,
            )
        )

    # float32 components, uint32 indices and uint8 VEC4 colours are 4-byte
    # multiples per element, so each view stays aligned.
    data = bytearray()

    def add(values, target, **accessor):
        model.bufferViews.append(
            pygltflib.BufferView(
                buffer=0, byteLength=values.nbytes, byteOffset=len(data), target=target
            )
        )
        data.extend(values.tobytes())
        model.accessors.append(
            pygltflib.Accessor(
                bufferView=len(model.bufferViews) - 1, count=len(values), **accessor
            )
        )
        return len(model.accessors) - 1

    for part_faces, used in pieces:
        part_positions = positions[used]
        primitive = pygltflib.Primitive(mode=mode)
        if part_faces is not None:
            indices = part_faces.astype(np.uint32).flatten()
            primitive.indices = add(
                indices,
                pygltflib.ELEMENT_ARRAY_BUFFER,
                componentType=pygltflib.UNSIGNED_INT,
                type=pygltflib.SCALAR,
                max=[int(indices.max())],
                min=[int(indices.min())],
            )
        primitive.attributes = {
            "POSITION": add(
                part_positions,
                pygltflib.ARRAY_BUFFER,
                componentType=pygltflib.FLOAT,
                type=pygltflib.VEC3,
                max=part_positions.max(axis=0).tolist(),
                min=part_positions.min(axis=0).tolist(),
            )
        }
        for name, values in extra.items():
            colour = values.dtype == np.uint8
            primitive.attributes[name] = add(
                np.ascontiguousarray(values[used]),
                pygltflib.ARRAY_BUFFER,
                componentType=pygltflib.UNSIGNED_BYTE if colour else pygltflib.FLOAT,
                normalized=colour,
                type={
                    1: pygltflib.SCALAR,
                    2: pygltflib.VEC2,
                    3: pygltflib.VEC3,
                    4: pygltflib.VEC4,
                }[values.shape[1]],
            )
        if model.materials:
            primitive.material = 0
        model.meshes.append(pygltflib.Mesh(primitives=[primitive]))

    data = bytes(data)
    model.buffers.append(pygltflib.Buffer(byteLength=len(data)))

    # FIXME: Figure out how to handle optional arguments
    # if write_format == "json":
    #    buffer.uri = "data:application/octet-stream;base64," + base64.b64encode(
    #        data
    #    ).decode("utf-8")
    # elif write_format == "binary":
    #    model.set_binary_blob(data)

    model.set_binary_blob(data)
    model.save(path)
    return origin @ _Z_UP_TO_Y_UP


def _load_assimp_mesh(path):
    if not HAS_ASSIMP:
        error(
            f"Unable to load mesh {path}: .dae and .fbx import requires pyassimp "
            "and the native Assimp library. See https://www.assimp.org "
            "for installation instructions."
        )
    with pyassimp.load(str(path)) as scene:
        _meshes = scene.meshes
    if len(_meshes) == 0:
        warning(f"No meshes found in file {path}")
        return Mesh()
    meshes = [Mesh(vertices=m.vertices, faces=m.faces) for m in _meshes]

    mesh = merge_meshes(meshes, weld=True)
    return mesh


def _save_assimp_mesh(mesh, path):
    error("Not implemented, please FIXME")


_load_formats = {
    Mesh: {
        ".dtcc": partial(load_model, expected_type=Mesh),
        ".obj": _load_meshio_mesh,
        ".ply": _load_meshio_mesh,
        ".stl": _load_meshio_mesh,
        ".vtk": _load_meshio_mesh,
        ".vtu": _load_meshio_mesh,
        ".xdmf": _load_meshio_mesh,
        ".dae": _load_assimp_mesh,
        ".fbx": _load_assimp_mesh,
    },
    VolumeMesh: {
        ".dtcc": partial(load_model, expected_type=VolumeMesh),
        ".obj": _load_meshio_volume_mesh,
        ".ply": _load_meshio_volume_mesh,
        ".stl": _load_meshio_volume_mesh,
        ".vtk": _load_meshio_volume_mesh,
        ".vtu": _load_meshio_volume_mesh,
        ".bdf": _load_meshio_volume_mesh,
        ".inp": _load_meshio_volume_mesh,
        ".xdmf": _load_xdmf_volume_mesh,
    },
    City: {
        ".obj": _load_meshio_city_mesh,
        ".ply": _load_meshio_city_mesh,
        ".stl": _load_meshio_city_mesh,
        ".vtk": _load_meshio_city_mesh,
        ".vtu": _load_meshio_city_mesh,
    },
}

_save_formats = {
    Mesh: {
        ".dtcc": save_model,
        ".obj": _save_meshio_mesh,
        ".ply": _save_meshio_mesh,
        ".stl": _save_meshio_mesh,
        ".vtk": _save_meshio_mesh,
        ".vtu": _save_meshio_mesh,
        ".gltf": _save_gltf_mesh,
        ".gltf2": _save_gltf_mesh,
        ".glb": _save_gltf_mesh,
        ".xdmf": _save_xdmf_mesh,
    },
    VolumeMesh: {
        ".dtcc": save_model,
        ".obj": _save_meshio_volume_mesh,
        ".ply": _save_meshio_volume_mesh,
        ".stl": _save_meshio_volume_mesh,
        ".vtk": _save_meshio_volume_mesh,
        ".vtu": _save_meshio_volume_mesh,
        ".bdf": _save_meshio_volume_mesh,
        ".inp": _save_meshio_volume_mesh,
        ".xdmf": _save_xdmf_volume_mesh,  # _save_meshio_volume_mesh,
    },
}

if HAS_ASSIMP:
    _save_formats[Mesh].update(
        {
            ".dae": _save_assimp_mesh,
            ".fbx": _save_assimp_mesh,
        }
    )


def load_mesh(path, **kwargs):
    """
    Load a surface mesh from file.

    For canonical .dtcc input, validate_schema=False bypasses semantic evaluation.

    Parameters
    ----------
    path : str or Path
        Path to the mesh file.

    Returns
    -------
    Mesh
        Loaded mesh instance.
    """
    return generic.load(path, "mesh", Mesh, _load_formats, **kwargs)


def load_volume_mesh(path, **kwargs):
    """
    Load a volume mesh from file.

    Parameters
    ----------
    path : str or Path
        Path to the mesh file.

    Returns
    -------
    VolumeMesh
        Loaded volume mesh instance.
    """
    return generic.load(path, "mesh", VolumeMesh, _load_formats, **kwargs)


def load_mesh_as_city(
    path,
    lod=GeometryType.LOD1,
    merge_coplanar_surfaces=True,
    *,
    derive_footprints: bool = False,
    tolerance: float = 0.002,
    wall_angle_tolerance: float = 0.1,
    on_error: str = "raise",
) -> City:
    """
    Load a mesh and wrap it as a City object.

    Parameters
    ----------
    path : str or Path
        Path to the mesh file.
    lod : GeometryType, default GeometryType.LOD1
        Level of detail assigned to the imported geometry.
    merge_coplanar_surfaces : bool, default True
        Whether to merge coplanar surfaces on load.
    derive_footprints : bool, default False
        Derive roof-level Buildings with ``builder.footprints_from_lod1`` after
        loading. Requires LOD1. Input connected components are split first;
        separate source Buildings are never recombined.
    tolerance : float, default 0.002
        Footprint conversion's total positional budget in local metres.
    wall_angle_tolerance : float, default 0.1
        Footprint conversion's wall-angle tolerance in degrees.
    on_error : {"raise", "warn"}, default "raise"
        Footprint conversion failure policy. "warn" keeps each failed source
        intact and records it in the returned City's conversion report.
        Nondefault conversion options require ``derive_footprints=True``.

    Returns
    -------
    City
        City containing the mesh geometry, or derived footprint Buildings and
        a conversion report when ``derive_footprints=True``.
    """
    if not isinstance(derive_footprints, bool):
        raise TypeError("derive_footprints must be a bool")
    if derive_footprints:
        if str(lod).lower() not in ("lod1", "geometrytype.lod1"):
            raise ValueError("derive_footprints requires LOD1")
    elif (tolerance, wall_angle_tolerance, on_error) != (0.002, 0.1, "raise"):
        raise ValueError("Conversion options require derive_footprints=True")
    city = generic.load(
        path,
        "city_mesh",
        City,
        _load_formats,
        lod=lod,
        merge_coplanar_surfaces=merge_coplanar_surfaces,
    )
    if derive_footprints:
        from ..builder import footprints_from_lod1

        return footprints_from_lod1(
            city,
            tolerance=tolerance,
            wall_angle_tolerance=wall_angle_tolerance,
            on_error=on_error,
        )
    return city


def bounds_center_offset(bounds) -> tuple[float, float, float]:
    """Return the offset that moves the x/y centre of ``bounds`` to the origin.

    ``bounds`` is a Bounds or 4 floats ``(xmin, ymin, xmax, ymax)`` or 6 floats
    ``(xmin, ymin, zmin, xmax, ymax, zmax)``. Heights are never shifted.
    """
    if isinstance(bounds, Bounds):
        xmin, ymin, xmax, ymax = bounds.xmin, bounds.ymin, bounds.xmax, bounds.ymax
    else:
        values = [float(value) for value in bounds]
        if len(values) == 4:
            xmin, ymin, xmax, ymax = values
        elif len(values) == 6:
            xmin, ymin, _zmin, xmax, ymax, _zmax = values
        else:
            raise ValueError("Bounds must be 4 or 6 floats")
    return (
        -(float(xmin) + float(xmax)) / 2.0,
        -(float(ymin) + float(ymax)) / 2.0,
        0.0,
    )


def centered_copy(mesh, center_on_origin=True):
    """Return a copy of ``mesh`` moved so an x/y centre sits at the origin.

    Coordinates in national grids are millions of metres from the origin,
    which 32-bit formats such as STL cannot store precisely and CAD tools
    handle poorly. ``mesh`` itself is not modified: the copy gets a new vertex
    array and shares every other array with the original. The copy also gets
    its own ``Transform`` undoing the shift, so it still maps to the same
    global position as the original.

    Parameters
    ----------
    mesh : Mesh or VolumeMesh
        The mesh to copy.
    center_on_origin : bool, Bounds or sequence of float
        ``True`` centres on the mesh's own x/y extent. Bounds centre on that
        area instead, so meshes saved separately for the same area stay
        aligned. Heights are unchanged either way.
    """
    vertices = np.asarray(mesh.vertices, dtype=np.float64)
    if center_on_origin is not True:
        offset = bounds_center_offset(center_on_origin)
    elif len(vertices) == 0:
        offset = (0.0, 0.0, 0.0)
    else:
        low = vertices[:, :2].min(axis=0)
        high = vertices[:, :2].max(axis=0)
        offset = bounds_center_offset((low[0], low[1], high[0], high[1]))

    shifted = _shallow_copy(mesh)
    # An empty mesh has no vertex rows to shift.
    shifted.vertices = (
        vertices + np.asarray(offset) if len(vertices) else vertices.copy()
    )
    shifted._bounds = None
    # The copy maps its local coordinates back to the original frame: undo the
    # shift, then apply whatever transform the original had. A new Transform
    # also keeps the copy from sharing the original's.
    undo = np.eye(4)
    undo[:3, 3] = -np.asarray(offset, dtype=np.float64)
    shifted.transform = Transform(
        srs=mesh.transform.srs,
        affine=np.asarray(mesh.transform.affine, dtype=np.float64) @ undo,
    )
    return shifted


def save(mesh, path, center_on_origin=False, **kwargs):
    """
    Save a mesh to a file

    For canonical .dtcc output, validate_schema=False bypasses semantic evaluation.

    Other formats write their supported geometry and static data subset;
    attached time series are omitted without changing the source mesh.
    Save as .dtcc to preserve time series and their metadata.

    Parameters
    ----------
    mesh : Mesh
        The mesh to save
    path : str or Path
        The path to save the mesh to
    center_on_origin : bool, Bounds or sequence of float, optional
        Write the mesh moved so an x/y centre sits at the origin, leaving the
        mesh object unchanged. ``True`` centres on the mesh's own extent;
        bounds centre on that area so separately saved meshes stay aligned.
        Heights are unchanged. Off by default.
    """
    if center_on_origin is not False and center_on_origin is not None:
        mesh = centered_copy(mesh, center_on_origin)
    generic.save(mesh, path, "mesh", _save_formats, **kwargs)


def list_io():
    """
    Return a dictionary with the formats supported by load_mesh and save_mesh

    Returns
    -------
    dict
        A dictionary with the following keys

        - load_formats: A list of file extensions supported by load_mesh
        - save_formats: A list of file extensions supported by save_mesh
    """
    return generic.list_io("mesh", _load_formats, _save_formats)


def print_io():
    """
    Print a table of the supported formats for load_mesh and save_mesh

    """

    generic.print_io("mesh", _load_formats, _save_formats)
