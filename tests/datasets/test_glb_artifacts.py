"""Map-placed GLB artifacts in canonical packages."""

from __future__ import annotations

import json
import math
import re
import zipfile

import matplotlib
import numpy as np
import pygltflib
import pytest
from pyproj import Transformer

import dtcc_core.datasets as datasets
from dtcc_core.builder import building_from_footprint
from dtcc_core.datasets import _glb as glb_module
from dtcc_core.datasets import attach_dataset_context, load_model_package
from dtcc_core.datasets.schema import DatasetArtifact, MeshPlacement, MeshRendering
from dtcc_core.model import (
    Building,
    BuildingCollection,
    BuildingPart,
    City,
    Field,
    GeometryType,
    LineString,
    Mesh,
    MultiSurface,
    PointCloud,
    Raster,
    SemanticRegion,
    StreamlineCollection,
    Surface,
    TimeSeries,
    VolumeMesh,
    exchange,
)
from dtcc_core.model.geometry.transform import Transform

TO_WGS84 = Transformer.from_crs("EPSG:3006", "EPSG:4326", always_xy=True)
# A tilted quad on a SWEREF 99 TM site, so all three axes have extent.
VERTICES = np.array(
    [
        [319880.0, 6397880.0, 10.0],
        [319920.0, 6397880.0, 12.0],
        [319880.0, 6397930.0, 14.0],
        [319920.0, 6397930.0, 20.0],
    ]
)
FACES = np.array([[0, 1, 3], [0, 3, 2]])
BOUNDS = [319880.0, 6397880.0, 10.0, 319920.0, 6397930.0, 20.0]


def _context(dataset=datasets.terrain_surface_mesh):
    return dataset.create_context(dataset.validate({"bounds": (0.0, 0.0, 1.0, 1.0)}))


def _attach(model, dataset=datasets.terrain_surface_mesh):
    attach_dataset_context(model, _context(dataset))
    return model


def _mesh(vertices=VERTICES, faces=FACES, srs="EPSG:3006"):
    return _attach(Mesh(vertices=vertices, faces=faces, transform=Transform(srs=srs)))


def _export(model, path, **options):
    package = model.export(path, canonical=True, format="glb", **options)
    [derived] = [a for a in package.artifacts if a.role == "derived"]
    return package, derived


def _footprint(x, y, size=10.0):
    return np.array(
        [[x, y, 0.0], [x + size, y, 0.0], [x + size, y + size, 0.0], [x, y + size, 0.0]]
    )


def _building(id, x=319880.0, y=6397880.0, height=12.0, attributes=None):
    """A LOD1 block from z 3 on a 10 m square footprint, with its LOD0 footprint."""
    return building_from_footprint(
        _footprint(x, y), height, ground_height=3.0, id=id, attributes=attributes
    )


def _changed(change):
    """A collection of one building, changed by ``change(building)``."""
    building = _building("a")
    change(building)
    return _collection(building)


def _non_finite(building):
    building.get_geometry(GeometryType.LOD1).surfaces[1].vertices[0, 2] = np.inf


def _moved(building):
    building.transform.affine[0, 3] = 100.0


def _footprint_only(id, x=319900.0, y=6397900.0):
    building = Building(id=id)
    building.add_geometry(Surface(vertices=_footprint(x, y)), GeometryType.LOD0)
    return building


# Classes ground, building and water, and one the palette does not name.
CLASSES = np.array([2, 6, 9, 42], dtype=np.uint8)
INTENSITY = np.array([100, 2000, 30000, 65535], dtype=np.uint16)


def _cloud(points=VERTICES, srs="EPSG:3006", **arrays):
    return _attach(
        PointCloud(points=points, transform=Transform(srs=srs), **arrays),
        datasets.point_cloud,
    )


def _collection(*buildings, crs=None):
    collection = _attach(
        BuildingCollection(buildings=list(buildings)), datasets.buildings
    )
    if crs is not None:
        collection.dataset_context.metadata.crs = crs
    return collection


# Admission


@pytest.mark.parametrize(
    "make, message",
    [
        (
            lambda: _attach(
                VolumeMesh(vertices=VERTICES, cells=np.array([[0, 1, 2, 3]]))
            ),
            "not available for VolumeMesh",
        ),
        (lambda: _cloud(np.where(VERTICES == 20.0, np.nan, VERTICES)), "finite"),
        (
            lambda: _collection(_footprint_only("a"), _footprint_only("b")),
            "no building has LOD1, LOD2 or LOD3 MultiSurface geometry to mesh",
        ),
        # mesh() refuses the ring before the GLB's own finite-vertex check.
        (lambda: _changed(_non_finite), "finite"),
        # As for GeoJSON: a collection has no root transform, and a building's
        # own transform has no composition rule.
        (lambda: _changed(_moved), "non-identity transform"),
        (
            lambda: _city(_footprint_only("a"), terrain="raster"),
            "empty City as a canonical GLB: it has no terrain mesh, and no building",
        ),
        (lambda: _city(_building("a"), crs=[]), "source CRS"),
        (lambda: _city(terrain="non-finite"), "finite vertex"),
        (
            lambda: _mesh(np.where(VERTICES == 20.0, np.nan, VERTICES)),
            "finite vertex",
        ),
    ],
)
def test_glb_is_refused_before_writing(tmp_path, make, message):
    model = make()

    with pytest.raises(ValueError, match=message):
        model.export(tmp_path / "pkg", canonical=True, format="glb")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize(
    "srs, accepted",
    [
        ("EPSG:3006", True),
        # RD New with NAP height: compound, projected horizontally.
        ("EPSG:7415", True),
        ("EPSG:4326", False),
        # Geocentric.
        ("EPSG:4978", False),
        # US survey feet.
        ("EPSG:2263", False),
        # Metres horizontally, US survey feet vertically.
        ("EPSG:32633+6360", False),
    ],
)
def test_glb_requires_a_projected_crs_in_metres(tmp_path, srs, accepted):
    model = _mesh(srs=srs)

    if accepted:
        _, artifact = _export(model, tmp_path / "pkg")
        assert artifact.placement.crs == srs
        return
    message = f"requires a projected CRS in metres, not '{srs}'"
    with pytest.raises(ValueError, match=re.escape(message)):
        _export(model, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_is_refused_by_legacy_packages(tmp_path):
    with pytest.raises(ValueError, match="canonical=True"):
        _mesh().export(tmp_path / "pkg", format="glb")
    assert not any(tmp_path.iterdir())


# Manifest


def test_glb_manifest_entry_records_the_placement(tmp_path):
    # No srs of its own: the CRS comes from the dataset context.
    mesh = _mesh(srs="")
    assert mesh.dataset_context.metadata.crs == ["EPSG:3006"]

    package, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.path.endswith(".glb")
    assert (artifact.format, artifact.media_type, artifact.data_kind) == (
        "glb",
        "model/gltf-binary",
        "mesh",
    )
    assert artifact.derived_from == "artifacts/model.dtcc"
    assert artifact.crs is None and artifact.bounds is None
    assert artifact.rendering is None
    placement = artifact.placement
    assert type(placement) is MeshPlacement
    assert placement.crs == "EPSG:3006"
    assert placement.origin == [319900.0, 6397905.0, 15.0]
    assert placement.bounds == BOUNDS
    expected = TO_WGS84.transform_bounds(BOUNDS[0], BOUNDS[1], BOUNDS[3], BOUNDS[4])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)


def test_mesh_and_raster_placements_round_trip_as_their_own_type():
    mesh = DatasetArtifact(
        path="artifacts/a",
        role="derived",
        derived_from="artifacts/model.dtcc",
        format="glb",
        media_type="model/gltf-binary",
        data_kind="mesh",
        placement=MeshPlacement(
            crs="EPSG:3006",
            origin=[319900.0, 6397905.0, 15.0],
            bounds=BOUNDS,
            bounds_wgs84=[11.97, 57.68, 11.98, 57.69],
        ),
        rendering=MeshRendering(
            field="water_depth",
            unit=None,
            value_range=[0.0, 2.0],
            colormap="viridis",
            attribute="_WATER_DEPTH",
        ),
    )

    restored = DatasetArtifact.model_validate_json(mesh.model_dump_json())

    assert type(restored.placement) is MeshPlacement
    assert type(restored.rendering) is MeshRendering


@pytest.mark.parametrize(
    "change",
    [{"bounds": [1.0, 0.0, 0.0, 0.0, 1.0, 1.0]}, {"width": 1}],
)
def test_reader_rejects_a_malformed_mesh_placement(tmp_path, change):
    package, _ = _export(_mesh(), tmp_path / "pkg")
    manifest = json.loads(package.manifest_path.read_text())
    [derived] = [a for a in manifest["artifacts"] if a["role"] == "derived"]
    derived["placement"].update(change)
    package.manifest_path.write_text(json.dumps(manifest))

    with pytest.raises(ValueError):
        load_model_package(package.path)


# The GLB binary


def test_glb_binary_matches_the_placement(tmp_path):
    package, artifact = _export(_mesh(), tmp_path / "pkg.dtccpkg")
    with zipfile.ZipFile(package.path) as archive:
        data = archive.read(artifact.path)
    path = tmp_path / "model.glb"
    path.write_bytes(data)

    assert data[:4] == b"glTF"
    gltf = pygltflib.GLTF2.load(path)
    [root] = gltf.scenes[gltf.scene].nodes
    x, y, z = artifact.placement.origin
    assert gltf.nodes[root].translation == [x, z, -y]
    primitive = gltf.meshes[gltf.nodes[root].mesh].primitives[0]
    assert primitive.mode == pygltflib.TRIANGLES
    # Without fields: no colours and no material.
    attributes = {k for k, v in vars(primitive.attributes).items() if v is not None}
    assert attributes == {"POSITION"}
    assert primitive.material is None and gltf.materials == []
    assert len(gltf.accessors) == len(gltf.bufferViews) == 2
    position = gltf.accessors[primitive.attributes.POSITION]
    assert gltf.accessors[primitive.indices].componentType == pygltflib.UNSIGNED_INT
    assert position.componentType == pygltflib.FLOAT
    low = np.array(position.min) + gltf.nodes[root].translation
    high = np.array(position.max) + gltf.nodes[root].translation
    # y-up (x, z, -y) back to z-up; -y swaps the ends of the northing range.
    bounds = [low[0], -high[2], low[1], high[0], -low[2], high[1]]
    assert bounds == pytest.approx(artifact.placement.bounds, abs=1e-3)


# Field colouring

DEPTH = np.array([0.0, 1.0, 1.5, 2.0])


def _with_fields(*fields, mesh=None):
    mesh = _mesh() if mesh is None else mesh
    mesh.fields.extend(fields)
    return mesh


def _depth(values=DEPTH, unit="m"):
    return Field(
        name="water_depth", unit=unit, values=np.asarray(values), association="vertex"
    )


def _velocity(association="vertex", count=4):
    values = np.arange(3.0 * count).reshape(count, 3)
    return Field(
        name="velocity", unit="m/s", values=values, dim=3, association=association
    )


def _read_glb(package, artifact, mesh=0):
    """Return the parsed GLB, the primitive of ``mesh`` and its attributes as arrays."""
    gltf = pygltflib.GLTF2.load(package.path / artifact.path)
    blob = gltf.binary_blob()
    [primitive] = gltf.meshes[mesh].primitives
    types = {
        pygltflib.FLOAT: np.float32,
        pygltflib.UNSIGNED_BYTE: np.uint8,
        pygltflib.UNSIGNED_INT: np.uint32,
    }
    widths = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}

    def read(index):
        accessor = gltf.accessors[index]
        view = gltf.bufferViews[accessor.bufferView]
        width = widths[accessor.type]
        values = np.frombuffer(
            blob,
            types[accessor.componentType],
            accessor.count * width,
            view.byteOffset + accessor.byteOffset,
        )
        return values.reshape(accessor.count, width)

    names = {
        name: index
        for name, index in vars(primitive.attributes).items()
        if index is not None
    }
    arrays = {name: read(index) for name, index in names.items()}
    if primitive.indices is not None:
        arrays["indices"] = read(primitive.indices)
    return gltf, primitive, arrays


def _linear_colour(colormap, fraction):
    """Colormap colour at ``fraction`` as linear RGBA8, from sRGB per IEC 61966-2-1."""

    def linear(c):
        return c / 12.92 if c <= 0.04045 else math.pow((c + 0.055) / 1.055, 2.4)

    red, green, blue, _ = matplotlib.colormaps[colormap](float(fraction))
    return [round(linear(c) * 255) for c in (red, green, blue)] + [255]


def test_glb_vertex_field(tmp_path):
    package, artifact = _export(_with_fields(_depth()), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert set(arrays) == {"POSITION", "COLOR_0", "_WATER_DEPTH", "indices"}
    raw = gltf.accessors[primitive.attributes._WATER_DEPTH]
    assert (raw.type, raw.componentType) == ("SCALAR", pygltflib.FLOAT)
    assert np.array_equal(arrays["_WATER_DEPTH"][:, 0], DEPTH)
    assert len(arrays["POSITION"]) == len(VERTICES)
    colour = gltf.accessors[primitive.attributes.COLOR_0]
    assert (colour.type, colour.componentType, colour.normalized) == (
        "VEC4",
        pygltflib.UNSIGNED_BYTE,
        True,
    )
    # Finite values: opaque and not metallic.
    assert (arrays["COLOR_0"][:, 3] == 255).all()
    [material] = gltf.materials
    assert primitive.material == 0
    assert material.alphaMode == "OPAQUE"
    assert material.pbrMetallicRoughness.metallicFactor == 0
    assert material.pbrMetallicRoughness.roughnessFactor == 1
    assert gltf.extensionsUsed == [] and material.extensions == {}


def test_glb_face_field_is_unwelded(tmp_path):
    depth = Field(
        name="water_depth", unit="m", values=np.array([1.0, 3.0]), association="face"
    )
    package, artifact = _export(_with_fields(depth), tmp_path / "pkg")

    gltf, _, arrays = _read_glb(package, artifact)

    assert len(arrays["POSITION"]) == 3 * len(FACES)
    assert arrays["indices"].ravel().tolist() == list(range(3 * len(FACES)))
    assert arrays["_WATER_DEPTH"][:, 0].tolist() == [1.0] * 3 + [3.0] * 3
    low, high = _linear_colour("viridis", 0.0), _linear_colour("viridis", 1.0)
    assert arrays["COLOR_0"].tolist() == [low] * 3 + [high] * 3
    x, y, z = gltf.nodes[0].translation
    positions = arrays["POSITION"] + [x, y, z]
    # y-up (x, y, z) back to z-up (x, -z, y).
    z_up = np.column_stack([positions[:, 0], -positions[:, 2], positions[:, 1]])
    assert z_up == pytest.approx(VERTICES[FACES].reshape(-1, 3), abs=1e-3)
    assert artifact.placement.bounds == BOUNDS


# A quarter turn about z: local east becomes north.
QUARTER_TURN = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])


def _rotated_mesh():
    """A Mesh whose root transform turns local vertices onto VERTICES."""
    mesh = _mesh(vertices=VERTICES @ QUARTER_TURN)
    mesh.transform.affine[:3, :3] = QUARTER_TURN
    return mesh


def _model_frame(attribute):
    """Model (u, v, w) of a y-up node-frame vector: (x, -z, y)."""
    x, y, z = attribute.T
    return np.column_stack([x, -z, y])


def test_glb_vector_field(tmp_path):
    velocity = _velocity()
    mesh = _with_fields(velocity, mesh=_rotated_mesh())
    package, artifact = _export(mesh, tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert gltf.accessors[primitive.attributes._VELOCITY].type == "VEC3"
    a, b, c = velocity.values.T
    # Root transform first (local (a, b, c) becomes (-b, a, c) when turned),
    # then y-up as POSITION: (east, up, -north).
    assert np.array_equal(arrays["_VELOCITY"], np.column_stack([-b, c, -a]))
    model = np.column_stack([-b, a, c])
    assert np.array_equal(_model_frame(arrays["_VELOCITY"]), model)
    # The placement is of the vertices with the root transform applied.
    assert artifact.placement.bounds == BOUNDS
    assert artifact.placement.origin == [319900.0, 6397905.0, 15.0]
    magnitude = np.linalg.norm(velocity.values, axis=1)
    assert artifact.rendering.value_range == [magnitude.min(), magnitude.max()]
    assert artifact.rendering.unit == "m/s"
    assert arrays["COLOR_0"][0].tolist() == _linear_colour("viridis", 0.0)
    assert arrays["COLOR_0"][-1].tolist() == _linear_colour("viridis", 1.0)


def test_glb_vector_with_a_non_finite_component_is_invalid_as_a_whole(tmp_path):
    velocity = _velocity()
    velocity.values[1, 1] = np.nan
    mesh = _with_fields(velocity, mesh=_rotated_mesh())
    package, artifact = _export(mesh, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)

    assert arrays["_VELOCITY"][1].tolist() == [0.0, 0.0, 0.0]
    assert arrays["COLOR_0"][:, 3].tolist() == [255, 0, 255, 255]
    valid = np.delete(velocity.values, 1, axis=0)
    magnitude = np.linalg.norm(valid, axis=1)
    assert artifact.rendering.value_range == [magnitude.min(), magnitude.max()]


def test_glb_vector_component_is_taken_in_the_model_frame(tmp_path):
    velocity = _velocity()
    mesh = _with_fields(velocity, _depth(), mesh=_rotated_mesh())
    package, artifact = _export(mesh, tmp_path / "pkg", field="velocity:u")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert "_VELOCITY" not in arrays and "_WATER_DEPTH" not in arrays
    assert gltf.accessors[primitive.attributes._VELOCITY_U].type == "SCALAR"
    # East after the quarter turn is minus the local second component.
    assert np.array_equal(arrays["_VELOCITY_U"][:, 0], -velocity.values[:, 1])
    assert artifact.rendering.field == "velocity:u"
    assert artifact.rendering.attribute == "_VELOCITY_U"
    assert artifact.rendering.value_range == [-10.0, -1.0]


def test_glb_single_field_is_taken_by_its_full_name(tmp_path):
    depth = _depth()
    depth.name = "depth:max"

    _, artifact = _export(_with_fields(depth), tmp_path / "pkg")

    assert artifact.rendering.field == "depth:max"
    assert artifact.rendering.attribute == "_DEPTH_MAX"
    with pytest.raises(ValueError, match="no field named 'depth'"):
        _export(_with_fields(_depth(), mesh=_mesh()), tmp_path / "x", field="depth:max")
    # The attribute name is sanitized; the field keeps its own.
    depth.name = "water depth.max"
    _, artifact = _export(_with_fields(depth, mesh=_mesh()), tmp_path / "sanitized")
    assert artifact.rendering.field == "water depth.max"
    assert artifact.rendering.attribute == "_WATER_DEPTH_MAX"


def test_glb_vec2_field(tmp_path):
    values = np.array([[0.0, 0.0], [3.0, 4.0], [np.nan, 1.0], [6.0, 8.0]])
    flow = Field(name="flow", unit="m2/s", values=values, dim=2, association="vertex")
    package, artifact = _export(
        _with_fields(flow, mesh=_rotated_mesh()), tmp_path / "pkg"
    )

    gltf, primitive, arrays = _read_glb(package, artifact)

    accessor = gltf.accessors[primitive.attributes._FLOW]
    assert (accessor.type, accessor.componentType) == ("VEC2", pygltflib.FLOAT)
    a, b = np.where(np.isfinite(values).all(axis=1)[:, None], values, 0.0).T
    # Model frame (east, north): the quarter turn makes local (a, b) (-b, a).
    assert np.array_equal(arrays["_FLOW"], np.column_stack([-b, a]))
    assert artifact.rendering.value_range == [0.0, 10.0]
    assert artifact.rendering.attribute == "_FLOW"
    assert arrays["COLOR_0"][0].tolist() == _linear_colour("viridis", 0.0)
    assert arrays["COLOR_0"][1].tolist() == _linear_colour("viridis", 0.5)
    assert arrays["COLOR_0"][2].tolist() == [0, 0, 0, 0]
    assert arrays["COLOR_0"][3].tolist() == _linear_colour("viridis", 1.0)


def test_glb_vector_field_above_three_components_needs_a_component(tmp_path):
    flow = Field(name="flow", values=np.zeros((4, 4)), dim=4, association="vertex")

    with pytest.raises(ValueError, match="needs a component, for example 'flow:c0'"):
        _export(_with_fields(flow), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def _declare_glb_field(monkeypatch, default, product="mesh", formats=("glb",)):
    """Give the test Dataset one export entry with a ``field`` default."""
    entry = {
        "product": product,
        "options": {"field": {"formats": list(formats), "default": default}},
    }
    monkeypatch.setattr(datasets.terrain_surface_mesh, "export_capabilities", [entry])


def test_glb_default_field_from_export_entry(tmp_path, monkeypatch):
    _declare_glb_field(monkeypatch, "velocity:v")
    mesh = _with_fields(_depth(), _velocity())

    package, artifact = _export(mesh, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    assert artifact.rendering.field == "velocity:v"
    assert artifact.rendering.attribute == "_VELOCITY_V"
    assert set(arrays) == {"POSITION", "COLOR_0", "_VELOCITY_V", "indices"}


@pytest.mark.parametrize(
    "declare",
    [
        dict(default="velocity", product="raster"),
        dict(default="velocity", formats=("png",)),
    ],
)
def test_glb_default_field_ignored_when_not_a_field(tmp_path, monkeypatch, declare):
    _declare_glb_field(monkeypatch, **declare)

    with pytest.raises(
        ValueError,
        match=r"field is required for a Mesh with Fields \['water_depth', 'velocity'\]",
    ):
        _export(_with_fields(_depth(), _velocity()), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_several_fields_without_default_refused(tmp_path):
    mesh = _with_fields(_depth(), _velocity())
    mesh.dataset_context.identity.name = "no_such_dataset"

    with pytest.raises(ValueError, match=r"Fields \['water_depth', 'velocity'\]"):
        _export(mesh, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_glb_nan_is_transparent(tmp_path, bad):
    values = np.array([1.0, bad, 2.0, 3.0])
    package, artifact = _export(_with_fields(_depth(values)), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert arrays["_WATER_DEPTH"][:, 0].tolist() == [1.0, 0.0, 2.0, 3.0]
    assert arrays["COLOR_0"][:, 3].tolist() == [255, 0, 255, 255]
    assert arrays["COLOR_0"][1].tolist() == [0, 0, 0, 0]
    material = gltf.materials[primitive.material]
    assert material.alphaMode == "MASK"
    assert material.pbrMetallicRoughness.metallicFactor == 0
    # The range is taken from the finite values, not the 0.0 written for them.
    assert artifact.rendering.value_range == [1.0, 3.0]


# Vertex 3 of VERTICES is used by no face of this mesh.
ONE_FACE = np.array([[0, 1, 2]])


def test_glb_value_range_leaves_out_undrawn_vertices(tmp_path):
    mesh = _with_fields(_depth([1.0, 2.0, 3.0, 1000.0]), mesh=_mesh(faces=ONE_FACE))

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.rendering.value_range == [1.0, 3.0]
    # A Field finite only where nothing is drawn is refused.
    values = [np.nan, np.nan, np.nan, 42.0]
    mesh = _with_fields(_depth(values), mesh=_mesh(faces=ONE_FACE))
    with pytest.raises(ValueError, match="no finite values on drawn vertices"):
        _export(mesh, tmp_path / "undrawn")
    assert not (tmp_path / "undrawn").exists()


def test_glb_refuses_values_beyond_float32(tmp_path):
    values = np.array([0.0, 1e39, 1.0, 2.0])

    with pytest.raises(ValueError, match="beyond float32"):
        _export(_with_fields(_depth(values)), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_colour_range_ends(tmp_path):
    values = np.array([-1.0, 0.5, 1.5, 3.0])
    package, artifact = _export(
        _with_fields(_depth(values)),
        tmp_path / "pkg",
        field="water_depth",
        value_range=(0.5, 1.5),
        colormap="magma",
        unit="cm",
    )

    _, _, arrays = _read_glb(package, artifact)

    # Explicit options are recorded as given.
    assert artifact.rendering == MeshRendering(
        field="water_depth",
        unit="cm",
        value_range=[0.5, 1.5],
        colormap="magma",
        attribute="_WATER_DEPTH",
    )
    low, high = _linear_colour("magma", 0.0), _linear_colour("magma", 1.0)
    assert arrays["COLOR_0"].tolist() == [low, low, high, high]
    # Linear, not sRGB: magma's dark end is darker than its sRGB bytes.
    srgb = matplotlib.colormaps["magma"](1.0, bytes=True)
    assert high[:3] != list(srgb[:3])
    assert arrays["_WATER_DEPTH"][:, 0].tolist() == values.tolist()


def test_glb_constant_field_takes_the_low_colour(tmp_path):
    package, artifact = _export(_with_fields(_depth(np.full(4, 2.0))), tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)

    assert artifact.rendering.value_range == [2.0, 2.0]
    assert arrays["COLOR_0"].tolist() == [_linear_colour("viridis", 0.0)] * 4


def test_glb_rendering_keys(tmp_path):
    mesh = _with_fields(_depth(unit=""))
    rendering = {}
    for name in ("hint", "none"):
        package = mesh.export(tmp_path / name, canonical=True, format="glb", unit=None)
        manifest = json.loads(package.manifest_path.read_text())
        [derived] = [a for a in manifest["artifacts"] if a["role"] == "derived"]
        rendering[name] = derived["rendering"]
        mesh.dataset_context.presentation.view_hints = None

    # The unit falls back to the view hint; without one it is kept as null.
    assert rendering["hint"] == {
        "field": "water_depth",
        "unit": "m",
        "value_range": [0.0, 2.0],
        "colormap": "viridis",
        "attribute": "_WATER_DEPTH",
    }
    assert rendering["none"] == {**rendering["hint"], "unit": None}


def test_glb_options_without_field_raise(tmp_path):
    with pytest.raises(ValueError, match="^colormap applies"):
        _export(_mesh(), tmp_path / "pkg", colormap="magma")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize(
    "options, message",
    [
        ({"field": "pressure"}, "no field named 'pressure'"),
        ({"field": "velocity:x"}, "has no component 'x'"),
        (
            {"field": "water_depth", "colormap": "no-such-map"},
            "colormap must name a matplotlib colormap",
        ),
        (
            {"field": "water_depth", "value_range": (2.0, 1.0)},
            "value_range must be two finite ordered",
        ),
        ({"band": 0}, 'band applies to format="png", not "glb"'),
        ({"field": "water_depth", "unit": 3}, "unit"),
        # A GLB attribute is named after the Field.
        ({"field": ""}, "its name is empty"),
    ],
)
def test_glb_bad_options_raise_before_writing(tmp_path, options, message):
    mesh = _with_fields(_depth(), _velocity())

    with pytest.raises(ValueError, match=message):
        _export(mesh, tmp_path / "pkg", **options)
    assert not any(tmp_path.iterdir())


def test_glb_refuses_a_field_without_vertex_or_face_association(tmp_path):
    total = Field(name="total", values=np.array([1.0]), association="geometry")

    with pytest.raises(ValueError, match="a GLB takes a vertex or face Field"):
        _export(_with_fields(total), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_field_package_reloads_and_reexports(tmp_path):
    options = dict(field="velocity:w", colormap="magma", unit="km/h")
    mesh = _with_fields(_depth(), _velocity("face", count=len(FACES)))
    _, first = _export(mesh, tmp_path / "first", **options)

    restored = load_model_package(tmp_path / "first")
    _, second = _export(restored, tmp_path / "second", **options)

    assert [item.name for item in restored.fields] == ["water_depth", "velocity"]
    assert second.rendering == first.rendering
    assert second.rendering.attribute == "_VELOCITY_W"
    assert second.placement == first.placement
    assert second.sha256 == first.sha256


def test_glb_split_buffer_views_are_four_byte_aligned(tmp_path):
    values = np.array([0.0, np.nan, 1.0, 2.0, 3.0, 4.0])
    depth = Field(name="water_depth", values=values, association="vertex")
    # One terrain face and three building faces: odd counts per part, so an
    # element of 2 or 3 bytes would leave a view unaligned.
    mesh = _with_fields(depth, mesh=_split_mesh([-2, 0, 0, 3]))
    package, artifact = _export(mesh, tmp_path / "pkg")

    gltf = pygltflib.GLTF2.load(package.path / artifact.path)

    # Indices, POSITION, _WATER_DEPTH and COLOR_0 for each of the two parts.
    assert len(gltf.bufferViews) == 2 * 4
    for view in gltf.bufferViews:
        assert view.byteOffset % 4 == 0 and view.byteLength % 4 == 0


# Terrain and buildings

# The tilted quad as terrain and a wall standing on its east edge as a
# building, sharing the wall's bottom vertices 1 and 3. Terrain and building
# faces alternate, so neither part is a run of consecutive faces.
SPLIT_VERTICES = np.vstack(
    [VERTICES, [[319920.0, 6397880.0, 40.0], [319920.0, 6397930.0, 40.0]]]
)
SPLIT_FACES = np.array([[0, 1, 3], [1, 3, 5], [0, 3, 2], [1, 5, 4]])
SPLIT_MARKERS = np.array([-2, 0, -1, 3])
GROUND = SPLIT_MARKERS < 0
SPLIT_DEPTH = np.array([0.0, 1.0, 1.5, 2.0, 4.0, 5.0])


def _city_mesh(vertices, faces):
    """A Mesh from city_surface_mesh, whose negative markers mean ground."""
    return _attach(_mesh(vertices, faces), datasets.city_surface_mesh)


def _split_mesh(markers=SPLIT_MARKERS):
    mesh = _city_mesh(SPLIT_VERTICES, SPLIT_FACES)
    if markers is not None:
        mesh.markers = np.asarray(markers)
    return mesh


def _read_parts(package, artifact):
    """Return the parsed GLB, its root node and each child's primitive and arrays."""
    gltf = pygltflib.GLTF2.load(package.path / artifact.path)
    root = gltf.nodes[gltf.scenes[gltf.scene].nodes[0]]
    children = [gltf.nodes[index] for index in root.children]
    parts = {
        node.name: _read_glb(package, artifact, node.mesh)[1:] for node in children
    }
    return gltf, root, parts


def _source_vertices(root, arrays):
    """Index into SPLIT_VERTICES of each vertex of a part, found by position."""
    x, y, z = (arrays["POSITION"] + root.translation).T
    points = np.column_stack([x, -z, y])  # y-up back to z-up
    distance = np.linalg.norm(points[:, None] - SPLIT_VERTICES[None], axis=2)
    assert (distance.min(axis=1) < 1e-3).all()
    return distance.argmin(axis=1)


def test_glb_split_has_terrain_and_buildings_nodes(tmp_path):
    package, artifact = _export(_split_mesh(), tmp_path / "pkg")

    gltf, root, parts = _read_parts(package, artifact)

    assert gltf.scenes[gltf.scene].nodes == [0]
    x, y, z = artifact.placement.origin
    assert root.translation == [x, z, -y]
    assert root.mesh is None
    assert list(parts) == ["terrain", "buildings"]
    children = [gltf.nodes[index] for index in root.children]
    assert (
        sorted(node.mesh for node in children)
        == [0, 1]
        == list(range(len(gltf.meshes)))
    )
    assert all(node.translation is None and not node.children for node in children)
    # Geometry only: no colours, no material and no rendering.
    for primitive, arrays in parts.values():
        assert set(arrays) == {"POSITION", "indices"}
        assert primitive.material is None
    assert gltf.materials == [] and artifact.rendering is None
    # Each face is kept once, in its part.
    sources = {}
    for name, keep in (("terrain", GROUND), ("buildings", ~GROUND)):
        _, arrays = parts[name]
        source = sources[name] = _source_vertices(root, arrays)
        triangles = source[arrays["indices"].reshape(-1, 3)]
        assert triangles.tolist() == SPLIT_FACES[keep].tolist()
        # Every vertex of a part is used, and each source vertex is there once.
        assert np.unique(arrays["indices"]).tolist() == list(range(len(source)))
        assert len(set(source)) == len(source)
    count = sum(len(arrays["indices"]) for _, arrays in parts.values())
    assert count == SPLIT_FACES.size
    # The wall's bottom vertices are written in both parts.
    assert set(sources["terrain"]) & set(sources["buildings"]) == {1, 3}


def test_glb_split_parts_share_the_colours_and_material(tmp_path):
    values = SPLIT_DEPTH.copy()
    values[4] = np.nan  # on the wall top, in the buildings part only
    split_package, split = _export(
        _with_fields(_depth(values), mesh=_split_mesh()), tmp_path / "split"
    )
    whole_package, whole = _export(
        _with_fields(_depth(values), mesh=_split_mesh(None)), tmp_path / "whole"
    )

    _, _, whole_arrays = _read_glb(whole_package, whole)
    gltf, root, parts = _read_parts(split_package, split)

    assert list(parts) == ["terrain", "buildings"]
    [material] = gltf.materials
    assert material.alphaMode == "MASK"
    assert material.pbrMetallicRoughness.metallicFactor == 0
    assert material.pbrMetallicRoughness.roughnessFactor == 1
    written = np.where(np.isfinite(values), values, 0.0)
    seen = {}
    for primitive, arrays in parts.values():
        assert primitive.material == 0
        source = _source_vertices(root, arrays)
        assert arrays["COLOR_0"].tolist() == whole_arrays["COLOR_0"][source].tolist()
        # The vertex Field is sliced per part.
        assert arrays["_WATER_DEPTH"][:, 0].tolist() == written[source].tolist()
        for index, value in zip(source, arrays["_WATER_DEPTH"][:, 0], strict=True):
            seen.setdefault(int(index), []).append(float(value))
    shared = {index: values for index, values in seen.items() if len(values) > 1}
    assert shared == {1: [1.0, 1.0], 3: [2.0, 2.0]}
    # The terrain alone spans 0 to 2; the range is the whole mesh's.
    assert split.rendering.value_range == [0.0, 5.0]
    assert split.rendering == whole.rendering
    assert split.placement == whole.placement


@pytest.mark.parametrize(
    "make",
    [
        lambda: _split_mesh(None),
        lambda: _split_mesh([-2, -2, -1, -2]),
        # Markers are free labels; terrain_surface_mesh does not declare that a
        # negative one means ground.
        lambda: _attach(
            Mesh(
                vertices=SPLIT_VERTICES,
                faces=SPLIT_FACES,
                markers=np.array([-42, 42, -42, 42]),
                transform=Transform(srs="EPSG:3006"),
            )
        ),
    ],
    ids=["none", "all-ground", "undeclared"],
)
def test_glb_markers_keep_one_node(tmp_path, make):
    package, artifact = _export(make(), tmp_path / "pkg")
    _, plain = _export(_split_mesh(None), tmp_path / "plain")

    gltf, _, arrays = _read_glb(package, artifact)

    [node] = gltf.nodes
    assert node.mesh == 0 and not node.children
    assert arrays["indices"].reshape(-1, 3).tolist() == SPLIT_FACES.tolist()
    assert artifact.sha256 == plain.sha256


@pytest.mark.parametrize("markers", [None, ["a", "b"]], ids=["none", "strings"])
def test_glb_refuses_markers_that_are_not_numbers_as_canonical_export_does(
    tmp_path, markers
):
    mesh = _city_mesh(VERTICES, FACES)
    mesh.markers = markers

    with pytest.raises(ValueError, match="Mesh.markers must be a supported real"):
        _export(mesh, tmp_path / "pkg")
    assert not (tmp_path / "pkg").exists()


def test_glb_split_package_reloads_and_reexports_the_same_glb(tmp_path):
    first_package, first = _export(
        _split_mesh(SPLIT_MARKERS.copy()), tmp_path / "first"
    )

    restored = load_model_package(tmp_path / "first")
    second_package, second = _export(restored, tmp_path / "second")

    assert restored.dataset_context.identity.name == "city_surface_mesh"
    assert np.array_equal(restored.markers, SPLIT_MARKERS)
    for package, artifact in ((first_package, first), (second_package, second)):
        assert list(_read_parts(package, artifact)[2]) == ["terrain", "buildings"]
    assert second.placement == first.placement
    assert second.sha256 == first.sha256


def test_only_the_city_meshes_declare_ground_markers():
    declared = {
        name
        for name, dataset in datasets.registry.list_datasets().items()
        if dataset.glb_ground_markers
    }
    assert declared == {"city_surface_mesh", "city_flat_mesh"}


# Buildings

MIXED = {
    "name": "Vårdcentral Ängen",
    "storeys": 3,
    "area": 101.5,
    "listed": False,
    "note": None,
    "label": "",
    "tags": ["a", 1, None, []],
    "source": {"id": "s-1", "parts": [], "extra": {}},
    "id": "attribute-id",
}
HEIGHTS = {"c": 12.0, "a": 20.0, "b": 6.0}


def _buildings():
    """Three blocks of different heights, not in id order; ``a`` has MIXED."""
    return _collection(
        _building("c", 319880.0, 6397880.0, HEIGHTS["c"]),
        _building("a", 319930.0, 6397900.0, HEIGHTS["a"], MIXED),
        _building("b", 319905.0, 6397950.0, HEIGHTS["b"]),
    )


def _restored(root, arrays):
    """A part's POSITION with the root translation, back in the z-up model frame."""
    x, y, z = (arrays["POSITION"] + root.translation).T
    return np.column_stack([x, -z, y])


def test_glb_buildings_one_node_per_building(tmp_path):
    collection = _buildings()
    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, root, parts = _read_parts(package, artifact)

    assert gltf.scenes[gltf.scene].nodes == [0]
    assert root.mesh is None
    children = [gltf.nodes[index] for index in root.children]
    assert [node.name for node in children] == ["c", "a", "b"]
    assert [node.mesh for node in children] == [0, 1, 2]
    assert len(gltf.meshes) == 3
    assert all(node.translation is None and not node.children for node in children)
    for primitive, arrays in parts.values():
        assert set(arrays) == {"POSITION", "indices"}
        assert primitive.mode == pygltflib.TRIANGLES
        assert primitive.material is None
        indices = gltf.accessors[primitive.indices]
        assert indices.componentType == pygltflib.UNSIGNED_INT
        position = gltf.accessors[primitive.attributes.POSITION]
        assert position.componentType == pygltflib.FLOAT
    assert gltf.materials == []


def test_glb_buildings_extras_hold_the_id_and_attributes(tmp_path):
    collection = _buildings()
    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, root, _ = _read_parts(package, artifact)

    for index, building in zip(root.children, collection.buildings, strict=True):
        extras = gltf.nodes[index].extras
        assert extras == {**building.attributes, "id": building.id}
        assert list(extras) == sorted(extras)
    extras = gltf.nodes[root.children[1]].extras
    # The building id wins over an attribute "id".
    assert extras["id"] == "a"
    # Null and empty values are written, not dropped.
    for key in ("note", "label", "tags", "source"):
        assert extras[key] == MIXED[key]


def _series():
    return TimeSeries(
        "temp", times=["2026-01-01"], values=[[1.0]], association="geometry"
    )


def _surface_series(lod1):
    lod1.surfaces[0].time_series.append(_series())


def _collection_series(lod1):
    lod1.time_series.append(_series())


def _childless(tag):
    """A building changed by ``tag(its LOD1)``."""
    building = _building("a")
    tag(building.get_geometry(GeometryType.LOD1))
    return building


def _later_part(tag):
    """A building of two parts, the second changed by ``tag(its LOD1)``."""
    building = _footprint_only("a", x=319880.0, y=6397880.0)
    for x, change in ((319880.0, None), (319900.0, tag)):
        lod1 = _building("a", x=x).get_geometry(GeometryType.LOD1)
        if change is not None:
            change(lod1)
        part = BuildingPart()
        part.add_geometry(lod1, GeometryType.LOD1)
        building.add_child(part)
    return building


@pytest.mark.parametrize(
    "make, tag",
    [(_childless, _surface_series), (_later_part, _collection_series)],
)
def test_glb_buildings_are_written_without_their_time_series(tmp_path, make, tag):
    # Triangulation refuses a series it cannot transfer, and GLB writes none.
    expected, _, _, _ = glb_module._glb_building_parts([make(lambda lod1: None)])
    tagged = make(tag)

    mesh, _, _, _ = glb_module._glb_building_parts([tagged])

    assert np.array_equal(mesh.vertices, expected.vertices)
    assert np.array_equal(mesh.faces, expected.faces)
    _export(_collection(tagged), tmp_path / "pkg")
    # The series stay in the canonical model.
    [restored] = load_model_package(tmp_path / "pkg").buildings
    assert _series_of(restored) == _series_of(tagged) != []


def _series_of(building):
    """Where each time series on the LOD1 of ``building`` and its parts sits."""
    found = []
    for index, node in enumerate((building, *building.children.get(BuildingPart, []))):
        lod1 = node.get_geometry(GeometryType.LOD1)
        if lod1 is None:
            continue
        for where, owner in (("collection", lod1), *enumerate(lod1.surfaces)):
            found += [
                (index, where, item.name, np.asarray(item.values).tolist())
                for item in owner.time_series
            ]
    return found


@pytest.mark.parametrize(
    "make, empty, neighbour",
    [
        (_collection, (GeometryType.LOD2,), False),
        (
            lambda *buildings: _city(*buildings),
            (GeometryType.LOD3, GeometryType.LOD2),
            True,
        ),
    ],
    ids=["lod2-collection-alone", "lod3-and-lod2-city-with-neighbour"],
)
def test_glb_building_falls_back_past_an_empty_lod(tmp_path, make, empty, neighbour):
    # An empty LoD meshes to nothing, so the building is meshed from LOD1.
    building = _building("a")
    for lod in empty:
        building.add_geometry(MultiSurface(), lod)
    neighbours = [_building("b", x=319900.0)] if neighbour else []
    expected, _, _, _ = glb_module._glb_building_parts([_building("a")])

    package, _ = _export(make(building, *neighbours), tmp_path / "pkg")
    mesh, parts, _, _ = glb_module._glb_building_parts([building])

    assert [part[0] for part in parts] == ["a"]
    assert np.array_equal(mesh.vertices, expected.vertices)
    assert np.array_equal(mesh.faces, expected.faces)
    assert not any(UNMESHED in warning for warning in package.manifest.warnings)


def test_glb_buildings_without_surface_geometry_are_left_out(tmp_path):
    empty = Building(id="e")
    empty.add_geometry(MultiSurface(), GeometryType.LOD1)
    collection = _collection(
        _building("a"),
        _footprint_only("b"),
        _building("c", 319930.0),
        _footprint_only("d", 319950.0),
        # An empty LOD1 meshes to nothing.
        empty,
    )
    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, root, _ = _read_parts(package, artifact)

    assert [gltf.nodes[index].name for index in root.children] == ["a", "c"]
    warning = f"3 of 5{UNMESHED}"
    assert package.manifest.warnings == [warning]
    manifest = json.loads(package.manifest_path.read_text())
    assert manifest["warnings"] == [warning]
    # The left-out buildings lie outside the placement.
    assert artifact.placement.bounds == [
        319880.0,
        6397880.0,
        3.0,
        319940.0,
        6397890.0,
        15.0,
    ]
    restored = load_model_package(package.path)
    assert [building.id for building in restored.buildings] == [
        "a",
        "b",
        "c",
        "d",
        "e",
    ]


UNMESHED = " buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"


def test_glb_buildings_take_their_most_detailed_lod(tmp_path):
    heights = (12.0, 20.0, 30.0)
    building = _building("a", height=heights[0])
    for lod, height in zip(
        (GeometryType.LOD2, GeometryType.LOD3), heights[1:], strict=True
    ):
        block = _building("block", height=height).get_geometry(GeometryType.LOD1)
        building.add_geometry(block, lod)

    _, artifact = _export(_collection(building), tmp_path / "pkg")

    assert artifact.placement.bounds[5] == 3.0 + heights[-1]


# A front wall drawn in the wrong order: its sloped edge crosses its base, so
# the ring is a bowtie, as on 4 walls of DenHaag_01. Cleaning keeps the
# larger triangle.
BOWTIE = np.array(
    [
        [319880.0, 6397880.0, 3.0],
        [319890.0, 6397880.0, 20.0],
        [319890.0, 6397880.0, 3.5],
        [319880.0, 6397880.0, 3.5],
    ]
)
# Collinear: no plane, nothing to repair.
ZERO_AREA = np.array(
    [[319880.0, 6397880.0, 3.0], [319885.0, 6397880.0, 3.0], [319890.0, 6397880.0, 3.0]]
)


def _with_lod2(*walls):
    """Building "a" with a LOD2 of its LOD1 block's surfaces plus ``walls``."""
    building = _building("a")
    block = building.get_geometry(GeometryType.LOD1)
    surfaces = [*block.surfaces, *(Surface(vertices=wall) for wall in walls)]
    building.add_geometry(MultiSurface(surfaces=surfaces), GeometryType.LOD2)
    return building


@pytest.mark.parametrize(
    "make, wall, counts",
    [
        (_collection, BOWTIE, "1 repaired, 0 left out"),
        (lambda *buildings: _city(*buildings), ZERO_AREA, "0 repaired, 1 left out"),
    ],
    ids=["bowtie-collection", "zero-area-city"],
)
def test_glb_building_surfaces_that_cannot_be_meshed_are_named(
    tmp_path, make, wall, counts
):
    # One such surface used to fail the whole export.
    building = _with_lod2(wall)
    total = len(building.get_geometry(GeometryType.LOD2).surfaces)
    block, _, _, _ = glb_module._glb_building_parts([_with_lod2()])

    package, _ = _export(make(building, _building("b", x=319900.0)), tmp_path / "p")
    mesh, parts, _, notes = glb_module._glb_building_parts([building])

    note = (
        f"building a: 1 of {total} LOD2 surfaces could not be meshed as given "
        f"({counts})"
    )
    assert notes == [note]
    assert package.manifest.warnings == [note]
    assert [part[0] for part in parts] == ["a"]
    if wall is ZERO_AREA:
        # The surfaces that mesh are assembled as mesh() assembles them.
        assert np.array_equal(mesh.vertices, block.vertices)
        assert np.array_equal(mesh.faces, block.faces)
    else:
        assert len(mesh.faces) == len(block.faces) + 1
        assert mesh.vertices[:, 2].max() == 20.0


def test_glb_building_falls_back_past_a_lod_that_cannot_be_meshed(tmp_path):
    building = _building("a")
    zero = MultiSurface(surfaces=[Surface(vertices=ZERO_AREA)])
    building.add_geometry(zero, GeometryType.LOD2)
    expected, _, _, _ = glb_module._glb_building_parts([_building("a")])

    package, _ = _export(_collection(building), tmp_path / "pkg")
    mesh, _, _, _ = glb_module._glb_building_parts([building])

    assert np.array_equal(mesh.faces, expected.faces)
    assert package.manifest.warnings == [
        "building a: 1 of 1 LOD2 surfaces could not be meshed as given "
        "(0 repaired, 1 left out)"
    ]


def test_glb_unmeshable_surface_notes_are_not_carried_over(tmp_path):
    first_package, _ = _export(_collection(_with_lod2(BOWTIE)), tmp_path / "first")

    restored = load_model_package(tmp_path / "first")
    restored.buildings[0].add_geometry(
        _building("a").get_geometry(GeometryType.LOD1), GeometryType.LOD2
    )
    second_package, _ = _export(restored, tmp_path / "second")

    assert len(first_package.manifest.warnings) == 1
    assert second_package.manifest.warnings == []


def test_glb_unknown_mesher_still_raises(tmp_path, monkeypatch):
    # The repair path catches meshing errors, not a misconfigured backend.
    monkeypatch.setenv("DTCC_2D_MESHER", "bogus")

    with pytest.raises(ValueError, match="bogus"):
        _export(_collection(_with_lod2(BOWTIE)), tmp_path / "pkg")
    assert not (tmp_path / "pkg").exists()


def _declared_3008(cleared=None):
    """Building "a" with EPSG:3008 declared on its footprint and on each LOD1
    surface, as building_from_footprint puts it, but not on the LOD1
    MultiSurface; ``cleared="surfaces"`` clears it on the LOD1 surfaces."""
    footprint = Surface(
        vertices=_footprint(319880.0, 6397880.0), transform=Transform(srs="EPSG:3008")
    )
    building = building_from_footprint(footprint, 12.0, id="a")
    if cleared == "surfaces":
        for surface in building.get_geometry(GeometryType.LOD1).surfaces:
            surface.transform.srs = ""
    return building


@pytest.mark.parametrize(
    "cleared", [None, "surfaces"], ids=["declared", "footprint-only"]
)
def test_glb_buildings_take_the_crs_their_geojson_resolves(tmp_path, cleared):
    collection = _collection(_declared_3008(cleared), crs=["EPSG:3006"])

    _, artifact = _export(collection, tmp_path / "pkg")

    native = collection.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"
    ring = collection.to_geojson(crs="EPSG:4326")["features"][0]["geometry"]
    lon = [position[0] for position in ring["coordinates"][0]]
    west, _, east, _ = artifact.placement.bounds_wgs84
    assert [west, east] == pytest.approx([min(lon), max(lon)], abs=1e-6)


def test_glb_buildings_mesh_semantic_surfaces_without_their_regions(tmp_path):
    plain = _collection(_building("a"), _building("b", 319930.0))
    semantic = _collection(_building("a"), _building("b", 319930.0))
    roof = SemanticRegion("urn:test:roof", indices=np.array([1]))
    semantic.buildings[1].get_geometry(GeometryType.LOD1).regions = [roof]

    _, first = _export(plain, tmp_path / "plain")
    _, second = _export(semantic, tmp_path / "semantic")

    assert second.sha256 == first.sha256


def _footprint_3008(id="l0"):
    building = _footprint_only(id)
    building.get_geometry(GeometryType.LOD0).transform.srs = "EPSG:3008"
    return building


def test_glb_buildings_refuse_a_footprint_crs_conflict_as_geojson_does(tmp_path):
    collection = _collection(_declared_3008(), _footprint_3008())
    collection.buildings[0].get_geometry(GeometryType.LOD0).transform.srs = "EPSG:3006"
    for surface in collection.buildings[0].get_geometry(GeometryType.LOD1).surfaces:
        surface.transform.srs = "EPSG:3006"

    with pytest.raises(ValueError, match="Conflicting CRS declarations"):
        collection.to_geojson()
    with pytest.raises(ValueError, match="Conflicting CRS declarations"):
        _export(collection, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


# City

# A tilted square under the three blocks of _buildings, wider than them in x
# and y and lower in z, with markers of both signs.
CITY_TERRAIN = np.array(
    [
        [319870.0, 6397870.0, 1.0],
        [319950.0, 6397870.0, 2.0],
        [319870.0, 6397970.0, 1.5],
        [319950.0, 6397970.0, 2.0],
    ]
)
CITY_BOUNDS = [319870.0, 6397870.0, 1.0, 319950.0, 6397970.0, 23.0]


def _city(*buildings, terrain="mesh", crs=None):
    """A City of ``buildings`` with a terrain: "mesh" (CITY_TERRAIN),
    "non-finite" (that mesh with an infinite vertex), "raster" (a raster
    only) or None."""
    city = City()
    if terrain == "raster":
        city.add_terrain(Raster(data=np.zeros((2, 2), dtype=np.float32)))
    elif terrain is not None:
        vertices = CITY_TERRAIN.copy()
        if terrain == "non-finite":
            vertices[3, 2] = np.inf
        city.add_terrain(
            Mesh(vertices=vertices, faces=FACES, markers=np.array([-2, 3]))
        )
    city.add_buildings(list(buildings))
    _attach(city, datasets.city)
    if crs is not None:
        city.dataset_context.metadata.crs = crs
    return city


def _full_city():
    return _city(*_buildings().buildings)


def _read_tree(package, artifact):
    """Return the parsed GLB and its root node."""
    gltf = pygltflib.GLTF2.load(package.path / artifact.path)
    return gltf, gltf.nodes[gltf.scenes[gltf.scene].nodes[0]]


def _children(gltf, node):
    return [gltf.nodes[index] for index in node.children]


def test_glb_city_has_terrain_then_buildings_nodes(tmp_path):
    city = _full_city()
    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)

    assert gltf.scenes[gltf.scene].nodes == [0]
    x, y, z = artifact.placement.origin
    assert root.translation == [x, z, -y]
    assert root.mesh is None
    terrain, group = _children(gltf, root)
    assert (terrain.name, group.name) == ("terrain", "buildings")
    # One terrain node whatever its markers, written first, without extras.
    assert terrain.mesh == 0 and not terrain.children and terrain.extras == {}
    assert group.mesh is None and group.extras == {}
    buildings = _children(gltf, group)
    assert [node.name for node in buildings] == ["c", "a", "b"]
    assert [node.mesh for node in buildings] == [1, 2, 3]
    assert len(gltf.meshes) == 4
    for node, building in zip(buildings, city.buildings, strict=True):
        assert node.extras == {**building.attributes, "id": building.id}
        assert node.translation is None and not node.children
    for node in (terrain, group, *buildings):
        assert node.translation is None
    # Geometry only: no colours and no material.
    for index in range(len(gltf.meshes)):
        _, primitive, arrays = _read_glb(package, artifact, index)
        assert set(arrays) == {"POSITION", "indices"}
        assert primitive.material is None
    assert gltf.materials == []
    assert (artifact.format, artifact.data_kind, artifact.rendering) == (
        "glb",
        "mesh",
        None,
    )
    assert artifact.placement.crs == "EPSG:3006"
    assert package.manifest.warnings == []
    # The terrain and each building keep their triangles.
    _, _, arrays = _read_glb(package, artifact, terrain.mesh)
    triangles = _restored(root, arrays)[arrays["indices"].reshape(-1, 3)]
    assert triangles == pytest.approx(CITY_TERRAIN[FACES], abs=1e-3)
    for node, building in zip(buildings, city.buildings, strict=True):
        _, _, arrays = _read_glb(package, artifact, node.mesh)
        source = building.flatten_geometry(GeometryType.LOD1).mesh(
            weld=True, snap=0.005
        )
        triangles = _restored(root, arrays)[arrays["indices"].reshape(-1, 3)]
        assert triangles == pytest.approx(source.vertices[source.faces], abs=1e-3)


@pytest.mark.parametrize(
    "make, names, buildings, warnings",
    [
        (
            lambda: _city(_footprint_only("a"), _footprint_only("b", 319920.0)),
            ["terrain"],
            None,
            [f"2 of 2{UNMESHED}"],
        ),
        (
            lambda: _city(*_buildings().buildings, terrain=None),
            ["buildings"],
            ["c", "a", "b"],
            [],
        ),
    ],
    ids=["no-writable-building", "no-terrain"],
)
def test_glb_city_writes_what_it_has(tmp_path, make, names, buildings, warnings):
    city = make()
    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)

    assert [node.name for node in _children(gltf, root)] == names
    if buildings is not None:
        [group] = _children(gltf, root)
        assert [node.name for node in _children(gltf, group)] == buildings
    assert package.manifest.warnings == warnings
    restored = load_model_package(package.path)
    assert [b.id for b in restored.buildings] == [b.id for b in city.buildings]


def test_glb_city_takes_the_crs_declared_on_its_terrain(tmp_path):
    city = _city(crs=["EPSG:3006"])
    city.terrain.mesh.transform.srs = "EPSG:3008"

    _, artifact = _export(city, tmp_path / "pkg")

    assert artifact.placement.crs == "EPSG:3008"


def _terrain_3006(city):
    city.terrain.mesh.transform.srs = "EPSG:3006"


def _root_3006(city):
    city.transform.srs = "EPSG:3006"


@pytest.mark.parametrize(
    "declare, geojson_raises",
    [(_terrain_3006, False), (_root_3006, True)],
    ids=["terrain-mesh", "city"],
)
def test_glb_city_refuses_a_crs_conflict(tmp_path, declare, geojson_raises):
    city = _city(_declared_3008())
    declare(city)

    if geojson_raises:
        with pytest.raises(ValueError, match="Conflicting CRS declarations"):
            city.to_geojson()
    else:
        city.to_geojson()
    with pytest.raises(ValueError, match="Conflicting CRS declarations"):
        _export(city, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_city_is_placed_with_its_root_transform_applied(tmp_path):
    city = _full_city()
    city.transform.affine[:3, 3] = [100.0, 50.0, 5.0]

    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)
    offset = [100.0, 50.0, 5.0] * 2
    assert artifact.placement.bounds == pytest.approx(
        np.add(CITY_BOUNDS, offset).tolist()
    )
    # Each building sits on its GeoJSON footprint, which takes the same frame.
    features = city.to_geojson(crs="EPSG:4326")["features"]
    [group] = _children(gltf, root)[1:]
    for feature, node in zip(features, _children(gltf, group), strict=True):
        _, _, arrays = _read_glb(package, artifact, node.mesh)
        corners = np.unique(_restored(root, arrays)[:, :2].round(3), axis=0)
        lon, lat = TO_WGS84.transform(*corners.T)
        ring = feature["geometry"]["coordinates"][0]
        expected = sorted({tuple(position[:2]) for position in ring})
        assert np.array(sorted(zip(lon, lat, strict=True))) == pytest.approx(
            np.array(expected), abs=1e-9
        )


@pytest.mark.parametrize("make", [_city, _collection], ids=["city", "buildings"])
def test_glb_city_package_reloads_and_reexports(tmp_path, make):
    model = make(_building("a", attributes=MIXED), _footprint_only("b"))
    first_package, first = _export(model, tmp_path / "first")

    restored = load_model_package(tmp_path / "first")
    second_package, second = _export(restored, tmp_path / "second")

    assert type(restored) is type(model)
    assert [building.id for building in restored.buildings] == ["a", "b"]
    assert second.placement == first.placement
    assert second.sha256 == first.sha256
    # The restored context carries the warning; it is not repeated.
    assert first_package.manifest.warnings == [f"1 of 2{UNMESHED}"]
    assert second_package.manifest.warnings == first_package.manifest.warnings


def test_glb_city_and_buildings_have_no_field_colouring(tmp_path):
    city = _full_city()
    city.terrain.mesh.fields.append(
        Field(name="depth", values=np.arange(4.0), association="vertex")
    )

    package, artifact = _export(city, tmp_path / "pkg")

    assert artifact.rendering is None
    with pytest.raises(ValueError, match="a GLB of a City has no Field colouring"):
        _export(city, tmp_path / "coloured", field="depth")


def test_glb_city_takes_the_first_terrain_with_a_mesh(tmp_path):
    city = _city(*_buildings().buildings, terrain="raster")
    city.add_terrain(Mesh(vertices=CITY_TERRAIN, faces=FACES))

    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)
    terrain, _ = _children(gltf, root)
    assert terrain.name == "terrain"
    _, _, arrays = _read_glb(package, artifact, terrain.mesh)
    triangles = _restored(root, arrays)[arrays["indices"].reshape(-1, 3)]
    assert triangles == pytest.approx(CITY_TERRAIN[FACES], abs=1e-3)
    assert artifact.placement.bounds == CITY_BOUNDS


# Root transforms about a point of the site, so the result stays on it; the
# reflection maps x to 639800 - x.
CENTRE = np.array([319900.0, 6397900.0, 10.0])
LINEAR = {
    "identity": np.eye(3),
    "rotation": QUARTER_TURN,
    "reflection": np.diag([-1.0, 1.0, 1.0]),
}


def _about_centre(linear):
    affine = np.eye(4)
    affine[:3, :3] = linear
    affine[:3, 3] = CENTRE - linear @ CENTRE
    return affine


def _normals(arrays):
    """The unit geometric normal of each triangle, in the file's y-up frame."""
    corners = arrays["POSITION"].astype(np.float64)[arrays["indices"].reshape(-1, 3)]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    return normals / np.linalg.norm(normals, axis=1, keepdims=True)


def test_glb_split_terrain_faces_up_with_its_face_field(tmp_path):
    values = np.array([1.0, 2.0, 3.0, 4.0])
    depth = Field(name="water_depth", unit="m", values=values, association="face")
    mesh = _with_fields(depth, mesh=_split_mesh())
    affine = _about_centre(LINEAR["reflection"])
    mesh.transform.affine = affine

    package, artifact = _export(mesh, tmp_path / "pkg")

    _, root, parts = _read_parts(package, artifact)
    moved = SPLIT_VERTICES @ affine[:3, :3].T + affine[:3, 3]
    for name, keep in (("terrain", GROUND), ("buildings", ~GROUND)):
        _, arrays = parts[name]
        triangles = arrays["indices"].reshape(-1, 3)
        points = _restored(root, arrays)
        distance = np.linalg.norm(points[:, None] - moved[None], axis=2)
        source = distance.argmin(axis=1)
        assert (distance.min(axis=1) < 1e-3).all()
        # Each face keeps its vertices and its value, in its row.
        assert (
            np.sort(source[triangles]).tolist() == np.sort(SPLIT_FACES[keep]).tolist()
        )
        per_corner = arrays["_WATER_DEPTH"][:, 0][triangles]
        assert per_corner.tolist() == np.repeat(values[keep, None], 3, 1).tolist()
        if name == "terrain":
            assert (_normals(arrays)[:, 1] > 0.0).all()


@pytest.mark.parametrize("linear", ["identity", "reflection"])
def test_glb_city_terrain_and_roofs_face_up_under_the_root_transform(tmp_path, linear):
    city = _full_city()
    # Building "a" is meshed from a LOD2 block, the others from LOD1.
    [a] = [building for building in city.buildings if building.id == "a"]
    block = _building("block", height=20.0).get_geometry(GeometryType.LOD1)
    a.add_geometry(block, GeometryType.LOD2)
    city.transform.affine = _about_centre(LINEAR[linear])

    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)
    terrain, group = _children(gltf, root)
    _, _, arrays = _read_glb(package, artifact, terrain.mesh)
    assert (_normals(arrays)[:, 1] > 0.0).all()
    for node in _children(gltf, group):
        _, _, arrays = _read_glb(package, artifact, node.mesh)
        corners = arrays["POSITION"][arrays["indices"].reshape(-1, 3)]
        top = corners[:, :, 1].max()
        roof = (corners[:, :, 1] == top).all(axis=1)
        assert roof.any()
        assert _normals(arrays)[roof] == pytest.approx(
            np.tile([0.0, 1.0, 0.0], (roof.sum(), 1))
        )


@pytest.mark.parametrize(
    "linear, stored",
    [("reflection", False), ("reflection", True), ("rotation", True)],
    ids=["reflection", "reflection-stored-normals", "rotation-stored-normals"],
)
def test_glb_city_open_shells_face_out_under_the_root_transform(
    tmp_path, linear, stored
):
    # Without a floor the shell is open, so its facing comes from its rings
    # alone; stored normals would be in the frame before the transform.
    building = _building("a")
    lod1 = building.get_geometry(GeometryType.LOD1)
    lod1.surfaces = [s for s in lod1.surfaces if s.vertices[:, 2].max() > 3.0]
    for surface in lod1.surfaces if stored else []:
        surface.calculate_normal()
    city = _city(building)
    city.transform.affine = _about_centre(LINEAR[linear])

    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)
    _, group = _children(gltf, root)
    [node] = _children(gltf, group)
    _, _, arrays = _read_glb(package, artifact, node.mesh)
    corners = arrays["POSITION"][arrays["indices"].reshape(-1, 3)]
    roof = (corners[:, :, 1] == corners[:, :, 1].max()).all(axis=1)
    assert roof.any()
    assert (_normals(arrays)[roof, 1] > 0.0).all()
    # The walls face away from the building's centre.
    centre = corners.reshape(-1, 3).mean(axis=0)
    walls = np.abs(_normals(arrays)[:, 1]) < 1e-6
    outward = corners[walls].mean(axis=1) - centre
    assert (np.einsum("ij,ij->i", _normals(arrays)[walls], outward) > 0.0).all()


# A one-metre triangle, tilted so all three axes have extent, and a vertex
# 1e10 m away that nothing draws.
TRIANGLE = np.array(
    [
        [319900.0, 6397900.0, 10.0],
        [319901.0, 6397900.0, 10.0],
        [319900.0, 6397901.0, 11.0],
    ]
)
FAR = np.array([[1e10, 1e10, 0.0]])


def _far_mesh():
    return _mesh(np.vstack([TRIANGLE, FAR]), np.array([[0, 1, 2]])), TRIANGLE


def _far_lines():
    # The far line's only segment touches a NaN value, so it is left out.
    lines = _streamlines(
        _line(TRIANGLE[:2], speed=[1.0, 2.0]),
        _line(np.vstack([FAR, FAR + 1.0]), speed=[np.nan, 3.0]),
    )
    return lines, TRIANGLE[:2]


# Every face-based model takes the same drawn-vertex path as the plain mesh.
@pytest.mark.parametrize("make", [_far_mesh, _far_lines], ids=["plain-mesh", "lines"])
def test_glb_origin_is_the_centre_of_the_drawn_vertices(tmp_path, make):
    model, drawn = make()
    package, artifact = _export(model, tmp_path / "pkg")

    bounds = artifact.placement.bounds
    assert bounds == [*drawn.min(axis=0), *drawn.max(axis=0)]
    assert artifact.placement.origin == [
        (low + high) / 2 for low, high in zip(bounds[:3], bounds[3:], strict=True)
    ]
    gltf, root = _read_tree(package, artifact)
    restored = []
    for index in range(len(gltf.meshes)):
        _, _, arrays = _read_glb(package, artifact, index)
        restored.append(_restored(root, arrays)[np.unique(arrays["indices"])])
    restored = np.vstack(restored)
    # float32 keeps 24 bits: a position within half the drawn extent of the
    # origin is off by at most 2^-24 of that half; 2^-23 leaves room for the
    # float64 sum with the root translation.
    tolerance = (drawn.max(axis=0) - drawn.min(axis=0)).max() / 2 * 2.0**-23
    distance = np.abs(restored[:, None] - drawn[None]).max(axis=2)
    assert distance.min(axis=1).max() <= tolerance
    assert distance.min(axis=0).max() <= tolerance


# Point clouds


def test_glb_point_cloud_is_one_points_primitive(tmp_path):
    package, artifact = _export(_cloud(), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert gltf.scenes[gltf.scene].nodes == [0]
    [root] = gltf.nodes
    assert root.mesh == 0 and not root.children
    assert primitive.mode == pygltflib.POINTS
    assert primitive.indices is None and primitive.material is None
    assert not gltf.materials
    assert set(arrays) == {"POSITION"}
    assert gltf.accessors[primitive.attributes.POSITION].count == len(VERTICES)
    assert _restored(root, arrays) == pytest.approx(VERTICES, abs=1e-3)


def test_glb_point_cloud_writes_classification_and_intensity(tmp_path):
    cloud = _cloud(
        classification=CLASSES,
        intensity=INTENSITY,
        return_number=np.array([1, 1, 2, 1]),
        num_returns=np.array([1, 2, 2, 1]),
    )
    package, artifact = _export(cloud, tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert set(arrays) == {"POSITION", "_CLASSIFICATION", "_INTENSITY", "COLOR_0"}
    for name, source in (("_CLASSIFICATION", CLASSES), ("_INTENSITY", INTENSITY)):
        accessor = gltf.accessors[getattr(primitive.attributes, name)]
        assert (accessor.componentType, accessor.type) == (pygltflib.FLOAT, "SCALAR")
        assert arrays[name][:, 0].tolist() == source.tolist()
    assert gltf.accessors[primitive.attributes.COLOR_0].normalized is True
    assert not gltf.materials
    assert artifact.rendering is None


def _linear_hex(colour):
    """An sRGB hex colour as linear RGBA8, per IEC 61966-2-1."""

    def linear(c):
        return c / 12.92 if c <= 0.04045 else math.pow((c + 0.055) / 1.055, 2.4)

    srgb = [int(colour[i : i + 2], 16) / 255 for i in (1, 3, 5)]
    return [round(linear(c) * 255) for c in srgb] + [255]


def test_glb_point_cloud_colours_its_classes(tmp_path):
    points = np.vstack([VERTICES, VERTICES[:2] + 1.0])
    classes = np.append(CLASSES, [10, 17]).astype(np.uint8)
    package, artifact = _export(
        _cloud(points, classification=classes), tmp_path / "pkg"
    )

    _, _, arrays = _read_glb(package, artifact)

    ground, building, water, other, rail, bridge = arrays["COLOR_0"].tolist()
    assert ground == _linear_hex("#a0522d")
    assert building == _linear_hex("#e6cc79")
    assert water == _linear_hex("#1e88e5")
    assert other == _linear_hex("#00bcd4")
    assert rail == _linear_hex("#212121")
    assert bridge == _linear_hex("#3949ab")


def test_glb_point_cloud_placement(tmp_path):
    cloud = _cloud(
        VERTICES - [319000.0, 6397000.0, 0.0],
        srs="epsg:3006",
        classification=CLASSES,
    )
    cloud.transform.affine[:3, 3] = [319000.0, 6397000.0, 0.0]
    package, artifact = _export(cloud, tmp_path / "pkg")

    assert (artifact.format, artifact.media_type, artifact.data_kind) == (
        "glb",
        "model/gltf-binary",
        "mesh",
    )
    assert artifact.crs is None and artifact.bounds is None
    assert artifact.rendering is None
    placement = artifact.placement
    assert type(placement) is MeshPlacement
    assert placement.crs == "EPSG:3006"
    # The placement and the points are with the root transform applied.
    assert placement.origin == [319900.0, 6397905.0, 15.0]
    assert placement.bounds == BOUNDS
    expected = TO_WGS84.transform_bounds(BOUNDS[0], BOUNDS[1], BOUNDS[3], BOUNDS[4])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)
    gltf, _, arrays = _read_glb(package, artifact)
    root = gltf.nodes[0]
    x, y, z = placement.origin
    assert root.translation == [x, z, -y]
    assert _restored(root, arrays) == pytest.approx(VERTICES, abs=1e-3)


# Point clouds over the cap

SAMPLED = " points left out of the GLB to meet its point cap"
# The linear colours of CLASSES, in order.
CLASS_COLOURS = [_linear_hex(c) for c in ("#a0522d", "#e6cc79", "#1e88e5", "#00bcd4")]


def _cap(monkeypatch, cap):
    """Set the GLB point cap to ``cap``, with no DTCC_GLB_POINT_CAP to override it."""
    monkeypatch.delenv("DTCC_GLB_POINT_CAP", raising=False)
    monkeypatch.setattr(glb_module, "_GLB_POINT_CAP", cap)


def _rows(n):
    """``n`` points on the site, told apart by x, with CLASSES in turn and
    intensities 0, 100, 200 and so on."""
    index = np.arange(n)
    points = VERTICES[0] + np.column_stack([index, index % 5, index % 7])
    return points, np.resize(CLASSES, n), (100 * index).astype(np.uint16)


def _drawn(n, cap):
    """The rows a GLB keeps of ``n`` points at ``cap``: one per stratum, seed 0."""
    rng = np.random.default_rng(0)
    edges = np.arange(cap + 1) * n // cap
    return rng.integers(edges[:-1], edges[1:])


def test_glb_point_cloud_over_the_cap_is_sampled(tmp_path, monkeypatch):
    _cap(monkeypatch, 4)
    points, classes, intensity = _rows(32)
    cloud = _cloud(points, classification=classes, intensity=intensity)

    package, artifact = _export(cloud, tmp_path / "pkg")

    rows = _drawn(32, 4)
    assert rows.tolist() != [0, 1, 2, 3]
    gltf, primitive, arrays = _read_glb(package, artifact)
    assert primitive.mode == pygltflib.POINTS
    assert _restored(gltf.nodes[0], arrays) == pytest.approx(points[rows], abs=1e-3)
    assert arrays["_CLASSIFICATION"][:, 0].tolist() == classes[rows].tolist()
    assert arrays["_INTENSITY"][:, 0].tolist() == intensity[rows].tolist()
    assert arrays["COLOR_0"].tolist() == [CLASS_COLOURS[row % 4] for row in rows]
    assert package.manifest.warnings == [f"28 of 32{SAMPLED}"]


def test_glb_point_sample_without_classification_has_no_colours(tmp_path, monkeypatch):
    _cap(monkeypatch, 4)
    points, _, intensity = _rows(32)

    package, artifact = _export(_cloud(points, intensity=intensity), tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    assert set(arrays) == {"POSITION", "_INTENSITY"}
    assert arrays["_INTENSITY"][:, 0].tolist() == intensity[_drawn(32, 4)].tolist()


def test_glb_point_sample_is_placed_with_its_root_transform_applied(
    tmp_path, monkeypatch
):
    _cap(monkeypatch, 4)
    points, classes, _ = _rows(32)
    cloud = _cloud(points, classification=classes)
    cloud.transform.affine[:] = _about_centre(QUARTER_TURN)

    package, artifact = _export(cloud, tmp_path / "pkg")

    drawn = points[_drawn(32, 4)] @ QUARTER_TURN.T + (CENTRE - QUARTER_TURN @ CENTRE)
    low, high = drawn.min(axis=0), drawn.max(axis=0)
    placement = artifact.placement
    assert placement.bounds == pytest.approx([*low, *high], abs=1e-6)
    assert placement.origin == pytest.approx((low + high) / 2, abs=1e-6)
    expected = TO_WGS84.transform_bounds(low[0], low[1], high[0], high[1])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)
    gltf, _, arrays = _read_glb(package, artifact)
    root = gltf.nodes[0]
    x, y, z = placement.origin
    assert root.translation == [x, z, -y]
    assert _restored(root, arrays) == pytest.approx(drawn, abs=1e-3)


def test_glb_point_sample_is_placed_by_the_rows_drawn(tmp_path, monkeypatch):
    _cap(monkeypatch, 4)
    # An octahedron: each point is alone at one end of one axis, so any
    # sample of four leaves out an end.
    points = CENTRE + 10.0 * np.vstack([np.eye(3), -np.eye(3)])

    _, artifact = _export(_cloud(points), tmp_path / "pkg")

    drawn = points[_drawn(6, 4)]
    bounds = [*drawn.min(axis=0).tolist(), *drawn.max(axis=0).tolist()]
    assert bounds != [*points.min(axis=0).tolist(), *points.max(axis=0).tolist()]
    assert artifact.placement.bounds == bounds


def test_glb_point_sample_leaves_the_model_whole(tmp_path, monkeypatch):
    _cap(monkeypatch, 4)
    points, classes, intensity = _rows(32)
    ones = np.ones(32, dtype=np.uint8)
    cloud = _cloud(
        points,
        classification=classes,
        intensity=intensity,
        return_number=ones,
        num_returns=ones,
    )
    cloud.transform.affine[:3, 3] = [1.0, 2.0, 3.0]
    cloud.fields.append(
        Field(name="height", unit="m", values=points[:, 2], association="vertex")
    )
    cloud.time_series.append(
        TimeSeries(
            "temp",
            times=["2026-01-01", "2026-01-02"],
            values=np.arange(64.0).reshape(2, 32),
            association="vertex",
        )
    )
    canonical = exchange.dumps(cloud)
    context = cloud.dataset_context.model_dump()

    _export(cloud, tmp_path / "pkg")

    assert exchange.dumps(cloud) == canonical
    assert cloud.dataset_context.model_dump() == context
    assert exchange.dumps(load_model_package(tmp_path / "pkg")) == canonical


def test_glb_point_sample_count_follows_the_cap(tmp_path, monkeypatch):
    _cap(monkeypatch, 4)
    points, classes, _ = _rows(6)
    first_package, first = _export(
        _cloud(points, classification=classes), tmp_path / "first"
    )
    restored = load_model_package(tmp_path / "first")

    same_package, same = _export(restored, tmp_path / "same")
    _cap(monkeypatch, 5)
    five_package, _ = _export(restored, tmp_path / "five")
    _cap(monkeypatch, 6)
    six_package, six = _export(restored, tmp_path / "six")

    assert len(restored.points) == 6
    assert first_package.manifest.warnings == [f"2 of 6{SAMPLED}"]
    assert same_package.manifest.warnings == first_package.manifest.warnings
    assert same.sha256 == first.sha256
    assert five_package.manifest.warnings == [f"1 of 6{SAMPLED}"]
    assert six_package.manifest.warnings == []
    gltf, primitive, _ = _read_glb(six_package, six)
    assert gltf.accessors[primitive.attributes.POSITION].count == 6


def _nan_at(row):
    points, _, _ = _rows(6)
    points[row, 2] = np.nan
    return _cloud(points)


def _misaligned():
    points, classes, _ = _rows(6)
    return _cloud(points, classification=classes[:5])


# Each is refused as canonical validation refuses it, whether or not the
# defect is in a row the draw keeps.
@pytest.mark.parametrize(
    "make, message",
    [
        (
            lambda: _nan_at(np.setdiff1d(np.arange(6), _drawn(6, 4))[0]),
            "PointCloud.points must contain finite real coordinates",
        ),
        (
            lambda: _nan_at(_drawn(6, 4)[1]),
            "PointCloud.points must contain finite real coordinates",
        ),
        (
            lambda: _cloud(_rows(6)[0][:, :2].copy()),
            "PointCloud.points must have shape (N, 3)",
        ),
        (
            lambda: _cloud(_rows(6)[0].tolist()),
            "PointCloud.points must be a supported real numeric NumPy array",
        ),
        (
            _misaligned,
            "PointCloud.classification must be nonnegative integers aligned to points",
        ),
        (
            lambda: _cloud(_rows(6)[0], classification=CLASSES.tolist() + [2, 6]),
            "PointCloud.classification must be a supported real numeric NumPy array",
        ),
    ],
    ids=[
        "nan-left-out",
        "nan-drawn",
        "two-columns",
        "points-list",
        "misaligned-classes",
        "classes-list",
    ],
)
def test_glb_point_cloud_over_the_cap_is_validated_before_sampling(
    tmp_path, monkeypatch, make, message
):
    _cap(monkeypatch, 4)
    model = make()

    with pytest.raises(ValueError, match=re.escape(message)):
        model.export(tmp_path / "pkg", canonical=True, format="glb")
    assert not any(tmp_path.iterdir())


def test_glb_point_cap_defaults_to_five_million():
    assert glb_module._GLB_POINT_CAP == 5_000_000


def test_glb_point_cap_is_read_from_the_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("DTCC_GLB_POINT_CAP", "4")

    package, _ = _export(_cloud(_rows(6)[0]), tmp_path / "pkg")

    assert package.manifest.warnings == [f"2 of 6{SAMPLED}"]


@pytest.mark.parametrize("value", ["abc", "0", "-5"])
def test_glb_point_cap_ignores_an_invalid_environment_value(
    tmp_path, monkeypatch, capsys, value
):
    monkeypatch.setattr(glb_module, "_GLB_POINT_CAP", 4)
    monkeypatch.setenv("DTCC_GLB_POINT_CAP", value)

    package, _ = _export(_cloud(_rows(6)[0]), tmp_path / "pkg")

    assert package.manifest.warnings == [f"2 of 6{SAMPLED}"]
    assert "Ignoring invalid DTCC_GLB_POINT_CAP" in capsys.readouterr().err


# Streamlines

# Two lines spanning BOUNDS, of three and four vertices, and a one-vertex line
# outside BOUNDS that is too short to draw.
LINE_A = VERTICES[[0, 1, 2]]
LINE_B = np.vstack([[319890.0, 6397890.0, 11.0], VERTICES[[3, 0, 1]]])
SHORT = np.array([[320500.0, 6398500.0, 100.0]])
SPEED_A, SPEED_SHORT, SPEED_B = [1.0, 2.0, 3.0], [9.0], [4.0, 5.0, 6.0, 7.0]
SHORT_LINES = " streamlines have fewer than two vertices"


def _line(vertices, unit="m/s", **fields):
    """A LineString with one vertex Field per keyword, its dim from the shape."""
    line = LineString(vertices=np.asarray(vertices, dtype=float))
    for name, values in fields.items():
        values = np.asarray(values, dtype=float)
        dim = 1 if values.ndim == 1 else values.shape[1]
        line.fields.append(
            Field(name=name, unit=unit, values=values, dim=dim, association="vertex")
        )
    return line


def _streamlines(*lines, crs="EPSG:3006", context_crs=None):
    collection = _attach(
        StreamlineCollection(lines=list(lines), crs=crs), datasets.smoke
    )
    if context_crs is not None:
        collection.dataset_context.metadata.crs = context_crs
    return collection


def _speed_lines(a=SPEED_A, b=SPEED_B):
    return _streamlines(
        _line(LINE_A, speed=a), _line(SHORT, speed=SPEED_SHORT), _line(LINE_B, speed=b)
    )


def test_glb_streamlines_are_one_lines_primitive(tmp_path):
    collection = _streamlines(_line(LINE_A), _line(SHORT), _line(LINE_B))
    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert gltf.scenes[gltf.scene].nodes == [0]
    [root] = gltf.nodes
    assert root.mesh == 0 and not root.children
    assert primitive.mode == pygltflib.LINES
    assert set(arrays) == {"POSITION", "indices"}
    assert primitive.material is None and not gltf.materials
    assert artifact.rendering is None
    assert gltf.accessors[primitive.indices].componentType == pygltflib.UNSIGNED_INT
    # 2 x ((3 - 1) + (4 - 1)): pairs inside each line, none from 2 to 3.
    pairs = arrays["indices"].reshape(-1, 2)
    assert pairs.tolist() == [[0, 1], [1, 2], [3, 4], [4, 5], [5, 6]]
    assert _restored(root, arrays) == pytest.approx(
        np.vstack([LINE_A, LINE_B]), abs=1e-3
    )


def test_glb_streamline_field_is_joined_in_line_order(tmp_path):
    package, artifact = _export(_speed_lines(), tmp_path / "pkg", value_range=(2, 6))

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert artifact.rendering == MeshRendering(
        field="speed",
        unit="m/s",
        value_range=[2.0, 6.0],
        colormap="viridis",
        attribute="_SPEED",
    )
    assert arrays["_SPEED"][:, 0].tolist() == SPEED_A + SPEED_B
    low, high = _linear_colour("viridis", 0.0), _linear_colour("viridis", 1.0)
    colours = arrays["COLOR_0"].tolist()
    assert colours[:2] == [low, low] and colours[-2:] == [high, high]
    # Lines are unlit and coloured without a material.
    assert primitive.material is None and not gltf.materials


@pytest.mark.parametrize(
    "bad, a, b, pairs",
    [
        # A's three vertices are 0-2 and B's four 3-6; the short line is skipped.
        (np.nan, "bad", None, [[1, 2], [3, 4], [4, 5], [5, 6]]),
        (np.inf, None, 1, [[0, 1], [1, 2], [5, 6]]),
        (np.nan, None, 3, [[0, 1], [1, 2], [3, 4], [4, 5]]),
    ],
    ids=["nan-start", "inf-middle", "nan-end"],
)
def test_glb_streamline_segments_touching_an_invalid_value_are_left_out(
    tmp_path, bad, a, b, pairs
):
    speed_a, speed_b = list(SPEED_A), list(SPEED_B)
    if a is not None:
        speed_a[0] = bad
    if b is not None:
        speed_b[b] = bad
    invalid = [0] if a is not None else [3 + b]
    package, artifact = _export(_speed_lines(speed_a, speed_b), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert arrays["indices"].reshape(-1, 2).tolist() == pairs
    assert not np.isin(arrays["indices"], invalid).any()
    # The invalid vertex stays, with 0.0 and alpha 0 as the mask.
    assert len(arrays["POSITION"]) == 7
    assert arrays["_SPEED"][invalid, 0].tolist() == [0.0]
    assert arrays["COLOR_0"][invalid].tolist() == [[0, 0, 0, 0]]
    assert (np.delete(arrays["COLOR_0"][:, 3], invalid) == 255).all()
    assert primitive.material is None and not gltf.materials
    assert artifact.rendering.value_range == [
        min(v for v in speed_a + speed_b if np.isfinite(v)),
        max(v for v in speed_a + speed_b if np.isfinite(v)),
    ]


def test_glb_streamline_value_range_leaves_out_undrawn_vertices(tmp_path):
    # Vertex 0 is finite, but its only segment touches the NaN at vertex 1.
    lines = _streamlines(_line(LINE_B, speed=[1000.0, np.nan, 1.0, 2.0]))

    _, artifact = _export(lines, tmp_path / "pkg")

    assert artifact.rendering.value_range == [1.0, 2.0]


def test_glb_streamlines_default_to_the_declared_field(tmp_path):
    collection = datasets.smoke(
        product="streamlines",
        bounds=(319845.0, 6397785.0, 320095.0, 6398035.0),
        resolution=4,
        streamline_count=4,
        streamline_steps=20,
    )
    assert collection.field_names == ["velocity", "speed", "pressure"]

    package, artifact = _export(collection, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    assert artifact.rendering.field == "speed"
    assert artifact.rendering.attribute == "_SPEED"
    assert set(arrays) == {"POSITION", "COLOR_0", "_SPEED", "indices"}
    # The speed of each line of two or more vertices, in line order.
    speed = np.concatenate(
        [
            item.values
            for line in collection.lines
            if len(line.vertices) > 1
            for item in line.fields
            if item.name == "speed"
        ]
    )
    assert arrays["_SPEED"].ravel() == pytest.approx(speed.ravel())
    # No line is too short to draw, so there is no warning.
    assert package.manifest.warnings == []


@pytest.mark.parametrize(
    "make, message",
    [
        (
            lambda: _cloud(classification=CLASSES),
            "a GLB of a PointCloud has no Field",
        ),
        (
            lambda: _streamlines(_line(LINE_A), _line(LINE_B)),
            "this StreamlineCollection has none",
        ),
    ],
    ids=["point-cloud", "streamlines"],
)
def test_glb_colour_options_are_refused_without_fields(tmp_path, make, message):
    with pytest.raises(ValueError, match=f"^colormap applies.*{message}"):
        _export(make(), tmp_path / "pkg", colormap="magma")
    assert not any(tmp_path.iterdir())


def test_glb_streamlines_skip_short_lines_with_one_warning(tmp_path):
    package, _ = _export(_speed_lines(), tmp_path / "first")
    assert package.manifest.warnings == [f"1 of 3{SHORT_LINES}"]

    restored = load_model_package(tmp_path / "first")
    assert [len(line.vertices) for line in restored.lines] == [3, 1, 4]
    again, _ = _export(restored, tmp_path / "again")
    assert again.manifest.warnings == [f"1 of 3{SHORT_LINES}"]

    restored.lines.append(_line(SHORT, speed=SPEED_SHORT))
    restored.dataset_context.warnings.insert(0, f"upstream: 2{SHORT_LINES}")
    more, _ = _export(restored, tmp_path / "more")
    assert more.manifest.warnings == [
        f"upstream: 2{SHORT_LINES}",
        f"2 of 4{SHORT_LINES}",
    ]


def _edge_field_lines():
    line_a, line_b = _line(LINE_A, speed=SPEED_A), _line(LINE_B, speed=SPEED_B)
    for line in (line_a, line_b):
        segments = np.ones(len(line.vertices) - 1)
        line.fields.append(Field(name="drop", values=segments, association="edge"))
    return _streamlines(line_a, line_b)


@pytest.mark.parametrize(
    "make, options, message",
    [
        (
            lambda: _streamlines(_line(SHORT), _line(SHORT)),
            {},
            "empty StreamlineCollection as a canonical GLB: no streamline has two",
        ),
        (
            lambda: _streamlines(_line(np.where(LINE_A == 14.0, np.nan, LINE_A))),
            {},
            "finite vertex",
        ),
        (
            lambda: _streamlines(_line(LINE_A), _line(LINE_B[:, :2])),
            {},
            r"3-D streamline vertices; line 1 has vertices of shape \(4, 2\)",
        ),
        (
            lambda: _streamlines(
                _line(LINE_A, speed=SPEED_A), _line(LINE_B, pressure=SPEED_B)
            ),
            {},
            r"same Fields .* line 1 has \[\('pressure', 1, 'vertex', 'm/s'\)\]",
        ),
        (
            lambda: _streamlines(_line(LINE_A), _line(LINE_B, speed=SPEED_B)),
            {},
            r"same Fields .* line 1 has \[\('speed'.*not \[\]",
        ),
        (
            # Valid and invalid values alternate: finite values, no segment.
            lambda: _speed_lines(a=[1.0, np.nan, 3.0], b=[np.nan, 5.0, np.inf, 7.0]),
            {},
            "Cannot draw Field 'speed' on the streamlines as a GLB: every segment",
        ),
        (
            lambda: _streamlines(_line(LINE_A, speed=SPEED_A[:2])),
            {},
            r"Field 'speed' has 2 rows, expected 3 \(one per vertex\)",
        ),
        (_edge_field_lines, {"field": "drop"}, "'edge'; a GLB takes a vertex Field"),
    ],
)
def test_glb_streamlines_are_refused_before_writing(tmp_path, make, options, message):
    model = make()

    with pytest.raises(ValueError, match=message):
        _export(model, tmp_path / "pkg", **options)
    assert not any(tmp_path.iterdir())


def test_glb_streamlines_take_the_crs_their_geojson_resolves(tmp_path):
    line_a, line_b = _line(LINE_A), _line(LINE_B)
    line_b.transform.srs = "EPSG:3008"
    collection = _streamlines(line_a, line_b, crs=None, context_crs=["EPSG:3006"])

    _, artifact = _export(collection, tmp_path / "pkg")

    native = collection.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"


# Warnings across exports


@pytest.mark.parametrize(
    "make, count, fmt",
    [
        (
            lambda: _collection(
                _building("a"), _building("c", 319930.0), _footprint_only("b")
            ),
            f"1 of 3{UNMESHED}",
            "geojson",
        ),
        (lambda: _speed_lines(), f"1 of 3{SHORT_LINES}", "glb"),
        (lambda: _cloud(_rows(6)[0]), f"2 of 6{SAMPLED}", "dtcc"),
    ],
    ids=["buildings-geojson", "streamlines-glb", "points-dtcc"],
)
def test_glb_count_is_left_out_of_later_exports(
    tmp_path, monkeypatch, make, count, fmt
):
    _cap(monkeypatch, 4)
    upstream = [
        f"upstream: 2{UNMESHED}",
        f"upstream: 2{SHORT_LINES}",
        f"upstream: 2{SAMPLED}",
    ]
    model = make()
    model.dataset_context.warnings = list(upstream)
    _export(model, tmp_path / "glb")
    restored = load_model_package(tmp_path / "glb")
    assert restored.dataset_context.warnings == [*upstream, count]
    # A count of the other kind, as a GLB of another model would leave.
    stale = f"5 of 6{SHORT_LINES if UNMESHED in count else UNMESHED}"
    restored.dataset_context.warnings.append(stale)
    before = list(restored.dataset_context.warnings)

    package = restored.export(tmp_path / "again", canonical=True, format=fmt)

    assert package.manifest.warnings == [*upstream, *([count] if fmt == "glb" else [])]
    assert restored.dataset_context.warnings == before
