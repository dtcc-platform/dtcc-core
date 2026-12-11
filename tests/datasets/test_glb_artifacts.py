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
from affine import Affine
from pyproj import Transformer

import dtcc_core.datasets as datasets
from dtcc_core.builder import building_from_footprint
from dtcc_core.datasets import _glb as glb_module
from dtcc_core.datasets import attach_dataset_context, load_model_package
from dtcc_core.datasets.city_footprints import CityFootprintsDataset
from dtcc_core.datasets.schema import (
    DatasetArtifact,
    DatasetManifest,
    MeshPlacement,
    MeshRendering,
    RasterPlacement,
    RasterRendering,
)
from dtcc_core.model import (
    Building,
    BuildingCollection,
    BuildingPart,
    City,
    Field,
    FieldSlice,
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


def _without_crs():
    mesh = _mesh(srs="")
    mesh.dataset_context.metadata.crs = []
    return mesh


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


def _geographic(building):
    building.transform.srs = "EPSG:4326"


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


def _cloud(points=VERTICES, srs="EPSG:3006", crs=None, **arrays):
    cloud = _attach(
        PointCloud(points=points, transform=Transform(srs=srs), **arrays),
        datasets.point_cloud,
    )
    if crs is not None:
        cloud.dataset_context.metadata.crs = crs
    return cloud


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
        (
            lambda: _attach(
                FieldSlice(points=VERTICES, crs="EPSG:3006"), datasets.smoke
            ),
            "not available for FieldSlice",
        ),
        (lambda: _cloud(np.empty((0, 3))), "empty PointCloud"),
        (lambda: _cloud(np.where(VERTICES == 20.0, np.nan, VERTICES)), "finite"),
        (lambda: _cloud(np.where(VERTICES == 20.0, np.inf, VERTICES)), "finite"),
        (lambda: _cloud(srs="", crs=[]), "source CRS"),
        (lambda: _cloud(srs="EPSG:4326"), "projected CRS in metres, not 'EPSG:4326'"),
        (
            lambda: _cloud(np.zeros((2_000_001, 3))),
            "at most 2,000,000 points; this PointCloud has 2,000,001",
        ),
        (
            lambda: _attach(BuildingCollection(), datasets.buildings),
            "empty BuildingCollection as a canonical GLB",
        ),
        (
            lambda: _collection(_footprint_only("a"), _footprint_only("b")),
            "no building has LOD1, LOD2 or LOD3 MultiSurface geometry to mesh",
        ),
        (lambda: _collection(_building("a"), crs=[]), "source CRS"),
        (lambda: _changed(_geographic), "projected CRS in metres, not 'EPSG:4326'"),
        # mesh() refuses the ring before the GLB's own finite-vertex check.
        (lambda: _changed(_non_finite), "finite"),
        # As for GeoJSON: a collection has no root transform, and a building's
        # own transform has no composition rule.
        (lambda: _changed(_moved), "non-identity transform"),
        (
            lambda: _collection(_building("a", attributes={"area": np.nan})),
            r"attributes\['area'\] must be a finite JSON number",
        ),
        (lambda: _city(terrain=None), "empty City"),
        (
            lambda: _city(_footprint_only("a"), terrain="raster"),
            "empty City as a canonical GLB: it has no terrain mesh, and no building",
        ),
        (lambda: _city(_building("a"), crs=[]), "source CRS"),
        (lambda: _city(terrain="mesh", crs=[]), "source CRS"),
        (lambda: _city(srs="EPSG:4326"), "projected CRS in metres, not 'EPSG:4326'"),
        (lambda: _city(terrain="non-finite"), "finite vertex"),
        (_without_crs, "source CRS"),
        (lambda: _mesh(srs="EPSG:4326"), "projected CRS in metres, not 'EPSG:4326'"),
        (lambda: _mesh(np.empty((0, 3)), np.empty((0, 3), int)), "empty Mesh"),
        (lambda: _mesh(faces=np.empty((0, 3), int)), "empty Mesh"),
        (
            lambda: _mesh(np.where(VERTICES == 20.0, np.nan, VERTICES)),
            "finite vertex",
        ),
        (
            lambda: _mesh(np.where(VERTICES == 20.0, np.inf, VERTICES)),
            "finite vertex",
        ),
    ],
)
@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_is_refused_before_writing(tmp_path, make, message, name):
    model = make()

    with pytest.raises(ValueError, match=message):
        model.export(tmp_path / name, canonical=True, format="glb")
    assert not any(tmp_path.iterdir())


# Each model type that admits glb, declaring ``srs``.
GLB_MODELS = {
    "Mesh": lambda srs: _mesh(srs=srs),
    "BuildingCollection": lambda srs: _changed(
        lambda building: setattr(building.transform, "srs", srs)
    ),
    "City": lambda srs: _city(srs=srs),
    "PointCloud": lambda srs: _cloud(srs=srs),
    "StreamlineCollection": lambda srs: _streamlines(_line(LINE_A), crs=srs),
}


@pytest.mark.parametrize("kind", GLB_MODELS)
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
def test_glb_requires_a_projected_crs_in_metres(tmp_path, kind, srs, accepted):
    model = GLB_MODELS[kind](srs)

    if accepted:
        _, artifact = _export(model, tmp_path / "pkg")
        assert artifact.placement.crs == srs
        return
    message = f"requires a projected CRS in metres, not '{srs}'"
    with pytest.raises(ValueError, match=re.escape(message)):
        _export(model, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_is_refused_by_legacy_packages(tmp_path, name):
    with pytest.raises(ValueError, match="canonical=True"):
        _mesh().export(tmp_path / name, format="glb")
    assert not any(tmp_path.iterdir())


# Manifest


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_manifest_entry_records_the_placement(tmp_path, name):
    package, artifact = _export(_mesh(), tmp_path / name)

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
    corners = TO_WGS84.transform(BOUNDS[0:4:3] * 2, [BOUNDS[1]] * 2 + [BOUNDS[4]] * 2)
    west, south, east, north = placement.bounds_wgs84
    assert west <= min(corners[0]) and east >= max(corners[0])
    assert south <= min(corners[1]) and north >= max(corners[1])
    expected = TO_WGS84.transform_bounds(BOUNDS[0], BOUNDS[1], BOUNDS[3], BOUNDS[4])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)


def test_glb_takes_the_crs_from_the_dataset_context_without_an_srs(tmp_path):
    mesh = _mesh(srs="")
    assert mesh.dataset_context.metadata.crs == ["EPSG:3006"]

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.placement.crs == "EPSG:3006"


def test_glb_places_the_mesh_with_its_root_transform_applied(tmp_path):
    mesh = _mesh(vertices=VERTICES - [319000.0, 6397000.0, 0.0])
    mesh.transform.affine[:3, 3] = [319000.0, 6397000.0, 0.0]

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.placement.bounds == BOUNDS
    assert artifact.placement.origin == [319900.0, 6397905.0, 15.0]


def test_mesh_and_raster_placements_round_trip_as_their_own_type():
    context = _context()
    plain = dict(
        path="artifacts/a", role="derived", derived_from="artifacts/model.dtcc"
    )
    mesh = DatasetArtifact(
        **plain,
        format="glb",
        media_type="model/gltf-binary",
        data_kind="mesh",
        placement=MeshPlacement(
            crs="EPSG:3006",
            origin=[319900.0, 6397905.0, 15.0],
            bounds=BOUNDS,
            bounds_wgs84=[11.97, 57.68, 11.98, 57.69],
        ),
    )
    raster = DatasetArtifact(
        **plain,
        format="png",
        media_type="image/png",
        data_kind="raster",
        placement=RasterPlacement(
            crs="EPSG:3857",
            transform=[2.0, 0.0, 10.0, 0.0, -2.0, 20.0],
            width=3,
            height=2,
            bounds=[10.0, 16.0, 16.0, 20.0],
            bounds_wgs84=[0.0001, 0.0001, 0.0002, 0.0002],
            nodata="NaN",
        ),
    )
    mesh.rendering = MeshRendering(
        field="water_depth",
        unit=None,
        value_range=[0.0, 2.0],
        colormap="viridis",
        attribute="_WATER_DEPTH",
    )
    raster.rendering = RasterRendering(
        field="water_depth", value_range=[0.0, 2.0], transparent_nodata=True
    )
    for artifact, kind, rendering in (
        (mesh, MeshPlacement, MeshRendering),
        (raster, RasterPlacement, RasterRendering),
    ):
        text = artifact.model_dump_json()
        restored = DatasetArtifact.model_validate_json(text)
        assert type(restored.placement) is kind
        assert type(restored.rendering) is rendering
        manifest = context.manifest(artifacts=[artifact])
        for strict in (False, True):
            restored = DatasetManifest.model_validate(
                json.loads(manifest.model_dump_json()), strict=strict
            )
            assert restored == manifest
            assert type(restored.artifacts[0].placement) is kind
            assert type(restored.artifacts[0].rendering) is rendering


@pytest.mark.parametrize(
    "change",
    [
        {"origin": [0.0, 0.0]},
        {"bounds": [1.0, 0.0, 0.0, 0.0, 1.0, 1.0]},
        {"bounds_wgs84": [12.0, 57.0, 11.0, 58.0]},
        {"crs": ""},
        {"width": 1},
    ],
)
def test_reader_rejects_a_malformed_mesh_placement(tmp_path, change):
    package, _ = _export(_mesh(), tmp_path / "pkg")
    manifest = json.loads(package.manifest_path.read_text())
    [derived] = [a for a in manifest["artifacts"] if a["role"] == "derived"]
    derived["placement"].update(change)
    package.manifest_path.write_text(json.dumps(manifest))

    with pytest.raises(ValueError):
        load_model_package(package.path)


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_package_reloads_and_reexports_the_same_glb(tmp_path, name):
    _, first = _export(_mesh(), tmp_path / f"first-{name}")

    restored = load_model_package(tmp_path / f"first-{name}")
    _, second = _export(restored, tmp_path / f"second-{name}")

    assert type(restored) is Mesh
    assert np.array_equal(restored.vertices, VERTICES)
    assert second.placement == first.placement
    assert second.sha256 == first.sha256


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


@pytest.mark.parametrize("rotated", [False, True])
def test_glb_vector_field(tmp_path, rotated):
    velocity = _velocity()
    mesh = _rotated_mesh() if rotated else _mesh()
    package, artifact = _export(_with_fields(velocity, mesh=mesh), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert gltf.accessors[primitive.attributes._VELOCITY].type == "VEC3"
    a, b, c = velocity.values.T
    # Root transform first (local (a, b, c) becomes (-b, a, c) when turned),
    # then y-up as POSITION: (east, up, -north).
    expected = np.column_stack([-b, c, -a] if rotated else [a, c, -b])
    assert np.array_equal(arrays["_VELOCITY"], expected)
    model = np.column_stack([-b, a, c]) if rotated else velocity.values
    assert np.array_equal(_model_frame(arrays["_VELOCITY"]), model)
    assert artifact.placement.bounds == BOUNDS
    magnitude = np.linalg.norm(velocity.values, axis=1)
    assert artifact.rendering.value_range == [magnitude.min(), magnitude.max()]
    assert artifact.rendering.unit == "m/s"
    assert arrays["COLOR_0"][0].tolist() == _linear_colour("viridis", 0.0)
    assert arrays["COLOR_0"][-1].tolist() == _linear_colour("viridis", 1.0)


@pytest.mark.parametrize("rotated", [False, True])
def test_glb_vector_with_a_non_finite_component_is_invalid_as_a_whole(
    tmp_path, rotated
):
    velocity = _velocity()
    velocity.values[1, 1] = np.nan
    mesh = _rotated_mesh() if rotated else _mesh()
    package, artifact = _export(_with_fields(velocity, mesh=mesh), tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)

    assert arrays["_VELOCITY"][1].tolist() == [0.0, 0.0, 0.0]
    assert arrays["COLOR_0"][:, 3].tolist() == [255, 0, 255, 255]
    valid = np.delete(velocity.values, 1, axis=0)
    magnitude = np.linalg.norm(valid, axis=1)
    assert artifact.rendering.value_range == [magnitude.min(), magnitude.max()]


def test_glb_vector_component(tmp_path):
    velocity = _velocity()
    package, artifact = _export(
        _with_fields(velocity, _depth()), tmp_path / "pkg", field="velocity:v"
    )

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert "_VELOCITY" not in arrays and "_WATER_DEPTH" not in arrays
    assert gltf.accessors[primitive.attributes._VELOCITY_V].type == "SCALAR"
    assert np.array_equal(arrays["_VELOCITY_V"][:, 0], velocity.values[:, 1])
    assert artifact.rendering.field == "velocity:v"
    assert artifact.rendering.attribute == "_VELOCITY_V"
    assert artifact.rendering.value_range == [1.0, 10.0]


def test_glb_vector_component_is_taken_in_the_model_frame(tmp_path):
    velocity = _velocity()
    mesh = _with_fields(velocity, mesh=_rotated_mesh())
    package, artifact = _export(mesh, tmp_path / "pkg", field="velocity:u")

    _, _, arrays = _read_glb(package, artifact)

    # East after the quarter turn is minus the local second component.
    assert np.array_equal(arrays["_VELOCITY_U"][:, 0], -velocity.values[:, 1])


def test_glb_single_field_is_taken_by_its_full_name(tmp_path):
    depth = _depth()
    depth.name = "depth:max"

    _, artifact = _export(_with_fields(depth), tmp_path / "pkg")

    assert artifact.rendering.field == "depth:max"
    assert artifact.rendering.attribute == "_DEPTH_MAX"
    with pytest.raises(ValueError, match="no field named 'depth'"):
        _export(_with_fields(_depth(), mesh=_mesh()), tmp_path / "x", field="depth:max")


def test_glb_refuses_an_empty_field_name(tmp_path):
    depth = _depth()
    depth.name = ""

    with pytest.raises(ValueError, match="its name is empty"):
        _export(_with_fields(depth), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("rotated", [False, True])
def test_glb_vec2_field(tmp_path, rotated):
    values = np.array([[0.0, 0.0], [3.0, 4.0], [np.nan, 1.0], [6.0, 8.0]])
    flow = Field(name="flow", unit="m2/s", values=values, dim=2, association="vertex")
    mesh = _rotated_mesh() if rotated else _mesh()
    package, artifact = _export(_with_fields(flow, mesh=mesh), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    accessor = gltf.accessors[primitive.attributes._FLOW]
    assert (accessor.type, accessor.componentType) == ("VEC2", pygltflib.FLOAT)
    a, b = np.where(np.isfinite(values).all(axis=1)[:, None], values, 0.0).T
    # Model frame (east, north): the quarter turn makes local (a, b) (-b, a).
    expected = np.column_stack([-b, a] if rotated else [a, b])
    assert np.array_equal(arrays["_FLOW"], expected)
    assert artifact.rendering.value_range == [0.0, 10.0]
    assert artifact.rendering.attribute == "_FLOW"
    assert arrays["COLOR_0"][0].tolist() == _linear_colour("viridis", 0.0)
    assert arrays["COLOR_0"][1].tolist() == _linear_colour("viridis", 0.5)
    assert arrays["COLOR_0"][2].tolist() == [0, 0, 0, 0]
    assert arrays["COLOR_0"][3].tolist() == _linear_colour("viridis", 1.0)


def test_glb_vec2_component(tmp_path):
    flow = Field(
        name="flow", values=np.arange(8.0).reshape(4, 2), dim=2, association="vertex"
    )
    mesh = _with_fields(flow, mesh=_rotated_mesh())

    package, artifact = _export(mesh, tmp_path / "pkg", field="flow:u")

    _, _, arrays = _read_glb(package, artifact)
    assert np.array_equal(arrays["_FLOW_U"][:, 0], -flow.values[:, 1])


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


@pytest.mark.parametrize("default", ["velocity", "velocity:v"])
def test_glb_default_field_from_export_entry(tmp_path, monkeypatch, default):
    _declare_glb_field(monkeypatch, default)
    mesh = _with_fields(_depth(), _velocity())

    package, artifact = _export(mesh, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    attribute = "_" + default.upper().replace(":", "_")
    assert artifact.rendering.field == default
    assert artifact.rendering.attribute == attribute
    assert set(arrays) == {"POSITION", "COLOR_0", attribute, "indices"}


@pytest.mark.parametrize(
    "declare",
    [
        dict(default="pressure"),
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


@pytest.mark.parametrize("dataset_name", ["terrain_surface_mesh", "no_such_dataset"])
def test_glb_several_fields_without_default_refused(tmp_path, dataset_name):
    mesh = _with_fields(_depth(), _velocity())
    mesh.dataset_context.identity.name = dataset_name

    with pytest.raises(ValueError, match=r"Fields \['water_depth', 'velocity'\]"):
        _export(mesh, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_explicit_field_wins_over_the_declared_default(tmp_path, monkeypatch):
    _declare_glb_field(monkeypatch, "velocity")
    mesh = _with_fields(_depth(), _velocity())

    _, artifact = _export(mesh, tmp_path / "pkg", field="water_depth")

    assert artifact.rendering.attribute == "_WATER_DEPTH"


def test_glb_default_field_of_a_dataset_without_products(tmp_path, monkeypatch):
    # city_flat_mesh has no product parameter; its single entry names none.
    dataset = datasets.city_flat_mesh
    entry = {"options": {"field": {"formats": ["glb"], "default": "velocity"}}}
    monkeypatch.setattr(dataset, "export_capabilities", [entry])
    mesh = Mesh(vertices=VERTICES, faces=FACES, transform=Transform(srs="EPSG:3006"))
    mesh = _with_fields(_depth(), _velocity(), mesh=_attach(mesh, dataset))
    assert "product" not in mesh.dataset_context.request.parameters

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.rendering.field == "velocity"
    assert artifact.rendering.attribute == "_VELOCITY"


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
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


def test_glb_with_finite_values_is_opaque_and_not_metallic(tmp_path):
    package, artifact = _export(_with_fields(_depth()), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert (arrays["COLOR_0"][:, 3] == 255).all()
    [material] = gltf.materials
    assert primitive.material == 0
    assert material.alphaMode == "OPAQUE"
    assert material.pbrMetallicRoughness.metallicFactor == 0
    assert material.pbrMetallicRoughness.roughnessFactor == 1
    assert gltf.extensionsUsed == [] and material.extensions == {}


def test_glb_without_fields_has_no_material_or_colours(tmp_path):
    package, artifact = _export(_mesh(), tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)

    assert set(arrays) == {"POSITION", "indices"}
    assert primitive.material is None and gltf.materials == []
    assert len(gltf.accessors) == len(gltf.bufferViews) == 2


@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_glb_refuses_a_field_with_no_finite_values(tmp_path, bad):
    with pytest.raises(ValueError, match="no finite values"):
        _export(_with_fields(_depth(np.full(4, bad))), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


# Vertex 3 of VERTICES is used by no face of this mesh.
ONE_FACE = np.array([[0, 1, 2]])


def test_glb_value_range_leaves_out_undrawn_vertices(tmp_path):
    mesh = _with_fields(_depth([1.0, 2.0, 3.0, 1000.0]), mesh=_mesh(faces=ONE_FACE))

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.rendering.value_range == [1.0, 3.0]


def test_glb_refuses_a_field_finite_only_where_undrawn(tmp_path):
    values = [np.nan, np.nan, np.nan, 42.0]
    mesh = _with_fields(_depth(values), mesh=_mesh(faces=ONE_FACE))

    with pytest.raises(ValueError, match="no finite values on drawn vertices"):
        _export(mesh, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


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
        value_range=(0.5, 1.5),
        colormap="magma",
    )

    _, _, arrays = _read_glb(package, artifact)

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


def test_glb_default_rendering(tmp_path):
    _, artifact = _export(_with_fields(_depth()), tmp_path / "pkg")

    assert artifact.rendering == MeshRendering(
        field="water_depth",
        unit="m",
        value_range=[0.0, 2.0],
        colormap="viridis",
        attribute="_WATER_DEPTH",
    )


@pytest.mark.parametrize(
    "field_unit, hint, expected", [("cm", "m", "cm"), ("", "m", "m"), ("", None, None)]
)
def test_glb_unit_defaults_to_the_field_then_the_view_hint(
    tmp_path, field_unit, hint, expected
):
    mesh = _with_fields(_depth(unit=field_unit))
    mesh.dataset_context.presentation.view_hints = (
        None if hint is None else {"value_units": hint}
    )

    _, artifact = _export(mesh, tmp_path / "pkg")

    assert artifact.rendering.unit == expected


def test_glb_explicit_options_are_recorded(tmp_path):
    _, artifact = _export(
        _with_fields(_depth()),
        tmp_path / "pkg",
        field="water_depth",
        colormap="magma",
        value_range=(0, 5),
        unit="cm",
    )

    assert artifact.rendering == MeshRendering(
        field="water_depth",
        unit="cm",
        value_range=[0.0, 5.0],
        colormap="magma",
        attribute="_WATER_DEPTH",
    )


def test_glb_field_name_is_sanitized_for_the_attribute(tmp_path):
    depth = _depth()
    depth.name = "water depth.max"

    _, artifact = _export(_with_fields(depth), tmp_path / "pkg")

    assert artifact.rendering.field == "water depth.max"
    assert artifact.rendering.attribute == "_WATER_DEPTH_MAX"


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_rendering_keys(tmp_path, name):
    package = _with_fields(_depth(unit="")).export(
        tmp_path / name, canonical=True, format="glb", unit=None
    )
    if name.endswith(".dtccpkg"):
        with zipfile.ZipFile(package.path) as archive:
            manifest = json.loads(archive.read("manifest.json"))
    else:
        manifest = json.loads(package.manifest_path.read_text())
    [derived] = [a for a in manifest["artifacts"] if a["role"] == "derived"]

    assert derived["rendering"] == {
        "field": "water_depth",
        "unit": "m",
        "value_range": [0.0, 2.0],
        "colormap": "viridis",
        "attribute": "_WATER_DEPTH",
    }


def test_glb_rendering_keeps_a_null_unit(tmp_path):
    mesh = _with_fields(_depth(unit=""))
    mesh.dataset_context.presentation.view_hints = None
    package, _ = _export(mesh, tmp_path / "pkg")

    manifest = json.loads(package.manifest_path.read_text())
    [derived] = [a for a in manifest["artifacts"] if a["role"] == "derived"]

    assert "unit" in derived["rendering"] and derived["rendering"]["unit"] is None


@pytest.mark.parametrize(
    "option, value",
    [
        ("field", "water_depth"),
        ("field", "velocity:u"),
        ("colormap", "magma"),
        ("value_range", (0.0, 1.0)),
        ("unit", "K"),
        ("band", 1),
    ],
)
@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_options_without_field_raise(tmp_path, option, value, name):
    with pytest.raises(ValueError, match=f"^{option} applies"):
        _export(_mesh(), tmp_path / name, **{option: value})
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize(
    "options, message",
    [
        ({"field": "pressure"}, "no field named 'pressure'"),
        ({"field": "velocity:x"}, "has no component 'x'"),
        ({"field": "velocity"}, None),
        (
            {"field": "water_depth", "colormap": "no-such-map"},
            "colormap must name a matplotlib colormap",
        ),
        (
            {"field": "water_depth", "value_range": (2.0, 1.0)},
            "value_range must be two finite ordered",
        ),
        (
            {"field": "water_depth", "value_range": (0.0, np.nan)},
            "value_range must be two finite ordered",
        ),
        ({"band": 0}, 'band applies to format="png", not "glb"'),
        ({"field": "water_depth", "unit": 3}, "unit"),
    ],
)
def test_glb_bad_options_raise_before_writing(tmp_path, options, message):
    mesh = _with_fields(_depth(), _velocity())
    if message is None:
        # Several Fields need field=; a valid one then exports.
        with pytest.raises(ValueError, match="field is required"):
            _export(mesh, tmp_path / "first")
        _export(mesh, tmp_path / "second", **options)
        return

    with pytest.raises(ValueError, match=message):
        _export(mesh, tmp_path / "pkg", **options)
    assert not any(tmp_path.iterdir())


def test_glb_refuses_a_field_without_vertex_or_face_association(tmp_path):
    total = Field(name="total", values=np.array([1.0]), association="geometry")

    with pytest.raises(ValueError, match="a GLB takes a vertex or face Field"):
        _export(_with_fields(total), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_field_package_reloads_and_reexports(tmp_path, name):
    options = dict(field="velocity:w", colormap="magma", unit="km/h")
    mesh = _with_fields(_depth(), _velocity("face", count=len(FACES)))
    _, first = _export(mesh, tmp_path / f"first-{name}", **options)

    restored = load_model_package(tmp_path / f"first-{name}")
    _, second = _export(restored, tmp_path / f"second-{name}", **options)

    assert [item.name for item in restored.fields] == ["water_depth", "velocity"]
    assert second.rendering == first.rendering
    assert second.rendering.attribute == "_VELOCITY_W"
    assert second.placement == first.placement
    assert second.sha256 == first.sha256


@pytest.mark.parametrize(
    "fields",
    [
        (),
        (_depth(np.array([0.0, np.nan, 1.0, 2.0])),),
        (_velocity("face", 2),),
        (Field(name="flow", values=np.ones((4, 2)), dim=2, association="vertex"),),
    ],
)
def test_glb_buffer_views_are_four_byte_aligned(tmp_path, fields):
    package, artifact = _export(_with_fields(*fields), tmp_path / "pkg")

    gltf, _, _ = _read_glb(package, artifact)

    assert len(gltf.bufferViews) == 2 + 2 * bool(fields)
    for view in gltf.bufferViews:
        assert view.byteOffset % 4 == 0 and view.byteLength % 4 == 0


@pytest.mark.parametrize("association, count", [("vertex", 6), ("face", 4)])
def test_glb_split_buffer_views_are_four_byte_aligned(tmp_path, association, count):
    values = np.array([0.0, np.nan, 1.0, 2.0, 3.0, 4.0])[:count]
    depth = Field(name="water_depth", values=values, association=association)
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


def test_glb_split_keeps_each_face_once_in_its_part(tmp_path):
    package, artifact = _export(_split_mesh(), tmp_path / "pkg")

    _, root, parts = _read_parts(package, artifact)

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


def test_glb_split_parts_cover_the_placement_bounds(tmp_path):
    package, artifact = _export(_split_mesh(), tmp_path / "pkg")

    gltf, root, parts = _read_parts(package, artifact)

    accessors = []
    for primitive, arrays in parts.values():
        accessor = gltf.accessors[primitive.attributes.POSITION]
        assert accessor.min == arrays["POSITION"].min(axis=0).tolist()
        assert accessor.max == arrays["POSITION"].max(axis=0).tolist()
        accessors.append(accessor)
    low = np.min([a.min for a in accessors], axis=0) + root.translation
    high = np.max([a.max for a in accessors], axis=0) + root.translation
    # y-up (x, z, -y) back to z-up; -y swaps the ends of the northing range.
    bounds = [low[0], -high[2], low[1], high[0], -low[2], high[1]]
    assert artifact.placement.bounds == [*BOUNDS[:5], 40.0]
    assert bounds == pytest.approx(artifact.placement.bounds, abs=1e-3)


def test_glb_split_vertex_field_is_sliced_per_part(tmp_path):
    mesh = _with_fields(_depth(SPLIT_DEPTH), mesh=_split_mesh())
    package, artifact = _export(mesh, tmp_path / "pkg")

    _, root, parts = _read_parts(package, artifact)

    seen = {}
    for _, arrays in parts.values():
        source = _source_vertices(root, arrays)
        assert arrays["_WATER_DEPTH"][:, 0].tolist() == SPLIT_DEPTH[source].tolist()
        for index, value in zip(source, arrays["_WATER_DEPTH"][:, 0], strict=True):
            seen.setdefault(int(index), []).append(float(value))
    shared = {index: values for index, values in seen.items() if len(values) > 1}
    assert shared == {1: [1.0, 1.0], 3: [2.0, 2.0]}


def test_glb_split_vector_field_is_sliced_in_the_node_frame(tmp_path):
    vectors = np.arange(18.0).reshape(6, 3)  # (east, north, up) per vertex
    velocity = Field(
        name="velocity", unit="m/s", values=vectors, dim=3, association="vertex"
    )
    package, artifact = _export(
        _with_fields(velocity, mesh=_split_mesh()), tmp_path / "pkg"
    )

    _, root, parts = _read_parts(package, artifact)

    assert list(parts) == ["terrain", "buildings"]
    for _, arrays in parts.values():
        east, north, up = vectors[_source_vertices(root, arrays)].T
        expected = np.column_stack([east, up, -north])
        assert arrays["_VELOCITY"].tolist() == expected.tolist()


def test_glb_split_face_field_follows_its_faces(tmp_path):
    values = np.array([1.0, 2.0, 3.0, 4.0])
    depth = Field(name="water_depth", unit="m", values=values, association="face")
    package, artifact = _export(_with_fields(depth, mesh=_split_mesh()), tmp_path / "p")

    _, root, parts = _read_parts(package, artifact)

    for name, keep in (("terrain", GROUND), ("buildings", ~GROUND)):
        _, arrays = parts[name]
        triangles = arrays["indices"].reshape(-1, 3)
        source = _source_vertices(root, arrays)
        assert source[triangles].tolist() == SPLIT_FACES[keep].tolist()
        per_corner = arrays["_WATER_DEPTH"][:, 0][triangles]
        assert per_corner.tolist() == np.repeat(values[keep, None], 3, 1).tolist()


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
    for primitive, arrays in parts.values():
        assert primitive.material == 0
        source = _source_vertices(root, arrays)
        assert arrays["COLOR_0"].tolist() == whole_arrays["COLOR_0"][source].tolist()
    # The terrain alone spans 0 to 2; the range is the whole mesh's.
    assert split.rendering.value_range == [0.0, 5.0]
    assert split.rendering == whole.rendering
    assert split.placement == whole.placement


@pytest.mark.parametrize(
    "markers", [[-2, -2, -1, -2], [0, 0, 1, 3]], ids=["ground", "buildings"]
)
def test_glb_single_sign_markers_keep_one_node(tmp_path, markers):
    package, artifact = _export(_split_mesh(markers), tmp_path / "pkg")
    plain_package, plain = _export(_split_mesh(None), tmp_path / "plain")

    gltf, _, arrays = _read_glb(package, artifact)

    [node] = gltf.nodes
    assert node.mesh == 0 and not node.children
    assert len(arrays["POSITION"]) == len(SPLIT_VERTICES)
    assert artifact.sha256 == plain.sha256


def test_glb_no_markers_keep_one_node(tmp_path):
    package, artifact = _export(_split_mesh(None), tmp_path / "pkg")

    gltf, _, arrays = _read_glb(package, artifact)

    [node] = gltf.nodes
    assert node.mesh == 0 and not node.children
    assert arrays["indices"].reshape(-1, 3).tolist() == SPLIT_FACES.tolist()


def test_glb_markers_not_one_per_face_keep_one_node(tmp_path):
    mesh = _split_mesh([-2, 0])
    # A canonical package refuses such a Mesh, so the split is asked directly.
    with pytest.raises(ValueError, match="one integer per face"):
        _export(mesh, tmp_path / "pkg")

    assert glb_module._glb_ground_parts(mesh, mesh) is None


def test_glb_markers_keep_one_node_unless_the_dataset_declares_ground(tmp_path):
    # Markers are free labels; terrain_surface_mesh does not declare that a
    # negative one means ground.
    mesh = _mesh(SPLIT_VERTICES, SPLIT_FACES)
    mesh.markers = np.array([-42, 42, -42, 42])

    package, artifact = _export(mesh, tmp_path / "pkg")

    [node] = _read_glb(package, artifact)[0].nodes
    assert node.mesh == 0 and not node.children


@pytest.mark.parametrize("markers", [None, ["a", "b"]], ids=["none", "strings"])
@pytest.mark.parametrize(
    "make",
    [_mesh, lambda: _city_mesh(VERTICES, FACES)],
    ids=["terrain-mesh", "city-mesh"],
)
def test_glb_refuses_markers_that_are_not_numbers_as_canonical_export_does(
    tmp_path, make, markers
):
    mesh = make()
    mesh.markers = markers

    with pytest.raises(ValueError, match="Mesh.markers must be a supported real"):
        _export(mesh, tmp_path / "pkg")
    assert not (tmp_path / "pkg").exists()


@pytest.mark.parametrize("dataset", ["city_surface_mesh", "city_flat_mesh"])
def test_glb_split_package_reloads_and_reexports_the_same_glb(tmp_path, dataset):
    mesh = _attach(_mesh(SPLIT_VERTICES, SPLIT_FACES), getattr(datasets, dataset))
    mesh.markers = SPLIT_MARKERS.copy()
    first_package, first = _export(mesh, tmp_path / "first")

    restored = load_model_package(tmp_path / "first")
    second_package, second = _export(restored, tmp_path / "second")

    assert restored.dataset_context.identity.name == dataset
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


def test_mesh_save_glb_does_not_split(tmp_path):
    mesh = Mesh(vertices=SPLIT_VERTICES, faces=SPLIT_FACES, markers=SPLIT_MARKERS)
    mesh.save(tmp_path / "model.glb")

    gltf = pygltflib.GLTF2.load(tmp_path / "model.glb")

    [node] = gltf.nodes
    assert node.mesh == 0 and not node.children
    assert len(gltf.meshes) == 1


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
    assert (artifact.format, artifact.media_type, artifact.data_kind) == (
        "glb",
        "model/gltf-binary",
        "mesh",
    )
    assert artifact.crs is None and artifact.bounds is None
    assert artifact.rendering is None
    assert type(artifact.placement) is MeshPlacement
    assert artifact.placement.crs == "EPSG:3006"
    assert package.manifest.warnings == []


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


def test_glb_buildings_keep_each_building_mesh(tmp_path):
    collection = _buildings()
    package, artifact = _export(collection, tmp_path / "pkg")

    _, root, parts = _read_parts(package, artifact)

    for building in collection.buildings:
        _, arrays = parts[building.id]
        restored = _restored(root, arrays)
        source = building.flatten_geometry(GeometryType.LOD1).mesh(
            weld=True, snap=0.005
        )
        triangles = restored[arrays["indices"].reshape(-1, 3)]
        assert triangles == pytest.approx(source.vertices[source.faces], abs=1e-3)
        assert restored[:, 2].min() == 3.0
        assert restored[:, 2].max() == 3.0 + HEIGHTS[building.id]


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
    [
        (_childless, _surface_series),
        (_later_part, _surface_series),
        (_later_part, _collection_series),
    ],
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
    "make",
    [_collection, lambda *buildings: _city(*buildings)],
    ids=["collection", "city"],
)
@pytest.mark.parametrize(
    "empty",
    [
        (GeometryType.LOD2,),
        (GeometryType.LOD3,),
        (GeometryType.LOD3, GeometryType.LOD2),
    ],
    ids=["lod2", "lod3", "lod3-and-lod2"],
)
@pytest.mark.parametrize("neighbour", [False, True], ids=["alone", "with-neighbour"])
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


def test_glb_buildings_placement_covers_every_building(tmp_path):
    package, artifact = _export(_buildings(), tmp_path / "pkg")

    gltf, root, parts = _read_parts(package, artifact)

    placement = artifact.placement
    assert placement.bounds == [319880.0, 6397880.0, 3.0, 319940.0, 6397960.0, 23.0]
    assert placement.origin == [319910.0, 6397920.0, 13.0]
    x, y, z = placement.origin
    assert root.translation == [x, z, -y]
    restored = np.vstack([_restored(root, arrays) for _, arrays in parts.values()])
    bounds = [*restored.min(axis=0), *restored.max(axis=0)]
    assert bounds == pytest.approx(placement.bounds, abs=1e-3)


def test_glb_buildings_without_surface_geometry_are_left_out(tmp_path):
    collection = _collection(
        _building("a"),
        _footprint_only("b"),
        _building("c", 319930.0),
        _footprint_only("d", 319950.0),
    )
    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, root, _ = _read_parts(package, artifact)

    assert [gltf.nodes[index].name for index in root.children] == ["a", "c"]
    warning = (
        "2 of 4 buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"
    )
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
    assert [building.id for building in restored.buildings] == ["a", "b", "c", "d"]


def test_glb_buildings_sit_on_their_geojson_footprints(tmp_path):
    collection = _buildings()
    package, artifact = _export(collection, tmp_path / "pkg")

    _, root, parts = _read_parts(package, artifact)

    features = collection.to_geojson(crs="EPSG:4326")["features"]
    assert [feature["id"] for feature in features] == ["c", "a", "b"]
    for feature in features:
        _, arrays = parts[feature["id"]]
        corners = np.unique(_restored(root, arrays)[:, :2].round(3), axis=0)
        lon, lat = TO_WGS84.transform(*corners.T)
        ring = feature["geometry"]["coordinates"][0]
        expected = sorted({tuple(position[:2]) for position in ring})
        assert np.array(sorted(zip(lon, lat, strict=True))) == pytest.approx(
            np.array(expected), abs=1e-9
        )


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_buildings_package_reloads_and_reexports(tmp_path, name):
    collection = _collection(_building("a", attributes=MIXED), _footprint_only("b"))
    first_package, first = _export(collection, tmp_path / f"first-{name}")

    restored = load_model_package(tmp_path / f"first-{name}")
    second_package, second = _export(restored, tmp_path / f"second-{name}")

    assert type(restored) is BuildingCollection
    assert [building.id for building in restored.buildings] == ["a", "b"]
    assert second.placement == first.placement
    assert second.sha256 == first.sha256
    # The restored context carries the warning; it is not repeated.
    assert len(first_package.manifest.warnings) == 1
    assert second_package.manifest.warnings == first_package.manifest.warnings


UNMESHED = " buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh"


@pytest.mark.parametrize(
    "heights", [(12.0,), (12.0, 20.0), (12.0, 20.0, 30.0)], ids=["1", "2", "3"]
)
def test_glb_buildings_take_their_most_detailed_lod(tmp_path, heights):
    building = _building("a", height=heights[0])
    for lod, height in zip(
        (GeometryType.LOD2, GeometryType.LOD3), heights[1:], strict=False
    ):
        block = _building("block", height=height).get_geometry(GeometryType.LOD1)
        building.add_geometry(block, lod)

    _, artifact = _export(_collection(building), tmp_path / "pkg")

    assert artifact.placement.bounds[5] == 3.0 + heights[-1]


def test_glb_buildings_with_an_empty_mesh_are_left_out(tmp_path):
    empty = Building(id="b")
    empty.add_geometry(MultiSurface(), GeometryType.LOD1)
    package, artifact = _export(_collection(_building("a"), empty), tmp_path / "pkg")

    gltf, root, _ = _read_parts(package, artifact)

    assert [gltf.nodes[index].name for index in root.children] == ["a"]
    assert package.manifest.warnings == [f"1 of 2{UNMESHED}"]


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
    "make",
    [_collection, lambda *buildings: _city(*buildings)],
    ids=["collection", "city"],
)
@pytest.mark.parametrize(
    "wall, counts",
    [(BOWTIE, "1 repaired, 0 left out"), (ZERO_AREA, "0 repaired, 1 left out")],
    ids=["bowtie", "zero-area"],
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


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_unmeshable_surface_notes_are_not_carried_over(tmp_path, name):
    first_package, _ = _export(
        _collection(_with_lod2(BOWTIE)), tmp_path / f"first-{name}"
    )

    restored = load_model_package(tmp_path / f"first-{name}")
    restored.buildings[0].add_geometry(
        _building("a").get_geometry(GeometryType.LOD1), GeometryType.LOD2
    )
    second_package, _ = _export(restored, tmp_path / f"second-{name}")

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
    MultiSurface; ``cleared`` ("footprint" or "surfaces") loses its srs."""
    footprint = Surface(
        vertices=_footprint(319880.0, 6397880.0), transform=Transform(srs="EPSG:3008")
    )
    building = building_from_footprint(footprint, 12.0, id="a")
    if cleared == "footprint":
        building.get_geometry(GeometryType.LOD0).transform.srs = ""
    if cleared == "surfaces":
        for surface in building.get_geometry(GeometryType.LOD1).surfaces:
            surface.transform.srs = ""
    return building


@pytest.mark.parametrize(
    "context_crs, cleared",
    [(["EPSG:3006"], None), ([], None), (["EPSG:3006"], "surfaces")],
    ids=["declared", "no-context-crs", "footprint-only"],
)
def test_glb_buildings_take_the_crs_their_geojson_resolves(
    tmp_path, context_crs, cleared
):
    collection = _collection(_declared_3008(cleared), crs=context_crs)

    _, artifact = _export(collection, tmp_path / "pkg")

    native = collection.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"
    ring = collection.to_geojson(crs="EPSG:4326")["features"][0]["geometry"]
    lon = [position[0] for position in ring["coordinates"][0]]
    west, _, east, _ = artifact.placement.bounds_wgs84
    assert [west, east] == pytest.approx([min(lon), max(lon)], abs=1e-6)


def test_glb_buildings_take_the_crs_declared_on_the_meshed_surfaces(tmp_path):
    # GeoJSON places the footprint, which declares nothing here, and with no
    # context CRS it raises; the GLB places the LOD1 surfaces, which declare.
    collection = _collection(_declared_3008("footprint"), crs=[])

    _, artifact = _export(collection, tmp_path / "pkg")

    assert artifact.placement.crs == "EPSG:3008"


def test_glb_buildings_mesh_semantic_surfaces_without_their_regions(tmp_path):
    plain = _collection(_building("a"), _building("b", 319930.0))
    semantic = _collection(_building("a"), _building("b", 319930.0))
    roof = SemanticRegion("urn:test:roof", indices=np.array([1]))
    semantic.buildings[1].get_geometry(GeometryType.LOD1).regions = [roof]

    _, first = _export(plain, tmp_path / "plain")
    _, second = _export(semantic, tmp_path / "semantic")

    assert second.sha256 == first.sha256


def test_glb_buildings_warning_replaces_an_earlier_count(tmp_path):
    _export(_collection(_building("a"), _footprint_only("b")), tmp_path / "first")
    restored = load_model_package(tmp_path / "first")
    assert restored.dataset_context.warnings == [f"1 of 2{UNMESHED}"]
    restored.buildings.append(_footprint_only("c", 319950.0))

    package, _ = _export(restored, tmp_path / "second")

    assert package.manifest.warnings == [f"2 of 3{UNMESHED}"]
    assert restored.dataset_context.warnings == [f"1 of 2{UNMESHED}"]


def _lowercase_collection():
    building = _building("a")
    for surface in building.get_geometry(GeometryType.LOD1).surfaces:
        surface.transform.srs = "epsg:3006"
    return _collection(building)


@pytest.mark.parametrize(
    "make",
    [lambda: _mesh(srs="epsg:3006"), _lowercase_collection],
    ids=["mesh", "buildings"],
)
def test_glb_placement_spells_the_crs_as_pyproj_does(tmp_path, make):
    _, artifact = _export(make(), tmp_path / "pkg")

    assert artifact.placement.crs == "EPSG:3006"


def _footprint_3008(id="l0"):
    building = _footprint_only(id)
    building.get_geometry(GeometryType.LOD0).transform.srs = "EPSG:3008"
    return building


def test_glb_buildings_take_the_crs_of_footprints_left_out(tmp_path):
    # "a" declares nothing; only the footprint of the left-out "l0" does.
    collection = _collection(_building("a"), _footprint_3008())

    _, artifact = _export(collection, tmp_path / "pkg")

    native = collection.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"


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


def test_glb_buildings_keep_an_unrelated_warning_that_ends_alike(tmp_path):
    upstream = f"upstream: 2{UNMESHED}"
    collection = _collection(_building("a"), _footprint_only("b"))
    collection.dataset_context.warnings = [upstream]

    package, _ = _export(collection, tmp_path / "pkg")

    assert package.manifest.warnings == [upstream, f"1 of 2{UNMESHED}"]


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


def _city(*buildings, terrain="mesh", crs=None, srs=""):
    """A City of ``buildings`` with a terrain: "mesh" (CITY_TERRAIN),
    "non-finite" (that mesh with an infinite vertex), "raster" (a raster
    only) or None; ``srs`` is the City's own declaration."""
    city = City(transform=Transform(srs=srs))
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


def test_glb_city_keeps_the_terrain_and_building_meshes(tmp_path):
    city = _full_city()
    package, artifact = _export(city, tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)

    terrain, group = _children(gltf, root)
    _, _, arrays = _read_glb(package, artifact, terrain.mesh)
    restored = _restored(root, arrays)
    triangles = restored[arrays["indices"].reshape(-1, 3)]
    assert triangles == pytest.approx(CITY_TERRAIN[FACES], abs=1e-3)
    for node, building in zip(_children(gltf, group), city.buildings, strict=True):
        _, _, arrays = _read_glb(package, artifact, node.mesh)
        restored = _restored(root, arrays)
        source = building.flatten_geometry(GeometryType.LOD1).mesh(
            weld=True, snap=0.005
        )
        triangles = restored[arrays["indices"].reshape(-1, 3)]
        assert triangles == pytest.approx(source.vertices[source.faces], abs=1e-3)


def test_glb_city_placement_covers_terrain_and_buildings(tmp_path):
    package, artifact = _export(_full_city(), tmp_path / "pkg")

    gltf, root = _read_tree(package, artifact)

    placement = artifact.placement
    assert placement.bounds == CITY_BOUNDS
    assert placement.origin == [319910.0, 6397920.0, 12.0]
    restored = np.vstack(
        [
            _restored(root, _read_glb(package, artifact, index)[2])
            for index in range(len(gltf.meshes))
        ]
    )
    bounds = [*restored.min(axis=0), *restored.max(axis=0)]
    assert bounds == pytest.approx(placement.bounds, abs=1e-3)


@pytest.mark.parametrize(
    "make, names, buildings, warnings",
    [
        (
            lambda: _city(_footprint_only("a"), _footprint_only("b", 319920.0)),
            ["terrain"],
            None,
            [f"2 of 2{UNMESHED}"],
        ),
        (lambda: _city(), ["terrain"], None, []),
        (
            lambda: _city(*_buildings().buildings, terrain=None),
            ["buildings"],
            ["c", "a", "b"],
            [],
        ),
        (
            lambda: _city(_building("a"), _footprint_only("b"), terrain="raster"),
            ["buildings"],
            ["a"],
            [f"1 of 2{UNMESHED}"],
        ),
    ],
    ids=["no-writable-building", "no-building", "no-terrain", "raster-terrain"],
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


def test_glb_city_takes_the_crs_its_geojson_resolves(tmp_path):
    city = _city(_declared_3008(), crs=["EPSG:3006"])

    _, artifact = _export(city, tmp_path / "pkg")

    native = city.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"


@pytest.mark.parametrize("declared", ["mesh", "object"])
def test_glb_city_takes_the_crs_declared_on_its_terrain(tmp_path, declared):
    city = _city(crs=["EPSG:3006"])
    terrain = city.terrain.mesh if declared == "mesh" else city.terrain
    terrain.transform.srs = "EPSG:3008"

    _, artifact = _export(city, tmp_path / "pkg")

    assert artifact.placement.crs == "EPSG:3008"


def _terrain_3006(city):
    city.terrain.mesh.transform.srs = "EPSG:3006"


def _terrain_object_3006(city):
    city.terrain.transform.srs = "EPSG:3006"


def _root_3006(city):
    city.transform.srs = "EPSG:3006"


@pytest.mark.parametrize(
    "declare, geojson_raises",
    [(_terrain_3006, False), (_terrain_object_3006, False), (_root_3006, True)],
    ids=["terrain-mesh", "terrain-object", "city"],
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


@pytest.mark.parametrize("meshed", [(), ("x",)], ids=["footprint-only", "with-lod1"])
@pytest.mark.parametrize(
    "declare, geojson_raises",
    [(_terrain_3006, False), (_root_3006, True)],
    ids=["terrain-mesh", "city"],
)
def test_glb_city_refuses_a_crs_conflict_with_a_footprint_left_out(
    tmp_path, declare, geojson_raises, meshed
):
    # "x" declares nothing; the footprint left out declares EPSG:3008.
    city = _city(_footprint_3008(), *(_building(id, 319930.0) for id in meshed))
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


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_city_package_reloads_and_reexports(tmp_path, name):
    city = _city(_building("a", attributes=MIXED), _footprint_only("b"))
    first_package, first = _export(city, tmp_path / f"first-{name}")

    restored = load_model_package(tmp_path / f"first-{name}")
    second_package, second = _export(restored, tmp_path / f"second-{name}")

    assert type(restored) is City
    assert [building.id for building in restored.buildings] == ["a", "b"]
    assert second.placement == first.placement
    assert second.sha256 == first.sha256
    assert first_package.manifest.warnings == [f"1 of 2{UNMESHED}"]
    assert second_package.manifest.warnings == first_package.manifest.warnings


@pytest.mark.parametrize("kind", ["City", "BuildingCollection"])
def test_glb_city_and_buildings_have_no_field_colouring(tmp_path, kind):
    model = _full_city() if kind == "City" else _buildings()
    if kind == "City":
        model.terrain.mesh.fields.append(
            Field(name="depth", values=np.arange(4.0), association="vertex")
        )

    package, artifact = _export(model, tmp_path / "pkg")

    assert artifact.rendering is None
    with pytest.raises(ValueError, match=f"a GLB of a {kind} has no Field colouring"):
        _export(model, tmp_path / "coloured", field="depth")


def test_glb_city_footprints_realization_is_refused(tmp_path, monkeypatch):
    # The Dataset's footprints, here with LOD1 too, are cleaned to LOD0 only.
    raw = City()
    raw.add_buildings([_building("a"), _building("b", 319930.0)])
    monkeypatch.setattr(
        "dtcc_core.datasets.city_footprints.prepare_footprint_city_from_bounds",
        lambda *args, **kwargs: raw,
    )
    city = CityFootprintsDataset()(bounds=(319870.0, 6397870.0, 319950.0, 6397970.0))
    assert len(city.buildings) == 2 and not city.has_terrain()

    with pytest.raises(ValueError, match="empty City"):
        _export(city, tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


def test_glb_city_without_its_removed_terrain_has_buildings_only(tmp_path):
    city = _full_city()
    city.remove_terrain()

    package, artifact = _export(city, tmp_path / "pkg")
    gltf, root = _read_tree(package, artifact)
    assert [node.name for node in _children(gltf, root)] == ["buildings"]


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
    "scale": 2.0 * np.eye(3),
    "reflection": np.diag([-1.0, 1.0, 1.0]),
}
# A flat triangle, counter-clockwise seen from above: it faces up.
UPWARD = np.array(
    [
        [319900.0, 6397900.0, 10.0],
        [319901.0, 6397900.0, 10.0],
        [319900.0, 6397901.0, 10.0],
    ]
)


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


@pytest.mark.parametrize("linear", LINEAR.values(), ids=LINEAR.keys())
def test_glb_upward_triangle_faces_up_under_the_root_transform(tmp_path, linear):
    mesh = _mesh(UPWARD, np.array([[0, 1, 2]]))
    mesh.transform.affine = _about_centre(linear)

    package, artifact = _export(mesh, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    assert _normals(arrays) == pytest.approx(np.array([[0.0, 1.0, 0.0]]), abs=1e-6)


@pytest.mark.parametrize("linear", LINEAR.values(), ids=LINEAR.keys())
def test_glb_split_terrain_faces_up_with_its_face_field(tmp_path, linear):
    values = np.array([1.0, 2.0, 3.0, 4.0])
    depth = Field(name="water_depth", unit="m", values=values, association="face")
    mesh = _with_fields(depth, mesh=_split_mesh())
    affine = _about_centre(linear)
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


@pytest.mark.parametrize("linear", LINEAR.values(), ids=LINEAR.keys())
def test_glb_city_terrain_and_roofs_face_up_under_the_root_transform(tmp_path, linear):
    city = _full_city()
    # Building "a" is meshed from a LOD2 block, the others from LOD1.
    [a] = [building for building in city.buildings if building.id == "a"]
    block = _building("block", height=20.0).get_geometry(GeometryType.LOD1)
    a.add_geometry(block, GeometryType.LOD2)
    city.transform.affine = _about_centre(linear)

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


@pytest.mark.parametrize("stored", [False, True], ids=["", "stored-normals"])
@pytest.mark.parametrize("linear", LINEAR.values(), ids=LINEAR.keys())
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
    city.transform.affine = _about_centre(linear)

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


UNUSED = np.array([[320500.0, 6398500.0, 100.0]])


def _with_unused_city(unused):
    city = _full_city()
    if unused:
        mesh = city.terrain.mesh
        mesh.vertices = np.vstack([mesh.vertices, UNUSED])
    return city


def _with_unused_mesh(unused, vertices=VERTICES, faces=FACES, markers=None):
    mesh = _mesh(np.vstack([vertices, UNUSED]) if unused else vertices, faces)
    if markers is not None:
        mesh.markers = markers
    return mesh


@pytest.mark.parametrize(
    "make",
    [
        _with_unused_city,
        lambda unused: _with_unused_mesh(
            unused, SPLIT_VERTICES, SPLIT_FACES, SPLIT_MARKERS
        ),
        _with_unused_mesh,
    ],
    ids=["city-terrain", "split-mesh", "plain-mesh"],
)
def test_glb_placement_bounds_leave_out_unused_vertices(tmp_path, make):
    _, plain = _export(make(False), tmp_path / "plain")
    package, artifact = _export(make(True), tmp_path / "unused")

    placement = artifact.placement
    assert placement.bounds == plain.placement.bounds
    assert placement.bounds_wgs84 == plain.placement.bounds_wgs84
    assert placement.origin == plain.placement.origin
    gltf, root = _read_tree(package, artifact)
    x, y, z = placement.origin
    assert root.translation == [x, z, -y]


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


def _far_split_mesh():
    drawn = np.vstack([TRIANGLE, TRIANGLE + [0.0, 0.0, 1.0]])
    mesh = _city_mesh(np.vstack([drawn, FAR]), np.array([[0, 1, 2], [3, 4, 5]]))
    mesh.markers = np.array([-1, 1])
    return mesh, drawn


def _far_field_mesh():
    mesh, drawn = _far_mesh()
    return _with_fields(_depth([1.0, 2.0, 3.0, 4.0]), mesh=mesh), drawn


def _far_city():
    city = _full_city()
    mesh = city.terrain.mesh
    mesh.vertices = np.vstack([mesh.vertices, FAR])
    buildings, _, _, _ = glb_module._glb_building_parts(city.buildings)
    return city, np.vstack([CITY_TERRAIN, buildings.vertices])


def _far_lines():
    # The far line's only segment touches a NaN value, so it is left out.
    lines = _streamlines(
        _line(TRIANGLE[:2], speed=[1.0, 2.0]),
        _line(np.vstack([FAR, FAR + 1.0]), speed=[np.nan, 3.0]),
    )
    return lines, TRIANGLE[:2]


@pytest.mark.parametrize(
    "make",
    [_far_mesh, _far_split_mesh, _far_field_mesh, _far_city, _far_lines],
    ids=["plain-mesh", "split-mesh", "vertex-field", "city-terrain", "lines"],
)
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


@pytest.mark.parametrize(
    "arrays, written",
    [
        ({}, {"POSITION"}),
        ({"intensity": INTENSITY}, {"POSITION", "_INTENSITY"}),
        ({"classification": CLASSES}, {"POSITION", "_CLASSIFICATION", "COLOR_0"}),
    ],
)
def test_glb_point_cloud_writes_only_the_arrays_it_has(tmp_path, arrays, written):
    package, artifact = _export(_cloud(**arrays), tmp_path / "pkg")

    _, _, read = _read_glb(package, artifact)

    assert set(read) == written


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


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_point_cloud_placement(tmp_path, name):
    cloud = _cloud(srs="epsg:3006", classification=CLASSES)
    package, artifact = _export(cloud, tmp_path / name)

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
    assert placement.origin == [319900.0, 6397905.0, 15.0]
    assert placement.bounds == BOUNDS
    expected = TO_WGS84.transform_bounds(BOUNDS[0], BOUNDS[1], BOUNDS[3], BOUNDS[4])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)
    if name == "pkg":
        gltf, root = _read_tree(package, artifact)
        x, y, z = placement.origin
        assert root.translation == [x, z, -y]


def test_glb_point_cloud_is_placed_with_its_root_transform_applied(tmp_path):
    cloud = _cloud(VERTICES - [319000.0, 6397000.0, 0.0])
    cloud.transform.affine[:3, 3] = [319000.0, 6397000.0, 0.0]

    package, artifact = _export(cloud, tmp_path / "pkg")

    assert artifact.placement.bounds == BOUNDS
    gltf, _, arrays = _read_glb(package, artifact)
    assert _restored(gltf.nodes[0], arrays) == pytest.approx(VERTICES, abs=1e-3)


def test_glb_point_cap_is_inclusive(tmp_path, monkeypatch):
    assert glb_module._GLB_POINT_CAP == 2_000_000
    monkeypatch.setattr(glb_module, "_GLB_POINT_CAP", len(VERTICES))

    _export(_cloud(), tmp_path / "at")
    with pytest.raises(ValueError, match="at most 4 points; this PointCloud has 5"):
        _export(_cloud(np.vstack([VERTICES, VERTICES[:1]])), tmp_path / "above")
    assert not (tmp_path / "above").exists()


@pytest.mark.filterwarnings("ignore:overflow encountered in cast")
@pytest.mark.parametrize(
    "arrays",
    [
        {"intensity": np.array([1.0, np.nan, 2.0, 3.0])},
        {"intensity": np.array([1.0, 1e39, 2.0, 3.0])},
        {"classification": CLASSES[:2]},
        {"classification": CLASSES[:, None]},
        {"classification": CLASSES.astype(object)},
    ],
    ids=["nan", "beyond-float32", "wrong-length", "two-dimensional", "object"],
)
def test_glb_point_cloud_refuses_malformed_arrays(tmp_path, arrays):
    with pytest.raises(ValueError):
        _export(_cloud(**arrays), tmp_path / "pkg")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("option", ["field", "colormap", "value_range", "unit"])
def test_glb_point_cloud_refuses_colour_options(tmp_path, option):
    value = {"value_range": (0.0, 1.0)}.get(option, "magma")

    with pytest.raises(
        ValueError, match=f"^{option} applies.*a GLB of a PointCloud has no Field"
    ):
        _export(_cloud(classification=CLASSES), tmp_path / "pkg", **{option: value})
    assert not any(tmp_path.iterdir())


def test_glb_point_cloud_buffer_views_are_four_byte_aligned(tmp_path):
    # Five points: an element of 1 or 2 bytes would leave a view unaligned.
    points = np.vstack([VERTICES, [[319900.0, 6397900.0, 11.0]]])
    cloud = _cloud(
        points,
        classification=np.append(CLASSES, 2),
        intensity=np.append(INTENSITY, 7),
    )
    package, artifact = _export(cloud, tmp_path / "pkg")

    gltf = pygltflib.GLTF2.load(package.path / artifact.path)

    # POSITION, _CLASSIFICATION, _INTENSITY and COLOR_0.
    assert len(gltf.bufferViews) == 4
    for view in gltf.bufferViews:
        assert view.byteOffset % 4 == 0 and view.byteLength % 4 == 0


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_point_cloud_package_reloads_and_reexports(tmp_path, name):
    cloud = _cloud(classification=CLASSES, intensity=INTENSITY)
    _, first = _export(cloud, tmp_path / f"first-{name}")

    restored = load_model_package(tmp_path / f"first-{name}")
    _, second = _export(restored, tmp_path / f"second-{name}")

    assert type(restored) is PointCloud
    assert np.array_equal(restored.points, VERTICES)
    assert second.placement == first.placement
    assert second.sha256 == first.sha256


# Streamlines

# Two lines spanning BOUNDS, of three and four vertices, and a one-vertex line
# outside BOUNDS that is too short to draw.
LINE_A = VERTICES[[0, 1, 2]]
LINE_B = np.vstack([[319890.0, 6397890.0, 11.0], VERTICES[[3, 0, 1]]])
SHORT = UNUSED
SPEED_A, SPEED_SHORT, SPEED_B = [1.0, 2.0, 3.0], [9.0], [4.0, 5.0, 6.0, 7.0]
SHORT_LINES = " streamlines have fewer than two vertices"
SMOKE_STREAMLINES = dict(
    product="streamlines",
    bounds=(319845.0, 6397785.0, 320095.0, 6398035.0),
    resolution=4,
    streamline_count=4,
    streamline_steps=20,
)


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


def _smoke_streamlines():
    return datasets.smoke(**SMOKE_STREAMLINES)


def _joined(collection, name):
    """The values of Field ``name`` over the lines of two or more vertices."""
    return np.vstack(
        [
            item.values.reshape(len(line.vertices), -1)
            for line in collection.lines
            if len(line.vertices) > 1
            for item in line.fields
            if item.name == name
        ]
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


@pytest.mark.parametrize("bad", [np.nan, np.inf])
@pytest.mark.parametrize(
    "a, b, pairs",
    [
        # A's three vertices are 0-2 and B's four 3-6; the short line is skipped.
        ("bad", None, [[1, 2], [3, 4], [4, 5], [5, 6]]),
        (None, 1, [[0, 1], [1, 2], [5, 6]]),
        (None, 3, [[0, 1], [1, 2], [3, 4], [4, 5]]),
    ],
    ids=["start", "middle", "end"],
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


# Six vertices along the diagonal of BOUNDS.
LONG = np.linspace(VERTICES[0], VERTICES[3], 6)


@pytest.mark.parametrize(
    "lines, pairs",
    [
        # (1, 2), (2, 3) and (3, 4) touch the two invalid values.
        ([(LONG, [1.0, 2.0, np.nan, np.inf, 5.0, 6.0])], [[0, 1], [4, 5]]),
        # The two-vertex line, vertices 3 and 4, has no valid segment.
        ([(LINE_A, SPEED_A), (VERTICES[[0, 3]], [np.nan, 4.0])], [[0, 1], [1, 2]]),
    ],
    ids=["adjacent", "two-vertex-line"],
)
def test_glb_streamline_invalid_values_leave_out_their_segments(tmp_path, lines, pairs):
    collection = _streamlines(*(_line(vertices, speed=s) for vertices, s in lines))
    speed = np.concatenate([s for _, s in lines])
    valid = np.isfinite(speed)

    package, artifact = _export(collection, tmp_path / "pkg")

    gltf, primitive, arrays = _read_glb(package, artifact)
    assert arrays["indices"].reshape(-1, 2).tolist() == pairs
    assert not np.isin(arrays["indices"], np.flatnonzero(~valid)).any()
    assert arrays["_SPEED"][:, 0].tolist() == np.where(valid, speed, 0.0).tolist()
    assert arrays["COLOR_0"][:, 3].tolist() == np.where(valid, 255, 0).tolist()
    assert primitive.material is None and not gltf.materials


def test_glb_streamline_vector_with_an_invalid_component_masks_the_vertex(tmp_path):
    velocity_b = np.arange(1.0, 13.0).reshape(4, 3)
    velocity_b[1, 2] = np.nan
    collection = _streamlines(
        _line(LINE_A, velocity=np.ones((3, 3))), _line(LINE_B, velocity=velocity_b)
    )

    package, artifact = _export(collection, tmp_path / "pkg", field="velocity")

    gltf, primitive, arrays = _read_glb(package, artifact)
    # B's second vertex is 4: (3, 4) and (4, 5) are left out.
    assert arrays["indices"].reshape(-1, 2).tolist() == [[0, 1], [1, 2], [5, 6]]
    assert arrays["_VELOCITY"][4].tolist() == [0.0, 0.0, 0.0]
    assert arrays["COLOR_0"][4].tolist() == [0, 0, 0, 0]
    assert np.delete(arrays["COLOR_0"][:, 3], 4).tolist() == [255] * 6
    assert primitive.material is None and not gltf.materials


def test_glb_streamline_placement_covers_the_segments_written(tmp_path):
    # B's second vertex (the top corner of BOUNDS) is invalid, which leaves
    # B's first vertex without a segment too; only LINE_A's box is drawn.
    package, artifact = _export(
        _speed_lines(b=[4.0, np.nan, 6.0, 7.0]), tmp_path / "pkg"
    )

    assert artifact.placement.bounds == [*LINE_A.min(axis=0), *LINE_A.max(axis=0)]
    # The origin, the root translation, is the centre of the drawn box.
    assert artifact.placement.origin == [319900.0, 6397905.0, 12.0]
    gltf, root = _read_tree(package, artifact)
    x, y, z = artifact.placement.origin
    assert root.translation == [x, z, -y]


def test_glb_streamlines_default_to_the_declared_field(tmp_path):
    collection = _smoke_streamlines()
    assert collection.field_names == ["velocity", "speed", "pressure"]

    package, artifact = _export(collection, tmp_path / "pkg")

    _, _, arrays = _read_glb(package, artifact)
    assert artifact.rendering.field == "speed"
    assert artifact.rendering.attribute == "_SPEED"
    assert set(arrays) == {"POSITION", "COLOR_0", "_SPEED", "indices"}
    assert arrays["_SPEED"] == pytest.approx(_joined(collection, "speed"))


def test_glb_streamlines_explicit_field_wins(tmp_path):
    collection = _smoke_streamlines()

    package, artifact = _export(collection, tmp_path / "pkg", field="pressure")

    _, _, arrays = _read_glb(package, artifact)
    assert artifact.rendering.attribute == "_PRESSURE"
    assert arrays["_PRESSURE"] == pytest.approx(_joined(collection, "pressure"))


def test_glb_streamline_vectors_take_the_mesh_frames(tmp_path):
    collection = _smoke_streamlines()
    velocity = _joined(collection, "velocity")

    whole, whole_artifact = _export(collection, tmp_path / "whole", field="velocity")
    gltf, primitive, arrays = _read_glb(whole, whole_artifact)
    assert gltf.accessors[primitive.attributes._VELOCITY].type == "VEC3"
    assert _model_frame(arrays["_VELOCITY"]) == pytest.approx(velocity, rel=1e-6)

    part, part_artifact = _export(collection, tmp_path / "part", field="velocity:u")
    gltf, primitive, arrays = _read_glb(part, part_artifact)
    assert gltf.accessors[primitive.attributes._VELOCITY_U].type == "SCALAR"
    assert arrays["_VELOCITY_U"][:, 0] == pytest.approx(velocity[:, 0], rel=1e-6)


@pytest.mark.parametrize("option", ["field", "colormap", "value_range", "unit"])
def test_glb_streamlines_without_fields_refuse_colour_options(tmp_path, option):
    value = {"value_range": (0.0, 1.0)}.get(option, "magma")
    collection = _streamlines(_line(LINE_A), _line(LINE_B))

    with pytest.raises(
        ValueError, match=f"^{option} applies.*this StreamlineCollection has none"
    ):
        _export(collection, tmp_path / "pkg", **{option: value})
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


def test_glb_streamlines_without_short_lines_have_no_warning(tmp_path):
    package, _ = _export(_smoke_streamlines(), tmp_path / "pkg")

    assert package.manifest.warnings == []


def _moved_line():
    line = _line(LINE_B)
    line.transform.affine[0, 3] = 100.0
    return _streamlines(_line(LINE_A), line)


@pytest.mark.parametrize(
    "make, options, message",
    [
        (lambda: _streamlines(), {}, "empty StreamlineCollection"),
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
            lambda: _streamlines(_line(LINE_A), crs=None, context_crs=[]),
            {},
            "source CRS",
        ),
        (
            lambda: _streamlines(_line(LINE_A), crs="EPSG:4326"),
            {},
            "projected CRS in metres, not 'EPSG:4326'",
        ),
        (
            lambda: _streamlines(_line(LINE_A), _line(LINE_B[:, :2])),
            {},
            r"3-D streamline vertices; line 1 has vertices of shape \(4, 2\)",
        ),
        (_moved_line, {}, "non-identity transform"),
        (
            lambda: _streamlines(
                _line(LINE_A, speed=SPEED_A), _line(LINE_B, pressure=SPEED_B)
            ),
            {},
            r"same Fields .* line 1 has \[\('pressure', 1, 'vertex', 'm/s'\)\]",
        ),
        (
            lambda: _streamlines(
                _line(LINE_A, speed=SPEED_A), _line(LINE_B, unit="km/h", speed=SPEED_B)
            ),
            {},
            "same Fields",
        ),
        (
            lambda: _streamlines(
                _line(LINE_A, speed=SPEED_A),
                _line(LINE_B, speed=np.column_stack([SPEED_B, SPEED_B])),
            ),
            {},
            "same Fields",
        ),
        (
            lambda: _streamlines(
                _line(LINE_A, speed=SPEED_A, pressure=SPEED_A),
                _line(LINE_B, pressure=SPEED_B, speed=SPEED_B),
            ),
            {"field": "speed"},
            r"same Fields .* line 1 has \[\('pressure'",
        ),
        (
            lambda: _streamlines(_line(LINE_A, speed=SPEED_A), _line(LINE_B)),
            {},
            r"same Fields .* line 1 has \[\], not \[\('speed'",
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
        (
            lambda: _streamlines(_line(LINE_A, speed=SPEED_A)),
            {"field": "pressure"},
            "StreamlineCollection has no field named 'pressure'",
        ),
        (
            lambda: _smoke_streamlines(),
            {"band": 1},
            'band applies to format="png", not "glb"',
        ),
    ],
)
def test_glb_streamlines_are_refused_before_writing(tmp_path, make, options, message):
    model = make()

    with pytest.raises(ValueError, match=message):
        _export(model, tmp_path / "pkg", **options)
    assert not any(tmp_path.iterdir())


def test_glb_streamlines_refuse_a_field_without_vertex_association(tmp_path):
    line_a, line_b = _line(LINE_A, speed=SPEED_A), _line(LINE_B, speed=SPEED_B)
    for line in (line_a, line_b):
        segments = np.ones(len(line.vertices) - 1)
        line.fields.append(Field(name="drop", values=segments, association="edge"))
    collection = _streamlines(line_a, line_b)

    with pytest.raises(ValueError, match="'edge'; a GLB takes a vertex Field"):
        _export(collection, tmp_path / "edge", field="drop")
    _, artifact = _export(collection, tmp_path / "vertex", field="speed")
    assert artifact.rendering.attribute == "_SPEED"


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_streamline_placement(tmp_path, name):
    collection = _speed_lines()
    collection.crs = "epsg:3006"
    package, artifact = _export(collection, tmp_path / name)

    assert (artifact.format, artifact.media_type, artifact.data_kind) == (
        "glb",
        "model/gltf-binary",
        "mesh",
    )
    assert artifact.crs is None and artifact.bounds is None
    placement = artifact.placement
    assert type(placement) is MeshPlacement
    assert placement.crs == "EPSG:3006"
    # The short line, outside BOUNDS, is not drawn and not covered.
    assert placement.bounds == BOUNDS
    assert placement.origin == [319900.0, 6397905.0, 15.0]
    expected = TO_WGS84.transform_bounds(BOUNDS[0], BOUNDS[1], BOUNDS[3], BOUNDS[4])
    assert placement.bounds_wgs84 == pytest.approx(expected, abs=1e-9)
    if name == "pkg":
        gltf, root = _read_tree(package, artifact)
        x, y, z = placement.origin
        assert root.translation == [x, z, -y]


def test_glb_streamlines_take_the_crs_their_geojson_resolves(tmp_path):
    line_a, line_b = _line(LINE_A), _line(LINE_B)
    line_b.transform.srs = "EPSG:3008"
    collection = _streamlines(line_a, line_b, crs=None, context_crs=["EPSG:3006"])

    _, artifact = _export(collection, tmp_path / "pkg")

    native = collection.to_geojson()
    assert artifact.placement.crs == native["crs"]["properties"]["name"] == "EPSG:3008"


def test_glb_streamline_buffer_views_are_four_byte_aligned(tmp_path):
    # Seven vertices: a vertex attribute of 1- or 2-byte scalars would leave
    # its view unaligned. The index type is pinned by the LINES test.
    package, artifact = _export(_speed_lines(a=[1.0, np.nan, 3.0]), tmp_path / "pkg")

    gltf = pygltflib.GLTF2.load(package.path / artifact.path)

    # Indices, POSITION, _SPEED and COLOR_0.
    assert len(gltf.bufferViews) == 4
    for view in gltf.bufferViews:
        assert view.byteOffset % 4 == 0 and view.byteLength % 4 == 0


@pytest.mark.parametrize("name", ["pkg", "pkg.dtccpkg"])
def test_glb_streamline_package_reloads_and_reexports(tmp_path, name):
    first_package, first = _export(_smoke_streamlines(), tmp_path / f"first-{name}")

    restored = load_model_package(tmp_path / f"first-{name}")
    second_package, second = _export(restored, tmp_path / f"second-{name}")

    assert type(restored) is StreamlineCollection
    assert second.rendering == first.rendering
    assert second.placement == first.placement
    assert second.sha256 == first.sha256
    assert second_package.manifest.warnings == first_package.manifest.warnings


# Warnings across exports


@pytest.mark.parametrize(
    "make, count",
    [
        (
            lambda: _collection(
                _building("a"), _building("c", 319930.0), _footprint_only("b")
            ),
            f"1 of 3{UNMESHED}",
        ),
        (lambda: _speed_lines(), f"1 of 3{SHORT_LINES}"),
    ],
    ids=["buildings", "streamlines"],
)
@pytest.mark.parametrize("fmt", [None, "geojson", "glb"])
def test_glb_count_is_left_out_of_later_exports(tmp_path, make, count, fmt):
    upstream = [f"upstream: 2{UNMESHED}", f"upstream: 2{SHORT_LINES}"]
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


@pytest.mark.parametrize("fmt", ["png", "tif"])
def test_raster_exports_leave_out_glb_counts(tmp_path, fmt):
    upstream = f"upstream: 2{UNMESHED}"
    raster = _attach(
        Raster(
            data=np.arange(4.0, dtype=np.float32).reshape(2, 2),
            georef=Affine.translation(319880.0, 6397900.0) * Affine.scale(10.0, -10.0),
            crs="EPSG:3006",
        )
    )
    raster.dataset_context.warnings = [
        upstream,
        f"1 of 3{UNMESHED}",
        f"1 of 3{SHORT_LINES}",
    ]

    package = raster.export(tmp_path / "pkg", canonical=True, format=fmt)

    assert package.manifest.warnings == [upstream]
