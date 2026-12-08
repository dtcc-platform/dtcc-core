"""Map-placed GLB artifacts in canonical packages."""

from __future__ import annotations

import json
import zipfile

import numpy as np
import pygltflib
import pytest
from pyproj import Transformer

import dtcc_core.datasets as datasets
from dtcc_core.datasets import attach_dataset_context, load_model_package
from dtcc_core.datasets.schema import (
    DatasetArtifact,
    DatasetManifest,
    MeshPlacement,
    RasterPlacement,
)
from dtcc_core.model import BuildingCollection, Mesh, PointCloud, VolumeMesh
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


def _export(model, path):
    package = model.export(path, canonical=True, format="glb")
    [derived] = [a for a in package.artifacts if a.role == "derived"]
    return package, derived


def _without_crs():
    mesh = _mesh(srs="")
    mesh.dataset_context.metadata.crs = []
    return mesh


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
            lambda: _attach(PointCloud(points=VERTICES), datasets.point_cloud),
            "not available for PointCloud",
        ),
        (
            lambda: _attach(BuildingCollection(), datasets.buildings),
            "not available for BuildingCollection",
        ),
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
    for artifact, kind in ((mesh, MeshPlacement), (raster, RasterPlacement)):
        text = artifact.model_dump_json()
        assert type(DatasetArtifact.model_validate_json(text).placement) is kind
        manifest = context.manifest(artifacts=[artifact])
        for strict in (False, True):
            restored = DatasetManifest.model_validate(
                json.loads(manifest.model_dump_json()), strict=strict
            )
            assert restored == manifest
            assert type(restored.artifacts[0].placement) is kind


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
