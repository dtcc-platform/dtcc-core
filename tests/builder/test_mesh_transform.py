"""Meshing a Surface or MultiSurface keeps the source's transform and SRS."""

import numpy as np
import pytest

import dtcc_core.builder  # noqa: F401  registers Surface.mesh / MultiSurface.mesh
from dtcc_core.builder.meshing import (
    mesh_multisurface,
    mesh_multisurfaces,
    mesh_surface,
)
from dtcc_core.builder.meshing.backends import available_2d_meshers
from dtcc_core.model import MultiSurface, Surface

ORIGIN = np.array([319000.0, 6399000.0, 0.0])

MESHERS = available_2d_meshers()


def _square(offset=(0.0, 0.0, 0.0)):
    vertices = np.array(
        [[0, 0, 5], [10, 0, 5], [10, 10, 5], [0, 10, 5]], dtype=np.float64
    )
    return Surface(vertices=vertices + np.asarray(offset))


def _frame(geometry, case):
    """Return world-space origin of the local square for ``case``."""
    if case == "identity":
        # Vertices already in world coordinates, transform left as identity.
        return ORIGIN
    geometry.transform.affine[:3, 3] = ORIGIN
    if case == "crs":
        geometry.transform.srs = "EPSG:3006"
    return ORIGIN


def _make_surface(case):
    s = _square(ORIGIN if case == "identity" else (0.0, 0.0, 0.0))
    return s, _frame(s, case)


def _make_multisurface(case):
    offset = ORIGIN if case == "identity" else (0.0, 0.0, 0.0)
    ms = MultiSurface(surfaces=[_square(offset), _square(np.add(offset, (10, 0, 0)))])
    return ms, _frame(ms, case)


def _assert_keeps_frame(mesh, source, world_origin, width):
    assert len(mesh.faces) > 0
    assert mesh.transform.srs == source.transform.srs
    np.testing.assert_array_equal(mesh.transform.affine, source.transform.affine)
    assert mesh.transform is not source.transform
    assert mesh.transform.affine is not source.transform.affine
    world = mesh.vertices + mesh.transform.affine[:3, 3]
    np.testing.assert_allclose(world[:, 0].min(), world_origin[0])
    np.testing.assert_allclose(world[:, 0].max(), world_origin[0] + width)
    np.testing.assert_allclose(world[:, 1].min(), world_origin[1])
    np.testing.assert_allclose(world[:, 1].max(), world_origin[1] + 10)


CASES = ["identity", "translated", "crs"]


@pytest.mark.parametrize("mesher", MESHERS)
@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("clean", [False, True])
def test_mesh_surface_keeps_transform(case, mesher, clean):
    s, world_origin = _make_surface(case)
    mesh = mesh_surface(s, clean=clean, mesher=mesher)
    _assert_keeps_frame(mesh, s, world_origin, 10)


@pytest.mark.parametrize("mesher", MESHERS)
@pytest.mark.parametrize("case", CASES)
def test_surface_mesh_method_keeps_transform(case, mesher):
    s, world_origin = _make_surface(case)
    _assert_keeps_frame(s.mesh(mesher=mesher), s, world_origin, 10)


@pytest.mark.parametrize("mesher", MESHERS)
@pytest.mark.parametrize("case", CASES)
def test_mesh_multisurface_keeps_transform(case, mesher):
    ms, world_origin = _make_multisurface(case)
    mesh = mesh_multisurface(ms, mesher=mesher)
    _assert_keeps_frame(mesh, ms, world_origin, 20)


@pytest.mark.parametrize("mesher", MESHERS)
@pytest.mark.parametrize("case", CASES)
def test_multisurface_mesh_method_keeps_transform(case, mesher):
    ms, world_origin = _make_multisurface(case)
    _assert_keeps_frame(ms.mesh(mesher=mesher), ms, world_origin, 20)


@pytest.mark.parametrize("mesher", MESHERS)
def test_mesh_multisurfaces_keeps_each_transform(mesher):
    sources = [_make_multisurface(case) for case in CASES]
    meshes = mesh_multisurfaces([ms for ms, _ in sources], mesher=mesher)
    assert len(meshes) == len(sources)
    for mesh, (ms, world_origin) in zip(meshes, sources, strict=True):
        _assert_keeps_frame(mesh, ms, world_origin, 20)


@pytest.mark.parametrize("mesher", MESHERS)
def test_empty_multisurface_mesh_keeps_transform(mesher):
    ms = MultiSurface(surfaces=[])
    _frame(ms, "crs")
    mesh = mesh_multisurface(ms, mesher=mesher)
    assert len(mesh.faces) == 0
    assert mesh.transform.srs == "EPSG:3006"
    np.testing.assert_array_equal(mesh.transform.affine, ms.transform.affine)
    assert mesh.transform is not ms.transform


@pytest.fixture
def stub_builder_backend(monkeypatch):
    """Route meshing through the native-builder path without Triangle built in.

    The stub returns a local mesh with the same footprint as the source, so
    only the Python code that wraps the builder is exercised.
    """
    from types import SimpleNamespace

    from dtcc_core.builder.meshing import meshing
    from dtcc_core.model import Mesh

    def local_mesh(geometry):
        surfaces = getattr(geometry, "surfaces", [geometry])
        vertices = np.concatenate([s.vertices for s in surfaces])
        faces = np.array(
            [[i, i + 1, i + 2] for i in range(0, len(vertices), 4)], dtype=np.int64
        )
        return Mesh(vertices=vertices, faces=faces)

    monkeypatch.setattr(meshing, "resolve_2d_mesher", lambda mesher: "triangle")
    monkeypatch.setattr(meshing, "create_builder_surface", lambda s: s)
    monkeypatch.setattr(meshing, "create_builder_multisurface", lambda ms: ms)
    monkeypatch.setattr(meshing, "builder_mesh_to_mesh", local_mesh)
    monkeypatch.setattr(
        meshing,
        "_dtcc_builder",
        SimpleNamespace(
            mesh_surface=lambda s, *args: s,
            mesh_multisurface=lambda ms, *args: ms,
            mesh_multisurfaces=lambda items, *args: list(items),
        ),
    )


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("clean", [False, True])
def test_builder_path_keeps_transform(stub_builder_backend, case, clean):
    s, world_origin = _make_surface(case)
    _assert_keeps_frame(mesh_surface(s, clean=clean), s, world_origin, 10)

    ms, world_origin = _make_multisurface(case)
    _assert_keeps_frame(mesh_multisurface(ms), ms, world_origin, 20)

    sources = [_make_multisurface(c) for c in CASES]
    meshes = mesh_multisurfaces([m for m, _ in sources])
    for mesh, (source, origin) in zip(meshes, sources, strict=True):
        _assert_keeps_frame(mesh, source, origin, 20)
