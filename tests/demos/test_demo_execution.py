"""Execute public examples with real plotting and meshing, without windows.

Live workflows are opt-in: ``pytest tests/demos --run-demos``. The small
synthetic height example also runs offline in the ordinary suite.
"""

import runpy
from pathlib import Path

import numpy as np
import pytest

from dtcc_core.model import City, Mesh, PointCloud, Raster, VolumeMesh
from dtcc_core.model.model import Model
from tests.demos.demo_inventory import WORKFLOW_DEMOS

REPO_ROOT = Path(__file__).resolve().parents[2]
DEMO_DIR = REPO_ROOT / "demos"


@pytest.fixture
def preview_without_windows(monkeypatch, tmp_path):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    monkeypatch.setattr(Model, "view", lambda *args, **kwargs: None)
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: None)
    monkeypatch.chdir(REPO_ROOT)
    # IO registers concrete save methods lazily; capture them before patching.
    import dtcc_core.io  # noqa: F401  (side effect: registers save methods)

    for cls in (City, Mesh, VolumeMesh, PointCloud, Raster):
        save = cls.save

        def save_in_temporary_directory(model, path, *args, _save=save, **kwargs):
            return _save(model, tmp_path / path, *args, **kwargs)

        monkeypatch.setattr(cls, "save", save_in_temporary_directory)
    yield tmp_path
    plt.close("all")


@pytest.mark.demo
@pytest.mark.parametrize(
    "demo_name",
    WORKFLOW_DEMOS
    + (
        "dataset_city_surface_mesh.py",
        "dataset_city_flat_mesh.py",
        "dataset_city.py",
        "dataset_weather_forecast.py",
        "dataset_healthcare_facilities.py",
    ),
)
def test_demo_executes_cleanly(demo_name, preview_without_windows):
    result = runpy.run_path(str(DEMO_DIR / demo_name), run_name="__main__")
    if demo_name in ("dataset_city.py", "create_cityjson.py"):
        buildings = result["city"].buildings
        assert buildings and all(
            b.lod2 is not None or b.lod1 is not None for b in buildings
        )
        lod2 = [b.lod2 for b in buildings if b.lod2 is not None]
        assert lod2, "The LOD2 demo must reconstruct roofs, not only fall back to LOD1"
        assert any(
            0.01 < abs(s.calculate_normal()[2]) < 0.99 for g in lod2 for s in g.surfaces
        )
        if demo_name == "create_cityjson.py":
            from dtcc_core.io import load_city

            loaded = load_city(preview_without_windows / "output/city.city.json")
            assert len(loaded.buildings) == len(buildings)
            assert sum(b.lod2 is not None for b in loaded.buildings) == len(lod2)
    elif demo_name == "car_travel_time.py":
        _check_car_travel_time_demo(result)
    elif demo_name == "dataset_healthcare_facilities.py":
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        city, ax = result["city"], result["ax"]
        lod2 = [
            building.lod2 for building in city.buildings if building.lod2 is not None
        ]
        assert lod2 and any(
            0.01 < abs(surface.calculate_normal()[2]) < 0.99
            for building in lod2
            for surface in building.surfaces
        )
        assert any(isinstance(layer, Poly3DCollection) for layer in ax.collections)
        sites = result["facilities"].facilities()
        assert sites and len(ax.lines) == len(sites)
        for site, line in zip(sites, ax.lines, strict=True):
            point = site.get_geometry(id="location")
            assert site.attributes["facility_type"] == result["facility_type"]
            assert line.get_label() == site.attributes["name"]
            assert line.get_marker() == "P" and line.get_markevery() == [1]
            x, y, z = line.get_data_3d()
            assert tuple(x) == (point.x, point.x)
            assert tuple(y) == (point.y, point.y)
            assert z[0] == pytest.approx(
                city.terrain.raster.get_value(point.x, point.y)
            )
            assert z[1] > z[0]
    elif demo_name == "build_cityjson_surface_mesh.py":
        mesh = result["mesh"]
        assert len(mesh.faces) and np.isfinite(mesh.vertices).all()
        xyz = mesh.vertices[mesh.faces]
        normals = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
        area2 = np.linalg.norm(normals, axis=1)
        assert np.all(area2 > 0)
        vertical_fraction = abs(normals[:, 2]) / area2
        assert np.any((vertical_fraction > 0.01) & (vertical_fraction < 0.99))
        assert (
            preview_without_windows / "output/cityjson_lod2_surface_mesh.vtu"
        ).exists()


def _check_car_travel_time_demo(result):
    roads = result["roads"]
    indices, seconds = result["destination_indices"], result["seconds"]
    assert len(roads.edges) > 0 and "osm_way_id" in roads.attributes
    assert len(indices) == len(seconds) == len(result["starts"])
    assert np.any(indices >= 0)
    np.testing.assert_array_equal(np.isfinite(seconds), indices >= 0)
    collections = result["ax"].collections[1:]
    markers = [artist for artist in collections if not hasattr(artist, "get_segments")]
    assert len(markers) == len(indices) + len(result["destinations"])
    drawn = [
        artist.get_segments()
        for artist in collections
        if hasattr(artist, "get_segments")
    ]
    paths = [path for path in result["paths"] if path]
    assert paths and len(drawn) == len(paths)
    for drawn_segments, path in zip(drawn, paths, strict=True):
        for drawn_segment, piece in zip(drawn_segments, path, strict=True):
            np.testing.assert_allclose(drawn_segment, piece)


def test_height_demo_keeps_three_roofs_in_one_block(preview_without_windows):
    result = runpy.run_path(str(DEMO_DIR / "build_lod1_buildings.py"))
    assert len(result["city"].buildings) == 3
    assert len(result["cleaned"].buildings) == 1
    parts = result["cleaned"].buildings[0].building_parts
    assert sorted(part.estimated_height for part in parts) == [8, 12, 16]
    assert all(part.lod1 is not None for part in parts)
    assert sorted(part.lod1.zmax for part in parts) == [8, 12, 16]
    shell = result["shell"]
    z = shell.vertices[shell.faces][:, :, 2]
    horizontal = z.max(axis=1) == z.min(axis=1)
    assert sorted(set(z[horizontal, 0])) == [0, 8, 12, 16]


def test_courtyard_demo_preserves_the_hole_in_the_extruded_mesh(
    preview_without_windows,
):
    from shapely.geometry import Polygon

    result = runpy.run_path(str(DEMO_DIR / "building_from_footprint.py"))
    building, mesh = result["building"], result["mesh"]
    assert len(building.lod0.holes) == 1
    courtyard = Polygon(building.lod0.holes[0][:, :2])
    assert (mesh.vertices[:, 2].min(), mesh.vertices[:, 2].max()) == (2, 12)
    for vertices in mesh.vertices[mesh.faces]:
        if np.all(vertices[:, 2] == 12):
            assert Polygon(vertices[:, :2]).intersection(
                courtyard
            ).area == pytest.approx(0, abs=1e-10)
    assert len(result["fig"].axes) == 2


def test_prism_demo_preserves_volume_and_displays_only_rebuilt_parts(
    preview_without_windows,
):
    from tests.builder.test_footprints_from_lod1 import _volume

    result = runpy.run_path(str(DEMO_DIR / "footprints_from_lod1.py"))
    assert _volume(result["city"].buildings) == pytest.approx(3264)
    assert _volume(result["cleaned"].buildings) == pytest.approx(3264)
    assert sorted(p.lod1.zmax for p in result["parts"]) == [6, 30]
    assert [
        b.lod0.to_polygon(simplify=0).area for b in result["derived"].buildings
    ] == [
        364,
        36,
    ]
    assert len(result["fig"].axes) == 3
    assert len(result["rebuilt"].collections) == 2
    assert [text.get_text() for text in result["plan"].texts] == ["6 m", "30 m"]
