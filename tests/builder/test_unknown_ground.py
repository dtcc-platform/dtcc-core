"""Buildings where the terrain has no value get no made-up ground height."""

import numpy as np
import pytest
from affine import Affine
from shapely.geometry import Point, Polygon, box
from shapely.ops import unary_union

from dtcc_core import io
from dtcc_core.builder import (
    build_building_shell,
    build_city_flat_mesh,
    build_city_surface_mesh,
    build_city_volume_mesh,
    build_lod1_buildings,
    build_lod2_buildings,
    building_from_footprint,
    clean_footprints,
    compute_building_heights,
    set_building_heights_from_attribute,
)
from dtcc_core.builder.cleaning.clean import (
    cleaning_record,
    regions_from_cleaned_city,
)
from dtcc_core.builder.geometry_builders import buildings as buildings_module
from dtcc_core.builder.geometry_builders import lod2 as lod2_module
from dtcc_core.builder.meshing.tetgen import is_tetgen_available
from dtcc_core.model import City, GeometryType, PointCloud, Raster

ON_TERRAIN = box(24, 4, 32, 12)
UNCOVERED = {
    "nodata": box(1, 31, 9, 39),
    "left": box(-12, 10, -4, 18),
    "top": box(20, 44, 28, 52),
    "right": box(44, 10, 52, 18),
    "bottom": box(20, -12, 28, -4),
}
every_uncovered = pytest.mark.parametrize(
    "uncovered", UNCOVERED.values(), ids=UNCOVERED.keys()
)


def terrain():
    """40 m x 40 m at 20 m, with a nodata patch in the upper left corner."""
    data = np.full((20, 20), 20.0)
    data[:5, :5] = -9999
    return Raster(
        data=data, nodata=-9999, crs="EPSG:3006", georef=Affine(2, 0, 0, 0, -2, 40)
    )


def roof_points(polygon, z=28.0):
    xmin, ymin, xmax, ymax = polygon.bounds
    x, y = np.meshgrid(
        np.linspace(xmin + 0.25, xmax - 0.25, 16),
        np.linspace(ymin + 0.25, ymax - 0.25, 16),
    )
    return np.column_stack([x.ravel(), y.ravel(), np.full(x.size, z)])


def pair(uncovered, points=False):
    result = [
        building_from_footprint(ON_TERRAIN, height=8, id="covered"),
        building_from_footprint(uncovered, height=8, id="uncovered"),
    ]
    if points:
        for building, polygon in zip(result, (ON_TERRAIN, uncovered), strict=True):
            building.add_geometry(
                PointCloud(points=roof_points(polygon)), GeometryType.POINT_CLOUD
            )
    return result


def city_with(buildings):
    city = City()
    city.add_terrain(terrain())
    city.add_buildings(buildings)
    return city


def by_id(buildings):
    return {building.id: building for building in buildings}


def assert_covered(building):
    assert building.attributes["ground_height"] == 20
    assert building.estimated_height == 8
    assert building.lod0.zmax == 28


def assert_unknown(building, footprint_z=8):
    assert building.attributes["ground_height"] is None
    assert building.estimated_height is None
    assert building.measured_height == 8
    assert building.lod0.zmax == footprint_z
    assert building.lod1 is None and building.lod2 is None


@pytest.fixture
def warnings(monkeypatch):
    messages = []
    monkeypatch.setattr(buildings_module, "warning", messages.append)
    return messages


@every_uncovered
def test_city_lod1_from_attribute_skips_uncovered_building(uncovered, warnings):
    city = city_with(pair(uncovered))

    city.build_lod1_buildings(calculate_heights=False)

    result = by_id(city.buildings)
    assert_covered(result["covered"])
    assert result["covered"].lod1.bounds.zmin == 20
    assert result["covered"].lod1.bounds.zmax == 28
    assert_unknown(result["uncovered"])
    assert warnings == [
        "1 building(s) have an unknown ground height and get no estimated height: "
        "uncovered",
        "1 building(s) have an unknown ground height and get no new LOD1 geometry: "
        "uncovered",
    ]


@every_uncovered
@pytest.mark.parametrize("lod", [1, 2])
def test_city_from_point_cloud_skips_uncovered_building(uncovered, lod, warnings):
    city = city_with(pair(uncovered))
    city.add_point_cloud(
        PointCloud(points=np.vstack([roof_points(ON_TERRAIN), roof_points(uncovered)]))
    )

    if lod == 1:
        city.build_lod1_buildings()
    else:
        city.build_lod2_buildings()

    result = by_id(city.buildings)
    assert_covered(result["covered"])
    geometry = result["covered"].lod1 if lod == 1 else result["covered"].lod2
    assert (geometry.bounds.zmin, geometry.bounds.zmax) == pytest.approx((20, 28))
    assert_unknown(result["uncovered"])
    assert len(warnings) == 2
    assert all(message.endswith(": uncovered") for message in warnings)


@every_uncovered
@pytest.mark.parametrize("strategy", ["centroid", "vertex"])
def test_heights_from_attribute_on_each_side(uncovered, strategy):
    covered, other = set_building_heights_from_attribute(
        pair(uncovered), terrain(), ground_height_strategy=strategy
    )
    assert_covered(covered)
    assert_unknown(other)


@every_uncovered
def test_heights_from_points_on_each_side(uncovered):
    covered, other = compute_building_heights(
        pair(uncovered, points=True), terrain(), overwrite=True
    )
    assert_covered(covered)
    assert_unknown(other)


@pytest.mark.parametrize("default", [0, 5.0])
@pytest.mark.parametrize("calculate_heights", [False, True])
def test_default_ground_of_the_caller_is_used(default, calculate_heights, warnings):
    uncovered = UNCOVERED["right"]
    city = city_with(pair(uncovered))
    city.add_point_cloud(
        PointCloud(
            points=np.vstack(
                [roof_points(ON_TERRAIN), roof_points(uncovered, z=default + 8)]
            )
        )
    )

    city.build_lod1_buildings(
        default_ground_height=default, calculate_heights=calculate_heights
    )

    result = by_id(city.buildings)
    assert_covered(result["covered"])
    assert result["uncovered"].attributes["ground_height"] == default
    assert result["uncovered"].estimated_height == 8
    bounds = result["uncovered"].lod1.bounds
    assert (bounds.zmin, bounds.zmax) == (default, default + 8)
    assert warnings == []


@pytest.mark.parametrize("default", [0, 5.0])
def test_default_ground_reaches_lod2(default):
    building = pair(UNCOVERED["left"], points=True)[1]
    building.attributes["ground_height"] = None

    build_lod2_buildings([building], default_ground_height=default)

    assert building.lod2.bounds.zmin == default


def test_always_use_default_without_a_default_stands_at_zero():
    city = city_with(pair(UNCOVERED["right"]))
    city.build_lod1_buildings(calculate_heights=False, always_use_default=True)
    assert [b.lod1.bounds.zmin for b in city.buildings] == [0, 0]


def test_building_that_never_had_a_ground_stands_at_zero():
    without, unknown = pair(UNCOVERED["left"])
    del without.attributes["ground_height"]
    unknown.attributes["ground_height"] = None

    build_lod1_buildings([without, unknown])

    assert without.lod1.bounds.zmin == 0
    assert unknown.lod1 is None
    assert "ground_height" not in without.attributes


@pytest.mark.parametrize("method", ["catalogue", "ransac"])
def test_lod2_skips_unknown_ground(method, warnings, monkeypatch):
    monkeypatch.setattr(lod2_module, "info", lambda message: None)
    covered, unknown = pair(UNCOVERED["left"], points=True)
    covered.attributes["ground_height"] = 20.0
    unknown.attributes["ground_height"] = None

    build_lod2_buildings([covered, unknown], lod2_method=method, log_rejections=True)

    assert (covered.lod2 or covered.lod1).bounds.zmin == 20
    assert unknown.lod1 is None and unknown.lod2 is None
    assert warnings == [
        "1 building(s) have an unknown ground height and get no new LOD1 or LOD2 "
        "geometry: uncovered"
    ]


@pytest.mark.parametrize("rebuild", [False, True])
def test_shape_built_on_an_earlier_ground_is_removed(rebuild):
    building = pair(UNCOVERED["right"])[1]
    build_lod1_buildings([building])
    assert building.lod1 is not None

    set_building_heights_from_attribute([building], terrain())
    build_lod1_buildings([building], rebuild=rebuild)

    assert_unknown(building)


def test_estimate_used_as_the_source_attribute_is_kept():
    building = pair(UNCOVERED["right"])[1]
    building.estimated_height = 6.0

    set_building_heights_from_attribute(
        [building], terrain(), height_attribute="estimated_height"
    )

    assert building.attributes["ground_height"] is None
    assert building.estimated_height == 6


def test_existing_roof_is_kept_without_overwrite():
    building = pair(UNCOVERED["right"], points=True)[1]
    building.estimated_height = 6.0

    compute_building_heights([building], terrain(), overwrite=False)

    assert building.attributes["ground_height"] is None
    assert building.estimated_height == 6 and building.lod0.zmax == 8


def merged_block(grounds, roofs=(28, 8)):
    """A cleaned block of two touching buildings, "a" on the terrain and "b"
    past its right edge."""
    sources = []
    for id, polygon, ground, roof in zip(
        "ab", (box(30, 10, 40, 20), box(40, 10, 50, 20)), grounds, roofs, strict=True
    ):
        building = building_from_footprint(polygon, height=8, id=id)
        building.attributes["ground_height"] = ground
        building.remove_geometry(GeometryType.LOD1)
        building.lod0.set_z(roof)
        sources.append(building)
    (block,) = clean_footprints(sources, min_building_detail=0.1)
    assert len(block.building_parts) == 2
    return block


def test_merged_building_takes_the_known_ground():
    block = merged_block([20.0, None])
    assert block.attributes["ground_height"] == 20

    set_building_heights_from_attribute([block], terrain())
    build_lod1_buildings([block])

    parts = by_id(block.building_parts)
    assert block.attributes["ground_height"] == 20
    assert block.estimated_height == 8 and block.lod0.zmax == 28
    assert parts["a"].lod1.bounds.zmin == 20 and parts["a"].lod1.bounds.zmax == 28
    assert parts["b"].attributes["ground_height"] is None
    assert parts["b"].estimated_height is None and parts["b"].lod1 is None


def test_roof_of_merged_building_ignores_part_without_ground():
    # The terrain lies below 0, the level of a footprint without a roof.
    low = terrain()
    low.data[:] = -50
    block = merged_block([-50.0, None], roofs=(-42, 0))

    set_building_heights_from_attribute([block], low)

    assert block.lod0.zmax == -42


def test_merged_building_without_known_ground_has_none(warnings):
    block = merged_block([None, None])
    assert block.attributes["ground_height"] is None
    assert block.estimated_height is None

    nowhere = terrain()
    nowhere.data[:] = nowhere.nodata
    set_building_heights_from_attribute([block], nowhere)
    build_lod1_buildings([block])
    build_lod2_buildings([block])

    assert block.attributes["ground_height"] is None
    assert block.estimated_height is None
    for obj in [block, *block.building_parts]:
        assert obj.lod1 is None and obj.lod2 is None
    assert warnings[0].endswith("no estimated height: a, b")


def test_merged_building_loses_an_earlier_ground():
    block = merged_block([20.0, 20.0])
    nowhere = terrain()
    nowhere.data[:] = nowhere.nodata

    set_building_heights_from_attribute([block], nowhere)

    assert block.attributes["ground_height"] is None
    assert block.estimated_height is None


def test_shell_needs_a_base_when_the_ground_is_unknown():
    building = pair(UNCOVERED["right"])[1]
    building.attributes["ground_height"] = None

    with pytest.raises(ValueError, match="ground height of building uncovered"):
        build_building_shell(building)

    assert build_building_shell(building, base_z=0).bounds.zmin == 0
    del building.attributes["ground_height"]
    assert build_building_shell(building).bounds.zmin == 0


def test_unknown_ground_survives_saving(tmp_path):
    city = city_with(pair(UNCOVERED["nodata"]))
    city.build_lod1_buildings(calculate_heights=False)
    city.save(tmp_path / "city.dtcc")

    restored = by_id(io.load_city(tmp_path / "city.dtcc").buildings)

    assert_covered(restored["covered"])
    assert_unknown(restored["uncovered"])


@pytest.mark.parametrize("level", [20.0, -50.0])
@pytest.mark.parametrize("reuse", [False, True])
def test_merging_after_heights_ignores_part_without_ground(level, reuse):
    ground = terrain()
    ground.data[:] = level
    city = City()
    city.add_terrain(ground)
    city.add_buildings(
        [
            building_from_footprint(box(30, 10, 40, 20), height=8, id="a"),
            building_from_footprint(box(40, 10, 50, 20), height=50, id="b"),
        ]
    )
    city.build_lod1_buildings(calculate_heights=False)

    cleaned = city.clean_footprints(min_building_detail=0.1)

    (block,) = cleaned.buildings
    assert block.attributes["ground_height"] == level
    assert block.estimated_height == 8 and block.lod0.zmax == level + 8
    if reuse:
        regions = regions_from_cleaned_city(
            cleaned, cleaning_record(cleaned, min_building_detail=0.1)
        )
        assert regions.output_height == [8]
        assert regions.output_roof_z == [level + 8]


def test_merged_building_keeps_the_estimate_its_parts_keep():
    block = merged_block([None, None])
    for part in block.building_parts:
        part.estimated_height = 6.0
    nowhere = terrain()
    nowhere.data[:] = nowhere.nodata

    set_building_heights_from_attribute(
        [block], nowhere, height_attribute="estimated_height"
    )

    assert [part.estimated_height for part in block.building_parts] == [6, 6]
    assert block.estimated_height == 6


def test_supplied_lod1_is_kept_and_built_lod1_is_not():
    supplied, built = pair(UNCOVERED["left"])
    for building in (supplied, built):
        building.attributes["ground_height"] = None
        build_lod1_buildings([building], default_ground_height=0)
    del supplied.attributes["lod1_extrusion"]

    build_lod1_buildings([supplied, built])

    assert supplied.lod1 is not None
    assert built.lod1 is None


@pytest.mark.parametrize("default", [0, 5.0])
def test_city_point_cloud_methods_take_a_default_ground(default):
    uncovered = UNCOVERED["right"]
    points = PointCloud(points=roof_points(uncovered, z=default + 8))
    for method in ("building_heights_from_pointcloud", "build_lod2_buildings"):
        city = city_with(pair(uncovered)[1:])
        city.add_point_cloud(points)
        getattr(city, method)(default_ground_height=default)
        (building,) = city.buildings
        assert building.attributes["ground_height"] == default
        assert building.estimated_height == 8


ACROSS = {
    "left": (box(-8, 10, 2, 18), box(2, 10, 12, 18)),
    "top": (box(20, 38, 28, 48), box(20, 28, 28, 38)),
    "right": (box(38, 10, 48, 18), box(28, 10, 38, 18)),
    "bottom": (box(4, -8, 12, 2), box(4, 2, 12, 12)),
}


def city_across_the_edge(side, merged, cleaned=False, isolated=False, roof=0):
    """A building on the terrain, and one that crosses its edge with its centre
    outside; the latter alone or touching a building inside. Its footprint is at
    ``roof``."""
    ground = terrain()
    ground.data[:] = 20
    outer, inner = ACROSS[side]
    buildings = [
        building_from_footprint(box(16, 18, 24, 26), height=8, id="covered"),
        building_from_footprint(outer, height=50, id="across"),
    ]
    buildings[1].lod0.set_z(roof)
    if merged:
        buildings.append(building_from_footprint(inner, height=8, id="inner"))
    city = City()
    city.add_terrain(ground)
    city.add_buildings(buildings)
    city.build_lod1_buildings(calculate_heights=False)
    assert by_id(city.buildings)["across"].attributes["ground_height"] is None
    if cleaned:
        city = city.clean_footprints(min_building_detail=0.5, isolated=isolated)
    return city


@pytest.mark.parametrize("side", ACROSS)
@pytest.mark.parametrize("cleaned", [False, True])
@pytest.mark.parametrize("lod", ["lod1", "lod2"])
@pytest.mark.parametrize("isolated", [False, True])
@pytest.mark.parametrize("roof", [0, 20, 50])
def test_surface_mesh_leaves_out_building_across_the_edge(
    side, cleaned, lod, isolated, roof
):
    city = city_across_the_edge(side, False, cleaned, isolated, roof)
    mesh = build_city_surface_mesh(
        city, lod=lod, isolated=isolated, report_mesh_quality=False
    )
    high = mesh.vertices[mesh.vertices[:, 2] > 20.1]
    assert high[:, 2].max() == pytest.approx(28)
    assert high[:, 0].min() >= 16 - 1e-6 and high[:, 0].max() <= 24 + 1e-6
    assert high[:, 1].min() >= 18 - 1e-6 and high[:, 1].max() <= 26 + 1e-6


@pytest.mark.parametrize("side", ACROSS)
@pytest.mark.parametrize("cleaned", [False, True])
@pytest.mark.parametrize("lod", ["lod1", "lod2"])
def test_surface_mesh_of_merged_building_across_the_edge(side, cleaned, lod):
    city = city_across_the_edge(side, True, cleaned)
    mesh = build_city_surface_mesh(city, lod=lod, report_mesh_quality=False)
    # Both parts are at the roof of the part with a known ground.
    outer, inner = ACROSS[side]
    faces = mesh.vertices[mesh.faces]
    roof = unary_union(
        [Polygon(f[:, :2]) for f in faces if np.allclose(f[:, 2], 28, atol=1e-6)]
    )
    on_terrain = outer.union(inner).intersection(box(0, 0, 40, 40))
    assert roof.intersection(on_terrain).area == pytest.approx(on_terrain.area)
    assert mesh.vertices[:, 2].max() == pytest.approx(28)


def test_mesh_names_the_building_it_leaves_out(warnings):
    city = city_across_the_edge("left", False)
    warnings.clear()
    build_city_surface_mesh(city, report_mesh_quality=False)
    assert warnings == [
        "1 building(s) have an unknown ground height and get no mesh: across"
    ]


def test_flat_mesh_keeps_the_footprint(warnings):
    city = city_across_the_edge("left", False)
    warnings.clear()
    mesh = build_city_flat_mesh(city)
    assert {0, 1} <= set(np.asarray(mesh.markers).tolist())
    assert warnings == []


@pytest.mark.skipif(not is_tetgen_available(), reason="TetGen is not installed")
def test_volume_mesh_leaves_out_building_across_the_edge():
    mesh = build_city_volume_mesh(
        city_across_the_edge("left", False), domain_height=30.0
    )
    assert len(mesh.cells) > 0


def test_shell_of_merged_building_has_unknown_part_at_its_roof():
    shell = build_building_shell(merged_block([20.0, None], roofs=(28, 0)))
    assert (shell.bounds.zmin, shell.bounds.zmax) == (20, 28)
    assert (shell.bounds.xmin, shell.bounds.xmax) == (30, 50)


@pytest.mark.parametrize("clean_first", [False, True])
def test_order_does_not_matter_when_the_known_part_has_no_cell(clean_first):
    # "a" lies inside "b", which has no known ground and wins the overlap.
    ground = terrain()
    ground.data[:] = 20
    city = City()
    city.add_terrain(ground)
    city.add_buildings(
        [
            building_from_footprint(box(32, 12, 37, 17), height=8, id="a"),
            building_from_footprint(box(30, 10, 60, 20), height=50, id="b"),
        ]
    )
    if clean_first:
        city = city.clean_footprints(min_building_detail=0.5)
        set_building_heights_from_attribute(city.buildings, ground)
    else:
        set_building_heights_from_attribute(city.buildings, ground)
        city = city.clean_footprints(min_building_detail=0.5)
    (block,) = city.buildings
    assert block.attributes["ground_height"] == 20
    assert block.estimated_height == 8 and block.lod0.zmax == 28


def split_city(neighbours, cleaned):
    """ "b" has no known ground and a 1 cm neck at which cleaning splits it into
    two pieces; the neighbours touch its left ("a") or right ("d") piece."""
    dumbbell = unary_union(
        [box(8, 10, 16, 18), box(15, 13.995, 25, 14.005), box(24, 10, 32, 18)]
    )
    city = City()
    ground = terrain()
    ground.data[:] = 20
    city.add_terrain(ground)
    places = {"a": box(2, 10, 8, 18), "d": box(32, 10, 38, 18)}
    buildings = [building_from_footprint(dumbbell, height=50, id="b")]
    buildings[0].attributes["ground_height"] = None
    for id, roof in neighbours.items():
        buildings.append(
            building_from_footprint(
                places[id], height=roof - 20, ground_height=20, id=id
            )
        )
    city.add_buildings(buildings)
    return city.clean_footprints(min_building_detail=0.5) if cleaned else city


def roof_over(mesh, point):
    """The highest level of the mesh over a point."""
    triangles = mesh.vertices[mesh.faces]
    return max(
        t[:, 2].max()
        for t in triangles
        if Polygon(t[:, :2]).area > 1e-9 and Polygon(t[:, :2]).covers(Point(point))
    )


@pytest.mark.parametrize("cleaned", [False, True])
@pytest.mark.parametrize("lod", ["lod1", "lod2"])
@pytest.mark.parametrize(
    "neighbours, left, right",
    [
        ({"a": 28, "d": 35}, 28, 35),
        ({"a": 35, "d": 28}, 35, 28),
        ({"a": 28}, 28, 20),
        ({"d": 28}, 20, 28),
    ],
)
def test_pieces_of_a_split_building_take_their_own_neighbours_roof(
    neighbours, left, right, lod, cleaned
):
    mesh = build_city_surface_mesh(
        split_city(neighbours, cleaned), lod=lod, report_mesh_quality=False
    )
    assert roof_over(mesh, (12.1, 14.3)) == pytest.approx(left)
    assert roof_over(mesh, (28.1, 14.3)) == pytest.approx(right)


def test_mesh_warning_names_the_input_buildings(warnings):
    block = merged_block([None, None])
    city = city_with([block])
    city.terrain.raster.data[:] = 20
    build_city_surface_mesh(city, report_mesh_quality=False)
    assert warnings == [
        "2 building(s) have an unknown ground height and get no mesh: a, b"
    ]


def test_both_builders_remove_lod1_built_on_a_default_ground():
    for build in (build_lod1_buildings, build_lod2_buildings):
        building = pair(UNCOVERED["left"])[1]
        building.attributes["ground_height"] = None
        build_lod1_buildings([building], default_ground_height=0)
        assert building.lod1 is not None
        build([building])
        assert building.lod1 is None
