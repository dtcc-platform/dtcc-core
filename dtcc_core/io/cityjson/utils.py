from collections import defaultdict

import numpy as np
from tqdm import tqdm

from ...model import Building, City, Mesh, MultiSurface, Solid, Surface
from ...model.object.building import BuildingPart
from ...model.object.object import GeometryType
from ..logging import debug, warning


def tin_geom_to_mesh(tin_geom_pair: tuple, verts) -> Mesh:
    """Convert TIN geometry to DTCC Mesh."""
    mesh = Mesh()
    faces = []
    uuid, tin_geom = tin_geom_pair

    # Collect all faces from geometry
    for geom in tin_geom.get("geometry", []):
        boundaries = geom.get("boundaries", [])
        faces.extend([face[0] for face in boundaries if face])

    if not faces:
        return mesh

    # Build vertex dictionary and remap indices
    vert_dict = {}
    for face in faces:
        for vertex_idx in face:
            if vertex_idx < len(verts):
                vert_dict[vertex_idx] = verts[vertex_idx]

    if not vert_dict:
        return mesh

    # Create sorted vertex mapping
    fv_map = sorted(vert_dict.items())
    vert_map = {old_idx: new_idx for new_idx, (old_idx, _) in enumerate(fv_map)}

    # Build mesh - ensure JSON serializable types
    mesh.vertices = np.array([vertex for _, vertex in fv_map])
    mesh.faces = np.array(
        [[int(vert_map[vertex_idx]) for vertex_idx in face] for face in faces]
    )

    return mesh


def get_terrain_mesh(tin_obj: dict, verts: np.ndarray) -> Mesh:
    """Extract terrain mesh from TIN objects."""
    if not tin_obj:
        return Mesh()

    if len(tin_obj) == 1:
        return tin_geom_to_mesh(tin_obj[0], verts)

    # For multiple TIN objects, combine them
    # TODO: Implement proper mesh merging
    # For now, return the first one
    return tin_geom_to_mesh(tin_obj[0], verts)


def build_multisurface(geom, verts, *, strict=False):
    """Build a MultiSurface from a CityJSON geometry."""
    if not isinstance(geom, dict):
        raise ValueError("Geometry must be a dictionary")

    ms = MultiSurface()

    # Extract boundaries based on geometry type
    if geom["type"] in ("MultiSurface", "CompositeSurface"):
        boundaries = geom["boundaries"]
    elif geom["type"] == "Solid":
        boundaries = geom["boundaries"][0] if geom["boundaries"] else []
    else:
        raise ValueError(f"Unsupported geometry type: {geom['type']}")

    if strict and (not isinstance(boundaries, list) or not boundaries):
        raise ValueError("CityJSON MultiSurface boundaries must be a nonempty array")
    for surface_boundaries in boundaries:
        if strict:
            if not isinstance(surface_boundaries, list) or not surface_boundaries:
                raise ValueError("CityJSON surface must have an exterior ring")
            for ring in surface_boundaries:
                if (
                    not isinstance(ring, list)
                    or len(ring) < 3
                    or any(type(i) is not int or not 0 <= i < len(verts) for i in ring)
                ):
                    raise ValueError(
                        "CityJSON ring requires at least three valid vertex indices"
                    )
        if not surface_boundaries:
            continue

        s = Surface()
        # First boundary is the outer ring
        outer_ring = surface_boundaries[0]
        s.vertices = np.array([verts[idx] for idx in outer_ring])

        # Remaining boundaries are holes
        for hole_ring in surface_boundaries[1:]:
            hole_vertices = np.array([verts[idx] for idx in hole_ring])
            s.holes.append(hole_vertices)

        ms.surfaces.append(s)

    if strict and "semantics" in geom:
        from .semantics import read_regions

        ms.regions = read_regions(geom["semantics"], len(ms.surfaces))
    return ms


def build_tin(geometry, vertices):
    """Read the strict triangular TIN subset, preserving source index sharing."""
    if geometry.get("type") != "CompositeSurface":
        raise NotImplementedError(
            "Strict TINRelief requires triangular CompositeSurface"
        )
    if "semantics" in geometry:
        raise NotImplementedError(
            "TINRelief semantics require an explicit external mapping"
        )
    boundaries = geometry.get("boundaries")
    if not isinstance(boundaries, list) or not boundaries:
        raise ValueError("TINRelief requires nonempty triangle boundaries")
    lookup, source_indices, faces = {}, [], []
    for polygon in boundaries:
        if not isinstance(polygon, list) or len(polygon) != 1:
            raise ValueError("TINRelief requires one triangle ring without holes")
        ring = polygon[0]
        if (
            not isinstance(ring, list)
            or len(ring) != 3
            or any(type(i) is not int or not 0 <= i < len(vertices) for i in ring)
        ):
            raise ValueError(
                "TINRelief requires three valid vertex indices per triangle"
            )
        if len(set(ring)) != 3 or len(np.unique(vertices[ring], axis=0)) != 3:
            raise ValueError("TINRelief triangle requires three distinct vertices")
        face = []
        for index in ring:
            if index not in lookup:
                lookup[index] = len(source_indices)
                source_indices.append(index)
            face.append(lookup[index])
        faces.append(face)
    return Mesh(
        vertices=vertices[source_indices].copy(),
        faces=np.asarray(faces, dtype=np.int64),
    )


def build_geometry(geometry, vertices):
    """Admit polygon shells/regions or a singleton point without guessing semantics."""
    if geometry.get("type") == "MultiPoint":
        from ...model import Point

        indices = geometry.get("boundaries")
        if not isinstance(indices, list) or len(indices) != 1:
            raise NotImplementedError(
                "Strict MultiPoint currently requires exactly one point"
            )
        index = indices[0]
        if type(index) is not int or not 0 <= index < len(vertices):
            raise ValueError("CityJSON point index is out of range")
        if "semantics" in geometry:
            raise NotImplementedError(
                "Point semantics require a native point-region mapping"
            )
        return Point(x=vertices[index][0], y=vertices[index][1], z=vertices[index][2])
    if geometry.get("type") == "MultiLineString":
        from ...model import LineString, MultiLineString

        if "semantics" in geometry:
            raise NotImplementedError(
                "CityJSON MultiLineString does not support surface semantics"
            )
        boundaries = geometry.get("boundaries")
        if not isinstance(boundaries, list) or not boundaries:
            raise ValueError("CityJSON MultiLineString requires nonempty lines")
        lines = []
        for line in boundaries:
            if (
                not isinstance(line, list)
                or len(line) < 2
                or any(type(i) is not int or not 0 <= i < len(vertices) for i in line)
            ):
                raise ValueError(
                    "CityJSON line requires at least two valid vertex indices"
                )
            lines.append(LineString(vertices=vertices[line].copy()))
        return MultiLineString(linestrings=lines)
    if geometry.get("type") in ("MultiSurface", "CompositeSurface"):
        return build_multisurface(geometry, vertices, strict=True)
    if geometry.get("type") != "Solid":
        raise NotImplementedError(
            "Strict import supports polygon surfaces, Solid, MultiLineString and singleton MultiPoint geometry"
        )
    shells = geometry.get("boundaries")
    if not isinstance(shells, list) or not shells:
        raise ValueError("CityJSON Solid requires nonempty shells")
    solid = Solid()
    for shell in shells:
        surfaces = build_multisurface(
            {"type": "MultiSurface", "boundaries": shell}, vertices, strict=True
        ).surfaces
        offset = len(solid.surfaces)
        solid.shells.append(np.arange(offset, offset + len(surfaces), dtype=np.int64))
        solid.surfaces.extend(surfaces)
    if "semantics" in geometry:
        from .semantics import read_regions

        semantics = geometry["semantics"]
        if not isinstance(semantics, dict) or set(semantics) != {"surfaces", "values"}:
            raise ValueError("CityJSON Solid semantics requires surfaces and values")
        values = semantics["values"]
        if not _solid_values_match_shells(values, shells):
            raise ValueError(
                "CityJSON Solid semantic assignments must match each shell"
            )
        solid.regions = read_regions(
            {
                "surfaces": semantics["surfaces"],
                "values": [v for shell in values for v in shell],
            },
            len(solid.surfaces),
        )
    return solid


def get_geom_to_use(geom_list, lod=2, prefer_surface=True) -> dict:
    """
    Get the geometry to use from a list of possible geometries.

    Parameters
    ----------
    geom_list : list
        List of possible geometries
    lod : int
        Preferred level of detail (2 by default)
    prefer_surface : bool
        If True, prefer surface geometries over solid

    Returns
    -------
    dict
        The selected geometry
    """
    if not geom_list:
        return {}

    if len(geom_list) == 1:
        return geom_list[0]

    # Find candidates by LOD preference (exact match, then decreasing)
    candidates = []
    current_lod = lod
    while not candidates and current_lod >= 0:
        candidates = [
            g for g in geom_list if g.get("lod") in (current_lod, str(current_lod))
        ]
        current_lod -= 1

    # If no LOD-specific candidates, use all
    if not candidates:
        candidates = geom_list

    if len(candidates) == 1:
        return candidates[0]

    # Apply type preference
    for geom in candidates:
        geom_type = geom.get("type", "")
        if "Surface" in geom_type and prefer_surface:
            return geom
        elif "Solid" in geom_type and not prefer_surface:
            return geom

    # Return first candidate as fallback
    return candidates[0]


def get_building_geometry(cj_obj, building, verts, lod=2):
    """Extract building geometry and children geometries."""
    if not isinstance(cj_obj, dict) or not isinstance(building, dict):
        raise ValueError("Invalid input: cj_obj and building must be dictionaries")

    building_root_geom = None
    building_children = []

    # Process root geometry
    if "geometry" in building:
        building_geometry = building["geometry"]
        if not isinstance(building_geometry, list):
            raise ValueError("Building geometry must be a list")

        geom = get_geom_to_use(building_geometry, lod=lod)
        if geom:  # Only process if we got a valid geometry
            ms = build_multisurface(geom, verts)
            building_root_geom = (geom, ms)

    # Process children geometries
    for child_id in building.get("children", []):
        if child_id not in cj_obj:
            print(f"Warning: Child {child_id} not found in CityObjects")
            continue

        child = cj_obj[child_id]
        if "geometry" not in child:
            continue

        child_geometry = child["geometry"]
        if not isinstance(child_geometry, list):
            continue

        geom = get_geom_to_use(child_geometry, lod=lod)
        if geom:
            ms = build_multisurface(geom, verts)
            building_children.append((geom, ms))

    return building_root_geom, building_children


def _convert_lod_to_geometry_type(lod_value):
    """Convert LOD value to GeometryType enum."""
    if isinstance(lod_value, str):
        lod_value = lod_value.split(".")[0]
    else:
        lod_value = str(lod_value).split(".")[0]
    return GeometryType.from_str(f"lod{lod_value}")


def build_dtcc_building(cj_obj, uuid, cj_building, verts, parent_city, lod=2):
    """Build a Building preserving every source LoD and nested part identity.

    lod is retained for call compatibility; all labelled representations are
    imported. Fractional LoDs retain their exact labels rather than being
    assigned to a coarser integer LoD.
    """
    building = _read_building(cj_obj, uuid, cj_building, verts, set())
    if parent_city is not None:
        parent_city.add_building(building)
    return building


def _solid_values_match_shells(values, shells):
    """Return whether Solid semantic ``values`` hold one list per shell,
    each as long as its shell, as CityJSON requires."""
    return (
        isinstance(values, list)
        and isinstance(shells, list)
        and len(values) == len(shells)
        and all(
            isinstance(v, list) and isinstance(shell, list) and len(v) == len(shell)
            for v, shell in zip(values, shells)
        )
    )


def _polygons(geometry):
    """Return the polygons of a surface or Solid geometry in assignment order."""
    boundaries = geometry.get("boundaries")
    if geometry.get("type") == "Solid":
        return [polygon for shell in boundaries for polygon in shell]
    return list(boundaries)


def _is_horizontal(polygon, vertices):
    """Return whether the outer ring of a polygon lies at one height."""
    return len({vertices[index][2] for index in polygon[0]}) == 1


def _is_blanket_wall_labelling(geometry, vertices):
    """Return whether the semantics label every surface as an unclassified wall.

    The pattern is one bare ``{"type": "WallSurface"}`` entity per surface,
    every surface assigned once, and at least one horizontal surface among
    them. A horizontal wall is the roof or ground cap of an unclassified
    building, so these labels carry no classification. Wall-only geometry
    and labels with attributes, shared entities or gaps do not match.
    """
    semantics = geometry.get("semantics")
    if not isinstance(semantics, dict) or set(semantics) != {"surfaces", "values"}:
        return False
    surfaces, values = semantics["surfaces"], semantics["values"]
    if not isinstance(surfaces, list) or not isinstance(values, list) or not surfaces:
        return False
    if any(surface != {"type": "WallSurface"} for surface in surfaces):
        return False
    try:
        polygons = _polygons(geometry)
        if geometry.get("type") == "Solid":
            # Malformed nesting is left to build_geometry, which rejects it.
            if not _solid_values_match_shells(values, geometry.get("boundaries")):
                return False
            values = [value for shell in values for value in shell]
        if len(values) != len(polygons) or sorted(
            value if type(value) is int else -1 for value in values
        ) != list(range(len(surfaces))):
            return False
        return any(_is_horizontal(polygon, vertices) for polygon in polygons)
    except (TypeError, IndexError, KeyError):
        # Malformed geometry is reported by the regular reader.
        return False


def _build_permissive_geometry(geometry, vertices, where):
    """Read supported geometry, warning when unsupported content is omitted.

    Semantics that label every surface as an unclassified wall are dropped, so
    such geometry loads without semantic regions.
    """
    if not isinstance(geometry, dict):
        raise ValueError(f"{where}: geometry must be an object")
    semantics = geometry.get("semantics")
    if (
        geometry.get("type") == "MultiSurface"
        and geometry.get("lod") in (0, "0", "0.0")
        and len(geometry.get("boundaries", [])) == 1
        and isinstance(semantics, dict)
        and semantics.get("values") == [[0]]
        and isinstance(semantics.get("surfaces"), list)
        and len(semantics["surfaces"]) == 1
    ):
        geometry = {**geometry, "semantics": {**semantics, "values": [0]}}
    if _is_blanket_wall_labelling(geometry, vertices):
        debug(f"{where}: ignoring WallSurface labels on every surface")
        geometry = {key: value for key, value in geometry.items() if key != "semantics"}
    try:
        return build_geometry(geometry, vertices)
    except NotImplementedError as error:
        if geometry.get("type") in ("MultiSurface", "CompositeSurface", "Solid"):
            # Retain the geometry only if its structure passes without semantics.
            native = build_geometry(
                {key: value for key, value in geometry.items() if key != "semantics"},
                vertices,
            )
            warning(f"{where}: ignoring unsupported semantics: {error}")
            return native
        warning(f"{where}: skipping unsupported geometry: {error}")
        return None


def _read_building(cj_obj, uuid, source, vertices, ancestors, *, part=False):
    from .attributes import read_attributes

    if uuid in ancestors:
        raise ValueError("CityJSON building containment is cyclic")
    if part and source.get("type") != "BuildingPart":
        raise ValueError("CityJSON building children must be BuildingParts")
    cls = BuildingPart if part else Building
    building = cls(
        id=uuid,
        attributes=read_attributes(
            source.get("attributes", {}), source.get("type", cls.__name__)
        ),
    )
    geometries = source.get("geometry", [])
    if not isinstance(geometries, list):
        raise ValueError(f"Building {uuid!r}: geometry must be an array")
    for index, geometry in enumerate(geometries):
        native = _build_permissive_geometry(
            geometry, vertices, f"Building {uuid!r} geometry {index}"
        )
        if native is None:
            continue
        label = geometry.get("lod", 1)
        lod = label if isinstance(label, str) else format(label, "g")
        if isinstance(native, Solid) and len(native.shells) == 1:
            native = MultiSurface(surfaces=native.surfaces, regions=native.regions)
        building.add_geometry(
            native,
            id=f"cityjson-{index}",
            lod=lod,
            role="cityjson:CompositeSurface"
            if geometry.get("type") == "CompositeSurface"
            else None,
        )
    for child_id in source.get("children", []):
        if child_id not in cj_obj:
            warning(f"Building {uuid!r}: child {child_id!r} not found in CityObjects")
            continue
        if cj_obj[child_id].get("type") != "BuildingPart":
            warning(
                f"Building {uuid!r}: skipping unsupported child {child_id!r} "
                f"of type {cj_obj[child_id].get('type')!r}"
            )
            continue
        child = _read_building(
            cj_obj, child_id, cj_obj[child_id], vertices, ancestors | {uuid}, part=True
        )
        building.add_child(child)
    return building


def get_root_buildings(cj_obj: dict):
    """
    Extract top-level building entries from a CityJSON CityObject map.

    Parameters
    ----------
    cj_obj : dict
        Mapping of CityJSON object ids to object dictionaries.

    Returns
    -------
    list[tuple[str, dict]]
        List of ``(uuid, building_obj)`` pairs where objects have no parents and type ``\"Building\"``.
    """
    cj_root_buildings = []
    for k, v in cj_obj.items():
        if "parents" not in v:
            if v["type"] == "Building":
                cj_root_buildings.append((k, v))
    return cj_root_buildings


def get_root_objects(cj_obj: dict):
    """
    Group top-level CityJSON objects by type.

    Parameters
    ----------
    cj_obj : dict
        Mapping of CityJSON object ids to object dictionaries.

    Returns
    -------
    dict[str, list[tuple[str, dict]]]
        Dictionary keyed by CityJSON type with lists of ``(uuid, object)`` pairs that lack parents.
    """
    root_objects = defaultdict(list)
    for k, v in cj_obj.items():
        if "parents" not in v:
            root_objects[v["type"]].append((k, v))
    return root_objects


def set_buildings(
    cj_obj: dict,
    root_buildings: tuple[str, dict],
    verts: np.ndarray,
    parent_city: City,
    lod=2,
) -> [Building]:
    """
    Build DTCC buildings from root CityJSON entries and attach to a city.

    Parameters
    ----------
    cj_obj : dict
        CityJSON CityObject dictionary.
    root_buildings : iterable[tuple[str, dict]]
        Root building entries as ``(uuid, obj)`` pairs (e.g., output of ``get_root_buildings``).
    verts : np.ndarray
        Global vertex array used to construct geometries.
    parent_city : City
        City instance to which constructed buildings are added as children.
    lod : int, default 2
        Retained for compatibility. All labelled building LoDs are imported.

    Returns
    -------
    None
        Buildings are instantiated and appended to ``parent_city``; the function does not return a value.
    """
    buildings = []
    for uuid, v in tqdm(
        root_buildings, desc="Loading CityJson", unit=" building", ncols=120
    ):
        buildings.append(
            build_dtcc_building(cj_obj, uuid, v, verts, parent_city, lod=lod)
        )


def set_cityobject(
    cj_obj: dict,
    root_object: tuple[str, dict],
    verts: np.ndarray,
    parent_city: City,
    lod=2,
) -> list:
    """Set city objects from root objects (generic function for future extension)."""
    city_objects = []
    for uuid, v in root_object:
        # For now, treat all objects as buildings
        # TODO: Add support for other object types
        city_objects.append(
            build_dtcc_building(cj_obj, uuid, v, verts, parent_city, lod=lod)
        )
    return city_objects
