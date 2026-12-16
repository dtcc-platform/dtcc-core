"""Reconstruct closed DTCC buildings and compare them with Lund's existing LOD2.

Run with the DTCC Core environment from the repository root:
    python sandbox/compare_lund_lod2.py

Open lund_reference.vtu and dtcc_best.vtu together in ParaView. Both use
SWEREF 99 13 30 and absolute RH2000 elevations. The DTCC cell fields identify
the footprint, LOD, roof triangles, and method (1 for catalogue, 2 for RANSAC).
The JSON report and CSV record coverage, shell defects, and roof-height errors.
"""

import argparse
import csv
import json
import warnings
from collections import Counter
from contextlib import ExitStack
from copy import deepcopy
from pathlib import Path

import fiona
import laspy
import meshio
import numpy as np
import rasterio
import shapely
from compare_lod2 import (
    check_crs,
    concatenate,
    error_stats,
    polygon_rings,
    top_heights,
    triangulate_reference,
)
from pyproj import CRS, Transformer
from rasterio.features import rasterize
from rasterio.transform import from_origin
from rasterio.windows import from_bounds
from shapely.geometry import box

import dtcc_core as dtcc
from dtcc_core.builder.meshing.orientation import orient_faces_consistently
from dtcc_core.reproject.reproject import reproject_surface

DATA_DIR = Path("/Volumes/Data/dtcc-data/lund-2026")
OUTPUT_DIR = Path(__file__).resolve().parent / "output" / "compare_lund_lod2"
LOCAL_CRS = "EPSG:3008"
LM_CRS = "EPSG:3006"
METHODS = ("catalogue", "ransac")
MIN_ROOF_POINTS = 15
MAX_FIT_POINTS = 12_000
MAX_VALIDATION_POINTS = 4_000


def arguments():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--footprints", type=Path, help="Independent 2D vector file")
    parser.add_argument(
        "--bounds",
        type=float,
        nargs=4,
        metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
        help="Optional subset in EPSG:3008. Default: full existing-building layer.",
    )
    parser.add_argument(
        "--min-area", type=float, default=10, help="Minimum footprint area in m²"
    )
    parser.add_argument(
        "--min-overlap",
        type=float,
        default=0.20,
        help="Minimum fraction of an input footprint under municipal reference geometry",
    )
    args = parser.parse_args()
    if args.bounds and (
        not np.isfinite(args.bounds).all()
        or any(a >= b for a, b in zip(args.bounds[:2], args.bounds[2:], strict=True))
    ):
        parser.error(
            "--bounds must contain finite coordinates in xmin ymin xmax ymax order"
        )
    if (
        not np.isfinite(args.min_area)
        or args.min_area <= 0
        or not 0 < args.min_overlap <= 1
    ):
        parser.error("--min-area must be positive and --min-overlap must be in (0, 1]")
    return args


def triangle_normals(vertices, faces):
    a, b, c = vertices[faces].transpose(1, 0, 2)
    return np.cross(b - a, c - a)


def welded(vertices, faces, tolerance=None):
    keys = (
        vertices if tolerance is None else np.rint((vertices - vertices[0]) / tolerance)
    )
    _, first, indices = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    return vertices[first], indices.reshape(-1)[faces]


def topology(vertices, faces):
    starts = faces.ravel()
    ends = np.roll(faces, -1, axis=1).ravel()
    _, edge, counts = np.unique(
        np.sort(np.column_stack((starts, ends)), axis=1),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    balance = np.bincount(edge.reshape(-1), weights=np.where(starts < ends, 1, -1))
    boundary = int(np.count_nonzero(counts == 1))
    nonmanifold = int(np.count_nonzero(counts > 2))
    inconsistent = int(np.count_nonzero((counts == 2) & (balance != 0)))
    outward = None
    if not (boundary or nonmanifold or inconsistent):
        local = vertices - vertices.mean(axis=0)
        oriented = orient_faces_consistently(
            dtcc.model.Mesh(vertices=local, faces=faces)
        )
        volume = (
            np.einsum("ij,ij->", local[faces[:, 0]], triangle_normals(local, faces)) / 6
        )
        outward = bool(volume > 0 and np.array_equal(faces, oriented.faces))
    return dict(
        boundary_edges=boundary,
        nonmanifold_edges=nonmanifold,
        inconsistent_edges=inconsistent,
        outward_when_closed=outward,
    )


def triangulate_face(rings):
    vertices, faces, _ = triangulate_reference(rings)
    outer = np.asarray(rings[0])
    local = outer - outer[0]
    source_normal = np.cross(local, np.roll(local, -1, axis=0)).sum(axis=0)
    reverse = triangle_normals(vertices, faces) @ source_normal < 0
    faces[reverse] = faces[reverse, ::-1]
    if np.any(np.linalg.norm(triangle_normals(vertices, faces), axis=1) <= 1e-12):
        raise ValueError("Degenerate triangle")
    return vertices, faces


def read_reference(path, bounds):
    meshes, footprints, rows = [], [], []
    with fiona.open(path) as source:
        check_crs(source.crs_wkt, path)
        records = source if bounds is None else source.filter(bbox=bounds)
        region = box(*bounds) if bounds is not None else None
        for record in records:
            parts, omitted = [], Counter()
            for rings in polygon_rings(record.geometry):
                try:
                    parts.append(triangulate_face(rings))
                except ValueError as exc:
                    omitted[str(exc)] += 1
            row = dict(
                reference_id=int(record.id),
                **dict(record.properties),
                omitted_faces=dict(omitted),
            )
            if parts:
                vertices, faces = welded(*concatenate(parts))
                mask = shapely.polygons(vertices[faces, :2])
                footprint = shapely.union_all(mask[shapely.area(mask) > 1e-8])
                if footprint.is_empty or (
                    region is not None and not region.covers(footprint)
                ):
                    continue
                footprints.append(footprint)
                meshes.append((vertices, faces, {"reference_id": int(record.id)}))
                row.update(topology(vertices, faces))
            rows.append(row)
    if not meshes:
        raise ValueError("No municipal building triangles in the comparison area")
    return meshes, footprints, rows


def load_footprints(path, bounds, reference, min_area, min_overlap):
    if path:
        buildings = dtcc.io.load_footprints(path, target_crs=LOCAL_CRS)
    else:
        lm_bounds = Transformer.from_crs(
            LOCAL_CRS, LM_CRS, always_xy=True
        ).transform_bounds(*bounds)
        buildings = dtcc.io.data.download_footprints(dtcc.Bounds(*lm_bounds).buffer(25))
        for building in buildings:
            local = reproject_surface(building.lod0, LM_CRS, LOCAL_CRS)
            building.add_geometry(local, dtcc.model.GeometryType.LOD0)
    region = box(*bounds).buffer(1e-6)
    masks = np.asarray(reference)
    index = shapely.STRtree(masks)
    selected = []
    for building in buildings:
        polygon = building.lod0.to_polygon(simplify=0)
        if polygon.area < min_area or not region.covers(polygon):
            continue
        matches = index.query(polygon, predicate="intersects")
        if (
            len(matches)
            and shapely.union_all(masks[matches]).intersection(polygon).area
            >= min_overlap * polygon.area
        ):
            selected.append((building, polygon))
    if not selected:
        raise ValueError("No independent footprints matched the municipal reference")
    return sorted(selected, key=lambda pair: pair[1].bounds)


def read_las(folder, footprints):
    step = 10
    left, bottom, right, top = shapely.total_bounds(footprints)
    grid = from_origin(left, top, step, step)
    extent = (int(np.ceil((top - bottom) / step)), int(np.ceil((right - left) / step)))
    cells = rasterize(footprints, out_shape=extent, transform=grid, all_touched=True)
    area = box(left, bottom, right, top)
    parts, tile_bounds, tiles = [], [], {}
    for path in sorted(folder.glob("*.las")):
        with laspy.open(path) as source:
            header = source.header
            tile = box(*header.mins[:2], *header.maxs[:2])
            if not tile.intersects(area) or not any(
                tile.intersects(p) for p in footprints
            ):
                continue
            crs = header.parse_crs() or path.with_suffix(".prj").read_text()
            check_crs(crs, path)
            tile_bounds.append(tile.buffer(0.002, join_style="mitre"))
            count = 0
            for chunk in source.chunk_iterator(2_000_000):
                keep = (chunk.classification == 6) & ~np.asarray(
                    chunk.withheld, dtype=bool
                )
                x, y = np.asarray(chunk.x[keep]), np.asarray(chunk.y[keep])
                rows = np.floor((top - y) / step).astype(int)
                cols = np.floor((x - left) / step).astype(int)
                inside = (
                    (rows >= 0) & (rows < extent[0]) & (cols >= 0) & (cols < extent[1])
                )
                indices = np.flatnonzero(inside)
                indices = indices[cells[rows[indices], cols[indices]] > 0]
                if len(indices):
                    parts.append(
                        np.column_stack(
                            (x[indices], y[indices], np.asarray(chunk.z[keep])[indices])
                        )
                    )
                    count += len(indices)
            tiles[path.name] = count
            print(
                f"{path.name}: {count:,} building-class returns near footprints",
                flush=True,
            )
    points = np.concatenate(parts) if parts else np.empty((0, 3))
    return dtcc.model.PointCloud(points=points), shapely.union_all(tile_bounds), tiles


def read_terrain(path, footprints):
    bounds = box(*shapely.total_bounds(footprints)).buffer(2).bounds
    with rasterio.open(path) as source:
        check_crs(source.crs.wkt, path)
        window = (
            from_bounds(*bounds, transform=source.transform)
            .round_offsets()
            .round_lengths()
        )
        values = source.read(1, window=window, boundless=True, masked=True).filled(
            np.nan
        )
        return dtcc.model.Raster(
            data=values, georef=source.window_transform(window), crs=LOCAL_CRS
        )


def dsm_sources(data_dir, stack):
    rasters = []
    for folder in sorted((data_dir / "DTM_DSM").glob("*_dsm")):
        paths = sorted(folder.glob("*.tif")) or [folder / "hdr.adf"]
        source = stack.enter_context(rasterio.open(paths[0]))
        if source.driver == "AIG":
            # Lund's Arc/Info grids declare the projection but omit datum names.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                if CRS.from_wkt(source.crs.wkt).to_dict() != CRS(LOCAL_CRS).to_dict():
                    raise ValueError(f"Unexpected DSM projection: {paths[0]}")
        else:
            check_crs(source.crs.wkt, paths[0])
        rasters.append((source, box(*source.bounds), folder.name))
    return rasters


def dsm_points(polygon, terrain, sources):
    best_points, best_source = np.empty((0, 3)), "none"
    for source, coverage, label in sources:
        if not coverage.intersects(polygon):
            continue
        overlap = coverage.intersection(box(*polygon.bounds))
        if overlap.is_empty or overlap.area == 0:
            continue
        window = (
            from_bounds(*overlap.bounds, transform=source.transform)
            .round_offsets()
            .round_lengths()
        )
        if not (window.width and window.height):
            continue
        z = source.read(1, window=window, masked=True)[::4, ::4].filled(np.nan).ravel()
        rows, cols = np.mgrid[: int(window.height) : 4, : int(window.width) : 4]
        x, y = source.window_transform(window) * (
            cols.ravel() + 0.5,
            rows.ravel() + 0.5,
        )
        col, row = ~terrain.georef * (x, y)
        ground = terrain.data[np.floor(row).astype(int), np.floor(col).astype(int)]
        keep = (
            (z - ground >= 2.0)
            & (z - ground < 200)
            & shapely.contains_xy(polygon, x, y)
        )
        if keep.sum() > len(best_points):
            best_points, best_source = (
                np.column_stack((x[keep], y[keep], z[keep])),
                label,
            )
    return best_points, best_source


def observations(selected, cloud, coverage, terrain, sources, *, fit_point_limits=None):
    if len(cloud.points):
        dtcc.builder.extract_roof_points([b for b, _ in selected], cloud)
    rng = np.random.default_rng(42)
    rows, held_out, ready = [], {}, []
    for i, (building, polygon) in enumerate(selected, start=1):
        points = (
            building.point_cloud.points
            if building.point_cloud is not None
            else np.empty((0, 3))
        )
        source = "lund_las"
        if len(points) < MIN_ROOF_POINTS or not coverage.covers(polygon):
            dsm, dsm_source = dsm_points(polygon, terrain, sources)
            if len(dsm) >= max(
                MIN_ROOF_POINTS, len(points) if coverage.covers(polygon) else 0
            ):
                points, source = dsm, dsm_source
        row = dict(
            building=i,
            source_id=building.attributes.get("objektidentitet") or building.id,
            observation_source=source if len(points) else "none",
            observations=len(points),
        )
        rows.append(row)
        if len(points) < MIN_ROOF_POINTS:
            row["outcome"] = "insufficient_roof_observations"
            continue
        xy = building.lod0.vertices[:, :2].mean(axis=0)
        if not np.isfinite(terrain.get_value(*xy)):
            row["outcome"] = "missing_ground_elevation"
            continue
        order = rng.permutation(len(points))
        validation = min(MAX_VALIDATION_POINTS, max(3, len(points) // 5))
        held_out[i] = points[order[:validation]]
        limit = (fit_point_limits or {}).get(i, MAX_FIT_POINTS)
        training = points[order[validation : validation + limit]]
        building.add_geometry(
            dtcc.model.PointCloud(points=training),
            dtcc.model.GeometryType.POINT_CLOUD,
        )
        ready.append((i, building))
    if not ready:
        raise ValueError(
            "No footprints have enough roof observations and valid terrain"
        )
    dtcc.builder.compute_building_heights(
        [b for _, b in ready], terrain, overwrite=True
    )
    return rows, ready, held_out


def solid_mesh(geometry):
    # Triangulate without projecting boundary vertices back from a local plane.
    parts = [
        triangulate_face([face.vertices, *face.holes]) for face in geometry.surfaces
    ]
    vertices, faces = welded(*concatenate(parts), tolerance=1e-6)
    if not len(faces) or np.any(
        np.linalg.norm(triangle_normals(vertices, faces), axis=1) <= 1e-12
    ):
        raise ValueError("empty or degenerate mesh")
    local = vertices - vertices.mean(axis=0)
    faces = orient_faces_consistently(
        dtcc.model.Mesh(vertices=local, faces=faces)
    ).faces
    if not topology(vertices, faces)["outward_when_closed"]:
        raise ValueError("shell failed closure or outward-winding validation")
    return vertices, faces


def fit_buildings(ready, held_out, rows):
    layers = {name: {} for name in (*METHODS, "best")}
    dtcc.builder.build_lod1_buildings([building for _, building in ready])
    for method in METHODS:
        print(f"Fitting {method} roofs for {len(ready):,} buildings", flush=True)
        buildings = [deepcopy(b) for _, b in ready]
        dtcc.builder.build_lod2_buildings(
            buildings, lod2_method=method, log_rejections=True
        )
        for (i, _), building in zip(ready, buildings, strict=True):
            row = rows[i - 1]
            for lod, geometry in ((2, building.lod2), (1, building.lod1)):
                if geometry is None:
                    continue
                try:
                    vertices, faces = solid_mesh(geometry)
                except (ValueError, RuntimeError) as exc:
                    row[f"{method}_lod{lod}_error"] = str(exc)
                    continue
                is_roof = triangle_normals(vertices, faces)[:, 2] > 1e-8
                check = held_out[i]
                z = top_heights(vertices, faces[is_roof], check[:, :2])
                residual = np.where(np.isfinite(z), abs(z - check[:, 2]), 5.0)
                score = float(residual.mean())
                row.update({f"{method}_lod": lod, f"{method}_held_out_mae_m": score})
                layers[method][i] = (
                    vertices,
                    faces,
                    dict(
                        building=i,
                        lod=lod,
                        is_roof=is_roof,
                        method=METHODS.index(method) + 1,
                    ),
                )
                break
    for i, _ in ready:
        row = rows[i - 1]
        available = [method for method in METHODS if i in layers[method]]
        if available:
            method = min(
                available, key=lambda m: (-row[f"{m}_lod"], row[f"{m}_held_out_mae_m"])
            )
            layers["best"][i] = layers[method][i]
            row.update(outcome=f"lod{row[f'{method}_lod']}", best_method=method)
        else:
            row["outcome"] = "no_valid_shell"
    return layers


def export(path, meshes):
    vertices, faces = concatenate([(v, f) for v, f, _ in meshes])
    fields = {
        key: np.concatenate(
            [np.broadcast_to(tags[key], (len(f),)) for _, f, tags in meshes]
        ).astype(np.int32)
        for key in meshes[0][2]
    }
    meshio.write_points_cells(
        path,
        vertices,
        [("triangle", faces)],
        cell_data={key: [values] for key, values in fields.items()},
    )
    return vertices, faces, fields


def compare_heights(reference, meshes, selected):
    samples = []
    for _, polygon in selected:
        x0, y0, x1, y1 = polygon.bounds
        x = np.arange(np.floor(x0) + 0.5, x1)
        y = np.arange(np.floor(y0) + 0.5, y1)
        xy = np.stack(np.meshgrid(x, y), axis=-1).reshape(-1, 2)
        samples.append(xy[shapely.contains_xy(polygon, xy[:, 0], xy[:, 1])])
    xy = np.unique(np.concatenate(samples), axis=0)
    reference_z = top_heights(*reference[:2], xy)
    predicted = {
        name: top_heights(vertices, faces[fields["is_roof"] == 1], xy)
        for name, (vertices, faces, fields) in meshes.items()
    }
    common = np.isfinite(reference_z) & np.logical_and.reduce(
        [np.isfinite(z) for z in predicted.values()]
    )
    vertices, faces, fields = meshes["best"]
    lod2_z = top_heights(
        vertices, faces[(fields["is_roof"] == 1) & (fields["lod"] == 2)], xy
    )
    on_lod2 = np.isfinite(lod2_z) & (lod2_z >= predicted["best"] - 1e-8)
    best_error = predicted["best"] - reference_z
    return dict(
        footprint_samples=len(xy),
        reference_samples=int(np.isfinite(reference_z).sum()),
        variants={
            name: dict(
                error_stats(z[common] - reference_z[common]),
                covered_samples=int(np.isfinite(z).sum()),
            )
            for name, z in predicted.items()
        },
        best_by_lod=dict(
            lod2=error_stats(best_error[common & on_lod2]),
            lod1_fallback=error_stats(best_error[common & ~on_lod2]),
        ),
    )


def main():
    args = arguments()
    data, output = args.data_dir, args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / "comparison.json"
    manifest_path.write_text(json.dumps({"status": "running"}))
    reference_meshes, masks, reference_rows = read_reference(
        data / "Bebyggelse/Exist_bygg/Exist_bygg.shp", args.bounds
    )
    bounds = args.bounds or shapely.total_bounds(masks).tolist()
    selected = load_footprints(
        args.footprints, bounds, masks, args.min_area, args.min_overlap
    )
    print(
        f"Comparing {len(reference_meshes):,} reference records and {len(selected):,} independent footprints",
        flush=True,
    )
    polygons = [polygon for _, polygon in selected]
    cloud, coverage, tiles = read_las(data / "LAS 2024", polygons)
    terrain = read_terrain(
        data / "DEM 2026/markmodell_20x20cm_Lund_Stangby_2026.tif", polygons
    )
    with ExitStack() as stack:
        rows, ready, held_out = observations(
            selected, cloud, coverage, terrain, dsm_sources(data, stack)
        )
    del cloud, terrain
    print(
        f"Roof observations: {dict(Counter(row['observation_source'] for row in rows))}",
        flush=True,
    )
    layers = fit_buildings(ready, held_out, rows)
    ref = export(output / "lund_reference.vtu", reference_meshes)
    generated = {
        name: export(output / f"dtcc_{name}.vtu", list(layer.values()))
        for name, layer in layers.items()
        if layer
    }
    if "best" not in generated:
        raise ValueError("No validated DTCC shells to compare")
    (output / "reference_records.json").write_text(json.dumps(reference_rows, indent=2))
    with (output / "dtcc_buildings.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(dict.fromkeys(key for row in rows for key in row))
        )
        writer.writeheader()
        writer.writerows(rows)
    manifest = dict(
        status="complete",
        bounds=bounds,
        horizontal_crs=LOCAL_CRS,
        vertical_crs="EPSG:5613",
        footprint_source=str(args.footprints)
        if args.footprints
        else "Lantmäteriet via DTCC",
        minimum_footprint_area_m2=args.min_area,
        minimum_footprint_overlap=args.min_overlap,
        las_building_candidates=tiles,
        reference_records=len(reference_meshes),
        reference_with_boundary_edges=sum(
            bool(r.get("boundary_edges")) for r in reference_rows
        ),
        reference_with_nonmanifold_edges=sum(
            bool(r.get("nonmanifold_edges")) for r in reference_rows
        ),
        reference_with_inconsistent_edges=sum(
            bool(r.get("inconsistent_edges")) for r in reference_rows
        ),
        reference_closed_inward=sum(
            r.get("outward_when_closed") is False for r in reference_rows
        ),
        reference_omitted_faces=sum(
            sum(r["omitted_faces"].values()) for r in reference_rows
        ),
        selected_footprints=len(selected),
        outcomes=dict(Counter(r["outcome"] for r in rows)),
        observation_sources=dict(Counter(r["observation_source"] for r in rows)),
        generated={
            name: dict(Counter(f"lod{item[2]['lod']}" for item in layer.values()))
            for name, layer in layers.items()
        },
        best_methods=dict(
            Counter(r["best_method"] for r in rows if "best_method" in r)
        ),
        comparison=compare_heights(ref, generated, selected),
    )
    manifest_path.write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest, indent=2), flush=True)


if __name__ == "__main__":
    main()
