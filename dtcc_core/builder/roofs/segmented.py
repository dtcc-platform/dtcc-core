"""Fit planes and assign spatially coherent roof regions to them."""

from dataclasses import dataclass

import numpy as np
import rasterio.features
import shapely
from affine import Affine
from rasterio.transform import from_origin
from scipy import ndimage
from scipy.spatial import cKDTree
from shapely import affinity
from shapely.geometry import Polygon, shape

from .outlines import refine_grid_outlines
from .partition import polygon_parts
from .types import RoofFitResult, RoofModel, RoofPatch

MAX_GRID_CELLS = 65_536
MAX_PLANES = 24
MAX_DOMAINS = 200
NEAR_FLAT_SLOPE = np.tan(np.deg2rad(3))


@dataclass
class PlaneRegionModel(RoofModel):
    """Explicit plane domains cover the source footprint and its cleaning fringe."""

    domains: tuple = ()

    def patches(self, target, *, block_id=0):
        output = []
        for domain, owner in self.domains:
            for piece in polygon_parts(domain.intersection(target)):
                output.append(
                    RoofPatch(
                        piece,
                        self.origin,
                        self.planes[owner],
                        self.source_key,
                        owner,
                        block_id,
                    )
                )
        return output

    def predict(self, xy):
        xy = np.asarray(xy)[..., :2]
        polygons = [polygon for polygon, _ in self.domains]
        tree = shapely.STRtree(polygons)
        sites, domains = tree.query(
            shapely.points(xy.reshape(-1, 2)), predicate="covered_by"
        )
        owners = np.asarray([owner for _, owner in self.domains])[domains]
        planes = self.planes[owners]
        values = (
            np.sum((xy.reshape(-1, 2)[sites] - self.origin) * planes[:, :2], axis=1)
            + planes[:, 2]
        )
        heights = np.full(np.prod(xy.shape[:-1], dtype=int), -np.inf)
        np.maximum.at(heights, sites, values)
        heights[~np.isfinite(heights)] = np.nan
        return heights.reshape(xy.shape[:-1])


def _grid_samples(points, pixel):
    cells = np.floor(points[:, :2] / pixel).astype(int)
    order = np.lexsort((points[:, 2], cells[:, 1], cells[:, 0]))
    starts = np.r_[0, np.flatnonzero(np.any(np.diff(cells[order], axis=0), axis=1)) + 1]
    counts = np.diff(np.r_[starts, len(order)])
    return points[order[starts + counts // 2]]


def _grid(footprint):
    left, bottom, right, top = footprint.bounds
    margin = 3.0
    extent = np.array([right - left, top - bottom]) + 2 * margin
    pixel = np.clip(np.sqrt(footprint.area / 3500), 0.70, 1.60)
    if not np.all(np.isfinite(extent)):
        raise ValueError("Invalid extent for local roof fitting")
    dimensions = np.ceil(extent / pixel)
    if np.prod(dimensions) > MAX_GRID_CELLS:
        columns = np.sqrt(MAX_GRID_CELLS) * np.sqrt(extent[0]) / np.sqrt(extent[1])
        columns = int(np.clip(columns, 1, MAX_GRID_CELLS))
        limits = np.array([columns, MAX_GRID_CELLS // columns])
        pixel = np.nextafter(max(extent / limits), np.inf)
        dimensions = np.minimum(np.ceil(extent / pixel), limits)
    width, height = dimensions.astype(int)
    transform = from_origin(left - margin, top + margin, pixel, pixel)
    cells = rasterio.features.rasterize(
        [footprint], out_shape=(height, width), transform=transform, all_touched=True
    ).astype(bool)
    return cells, transform, pixel


def _plane_cost(samples, sites, planes):
    nearest = cKDTree(samples[:, :2]).query(sites)[1]
    evidence = samples[nearest]
    fitted = evidence[:, :2] @ planes[:, :2].T + planes[:, 2]
    cost = np.minimum(abs(fitted - evidence[:, 2, None]), 3.0)
    for i, plane in enumerate(planes):
        inliers = abs(samples[:, :2] @ plane[:2] + plane[2] - samples[:, 2]) < 0.25
        if inliers.any():
            distance = cKDTree(samples[inliers, :2]).query(sites)[0]
            cost[:, i] += 0.10 * np.minimum(distance, 8.0)
    return cost, evidence[:, 2]


def _assign_labels(cost, heights, occupied):
    """Support neighbouring assignments while allowing measured height steps."""
    rows, cols = np.where(occupied)
    labels = np.full(occupied.shape, -1, dtype=np.int16)
    labels[occupied] = cost.argmin(axis=1)
    levels = np.full(occupied.shape, np.nan)
    levels[occupied] = heights
    for _ in range(5):
        changes = 0
        for parity in (0, 1):
            selected = (rows + cols) % 2 == parity
            i, j = rows[selected], cols[selected]
            scores = cost[selected].copy()
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni = np.clip(i + di, 0, occupied.shape[0] - 1)
                nj = np.clip(j + dj, 0, occupied.shape[1] - 1)
                neighbour = labels[ni, nj]
                valid = neighbour >= 0
                weights = 0.32 * np.exp(
                    -abs(levels[i[valid], j[valid]] - levels[ni[valid], nj[valid]])
                    / 1.5
                )
                scores[np.flatnonzero(valid), neighbour[valid]] -= weights
            preferred = scores.argmin(axis=1)
            changes += np.count_nonzero(labels[i, j] != preferred)
            labels[i, j] = preferred
        if not changes:
            break
    return labels


def _observed_steps(labels, heights, occupied, tolerance):
    """Find plane pairs separated by a consistent measured height jump."""
    z = np.full(labels.shape, np.nan)
    z[occupied] = heights
    pairs, differences = [], []
    for owners, levels in ((labels, z), (labels.T, z.T)):
        left, right = owners[:, :-1], owners[:, 1:]
        boundary = (left >= 0) & (right >= 0) & (left != right)
        a, b = left[boundary], right[boundary]
        dz = (levels[:, 1:] - levels[:, :-1])[boundary]
        pairs.append(np.column_stack((np.minimum(a, b), np.maximum(a, b))))
        differences.append(np.where(a < b, dz, -dz))
    pairs = np.concatenate(pairs)
    differences = np.concatenate(differences)
    steps = set()
    for a, b in np.unique(pairs, axis=0):
        jump = differences[(pairs[:, 0] == a) & (pairs[:, 1] == b)]
        if len(jump) >= 4:
            low, high = np.quantile(jump, [0.2, 0.8])
            if low > tolerance or high < -tolerance:
                steps.add((a, b))
    return steps


def _merge_close_levels(planes, labels, sites, heights, occupied, tolerance):
    """Consolidate shallow regions into coherent levels within height tolerance."""
    owners = labels[occupied]
    regions = {}
    for i, plane in enumerate(planes):
        if np.linalg.norm(plane[:2]) > NEAR_FLAT_SLOPE:
            continue
        xy = sites[owners == i]
        if not len(xy):
            continue
        z = xy @ plane[:2] + plane[2]
        low, center, high = np.quantile(z, [0.1, 0.5, 0.9])
        if high - low <= tolerance:
            regions[i] = low, center, high, z

    steps = (
        _observed_steps(labels, heights, occupied, tolerance)
        if len(regions) > 1
        else set()
    )
    merged = planes.copy()
    mapping = np.arange(len(planes))
    while len(regions) > 1:
        groups = []
        for i, (_, center, _, _) in regions.items():
            group = [i]
            for other, (low, _, high, _) in regions.items():
                if other == i or low < center - tolerance or high > center + tolerance:
                    continue
                if not any(tuple(sorted((other, member))) in steps for member in group):
                    group.append(other)
            groups.append(group)

        # A common elevation needs direct support from every contributing plane.
        group = max(groups, key=lambda group: sum(len(regions[i][3]) for i in group))
        anchor = group[0]
        if len(group) > 1:
            low = max(regions[i][2] - tolerance for i in group)
            high = min(regions[i][0] + tolerance for i in group)
            z = np.concatenate([regions[i][3] for i in group])
            merged[anchor] = [0.0, 0.0, np.clip(np.median(z), low, high)]
            mapping[group] = anchor
        for i in group:
            del regions[i]

    kept, remap = np.unique(mapping[owners], return_inverse=True)
    labels[occupied] = remap
    return merged[kept]


def _merge_islands(labels, occupied, minimum_cells, *, preserve=None):
    for label in np.unique(labels[occupied]):
        islands, count = ndimage.label(labels == label)
        sizes = np.bincount(islands.ravel(), minlength=count + 1)
        for island in np.flatnonzero(sizes[1:] < minimum_cells) + 1:
            region = islands == island
            adjacent = ndimage.binary_dilation(region) & ~region & occupied
            if preserve is not None and preserve(region, adjacent, sizes[island]):
                continue
            if adjacent.any():
                labels[region] = np.bincount(labels[adjacent]).argmax()


def _regularize_details(labels, occupied, heights, minimum_cells, feature_cells):
    """Absorb minor inserts while keeping small tiers with a measured height gap."""
    observed = np.full(labels.shape, np.nan)
    observed[occupied] = heights

    def preserve_tier(region, adjacent, size):
        if size < minimum_cells or np.count_nonzero(adjacent) < 3:
            return False
        low, high = np.quantile(observed[region], [0.2, 0.8])
        adjacent_low, adjacent_high = np.quantile(observed[adjacent], [0.2, 0.8])
        return max(low - adjacent_high, adjacent_low - high) >= 1.2

    _merge_islands(labels, occupied, feature_cells, preserve=preserve_tier)


def _vector_domains(labels, transform, *, refine_outlines=False):
    coverage_available = shapely.geos_version >= (3, 12, 0) and hasattr(
        shapely, "coverage_simplify"
    )
    if refine_outlines and not coverage_available:
        return None

    frame = Affine.identity() if refine_outlines else transform
    raw = [
        (shape(geometry), int(label))
        for geometry, label in rasterio.features.shapes(labels, transform=frame)
    ]
    if len(raw) > MAX_DOMAINS:
        raise ValueError("Too many local roof regions")
    domains, owners = [], []
    for geometry, owner in raw:
        for part in polygon_parts(shapely.make_valid(geometry)):
            domains.append(part)
            owners.append(owner)
    if len(domains) > MAX_DOMAINS:
        raise ValueError("Too many local roof regions")
    if refine_outlines:
        try:
            refined = refine_grid_outlines(domains, labels)
        except shapely.GEOSException:
            return None
        if refined is None:
            return None
        polygons, owners = refined
        matrix = transform.to_shapely()
        return tuple(
            (affinity.affine_transform(polygon, matrix), int(owner))
            for polygon, owner in zip(polygons, owners, strict=True)
        )

    if coverage_available and shapely.coverage_is_valid(domains):
        domains = shapely.coverage_simplify(
            domains, transform.a, simplify_boundary=False
        )
    return tuple(zip(domains, owners, strict=True))


def _fit_plane_grid(points, footprint, level_tolerance):
    from ..geometry_builders.lod2 import _ransac_planes

    occupied, transform, pixel = _grid(footprint)
    samples = _grid_samples(points, pixel * 0.85)
    detected = _ransac_planes(
        samples,
        max_planes=MAX_PLANES,
        iterations=240,
        min_inliers=max(16, len(samples) // 260),
        distance_threshold=0.18,
    )
    planes = np.array([[p.a, p.b, p.c] for p in detected if np.hypot(p.a, p.b) <= 2.0])
    if len(planes) < 2:
        raise ValueError("Insufficient support for multiple roof planes")
    rows, columns = np.where(occupied)
    sites = np.column_stack(transform * (columns + 0.5, rows + 0.5))
    cost, heights = _plane_cost(samples, sites, planes)
    labels = _assign_labels(cost, heights, occupied)
    planes = _merge_close_levels(
        planes, labels, sites, heights, occupied, level_tolerance
    )
    return planes, labels, occupied, heights, transform


def plane_region_candidates(
    footprint, points, ground, *, source_key, options, regularize=False
):
    """Yield supported plane fits, preferring simpler regions and outlines."""
    diagnostics = dict(accepted=False, rejection_reasons=[])
    points = np.asarray(points, dtype=float)
    if (
        not isinstance(footprint, Polygon)
        or footprint.is_empty
        or not footprint.is_valid
        or not np.isfinite(ground)
        or points.ndim != 2
        or points.shape[1] != 3
    ):
        diagnostics["rejection_reasons"].append(
            "Invalid footprint, roof observations or foundation"
        )
        yield RoofFitResult(None, diagnostics)
        return
    points = points[np.isfinite(points).all(axis=1)]
    points = points[shapely.intersects_xy(footprint, points[:, 0], points[:, 1])]
    if len(points) < max(36, options.min_points):
        diagnostics["rejection_reasons"].append("Sparse local-plane observations")
        yield RoofFitResult(None, diagnostics)
        return
    origin = np.floor(footprint.bounds[:2])
    local = affinity.translate(footprint, *-origin)
    test = np.arange(len(points)) % 5 == 0
    shifted = np.c_[points[:, :2] - origin, points[:, 2]]
    try:
        planes, labels, occupied, heights, transform = _fit_plane_grid(
            shifted[~test], local, min(options.face_inlier_distance, 0.6)
        )
    except (ValueError, shapely.GEOSException) as exc:
        diagnostics["rejection_reasons"].append(str(exc))
        yield RoofFitResult(None, diagnostics)
        return

    pixel = transform.a
    minimum_cells = max(3, np.clip(footprint.area / 650, 2, 12) / pixel**2)
    near = ndimage.distance_transform_edt(
        ~occupied, return_distances=False, return_indices=True
    )

    def evaluate(regions, *, refine_outlines):
        # Extend labels to the cleaning fringe, then validate the source roof.
        extended = regions[tuple(near)]
        refined = False
        try:
            domains = None
            if refine_outlines:
                domains = _vector_domains(extended, transform, refine_outlines=True)
                refined = domains is not None
            if domains is None:
                domains = _vector_domains(extended, transform)
            return _validate_model(
                footprint,
                planes,
                domains,
                origin,
                points[test],
                ground,
                source_key,
                options,
                refined,
            )
        except (ValueError, shapely.GEOSException) as exc:
            return RoofFitResult(
                None,
                dict(
                    accepted=False,
                    outline_refined=refined,
                    rejection_reasons=[str(exc)],
                ),
            )

    detailed = labels.copy()
    _merge_islands(detailed, occupied, minimum_cells)
    detail_fit = evaluate(detailed, refine_outlines=regularize)
    if regularize:
        simple = labels.copy()
        feature_cells = max(
            minimum_cells, np.clip(footprint.area / 160, 4, 48) / pixel**2
        )
        _regularize_details(simple, occupied, heights, minimum_cells, feature_cells)
        if not np.array_equal(simple, detailed):
            simple_fit = evaluate(simple, refine_outlines=True)
            coarse, fine = simple_fit.diagnostics, detail_fit.diagnostics
            if simple_fit.accepted and (
                not detail_fit.accepted
                or (
                    coarse["domains"] < fine["domains"]
                    and coarse["validation_median_error"]
                    <= fine["validation_median_error"] + 0.05
                    and coarse["validation_p90_error"]
                    <= fine["validation_p90_error"] + 0.15
                )
            ):
                coarse["details_regularized"] = True
                yield simple_fit

    yield detail_fit
    if detail_fit.diagnostics.get("outline_refined"):
        yield evaluate(detailed, refine_outlines=False)


def fit_plane_regions(footprint, points, ground, *, source_key, options):
    """Fit locally supported planes with grid-derived outlines."""
    return next(
        plane_region_candidates(
            footprint, points, ground, source_key=source_key, options=options
        )
    )


def _validate_model(
    footprint, planes, domains, origin, held_out, ground, source_key, options, refined
):
    diagnostics = dict(accepted=False, rejection_reasons=[], outline_refined=refined)
    world = tuple(
        (affinity.translate(domain, *origin), owner) for domain, owner in domains
    )
    model = PlaneRegionModel(
        source_key, "plane_regions", planes.ravel(), origin, planes, diagnostics, world
    )
    residual = abs(model.predict(held_out[:, :2]) - held_out[:, 2])
    if not np.isfinite(residual).all():
        diagnostics["rejection_reasons"].append(
            "Local roof regions do not cover the held-out observations"
        )
        return RoofFitResult(None, diagnostics)
    median, p90 = np.quantile(residual, [0.5, 0.9])
    patches = model.patches(footprint)
    if not patches:
        diagnostics["rejection_reasons"].append(
            "Local roof regions do not cover the footprint"
        )
        return RoofFitResult(None, diagnostics)
    clearance = min(
        np.min(p.height(np.asarray(p.polygon.exterior.coords))) - ground
        for p in patches
    )
    diagnostics.update(
        planes=len(planes),
        domains=len(patches),
        validation_points=len(held_out),
        validation_median_error=float(median),
        validation_p90_error=float(p90),
        minimum_clearance=float(clearance),
    )
    if median > options.median_error or p90 > options.p90_error:
        diagnostics["rejection_reasons"].append(
            "Local planes do not explain held-out roof observations"
        )
    if clearance < options.minimum_clearance:
        diagnostics["rejection_reasons"].append(
            "Local roof region approaches or crosses the foundation"
        )
    diagnostics["accepted"] = not diagnostics["rejection_reasons"]
    return RoofFitResult(model, diagnostics)
