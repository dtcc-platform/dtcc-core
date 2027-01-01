"""Resolve source-labelled cleaned cells and transfer ephemeral fitted roofs."""

import time
from dataclasses import dataclass, field, replace
from functools import partial

import numpy as np
from shapely import affinity
from shapely.errors import GEOSException

from ...common.progress import report_progress
from ...model import GeometryType
from ..cleaning.blocks import source_footprint, source_id
from ..geometry_policy import COINCIDENCE
from ..roofs import RoofFitResult, RoofPatch, fit_roof
from ..roofs.automatic import fit_automatic
from ..roofs.partition import polygon_parts
from ..roofs.types import RoofFitOptions
from .roof_interfaces import RoofAssemblyError, node_interfaces
from .roof_validation import validate_partition


@dataclass
class RoofBlock:
    """Cleaned output polygon with fitted and fallback patches and source identities."""

    output: int
    polygon: object
    patches: list
    lod1_patches: list
    source_keys: list[str]
    subdivision_audit: dict = field(default_factory=dict)
    plane_fallbacks: dict = field(default_factory=dict)


def _transfer_roof(model, target, output, ground):
    patches = model.patches(target, block_id=output)
    validate_partition(patches, target)
    if any(
        np.min(p.height(np.asarray(p.polygon.exterior.coords))) <= ground
        for p in patches
    ):
        raise ValueError("Transferred roof intersects the source foundation")
    return patches


def source_roofs(
    city,
    cleaned,
    selected,
    *,
    options,
    reused=False,
    method="catalogue",
    detail=0.5,
    clip_boundary=None,
):
    """Use exact cleaner associations; never recover partitions by proximity."""
    fitted, plane_fits, rows, blocks = {}, {}, [], []
    for index, (polygon, output) in enumerate(selected):
        cells = cleaned.output_cells[output] if cleaned.output_cells else []
        from ..cleaning.subdivision import canonical_source_subdivision

        source_keys = {}
        for _, label in cells:
            building_index, part_index = cleaned.labels[label]
            source = city.buildings[building_index]
            if part_index is not None:
                source = source.building_parts[part_index]
            source_keys[label] = str(source_id(source))
        try:
            polygon, cells, subdivision = canonical_source_subdivision(
                cells,
                domain=polygon,
                source_keys=source_keys,
                preserve_outline=clip_boundary is not None
                and polygon.intersects(clip_boundary),
            )
        except ValueError as exc:
            raise RoofAssemblyError(
                f"LOD2 cleaned_subdivision block {output}: {exc}", block_ids=[output]
            ) from exc
        from shapely.ops import unary_union

        grouped_cells = {}
        for cell, label in cells:
            grouped_cells.setdefault(label, []).append(cell)
        cells = [
            (unary_union(parts), label)
            for label, parts in sorted(grouped_cells.items())
        ]
        keys, patches, plane_fallbacks = [], [], {}
        from ..cleaning.levels import group_levels

        original_cells = cleaned.output_cells[output] if cleaned.output_cells else []
        labels = sorted({label for _, label in original_cells})
        levels = (
            dict(
                zip(
                    labels,
                    group_levels(
                        [cleaned.label_roof_z[label] for label in labels],
                        [
                            sum(p.area for p, i in original_cells if i == label)
                            for label in labels
                        ],
                        detail,
                    ),
                )
            )
            if labels
            else {}
        )
        fallback = []
        for cell, label in cells:
            key = source_keys[label]
            for piece in polygon_parts(cell):
                fallback.append(
                    RoofPatch(
                        piece,
                        np.asarray(piece.centroid.coords[0]),
                        np.array([0.0, 0.0, levels[label]]),
                        key,
                        len(fallback),
                        output,
                    )
                )
        if not cells:
            for piece in polygon_parts(polygon):
                fallback.append(
                    RoofPatch(
                        piece,
                        np.asarray(piece.centroid.coords[0]),
                        np.array([0.0, 0.0, cleaned.output_roof_z[output]]),
                        f"block:{output}:cleaner-fallback",
                        len(fallback),
                        output,
                    )
                )
        for cell, label in cells:
            target = cell
            if target.is_empty or target.area <= 0:
                continue
            building_index, part_index = cleaned.labels[label]
            parent = city.buildings[building_index]
            source = parent if part_index is None else parent.building_parts[part_index]
            key = str(source_id(source))
            keys.append(key)
            transferred = None
            if label not in fitted:
                footprint = source_footprint(source)
                evidence = (
                    "preserved source footprint"
                    if "source_footprint" in source.attributes
                    else "source LOD0 footprint"
                )
                if footprint is None:
                    footprint = cleaned.label_polygons[label]
                    evidence = "label footprint"
                cloud = source.get_geometry(GeometryType.POINT_CLOUD)
                points = (
                    np.asarray(cloud.points) if cloud is not None else np.empty((0, 3))
                )
                try:
                    ground = float(
                        source.attributes.get(
                            "ground_height",
                            parent.attributes.get("ground_height", np.nan),
                        )
                    )
                except (TypeError, ValueError):
                    ground = float("nan")
                started = time.perf_counter()
                if reused and "source_footprint" not in source.attributes:
                    result = RoofFitResult(
                        None,
                        dict(
                            accepted=False,
                            rejection_reasons=[
                                "original source footprint unavailable on previously cleaned source"
                            ],
                        ),
                    )
                    evidence = (
                        "cleaned cell only; original orientation evidence unavailable"
                    )
                elif method == "auto":
                    result, transferred = fit_automatic(
                        footprint,
                        points,
                        ground,
                        source_key=key,
                        options=options,
                        admit=partial(
                            _transfer_roof, target=target, output=output, ground=ground
                        ),
                    )
                    if result.diagnostics.get("method") == "catalogue":
                        from ..roofs.segmented import fit_plane_regions

                        plane_fits[label] = (
                            partial(
                                fit_plane_regions,
                                footprint,
                                points,
                                ground,
                                source_key=key,
                                options=options or RoofFitOptions(),
                            ),
                            ground,
                        )
                elif method == "ransac":
                    from ..roofs.ransac import fit_ransac

                    result = fit_ransac(
                        footprint, points, float(ground), source_key=key
                    )
                else:
                    result = fit_roof(
                        footprint,
                        points,
                        float(ground),
                        source_key=key,
                        options=options,
                    )
                fitted[label] = result
                row = dict(
                    source_key=key,
                    source_id=str(source_id(source)),
                    label=label,
                    building_index=building_index,
                    part_index=part_index,
                    evidence=evidence,
                    ground_height=float(ground) if np.isfinite(ground) else None,
                    points=len(points),
                    shape=result.model.shape if result.model else None,
                    parameters=result.model.parameters.tolist()
                    if result.model
                    else None,
                    fit_seconds=time.perf_counter() - started,
                    outcome="candidate_fit" if result.accepted else "lod1_fallback",
                    diagnostics=result.diagnostics,
                )
                if part_index is not None and cloud is None:
                    row["diagnostics"]["rejection_reasons"].append(
                        "source part has no observations; parent pooling is not used"
                    )
                rows.append(row)
            result = fitted[label]
            if label in plane_fits:
                fit, ground = plane_fits[label]
                plane_fallbacks[key] = (
                    fit,
                    partial(
                        _transfer_roof, target=target, output=output, ground=ground
                    ),
                )
            if result.accepted:
                try:
                    if transferred is None:
                        transferred = result.model.patches(target, block_id=output)
                        validate_partition(transferred, target)
                except (ValueError, RuntimeError) as exc:
                    result.diagnostics.setdefault("transfer_rejections", []).append(
                        str(exc)
                    )
                    for row in rows:
                        if row.get("source_key") == key:
                            row["outcome"] = "lod1_fallback"
                    patches.extend(
                        p
                        for p in fallback
                        if p.source_key == key
                        and p.polygon.intersection(target).area > 0
                    )
                else:
                    patches.extend(transferred)
            else:
                patches.extend(
                    p
                    for p in fallback
                    if p.source_key == key and p.polygon.intersection(target).area > 0
                )
        block = RoofBlock(
            output,
            polygon,
            patches,
            fallback,
            list(dict.fromkeys(keys)),
            subdivision,
            plane_fallbacks,
        )
        if not cells:
            # The cleaner deliberately discarded the partition. Its single
            # output roof is the only correspondence that remains available.
            block.patches = list(block.lod1_patches)
            rows.append(
                dict(
                    block_id=output,
                    source_keys=[],
                    outcome="lod1_fallback",
                    diagnostics=dict(
                        accepted=False,
                        rejection_reasons=[
                            "cleaner retained no source cells; source partition unavailable"
                        ],
                    ),
                )
            )
        blocks.append(block)
        report_progress(
            current=index + 1,
            total=len(selected),
            message=f"Fitted LOD2 roof group {index + 1}/{len(selected)}",
        )
    return blocks, rows


def validate_roof_clearance(patches, contact):
    """Require positive clearance against the block floor and exterior seam."""
    worst = min(
        contact.clearances(patches).values(),
        key=lambda item: item["clearance_m"],
        default=None,
    )
    if worst is None:
        return None
    if worst["clearance_m"] <= COINCIDENCE:
        reference = (
            "block minimum terrain"
            if worst["reference"] == "block_minimum_dem"
            else "exterior terrain"
        )
        raise RoofAssemblyError(
            f"Roof meets or crosses the terrain at {worst['xy']}: "
            f"block {worst['block_id']}, source {worst['source_key']}, "
            f"patch {worst['patch_id']}, roof {worst['roof_m']:.9g} m, "
            f"{reference} {worst['terrain_m']:.9g} m, "
            f"clearance {worst['clearance_m']:.9g} m",
            block_ids=[worst["block_id"]],
        )
    return worst


def _minimum_roof_height(patch):
    return min(
        float(np.min(patch.height(np.asarray(ring.coords))))
        for ring in [patch.polygon.exterior, *patch.polygon.interiors]
    )


def _terrain_rejections(patches, bases, contact):
    if contact is not None:
        for item in contact.clearances(patches).values():
            if item["clearance_m"] <= COINCIDENCE:
                reference = (
                    "block minimum terrain elevation"
                    if item["reference"] == "block_minimum_dem"
                    else "exterior terrain"
                )
                yield (
                    item["source_key"],
                    dict(item, reason=f"roof meets or crosses the {reference}"),
                )
        return
    for patch in patches:
        minimum = _minimum_roof_height(patch)
        if minimum <= bases[patch.block_id] + COINCIDENCE:
            yield (
                patch.source_key,
                dict(
                    block_id=patch.block_id,
                    patch_id=patch.patch_id,
                    minimum_roof_m=minimum,
                    foundation_m=bases[patch.block_id],
                    reason="transferred affine roof intersects its terrain foundation",
                ),
            )


def _retry_local_planes(patches, blocks, rows, rejected, bases, contact, offset):
    """Try the second automatic candidate when a catalogue fit fails admission."""
    for row in rows:
        key = row.get("source_key")
        if key not in rejected:
            continue
        affected = [block for block in blocks if key in block.plane_fallbacks]
        if not affected:
            continue
        started = time.perf_counter()
        fit, _ = affected[0].plane_fallbacks[key]
        result = fit()
        row["fit_seconds"] += time.perf_counter() - started
        replacements = {}
        try:
            if not result.accepted:
                raise ValueError("; ".join(result.diagnostics["rejection_reasons"]))
            for block in affected:
                _, transfer = block.plane_fallbacks[key]
                candidate = [
                    replace(
                        patch,
                        polygon=affinity.translate(patch.polygon, *-offset),
                        origin=patch.origin - offset,
                    )
                    for patch in transfer(result.model)
                ]
                neighbors = [
                    patch
                    for patch in patches
                    if patch.block_id == block.output and patch.source_key != key
                ]
                domains = {
                    i: affinity.translate(patch.polygon, *-offset)
                    for i, patch in enumerate(block.lod1_patches)
                }
                trial = node_interfaces(
                    [*neighbors, *candidate], height_crossings=False, domains=domains
                )
                for source_key, failure in _terrain_rejections(trial, bases, contact):
                    if source_key == key:
                        raise ValueError(failure["reason"])
                replacements[block.output] = trial
        except (ValueError, RuntimeError, GEOSException) as exc:
            rejected[key].append(dict(stage="plane_regions", reason=str(exc)))
            continue
        original_rejections = rejected.pop(key)
        patches = [patch for patch in patches if patch.block_id not in replacements] + [
            patch for trial in replacements.values() for patch in trial
        ]
        row.update(
            shape=result.model.shape,
            parameters=result.model.parameters.tolist(),
            outcome="candidate_fit",
            diagnostics=dict(
                result.diagnostics,
                method="plane_regions",
                previous_attempts=[
                    dict(
                        method="catalogue",
                        rejection_reasons=[
                            item["reason"] for item in original_rejections
                        ],
                    )
                ],
            ),
        )
    return patches


def admit_roofs(patches, blocks, rows, bases, *, contact=None, offset):
    """Select roofs with positive terrain clearance before shell meshing."""
    rejected = {}
    for row in rows:
        if row.get("diagnostics", {}).get("transfer_rejections"):
            rejected.setdefault(row["source_key"], []).append(
                dict(
                    stage="roof_transfer",
                    reason="; ".join(row["diagnostics"]["transfer_rejections"]),
                )
            )
    for key, failure in _terrain_rejections(patches, bases, contact):
        rejected.setdefault(key, []).append(failure)
    if rejected:
        patches = _retry_local_planes(
            patches, blocks, rows, rejected, bases, contact, offset
        )
    levels = {}
    for block in blocks:
        for patch in block.lod1_patches:
            levels.setdefault((patch.block_id, patch.source_key), set()).add(
                float(patch.coefficients[2])
            )
    for row in rows:
        key = row.get("source_key")
        if row["outcome"] == "candidate_fit" or key in rejected:
            if key in rejected:
                row.update(
                    outcome="lod1_fallback",
                    admission=dict(
                        accepted=False, rejections=rejected[key], stage="roof_geometry"
                    ),
                )
            else:
                row.update(
                    outcome="accepted_fit",
                    admission=dict(accepted=True, stage="roof_geometry"),
                )
    result = []
    for patch in patches:
        if patch.source_key in rejected:
            choices = levels.get((patch.block_id, patch.source_key), set())
            if len(choices) != 1:
                raise RoofAssemblyError(
                    "Roof admission needs one declared flat source model: "
                    + patch.source_key,
                    block_ids=[patch.block_id],
                )
            level = next(iter(choices))
            if contact is None and level <= bases[patch.block_id] + COINCIDENCE:
                raise RoofAssemblyError(
                    "Declared source roof is below its terrain foundation: "
                    + patch.source_key,
                    block_ids=[patch.block_id],
                )
            patch = replace(patch, coefficients=np.array([0.0, 0.0, level]))
        result.append(patch)
    if contact is not None:
        validate_roof_clearance(result, contact)
    return result
