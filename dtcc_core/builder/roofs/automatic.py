"""Select the first catalogue or local-plane fit admitted by the caller."""

import numpy as np
from shapely.errors import GEOSException

from .catalogue import REGISTRY
from .fitting import fit_roof
from .types import RoofFitOptions, RoofFitResult


def _automatic_fits(footprint, points, ground, *, source_key, options):
    from .segmented import plane_region_candidates

    settings = dict(source_key=source_key, options=options)
    yield "catalogue", fit_roof(footprint, points, ground, **settings)
    for result in plane_region_candidates(
        footprint, points, ground, regularize=True, **settings
    ):
        yield "plane_regions", result


def fit_automatic(footprint, points, ground, *, source_key, admit, options=None):
    """Apply the same two-stage roof selection to building solids and city meshes."""
    if not np.isfinite(ground):
        return RoofFitResult(
            None, dict(accepted=False, rejection_reasons=["missing ground height"])
        ), None
    options = RoofFitOptions(shapes=tuple(REGISTRY)) if options is None else options
    attempts = []
    for method, result in _automatic_fits(
        footprint, points, ground, source_key=source_key, options=options
    ):
        reasons = list(result.diagnostics.get("rejection_reasons", []))
        if result.accepted:
            try:
                admitted = admit(result.model)
            except (ValueError, RuntimeError, GEOSException) as exc:
                reasons.append(str(exc))
            else:
                if admitted is not None:
                    diagnostics = dict(
                        result.diagnostics, method=method, previous_attempts=attempts
                    )
                    return RoofFitResult(result.model, diagnostics), admitted
                reasons.append("roof geometry could not be admitted")
        attempts.append(dict(method=method, rejection_reasons=reasons))
    return RoofFitResult(
        None, dict(accepted=False, attempts=attempts, rejection_reasons=reasons)
    ), None
