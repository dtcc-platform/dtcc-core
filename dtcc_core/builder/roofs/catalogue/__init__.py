"""Ordered catalogue of parametric lower-envelope roofs.

Each module defines PARAMETERS, candidates(context) yielding initial/lower/upper
parameter vectors, and planes(parameters, local_footprint_vertices). Fitting owns
optimization and selection; meshing consumes RoofPatch objects only.
"""

from . import flat, shed, gable, hip
from .profiles import AsymmetricGable, BrokenPitch

REGISTRY = {
    "flat": flat,
    "shed": shed,
    "gable": gable,
    "hip": hip,
    "asymmetric_gable": AsymmetricGable(),
    "gambrel": BrokenPitch(hipped=False),
    "mansard": BrokenPitch(hipped=True),
}
