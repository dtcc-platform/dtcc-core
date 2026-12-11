"""clean_surface keeps the side a surface faces."""

import numpy as np
import pytest

from dtcc_core.builder.polygons.surface import clean_surface
from dtcc_core.model import Surface

SQUARE = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 4.0, 0.0], [0.0, 4.0, 0.0]])
HOLE = np.array([[1.0, 1.0, 0.0], [1.0, 2.0, 0.0], [2.0, 2.0, 0.0], [2.0, 1.0, 0.0]])
WALL = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 0.0, 3.0], [0.0, 0.0, 3.0]])
ROOF = np.array([[0.0, 0.0, 3.0], [4.0, 0.0, 3.0], [4.0, 4.0, 5.0], [0.0, 4.0, 5.0]])
# A gable wall whose base corner is off: its sloped edge crosses its base.
BOWTIE = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 6.0], [4.0, 0.0, 0.5], [0.0, 0.0, 0.5]])


def _normal(vertices):
    """Newell normal: the direction the ring faces."""
    rolled = np.roll(vertices, -1, axis=0)
    return np.cross(vertices - vertices[0], rolled - vertices[0]).sum(axis=0)


@pytest.mark.parametrize(
    "vertices, holes",
    [
        (SQUARE, []),
        (SQUARE[::-1], []),
        (SQUARE, [HOLE]),
        (WALL, []),
        (WALL[::-1], []),
        (ROOF, []),
        (ROOF[::-1], []),
        (BOWTIE, []),
    ],
    ids=["up", "down", "holed", "wall", "wall-back", "roof", "roof-down", "bowtie"],
)
def test_clean_surface_keeps_the_side_the_surface_faces(vertices, holes):
    cleaned = clean_surface(Surface(vertices=vertices, holes=holes))

    assert np.dot(_normal(cleaned.vertices), _normal(vertices)) > 0
    for hole in cleaned.holes:
        # A hole winds against its exterior.
        assert np.dot(_normal(hole), _normal(vertices)) < 0
