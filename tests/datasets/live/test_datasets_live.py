"""Live checks that each downloading dataset still returns data upstream.

Each case builds one dataset over a small Gothenburg bbox, so a failure points
at the dataset and the upstream service behind it. Besides arriving and not
being empty, each result must still look right: its CRS and location, the
fields downstream code relies on, and loose ranges of values (see
``live_checks``). A provider that changes its format while still answering
normally then fails the case with a message that says what changed.

SMHI, roads, orthophoto and transit datasets have their own live test files.
Transient upstream failures skip, as described in ``live_policy``, and so does
a satellite image that is almost one near-white colour, which cloud or snow
over the bbox gives.

Downloads are cached, so a warm local cache can answer a case without
contacting its upstream. CI starts with an empty cache.

Run with ``DTCC_LIVE_DATASET_TESTS=1 pytest tests/datasets/live``.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pytest

import dtcc_core.datasets as datasets
from dtcc_core.model import (
    BuildingCollection,
    City,
    DeSO,
    FootprintCollection,
    Mesh,
    PointCloud,
    Raster,
    RoadNetwork,
    TreeCollection,
)
from tests.datasets.live import live_checks as checks
from tests.datasets.live.live_policy import skip_if_transient

pytestmark = pytest.mark.live

# 200 m x 200 m in central Gothenburg (EPSG:3006), inside one LiDAR tile.
SMALL_BBOX = (319_700.0, 6_397_800.0, 319_900.0, 6_398_000.0)


@dataclass(frozen=True)
class LiveDatasetCase:
    """One dataset call and the upstream service it exercises."""

    dataset: str
    upstream: str
    expected_type: type
    is_populated: Callable[[Any], bool]
    check: Callable[[Any, tuple[float, ...]], list[str]]
    kwargs: dict[str, Any] = field(default_factory=dict)
    # Returns a reason when this result cannot be judged, so the case skips.
    inconclusive: Callable[[Any], str | None] | None = None

    @property
    def id(self) -> str:
        source = self.kwargs.get("source")
        return f"{self.dataset}-{source}" if source else self.dataset


CASES = [
    LiveDatasetCase(
        dataset="point_cloud",
        upstream="DTCC LiDAR server (Lantmäteriet)",
        expected_type=PointCloud,
        is_populated=lambda pc: len(pc.points) > 0,
        check=checks.check_point_cloud,
    ),
    LiveDatasetCase(
        dataset="building_footprints",
        upstream="DTCC GeoPackage server (Lantmäteriet)",
        expected_type=FootprintCollection,
        is_populated=lambda fc: len(fc) > 0,
        check=lambda fc, bbox: checks.check_footprints(fc, bbox, (5, 300)),
        kwargs={"source": "LM"},
    ),
    LiveDatasetCase(
        dataset="building_footprints",
        upstream="OpenStreetMap Overpass",
        expected_type=FootprintCollection,
        is_populated=lambda fc: len(fc) > 0,
        check=lambda fc, bbox: checks.check_footprints(fc, bbox, (1, 300)),
        kwargs={"source": "OSM"},
    ),
    LiveDatasetCase(
        dataset="buildings",
        upstream="DTCC LiDAR + GeoPackage servers (Lantmäteriet)",
        expected_type=BuildingCollection,
        is_populated=lambda bc: len(bc) > 0,
        check=checks.check_buildings,
    ),
    LiveDatasetCase(
        dataset="city",
        upstream="DTCC LiDAR + GeoPackage servers (Lantmäteriet)",
        expected_type=City,
        is_populated=lambda city: len(city.buildings) > 0,
        check=checks.check_city,
    ),
    LiveDatasetCase(
        dataset="terrain_surface_mesh",
        upstream="DTCC LiDAR server (Lantmäteriet)",
        expected_type=Mesh,
        is_populated=lambda mesh: len(mesh.faces) > 0,
        check=checks.check_terrain_mesh,
    ),
    LiveDatasetCase(
        dataset="trees",
        upstream="DTCC LiDAR server (Lantmäteriet)",
        expected_type=TreeCollection,
        is_populated=lambda trees: len(trees) > 0,
        check=checks.check_trees,
    ),
    LiveDatasetCase(
        dataset="space_syntax",
        upstream="OpenStreetMap Overpass",
        expected_type=RoadNetwork,
        is_populated=lambda roads: len(roads.edges) > 0,
        check=checks.check_road_network,
    ),
    LiveDatasetCase(
        dataset="deso",
        upstream="SCB DeSO geometry + statistics API",
        expected_type=DeSO,
        # SCB suppresses some area values (NaN, stored as None), so one
        # published value is enough to show the statistics API answered.
        is_populated=lambda deso: any(
            area.attributes.get("population_total") is not None for area in deso.areas
        ),
        check=checks.check_deso,
        kwargs={"statistics": ["population"]},
    ),
    LiveDatasetCase(
        dataset="built_up",
        upstream="GHSL built-up surface (JRC)",
        expected_type=Raster,
        # Cells outside the GHSL extent are NaN; central Gothenburg is built up.
        is_populated=lambda raster: np.nanmax(raster.data) > 0,
        check=checks.check_built_up,
    ),
    LiveDatasetCase(
        dataset="satellite_imagery",
        upstream="Digital Earth Sweden (STAC + WMS)",
        expected_type=Raster,
        # Band 4 is alpha: some pixels must hold imagery.
        is_populated=lambda raster: bool((raster.data[..., 3] > 0).any()),
        check=checks.check_satellite_imagery,
        # Searching 180 days back finds a scene with at most the default 10%
        # cloud also in the cloudy winter months. Accepting any cloud cover
        # picked fully cloud-covered scenes.
        kwargs={"search_days": 180},
        inconclusive=checks.flat_satellite_image,
    ),
]


@pytest.mark.parametrize("case", CASES, ids=[case.id for case in CASES])
def test_dataset_live(case: LiveDatasetCase) -> None:
    """Build the dataset from live data and check it is not empty and looks right."""
    build = getattr(datasets, case.dataset)
    # strict_live makes datasets that support it raise instead of returning a
    # partial result. The others ignore it and raise on upstream failures anyway.
    try:
        result = build(bounds=SMALL_BBOX, strict_live=True, **case.kwargs)
    except Exception as exc:
        skip_if_transient(exc, f"{case.id} ({case.upstream})")
        raise

    assert isinstance(result, case.expected_type), (
        f"{case.id} ({case.upstream}) returned {type(result).__name__}, "
        f"expected {case.expected_type.__name__}"
    )
    assert case.is_populated(result), (
        f"{case.id} ({case.upstream}) returned an empty result"
    )
    problems = case.check(result, SMALL_BBOX)
    checks.assert_looks_right(problems, case.upstream)
    # Only a result that passes every check may still be inconclusive.
    reason = case.inconclusive(result) if case.inconclusive else None
    if reason:
        pytest.skip(f"{case.id} ({case.upstream}): {reason}")
