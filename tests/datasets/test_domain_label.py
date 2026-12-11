"""Size of the requested domain shown in dataset previews."""

import pytest

from dtcc_core import datasets
from dtcc_core.datasets.presentation import _requested_domain_label
from dtcc_core.datasets.registry import list_datasets
from dtcc_core.datasets.schema import DatasetRequest
from dtcc_core.reproject.bounds import bounds_to_wgs84

SWEREF_BOX = (319000.0, 6399000.0, 319500.0, 6399300.0)
WGS84_BOX = bounds_to_wgs84(SWEREF_BOX, "EPSG:3006")

BOUNDS_CRS_DATASETS = [
    "air_quality",
    "hydrology",
    "ocean",
    "weather",
    "transit_vehicles",
    "buses",
    "trams",
    "trains",
    "metros",
    "ferries",
    "calibration_grid",
    "smoke",
    "printable_city_tiles",
]


def _label(name, bounds, crs):
    dataset = datasets.get_dataset(name)
    args = dataset.validate({"bounds": bounds, "crs": crs})
    return _requested_domain_label(dataset.create_context(args))


@pytest.mark.parametrize("name", BOUNDS_CRS_DATASETS)
def test_wgs84_request_bounds_are_labelled_with_their_geodesic_size(name):
    assert _label(name, WGS84_BOX, "EPSG:4326") == "513 m x 322 m"


@pytest.mark.parametrize("name", BOUNDS_CRS_DATASETS)
def test_projected_request_bounds_are_labelled_with_their_extent(name):
    assert _label(name, SWEREF_BOX, "EPSG:3006") == "500 m x 300 m"


@pytest.mark.parametrize(
    ("bounds", "crs", "label"),
    [
        ((*SWEREF_BOX[:2], 0.0, *SWEREF_BOX[2:], 50.0), "EPSG:3006", "500 m x 300 m"),
        ((*WGS84_BOX[:2], 0.0, *WGS84_BOX[2:], 50.0), "EPSG:4326", "513 m x 322 m"),
    ],
)
def test_six_value_bounds_are_labelled_by_their_horizontal_extent(bounds, crs, label):
    assert _label("smoke", bounds, crs) == label


def test_footprints_output_crs_does_not_change_the_bounds_label():
    assert _label("building_footprints", SWEREF_BOX, "EPSG:4326") == "500 m x 300 m"


def test_only_datasets_whose_crs_is_the_bounds_crs_declare_it():
    declared = sorted(
        name
        for name, dataset in list_datasets().items()
        if getattr(dataset, "crs_describes_bounds", False)
    )
    assert declared == sorted(BOUNDS_CRS_DATASETS)


def test_unregistered_dataset_keeps_the_extent_label():
    request = DatasetRequest(
        dataset_name="not_registered",
        parameters={"crs": "EPSG:4326"},
        bounds=list(SWEREF_BOX),
    )

    class _Context:
        pass

    context = _Context()
    context.request = request
    assert _requested_domain_label(context) == "500 m x 300 m"
