from __future__ import annotations

from .context import attach_dataset_context
from .dataset import Dataset, DatasetDescriptor, DatasetBaseArgs, DatasetExportResult
from .package import DatasetPackage, load_model_package
from .publish import (
    DatasetPackageError,
    DatasetPublication,
    DatasetPublishConfigurationError,
    DatasetPublishError,
    DatasetUploadClient,
    DatasetUploadConflictError,
    DatasetUploadError,
    DatasetUploadInProgressError,
    DatasetUploadRateLimitError,
    PublishedFile,
)
from .schema import (
    DatasetArtifact,
    DatasetContext,
    DatasetIdentity,
    DatasetManifest,
    DatasetMetadata,
    DatasetPresentation,
    DatasetProvenance,
    DatasetRequest,
)

# Import dataset classes to trigger auto-registration
from .pointcloud import PointCloudDataset
from .buildings import BuildingDataset
from .city import CityDataset
from .terrain_surface_mesh import TerrainSurfaceMeshDataset
from .city_surface_mesh import CitySurfaceMeshDataset
from .printable_city_tiles import PrintableCityTilesDataset
from .city_flat_mesh import CityFlatMeshDataset
from .city_volume_mesh import CityVolumeMeshDataset
from .air_quality import AirQualityDataset
from .trees import TreesDataset
from .weather import WeatherDataset
from .weather_history import WeatherHistoryDataset
from .weather_forecast import WeatherForecastDataset
from .healthcare_facilities import HealthcareFacilitiesDataset
from .hydrology import HydrologyDataset
from .ocean import OceanDataset
from .footprints import FootprintsDataset
from .roads import RoadsDataset
from .satellite_imagery import SatelliteImageryDataset
from .space_syntax import SpaceSyntaxDataset
from .transit_vehicles import (
    TransitVehiclesDataset,
    BusesDataset,
    TramsDataset,
    TrainsDataset,
    MetrosDataset,
    FerriesDataset,
)
from .deso import DeSODataset
from .population_grid import PopulationGridDataset
from .statistical_localities import StatisticalLocalitiesDataset
from .built_up import BuiltUpDataset
from .settlement_class import SettlementClassDataset
from .smoke import SmokeDataset
from .calibration_grid import CalibrationGridDataset
from .orthophoto import OrthophotoDataset

# Import registry infrastructure from separate module to avoid circular imports
from .registry import (
    _register_dataset_class,
    register,
    register_class,
    unregister,
    list_datasets as list,
    get_dataset,
)

# Override module attributes with registered dataset instances
# This is necessary because importing from submodules makes the submodules
# themselves available as attributes, which would shadow the registered instances
point_cloud = get_dataset("point_cloud")
buildings = get_dataset("buildings")
building_footprints = get_dataset("building_footprints")
city = get_dataset("city")

terrain_surface_mesh = get_dataset("terrain_surface_mesh")
city_surface_mesh = get_dataset("city_surface_mesh")
printable_city_tiles = get_dataset("printable_city_tiles")
city_flat_mesh = get_dataset("city_flat_mesh")
city_volume_mesh = get_dataset("city_volume_mesh")
air_quality = get_dataset("air_quality")
trees = get_dataset("trees")
weather = get_dataset("weather")
weather_history = get_dataset("weather_history")
weather_forecast = get_dataset("weather_forecast")
healthcare_facilities = get_dataset("healthcare_facilities")
hydrology = get_dataset("hydrology")
ocean = get_dataset("ocean")
roads = get_dataset("roads")
satellite_imagery = get_dataset("satellite_imagery")
space_syntax = get_dataset("space_syntax")
transit_vehicles = get_dataset("transit_vehicles")
buses = get_dataset("buses")
trams = get_dataset("trams")
trains = get_dataset("trains")
metros = get_dataset("metros")
ferries = get_dataset("ferries")
deso = get_dataset("deso")
population_grid = get_dataset("population_grid")
statistical_localities = get_dataset("statistical_localities")
built_up = get_dataset("built_up")
settlement_class = get_dataset("settlement_class")
smoke = get_dataset("smoke")
calibration_grid = get_dataset("calibration_grid")
orthophoto = get_dataset("orthophoto")


_CATEGORY_ORDER = ("raw", "derived", "synthetic", "simulation", "unknown")


def info(print: bool = True) -> str | None:
    """Print the dataset catalogue, or return plain text with ``print=False``.

    Use ``datasets.<name>.info()`` for an individual dataset's parameter help.
    Explicit inspection is independent of the logging level.
    """
    import builtins
    from dtcc_core.common._display import format_info

    datasets_dict = list()
    sections = [
        (
            "",
            None,
            "Use datasets.<name>() to access a dataset.\n"
            "Use datasets.<name>.info() to see dataset parameters.",
        )
    ]
    for category, rows in _group_dataset_summary_rows(datasets_dict).items():
        sections.append(
            (
                f"{_format_category_title(category)} ({len(rows)})",
                ("Dataset", "Product", "Formats", "Source", "Web export"),
                rows,
            )
        )
    summary = format_info(f"DTCC Datasets ({len(datasets_dict)} available)", sections)
    if print:
        builtins.print(summary)
        return None
    return summary


def __getattr__(name):
    """
    Dynamic attribute lookup for registered datasets.

    This enables access like `datasets.pointcloud`.

    Parameters
    ----------
    name : str
        The attribute name being accessed.

    Returns
    -------
    DatasetDescriptor
        The registered dataset instance.

    Raises
    ------
    AttributeError
        If the attribute is not a registered dataset.
    """
    try:
        return get_dataset(name)
    except KeyError:
        raise AttributeError(f"module '{__name__}' has no attribute '{name}'")


def _group_dataset_summary_rows(
    datasets_dict: dict[str, DatasetDescriptor],
) -> dict[str, list[tuple[str, str, str, str, str]]]:
    grouped: dict[str, list[tuple[str, str, str, str, str]]] = {}
    for name, dataset in sorted(datasets_dict.items()):
        meta = dataset.describe()
        category = str(meta.get("data_category") or "unknown")
        grouped.setdefault(category, []).append(
            (
                name,
                _format_identifier(str(meta.get("result_kind") or "unknown")),
                _format_supported_formats(meta.get("supported_formats")),
                _dataset_source(dataset),
                _format_web_export(meta.get("export")),
            )
        )
    return {category: grouped[category] for category in _ordered_categories(grouped)}


def _ordered_categories(grouped: dict[str, list]) -> list[str]:
    known = [category for category in _CATEGORY_ORDER if category in grouped]
    extra = sorted(category for category in grouped if category not in _CATEGORY_ORDER)
    return known + extra


def _format_supported_formats(formats) -> str:
    if not formats:
        return "python object"
    return ", ".join(str(fmt) for fmt in formats)


def _format_web_export(entries) -> str:
    products = []
    for entry in entries or ():
        constrained = entry["constraints"]
        formats = (
            ", ".join(
                f"{fmt}*" if fmt in constrained else fmt for fmt in entry["web_formats"]
            )
            or "none"
        )
        product = entry["product"]
        products.append(formats if product is None else f"{product}: {formats}")
    return "; ".join(products) or "none"


def _dataset_source(dataset: DatasetDescriptor) -> str:
    return str(getattr(dataset, "source_service", None) or "dtcc-core")


def _format_category_title(category: str) -> str:
    return f"{_format_identifier(category).title()} Datasets"


def _format_identifier(value: str) -> str:
    return value.replace("_", " ")
