"""City previews with healthcare markers and an optional terrain basemap."""

from copy import copy
from datetime import date
from io import BytesIO

import numpy as np

from .style import require_matplotlib, show_plot

_MAP_URL = "https://sgx.geodatenzentrum.de/wms_topplus_open"
_MAP_CRS = "EPSG:3857"
_MAP_SIZE = 512
_MAP_SOURCES = (
    "https://sgx.geodatenzentrum.de/web_public/gdz/datenquellen/"
    "datenquellen_topplusopen.html"
)


def _download_basemap(bounds):
    from PIL import Image

    from ..io._http_client import http_client

    params = {
        "SERVICE": "WMS",
        "VERSION": "1.1.1",
        "REQUEST": "GetMap",
        "LAYERS": "web_light",
        "STYLES": "",
        "SRS": _MAP_CRS,
        "BBOX": ",".join(str(value) for value in bounds),
        "WIDTH": str(_MAP_SIZE),
        "HEIGHT": str(_MAP_SIZE),
        "FORMAT": "image/png",
    }
    with http_client(max_download_bytes=2 * 1024 * 1024) as client:
        body = client.bytes(_MAP_URL, params=params, headers={"Accept": "image/png"})
    try:
        with Image.open(BytesIO(body), formats=["PNG"]) as image:
            if image.size != (_MAP_SIZE, _MAP_SIZE):
                raise ValueError(f"Unexpected TopPlusOpen map size: {image.size}")
            return np.asarray(image.convert("RGB"))
    except OSError as exc:
        raise ValueError("TopPlusOpen did not return a readable PNG basemap") from exc


def _terrain_basemap(mesh, crs):
    from pyproj import Transformer

    matrix = mesh.transform.affine
    vertices = mesh.vertices @ matrix[:3, :3].T + matrix[:3, 3]
    project = Transformer.from_crs(crs, _MAP_CRS, always_xy=True)
    map_x, map_y = project.transform(vertices[:, 0], vertices[:, 1])
    xmin, ymin, xmax, ymax = map_x.min(), map_y.min(), map_x.max(), map_y.max()
    rgb = _download_basemap((xmin, ymin, xmax, ymax))

    x, y = np.column_stack((map_x, map_y))[mesh.faces].mean(axis=1).T
    rows = ((ymax - y) / (ymax - ymin) * _MAP_SIZE).astype(int)
    cols = ((x - xmin) / (xmax - xmin) * _MAP_SIZE).astype(int)
    return rgb[rows.clip(0, _MAP_SIZE - 1), cols.clip(0, _MAP_SIZE - 1)] / 255


def plot_healthcare_context(city, facilities, *, ax=None, basemap=False, show=True):
    """Plot city buildings and terrain with named markers above facility locations.

    The city needs an elevation raster. Each facility needs a named location
    point in the city's coordinate system. With `basemap=True`, drape BKG
    TopPlusOpen over the georeferenced terrain mesh using the live WMS.
    """
    from ..io.geojson import resolve_source_crs
    from ..model import GeometryType
    from .model import _plot_model

    plt = require_matplotlib("healthcare context plots")
    terrain = city.terrain
    if terrain.raster is None:
        raise ValueError("Healthcare context plots require an elevation raster")
    facecolors = None
    if basemap:
        mesh = terrain.mesh
        if mesh is None or not len(mesh.faces):
            raise ValueError("A basemap requires a terrain mesh")
        crs = (
            mesh.transform.srs
            or terrain.raster.crs
            or resolve_source_crs(city, [terrain, mesh])
        )
        facecolors = {id(mesh): _terrain_basemap(mesh, crs)}

    preview = copy(city)
    preview.geometry = city.geometry.copy()
    preview.remove_geometry(GeometryType.POINT_CLOUD)
    if ax is None:
        ax = plt.figure(figsize=(11, 8)).add_subplot(projection="3d")
    ax.computed_zorder = False
    ax.set_autoscale_on(False)
    _plot_model(
        preview,
        ax=ax,
        lod=None,
        representation=None,
        field=None,
        max_elements=250_000,
        theme="light",
        show=False,
        mesh_facecolors=facecolors,
        polygon_edgecolor="#26352D55",
    )
    ax.view_init(elev=42, azim=-70)
    ax.set_title("Healthcare facilities and reconstructed buildings", fontsize=16)
    ax.set_prop_cycle(color=["#AD2444", "#304E9E", "#08787E", "#654583"])

    marker_z = ax.get_zlim()[1] + 8
    ax.set_zlim(top=marker_z + 12)
    marker = dict(marker="P", markevery=[1], markersize=12, markeredgecolor="white")
    for facility in facilities:
        point = facility.get_geometry(id="location")
        x, y = point.x, point.y
        ground_z = terrain.raster.get_value(x, y)
        name = facility.attributes["name"]
        ax.plot([x, x], [y, y], [ground_z, marker_z], label=name, zorder=5, **marker)
    if ax.lines:
        ax.legend(loc="upper left", frameon=False, labelcolor="#172536")
    if basemap:
        ax.text2D(
            0.5,
            0.055,
            f"TopPlusOpen · © BKG ({date.today().year}) dl-de/by-2-0"
            f"\nData sources: {_MAP_SOURCES}",
            transform=ax.transAxes,
            color="#4F5860",
            fontsize=8,
            ha="center",
            url=_MAP_SOURCES,
        )
    show_plot(show)
    return ax
