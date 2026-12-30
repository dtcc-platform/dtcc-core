"""Read Västra Götalandsregionen's published healthcare locations."""

import csv
from dataclasses import dataclass
from email.utils import parsedate_to_datetime
from io import StringIO

from .._http_client import http_client

VGR_CRS = "EPSG:3006"
VGR_LICENSE = "CC0-1.0"


@dataclass(frozen=True)
class _VGRDistribution:
    name: str
    catalog_url: str
    csv_url: str
    coverage: str
    northing_column: str
    easting_column: str
    hsa_column: str | None = None
    license: str = VGR_LICENSE


VGR_DISTRIBUTIONS = {
    "primary_care_centre": _VGRDistribution(
        name="Vårdcentraler i Vårdval vårdcentral",
        catalog_url="https://www.dataportal.se/datasets/197_1241",
        csv_url="https://vgregion.entryscape.net/store/7/resource/47",
        coverage="Västra Götaland, Sweden (participating Vårdval Vårdcentral units)",
        northing_column="x",
        easting_column="y",
        hsa_column="hsaid",
    ),
    "hospital": _VGRDistribution(
        name="Sjukhus",
        catalog_url="https://www.dataportal.se/datasets/197_1248",
        csv_url="https://vgregion.entryscape.net/store/7/resource/39",
        coverage="Västra Götaland, Sweden (published hospital locations)",
        northing_column="xkoord",
        easting_column="ykoord",
    ),
}

# An envelope with margin around Västra Götaland to detect wrong axes or units.
_VGR_COORDINATE_ENVELOPE = (200_000, 6_250_000, 550_000, 6_650_000)


def _download_vgr_csv(distribution):
    with http_client(max_download_bytes=2 * 1024 * 1024) as client:
        response = client.request(distribution.csv_url, headers={"Accept": "text/csv"})
    modified = response.headers.get("last-modified")
    try:
        modified_at = parsedate_to_datetime(modified).isoformat() if modified else None
    except ValueError:
        modified_at = None
    return response, modified_at


def _parse_vgr_csv(response, facility_type, distribution):
    reader = csv.DictReader(StringIO(response.text("utf-8-sig")), strict=True)
    north, east = distribution.northing_column, distribution.easting_column
    if not {"namn", north, east}.issubset(reader.fieldnames or ()):
        raise ValueError(
            f"VGR healthcare CSV is missing namn, {north} or {east} columns."
        )

    facilities = []
    for row in reader:
        # The CSV follows SWEREF 99 TM axis order: northing before easting.
        try:
            easting, northing = float(row[east]), float(row[north])
        except (TypeError, ValueError):
            raise ValueError(
                f"Invalid coordinates on VGR CSV line {reader.line_num}."
            ) from None
        name = (row["namn"] or "").strip()
        if not name:
            raise ValueError(f"Missing name on VGR CSV line {reader.line_num}.")
        xmin, ymin, xmax, ymax = _VGR_COORDINATE_ENVELOPE
        if not (xmin <= easting <= xmax and ymin <= northing <= ymax):
            raise ValueError(
                f"Coordinates outside the plausible VGR extent on CSV line {reader.line_num}."
            )

        hsa_id = row.get(distribution.hsa_column) if distribution.hsa_column else None
        facilities.append(
            (
                easting,
                northing,
                {
                    "name": name,
                    "facility_type": facility_type,
                    "source_id": (row.get("id") or "").strip() or None,
                    "hsa_id": (hsa_id or "").strip() or None,
                },
            )
        )
    return facilities
