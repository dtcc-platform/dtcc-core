"""Read Västra Götalandsregionen's Vårdval Vårdcentral point distribution."""

import csv
from email.utils import parsedate_to_datetime
from io import StringIO

from .._http_client import http_client

VGR_CRS = "EPSG:3006"
VGR_LICENSE = "CC0-1.0"
VGR_COVERAGE = "Västra Götaland, Sweden (participating Vårdval Vårdcentral units)"
VGR_CATALOG_URL = "https://www.dataportal.se/datasets/197_1241"
VGR_CSV_URL = "https://vgregion.entryscape.net/store/7/resource/47"
VGR_FACILITY_TYPE = "primary_care_centre"

# An envelope with margin around Västra Götaland to detect wrong axes or units.
_VGR_COORDINATE_ENVELOPE = (200_000, 6_250_000, 550_000, 6_650_000)


def _download_vgr_facilities():
    with http_client(max_download_bytes=2 * 1024 * 1024) as client:
        response = client.request(VGR_CSV_URL, headers={"Accept": "text/csv"})
    modified = response.headers.get("last-modified")
    try:
        modified_at = parsedate_to_datetime(modified).isoformat() if modified else None
    except ValueError:
        modified_at = None
    return _parse_vgr_csv(response.text("utf-8-sig")), modified_at


def _parse_vgr_csv(text):
    reader = csv.DictReader(StringIO(text), strict=True)
    if not {"namn", "x", "y"}.issubset(reader.fieldnames or ()):
        raise ValueError("VGR healthcare CSV is missing namn, x or y columns.")

    facilities = []
    for row in reader:
        # The CSV follows SWEREF 99 TM axis order: x is northing, y is easting.
        try:
            easting, northing = float(row["y"]), float(row["x"])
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

        facilities.append(
            (
                easting,
                northing,
                {
                    "name": name,
                    "facility_type": VGR_FACILITY_TYPE,
                    "source_id": (row.get("id") or "").strip() or None,
                    "hsa_id": (row.get("hsaid") or "").strip() or None,
                },
            )
        )
    return facilities
