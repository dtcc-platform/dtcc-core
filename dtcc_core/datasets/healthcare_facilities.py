"""Geographic locations of healthcare facilities."""

import csv
from math import isfinite
from typing import Literal

from pydantic import Field, field_validator

from ..common import warning
from ..io._http import HttpTransportError
from ..io.data.healthcare_facilities import (
    VGR_CRS,
    VGR_DISTRIBUTIONS,
    VGR_LICENSE,
    _download_vgr_csv,
    _parse_vgr_csv,
)
from ..model import HealthcareFacilityCollection, Object, Point, Transform
from .dataset import (
    DatasetBaseArgs,
    DatasetDescriptor,
    DatasetUpstreamError,
    geojson_bytes,
)
from .providers import provider_entry

_DISTRIBUTIONS = {("vgr", kind): item for kind, item in VGR_DISTRIBUTIONS.items()}


def _source_entry(distribution):
    return {
        "name": distribution.name,
        "role": "source_provider",
        "url": distribution.catalog_url,
        "distribution_url": distribution.csv_url,
        "source_terms_status": "verified",
    }


class HealthcareFacilityArgs(DatasetBaseArgs):
    """Geographic bounds, data source, and type of healthcare facility."""

    source: Literal["vgr"] = Field("vgr", description="Data source identifier")
    facility_type: Literal["primary_care_centre", "hospital"] = Field(
        "primary_care_centre", description="Type of healthcare facility"
    )
    format: Literal["geojson"] | None = Field(
        None, description="Return RFC 7946 GeoJSON bytes when set"
    )

    @field_validator("bounds")
    @classmethod
    def validate_finite_bounds(cls, bounds):
        if not all(map(isfinite, bounds)):
            raise ValueError("Bounds must be finite")
        return bounds


class HealthcareFacilitiesDataset(DatasetDescriptor):
    """Healthcare facility points for the requested EPSG:3006 bounds."""

    name = "healthcare_facilities"
    title = "Healthcare facilities"
    description = (
        "Published healthcare facility locations, with names, facility types "
        "and source identifiers where available."
    )
    ArgsModel = HealthcareFacilityArgs
    data_category = "raw"
    result_kind = "healthcare_facility_collection"
    python_return_type = "dtcc_core.model.HealthcareFacilityCollection"
    export_capabilities = [
        {
            "product": None,
            "canonical": True,
            "web_formats": ["geojson"],
            "constraints": {},
            "options": {},
            "exclusions": [],
        },
    ]
    default_crs = VGR_CRS
    source_service = "VGR"
    source = [_source_entry(item) for item in _DISTRIBUTIONS.values()]
    provider = [provider_entry("vgr")]
    license = VGR_LICENSE
    geographic_coverage = "Västra Götaland, Sweden"
    collection_period = "CSV distribution modification time is recorded when supplied."
    update_frequency = "Irregular"
    data_types = ["vector", "points"]
    processing_steps = [
        "Download the selected provider's facility distribution",
        "Normalize facility attributes and point coordinates",
        "Select points within the requested bounds",
    ]
    presentation_limitations = [
        "The published point extent is a bounding box and does not define the regional boundary.",
    ]

    def build(self, args: HealthcareFacilityArgs):
        result = self._fetch(args)
        return geojson_bytes(result) if args.format == "geojson" else result

    def create_context(self, args):
        """Describe the distribution selected by the request."""
        context = super().create_context(args)
        distribution = _DISTRIBUTIONS[args.source, args.facility_type]
        sources = [_source_entry(distribution), self.source_service]
        context.metadata.source = sources
        context.provenance.sources = sources
        context.metadata.license = distribution.license
        context.metadata.geographic_coverage = distribution.coverage
        return context

    def _fetch(self, args):
        distribution = _DISTRIBUTIONS[args.source, args.facility_type]
        result = HealthcareFacilityCollection(
            transform=Transform(srs=self.default_crs),
            attributes={
                "source": args.source,
                "source_name": distribution.name,
                "source_url": distribution.catalog_url,
                "distribution_url": distribution.csv_url,
                "license": distribution.license,
                "source_crs": self.default_crs,
                "geographic_coverage": distribution.coverage,
            },
        )
        try:
            response, modified_at = _download_vgr_csv(distribution)
            if modified_at is not None:
                result.attributes["source_modified_at"] = modified_at
            records = _parse_vgr_csv(response, args.facility_type, distribution)
        except (HttpTransportError, ValueError, csv.Error) as exc:
            status = getattr(exc, "status", None)
            kind = getattr(exc, "kind", "invalid_response")
            if kind == "http_status" and status:
                kind = f"http_{status // 100}xx"
            source_details = distribution.license
            if modified_at := result.attributes.get("source_modified_at"):
                source_details += f", modified {modified_at}"
            message = (
                f"Could not read VGR's {distribution.name} distribution "
                f"({distribution.csv_url}, {source_details}): {exc}"
            )
            error = DatasetUpstreamError(
                dataset=self.name,
                operation="fetch_facilities",
                target=distribution.csv_url,
                failure_class=kind,
                status_code=status,
                message=message,
            )
            if args.strict_live:
                raise error from exc
            warning(message)
            result.attributes.update(
                status="upstream_error",
                message=message,
                upstream_errors=[self.serialize_upstream_error(error)],
            )
            return result

        bounds = self.parse_bounds(args.bounds)
        for easting, northing, attributes in records:
            if self.point_within_bounds(easting, northing, bounds):
                facility = Object(attributes=attributes)
                facility.add_geometry(Point(x=easting, y=northing), id="location")
                result.add_child(facility)

        if result.facilities():
            result.attributes["status"] = "ok"
        elif records and _outside_extent(bounds, records):
            result.attributes.update(
                status="outside_source_extent",
                message="The requested area is outside the extent of the published VGR points.",
            )
        else:
            result.attributes.update(
                status="no_matches",
                message="No published healthcare facilities match the requested bounds.",
            )
        return result

    def _context_for_result(self, result, args):
        context = self.create_context(args)
        if isinstance(result, HealthcareFacilityCollection):
            modified_at = result.attributes.get("source_modified_at")
            if modified_at is not None:
                context.metadata.collection_period = {"source_modified_at": modified_at}
            if errors := result.attributes.get("upstream_errors"):
                context.health = {"partial_result": True, "upstream_errors": errors}
        return context

    def _export_payload(self, args):
        result = self._fetch(args)
        return geojson_bytes(result), dict(result.attributes)


def _outside_extent(bounds, records):
    eastings, northings, _ = zip(*records, strict=True)
    return (
        bounds.xmax < min(eastings)
        or bounds.xmin > max(eastings)
        or bounds.ymax < min(northings)
        or bounds.ymin > max(northings)
    )
