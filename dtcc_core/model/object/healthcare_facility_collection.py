"""Named healthcare locations with point geometry."""

from ..geometry import Bounds, Point
from .object import Object


class HealthcareFacilityCollection(Object):
    """Collection of named healthcare facility objects.

    Each child has nonempty ``name`` and ``facility_type`` attributes and a
    Point representation with ID ``location``. Known identifiers are strings.
    """

    web_geojson = True

    def facilities(self) -> list[Object]:
        """Return the healthcare facilities in the collection."""
        return [facility for facility, _ in self._facility_members()]

    def _facility_members(self):
        members = []
        for children in self.children.values():
            for child in children:
                point = child.get_geometry(id="location")
                if not isinstance(point, Point):
                    raise ValueError(
                        f"Facility {child.id!r} requires a 'location' Point."
                    )
                for key in ("name", "facility_type"):
                    value = child.attributes.get(key)
                    if not isinstance(value, str) or not value.strip():
                        raise ValueError(
                            f"Facility {child.id!r} requires a nonempty {key!r}."
                        )
                for key in ("source_id", "hsa_id"):
                    value = child.attributes.get(key)
                    if value is not None and not isinstance(value, str):
                        raise ValueError(
                            f"Facility {child.id!r} requires a string {key!r}."
                        )
                members.append((child, point))
        return members

    def calculate_bounds(self, lod=None):
        """Refresh the bounds spanning the collection's facility points."""
        if lod is not None:
            return super().calculate_bounds(lod=lod)

        coordinates = [
            (point.x, point.y, point.z) for _, point in self._facility_members()
        ]
        if coordinates:
            xs, ys, zs = zip(*coordinates, strict=True)
            self._bounds = Bounds(min(xs), min(ys), max(xs), max(ys), min(zs), max(zs))
        else:
            self._bounds = None
        return self._bounds

    def _info_sections(self):
        sections = super()._info_sections()
        rows = [
            (facility.attributes["name"], facility.attributes["facility_type"])
            for facility in self.facilities()[:5]
        ]
        if rows:
            sections.append(("Sample facilities", ("Name", "Facility type"), rows))
        return sections

    def to_geojson(self, crs: str | None = None) -> dict:
        """Return two-dimensional Point features in the requested or native CRS."""
        from ...io.geojson import (
            exported_coordinates,
            feature_collection,
            positions,
            resolve_source_crs,
        )

        model = exported_coordinates(self)
        members = model._facility_members()
        source_crs = resolve_source_crs(
            model, [node for pair in members for node in pair]
        )
        coordinates = positions(
            [(point.x, point.y) for _, point in members], source_crs, crs
        )
        features = [
            {
                "type": "Feature",
                "geometry": {"type": "Point", "coordinates": position},
                "properties": facility.attributes,
            }
            for (facility, _), position in zip(members, coordinates, strict=True)
        ]
        for feature in features:
            source_id = feature["properties"].get("source_id")
            if source_id is not None:
                feature["id"] = source_id
        return feature_collection(
            features, source_crs=source_crs, crs=crs, metadata=model.attributes
        )

    def plot(self, ax=None, *, theme: str = "dark", show: bool = True):
        """Draw the facility positions on a map in the collection's native CRS."""
        from ...plotting.style import (
            DTCC_COLORS,
            add_plot_context,
            apply_dtcc_style,
            get_axes,
            show_plot,
        )

        ax = get_axes(ax)
        layer = self.to_geojson()
        coordinates = [
            feature["geometry"]["coordinates"] for feature in layer["features"]
        ]
        if coordinates:
            eastings, northings = zip(*coordinates, strict=True)
            ax.scatter(eastings, northings, color=DTCC_COLORS["teal"], s=42)
            ax.ticklabel_format(useOffset=False, style="plain")
        else:
            ax.text(
                0.5,
                0.5,
                self.attributes.get("message", "No healthcare facilities to plot."),
                ha="center",
                va="center",
                wrap=True,
                transform=ax.transAxes,
                color=DTCC_COLORS["teal"],
            )
        apply_dtcc_style(
            ax,
            theme=theme,
            equal_aspect=True,
            axis="on" if coordinates else "off",
            xlabel="Easting (m)",
            ylabel="Northing (m)",
        )
        add_plot_context(
            ax,
            title=f"Healthcare facilities ({layer['crs']['properties']['name']})",
            theme=theme,
        )
        show_plot(show)
        return ax
