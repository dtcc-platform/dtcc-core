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

    def save_map(self, path):
        """Write a zoomable HTML map of the facility locations and return its path."""
        from html import escape
        from pathlib import Path

        import folium

        features = self.to_geojson(crs="EPSG:4326")["features"]
        if not features:
            raise ValueError("No healthcare facilities to map.")
        for feature in features:
            properties = feature["properties"]
            feature["properties"] = {"name": escape(properties["name"])}

        view = folium.Map()
        layer = folium.GeoJson(
            {"type": "FeatureCollection", "features": features},
            marker=folium.Marker(),
            popup=folium.GeoJsonPopup(fields=["name"], labels=False),
        ).add_to(view)
        view.fit_bounds(layer.get_bounds(), padding=(32, 32), max_zoom=15)

        source = self.attributes.get("source_name")
        if source:
            date = self.attributes.get("source_modified_at")
            detail = f" · {escape(date.split('T', 1)[0])}" if date else ""
            publisher = self.attributes.get("source", "").upper()
            label = (
                f"{escape(publisher)} · {escape(source)}"
                if publisher
                else escape(source)
            )
            credit = folium.Element(
                '<aside style="position:fixed;top:12px;right:12px;z-index:1000;'
                'background:white;color:#222;padding:8px 12px;border-radius:4px">'
                "{{ this.label }}</aside>"
            )
            credit.label = label + detail
            view.get_root().html.add_child(credit)

        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        view.save(path)
        return path

    def plot(
        self, ax=None, *, theme: str = "dark", labels: bool = False, show: bool = True
    ):
        """Plot facility positions in their native CRS, with names when labels is true."""
        from ...plotting.style import (
            DTCC_COLORS,
            add_plot_context,
            apply_dtcc_style,
            get_axes,
            get_theme,
            show_plot,
        )

        ax = get_axes(ax)
        layer = self.to_geojson()
        features = layer["features"]
        coordinates = [feature["geometry"]["coordinates"] for feature in features]
        if coordinates:
            eastings, northings = zip(*coordinates, strict=True)
            ax.scatter(eastings, northings, color=DTCC_COLORS["teal"], s=42)
            ax.ticklabel_format(useOffset=False, style="plain")
            if labels:
                x_mid = sum(ax.get_xlim()) / 2
                y_mid = sum(ax.get_ylim()) / 2
                color = get_theme(theme)["text"]
                for feature, (x, y) in zip(features, coordinates, strict=True):
                    dx = 8 if x <= x_mid else -8
                    dy = 8 if y <= y_mid else -8
                    ax.annotate(
                        feature["properties"]["name"],
                        (x, y),
                        xytext=(dx, dy),
                        textcoords="offset points",
                        ha="left" if dx > 0 else "right",
                        va="bottom" if dy > 0 else "top",
                        color=color,
                    )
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
