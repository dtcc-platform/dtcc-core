"""Semantic Dataset v2 model collections for city-domain returns."""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from typing import Any, Literal

import numpy as np

from ...plotting.style import (
    add_categorical_legend,
    add_plot_context,
    apply_dtcc_style,
    plot_line_segments,
    plot_polygon_geometries,
    resolve_colormap,
    style_colorbar,
)
from ..geometry import Bounds, Surface
from ..model import Model
from .building import Building
from .object import GeometryType
from .tree import Tree


def _check_footprint_lists(footprints, source_ids, source_indices):
    """Raise ValueError unless the footprint source lists are valid.

    ``source_ids`` is a list of str or None and ``source_indices`` a list of
    non-negative int; each is empty (unknown) or has one entry per footprint.
    Indices have no upper bound: they index the original building list.
    """
    if not isinstance(source_ids, list) or any(
        id is not None and not isinstance(id, str) for id in source_ids
    ):
        raise ValueError("FootprintCollection.source_ids must be a list of str or None")
    if not isinstance(source_indices, list) or any(
        type(index) is not int or index < 0 for index in source_indices
    ):
        raise ValueError(
            "FootprintCollection.source_indices must be a list of int >= 0"
        )
    for name, values in (
        ("source_ids", source_ids),
        ("source_indices", source_indices),
    ):
        if values and len(values) != len(footprints):
            raise ValueError(
                f"FootprintCollection.{name} must be empty or have one entry per "
                f"footprint, not {len(values)} for {len(footprints)} footprints"
            )


def _check_calibration_divisions(divisions, metadata_payload):
    """Raise ValueError unless divisions, and any stored one, is an int >= 0."""
    for where, value in (
        ("divisions", divisions),
        *(
            [("metadata_payload['divisions']", metadata_payload["divisions"])]
            if isinstance(metadata_payload, dict) and "divisions" in metadata_payload
            else []
        ),
    ):
        if type(value) is not int or value < 0:
            raise ValueError(
                f"CalibrationGrid requires int divisions >= 0, got {value!r} in {where}"
            )


@dataclass(repr=False)
class FootprintCollection(Model):
    """Collection of building footprint surfaces.

    Created with ``FootprintCollection.from_buildings`` or
    ``BuildingCollection.footprints``. It behaves like a sequence: ``len``,
    iteration and indexing give the footprint surfaces.

    Attributes
    ----------
    footprints : list[Surface]
        Footprint surfaces.
    source_ids : list[str or None]
        Id of the building each footprint came from, when known.
    source_indices : list[int]
        Position of the building each footprint came from in the source list.

    ``source_ids`` and ``source_indices`` are each either empty (unknown) or
    have exactly one entry per footprint. Ids may be None; indices are
    non-negative ints with no upper bound, because they index the original
    building list. ``to_geojson`` raises ValueError when this does not hold.
    """

    web_geojson = True

    footprints: list[Surface] = field(default_factory=list)
    source_ids: list[str | None] = field(default_factory=list)
    source_indices: list[int] = field(default_factory=list)

    def _info_sections(self):
        from .._display import sample_section

        sections = super()._info_sections()
        sections[0][2].append(("Bounds", self.bounds.bndstr))
        if self.footprints:
            sections.append(sample_section("Footprints", self.footprints))
        return sections

    def _summary_items(self):
        return [("num_footprints", len(self.footprints))]

    @classmethod
    def from_buildings(
        cls,
        buildings: list[Building],
        geom_type: GeometryType | None = None,
        *,
        z: Literal["geometry", "ground"] | float = "geometry",
    ) -> FootprintCollection:
        """Build a footprint collection from buildings with available geometry.

        By default, this extracts canonical LOD0 building footprints only.
        Passing ``geom_type`` requests an advanced/derived extraction from that
        explicit geometry type.
        """
        footprints = []
        source_ids: list[str | None] = []
        source_indices: list[int] = []
        for source_index, building in enumerate(buildings):
            footprint = building.footprint(geom_type, z=z)
            if footprint is not None:
                footprints.append(footprint)
                source_ids.append(getattr(building, "id", None))
                source_indices.append(source_index)
        return cls(
            footprints=footprints,
            source_ids=source_ids,
            source_indices=source_indices,
        )

    def __len__(self) -> int:
        return len(self.footprints)

    def __iter__(self) -> Iterator[Surface]:
        return iter(self.footprints)

    def __getitem__(self, index):
        return self.footprints[index]

    def to_list(self) -> list[Surface]:
        """Return footprints as a plain list."""
        return list(self.footprints)

    @property
    def bounds(self) -> Bounds:
        """Return bounds spanning all footprints."""
        return _bounds_for_models(self.footprints)

    def to_arrays(self) -> list[np.ndarray]:
        """Return footprint vertex arrays."""
        return [footprint.vertices.copy() for footprint in self.footprints]

    def to_shapely(self):
        """Return footprints as Shapely polygons."""
        return [footprint.to_polygon(simplify=0.0) for footprint in self.footprints]

    def to_geojson(self, crs: str | None = None) -> dict[str, Any]:
        """Return footprints as a GeoJSON FeatureCollection of Polygons.

        Each non-empty footprint becomes one feature with its holes kept and
        the ``index``, ``source_index`` and ``source_id`` properties; the
        feature ``id`` is the source id when it is known.

        Parameters
        ----------
        crs : str, optional
            None keeps native coordinates and names the source CRS in a ``crs``
            member; ``"EPSG:4326"`` gives RFC 7946 longitude/latitude.

        Returns
        -------
        dict
            The FeatureCollection.
        """
        from ...io.geojson import (
            exported_coordinates,
            feature_collection,
            resolve_source_crs,
        )

        _check_footprint_lists(self.footprints, self.source_ids, self.source_indices)
        model = exported_coordinates(self)
        source_crs = resolve_source_crs(model, model.footprints)
        features: list[dict[str, Any]] = []
        for index, polygon in enumerate(model.to_shapely()):
            if polygon is None or polygon.is_empty:
                continue
            feature = {
                "type": "Feature",
                "geometry": _polygon_geometry(polygon, source_crs, crs),
                "properties": model._feature_properties(index),
            }
            if index < len(model.source_ids) and model.source_ids[index] is not None:
                feature["id"] = model.source_ids[index]
            features.append(feature)
        return feature_collection(features, source_crs=source_crs, crs=crs)

    def plot(
        self,
        ax=None,
        edgecolor: str | None = None,
        linewidth: float = 0.8,
        alpha: float = 0.45,
        title: str | None = None,
        theme: str = "dark",
        presentation: bool = True,
        show: bool = True,
        **kwargs,
    ):
        """Plot building footprint polygons with matplotlib."""
        from dtcc_core.datasets.presentation import (
            draw_empty_preview_state,
            finalize_presentation_plot,
            presentation_plot_axes,
        )

        context = self.dataset_context
        presentation_enabled = presentation and context is not None
        ax, panel_ax = presentation_plot_axes(
            context,
            ax=ax,
            presentation=presentation,
        )
        geometries = self.to_shapely()
        if presentation_enabled and len(geometries) == 0:
            draw_empty_preview_state(ax, context)
        plot_polygon_geometries(
            ax,
            geometries,
            edgecolor=edgecolor,
            linewidth=linewidth,
            alpha=alpha,
            **kwargs,
        )
        ax.autoscale()
        apply_dtcc_style(
            ax,
            theme=theme,
            equal_aspect=True,
            axis="off" if presentation_enabled else "on",
            xlabel=None if presentation_enabled else "x",
            ylabel=None if presentation_enabled else "y",
            grid=False if presentation_enabled else True,
        )
        add_plot_context(
            ax,
            title=None if presentation_enabled else title or "DTCC Building Footprints",
            metadata=None if presentation_enabled else {"Footprints": len(self)},
            bounds=None if presentation_enabled else self.bounds,
            theme=theme,
        )
        return finalize_presentation_plot(
            ax,
            context=context,
            obj=self,
            panel_ax=panel_ax,
            presentation=presentation,
            show=show,
            theme=theme,
            title=title,
        )

    def _feature_properties(self, index: int) -> dict[str, Any]:
        properties: dict[str, Any] = {"index": index}
        if index < len(self.source_indices):
            properties["source_index"] = self.source_indices[index]
        if index < len(self.source_ids) and self.source_ids[index] is not None:
            properties["source_id"] = self.source_ids[index]
        return properties


@dataclass(repr=False)
class BuildingCollection(Model):
    """Collection of DTCC buildings.

    Behaves like a sequence of ``Building`` objects: ``len``, iteration and
    indexing work on the buildings. ``footprints`` extracts their footprints
    and ``bounds`` spans all of them.

    Attributes
    ----------
    buildings : list[Building]
        Buildings in the collection.
    """

    web_geojson = True
    web_glb = True

    buildings: list[Building] = field(default_factory=list)

    def _info_sections(self):
        from .._display import sample_section

        sections = super()._info_sections()
        sections[0][2].append(("Bounds", self.bounds.bndstr))
        if self.buildings:
            sections.append(sample_section("Buildings", self.buildings))
        return sections

    def _summary_items(self):
        return [("num_buildings", len(self.buildings))]

    def __len__(self) -> int:
        return len(self.buildings)

    def __iter__(self) -> Iterator[Building]:
        return iter(self.buildings)

    def __getitem__(self, index):
        return self.buildings[index]

    def to_list(self) -> list[Building]:
        """Return buildings as a plain list."""
        return list(self.buildings)

    @property
    def bounds(self) -> Bounds:
        """Return bounds spanning all buildings."""
        return _bounds_for_models(self.buildings)

    def footprints(
        self,
        geom_type: GeometryType | None = None,
        *,
        z: Literal["geometry", "ground"] | float = "geometry",
    ) -> FootprintCollection:
        """Return building footprints as a semantic collection.

        By default, this extracts canonical LOD0 footprints only. Passing
        ``geom_type`` requests an advanced/derived extraction from that explicit
        geometry type.
        """
        return FootprintCollection.from_buildings(self.buildings, geom_type, z=z)

    def to_geojson(self, crs: str | None = None) -> dict[str, Any]:
        """Return the building footprints as a GeoJSON FeatureCollection.

        Each building with a LOD0 footprint becomes one ``Polygon`` feature with
        its holes kept; the feature ``id`` is the building id and the properties
        are the building attributes. Buildings without a footprint are skipped
        and counted in ``metadata.skipped``.

        Parameters
        ----------
        crs : str, optional
            None keeps native coordinates and names the source CRS in a ``crs``
            member; ``"EPSG:4326"`` gives RFC 7946 longitude/latitude.

        Returns
        -------
        dict
            The FeatureCollection.
        """
        from ...io.geojson import exported_coordinates

        model = exported_coordinates(self)
        return _buildings_geojson(model, model.buildings, crs)


@dataclass(repr=False)
class TreeCollection(Model):
    """Collection of DTCC tree objects.

    Behaves like a sequence of ``Tree`` objects. ``to_arrays`` returns the
    tree positions as an ``N x 3`` array and ``plot`` draws them.

    Attributes
    ----------
    trees : list[Tree]
        Trees in the collection.
    """

    web_geojson = True

    trees: list[Tree] = field(default_factory=list)

    def _info_sections(self):
        from .._display import sample_section

        sections = super()._info_sections()
        sections[0][2].append(("Bounds", self.bounds.bndstr))
        if self.trees:
            sections.append(sample_section("Trees", self.trees))
        return sections

    def _summary_items(self):
        return [("num_trees", len(self.trees))]

    def __len__(self) -> int:
        return len(self.trees)

    def __iter__(self) -> Iterator[Tree]:
        return iter(self.trees)

    def __getitem__(self, index):
        return self.trees[index]

    def to_list(self) -> list[Tree]:
        """Return trees as a plain list."""
        return list(self.trees)

    def to_arrays(self) -> np.ndarray:
        """Return tree positions as an ``N x 3`` array when available."""
        positions = []
        for tree in self.trees:
            position = np.asarray(tree.position, dtype=float)
            if position.size < 3:
                continue
            positions.append(position.reshape(-1, 3)[0])
        if not positions:
            return np.empty((0, 3))
        return np.asarray(positions, dtype=float)

    @property
    def bounds(self) -> Bounds:
        """Return bounds spanning all tree positions."""
        return _bounds_for_points(self.to_arrays())

    def to_geojson(self, crs: str | None = None) -> dict[str, Any]:
        """Return the trees as a GeoJSON FeatureCollection of Points.

        Each tree with a position becomes one feature whose ``id`` is the tree
        id and whose properties are ``height`` and ``crown_radius`` with their
        ``_unit`` (metres).

        Parameters
        ----------
        crs : str, optional
            None keeps native coordinates and names the source CRS in a ``crs``
            member; ``"EPSG:4326"`` gives RFC 7946 longitude/latitude.

        Returns
        -------
        dict
            The FeatureCollection.
        """
        from ...io.geojson import (
            exported_coordinates,
            feature_collection,
            positions,
            resolve_source_crs,
        )

        model = exported_coordinates(self)
        trees = [tree for tree in model.trees if np.asarray(tree.position).size >= 3]
        source_crs = resolve_source_crs(model, trees)
        coordinates = positions(
            [
                np.asarray(tree.position, dtype=float).reshape(-1, 3)[0]
                for tree in trees
            ],
            source_crs,
            crs,
        )
        features = [
            {
                "type": "Feature",
                "id": tree.id,
                "geometry": {"type": "Point", "coordinates": position},
                "properties": {
                    "height": tree.height,
                    "height_unit": "m",
                    "crown_radius": tree.crown_radius,
                    "crown_radius_unit": "m",
                },
            }
            for tree, position in zip(trees, coordinates, strict=True)
        ]
        return feature_collection(features, source_crs=source_crs, crs=crs)

    def plot(
        self,
        ax=None,
        column: str = "height",
        size: float = 42.0,
        cmap=None,
        title: str | None = None,
        theme: str = "dark",
        presentation: bool = True,
        show: bool = True,
        **kwargs,
    ):
        """Plot tree positions with matplotlib."""
        from dtcc_core.datasets.presentation import (
            draw_empty_preview_state,
            finalize_presentation_plot,
            presentation_plot_axes,
        )

        context = self.dataset_context
        presentation_enabled = presentation and context is not None
        ax, panel_ax = presentation_plot_axes(
            context,
            ax=ax,
            presentation=presentation,
        )
        points = self.to_arrays()
        values = np.asarray([float(getattr(tree, column, np.nan)) for tree in self])

        if len(points) == 0:
            if presentation_enabled:
                draw_empty_preview_state(ax, context)
            apply_dtcc_style(
                ax,
                theme=theme,
                equal_aspect=True,
                axis="off" if presentation_enabled else "on",
                xlabel=None if presentation_enabled else "x",
                ylabel=None if presentation_enabled else "y",
            )
            add_plot_context(
                ax,
                title=None if presentation_enabled else title or "DTCC Trees",
                metadata=None
                if presentation_enabled
                else {"Trees": 0, "Column": column},
                bounds=None if presentation_enabled else self.bounds,
                theme=theme,
            )
            return finalize_presentation_plot(
                ax,
                context=context,
                obj=self,
                panel_ax=panel_ax,
                presentation=presentation,
                show=show,
                theme=theme,
                title=title,
            )

        if np.all(np.isnan(values)):
            ax.scatter(points[:, 0], points[:, 1], s=size, **kwargs)
        else:
            scatter = ax.scatter(
                points[:, 0],
                points[:, 1],
                s=size,
                c=values,
                cmap=resolve_colormap(cmap),
                **kwargs,
            )
            if not presentation_enabled:
                colorbar = ax.figure.colorbar(scatter, ax=ax, shrink=0.78)
                colorbar.set_label(column)
                style_colorbar(colorbar, theme=theme)

        ax.autoscale()
        apply_dtcc_style(
            ax,
            theme=theme,
            equal_aspect=True,
            axis="off" if presentation_enabled else "on",
            xlabel=None if presentation_enabled else "x",
            ylabel=None if presentation_enabled else "y",
            grid=False if presentation_enabled else True,
        )
        add_plot_context(
            ax,
            title=None if presentation_enabled else title or "DTCC Trees",
            metadata=None
            if presentation_enabled
            else {"Trees": len(self), "Column": column},
            bounds=None if presentation_enabled else self.bounds,
            theme=theme,
        )
        return finalize_presentation_plot(
            ax,
            context=context,
            obj=self,
            panel_ax=panel_ax,
            presentation=presentation,
            show=show,
            theme=theme,
            title=title,
        )


@dataclass(repr=False)
class CalibrationGrid(Model):
    """Semantic model for a synthetic calibration grid."""

    web_geojson = True

    bounds: Bounds = field(default_factory=Bounds)
    divisions: int = 0
    crs: str | None = None
    features: list[dict[str, Any]] = field(default_factory=list)
    name: str = "calibration_grid"
    metadata_payload: dict[str, Any] = field(default_factory=dict)

    def _info_sections(self):
        sections = super()._info_sections()
        sections[0][2].extend([("Name", self.name), ("Bounds", self.bounds.bndstr)])
        return sections

    def _summary_items(self):
        return [
            ("num_features", len(self.features)),
            ("divisions", self.divisions),
            ("crs", self.crs),
        ]

    @classmethod
    def from_geojson(cls, geojson: dict[str, Any]) -> CalibrationGrid:
        """Build a calibration grid model from its GeoJSON representation."""
        metadata = dict(geojson.get("metadata") or {})
        divisions = metadata.get("divisions")
        if divisions is None:
            divisions = 0
            if "divisions" in metadata:
                metadata["divisions"] = 0
        _check_calibration_divisions(divisions, None)
        bounds_values = metadata.get("bounds") or [0.0, 0.0, 0.0, 0.0]
        bounds = Bounds(
            xmin=float(bounds_values[0]),
            ymin=float(bounds_values[1]),
            xmax=float(bounds_values[2]),
            ymax=float(bounds_values[3]),
        )
        crs = metadata.get("crs")
        if crs is None:
            crs = geojson.get("crs", {}).get("properties", {}).get("name")
        return cls(
            bounds=bounds,
            divisions=divisions,
            crs=crs,
            features=list(geojson.get("features") or []),
            name=str(geojson.get("name") or "calibration_grid"),
            metadata_payload=metadata,
        )

    def __len__(self) -> int:
        return len(self.features)

    def __iter__(self) -> Iterator[dict[str, Any]]:
        return iter(self.features)

    def __getitem__(self, key):
        if isinstance(key, (int, slice)):
            return self.features[key]
        return self.to_geojson()[key]

    def __contains__(self, key) -> bool:
        return key in self.to_geojson()

    def get(self, key, default=None):
        """Return GeoJSON member by key with mapping-style fallback."""
        return self.to_geojson().get(key, default)

    def keys(self):
        """Return GeoJSON member keys."""
        return self.to_geojson().keys()

    def items(self):
        """Return GeoJSON member items."""
        return self.to_geojson().items()

    def values(self):
        """Return GeoJSON member values."""
        return self.to_geojson().values()

    def to_python(self) -> dict[str, Any]:
        """Return the GeoJSON representation."""
        return self.to_geojson()

    def to_geojson(self, crs: str | None = None) -> dict[str, Any]:
        """Return the calibration grid as a GeoJSON FeatureCollection.

        Parameters
        ----------
        crs : str, optional
            None keeps the grid's own coordinates and names its ``crs`` in a
            ``crs`` member; ``"EPSG:4326"`` reprojects the LineString
            coordinates to RFC 7946 longitude/latitude. Without ``crs``,
            ``metadata`` is reported as stored. With ``crs``, ``metadata``
            describes the reprojected payload: ``crs`` is the target,
            ``bounds`` is the envelope of the reprojected native bounds
            corners and line coordinates, and ``spacing`` follows from those
            bounds and ``divisions``. Other stored members are kept.

        Returns
        -------
        dict
            The FeatureCollection.
        """
        from ...io.geojson import feature_collection, positions, resolve_source_crs

        _check_calibration_divisions(self.divisions, self.metadata_payload)
        metadata = (
            dict(self.metadata_payload)
            if self.metadata_payload
            else self._default_metadata()
        )
        if self.crs is not None:
            metadata.setdefault("crs", self.crs)
        source_crs = self.crs
        features = list(self.features)
        if crs is not None:
            source_crs = resolve_source_crs(self, [])
            b = self.bounds
            corners = [(b.xmin, b.ymin), (b.xmax, b.ymin), (b.xmax, b.ymax)]
            points = positions([*corners, (b.xmin, b.ymax)], source_crs, crs)
            for index, feature in enumerate(features):
                geometry = feature.get("geometry") or {}
                if geometry.get("type") != "LineString":
                    raise ValueError(
                        "Only LineString features can be reprojected; "
                        f"feature {index} is {geometry.get('type')!r}"
                    )
                coordinates = positions(geometry["coordinates"], source_crs, crs)
                points.extend(coordinates)
                features[index] = {
                    **feature,
                    "geometry": {**geometry, "coordinates": coordinates},
                }
            bounds = Bounds(
                min(p[0] for p in points),
                min(p[1] for p in points),
                max(p[0] for p in points),
                max(p[1] for p in points),
            )
            metadata.update(
                crs=crs,
                bounds=[bounds.xmin, bounds.ymin, bounds.xmax, bounds.ymax],
                spacing=[bounds.width / self.divisions, bounds.height / self.divisions]
                if self.divisions
                else [0.0, 0.0],
            )
        payload = feature_collection(
            features, source_crs=source_crs, crs=crs, metadata=metadata
        )
        payload["name"] = self.name
        if source_crs is None:
            del payload["crs"]
        return payload

    def _default_metadata(self) -> dict[str, Any]:
        spacing = [0.0, 0.0]
        if self.divisions:
            spacing = [
                self.bounds.width / self.divisions,
                self.bounds.height / self.divisions,
            ]
        metadata = {
            "dataset": "calibration_grid",
            "divisions": self.divisions,
            "line_count": len(self.features),
            "spacing": spacing,
            "bounds": [
                self.bounds.xmin,
                self.bounds.ymin,
                self.bounds.xmax,
                self.bounds.ymax,
            ],
        }
        if self.crs is not None:
            metadata["crs"] = self.crs
        return metadata

    def plot(
        self,
        ax=None,
        color: str | None = None,
        linewidth: float = 0.8,
        title: str | None = None,
        theme: str = "dark",
        presentation: bool = True,
        show: bool = True,
        **kwargs,
    ):
        """Plot calibration grid line features with matplotlib."""
        from dtcc_core.datasets.presentation import (
            draw_empty_preview_state,
            finalize_presentation_plot,
            presentation_plot_axes,
        )

        context = self.dataset_context
        presentation_enabled = presentation and context is not None
        ax, panel_ax = presentation_plot_axes(
            context,
            ax=ax,
            presentation=presentation,
        )
        segments = []
        for feature in self.features:
            geometry = feature.get("geometry") or {}
            if geometry.get("type") != "LineString":
                continue
            coordinates = geometry.get("coordinates") or []
            if len(coordinates) >= 2:
                segments.append([(float(x), float(y)) for x, y, *_ in coordinates])

        effective_color = color or "#4cc9f0"
        if presentation_enabled and len(segments) == 0:
            draw_empty_preview_state(ax, context)
        plot_line_segments(
            ax,
            segments,
            color=effective_color,
            linewidth=linewidth,
            theme=theme,
            **kwargs,
        )
        if segments and not presentation_enabled:
            add_categorical_legend(
                ax,
                {"Calibration grid": effective_color},
                title="Layers",
                linewidth=linewidth,
                theme=theme,
            )
        ax.autoscale()
        apply_dtcc_style(
            ax,
            theme=theme,
            equal_aspect=True,
            axis="off" if presentation_enabled else "on",
            xlabel=None if presentation_enabled else "x",
            ylabel=None if presentation_enabled else "y",
            grid=False if presentation_enabled else True,
        )
        add_plot_context(
            ax,
            title=None if presentation_enabled else title or "DTCC Calibration Grid",
            metadata=(
                None
                if presentation_enabled
                else {"Lines": len(self.features), "Divisions": self.divisions}
            ),
            bounds=None if presentation_enabled else self.bounds,
            theme=theme,
        )
        return finalize_presentation_plot(
            ax,
            context=context,
            obj=self,
            panel_ax=panel_ax,
            presentation=presentation,
            show=show,
            theme=theme,
            title=title,
        )


def _bounds_for_models(models) -> Bounds:
    bounds = None
    for model in models:
        model_bounds = getattr(model, "bounds", None)
        if model_bounds is None:
            continue
        if bounds is None:
            bounds = model_bounds.copy()
        else:
            bounds.union(model_bounds)
    return bounds or Bounds()


def _bounds_for_points(points: np.ndarray) -> Bounds:
    if len(points) == 0:
        return Bounds()
    return Bounds(
        xmin=float(np.min(points[:, 0])),
        ymin=float(np.min(points[:, 1])),
        xmax=float(np.max(points[:, 0])),
        ymax=float(np.max(points[:, 1])),
    )


def _polygon_geometry(polygon, source_crs: str, crs: str | None) -> dict[str, Any]:
    from ...io.geojson import polygon_rings, positions

    return {
        "type": "Polygon",
        "coordinates": polygon_rings(
            positions(polygon.exterior.coords, source_crs, crs),
            [
                positions(interior.coords, source_crs, crs)
                for interior in polygon.interiors
            ],
        ),
    }


def _descendants(obj) -> Iterator[Any]:
    for children in obj.children.values():
        for child in children:
            yield child
            yield from _descendants(child)


def _buildings_geojson(model, buildings: list[Building], crs: str | None):
    """Return the LOD0 footprint of each building as a FeatureCollection.

    ``model`` is the exported owner of ``buildings`` (a City or a
    BuildingCollection) and supplies the CRS declarations.
    """
    from ...io.geojson import feature_collection, resolve_source_crs

    members = []
    for building in buildings:
        footprint = building.footprint()
        if footprint is not None:
            members.append((building, footprint))
    geometries = [
        geometry
        for building, footprint in members
        for node in (building, *_descendants(building))
        for geometry in (node, node.get_geometry(GeometryType.LOD0))
        if geometry is not None
    ] + [footprint for _, footprint in members]
    source_crs = resolve_source_crs(model, geometries)
    features = [
        {
            "type": "Feature",
            "id": building.id,
            "geometry": _polygon_geometry(
                footprint.to_polygon(simplify=0.0), source_crs, crs
            ),
            "properties": dict(building.attributes),
        }
        for building, footprint in members
    ]
    return feature_collection(
        features,
        source_crs=source_crs,
        crs=crs,
        metadata={"skipped": len(buildings) - len(members)},
    )
