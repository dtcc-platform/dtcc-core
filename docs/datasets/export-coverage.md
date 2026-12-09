# Dataset export coverage

Every built-in Dataset product exports as a canonical package. A product with a
web form also exports, in the same package, one web artifact: RFC 7946
GeoJSON, a map-placed PNG, a GeoTIFF or a placed GLB (binary glTF 2.0). This
page lists what each product supports, shows the calls, and describes what a
consumer reads.

A [sandbox example](../../sandbox/web_map/README.md) draws one package of each web
family on a Leaflet map.

## Coverage

One row per declared (Dataset, product) pair, generated from the Dataset
registry and each Dataset's `describe()["export"]` declarations by
`uv run python scripts/export_coverage_table.py`. A test regenerates the table
and fails when this page differs.

| Dataset | Product | Native type | Canonical | Web formats | Constraints | Exclusion |
|---|---|---|---|---|---|---|
| `air_quality` | - | `SensorCollection` | yes | `geojson` | none | none |
| `building_footprints` | - | `FootprintCollection` | yes | `geojson` | none | none |
| `buildings` | - | `BuildingCollection` | yes | `geojson`, `glb` | none | none |
| `built_up` | - | `Raster` | yes | `png`, `tif` | none | none |
| `buses` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `calibration_grid` | - | `CalibrationGrid` | yes | `geojson` | geojson: crs_resolvable | none |
| `city` | - | `City` | yes | `geojson`, `glb` | none | none |
| `city_flat_mesh` | - | `Mesh` | yes | `geojson`, `glb` | geojson: flat_in_exported_frame | none |
| `city_surface_mesh` | - | `Mesh` | yes | `geojson`, `glb` | geojson: flat_in_exported_frame | none |
| `city_volume_mesh` | - | `VolumeMesh` | yes | none | none | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form |
| `deso` | - | `DeSO` | yes | `geojson` | none | none |
| `ferries` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `healthcare_facilities` | - | `HealthcareFacilityCollection` | yes | `geojson` | none | none |
| `hydrology` | - | `SensorCollection` | yes | `geojson` | none | none |
| `metros` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `ocean` | - | `SensorCollection` | yes | `geojson` | none | none |
| `orthophoto` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `orthophoto` | `tiles` | `RasterTileCollection` | yes | none | none | geojson, png, tif: tile collections have no web artifact; use the raster product for imagery |
| `point_cloud` | - | `PointCloud` | yes | `glb` | glb: point_count_within_cap | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form |
| `printable_city_tiles` | - | `Object` | yes | `geojson` | none | none |
| `roads` | - | `RoadNetwork` | yes | `geojson` | none | none |
| `satellite_imagery` | - | `Raster` | yes | `png`, `tif` | none | none |
| `settlement_class` | - | `Raster` | yes | `png`, `tif` | none | none |
| `smoke` | `field` | `VolumeMesh` | yes | none | none | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form |
| `smoke` | `slice` | `FieldSlice` | yes | `geojson`, `png`, `tif` | geojson: crs_resolvable; png: slice_axis=z, translation_only_root_transform, crs_resolvable; tif: slice_axis=z, translation_only_root_transform, crs_resolvable | none |
| `smoke` | `streamlines` | `StreamlineCollection` | yes | `geojson`, `glb` | geojson: crs_resolvable; glb: crs_resolvable | none |
| `space_syntax` | - | `RoadNetwork` | yes | `geojson` | none | none |
| `terrain_surface_mesh` | `mesh` | `Mesh` | yes | `geojson`, `glb` | geojson: flat_in_exported_frame | none |
| `terrain_surface_mesh` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `trains` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `trams` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `transit_vehicles` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `trees` | `trees` | `TreeCollection` | yes | `geojson` | none | none |
| `trees` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `weather` | - | `SensorCollection` | yes | `geojson` | none | none |

- **Product**: the `product` argument; `-` for a Dataset with one product.
- **Native type**: the class the product returns. A per-product type from
  `describe()["products"]` wins; otherwise the Dataset's `python_return_type`
  applies. `orthophoto` reports `Raster` for the Dataset, and its `tiles`
  product returns a `RasterTileCollection`.
- **Canonical**: `export(path, canonical=True)` writes the native model and
  its Dataset context.
- **Web formats**: values of `format=` that add a web artifact to a canonical
  export. `tiff` is written as `tif`.
- **Constraints**: a format listed here works only under the stated conditions.
  An `name=value` entry is a request argument that must have that value.
  The others are conditions on the data, checked before anything is written:
  - `crs_resolvable`: the source CRS is declared by the model itself (its
    `crs`, its root transform, its attributes or its geometries), so that
    positions can be converted to WGS84. When no declaration exists, the single
    CRS recorded in the Dataset context is used; zero or several raise.
  - `flat_in_exported_frame`: all z values of the mesh are equal after its
    root transform. A mesh that varies in z is refused. `city_surface_mesh`
    and `terrain_surface_mesh` with `product="mesh"` vary in z whenever they
    are built from real terrain or buildings, so their GeoJSON export raises
    `Mesh.to_geojson requires a flat mesh`; request `glb` for them.
    `city_flat_mesh` is flat and exports GeoJSON.
  - `point_count_within_cap`: the point cloud holds at most 2,000,000 points,
    so that one GLB stays a job-sized download (24 MB of positions, 48 MB
    with classification, intensity and colours). A larger cloud is
    refused; no GLB is written.
  - `translation_only_root_transform`: the slice's root transform is a pure
    translation. Rotation, shear or scale is refused for PNG and GeoTIFF.
  - `slice_axis=z`: the slice plane is horizontal, the default.
- **Exclusion**: formats a product does not offer, with the reason. A product
  with no web format has an exclusion; the 3D-only products have no
  map-placed or RFC 7946 form, and `orthophoto` tiles have no web output.

The [printable city tiles Dataset](printable-city-tiles.md) includes its
GeoJSON preview, layout and STLs in the default canonical package.

`datasets.info()` lists the web formats per product and marks a constrained
format with `*`.

## Export calls

A Dataset result exports as a canonical package with `canonical=True`.
`load_model_package` restores the model and its Dataset context without the
network, and the restored model exports again, here with a GeoJSON artifact:

```python
from dtcc_core import datasets
from dtcc_core.datasets import load_model_package

sensors = datasets.weather(
    bounds=(12.0, 55.0, 19.0, 60.0), crs="EPSG:4326", parameters=[1, 4]
)

package = sensors.export("out/weather.dtccpkg", canonical=True)
restored = load_model_package(package.path)

web = restored.export("out/weather-web.dtccpkg", canonical=True, format="geojson")
```

`package.path` is the package; `web.artifacts` lists its artifacts. The path
may end in `.dtccpkg` for an archive; any other path gives a directory.
`format="png"` and `format="tif"` apply to products whose Web formats column
lists them. Their options are `field`, `band`, `colormap`, `value_range` and
`unit`. `format="glb"` takes the same options except `band`, and only for a
Mesh or streamlines that carry Fields. An option that does not apply to the chosen format
raises before anything is written.
`format="geojson"` or `format="glb"` on a product without that web format
raises as well.

## What a package contains

A package is a directory or a `.dtccpkg` archive with:

- `manifest.json`, version `dtcc-dataset-manifest-v3`, with the Dataset
  context and one entry per artifact. Every artifact has a size and a SHA-256
  digest.
- `artifacts/model.dtcc`: exactly one artifact with role `canonical_model`,
  the native model in the canonical Protobuf format.
- With `format=`, one artifact with role `derived` and `derived_from` naming the
  canonical model: the GeoJSON, PNG, GeoTIFF or GLB requested.
  A GeoJSON artifact records `crs` `EPSG:4326` and its WGS84 `bounds`. A PNG
  or GeoTIFF artifact records `placement` and `rendering` instead, and a GLB
  artifact records `placement`, plus `rendering` when it carries a Field, each
  with `crs` and `bounds` null.

  The derived artifact is a map view, not a second copy of the model. GeoJSON
  carries no mesh connectivity, and simulation products become point and line
  samples. GeoJSON can substantially increase package size, export time and
  parsing cost; the overhead depends on the data. Leave out `format=` when no
  map view is needed.
  Attached time series remain in `artifacts/model.dtcc`; the GeoJSON map view
  omits them and leaves the source model unchanged.
- A printable city tiles package always includes multiple artifacts with role
  `derived`, including `artifacts/preview.geojson`, `artifacts/layout.json`,
  `artifacts/base_tile.stl` and one STL per city tile.
- For a `RasterTileCollection`, one artifact with role `tile` and format
  `tif` per tile, under `artifacts/tiles/`. The model refers to the tiles by
  these package-relative paths. The tiles reload after the original cache is
  gone, and the package cannot be published.

[The canonical model design](../design/canonical-model-v1.md) defines the
manifest fields.

## Consumer steps

Read `manifest.json` and select the `derived` artifact by format. Printable
city tile packages use `artifacts/preview.geojson` for the map preview and
list the tile files in `artifacts/layout.json`. Check each selected artifact's
size and SHA-256 digest before use.

### GeoJSON

1. Parse the artifact as RFC 7946 GeoJSON. Coordinates are WGS84 longitude and
   latitude, with altitude as a third value when the positions have z.
2. Do not look for a `crs` member: the file has none. The manifest entry
   records `crs` `EPSG:4326` and `bounds` as `[minlon, minlat, maxlon, maxlat]`,
   or six values with z. `bounds` is null when the result has no features; do
   not fit or unpack it then.
3. A Field's unit, where the model has one, is in `<name>_unit`.

### Placed PNG

1. Read `placement` from the artifact. The PNG is a north-up RGBA image on a
   grid in `EPSG:3857`, of `placement.width` by `placement.height` pixels.
   Pixels without a valid value are transparent. With rasterio 1.5.1 or later
   the pixels are placed exactly; older rasterio, which is what Python 3.11
   installs, uses rasterio's approximate transformer, within 1/8 source pixel,
   and warns once per process.
2. Anchor the image at `placement.bounds_wgs84`, `[minlon, minlat, maxlon,
   maxlat]`: its corners, with north at the top, are the image's corners on a
   Web Mercator map. `placement.bounds` holds the same box in EPSG:3857, and
   `placement.transform` the affine coefficients `a, b, c, d, e, f` of the grid.
3. For a colour-mapped image, `rendering` records the `field`, `band`, `unit`,
   `value_range` and `colormap` that map values to colours, for a legend.

### GeoTIFF

1. Open the file with a GeoTIFF reader. It keeps the source grid, not the
   EPSG:3857 grid: `placement.crs` and `placement.transform` describe it, and
   `placement.nodata` is the nodata value (a number or `"NaN"`).
2. Each band carries the recorded unit, and a description naming the field
   when the raster comes from a model's field. With rasterio, `dataset.units`
   and `dataset.descriptions` list them per band; `rendering.unit` records the
   unit in the manifest.
3. A uint8 four-band raster is written as RGBA: band 4 is labelled alpha, so
   readers use it as transparency (0 transparent, 255 opaque). No band of any
   other raster is labelled alpha.
4. Reproject from `placement.crs` for display, or use the PNG for map overlays.

### GLB

`terrain_surface_mesh` with `product="mesh"`, `city_surface_mesh`,
`city_flat_mesh`, `buildings`, `city`, `point_cloud` and `smoke` with
`product="streamlines"` offer it. Export needs a non-empty mesh, or a building
with LOD1, LOD2 or LOD3 MultiSurface geometry (for a City, a terrain mesh or
such a building), or a point cloud of at most 2,000,000 points, or a
streamline of two or more vertices, finite vertices and a projected CRS;
otherwise it raises before anything is written.

1. The manifest entry has `format` `glb`, `media_type` `model/gltf-binary`,
   `data_kind` `mesh`, and `crs` and `bounds` null. `placement` holds `crs`,
   `origin` `[x, y, z]` and `bounds` `[minx, miny, minz, maxx, maxy, maxz]` in
   that CRS with z up, and `bounds_wgs84`. A GLB of a Mesh or streamlines
   without Fields, or of a point cloud, has no `rendering`.
2. The file is glTF 2.0 binary in metres, right-handed and y-up:
   `(x, y, z) = (east - Ox, up - Oz, -(north - Oy))` for origin `O`. One node
   carries the mesh; its `translation` is the origin in that y-up frame, and
   POSITION is float32 relative to it. Indices are uint32 triangles; there are
   no normals. A mesh with both ground faces (negative markers) and other
   faces, as `city_surface_mesh` and `city_flat_mesh` have, is split: the
   root node keeps the translation and has no mesh, and its two children,
   `terrain` then `buildings`, each have their own mesh relative to it.
   Vertices on wall bottoms are written in both, so a viewer with its own
   terrain can hide `terrain`. A vertex that no face uses is written in
   neither part. `placement` `bounds` and `bounds_wgs84` cover the vertices
   that faces use; `origin` is only the reference point of the positions. A
   Mesh written as a single node keeps vertices that no face uses in the
   file, so the file's own extent can exceed `placement.bounds`.
   A `buildings` GLB has one child node per building, in collection order,
   each with its own mesh relative to the root. Its `name` is the building id
   and its `extras`, which three.js copies to `userData`, hold `id` and the
   building attributes, keys sorted; `id` is the building id, also when an
   attribute is named `id`. Read the id from `userData.id`: `GLTFLoader`
   sanitizes node names (it replaces whitespace and drops `[ ] . : /`), and
   `userData.name` is the attribute `name` when a building has one. Each
   building is meshed from the first of LOD3, LOD2 and LOD1 that is a
   MultiSurface, without its semantic regions. A building without one, or
   whose mesh has no triangles, is left out of the GLB and stays in the
   canonical model; the manifest's `warnings` then say how many of the
   buildings have no LOD1, LOD2 or LOD3 MultiSurface geometry to mesh.
   A `city` GLB has up to two children of the root, named as in a split
   mesh: `terrain`, the mesh of the first terrain whose mesh has triangles,
   as one node whatever its markers, when there is one; then `buildings`,
   which has no mesh and holds the building nodes exactly as a `buildings`
   GLB has them, when at least one building is written. `placement` covers
   both. A City has no Field colouring. Trees, other City children, other
   terrains and terrain rasters are not written, and no warning names them.
   A `point_cloud` GLB has one node with one POINTS primitive (mode 0): no
   indices, no normals and no material, one vertex per point. `placement`
   covers every point. A classification and an intensity, one value per point,
   are written raw as float32 `_CLASSIFICATION` and `_INTENSITY`, exact for
   integers up to 2^24 (16,777,216); three.js exposes them lowercased, as
   `geometry.attributes._classification` and `_intensity`. With a
   classification, `COLOR_0` (normalized RGBA8, linear RGB, alpha 255) gives
   each point the colour of its ASPRS LAS 1.4 standard class, for example
   ground `#a0522d`, building `#e6cc79`, water `#1e88e5`, rail `#212121` and
   bridge deck `#3949ab` in sRGB; any other class value, such as 8 or 12
   (reserved in LAS 1.4), is cyan `#00bcd4`. Without one there is no
   `COLOR_0`. `GLTFLoader` draws the points with a `PointsMaterial` that uses
   the vertex colours, one pixel wide. Return numbers are not written. A point
   cloud takes no Field options.
   A streamlines GLB has one node with one LINES primitive (mode 1): the
   vertices of every line, in line order, and uint32 indices in pairs
   `(i, i + 1)` that join consecutive vertices of one line and never two
   lines; no normals. `GLTFLoader` draws it as a `LineSegments`, unlit, and
   WebGL draws lines one pixel wide. Positions take the CRS and frame the
   GeoJSON of the same streamlines takes, always with z: `include_z` and
   `axes` do not apply. Every line of two or more vertices needs 3-D
   vertices and the same Fields in the same order (name, `dim`, association
   and unit). A line with fewer than two vertices is left out of the GLB and
   stays in the canonical model; the manifest's `warnings` then say how many
   of the streamlines have fewer than two vertices. `placement` `bounds` and
   `bounds_wgs84` cover the vertices that written segments use.
3. Load it with three.js `GLTFLoader`. GLBs in the same CRS line up when each
   is offset by one shared origin: subtract one file's root translation, or
   `placement.origin` mapped to `[x, z, -y]`. Use flat shading or
   `computeVertexNormals()`.
4. A Mesh or streamlines with Fields carry one of them: the one `field=`
   names, else the only one, else the glb `field` default of the Dataset's
   export entry for the product (`speed` for smoke's streamlines). With
   several Fields and no such default, export raises and lists the Fields.
   `"name:component"` selects one component of a vector Field. The values of
   a streamline vertex Field are joined in line order over the lines drawn.
   The raw values are a float32 vertex attribute `_<NAME>`, the selection
   uppercased with characters outside `A-Z`, `0-9` and `_` replaced by `_`
   (`water_depth` gives `_WATER_DEPTH`, `velocity:u` gives `_VELOCITY_U`).
   three.js exposes it lowercased, as `geometry.attributes._water_depth`. It
   is SCALAR, or VEC2 or VEC3 for a whole two- or three-component Field. A
   VEC3 is stored in the node frame, as POSITION is: `(east, up, -north)`, so
   the model's `(u, v, w)` is `(x, -z, y)` of the attribute. A VEC2 stays in
   the model frame, `(east, north)`. A component selected with
   `"name:component"` is taken in the model frame (`u` is east). A face Field
   is unwelded: each triangle has its own three vertices carrying the face
   value.
5. `COLOR_0` holds the colours, normalized RGBA8 in linear RGB: the values (the
   magnitude of a VEC2 or VEC3) map through `colormap` over `value_range`, clamped, as
   for PNG. The mesh has one material, non-metallic (`metallicFactor` 0,
   `roughnessFactor` 1), so the colours show as they are. Alpha is the
   validity mask: a non-finite value is written as 0.0 in `_<NAME>` with
   alpha 0 (a vector with any non-finite component as 0.0 in all of them), and
   the material's `alphaMode` is then `MASK`, so the surface around those
   vertices is not drawn. A GLB without Fields has no material. Lines never
   have a material: they are drawn unlit and coloured from `COLOR_0`. A
   segment that touches a vertex with a non-finite value is left out of the
   indices; the vertex stays, with 0.0 and alpha 0. When no segment is left,
   export raises.
6. `rendering` records `field`, `unit`, `value_range` and `colormap`, all four
   always present, for a legend, and `attribute`, the `_<NAME>` written. The
   default `value_range` is the finite values' minimum and maximum. `unit`
   defaults to the Field's unit; when that is empty, to the Dataset's
   `value_units` view hint; else it is null.

## Reader compatibility

The manifest stays `dtcc-dataset-manifest-v3`. `placement`, `rendering` and
the `tile` role are optional additions; `placement` and `rendering` are omitted
from an artifact that has none. Every artifact record has `crs` and `bounds`
keys, null when they do not apply; a derived artifact with values for them, as
a GeoJSON artifact has, is also an addition. Packages without these additions
load unchanged. Readers that predate them reject a package that carries them,
with their existing validation errors, so enriched packages are not backward
compatible.

## Dataset-level GeoJSON

`format="geojson"` on the Dataset call or on `Dataset.export` serializes the
result as GeoJSON outside a canonical package. For `deso`, `calibration_grid` and
`smoke` with `product="slice"` or `product="streamlines"`, it is the model's
`to_geojson(crs="EPSG:4326")` conversion, the same as the GeoJSON artifact of
a canonical package: WGS84 longitude and latitude, no `crs` member.
`calibration_grid` and the smoke products convert from the `crs` argument,
the frame of the request bounds, so they need a `crs` value.

Two paths keep their io writers:

- `trees`, as points or circles.
- `building_footprints`, which writes building attributes.

Both write WGS84 by default through `determine_io_crs`. `trees` does not
pass the request `crs` to its writer, so its GeoJSON is always WGS84.
`building_footprints` honours an explicit output `crs`: with `crs="EPSG:3006"`
it writes those coordinates and names that CRS. Unlike the model conversion,
both writers add a `crs` member: `urn:ogc:def:crs:OGC:1.3:CRS84` for WGS84
and `urn:ogc:def:crs:EPSG::3006` for the explicit footprints case. `smoke`
with `product="field"` GeoJSON keeps native coordinates and names the declared
`crs`.

`orthophoto` tiles have no web output, and the trees-circle and
footprint-attribute GeoJSON writers keep their own conversion rather than the
shared model conversion. The orthophoto `raster` product is the route for
imagery.
