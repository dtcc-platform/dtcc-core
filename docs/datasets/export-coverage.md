# Dataset export coverage

Every built-in Dataset product exports as a canonical package. A product with a
web form also exports, in the same package, one web artifact: RFC 7946
GeoJSON, a map-placed PNG, a GeoTIFF or a placed GLB (binary glTF 2.0). This
page lists what each product supports, shows the calls, and describes what a
consumer reads.

A [sandbox example](../../sandbox/web_map/README.md) draws GeoJSON and PNG
packages on a Leaflet map.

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
| `city_surface_mesh` | - | `Mesh` | yes | `glb` | none | none |
| `city_volume_mesh` | - | `VolumeMesh` | yes | none | none | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form; glb: the browser form of a volume is a regular grid, which Core does not write yet |
| `deso` | - | `DeSO` | yes | `geojson` | none | none |
| `ferries` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `healthcare_facilities` | - | `HealthcareFacilityCollection` | yes | `geojson` | none | none |
| `hydrology` | - | `SensorCollection` | yes | `geojson` | none | none |
| `metros` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `ocean` | - | `SensorCollection` | yes | `geojson` | none | none |
| `orthophoto` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `orthophoto` | `tiles` | `RasterTileCollection` | yes | none | none | geojson, png, tif: tile collections have no web artifact; use the raster product for imagery |
| `point_cloud` | - | `PointCloud` | yes | `glb` | none | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form |
| `population_grid` | - | `PopulationGrid` | yes | `png`, `tif` | none | none |
| `printable_city_tiles` | - | `Object` | yes | `geojson` | none | none |
| `roads` | - | `RoadNetwork` | yes | `geojson` | none | none |
| `satellite_imagery` | - | `Raster` | yes | `png`, `tif` | none | none |
| `settlement_class` | - | `Raster` | yes | `png`, `tif` | none | none |
| `smoke` | `field` | `VolumeMesh` | yes | none | none | geojson, png, tif: 3D-only product: no map-placed or RFC 7946 web form; glb: the browser form of a volume is a regular grid, which Core does not write yet |
| `smoke` | `slice` | `FieldSlice` | yes | `geojson`, `png`, `tif` | geojson: crs_resolvable; png: slice_axis=z, translation_only_root_transform, crs_resolvable; tif: slice_axis=z, translation_only_root_transform, crs_resolvable | none |
| `smoke` | `streamlines` | `StreamlineCollection` | yes | `geojson`, `glb` | geojson: crs_resolvable; glb: crs_resolvable, projected_metre_crs | none |
| `space_syntax` | - | `RoadNetwork` | yes | `geojson` | none | none |
| `statistical_localities` | - | `Object` | yes | none | none | geojson, png, tif: Use the dataset's GeoJSON export for locality polygons |
| `terrain_surface_mesh` | `mesh` | `Mesh` | yes | `glb` | none | none |
| `terrain_surface_mesh` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `trains` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `trams` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `transit_vehicles` | - | `VehicleCollection` | yes | `geojson` | none | none |
| `trees` | `trees` | `TreeCollection` | yes | `geojson` | none | none |
| `trees` | `raster` | `Raster` | yes | `png`, `tif` | none | none |
| `weather` | - | `SensorCollection` | yes | `geojson` | none | none |
| `weather_forecast` | - | `TimeSeries or TimeSeriesCollection` | no | none | none | geojson, png, tif: Temporal collection location and observation metadata have no exchange representation |
| `weather_history` | - | `TimeSeries or TimeSeriesCollection` | no | none | none | geojson, png, tif: Temporal collection location and observation metadata have no exchange representation |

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
    root transform. A mesh that varies in z is refused. `city_flat_mesh` is
    flat and exports GeoJSON; request `glb` for `city_surface_mesh` and
    `terrain_surface_mesh` with `product="mesh"`.
  - `projected_metre_crs`: the source CRS is projected, with every axis in
    metres, as a GLB needs. `smoke` with `product="streamlines"` takes its
    CRS from the `crs` argument; a geographic one such as `EPSG:4326` exports
    GeoJSON, and its GLB is refused before anything is written.
  - `translation_only_root_transform`: the slice's root transform is a pure
    translation. Rotation, shear or scale is refused for PNG and GeoTIFF.
  - `slice_axis=z`: the slice plane is horizontal, the default.
- **Exclusion**: formats a product does not offer, with the reason. A product
  with no web format has an exclusion; the 3D-only products have no
  map-placed or RFC 7946 form, volumes have no GLB until Core writes their
  grid form, and `orthophoto` tiles have no web output.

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
Mesh or streamlines that carry Fields. An option that does not apply to the
chosen format raises before anything is written.
`format="geojson"` or `format="glb"` on a product without that web format
raises as well, except that a completely level mesh from `city_surface_mesh`
or `terrain_surface_mesh` still exports as GeoJSON.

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
  artifact records `placement`, plus `rendering` when it carries a Field; for
  both, the entry's own `crs` and `bounds` are null.

  The derived artifact is a web view, not a second copy of the model. GeoJSON
  carries no mesh connectivity, and simulation products become point and line
  samples. GeoJSON can substantially increase package size, export time and
  parsing cost; the overhead depends on the data. Leave out `format=` when no
  web view is needed.
  Attached time series remain in `artifacts/model.dtcc`; the GeoJSON map view
  and the GLB omit them and leave the source model unchanged.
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
`product="streamlines"` offer it. Besides the Field errors below, export
raises before anything is written when there is nothing to draw, a vertex is
not finite, the streamlines drawn are not all 3-D with the same
Fields, or the CRS is not projected in metres (`projected_metre_crs`). A
compound CRS, such as EPSG:7415, counts by its projected horizontal part, and
its vertical axis must be in metres too.

The manifest entry has `format` `glb`, `media_type` `model/gltf-binary`,
`data_kind` `mesh`, and `crs` and `bounds` null. `placement` holds `crs`, as
pyproj spells it (`EPSG:3006`); `origin` `[Ox, Oy, Oz]` and `bounds` `[minx,
miny, minz, maxx, maxy, maxz]` in that CRS, z up; and `bounds_wgs84` `[minlon,
minlat, maxlon, maxlat]`. `bounds` covers what is drawn: the vertices that
triangles or written line segments use, or every point drawn, and `origin` is
its centre. A Mesh written as one node keeps vertices no triangle uses, and
lines keep those of segments left out, so the file's own extent can exceed
`bounds`.

The file is glTF 2.0 binary in metres, y-up: `(x, y, z)` is `(east, up,
-north)`. One root node has the translation `[Ox, Oz, -Oy]`, the origin, and
every POSITION is float32 relative to it. A rotation of +90 degrees about x
returns the scene to z-up. Float32 steps by about 0.5 m at 6.4e6 m, so it
cannot hold SWEREF 99 TM coordinates: zero the root translation and place the
scene with `placement.origin`. Layers in the same CRS line up when each is
placed by its own origin. Heights are absolute; `city_flat_mesh` has z = 0
everywhere. On a map with 3D terrain, take the terrain from Core's terrain
raster (`terrain_surface_mesh` with `product="raster"`, `format="tif"`) and
hide the terrain node. It is named `terrain` and, unlike a building node,
which can have the same name, has no `userData.id`; a GLB without ground has
none:

```js
gltf.scene.traverse((o) => { if (o.name === "terrain" && !("id" in o.userData)) o.visible = false; });
```

| Model | Under the root | Primitive | Attributes besides POSITION |
|---|---|---|---|
| Mesh | nothing: the root holds the mesh | TRIANGLES | with a Field (see below): `COLOR_0`, `_<NAME>` |
| Mesh with ground and other faces | `terrain`, `buildings` | TRIANGLES | as Mesh, in each node |
| BuildingCollection | one node per building | TRIANGLES | none |
| City | `terrain`, then `buildings` holding one node per building | TRIANGLES | none |
| PointCloud | nothing | POINTS | `_CLASSIFICATION`, `_INTENSITY`, `COLOR_0`, when present |
| StreamlineCollection | nothing | LINES | with a Field: `COLOR_0`, `_<NAME>` |

There are no normals; `GLTFLoader` shades triangles flat. A Mesh from
`city_surface_mesh` or `city_flat_mesh`, the Datasets that declare
`glb_ground_markers`, with one marker per face, some negative (ground) and
some not, is split: `terrain` holds the faces with negative markers and
`buildings` the others; vertices along wall bottoms are in both. Any other
Mesh is one node, since its markers are free labels. A
City's `terrain` is its first terrain mesh with triangles, as one node. Its
other children, such as trees and further terrains, and terrain rasters are
not written, and no warning names them. A node with nothing to hold is absent.

Each building node, in collection order, is named by the building id. Its
`extras`, which three.js copies to `userData`, hold the building attributes,
keys sorted, and `id`, the building id even when an attribute is named `id`.
Read the id from `userData.id`: `GLTFLoader` sanitizes node names, and an
attribute `name` overrides `userData.name`. `GLTFLoader` copies `extras` with
`Object.assign`, so an attribute named after a member of `Object.prototype`,
such as `__proto__`, `constructor` or `toString`, replaces the prototype of
that `userData` or shadows the member, and an integer beyond 2^53 loses
precision in any JavaScript JSON reader, as it does in GeoJSON. A building
node is a Mesh, so a raycast hit's `object.userData.id` names the picked
building; a raycast also hits hidden nodes, so in a City cast against the
`buildings` node. The id is
the footprint source's `id` property when it has one; when several buildings
share it, each gets `#<n>` added, and the attribute `source_id` keeps the
shared value unless the source already set one. Otherwise the id is a random
UUID made when the Dataset runs: the model and its re-exports keep it, but it
differs between two runs, and so between `buildings` and `city`. Match such
buildings on a source identifier among the attributes, such as
`objektidentitet` in the default `LM` footprints, which several footprints can
share. A building is meshed from the first of LOD3, LOD2 and LOD1 that is a
MultiSurface, without its semantic regions. A surface that cannot be meshed
as given, such as a ring that crosses itself or has no area, does not fail the
export: it is cleaned, keeping its largest valid part, and meshed again, or else
left out, and a manifest warning names the building, the LoD and how many of its
surfaces were repaired or left out. A building without such a MultiSurface, or
whose mesh has no triangles, is left out, and the manifest's `warnings` count
those buildings.

A point cloud has one vertex per selected input row and no indices.
`_CLASSIFICATION` and `_INTENSITY` hold the raw values of those rows when the
cloud has them; with a classification, `COLOR_0` gives each class its ASPRS
LAS 1.4 colour (in sRGB, ground `#a0522d`, building `#e6cc79`, water
`#1e88e5`; a class outside the standard set is cyan `#00bcd4`). A GLB holds at
most as many rows as its point cap: 5,000,000 by default, so that it stays a
job-sized download (60 MB of positions, 120 MB with classification, intensity
and colours, at 24 bytes a point). The environment variable
`DTCC_GLB_POINT_CAP` sets the cap, read at each export; a value that is not a
positive integer is ignored with a warning, and the default applies. Rows, not
distinct positions, are counted, since points may repeat the same XYZ. A
larger cloud is first validated as canonical export validates it, then
sampled: its rows are cut into as many blocks of consecutive rows as the cap
and one random row of each block is drawn, so the GLB holds exactly the cap's
number of distinct rows, in input order. The same ordered input, in the same
software environment, with the same cap, gives the same rows and the same GLB.
The manifest's `warnings`
count the rows left out, as in `3946000 of 8946000 points left out of the GLB
to meet its point cap`, and `placement` covers the rows drawn. The package's
canonical model keeps every point. `GLTFLoader` draws points one pixel wide
unless the viewer sets a size.

Streamlines have uint32 index pairs `(i, i + 1)` joining consecutive vertices
of one line, never two lines. `GLTFLoader` makes a `LineSegments`, which WebGL
draws one pixel wide. A streamline with fewer than two vertices is left out,
and the manifest's `warnings` count those streamlines.

A count of buildings, streamlines or points left out, and a building's
repaired or left-out surfaces, describe their own GLB. Loading the package
restores them into the model's Dataset Context, but every canonical export, in
any format, leaves them out of the new manifest; a GLB writes its own.

A Mesh or streamlines with Fields carry one: the one `field=` names, else the
only one, else the product's glb `field` default (`speed` for streamlines);
otherwise export raises and lists the Fields. It also raises for an unknown
Field or component, a Field of more than three components without a component,
an association other than vertex or face on a Mesh, or vertex on streamlines,
and values beyond float32. Its raw values are the float32 attribute `_<NAME>`:
the selection in upper case, each character outside `A-Z0-9_` replaced by `_`
(`velocity:u` gives `_VELOCITY_U`). `GLTFLoader` lowercases custom attribute
names: `_ELEVATION` arrives as `geometry.attributes._elevation`. The attribute
is SCALAR; a whole two-component Field is VEC2 `(east, north)`, and a whole
three-component Field is VEC3 in the glTF frame, so the model's `(u, v, w)` is
`(x, -z, y)` of the attribute; a component chosen with `"name:component"` is
taken in the model frame (`u` is east). float32, here and for points, holds
integers exactly up to 2^24. The raw values allow recolouring and picking.

`COLOR_0` is normalized RGBA8 in linear RGB: the value (a vector's magnitude)
mapped through `colormap` over `value_range`, as for PNG. Triangles with
colours have a lit, non-metallic, fully rough material, so the scene's lights
shade them; for colours that match the legend exactly, use an unlit material.
Points and lines have no material, and three.js draws them unlit. A face Field
is unwelded, three vertices per triangle. A non-finite value is written as 0.0
in every component, with alpha 0: a mesh's material then has `alphaMode`
`MASK`, which hides the surface around that vertex, and a line segment that
touches it is left out. Export raises when no drawn value is finite or no
segment is left.

`rendering` holds `field`, `unit`, `value_range` and `colormap`, always all
four, for a legend, and `attribute`, the `_<NAME>` written; a GLB without a
Field has none. `value_range` defaults to the finite minimum and maximum over
the values drawn, which leaves out vertices no triangle or line segment uses,
and `unit` to the Field's unit, then the Dataset's `value_units` view hint,
else null.

To load it in three.js, with `entry` the GLB's manifest entry, `url` the GLB,
`scene` a z-up scene and `ref` one `[x, y, z]` shared by every layer:

```js
import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";

const gltf = await new GLTFLoader().loadAsync(url);
gltf.scene.children[0].position.set(0, 0, 0); // the root holds the origin
gltf.scene.rotation.x = Math.PI / 2; // y-up to z-up: (east, north, up)
const [x, y, z] = entry.placement.origin;
gltf.scene.position.set(x - ref[0], y - ref[1], z - ref[2]);
scene.add(gltf.scene);
```

## Reader compatibility

The manifest stays `dtcc-dataset-manifest-v3`. `placement`, `rendering` and
the `tile` role are optional additions; `placement` and `rendering` are omitted
from an artifact that has none. Every artifact record has `crs` and `bounds`
keys, null when they do not apply; a derived artifact with values for them, as
a GeoJSON artifact has, is also an addition. Packages without these additions
load unchanged. Readers that predate them reject a package that carries them,
with their existing validation errors, so enriched packages are not backward
compatible. The mesh `placement` and `rendering` of a GLB artifact are a later
addition of the same kind: readers that accept a raster `placement` but
predate GLB reject them.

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
