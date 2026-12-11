# Healthcare facilities

Use `dtcc_core.datasets.healthcare_facilities` to select published facility
locations by source, facility type and bounds. Bounds use SWEREF 99 TM
(EPSG:3006), with easting first and northing second. The dataset uses the
horizontal extent of the bounds and includes points on its boundary.

```python
import dtcc_core as dtcc

facilities = dtcc.datasets.healthcare_facilities(
    bounds=dtcc.Bounds(316100, 6398300, 318050, 6399500),
    source="vgr",
    facility_type="primary_care_centre",
    strict_live=True,
)
for facility in facilities.facilities():
    point = facility.get_geometry(id="location")
    print(facility.attributes["name"], point.x, point.y)
```

Each facility has a point, a name and a facility type. The `source_id` and
`hsa_id` attributes hold the original strings when present and are otherwise
`None`. Use `format="geojson"` for RFC 7946 longitude/latitude bytes, or call
`facilities.export("healthcare.dtccpkg", canonical=True, format="geojson")`
to save the native model with a GeoJSON artifact. Native package readers must
support the Protobuf `HEALTHCARE_FACILITY_COLLECTION` kind (22) in wire
version 7 and its binding in semantic schema 0.9.0.

## Source and coverage

Västra Götalandsregionen publishes two CSV distributions under
[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).

| Facility type | Distribution | Coverage |
| --- | --- | --- |
| `primary_care_centre` (default) | [Vårdcentraler i Vårdval vårdcentral](https://www.dataportal.se/datasets/197_1241) | Participating primary care centres in Västra Götaland |
| `hospital` | [Sjukhus](https://www.dataportal.se/datasets/197_1248) | Published hospital locations in Västra Götaland |

The hospital CSV was last modified on 28 June 2024. The published points
represent hospital locations and may reflect that source date. The CSV's
`id` is carried as `source_id`. The hospital distribution provides no HSA-id
field. Results and exports record the selected distribution and the CSV's
reported modification time when available.

The [hospital demo](../../demos/dataset_hospitals.py) selects
`facility_type="hospital"` and plots each hospital in its own LOD2 city scene.
The BKG TopPlusOpen bitmap is draped over the terrain. The demo also saves a
zoomable HTML map of the published locations with `save_map()`.

An empty result reports `outside_source_extent` when the requested bounds are
wholly outside the bounding box of the published points, or `no_matches` when
there are no points in the requested area. The point extent is approximate.
On an upstream failure the default result reports `upstream_error`.
Pass `strict_live=True` to raise a typed upstream error instead.
