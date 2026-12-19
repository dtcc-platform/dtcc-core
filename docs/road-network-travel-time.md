# Car travel time in a road network

Use `RoadNetwork.car_travel_time(starts, destinations)` to find the fastest
reachable destination for each start. The result is a pair of arrays in start
order. The first array contains zero-based indices into `destinations`, and the
second contains estimated travel times in seconds. A start without a reachable
destination has index `-1` and time `inf`. Equal computed times favor the first
destination in input order.

Pass `return_paths=True` to also receive a list of the selected paths in start
order. Each path is a tuple of `(n, 2)` XY arrays, one for each traversed road
piece in driving order. The path runs from the projected start to the projected
destination. `()` indicates that the start and selected destination share a
snapped node, and `None` indicates an unreachable start. Draw the pieces
separately to preserve the stored geometry where road endpoints differ
slightly at a shared graph node.

## Run the Gothenburg demo

From the repository root, run:

```bash
uv run python demos/car_travel_time.py
```

The [demo](../demos/car_travel_time.py) loads driveable OpenStreetMap roads
around Chalmers Johanneberg. Circles mark start points and triangles mark
candidate destinations. Each reachable start is shown with a route in the same
colour and a label with the selected destination and estimated minutes. Route
lines begin and end at the points' projections on the road. Edit `starts` and
`destinations` in the script to try other points. The demo needs internet
access to download an uncached road extract.

## Run an offline example

Run this Python example from the repository root with `uv run python`. The road
from `(0, 0)` to `(1000, 0)` is one-way. The first start reaches the farther
destination in 36 seconds. The second start can only travel onwards to that
same destination and takes 18 seconds. The third start is on a disconnected
road. Edit the coordinate lists to try other points.

```python
import numpy as np
from dtcc_core.model import RoadNetwork

roads = RoadNetwork(
    vertices=np.array([[0, 0], [0, 300], [1000, 0], [0, 900], [200, 900]]),
    edges=np.array([[0, 1], [0, 2], [3, 4]]),
    length=np.array([300, 1000, 200]),
    attributes={"maxspeed_kmh": [15, 100, 50], "oneway": [False, True, False]},
)
starts = [(0, 0), (500, 10), (100, 900)]
destinations = [(0, 300), (1000, 0)]
indices, seconds = roads.car_travel_time(starts, destinations)
print(indices)  # [ 1  1 -1]
print(seconds)  # [36. 18. inf]
```

## How the estimate works

- **Coordinate frame.** Supply `(x, y)` or `(x, y, z)` rows in the same planar
  metre coordinate system as the network. The calculation uses XY and assumes
  metres when the network has no declared CRS. A declared CRS must be projected
  with metre axes. CRS declarations on the network and the road geometry used
  for snapping must agree. Their transforms must be identity transforms.
- **Car access and point matching.** With an OSM `highway` column, the method
  applies DTCC Core's `drive` filter, including its access-tag rules. Otherwise
  the caller supplies the driveable network. Each point is projected to the
  closest driveable edge in XY. Equal spatial distances favor the first edge.
  Coincident edges with the same graph endpoints are all considered at that
  position. A projection within 1 cm along an edge from a junction uses that
  junction so centimetre rounding of network vertices preserves access to
  connecting roads. The method uses edge-aligned line geometry in stored edge order when
  available and straight chords between graph vertices otherwise. Set
  `max_snap_distance_m` to exclude points too far from the network. The default
  allows any snap distance. The estimate covers the trip between projections.
- **Length and speed.** The method uses `RoadNetwork.length` in metres when
  available and planar line lengths otherwise. A partial edge uses its fraction
  of the line length. Each edge uses a finite positive `maxspeed_kmh` value,
  or a single numeric `maxspeed` in km/h or mph, then `default_speed_kmh`
  (50 km/h unless set by the caller). Missing, nonpositive and unsupported speed
  values fall through to the next source.
- **Direction and connectivity.** `oneway=True` (including `yes` and `1`) admits
  travel in stored edge order. `oneway=-1` admits travel in reverse edge order.
  For Overpass data with normalized `oneway=True`, `oneway_raw=-1` records a
  direction already applied by the loader. Motorways and roundabouts default
  to one-way. An explicit `no` permits both directions. Other edges, including
  motorway links, default to two-way.
  Connectivity follows graph vertex indices, including at the endpoints of
  snapped edges. The estimate uses static edge speeds and omits traffic, turns,
  intersection delays, and the distance between a point and its projection.
