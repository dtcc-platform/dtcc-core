"""Map estimated car travel times to destinations around Chalmers, Gothenburg."""

import dtcc_core as dtcc

bounds = dtcc.Bounds(318900, 6396800, 321100, 6399200)
starts = [(319400, 6398840), (320850, 6398890), (319650, 6397410), (320600, 6399000)]
destinations = [(319970, 6397910), (320570, 6398870)]
roads = dtcc.datasets.roads(bounds=bounds, network="drive")
if len(roads.edges) == 0:
    raise ValueError("No driveable OpenStreetMap roads in the demo bounds.")
destination_indices, seconds, paths = roads.car_travel_time(
    starts, destinations, max_snap_distance_m=150, return_paths=True
)
ax = roads.plot(
    title="Fastest destination by car · Gothenburg",
    theme="light",
    color="#aeb8bb",
    presentation=False,
    metadata=False,
    legend=False,
    show=False,
)
ax.set(xlim=(bounds.xmin, bounds.xmax), ylim=(bounds.ymin, bounds.ymax))
for number, point in enumerate(destinations, start=1):
    ax.scatter(*point, marker="^", color="#27343b", zorder=3)
    ax.annotate(f"D{number}", point, (7, -4), textcoords="offset points")
for i, point in enumerate(starts):
    index, path, minutes = destination_indices[i], paths[i], seconds[i] / 60
    color = f"C{i % 10}" if path is not None else "#646b70"
    if path:
        dtcc.plotting.plot_line_segments(
            ax, path, color=color, linewidth=3, capstyle="round"
        )
    result = f"D{index + 1} ({minutes:.1f} min)" if index >= 0 else "unreachable"
    label = f"S{i + 1} → {result}"
    print(label)
    ax.scatter(*point, color=color, zorder=3)
    ax.annotate(label, point, (-7, 6), textcoords="offset points", ha="right")
ax.text(0.98, 0.02, "© OpenStreetMap contributors", transform=ax.transAxes, ha="right")
dtcc.plotting.show_plot(True)
