"""Show VGR primary care centres among reconstructed buildings in Masthugget."""

import dtcc_core as dtcc

source = "vgr"
facility_type = "primary_care_centre"
bounds = dtcc.Bounds(317420, 6399010, 318140, 6399490)

facilities = dtcc.datasets.healthcare_facilities(
    bounds=bounds, source=source, facility_type=facility_type, strict_live=True
)
facilities.info()

city = dtcc.datasets.city(bounds=bounds, lod="lod2")
city.remove_geometry(dtcc.model.GeometryType.POINT_CLOUD)
plt = dtcc.plotting.require_matplotlib()
ax = plt.figure(figsize=(11, 8)).add_subplot(projection="3d", computed_zorder=False)
ax.set_autoscale_on(False)
city.plot(ax=ax, show=False, theme="light", max_elements=250_000)
ax.collections[0].set(edgecolor="#26352D55", linewidth=0.25)
ax.view_init(elev=42, azim=-70)
ax.set_title("Primary care centres and reconstructed buildings", fontsize=16)
ax.set_prop_cycle(color=["#AD2444", "#304E9E", "#08787E", "#654583"])

marker_z = ax.get_zlim()[1] + 8
ax.set_zlim(top=marker_z + 12)
marker = dict(marker="P", markevery=[1], markersize=12, markeredgecolor="white")
sites = facilities.facilities()
for facility in sites:
    point = facility.get_geometry(id="location")
    x, y = point.x, point.y
    ground_z = city.terrain.raster.get_value(x, y)
    name = facility.attributes["name"]
    ax.plot([x, x], [y, y], [ground_z, marker_z], label=name, zorder=5, **marker)

if sites:
    ax.legend(loc="upper left", frameon=False, labelcolor="#172536")
dtcc.plotting.show_plot(True)
