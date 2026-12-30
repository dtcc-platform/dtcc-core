"""Show VGR hospitals among reconstructed buildings over a basemap."""

import dtcc_core as dtcc

bounds = dtcc.Bounds(310000, 6460000, 350000, 6480000)
half_width, half_height = 280, 260  # metres

hospitals = dtcc.datasets.healthcare_facilities(
    bounds=bounds, source="vgr", facility_type="hospital", strict_live=True
)
hospitals.info()
print(hospitals.save_map("output/hospitals.html"))

sites = hospitals.facilities()
plt = dtcc.plotting.require_matplotlib()
figure = plt.figure(figsize=(14, 7), layout="compressed")
for index, hospital in enumerate(sites, start=1):
    point = hospital.get_geometry(id="location")
    x, y = point.x, point.y
    campus = dtcc.Bounds(
        x - half_width, y - half_height, x + half_width, y + half_height
    )
    city = dtcc.datasets.city(bounds=campus, lod="lod2")
    ax = figure.add_subplot(1, len(sites), index, projection="3d")
    dtcc.plotting.plot_healthcare_context(
        city, [hospital], ax=ax, basemap=True, show=False
    )
    ax.set_title(hospital.attributes["name"], fontsize=15, y=0.86)
    ax.get_legend().remove()
dtcc.plotting.show_plot(True)
