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
ax = dtcc.plotting.plot_healthcare_context(city, facilities.facilities(), show=False)
ax.set_title("Primary care centres and reconstructed buildings", fontsize=16)
dtcc.plotting.show_plot(True)
