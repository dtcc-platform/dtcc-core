"""Map VGR hospital locations in the Trollhättan–Uddevalla area."""

import dtcc_core as dtcc

bounds = dtcc.Bounds(310000, 6460000, 350000, 6480000)

hospitals = dtcc.datasets.healthcare_facilities(
    bounds=bounds, source="vgr", facility_type="hospital", strict_live=True
)
hospitals.info()
print(hospitals.save_map("output/hospitals.html"))
hospitals.plot(labels=True)
