"""Plot VGR primary care centres in Majorna and Masthugget, Gothenburg."""

import dtcc_core as dtcc

source = "vgr"
facility_type = "primary_care_centre"
bounds = dtcc.Bounds(316100, 6398300, 318050, 6399500)

facilities = dtcc.datasets.healthcare_facilities(
    bounds=bounds,
    source=source,
    facility_type=facility_type,
    strict_live=True,
)
facilities.info()
facilities.plot()
