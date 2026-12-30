"""Draw SCB statistical localities and their population around Gothenburg."""

import dtcc_core as dtcc

bounds = dtcc.Bounds(310000, 6380000, 332000, 6410000)
year = 2025

localities = dtcc.datasets.statistical_localities(bounds=bounds, year=year)
localities.info()
dtcc.datasets.statistical_localities.plot(localities, label_count=None)
