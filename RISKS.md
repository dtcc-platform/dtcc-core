# Accepted risks

- A canonical GeoTIFF or PNG export labels band 4 of every uint8 four-band
  Raster as alpha, so a hand-loaded RGBI tile shows its near-infrared band as
  transparency (`dtcc_core/io/raster.py`, `write_georeferenced_tif`;
  `dtcc_core/datasets/package.py`, `_prepare_raster_artifact`).
