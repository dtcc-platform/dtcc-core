"""Plot the next 24 hours of temperature in Gothenburg (requires internet)."""

from datetime import UTC, datetime, timedelta

import dtcc_core as dtcc

location = (11.97, 57.70)  # Longitude, latitude in EPSG:4326.
next_hour = datetime.now(UTC).replace(minute=0, second=0, microsecond=0) + timedelta(
    hours=1
)

forecast = dtcc.datasets.weather_forecast(
    location=location,
    crs="EPSG:4326",
    start=next_hour,
    end=next_hour + timedelta(hours=(7 * 24)),
    parameters="air_temperature",
    strict_live=True,
)
forecast.info()
forecast.plot(title="Gothenburg hourly temperature forecast")
