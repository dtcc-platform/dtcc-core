# Weather forecast

`datasets.weather_forecast` fetches hourly air temperature at 2 m, wind speed at
10 m, and wind direction at 10 m from Open-Meteo. It uses the provider's
[Best Match forecast](https://open-meteo.com/en/docs), which can combine models
according to the location and valid time.

Run `uv run python demos/dataset_weather_forecast.py` to plot seven days of hourly
temperature in Gothenburg. [Runnable demo](../../demos/dataset_weather_forecast.py)

```python
from datetime import UTC, datetime, timedelta

from dtcc_core import datasets

start = datetime.now(UTC).replace(minute=0, second=0, microsecond=0)
forecast = datasets.weather_forecast(
    location=(18.07, 59.33),
    crs="EPSG:4326",
    start=start,
    end=start + timedelta(days=2),
    parameters=["air_temperature", "wind_speed", "wind_direction"],
)
temperature = forecast[("open_meteo:location", "air_temperature")]
temperature.plot()
```

As with historical weather, use a coordinate tuple, a `Point`, or the center
of `Bounds`. The default CRS is EPSG:3006. A parameter string returns a
`TimeSeries`, and a list returns a `TimeSeriesCollection`. Omit `parameters` to
fetch all three. The forecast uses Celsius, m/s, and degrees respectively.
Results have the `forecast` role and include the requested location, the sampled
grid point, and coverage metadata.

`start` and `end` specify a half-open UTC interval. Open-Meteo's documented
window begins at 00:00 UTC today and extends up to 16 days. Use
`datasets.weather_forecast.availability(location=..., crs=...)` to inspect
the advertised interval and supported parameters without a network call.
Fetch the forecast to check actual coverage. See [historical weather](weather-history.md)
for archived observations and reanalysis.

Missing values are represented by NaN. Inspect `result.attributes` for coverage
and upstream errors. Pass `strict_live=True` to raise on provider failures.
Set `cache_ttl_s=0` to bypass the default five-minute response cache. An optional
`api_key` selects Open-Meteo's customer endpoint. See the
[Open-Meteo service terms](https://open-meteo.com/en/terms).
