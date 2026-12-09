# Dataset QA

`dtcc-core` keeps cheap dataset QA offline by default. Static QA audits
registered built-in dataset definitions, Dataset v2 context metadata, and
presentation/provenance fields without calling live providers:

```bash
python -m dtcc_core.datasets.qa --format markdown
```

Useful variants:

```bash
python -m dtcc_core.datasets.qa --format json
python -m dtcc_core.datasets.qa --include weather --strict
python -m dtcc_core.datasets.qa --output docs/datasets/qa-report.md
```

The maintained status matrix is `docs/datasets/qa-matrix.md`.

## Provider Fixtures

Provider parser tests use committed sample payloads under
`tests/datasets/fixtures/`. These fixtures are intentionally small and should
cover parser assumptions such as missing values, quality codes, timestamps,
station filtering, and representative provider field names.

Run the fixture/parser checks with:

```bash
pytest tests/datasets/test_provider_fixtures.py
pytest tests/datasets/test_weather_dataset.py tests/datasets/test_hydrology_dataset.py tests/datasets/test_ocean_dataset.py tests/datasets/test_air_quality_dataset.py
pytest tests/datasets/test_roads_dataset.py tests/datasets/test_space_syntax_dataset.py
pytest tests/datasets/test_transit_vehicles_dataset.py
```

## Live Provider QA

Live provider checks are opt-in and are not part of default CI. Default dataset
test runs deselect tests marked `live`. To run live tests, set the explicit
environment gate:

```bash
DTCC_LIVE_DATASET_TESTS=1 pytest tests/datasets/live
```

You can also select the marker explicitly:

```bash
DTCC_LIVE_DATASET_TESTS=1 pytest tests/datasets --run-live
```

If live tests are selected without `DTCC_LIVE_DATASET_TESTS=1`, pytest skips
them with an explicit reason. Credentialed providers must report missing
credentials with actionable skip or failure messages when strict live checks
are requested.

Live dataset tests run provider calls in strict mode when the dataset supports
it. Transient upstream failures classified as `connection`, `timeout`, or
`http_5xx` may skip the affected live case because they do not prove a dataset
contract regression. Non-transient `DatasetUpstreamError` failures such as
`http_4xx`, malformed provider payloads, invalid parameters, or untyped
exceptions fail the live run and should be investigated.

The same rule applies to every live test through
`tests/datasets/live/live_policy.py`: connection errors, timeouts and HTTP 5xx
or 429 responses skip the case, and any other error fails it, including HTTP
4xx, TLS and URL errors, and malformed payloads. The policy also looks at the
original error when a download helper wraps it with `raise ... from`. Skipping hides outages, so the workflow below reports the skip count
alongside the failures.

The `live-dataset-checks` GitHub workflow runs `tests/datasets/live` every
Monday and on manual dispatch. It writes a per-test status table to the run
summary and posts the passed, failed and skipped counts to Slack: failed,
cancelled and timed-out runs to the `SLACK_WEBHOOK_URL_DEVELOPMENT` channel,
passed runs to `SLACK_WEBHOOK_URL_GITHUB`. `tests/datasets/live/test_datasets_live.py` builds
the downloading datasets over a small Gothenburg bbox and checks that each
result still looks right, not just that it arrived: its CRS when it records
one, that it overlaps the bbox, the fields downstream code relies on, and loose
value ranges (`tests/datasets/live/live_checks.py`). A failure lists what
changed on one line, for example `CRS is EPSG:4326, expected EPSG:3006`, so
the run summary shows it. A satellite image that is almost one near-white
colour skips, because cloud or snow over the bbox gives it; a flat image of a
darker colour fails as a placeholder.
`tests/datasets/test_live_checks.py` tests the checks offline. Not covered in
CI:

- orthophoto, because its tile server is reachable only on the Chalmers
  network or VPN (`DTCC_ORTHOPHOTO_URL` is unset in CI);
- transit vehicles, because the repository has no `TRAFIKLAB_API_KEY` or
  `VASTTRAFIK_AUTHENTICATION_KEY` secret. The tests skip until both are added.

## Table Catalog QA

Concrete tangible-table dataset packages are generated in the tangible-table
repository from versioned table model profiles, not from `dtcc-core` demos.
The planned common command is:

```bash
python scripts/generate_table_catalog.py gbg_500m_2026_07
```

That generator must validate `model.yaml`, `datasets.yaml`, package artifacts,
and publish configuration before publishing is allowed.
