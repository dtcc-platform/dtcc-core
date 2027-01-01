import numpy as np
import pytest
from shapely.geometry import Polygon

from dtcc_core.io.data import deso as deso_data
from dtcc_core.io.data.deso import (
    attach_deso_statistics,
    deso_from_geodataframe,
    download_deso_statistics,
    filter_deso_geodataframe,
)
from dtcc_core.model import Bounds, Field

try:
    import geopandas as gpd
except ImportError:
    gpd = None


pytestmark = pytest.mark.skipif(gpd is None, reason="GeoPandas is required")


def test_filter_deso_geodataframe_by_bounds():
    inside = Polygon([(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])
    outside = Polygon([(10, 10), (11, 10), (11, 11), (10, 11), (10, 10)])
    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside", "outside"]},
        geometry=[inside, outside],
        crs="EPSG:3006",
    )

    filtered = filter_deso_geodataframe(gdf, Bounds(-1.0, -1.0, 2.0, 2.0))

    assert filtered["desokod"].tolist() == ["inside"]


@pytest.mark.parametrize(
    ("topic", "table", "dimension", "category"),
    [
        ("population", "TAB6574", "Alder", "80-"),
        ("households", "TAB6568", "Hushallstyp", "ESUB"),
    ],
)
def test_fetch_historical_deso_controls_batches_totals_and_categories(
    monkeypatch, topic, table, dimension, category
):
    from unittest.mock import Mock

    payload = {"data": [{"key": ["zone", category, "2019"], "values": [".."]}]}
    post = Mock()
    post.return_value.json.return_value = payload
    monkeypatch.setattr(deso_data.requests, "post", post)

    archive = deso_data.fetch_deso_control_table(["zone"], 2019, topic)

    query = {
        item["code"]: item["selection"]["values"]
        for item in archive["request"]["query"]
    }
    assert query["Region"] == ["zone"]
    assert query["Tid"] == ["2019"]
    assert query[dimension][0].lower() == "totalt"
    assert category in query[dimension]
    post.assert_called_once()
    assert post.call_args.args == (
        f"https://statistikdatabasen.scb.se/api/v2/tables/{table}/data",
    )
    assert post.call_args.kwargs["json"] == {
        "selection": [
            {"variableCode": code, "valueCodes": values}
            for code, values in query.items()
        ]
    }
    assert archive["url"] == post.call_args.args[0]
    assert archive["http_request"] == {
        "method": "POST",
        "params": post.call_args.kwargs["params"],
        "json": post.call_args.kwargs["json"],
    }
    assert archive["response"] == payload


def test_fetch_deso_controls_rejects_an_error_payload(monkeypatch):
    from unittest.mock import Mock

    post = Mock()
    post.return_value.json.return_value = {"error": "No result"}
    monkeypatch.setattr(deso_data.requests, "post", post)

    with pytest.raises(ValueError, match="SCB.*data rows"):
        deso_data.fetch_deso_control_table(["zone"], 2019, "population")


def test_download_deso_statistics_parses_scb_response(monkeypatch, tmp_path):
    posted = []
    messages = []

    class Response:
        def raise_for_status(self):
            pass

        def json(self):
            return {
                "data": [
                    {
                        "key": ["inside_DeSO2025", "totalt", "1+2", "2025"],
                        "values": ["123"],
                    },
                    {
                        "key": ["outside_DeSO2025", "totalt", "1+2", "2025"],
                        "values": ["456"],
                    },
                ]
            }

    def fake_post(url, params, json, headers, timeout):
        posted.append((url, params, json, headers, timeout))
        return Response()

    monkeypatch.setattr("dtcc_core.io.data.deso.requests.post", fake_post)
    monkeypatch.setattr("dtcc_core.io.data.deso.info", messages.append)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)

    fields = download_deso_statistics(
        codes=["inside", "outside"],
        statistics=["population"],
        year=2025,
    )

    assert fields[0].name == "population_total"
    assert fields[0].values.tolist() == [[123.0], [456.0]]
    url, params, body, headers, timeout = posted[0]
    assert url == "https://statistikdatabasen.scb.se/api/v2/tables/TAB6574/data"
    assert params == {"lang": "sv", "outputFormat": "json-px"}
    assert body == {
        "selection": [
            {
                "variableCode": "Region",
                "valueCodes": ["inside_DeSO2025", "outside_DeSO2025"],
            },
            {"variableCode": "Alder", "valueCodes": ["totalt"]},
            {"variableCode": "Kon", "valueCodes": ["1+2"]},
            {"variableCode": "ContentsCode", "valueCodes": ["000007Y7"]},
            {"variableCode": "Tid", "valueCodes": ["2025"]},
        ]
    }
    assert headers["User-Agent"] == deso_data.SCB_USER_AGENT
    assert headers["Accept"] == "application/json"
    assert timeout == (
        deso_data.SCB_CONNECT_TIMEOUT_SECONDS,
        deso_data.SCB_READ_TIMEOUT_SECONDS,
    )
    assert any(
        "Downloading DeSO statistics from SCB" in message for message in messages
    )
    assert any("population_total" in message for message in messages)


def test_download_deso_statistics_uses_topic_latest_years(monkeypatch, tmp_path):
    posted = []

    class Response:
        def raise_for_status(self):
            pass

        def json(self):
            return {
                "data": [
                    {
                        "key": ["inside_DeSO2025"],
                        "values": ["123"],
                    }
                ]
            }

    def fake_post(url, params, json, headers, timeout):
        posted.append((url, json["selection"]))
        return Response()

    monkeypatch.setattr("dtcc_core.io.data.deso.requests.post", fake_post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)

    fields = download_deso_statistics(
        codes=["inside"],
        statistics=["population", "employment", "cars"],
    )

    assert [field.name for field in fields] == [
        "population_total",
        "employed_residents_total",
        "cars_total",
        "cars_in_traffic",
    ]
    assert posted[0][1][-1] == {"variableCode": "Tid", "valueCodes": ["2025"]}
    assert posted[1] == (
        "https://statistikdatabasen.scb.se/api/v2/tables/TAB6680/data",
        [
            {"variableCode": "Region", "valueCodes": ["inside_DeSO2025"]},
            {"variableCode": "Kon", "valueCodes": ["1+2"]},
            {"variableCode": "Alder", "valueCodes": ["15-74"]},
            {"variableCode": "ContentsCode", "valueCodes": ["0000089X"]},
            {"variableCode": "Tid", "valueCodes": ["2024"]},
        ],
    )
    assert posted[2] == (
        "https://statistikdatabasen.scb.se/api/v2/tables/TAB6589/data",
        [
            {"variableCode": "Region", "valueCodes": ["inside_DeSO2025"]},
            {"variableCode": "Bestand", "valueCodes": ["TOT", "ITRAF"]},
            {"variableCode": "ContentsCode", "valueCodes": ["000007ZL"]},
            {"variableCode": "Tid", "valueCodes": ["2025"]},
        ],
    )


def test_download_deso_statistics_rejects_unsupported_statistic_year():
    with pytest.raises(ValueError, match="employment.*2025"):
        download_deso_statistics(
            codes=["inside"],
            statistics=["employment"],
            year=2025,
        )


def test_download_deso_statistics_reports_request_failure(monkeypatch, tmp_path):
    def fake_post(url, params, json, headers, timeout):
        raise deso_data.requests.exceptions.Timeout("timed out")

    monkeypatch.setattr("dtcc_core.io.data.deso.requests.post", fake_post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)

    with pytest.raises(RuntimeError, match="population_total.*2025"):
        download_deso_statistics(
            codes=["inside"],
            statistics=["population"],
            year=2025,
        )


def test_download_deso_statistics_uses_cached_values(monkeypatch, tmp_path):
    posted = []
    messages = []

    class Response:
        def raise_for_status(self):
            pass

        def json(self):
            return {
                "data": [
                    {
                        "key": ["inside_DeSO2025", "totalt", "1+2", "2025"],
                        "values": ["123"],
                    }
                ]
            }

    def fake_post(url, params, json, headers, timeout):
        posted.append((url, params, json, headers, timeout))
        return Response()

    monkeypatch.setattr("dtcc_core.io.data.deso.requests.post", fake_post)
    monkeypatch.setattr("dtcc_core.io.data.deso.info", messages.append)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)

    first = download_deso_statistics(
        codes=["inside"],
        statistics=["population"],
        year=2025,
    )
    second = download_deso_statistics(
        codes=["inside"],
        statistics=["population"],
        year=2025,
    )

    assert len(posted) == 1
    assert first[0].values.tolist() == [[123.0]]
    assert second[0].values.tolist() == [[123.0]]
    assert any("Using cached SCB DeSO statistic" in message for message in messages)


def test_download_deso_statistics_reads_existing_cache(monkeypatch, tmp_path):
    from unittest.mock import Mock

    cache = tmp_path / "downloaded_deso" / "statistics"
    cache.mkdir(parents=True)
    np.save(cache / "population_total_2025_85960dde46db188f.npy", [123.0])
    post = Mock()
    monkeypatch.setattr(deso_data.requests, "post", post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)

    (field,) = download_deso_statistics(["inside"], ["population"], year=2025)

    assert field.values.tolist() == [[123.0]]
    post.assert_not_called()


@pytest.mark.parametrize(("geometry_year", "year"), [(2018, 2019), (2025, 2025)])
def test_attach_deso_statistics_adds_area_fields(monkeypatch, geometry_year, year):
    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside"]},
        geometry=[Polygon([(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])],
        crs="EPSG:3006",
    )
    deso = deso_from_geodataframe(gdf, year=geometry_year)

    monkeypatch.setattr(
        "dtcc_core.io.data.deso.download_deso_statistics",
        lambda codes, statistics, year, source="SCB": [
            Field(
                name="population_total",
                unit="persons",
                values=np.array([123.0]),
                dim=1,
            )
        ],
    )

    attach_deso_statistics(deso, statistics=["population"], year=year)

    assert deso.attributes["statistics"] == ["population"]
    assert deso.attributes["statistics_year"] == year
    assert deso.attributes["statistics_years"] == {"population": year}
    assert deso.areas[0].attributes["population_total"] == 123.0
    assert deso.fields["population_total"].values.tolist() == [[123.0]]


def test_attach_deso_statistics_records_mixed_default_years(monkeypatch):
    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside"]},
        geometry=[Polygon([(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])],
        crs="EPSG:3006",
    )
    deso = deso_from_geodataframe(gdf, year=2025)

    monkeypatch.setattr(
        "dtcc_core.io.data.deso.download_deso_statistics",
        lambda codes, statistics, year, source="SCB": [
            Field(
                name="population_total",
                unit="persons",
                values=np.array([123.0]),
                dim=1,
            ),
            Field(
                name="employed_residents_total",
                unit="persons",
                values=np.array([99.0]),
                dim=1,
            ),
        ],
    )

    attach_deso_statistics(deso, statistics=["population", "employment"])

    assert deso.attributes["statistics"] == ["population", "employment"]
    assert "statistics_year" not in deso.attributes
    assert deso.attributes["statistics_years"] == {
        "population": 2025,
        "employment": 2024,
    }
    assert deso.fields["employed_residents_total"].values.tolist() == [[99.0]]


def test_download_deso_filters_converts_and_reuses_cached_geopackage(
    monkeypatch, tmp_path
):
    from types import SimpleNamespace
    from unittest.mock import Mock

    import requests

    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside", "outside"]},
        geometry=[
            Polygon([(0, 0), (2, 0), (2, 2), (0, 2)]),
            Polygon([(10, 10), (12, 10), (12, 12), (10, 12)]),
        ],
        crs="EPSG:3006",
    )
    fixture_path = tmp_path / "source.gpkg"
    gdf.to_file(fixture_path, driver="GPKG")
    response = SimpleNamespace(
        content=fixture_path.read_bytes(), raise_for_status=lambda: None
    )
    get = Mock(return_value=response)
    monkeypatch.setattr(deso_data.requests, "get", get)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path / "cache")
    bounds = Bounds(-1, -1, 3, 3)

    result = deso_data.download_deso(bounds)
    assert result.codes == ["inside"]
    assert result.transform.srs == "EPSG:3006"
    assert result.attributes["area_count"] == 1
    assert result.areas[0].get_geometry("lod0").to_polygon().area == pytest.approx(4)
    assert get.call_count == 1
    assert get.call_args.kwargs["timeout"] == (
        deso_data.SCB_CONNECT_TIMEOUT_SECONDS,
        deso_data.SCB_READ_TIMEOUT_SECONDS,
    )
    cached = deso_data.download_deso_geodataframe(bounds)
    assert cached.desokod.tolist() == ["inside"]
    assert get.call_count == 1
    (cache_path,) = (tmp_path / "cache").rglob("*.gpkg")
    assert cache_path.read_bytes() == response.content

    get.side_effect = requests.ConnectionError("offline fixture")
    with pytest.raises(RuntimeError, match="Failed to download DeSO"):
        deso_data.download_deso_geodataframe(bounds, use_cache=False)
    assert cache_path.read_bytes() == response.content
    assert not list((tmp_path / "cache").rglob("*.part"))


@pytest.mark.parametrize("corrupt_cache", [False, True])
@pytest.mark.parametrize("invalid_response", ["xml", "attributes"])
def test_deso_recovers_after_invalid_response(
    monkeypatch, tmp_path, corrupt_cache, invalid_response
):
    from types import SimpleNamespace
    from unittest.mock import Mock

    from shapely.geometry import box

    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside"]}, geometry=[box(0, 0, 2, 2)], crs="EPSG:3006"
    )
    fixture_path = tmp_path / "source.gpkg"
    gdf.to_file(fixture_path, driver="GPKG")
    if invalid_response == "xml":
        invalid = b"<ServiceExceptionReport/>"
    else:
        from pyogrio import write_dataframe

        attributes_path = tmp_path / "attributes.gpkg"
        write_dataframe(gdf.drop(columns="geometry"), attributes_path, driver="GPKG")
        invalid = attributes_path.read_bytes()
    get = Mock(
        side_effect=[
            SimpleNamespace(content=content, raise_for_status=lambda: None)
            for content in (invalid, fixture_path.read_bytes())
        ]
    )
    monkeypatch.setattr(deso_data.requests, "get", get)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path / "cache")
    bounds = Bounds(-1, -1, 3, 3)
    cache_path = deso_data._cache_path(bounds, 2025)
    if corrupt_cache:
        cache_path.parent.mkdir(parents=True)
        cache_path.write_bytes(invalid)

    with pytest.raises(RuntimeError, match="DeSO 2025 GeoPackage"):
        deso_data.download_deso_geodataframe(bounds)
    assert cache_path.exists() == corrupt_cache
    assert deso_data.download_deso_geodataframe(bounds).desokod.tolist() == ["inside"]
    assert cache_path.read_bytes() == fixture_path.read_bytes()
    assert get.call_count == 2


def test_deso_geopackage_retains_polygons_in_a_mixed_layer(tmp_path):
    from shapely.geometry import Point, box

    layer = gpd.GeoDataFrame(
        {"desokod": ["area", "missing", "point"]},
        geometry=[box(0, 0, 1, 1), None, Point(0.5, 0.5)],
        crs="EPSG:3006",
    )
    path = tmp_path / "deso.gpkg"
    layer.to_file(path, driver="GPKG")

    result = deso_data._read_deso_geopackage(path)
    assert result.desokod.tolist() == ["area"]


def test_filter_deso_geodataframe_accepts_a_point():
    import geopandas as gpd
    from shapely.geometry import box

    from dtcc_core.io.data.deso import filter_deso_geodataframe

    gdf = gpd.GeoDataFrame(
        {"desokod": ["A", "B"]},
        geometry=[box(0, 0, 10, 10), box(20, 20, 30, 30)],
        crs="EPSG:3006",
    )

    assert filter_deso_geodataframe(gdf, (5, 5, 5, 5))["desokod"].tolist() == ["A"]


@pytest.mark.parametrize(("geometry_year", "year"), [(2025, 2019), (2018, 2024)])
def test_statistics_reject_mismatched_boundaries(geometry_year, year):
    from dtcc_core.model import DeSO

    with pytest.raises(ValueError, match="geometry"):
        attach_deso_statistics(DeSO(attributes={"year": geometry_year}), ["age"], year)


def test_missing_deso_controls_remain_distinct_from_zero(monkeypatch, tmp_path):
    from unittest.mock import Mock

    post = Mock()
    post.return_value.json.return_value = {
        "data": [
            {"key": ["observed"], "values": ["0"]},
            {"key": ["suppressed"], "values": [".."]},
        ]
    }
    monkeypatch.setattr(deso_data.requests, "post", post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)
    controls = download_deso_statistics(
        ["observed", "suppressed", "absent"], ["population"], year=2019
    )
    np.testing.assert_equal(controls[0].values[:, 0], [0, np.nan, np.nan])


def test_deso_rejects_suffixed_region_for_historical_statistics(monkeypatch):
    from unittest.mock import Mock

    post = Mock()
    monkeypatch.setattr(deso_data.requests, "post", post)
    code = "1480C1010_DeSO2025"
    with pytest.raises(ValueError, match="2025 code.*2019"):
        download_deso_statistics([code], ["population"], year=2019)
    with pytest.raises(ValueError, match="2025 code.*2019"):
        deso_data.fetch_deso_control_table([code], 2019, "population")
    post.assert_not_called()


@pytest.mark.parametrize(
    ("code", "year"),
    [
        ("1480C*", 2019),
        ("1480C176?_DeSO2025", 2025),
        ("range(1480C1760,1480C1770)", 2019),
    ],
)
def test_deso_rejects_region_selection_expressions(monkeypatch, code, year):
    from unittest.mock import Mock

    post = Mock()
    monkeypatch.setattr(deso_data.requests, "post", post)

    with pytest.raises(ValueError, match="literal DeSO code"):
        download_deso_statistics([code], ["population"], year=year)
    with pytest.raises(ValueError, match="literal DeSO code"):
        deso_data.fetch_deso_control_table([code], year, "population")
    post.assert_not_called()


def test_historical_deso_defaults_to_matching_year_and_validates_before_wfs(
    monkeypatch,
):
    from unittest.mock import Mock

    gdf = gpd.GeoDataFrame(
        {"desokod": ["inside"]},
        geometry=[Polygon([(0, 0), (1, 0), (1, 1), (0, 1), (0, 0)])],
        crs="EPSG:3006",
    )
    boundaries = Mock(return_value=gdf)
    statistics = Mock(return_value=[])
    monkeypatch.setattr(deso_data, "download_deso_geodataframe", boundaries)
    monkeypatch.setattr(deso_data, "download_deso_statistics", statistics)
    bounds = Bounds(0, 0, 1, 1)
    for topic, year in (("employment", 2024), ("cars", None)):
        with pytest.raises(ValueError, match="2018 geometry"):
            deso_data.download_deso(
                bounds, year=2018, statistics=[topic], statistics_year=year
            )
    boundaries.assert_not_called()
    import dtcc_core.datasets as datasets

    result = datasets.deso(
        bounds=bounds.tuple, year=2018, statistics=["population", "employment"]
    )
    assert result.attributes["statistics_years"] == {
        "population": 2023,
        "employment": 2023,
    }
    assert result.attributes["statistics_year"] == 2023
    statistics.assert_called_once_with(
        codes=["inside"],
        statistics=["population", "employment"],
        year=2023,
        source="SCB",
    )


def test_deso_download_batches_categories_and_reuses_field_cache(monkeypatch, tmp_path):
    from types import SimpleNamespace

    posted = []

    def post(url, *, params, json, headers, timeout):
        selections = {
            item["variableCode"]: item["valueCodes"] for item in json["selection"]
        }
        posted.append(selections)
        dimension = "Alder" if "Alder" in selections else "Hushallstyp"
        assert selections["Region"] == ["second_DeSO2025", "first_DeSO2025"]
        cols = [
            {"code": "Tid", "type": "t"},
            {"code": dimension, "type": "d"},
            {"code": "Region", "type": "d"},
            {"code": "measure", "type": "c"},
        ]
        rows = [
            {"key": ["2025", category, region], "values": [str(100 * i + k)]}
            for i, region in enumerate(selections["Region"])
            for k, category in enumerate(selections[dimension])
        ]
        return SimpleNamespace(
            raise_for_status=lambda: None,
            json=lambda: {"columns": cols, "data": rows[::-1]},
        )

    monkeypatch.setattr(deso_data.requests, "post", post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)
    args = (["second", "first_DeSO2025", "second"], ["age", "household_types"])
    fields = {field.name: field for field in download_deso_statistics(*args, year=2025)}
    assert len(posted) == 2
    assert posted[0]["Alder"] == list(deso_data.DESO_AGE_BANDS)
    assert posted[1]["Hushallstyp"] == list(deso_data.DESO_HOUSEHOLD_TYPES)
    assert "0–4 år" in fields["age_0_4"].description
    assert fields["age_0_4"].values[:, 0].tolist() == [0, 100, 0]
    assert fields["age_80_plus"].values[:, 0].tolist() == [16, 116, 16]
    assert fields["household_types_OVRIGA"].values[:, 0].tolist() == [4, 104, 4]
    again = download_deso_statistics(*args, year=2025)
    assert len(posted) == 2
    assert again[-1].values.tolist() == fields["household_types_OVRIGA"].values.tolist()


def test_deso_control_archive_chunks_a_country_scale_request(monkeypatch):
    from types import SimpleNamespace

    requests = []

    def post(url, *, params, json, headers, timeout):
        requests.append({"method": "POST", "params": params, "json": json})
        selection = {
            item["variableCode"]: item["valueCodes"] for item in json["selection"]
        }
        assert (
            len(selection["Region"]) * len(selection["Alder"])
            <= deso_data.SCB_MAX_VALUES
        )
        rows = [{"key": [selection["Region"][0], "totalt"], "values": ["10"]}]
        return SimpleNamespace(
            raise_for_status=lambda: None, json=lambda: {"data": rows}
        )

    monkeypatch.setattr(deso_data.requests, "post", post)
    codes = [f"zone{i}" for i in range(6160)]
    archive = deso_data.fetch_deso_control_table(codes, 2025, "population")
    assert len(archive["batches"]) == 2
    assert [batch["http_request"] for batch in archive["batches"]] == requests
    assert "http_request" not in archive
    assert archive["response"]["data"] == [
        row for batch in archive["batches"] for row in batch["response"]["data"]
    ]
    assert archive["request"]["query"][0]["selection"]["values"] == [
        value
        for batch in archive["batches"]
        for value in batch["request"]["query"][0]["selection"]["values"]
    ]


def test_deso_control_archive_validates_topic_empty_regions_and_http_errors(
    monkeypatch,
):
    from unittest.mock import Mock

    post = Mock(side_effect=deso_data.requests.exceptions.Timeout("timed out"))
    monkeypatch.setattr(deso_data.requests, "post", post)
    with pytest.raises(ValueError, match="control topic"):
        deso_data.fetch_deso_control_table(["zone"], 2019, "employment")
    assert deso_data.fetch_deso_control_table([], 2019, "population")["response"] == {
        "data": []
    }
    post.assert_not_called()
    with pytest.raises(RuntimeError, match="population.*2019"):
        deso_data.fetch_deso_control_table(["zone"], 2019, "population")


def test_deso_does_not_cache_responses_without_data_rows(monkeypatch, tmp_path):
    from unittest.mock import Mock

    post = Mock()
    post.return_value.json.return_value = {"error": "No result"}
    monkeypatch.setattr(deso_data.requests, "post", post)
    monkeypatch.setattr(deso_data, "cache_dir", tmp_path)
    with pytest.raises(ValueError, match="SCB.*data rows"):
        download_deso_statistics(["zone"], ["population"], year=2019)
    assert not list(tmp_path.rglob("*.npy"))
