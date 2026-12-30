"""Credentials passed to a dataset never reach its context, manifests or uploads."""

import importlib
import io
import json
import pickle
import traceback
import zipfile
from typing import get_args

import numpy as np
import pytest
from pydantic import BaseModel, DirectoryPath, SecretStr, ValidationError

import dtcc_core.datasets as datasets
from dtcc_core.datasets import attach_dataset_context, qa
from dtcc_core.datasets.dataset import (
    DatasetBaseArgs,
    DatasetUpstreamError,
    _CredentialArgs,
)
from dtcc_core.datasets.presentation import format_dataset_context
from dtcc_core.datasets.publish import DatasetUploadClient
from dtcc_core.datasets.transport.base import TransportProviderResult, VehicleRecord
from dtcc_core.model import PointCloud

TL, VT, UP = "SECRET-TRAFIKLAB-KEY", "SECRET-VT-KEY", "SECRET-UPLOAD-TOKEN"
BOUNDS = (11.9, 57.6, 12.1, 57.8)
KW = dict(
    bounds=BOUNDS,
    crs="EPSG:4326",
    provider="trafiklab",
    operators=("sl",),
    api_key=TL,
    vasttrafik_authentication_key=VT,
)
CREDENTIAL_WORDS = (
    "key",
    "token",
    "secret",
    "passw",
    "pwd",
    "auth",
    "credential",
    "bearer",
    "signature",
)

TV = importlib.import_module("dtcc_core.datasets.transit_vehicles")


def assert_clean(blob, *secrets):
    if isinstance(blob, (bytes, bytearray)):
        blob = bytes(blob).decode("utf-8", errors="replace")
    for secret in secrets or (TL, VT):
        assert secret not in blob


def tree_text(path):
    paths = (
        [path] if path.is_file() else sorted(p for p in path.rglob("*") if p.is_file())
    )
    text = ""
    for p in paths:
        text += p.name + p.read_bytes().decode("utf-8", errors="replace")
        if zipfile.is_zipfile(p):
            with zipfile.ZipFile(p) as archive:
                text += "".join(
                    n + archive.read(n).decode("utf-8", "replace")
                    for n in archive.namelist()
                )
    return text


class _Response:
    status_code = 201

    def __init__(self, payload):
        self._payload = payload
        self.text = json.dumps(payload)

    def json(self):
        return self._payload


class _Session:
    """Records the multipart upload the real DatasetUploadClient sends."""

    def __init__(self):
        self.sent = []

    def post(self, url, data=None, files=None, headers=None, timeout=None):
        items = files.items() if isinstance(files, dict) else files
        body = b"".join(handle.read() for _, (_, handle, _) in items)
        self.sent.append({"url": url, "data": data, "body": body, "headers": headers})
        return _Response(
            {
                "dataset_key": data["dataset_key"],
                "version_id": "v",
                "version_number": 1,
                "status": "ok",
                "owner": "o",
                "manifest_sha256": "0",
                "file_set_sha256": "0",
                "files": [],
            }
        )


@pytest.fixture
def uploader():
    session = _Session()
    return DatasetUploadClient("https://upload.invalid", UP, session=session), session


def assert_upload_clean(session):
    assert session.sent
    for sent in session.sent:
        assert_clean(sent["body"] + json.dumps([sent["url"], sent["data"]]).encode())
        assert_clean(sent["body"], UP)
        assert sent["headers"]["Authorization"] == f"Bearer {UP}"


@pytest.fixture
def fake_providers(monkeypatch):
    """Replace both providers; returns the (provider, key) of each call."""
    calls = []

    def trafiklab(**kwargs):
        calls.append(("trafiklab", kwargs["api_key"]))
        return TransportProviderResult(
            records=[VehicleRecord("v1", 12.0, 57.7, "trafiklab", mode="bus")],
            metadata={
                "provider": "trafiklab",
                "feed": kwargs["feed"],
                "operators": ["sl"],
            },
        )

    def vasttrafik(**kwargs):
        calls.append(("vasttrafik", kwargs["authentication_key"]))
        return TransportProviderResult(metadata={"provider": "vasttrafik"})

    monkeypatch.setattr(TV, "fetch_trafiklab_gtfs_vehicles", trafiklab)
    monkeypatch.setattr(TV, "fetch_vasttrafik_vehicles", vasttrafik)
    return calls


@pytest.fixture
def vehicles(fake_providers):
    return datasets.transit_vehicles(**KW)


@pytest.mark.parametrize("provider, key", [("trafiklab", TL), ("vasttrafik", VT)])
def test_provider_receives_the_real_key(fake_providers, provider, key):
    datasets.transit_vehicles(**{**KW, "provider": provider})
    assert fake_providers == [(provider, key)]


def test_context_and_in_memory_views(vehicles):
    context = vehicles.dataset_context
    assert "api_key" not in context.request.parameters
    assert "vasttrafik_authentication_key" not in context.request.parameters
    assert_clean(context.model_dump_json())
    assert_clean(pickle.dumps(context))
    assert_clean(vehicles.manifest().model_dump_json())
    args = datasets.transit_vehicles.validate(dict(KW))
    assert_clean(repr(args) + str(args))
    assert_clean(repr(vehicles) + str(vehicles) + vehicles.info(print=False))
    assert_clean(json.dumps(vehicles.attributes, default=str))
    assert_clean(format_dataset_context(context, vehicles))


def test_v1_export_and_publish(fake_providers, tmp_path, uploader):
    client, session = uploader
    result = datasets.transit_vehicles.export(tmp_path / "v.pb", format="pb", **KW)
    assert_clean(tree_text(tmp_path))
    assert_clean(repr(result))
    result.publish(dataset_key="k", uploader=client)
    datasets.transit_vehicles.publish(
        dataset_key="k", format="pb", uploader=client, **KW
    )
    assert len(session.sent) == 2
    assert_upload_clean(session)


def test_v2_export_and_publish(vehicles, tmp_path, uploader):
    # VehicleCollection has no v2 serializer; a v2 model with the same context
    # exercises the same manifest builder.
    client, session = uploader
    cloud = attach_dataset_context(
        PointCloud(points=np.array([[12.0, 57.7, 0.0]])),
        vehicles.dataset_context.model_copy(deep=True),
    )
    cloud.export(tmp_path / "v2", canonical=False)
    assert_clean(tree_text(tmp_path / "v2"))
    cloud.publish(dataset_key="k", uploader=client)
    assert_upload_clean(session)


def test_v3_canonical_export_and_publish(vehicles, tmp_path, uploader):
    client, session = uploader
    package = vehicles.export(tmp_path / "v3", canonical=True)
    vehicles.export(tmp_path / "pkg.dtccpkg", canonical=True)
    assert_clean(tree_text(tmp_path))
    package.publish(dataset_key="k", uploader=client)
    vehicles.publish(dataset_key="k", uploader=client, canonical=True)
    assert len(session.sent) == 2
    assert_upload_clean(session)


def test_describe_and_qa_hold_no_credentials(fake_providers):
    dataset = datasets.transit_vehicles
    assert_clean(
        json.dumps(dataset.describe(), default=str) + dataset.info(print=False)
    )
    report = qa.audit_dataset(dataset)
    assert_clean(
        "".join(qa.format_report(report, f) for f in ("json", "markdown", "text"))
    )


def test_logs_and_progress(fake_providers, caplog, capsys, monkeypatch):
    monkeypatch.setenv("DTCC_PROGRESS_MODE", "json")
    caplog.set_level("DEBUG")
    datasets.transit_vehicles(**KW)
    out = capsys.readouterr()
    assert "##PROGRESS##" in out.out + out.err
    assert_clean(caplog.text + out.out + out.err)


@pytest.mark.parametrize(
    "kwargs, field, error_type",
    [
        (
            {"bounds": BOUNDS, "trafiklab_api_key": TL},
            "trafiklab_api_key",
            "extra_forbidden",
        ),
        ({"bounds": BOUNDS, "api_key": [TL]}, "api_key", "string_type"),
        (
            {"bounds": BOUNDS, "vasttrafik_authentication_key": [VT]},
            "vasttrafik_authentication_key",
            "string_type",
        ),
        (
            {"api_key": TL, "vasttrafik_authentication_key": VT},
            "bounds",
            "missing",
        ),
    ],
    ids=["misspelled", "api_key_type", "vasttrafik_type", "missing_bounds"],
)
def test_validation_errors_do_not_echo_credentials(
    fake_providers, kwargs, field, error_type
):
    with pytest.raises(ValidationError) as caught:
        datasets.transit_vehicles(**kwargs)
    exc = caught.value
    assert_clean(str(exc))
    assert_clean(repr(exc.errors()))
    assert_clean(exc.json())
    assert_clean("".join(traceback.format_exception(exc)))
    assert exc.__context__ is None
    assert [(e["loc"], e["type"]) for e in exc.errors()] == [((field,), error_type)]


def test_custom_validation_errors_do_not_echo_credentials(tmp_path):
    class Args(_CredentialArgs, DatasetBaseArgs):
        folder: DirectoryPath

    with pytest.raises(ValidationError) as caught:
        Args(bounds=BOUNDS, folder=tmp_path / "missing", api_key=TL)
    exc = caught.value
    assert_clean(str(exc) + repr(exc.errors()) + exc.json())
    assert exc.__context__ is None
    assert [(e["loc"], e["type"]) for e in exc.errors()] == [
        (("folder",), "path_not_directory"),
        (("api_key",), "extra_forbidden"),
    ]


def test_environment_credentials_stay_out_of_the_request(
    fake_providers, monkeypatch, tmp_path
):
    monkeypatch.setenv("TRAFIKLAB_API_KEY", "SECRET-ENV-TRAFIKLAB")
    result = datasets.transit_vehicles(
        bounds=BOUNDS, crs="EPSG:4326", provider="trafiklab", operators=("sl",)
    )
    result.export(tmp_path / "env", canonical=True)
    assert_clean(
        result.dataset_context.model_dump_json() + tree_text(tmp_path),
        "SECRET-ENV-TRAFIKLAB",
    )


@pytest.mark.parametrize("strict_live", [False, True])
@pytest.mark.parametrize(
    "provider, failure_class", [("trafiklab", "connection"), ("vasttrafik", "request")]
)
def test_upstream_failures_and_caches(
    provider, failure_class, strict_live, monkeypatch, tmp_path
):
    """Real provider code against failing transport; caches land in tmp_path."""
    import requests

    gtfs = importlib.import_module("dtcc_core.datasets.transport.trafiklab_gtfs")
    monkeypatch.setattr(gtfs, "user_cache_dir", lambda *a, **k: str(tmp_path / "cache"))

    def get(url, params=None, headers=None, timeout=None):
        prepared = requests.Request(
            "GET", url, params=params, headers=headers
        ).prepare()
        if url.endswith(".zip"):  # static GTFS succeeds and is cached
            buffer = io.BytesIO()
            with zipfile.ZipFile(buffer, "w") as archive:
                archive.writestr("routes.txt", "route_id,route_type\nr1,3\n")
            response = requests.Response()
            response.status_code, response._content = 200, buffer.getvalue()
            return response
        raise requests.ConnectionError(
            f"Max retries exceeded with url: {prepared.path_url}"
        )

    def post(url, data=None, headers=None, timeout=None):
        raise requests.exceptions.InvalidHeader(
            f"Invalid header value: {headers['Authorization']!r}"
        )

    monkeypatch.setattr(requests, "get", get)
    monkeypatch.setattr(requests, "post", post)
    kw = dict(
        KW, provider=provider, include_static_metadata=True, strict_live=strict_live
    )
    if strict_live:
        with pytest.raises(DatasetUpstreamError) as exc:
            datasets.transit_vehicles(**kw)
        assert exc.value.failure_class == failure_class
        assert_clean(str(exc.value) + "".join(traceback.format_exception(exc.value)))
        # Suppressed context still holds the raw request (URL or headers).
        chained, error = [], exc.value
        while (error := error.__context__ or error.__cause__) is not None:
            request = getattr(error, "request", None)
            chained.append(repr(error) + repr(request and vars(request)))
        assert_clean("".join(chained))
    else:
        result = datasets.transit_vehicles(**kw)
        errors = result.attributes["upstream_errors"]
        assert [error["failure_class"] for error in errors] == [failure_class]
        assert_clean(json.dumps(result.attributes, default=str))
    assert_clean(tree_text(tmp_path))


def _is_secret_field(field):
    types = set(get_args(field.annotation) or (field.annotation,))
    return types - {type(None)} == {SecretStr}


def test_every_credential_argument_is_secret_and_excluded():
    """Guard: a credential argument is SecretStr, excluded and on _CredentialArgs."""
    checked = []
    for model in {d.ArgsModel for d in datasets.list().values()}:
        assert issubclass(model, BaseModel)
        for name, field in model.model_fields.items():
            named = name not in _NOT_CREDENTIALS and any(
                word in name.lower() for word in CREDENTIAL_WORDS
            )
            if named or "SecretStr" in repr(field.annotation):
                checked.append(name)
                assert _is_secret_field(field), (
                    f"{model.__name__}.{name} is not SecretStr"
                )
                assert field.exclude, f"{model.__name__}.{name} lacks exclude=True"
                assert issubclass(model, _CredentialArgs), (
                    f"{model.__name__} has {name} but does not inherit _CredentialArgs"
                )
    assert {"api_key", "vasttrafik_authentication_key"} <= set(checked)


# Argument names that contain a credential word but carry no credential.
_NOT_CREDENTIALS: set[str] = set()
