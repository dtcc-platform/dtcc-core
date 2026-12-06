import asyncio
import os
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import AsyncMock, MagicMock

import pytest

from dtcc_core.io import HttpTransportError, RedirectPolicy, Request
from dtcc_core.io._http._policy import redirect
from dtcc_core.io.data import geopkg, lidar


@pytest.fixture(params=[(geopkg, "tile.gpkg"), (lidar, "tile.laz")])
def downloader(request, monkeypatch):
    module, filename = request.param
    payload = b"complete tile content"
    response = MagicMock()
    response.status = 200
    response.__aenter__.return_value = response
    response.read = AsyncMock(return_value=payload)

    async def chunks(_size):
        yield payload[:5]
        await asyncio.sleep(0)
        yield payload[5:]

    response.iter_bytes.side_effect = chunks
    session = MagicMock()
    session.__aenter__.return_value = session
    session.stream.return_value = response
    monkeypatch.setattr(module, "AsyncHttpClient", lambda **kwargs: session)
    if module is lidar:
        monkeypatch.setattr(lidar, "_DOWNLOAD_MAX_ATTEMPTS", 1)
    return module, filename, payload, session


def test_concurrent_downloads_publish_complete_tiles(
    downloader, monkeypatch, tmp_path: Path
) -> None:
    module, filename, payload, session = downloader
    replace = os.replace
    barrier = threading.Barrier(2)
    temporary_paths = []

    def replace_together(src, dst):
        assert Path(src).read_bytes() == payload
        temporary_paths.append(Path(src))
        barrier.wait(timeout=5)
        replace(src, dst)

    monkeypatch.setattr(module.os, "replace", replace_together)

    def download():
        module.run_download_files("http://example.test", [filename], tmp_path)

    with ThreadPoolExecutor(max_workers=2) as executor:
        futures = [executor.submit(download) for _ in range(2)]
        for future in futures:
            future.result(timeout=10)

    assert len(set(temporary_paths)) == 2
    assert all(path.parent == tmp_path for path in temporary_paths)
    assert (tmp_path / filename).read_bytes() == payload
    assert not list(tmp_path.glob("*.part"))
    assert session.stream.call_count == 2
    download()
    assert session.stream.call_count == 2


def test_download_that_loses_publication_race_keeps_published_tile(
    downloader, monkeypatch, tmp_path: Path
) -> None:
    module, filename, payload, _session = downloader

    # Windows refuses a replace while a concurrent download publishes the tile.
    def lose_race(src, dst):
        Path(dst).write_bytes(payload)
        raise PermissionError("Access is denied")

    monkeypatch.setattr(module.os, "replace", lose_race)
    module.run_download_files("http://example.test", [filename], tmp_path)

    assert (tmp_path / filename).read_bytes() == payload
    assert not list(tmp_path.glob("*.part"))


@pytest.mark.parametrize("error", [OSError, PermissionError])
def test_failed_download_removes_only_its_own_temporary_file(
    downloader, monkeypatch, tmp_path: Path, error
) -> None:
    module, filename, payload, _session = downloader
    other_download = tmp_path / f"{filename}.part"
    other_download.write_bytes(b"another download")

    def fail_replace(src, dst):
        assert Path(src).read_bytes() == payload
        raise error("publication failed")

    monkeypatch.setattr(module.os, "replace", fail_replace)
    expected_error = geopkg.FootprintDownloadError if module is geopkg else OSError
    with pytest.raises(expected_error, match="publication failed"):
        module.run_download_files("http://example.test", [filename], tmp_path)

    assert not (tmp_path / filename).exists()
    assert other_download.read_bytes() == b"another download"
    assert list(tmp_path.glob("*.part")) == [other_download]


@pytest.mark.parametrize("downloader", [(lidar, "tile.laz")], indirect=True)
def test_lidar_retry_cleans_up_partial_download(
    downloader, monkeypatch, tmp_path: Path
) -> None:
    module, filename, payload, session = downloader
    attempts = 0

    async def chunks(_size):
        nonlocal attempts
        attempts += 1
        yield payload[:5]
        if attempts == 1:
            raise module.HttpTransportError(
                module.Request("GET", "http://example.test"), "connection"
            )
        yield payload[5:]

    async def backoff(_delay):
        assert not list(tmp_path.glob("*.part"))
        assert not (tmp_path / filename).exists()

    session.stream.return_value.iter_bytes.side_effect = chunks
    monkeypatch.setattr(module, "_DOWNLOAD_MAX_ATTEMPTS", 2)
    monkeypatch.setattr(module.asyncio, "sleep", backoff)
    module.run_download_files("http://example.test", [filename], tmp_path)

    assert attempts == 2
    assert (tmp_path / filename).read_bytes() == payload
    assert not list(tmp_path.glob("*.part"))


def test_tile_download_follows_redirect_to_any_https_origin(
    downloader, monkeypatch, tmp_path: Path
) -> None:
    module, filename, _payload, session = downloader
    client_options = {}

    def client(**options):
        client_options.update(options)
        return session

    monkeypatch.setattr(module, "AsyncHttpClient", client)
    module.run_download_files("https://api.example.test", [filename], tmp_path)

    (request,), _ = session.stream.call_args
    location = "https://downloads.example.net/tiles/tile?X-Amz-Signature=sig"
    policy = client_options.get("redirects") or RedirectPolicy()
    followed = redirect(request, location, policy, hops=0)

    assert followed.url == location


@pytest.mark.parametrize("downloader", [(lidar, "tile.laz")], indirect=True)
def test_lidar_does_not_retry_refused_redirect(
    downloader, monkeypatch, tmp_path: Path
) -> None:
    module, filename, _payload, session = downloader
    session.stream.side_effect = HttpTransportError(
        Request("GET", "https://api.example.test/get/lidar/tile.laz"),
        "redirect_policy",
        status=307,
    )
    monkeypatch.setattr(module, "_DOWNLOAD_MAX_ATTEMPTS", 4)
    monkeypatch.setattr(module.asyncio, "sleep", AsyncMock())

    with pytest.raises(HttpTransportError, match="redirect_policy"):
        module.run_download_files("https://api.example.test", [filename], tmp_path)

    assert session.stream.call_count == 1
