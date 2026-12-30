"""Meshes read from URLs through the optional fsspec (roadmap 7.1.2):
``read``, ``read_metadata``, sequences and dataset manifests, over fsspec's
in-memory filesystem, ``file://`` and a local HTTP server -- no network."""

import contextlib
import functools
import gzip
import hashlib
import http.server
import os
import threading

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _remote

from . import helpers

fsspec = pytest.importorskip("fsspec")


def _vtu_bytes(tmp_path, mesh=None, name="cube.vtu"):
    path = tmp_path / name
    mp.write(str(path), mesh if mesh is not None else helpers.tet_mesh)
    return path.read_bytes()


@pytest.fixture
def memfs():
    fs = fsspec.filesystem("memory")
    yield fs
    for path in fs.find("/"):
        fs.rm(path)


def _same(a, b):
    np.testing.assert_allclose(a.points, b.points, atol=1e-12)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)


def test_is_url():
    assert _remote.is_url("https://example.org/cube.vtu")
    assert _remote.is_url("s3://bucket/run/step.vtu")
    assert _remote.is_url("simplecache::https://example.org/cube.vtu")
    assert _remote.is_url("file:///tmp/cube.vtu")
    assert not _remote.is_url("cube.vtu")
    assert not _remote.is_url("C:\\data\\cube.vtu")
    assert not _remote.is_url("C://data/cube.vtu")
    assert not _remote.is_url(os.path.join("a", "b.vtu"))
    assert _remote.url_name("https://h/x/cube.vtu?sig=abc#frag") == "cube.vtu"
    assert _remote.url_name("https://h/a%20b.vtu") == "a b.vtu"
    assert _remote.url_name("https://h/") == "download"


def test_read_from_memory_and_file_urls(tmp_path, memfs):
    data = _vtu_bytes(tmp_path)
    memfs.pipe("/run/cube.vtu", data)
    local = mp.read(str(tmp_path / "cube.vtu"))
    _same(mp.read("memory://run/cube.vtu"), local)
    _same(mp.read((tmp_path / "cube.vtu").as_uri()), local)


def test_compressed_url(tmp_path, memfs):
    memfs.pipe("/run/cube.vtu.gz", gzip.compress(_vtu_bytes(tmp_path)))
    _same(mp.read("memory://run/cube.vtu.gz"), mp.read(str(tmp_path / "cube.vtu")))


def test_read_metadata_from_url(tmp_path, memfs):
    memfs.pipe("/run/cube.vtu", _vtu_bytes(tmp_path))
    meta = mp.read_metadata("memory://run/cube.vtu")
    assert meta["num_points"] == len(helpers.tet_mesh.points)
    assert meta["format"] == "vtu"


def test_missing_url_and_multi_file_format(memfs):
    with pytest.raises(mp.ReadError, match="not found"):
        mp.read("memory://nothing/here.vtu")
    memfs.pipe("/run/case.pvtu", b"<VTKFile/>")
    with pytest.raises(mp.ReadError, match="pvtu.*several files"):
        mp.read("memory://run/case.pvtu")
    with pytest.raises(mp.ReadError, match="tetgen.*several files"):
        mp.read("memory://run/case.pvtu", file_format="tetgen")


def test_unknown_protocol_names_the_package():
    with pytest.raises(mp.ReadError, match="cannot read|not found|protocol"):
        mp.read("nosuchprotocol://bucket/cube.vtu")


def test_sequence_over_a_url_pattern(tmp_path, memfs):
    for k in (2, 10, 1):
        mesh = mp.Mesh(helpers.tet_mesh.points + k, helpers.tet_mesh.cells)
        memfs.pipe(f"/series/step_{k}.vtu", _vtu_bytes(tmp_path, mesh, f"s{k}.vtu"))
    entries = mp.sequence_entries("memory://series/step_*.vtu")
    assert [os.path.basename(e["path"]) for e in entries] == [
        "step_1.vtu",
        "step_2.vtu",
        "step_10.vtu",
    ]
    assert [e["time"] for e in entries] == [1.0, 2.0, 10.0]
    steps = list(mp.read_sequence("memory://series/step_*.vtu"))
    assert [t for t, _ in steps] == [1.0, 2.0, 10.0]
    np.testing.assert_allclose(steps[2][1].points, helpers.tet_mesh.points + 10)
    with pytest.raises(mp.ReadError, match="matched no files"):
        mp.sequence_entries("memory://series/none_*.vtu")
    with pytest.raises(mp.ReadError, match="not found"):
        mp.sequence_entries(["memory://series/step_1.vtu", "memory://series/gone.vtu"])


def test_dataset_manifest_keeps_url_sources(tmp_path):
    from meshioplusplus._dataset import _resolve_source_path

    url = "s3://bucket/cases/run_*.vtu"
    assert _resolve_source_path(url, str(tmp_path)) == url
    assert _resolve_source_path("cases/a.vtu", "/base").endswith(
        os.path.join("base", "cases", "a.vtu")
    )


@contextlib.contextmanager
def _http_server(directory):
    handler = functools.partial(
        http.server.SimpleHTTPRequestHandler, directory=str(directory)
    )
    handler.log_message = lambda *a, **k: None
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_address[1]}"
    finally:
        server.shutdown()
        server.server_close()


def test_read_over_http(tmp_path):
    pytest.importorskip("aiohttp")
    _vtu_bytes(tmp_path)
    with _http_server(tmp_path) as base:
        _same(mp.read(f"{base}/cube.vtu"), mp.read(str(tmp_path / "cube.vtu")))
        with pytest.raises(mp.ReadError, match="not found"):
            mp.read(f"{base}/missing.vtu")


# ---- read(url, cache=..., sha256=...) (roadmap 12.5) ---- #


class _Etags(http.server.BaseHTTPRequestHandler):
    """Serves ``server.files`` with ETags; logs each request's answer."""

    def do_GET(self):
        body = self.server.files.get(self.path.split("?")[0])
        etag = None if body is None else f'"{hashlib.md5(body).hexdigest()}"'
        if body is None:
            code = 404
        elif self.server.etags and self.headers.get("If-None-Match") == etag:
            code = 304
        else:
            code = 200
        self.server.log.append(code)
        self.send_response(code)
        if code == 200:
            self.send_header("Content-Length", str(len(body)))
        if self.server.etags and etag:
            self.send_header("ETag", etag)
        self.end_headers()
        if code == 200:
            self.wfile.write(body[: len(body) // 2] if self.server.cut else body)

    def log_message(self, *args):
        pass


@pytest.fixture
def web():
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Etags)
    server.files, server.log, server.etags, server.cut = {}, [], True, False
    server.url = f"http://127.0.0.1:{server.server_address[1]}"
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield server
    server.shutdown()
    server.server_close()


def _moved(by):
    return mp.Mesh(helpers.tet_mesh.points + by, helpers.tet_mesh.cells)


def _files(cache):
    return sorted(
        str(p.relative_to(cache)).replace(os.sep, "/")
        for p in cache.rglob("*")
        if p.is_file()
    )


def test_cache_transfers_an_unchanged_file_once(tmp_path, web):
    cache = tmp_path / "cache"
    data = web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    url = f"{web.url}/cube.vtu"
    first = mp.read(url, cache=cache)
    _same(mp.read(url, cache=cache), first)
    assert mp.read_metadata(url, cache=cache)["num_points"] == len(first.points)
    assert web.log == [200, 304, 304]
    digest = hashlib.sha256(data).hexdigest()
    key = hashlib.sha256(url.encode()).hexdigest()
    assert _files(cache) == sorted([f"{digest}/cube.vtu", f"urls/{key}.json"])


def test_cache_fetches_a_changed_file_again(tmp_path, web):
    cache = tmp_path / "cache"
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    mp.read(f"{web.url}/cube.vtu", cache=cache)
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path, _moved(5.0))
    _same(mp.read(f"{web.url}/cube.vtu", cache=cache), _moved(5.0))
    assert web.log == [200, 200]


def test_cache_replaces_a_damaged_copy(tmp_path, web):
    cache = tmp_path / "cache"
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    mp.read(f"{web.url}/cube.vtu", cache=cache)
    (copy,) = cache.rglob("cube.vtu")
    copy.write_bytes(_vtu_bytes(tmp_path, _moved(5.0)))
    _same(mp.read(f"{web.url}/cube.vtu", cache=cache), helpers.tet_mesh)
    assert web.log == [200, 200]  # no If-None-Match for bytes that are gone


def test_cache_without_validators_downloads_again(tmp_path, web):
    web.etags = False
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    for _ in range(2):
        mp.read(f"{web.url}/cube.vtu", cache=tmp_path / "cache")
    assert web.log == [200, 200]


def test_cache_keeps_nothing_of_a_failed_download(tmp_path, web):
    cache = tmp_path / "cache"
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    web.cut = True
    with pytest.raises(mp.ReadError, match="cube.vtu"):
        mp.read(f"{web.url}/cube.vtu", cache=cache)
    with pytest.raises(mp.ReadError, match="not found"):
        mp.read(f"{web.url}/gone.vtu", cache=cache)
    assert _files(cache) == []


def test_sha256_pins_the_bytes(tmp_path, web):
    cache = tmp_path / "cache"
    data = web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    url, digest = f"{web.url}/cube.vtu", hashlib.sha256(data).hexdigest()
    _same(mp.read(url, sha256=digest.upper()), helpers.tet_mesh)
    web.log.clear()
    mp.read(url, cache=cache, sha256=digest)
    mp.read(url, cache=cache, sha256={url: digest, "other": "0" * 64})
    assert web.log == [200]  # the pinned copy needed no request
    web.files["/cube.vtu"] = _vtu_bytes(tmp_path, _moved(5.0))
    mp.read(url, cache=cache, sha256=digest)
    for where in (cache / "other", None):
        with pytest.raises(mp.ReadError, match="it changed"):
            mp.read(url, cache=where, sha256=digest)
    local = tmp_path / "cube.vtu"
    local.write_bytes(data)
    _same(mp.read(local, sha256=digest), helpers.tet_mesh)
    with pytest.raises(mp.ReadError, match="SHA-256"):
        mp.read(local, sha256="0" * 64)
    with pytest.raises(ValueError, match="hexadecimal"):
        mp.read(local, sha256="abc")


def test_cache_over_another_protocol(tmp_path, memfs):
    cache = tmp_path / "cache"
    memfs.pipe("/run/cube.vtu", _vtu_bytes(tmp_path))
    first = mp.read("memory://run/cube.vtu", cache=cache)
    _same(first, helpers.tet_mesh)
    _same(mp.read("memory://run/cube.vtu", cache=cache), first)
    memfs.pipe("/run/cube.vtu", _vtu_bytes(tmp_path, _moved(5.0)))
    _same(mp.read("memory://run/cube.vtu", cache=cache), _moved(5.0))


def test_the_digest_is_recorded_without_the_urls_secrets(tmp_path, web):
    from meshioplusplus import _provenance

    data = web.files["/cube.vtu"] = _vtu_bytes(tmp_path)
    out = tmp_path / "out.vtu"
    with _provenance.scope(_provenance.Mode.BEST_EFFORT):
        mesh = mp.read(f"{web.url}/cube.vtu?token=hush", cache=tmp_path / "cache")
        mp.write(str(out), mesh)
    text = out.read_text()
    assert hashlib.sha256(data).hexdigest() in text
    assert f"{web.url}/cube.vtu has" in text and "hush" not in text
    for sidecar in (tmp_path / "cache" / "urls").iterdir():
        assert "hush" not in sidecar.read_text()


def test_dataset_checks_its_urls(tmp_path, web):
    cache = tmp_path / "cache"
    web.files["/a.vtu"] = _vtu_bytes(tmp_path)
    url = f"{web.url}/a.vtu"
    manifest = mp.DatasetManifest.load(
        {"Version": 1, "Entries": [{"Id": "a", "Source": {"Path": url}}]}
    )
    entry = manifest.compute_stats("a", cache=cache)
    (record,) = entry.stats
    assert record["Path"] == url and record["MTimeNs"] == 0
    assert record["Sha256"] == hashlib.sha256(web.files["/a.vtu"]).hexdigest()
    ((_, mesh),) = list(entry.time_series(cache=cache))
    _same(mesh, helpers.tet_mesh)
    web.files["/a.vtu"] = _vtu_bytes(tmp_path, _moved(5.0))
    with pytest.raises(mp.ReadError, match="it changed"):
        list(entry.time_series())
