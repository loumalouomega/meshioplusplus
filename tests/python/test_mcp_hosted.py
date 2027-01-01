"""The hosted MCP server (``meshioplusplus-mcp --http --hosted``): its workspaces,
what confines them and what a caller cannot do with them."""

import base64
import io
import json
import os
import sys
import threading
import zipfile

import numpy as np
import pytest

import meshioplusplus

pytest.importorskip("mcp")
pytest.importorskip("starlette")
pytest.importorskip("httpx")

from starlette.testclient import TestClient  # noqa: E402

from meshioplusplus.mcp import _hosted, _http, _server  # noqa: E402
from meshioplusplus.mcp._worker import _MIN_ABI, landlock_abi  # noqa: E402

confined = pytest.mark.skipif(
    landlock_abi() < _MIN_ABI, reason="this kernel has no Landlock"
)


@pytest.fixture
def host(tmp_path):
    made = []

    def make(**limits):
        made.append(
            _hosted.Host(
                _hosted.Limits(**limits), public_url="http://x.test/", base=tmp_path
            )
        )
        return made[-1]

    yield make
    for h in made:
        h.close()


class Session:
    """MCP over HTTP as a client without a session speaks it."""

    def __init__(self, client, token="secret"):
        self.client = client
        self.headers = {
            "Authorization": f"Bearer {token}",
            "Accept": "application/json, text/event-stream",
            "MCP-Protocol-Version": "2025-06-18",
        }

    def rpc(self, method, params):
        body = {"jsonrpc": "2.0", "id": 1, "method": method, "params": params}
        response = self.client.post("/mcp", json=body, headers=self.headers)
        assert response.status_code == 200, response.text
        return response.json()["result"]

    def __call__(self, name, **arguments):
        result = self.rpc("tools/call", {"name": name, "arguments": arguments})
        return json.loads(result["content"][-1]["text"])


@pytest.fixture
def serve(host):
    clients = []

    def start(**limits):
        app = _http.build_hosted_app(host(**limits), token="secret")
        client = TestClient(app, base_url="http://mesh.example.org")
        client.__enter__()
        clients.append(client)
        return Session(client)

    yield start
    for client in clients:
        client.__exit__(None, None, None)


def _tet():
    return meshioplusplus.Mesh(
        np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        [("tetra", [[0, 1, 2, 3]])],
    )


def _bytes(tmp_path, name, mesh):
    meshioplusplus.write(tmp_path / name, mesh)
    return (tmp_path / name).read_bytes()


# -- what needs no confinement -------------------------------------------------


def test_every_tool_is_served_or_has_a_reason():
    assert _hosted.registry_gaps() == []
    assert not _hosted.TOOLS & set(_hosted.NOT_HOSTED)


def test_limits():
    limits = _hosted.Limits.parse(["seconds=5", "disk_mb=10"])
    assert (limits.seconds, limits.disk_mb, limits.minutes) == (5, 10, 60)
    for bad in ("seconds", "seconds=0", "seconds=x", "hours=2"):
        with pytest.raises(ValueError, match="--limit"):
            _hosted.Limits.parse([bad])


@pytest.mark.parametrize(
    "path", ["", ".", "..", "/etc/passwd", "a/../../b", "a/..", "a\0b"]
)
def test_paths_stay_inside(tmp_path, path):
    with pytest.raises(_hosted.HostedError, match="inside the workspace"):
        _hosted._open_inside(str(tmp_path), path)


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="/proc")
def test_links_are_not_followed(tmp_path):
    root = os.path.realpath(tmp_path)
    os.symlink("/etc/passwd", tmp_path / "file")
    os.symlink("/etc", tmp_path / "folder")
    for path in ("file", "folder/passwd"):
        with pytest.raises(_hosted.HostedError):
            _hosted._open_inside(root, path)
    with pytest.raises(_hosted.HostedError):
        _hosted._open_inside(root, "folder/new", os.O_WRONLY | os.O_CREAT)


@pytest.mark.parametrize(
    "url",
    [
        "http://good.test/a",
        "https://bad.test/a",
        "https://good.test:8443/a",
        "https://me@good.test/a",
        "https://good.test.bad.test/a",
        "file:///etc/passwd",
    ],
)
def test_only_the_allowed_hosts_are_fetched(url):
    with pytest.raises(_hosted.HostedError):
        list(_hosted.fetch(url, {"good.test"}, 5))


@pytest.mark.parametrize(
    "address", ["127.0.0.1", "10.0.0.1", "169.254.169.254", "::1", "fd00::1"]
)
def test_an_allowed_name_with_a_private_address_is_refused(monkeypatch, address):
    monkeypatch.setattr(
        _hosted.socket, "getaddrinfo", lambda *a, **k: [(0, 0, 0, "", (address, 443))]
    )
    with pytest.raises(_hosted.HostedError, match="public internet"):
        list(_hosted.fetch("https://good.test/a", {"good.test"}, 5))


class _Answer:
    def __init__(self, status, body=b"", location=None):
        self.status, self.body = status, io.BytesIO(body)
        self.headers = {"Location": location} if location else {}
        self.read = self.body.read


def _answers(monkeypatch, answers):
    asked = []

    class Connection:
        def __init__(self, host, **_):
            self.host = host

        def request(self, _method, path, headers):
            asked.append((self.host, path))

        def getresponse(self):
            return answers[asked[-1]]

        def close(self):
            pass

    monkeypatch.setattr(_hosted, "_PinnedConnection", Connection)
    monkeypatch.setattr(_hosted, "_public_address", lambda _: "203.0.113.1")
    return asked


def test_a_redirect_is_checked_as_the_address_was(monkeypatch):
    asked = _answers(
        monkeypatch,
        {
            ("a.test", "/x"): _Answer(302, location="https://b.test/y?k=1"),
            ("b.test", "/y?k=1"): _Answer(200, b"mesh"),
            ("a.test", "/out"): _Answer(302, location="https://c.test/"),
            ("a.test", "/loop"): _Answer(302, location="/loop"),
        },
    )
    hosts = {"a.test", "b.test"}
    assert b"".join(_hosted.fetch("https://a.test/x", hosts, 5)) == b"mesh"
    assert asked == [("a.test", "/x"), ("b.test", "/y?k=1")]
    with pytest.raises(_hosted.HostedError, match="c.test"):
        list(_hosted.fetch("https://a.test/out", hosts, 5))
    with pytest.raises(_hosted.HostedError, match="redirects"):
        list(_hosted.fetch("https://a.test/loop", hosts, 5))


def test_clients_are_addresses_or_networks():
    assert _http.client_key("192.0.2.7") == "192.0.2.7"
    assert _http.client_key("2001:db8::1") == _http.client_key("2001:db8::2:1")
    assert _http.client_key("2001:db8::1") != _http.client_key("2001:db8:0:1::1")


def test_the_command_line_refuses_what_does_not_go_together(capsys):
    assert _server.main(["--hosted"]) == 2
    assert "--http" in capsys.readouterr().err
    assert _server.main(["--http", "--hosted", "--root", "."]) == 2
    assert "--root" in capsys.readouterr().err
    assert _server.main(["--http", "--hosted", "--limit", "x=1"]) == 2


def test_no_landlock_no_server(monkeypatch):
    monkeypatch.setattr(_hosted, "landlock_abi", lambda: 0)
    with pytest.raises(RuntimeError, match="Landlock"):
        _hosted.Host()


# -- the server ----------------------------------------------------------------


@confined
def test_a_stranger_converts_a_mesh(serve, tmp_path):
    """The probe of the plan: no file here before, none needed on the way."""
    call = serve()
    space = call("workspace_open")["workspace"]
    data = _bytes(tmp_path, "in.vtk", _tet())
    put = call(
        "upload",
        workspace=space,
        path="case/in.vtk",
        content_base64=base64.b64encode(data).decode(),
    )
    assert put["bytes"] == len(data)
    report = call("quality", workspace=space, input_path="case/in.vtk")
    assert "error" not in report
    report = call(
        "convert", workspace=space, input_path="case/in.vtk", output_path="out.stl"
    )
    assert "error" not in report and report["output_path"] == "out.stl"
    files = call("workspace_files", workspace=space)["files"]
    assert [f["path"] for f in files] == ["case/in.vtk", "out.stl"]
    got = call("download", workspace=space, path="out.stl", inline=True)
    body = call.client.get(got["download_url"])  # no token: the link is the key
    assert body.content == base64.b64decode(got["content_base64"])
    assert body.headers["content-disposition"] == "attachment; filename*=UTF-8''out.stl"
    assert call("workspace_close", workspace=space) == {"closed": True}
    assert "no such workspace" in call("workspace_files", workspace=space)["error"]
    assert call.client.get(got["download_url"]).status_code == 404


@confined
def test_a_file_goes_up_and_a_directory_comes_down_by_link(serve, tmp_path):
    call = serve()
    space = call("workspace_open")["workspace"]
    data = _bytes(tmp_path, "in.vtk", _tet())
    put = call("upload", workspace=space, path="in.vtk")
    assert call.client.get(put["upload_url"]).status_code == 404  # it only takes
    response = call.client.put(put["upload_url"], content=data)
    assert response.status_code == 200 and response.json()["bytes"] == len(data)
    report = call(
        "convert",
        workspace=space,
        input_path="in.vtk",
        output_path="foam",
        output_format="openfoam",
    )
    assert "error" not in report
    got = call("download", workspace=space, path="foam")
    assert got["name"] == "foam.zip"
    archive = zipfile.ZipFile(io.BytesIO(call.client.get(got["download_url"]).content))
    assert "constant/polyMesh/points" in archive.namelist()
    left = call("workspace_files", workspace=space, remove=["foam", "in.vtk"])
    assert left["files"] == []


@confined
def test_the_tools_listed(serve):
    call = serve()
    tools = {t["name"]: t for t in call.rpc("tools/list", {})["tools"]}
    own = {"workspace_open", "workspace_files", "workspace_close", "upload"}
    assert set(tools) == _hosted.TOOLS | own | {"download"}  # and no fetch_url
    assert "workspace" in tools["convert"]["inputSchema"]["required"]
    assert "input_path" in tools["convert"]["inputSchema"]["properties"]
    assert "workspace" not in tools["formats"]["inputSchema"]["properties"]
    assert "error" not in call("formats")


@confined
def test_a_picture_comes_back_as_one(serve, tmp_path):
    call = serve()
    space = call("workspace_open")["workspace"]
    data = base64.b64encode(_bytes(tmp_path, "in.vtk", _tet())).decode()
    call("upload", workspace=space, path="in.vtk", content_base64=data)
    arguments = {"workspace": space, "input_path": "in.vtk", "output_path": "p.png"}
    result = call.rpc("tools/call", {"name": "render_mesh", "arguments": arguments})
    picture = next(c for c in result["content"] if c["type"] == "image")
    assert base64.b64decode(picture["data"]).startswith(b"\x89PNG")


@confined
def test_the_token_the_size_and_the_rate(serve):
    call = serve(client_per_minute=5)
    body = {"jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": {}}
    post = call.client.post
    assert post("/mcp", json=body).status_code == 401
    big = {**body, "params": {"x": "y" * _hosted._MAX_BODY}}
    assert post("/mcp", json=big, headers=call.headers).status_code == 413
    chunked = post("/mcp", content=iter([b"{}"]), headers=call.headers)
    assert chunked.status_code == 411
    assert call.client.post("/api/tools/convert", json={}).status_code in (401, 404)
    codes = [post("/mcp", json=body, headers=call.headers).status_code for _ in "ab"]
    assert codes == [200, 429]  # the sixth request of the minute
    assert call.client.get("/health").json()["hosted"] is True


# -- the workspace's process ---------------------------------------------------


def _open(host, **files):
    workspace = host.open("me")
    for name, text in files.items():
        workspace.store(name.replace("_", "."), [text.encode()])
    return workspace


@confined
@pytest.mark.parametrize("secret", ["/etc/hostname", "{other}/files/s.inp", "{env}"])
def test_an_include_cannot_leave_the_workspace(host, secret):
    """The path check of a tool sees its arguments, not what a file names."""
    h = host()
    other = _open(h, s_inp="*NODE\n1, 0., 0., 0.\n")
    path = secret.format(other=other.home, env=f"/proc/{os.getpid()}/environ")
    assert os.path.exists(path)
    deck = f"*NODE\n1, 0., 0., 0.\n2, 1., 0., 0.\n*INCLUDE, INPUT={path}\n"
    mine = _open(h, a_inp=deck)
    report = h.call(mine.id, "info", {"input_path": "a.inp"})
    stats = h.call(mine.id, "stats", {"input_path": "a.inp"})
    assert "error" in stats, (report, stats)


@confined
def test_the_worker_sees_its_files_and_no_network(host, tmp_path):
    """The confinement itself, asked from inside."""
    import subprocess

    from meshioplusplus.mcp import _worker

    (tmp_path / "in").mkdir()
    (tmp_path / "out").write_text("x")
    code = f"""
import sys, socket, os
sys.path.insert(0, {os.path.dirname(_worker.__file__)!r})
import _worker
_worker.confine([sys.prefix, sys.base_prefix, "/usr", "/lib"], [{str(tmp_path / "in")!r}])
open({str(tmp_path / "in" / "a")!r}, "w").close()
def refused(act):
    try:
        act()
    except PermissionError:
        return True
    return False
print(refused(lambda: open({str(tmp_path / "out")!r})),
      refused(lambda: os.listdir({str(tmp_path)!r})),
      refused(lambda: open({str(tmp_path / "new")!r}, "w")),
      refused(lambda: socket.create_connection(("127.0.0.1", 9), 1)))
"""
    done = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    answers = done.stdout.split()
    assert answers[:3] == ["True"] * 3
    if landlock_abi() >= 4:
        assert answers[3] == "True"


@confined
def test_a_long_call_is_ended_and_the_next_one_works(host, monkeypatch):
    h = host(seconds=3)
    space = _open(h)
    grid = {"dims": [2, 2, 2], "output_path": "a.vtu"}
    assert "error" not in h.call(space.id, "grid", grid)
    # Stop the process where it is, as an endless loop would.
    os.kill(space._process.pid, 19)
    report = h.call(space.id, "info", {"input_path": "a.vtu"})
    assert report["error_type"] == "Timeout" and not space.running
    assert "error" not in h.call(space.id, "info", {"input_path": "a.vtu"})


@confined
def test_a_crash_and_a_memory_hog_end_one_call(host):
    h = host()
    space = _open(h)
    assert "error" in h.call(space.id, "info", {"input_path": "none.vtu"})
    os.kill(space._process.pid, 11)
    space._process.wait()
    assert "not found" in h.call(space.id, "info", {"input_path": "none.vtu"})["error"]
    report = h.call(space.id, "uv_sphere", _sphere(30000))
    assert "error" in report, report
    assert "error" not in h.call(space.id, "uv_sphere", _sphere(8))


def _sphere(n):
    return {"output_path": "s.vtu", "nu": n, "nv": n, "max_cells": 4 * n * n}


@confined
def test_a_full_workspace_says_so(host):
    h = host(disk_mb=1, upload_mb=1)
    space = _open(h)
    with pytest.raises(_hosted.HostedError, match="over the"):
        space.store("a", [b"x" * (1 << 20), b"y"])
    assert space.listing() == []
    space.store("a", [b"x" * (1 << 20)])
    for act in (
        lambda: space.store("b", [b"y"]),
        lambda: h.call(space.id, "formats", {}),
    ):
        with pytest.raises(_hosted.HostedError, match="full"):
            act()
    space.remove("a")
    space.store("b", [b"y"])


@confined
def test_workspaces_end_at_their_time_and_are_counted(host):
    h = host(client_workspaces=2, workspaces=3)
    a = _open(h, x_txt="x")
    link = h.link(a, "x.txt", False).split("/")[-2]
    assert h.linked(link, False) and not h.linked(link, True)
    h.open("me")
    with pytest.raises(_hosted.HostedError, match="close one"):
        h.open("me")
    h.open("you")
    with pytest.raises(_hosted.HostedError, match="full"):
        h.open("them")
    h.expire(a.expires + 1)
    assert not os.path.exists(a.home) and h.linked(link, False) is None
    with pytest.raises(_hosted.HostedError, match="no such workspace"):
        h.get(a.id)
    h.open("me")


@confined
def test_processes_are_as_many_as_allowed(host):
    h = host(workers=2)
    spaces = [_open(h) for _ in range(4)]
    threads = [
        threading.Thread(target=h.call, args=(s.id, "info", {"input_path": "none"}))
        for s in spaces
    ]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert sum(s.running for s in spaces) <= 2


@confined
def test_reports_name_files_as_the_caller_does(host):
    h = host()
    space = _open(h)
    report = h.call(space.id, "info", {"input_path": "sub/none.vtu"})
    assert "sub/none.vtu" in report["error"] and space.home not in json.dumps(report)
