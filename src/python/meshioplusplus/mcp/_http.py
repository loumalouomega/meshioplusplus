"""HTTP front-end for the MCP server: the companion process the browser
dataset manager talks to (``meshioplusplus-mcp --http``, doc/dashboard.md).

This is the **only** module importing Starlette/uvicorn (the ``[dashboard]``
extra). It serves two things from one process:

* a small JSON API for the dataset-manager page — ``GET /api/health``,
  ``POST /api/tools/<name>`` (every registry tool, dispatched through
  :func:`._tools.call_tool` so the sandbox and the strict-JSON sanitizer are
  the ones MCP already owns) and ``GET /api/files`` (a sandboxed binary
  download for checkpoints and prediction files);
* MCP over HTTP at ``/mcp`` for agents (FastMCP's streamable-HTTP app when
  the installed SDK has it, its SSE app otherwise).

The MCP app is the **root** ASGI application and our routes are added to
it, not the other way round: its own lifespan starts the streamable session
manager, and mounting it under a parent Starlette would silently skip that
lifespan. Both middlewares below are plain ASGI (not
``BaseHTTPMiddleware``) so the MCP endpoint's streaming responses pass
through untouched.

Auth is a bearer token, generated per start unless ``--token`` or the
``MESHIOPLUSPLUS_MCP_TOKEN`` environment variable fixes it,
required on ``/api/*`` and ``/mcp*`` (``/api/files`` also accepts
``?token=`` because an ``<a download>`` cannot set a header). The server
binds the loopback interface by default. CORS admits the loopback dev
origins and the hosted docs site, so the GitHub-Pages copy of the page can
call a local server; Chrome's Private Network Access preflight is answered.
"""

from __future__ import annotations

import contextvars
import inspect
import ipaddress
import json
import os
import re
import secrets
import stat
import tempfile
import time
import urllib.parse
from typing import Iterable, Optional, Sequence

from starlette.applications import Starlette
from starlette.background import BackgroundTask
from starlette.concurrency import run_in_threadpool
from starlette.middleware.cors import CORSMiddleware
from starlette.requests import Request
from starlette.responses import FileResponse, JSONResponse, StreamingResponse
from starlette.types import ASGIApp, Receive, Scope, Send

from ..__about__ import __version__
from . import _tools

DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8765
#: Origins admitted by default besides any loopback origin on any port.
DEFAULT_ALLOWED_ORIGINS: Sequence[str] = ("https://loumalouomega.github.io",)
_LOOPBACK_ORIGIN = r"https?://(localhost|127\.0\.0\.1|\[::1\])(:\d+)?"
_PROTECTED_PREFIXES = ("/api/", "/mcp")


def new_token() -> str:
    """A fresh bearer token (24 random bytes, URL-safe)."""
    return secrets.token_urlsafe(24)


def is_loopback(host: str) -> bool:
    """Whether ``host`` is reachable from this machine only."""
    return host in ("127.0.0.1", "localhost", "::1")


def default_runs_dir(root: Optional[str]) -> str:
    """Where training runs land by default: ``<root or cwd>/runs``."""
    return os.path.join(root or os.getcwd(), "runs")


def origin_regex(allowed_origins: Iterable[str]) -> str:
    """One regex admitting every loopback origin plus the explicit ones."""
    parts = [_LOOPBACK_ORIGIN]
    for origin in allowed_origins:
        parts.append(re.escape(origin.rstrip("/")))
    return "^(" + "|".join(parts) + ")$"


def _error(status: int, message: str, error_type: str) -> JSONResponse:
    return JSONResponse(
        {"error": message, "error_type": error_type}, status_code=status
    )


class _TokenMiddleware:
    """Require ``Authorization: Bearer <token>`` on the protected prefixes.

    Preflights (OPTIONS) pass, since a browser sends them without headers;
    ``/api/files`` additionally accepts ``?token=`` for download links. Sits
    *inside* the CORS layer so a 401 still carries CORS headers and the
    browser reports it as a 401 rather than an opaque network error.
    """

    def __init__(self, app: ASGIApp, token: Optional[str]) -> None:
        self.app = app
        self.token = token

    def _authorized(self, scope: Scope) -> bool:
        if self.token is None:
            return True
        headers = {
            k.decode("latin-1").lower(): v.decode("latin-1")
            for k, v in scope["headers"]
        }
        auth = headers.get("authorization", "")
        if auth.startswith("Bearer ") and secrets.compare_digest(auth[7:], self.token):
            return True
        if scope["path"] == "/api/files":
            query = scope.get("query_string", b"").decode("latin-1")
            for pair in query.split("&"):
                key, _, value = pair.partition("=")
                if key == "token" and secrets.compare_digest(value, self.token):
                    return True
        return False

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] == "http" and scope["method"] != "OPTIONS":
            path = scope["path"]
            if any(
                path.startswith(p) for p in _PROTECTED_PREFIXES
            ) and not self._authorized(scope):
                response = _error(
                    401, "missing or invalid bearer token", "PermissionError"
                )
                await response(scope, receive, send)
                return
        await self.app(scope, receive, send)


class _PrivateNetworkMiddleware:
    """Answer Chrome's Private Network Access preflight: a public (https)
    page calling a loopback server must be told the server consents."""

    def __init__(self, app: ASGIApp) -> None:
        self.app = app

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] != "http" or scope["method"] != "OPTIONS":
            await self.app(scope, receive, send)
            return
        wants = any(
            k == b"access-control-request-private-network"
            and v.strip().lower() == b"true"
            for k, v in scope["headers"]
        )

        async def send_with_pna(message):
            if wants and message["type"] == "http.response.start":
                headers = list(message.get("headers", []))
                headers.append((b"access-control-allow-private-network", b"true"))
                message = {**message, "headers": headers}
            await send(message)

        await self.app(scope, receive, send_with_pna)


def build_app(
    server,
    *,
    token: Optional[str],
    allowed_origins: Iterable[str] = DEFAULT_ALLOWED_ORIGINS,
    root: Optional[str] = None,
    runs_dir: Optional[str] = None,
    watch_jobs: bool = False,
) -> Starlette:
    """The ASGI app: the SDK's HTTP app plus the ``/api`` routes and auth.

    ``watch_jobs`` starts the job watcher, which polls live training jobs so
    a terminal transition -- and its webhook -- is noticed with nobody
    asking; only worth running when a webhook is configured, since every
    request already re-derives the jobs it touches.
    """
    from ._server import http_app

    app, transport = http_app(server)
    if runs_dir:
        _tools.set_runs_dir(runs_dir)
    runs = _tools.get_runs_dir()
    if watch_jobs:
        from ._jobs import Watcher

        app.state.job_watcher = Watcher(_tools._jobs_manager()).start()
    app.state.meshioplusplus = {
        "token": token,
        "transport": transport,
        "root": root,
        "runs_dir": runs,
    }

    async def health(request: Request) -> JSONResponse:
        info = request.app.state.meshioplusplus
        return JSONResponse(
            {
                "version": __version__,
                "root": info["root"],
                "runs_dir": info["runs_dir"],
                "tools": list(_tools.TOOL_REGISTRY),
                "mcp": "/mcp",
                "transport": info["transport"],
                "auth": "token" if info["token"] else "none",
            }
        )

    async def call(request: Request) -> JSONResponse:
        name = request.path_params["name"]
        if name not in _tools.TOOL_REGISTRY:
            return _error(404, f"meshio++: mcp: unknown tool '{name}'", "KeyError")
        body = await request.body()
        try:
            kwargs = json.loads(body) if body.strip() else {}
        except ValueError as e:
            return _error(
                400, f"meshio++: mcp: the request body is not JSON: {e}", "ValueError"
            )
        if not isinstance(kwargs, dict):
            return _error(
                400,
                "meshio++: mcp: the request body must be a JSON object",
                "TypeError",
            )
        # Tool failures come back as {"error", "error_type"} payloads with 200,
        # exactly as over MCP -- the client acts on them, never on a status.
        report = await run_in_threadpool(_tools.call_tool, name, kwargs)
        return JSONResponse(report)

    async def files(request: Request):
        path = request.query_params.get("path")
        if not path:
            return _error(400, "meshio++: mcp: 'path' is required", "ValueError")
        try:
            resolved = _tools._resolve(path, must_exist=True)
        except ValueError as e:
            return _error(404, str(e), "ValueError")
        # `must_exist` also admits a directory, because two mesh formats ARE
        # directories -- but this endpoint serves a download, so a directory
        # is a 404 here rather than a 500 out of FileResponse.
        if not os.path.isfile(resolved):
            return _error(404, f"meshio++: mcp: not a file: '{resolved}'", "ValueError")
        return FileResponse(resolved, filename=os.path.basename(resolved))

    app.add_route("/api/health", health, methods=["GET"])
    app.add_route("/api/tools/{name}", call, methods=["POST"])
    app.add_route("/api/files", files, methods=["GET"])
    # add_middleware inserts OUTERMOST: token (inner) -> CORS -> PNA (outer).
    app.add_middleware(_TokenMiddleware, token=token)
    cors_kwargs = {}
    # Starlette >= 0.46 validates Chrome's Private Network Access preflight
    # itself and REJECTS it (400 "Disallowed CORS private-network") unless
    # told to allow it, and then emits the allow header itself; the shim is
    # installed only on older releases, or the header would appear twice.
    native_pna = (
        "allow_private_network" in inspect.signature(CORSMiddleware.__init__).parameters
    )
    if native_pna:
        cors_kwargs["allow_private_network"] = True
    app.add_middleware(
        CORSMiddleware,
        allow_origin_regex=origin_regex(allowed_origins),
        allow_methods=["GET", "POST", "OPTIONS"],
        allow_headers=["Authorization", "Content-Type"],
        allow_credentials=False,
        **cors_kwargs,
    )
    if not native_pna:
        app.add_middleware(_PrivateNetworkMiddleware)
    return app


class _HostedLimitMiddleware:
    """One client's share of a hosted server: requests per minute, requests at a
    time and the size of a call. A client is an address (an IPv6 one's /64); behind
    a proxy uvicorn takes it from ``X-Forwarded-For`` when ``FORWARDED_ALLOW_IPS``
    names the proxy."""

    def __init__(self, app: ASGIApp, limits, max_body: int) -> None:
        self.app = app
        self.limits = limits
        self.max_body = max_body
        self._clients: dict = {}  # address -> [minute, requests in it, running]

    def _refusal(self, scope: Scope, state) -> Optional[JSONResponse]:
        if state[1] > self.limits.client_per_minute:
            return _error(429, "too many requests; wait a minute", "HostedError")
        if state[2] >= self.limits.client_requests:
            return _error(429, "too many requests at a time", "HostedError")
        if scope["path"].startswith("/mcp") and scope["method"] == "POST":
            length = dict(scope["headers"]).get(b"content-length", b"")
            if not length.isdigit():
                return _error(411, "a Content-Length is needed", "HostedError")
            if int(length) > self.max_body:
                return _error(413, "the request is too large", "HostedError")
        return None

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] != "http" or scope["path"] == "/health":
            await self.app(scope, receive, send)
            return
        client = client_key((scope.get("client") or ("",))[0])
        minute = int(time.monotonic() // 60)
        if client not in self._clients and len(self._clients) > 10000:
            self._clients = {
                k: v for k, v in self._clients.items() if v[0] == minute or v[2]
            }
        state = self._clients.setdefault(client, [minute, 0, 0])
        if state[0] != minute:
            state[:2] = [minute, 0]
        state[1] += 1
        refusal = self._refusal(scope, state)
        if refusal is not None:
            await refusal(scope, receive, send)
            return
        state[2] += 1
        token = _CLIENT.set(client)
        try:
            await self.app(scope, receive, send)
        finally:
            _CLIENT.reset(token)
            state[2] -= 1


#: The client of the request being answered, for the tools.
_CLIENT: contextvars.ContextVar = contextvars.ContextVar("mcp_client", default="")


def client_key(address: str) -> str:
    """What is counted as one client: an IPv6 network is one subscriber's."""
    try:
        found = ipaddress.ip_address(address.partition("%")[0])
    except ValueError:
        return address
    if found.version == 6:
        return str(ipaddress.ip_network((found, 64), strict=False))
    return str(found)


def build_hosted_app(host, *, token: Optional[str]) -> Starlette:
    """The ASGI app of ``--hosted``: MCP at ``/mcp``, the files behind the links
    of ``upload`` and ``download``, and a health check. Nothing else: the JSON API
    of :func:`build_app` is the dashboard's and has no workspaces."""
    from . import _hosted
    from ._server import Image, create_server, http_app

    tools = _hosted.HostedTools(
        host,
        run_in_threadpool,
        lambda data: Image(data=data, format="png"),
        _CLIENT.get,
    )
    # Not the loopback name, for which the SDK admits no other Host header.
    app, transport = http_app(create_server(host="0.0.0.0", hosted=tools))
    app.state.meshioplusplus = {"token": token, "transport": transport, "hosted": True}

    async def health(request: Request) -> JSONResponse:
        return JSONResponse(
            {
                "version": __version__,
                "mcp": "/mcp",
                "transport": transport,
                "hosted": True,
                "auth": "token" if token else "none",
            }
        )

    async def files(request: Request):
        put = request.method == "PUT"
        found = host.linked(request.path_params["token"], put)
        if found is None:
            return _error(404, "the link is unknown or its time has passed", "KeyError")
        space, path = found
        try:
            if put:
                return JSONResponse(await _receive(request, space, path))
            return await run_in_threadpool(_send_file, space, path)
        except _hosted.HostedError as e:
            return _error(400, f"meshio++: mcp: {e}", "HostedError")

    async def _receive(request: Request, space, path):
        most = min(space.room(), host.limits.upload_mb << 20)
        with tempfile.TemporaryFile(dir=host.base) as file:
            size = 0
            async for chunk in request.stream():
                size += len(chunk)
                if size > most:
                    raise _hosted.HostedError(f"'{path}' is over the {most} bytes left")
                await run_in_threadpool(file.write, chunk)
            file.seek(0)
            return await run_in_threadpool(
                space.store, path, iter(lambda: file.read(1 << 20), b"")
            )

    def _send_file(space, path):
        fd = _hosted._open_inside(space.root, path)
        name = os.path.basename(path)
        file = os.fdopen(fd, "rb") if not _is_directory(fd) else None
        if file is None:
            os.close(fd)
            name += ".zip"
            file = tempfile.TemporaryFile(dir=host.base)
            _hosted.zip_directory(space.root, path, file)
            file.seek(0)
        size = os.fstat(file.fileno()).st_size
        quoted = urllib.parse.quote(name)
        return StreamingResponse(
            iter(lambda: file.read(1 << 20), b""),
            media_type="application/octet-stream",
            headers={
                "Content-Length": str(size),
                "Content-Disposition": f"attachment; filename*=UTF-8''{quoted}",
                "X-Content-Type-Options": "nosniff",
                "Cache-Control": "private, no-store",
            },
            background=BackgroundTask(file.close),
        )

    app.add_route("/health", health, methods=["GET"])
    app.add_route("/files/{token}/{name:path}", files, methods=["GET", "PUT"])
    app.add_middleware(_TokenMiddleware, token=token)
    app.add_middleware(
        _HostedLimitMiddleware, limits=host.limits, max_body=_hosted._MAX_BODY
    )
    return app


def _is_directory(fd: int) -> bool:
    return stat.S_ISDIR(os.fstat(fd).st_mode)


def serve(
    app: Starlette,
    *,
    host: str = DEFAULT_HOST,
    port: int = DEFAULT_PORT,
    show_token: bool = True,
) -> None:
    """Run the app under uvicorn, printing how the dataset manager connects.
    ``show_token=False`` leaves the token out: one the caller chose is known to
    them, and what a server prints ends up in logs."""
    import uvicorn

    info = app.state.meshioplusplus
    # The address uvicorn serves, plain HTTP: the default host is loopback,
    # and a non-loopback one gets the warning below.
    url = f"http://{host}:{port}"
    auth = " (no token)"
    if info["token"]:
        auth = f" with token {info['token']}" if show_token else " with your token"
    if info.get("hosted"):
        print(f"meshio++ hosted MCP server: {url}/mcp{auth}", flush=True)
        uvicorn.run(app, host=host, port=port, log_level="warning")
        return
    print(f"meshio++ companion process at {url}")
    print(f"  dataset manager: connect to {url}{auth}")
    print(f"  MCP over HTTP ({info['transport']}): {url}/mcp")
    if not is_loopback(host):
        print(
            "  WARNING: bound to a non-loopback interface; anyone reaching it with the token can read and write files under the root"
        )
    uvicorn.run(app, host=host, port=port, log_level="warning")
