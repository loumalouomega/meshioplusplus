"""The user's MCP servers: programs or addresses that give the model tools.

They run on one asyncio thread, started when a chat first needs them. A
server's tools ask before every call until the user marks one read-only; the
mark is tied to how the server is started, so editing its command or address
drops it. Environment values and the bearer token go to the keychain
(:mod:`.keys`), never to the settings file, which lists only their names.

Works with the ``mcp`` package's 1.x and 2.x releases.
"""

from __future__ import annotations

import asyncio
import base64
import concurrent.futures
import contextlib
import json
import re
import shlex
import tempfile
import threading
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Optional
from urllib.parse import urlsplit

from ..project import atomic_write_text
from . import keys
from .attachments import MAX_IMAGES, attach
from .providers import Cancel, _digest, installed, is_local
from .store import config_folder
from .tools import Tool

__all__ = ["Server", "ServerManager"]

MAX_SERVERS = 32
MAX_TOOLS = 128  # of one server
START_SECONDS, CALL_SECONDS = 30, 300
#: One class since Python 3.11, three before.
_TIMEOUTS = (TimeoutError, asyncio.TimeoutError, concurrent.futures.TimeoutError)
_ID = re.compile(r"[a-z][a-z0-9-]{0,31}")


@dataclass
class Server:
    id: str
    transport: str = "stdio"  # or "http"
    command: str = ""
    args: list = field(default_factory=list)
    url: str = ""
    env_names: list = field(default_factory=list)
    enabled: bool = True
    read_only: list = field(default_factory=list)
    read_only_for: str = ""

    @property
    def fingerprint(self) -> str:
        return _digest(
            self.transport, self.command, self.args, self.url, sorted(self.env_names)
        )

    def check(self) -> None:
        if not _ID.fullmatch(self.id):
            raise ValueError(
                "a server's name is lower case letters, digits and - (at most 32)"
            )
        if self.transport == "stdio":
            if not self.command.strip():
                raise ValueError("a command is needed")
        elif self.transport == "http":
            url = urlsplit(self.url)
            if url.scheme not in ("http", "https") or not url.hostname:
                raise ValueError("an http(s) address is needed")
            if url.scheme == "http" and not is_local(self.url):
                raise ValueError("an address on another machine must use https")
        else:
            raise ValueError(f"unknown transport {self.transport!r}")

    def describe(self) -> str:
        if self.transport == "http":
            return self.url
        return shlex.join([self.command, *self.args])

    @property
    def secret_name(self) -> str:
        return f"mcp:{self.id}"

    def secrets(self) -> dict:
        """``{"env": {name: value}, "token": ...}``."""
        try:
            data = json.loads(keys.get_key(self.secret_name) or "{}")
        except ValueError:
            data = {}
        return {
            "env": {k: str(v) for k, v in (data.get("env") or {}).items()},
            "token": str(data.get("token") or ""),
        }


@dataclass
class _Live:
    state: str = "stopped"  # starting, ready, failed
    message: str = ""
    tools: list = field(default_factory=list)
    session: object = None
    stop: Optional[asyncio.Event] = None
    task: Optional[asyncio.Task] = None
    ended: bool = False


def _get(obj, *names):
    """The first attribute present: the SDK's releases differ in case."""
    for name in names:
        value = getattr(obj, name, None)
        if value is not None:
            return value
    return None


class ServerManager:
    """The configured servers and the running ones."""

    def __init__(
        self,
        path: Optional[Path] = None,
        on_change: Optional[Callable[[], None]] = None,
    ):
        self.path = path or config_folder() / "assistant" / "mcp_servers.json"
        self.on_change = on_change or (lambda: None)
        self.servers: dict = {}
        self._live: dict = {}
        self._loop: Optional[asyncio.AbstractEventLoop] = None
        self._thread: Optional[threading.Thread] = None
        self._load()

    # -- settings ---------------------------------------------------------------
    def _load(self) -> None:
        try:
            rows = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return
        for row in rows if isinstance(rows, list) else ():
            try:
                server = Server(**row)
                server.check()
            except (TypeError, ValueError, AttributeError):
                continue  # one damaged entry does not cost the others
            self.servers[server.id] = server

    def _save(self) -> None:
        rows = [asdict(s) for s in self.servers.values()]
        atomic_write_text(self.path, json.dumps(rows, indent=2) + "\n")

    def put(
        self,
        server: Server,
        env: Optional[dict] = None,
        token: Optional[str] = None,
    ) -> bool:
        """Add or replace a server, and start it if enabled. ``env`` and
        ``token`` replace its secrets; ``None`` keeps them. Returns whether
        new secrets outlive this run."""
        server.check()
        if server.id not in self.servers and len(self.servers) >= MAX_SERVERS:
            raise ValueError(f"at most {MAX_SERVERS} servers")
        kept = True
        if env is not None or token is not None:
            old = server.secrets()
            secret = {
                "env": old["env"] if env is None else env,
                "token": old["token"] if token is None else token,
            }
            if any(secret.values()):
                kept = keys.set_key(server.secret_name, json.dumps(secret))
            else:
                keys.delete_key(server.secret_name)
            server.env_names = sorted(secret["env"])
        if server.read_only_for != server.fingerprint:
            server.read_only, server.read_only_for = [], server.fingerprint
        self.servers[server.id] = server
        self._save()
        self.stop(server.id)
        if server.enabled:
            self.start(server.id)
        self.on_change()
        return kept

    def remove(self, server_id: str) -> None:
        server = self.servers.pop(server_id, None)
        if server is None:
            return
        self.stop(server_id)
        keys.delete_key(server.secret_name)
        self._save()
        self.on_change()

    def set_enabled(self, server_id: str, on: bool) -> None:
        self.servers[server_id].enabled = bool(on)
        self._save()
        (self.start if on else self.stop)(server_id)
        self.on_change()

    def set_read_only(self, server_id: str, tool: str, on: bool) -> None:
        server = self.servers[server_id]
        marks = set(server.read_only) - {tool} | ({tool} if on else set())
        server.read_only = sorted(marks)
        server.read_only_for = server.fingerprint
        self._save()
        self.on_change()

    # -- running ----------------------------------------------------------------
    def status(self, server_id: str) -> tuple:
        """``(state, message, tool names)``."""
        live = self._live.get(server_id) or _Live()
        return live.state, live.message, [t.name for t in live.tools]

    def _submit(self, coroutine):
        if self._loop is None:
            self._loop = asyncio.new_event_loop()
            self._thread = threading.Thread(
                target=self._loop.run_forever, name="mcp-servers", daemon=True
            )
            self._thread.start()
        return asyncio.run_coroutine_threadsafe(coroutine, self._loop)

    def start_enabled(self) -> None:
        for server in list(self.servers.values()):
            if server.enabled and server.id not in self._live:
                self.start(server.id)

    def start(self, server_id: str) -> None:
        self.stop(server_id)
        server = self.servers[server_id]
        live = self._live[server_id] = _Live("starting")
        if not installed("mcp"):
            live.state = "failed"
            live.message = 'needs pip install "meshioplusplus-gui[assistant]"'
            return
        self._submit(self._launch(server, live, server.secrets()))

    def stop(self, server_id: str) -> None:
        live = self._live.pop(server_id, None)
        if live is None or self._loop is None:
            return

        def end():
            live.ended = True
            if live.stop is not None:
                live.stop.set()
            if live.state == "starting" and live.task is not None:
                live.task.cancel()

        self._loop.call_soon_threadsafe(end)

    def restart(self, server_id: str) -> None:
        self.start(server_id)
        self.on_change()

    def shutdown(self) -> None:
        """Stop every server and wait briefly for them to end."""
        if self._loop is None:
            return
        tasks = [v.task for v in self._live.values() if v.task is not None]
        for server_id in list(self._live):
            self.stop(server_id)

        async def finish():
            if tasks:
                await asyncio.wait(tasks, timeout=3)

        try:
            self._submit(finish()).result(5)
        except Exception:  # closing goes on without a server that hangs
            pass
        self._loop.call_soon_threadsafe(self._loop.stop)
        self._thread.join(2)
        self._loop = self._thread = None

    async def _launch(self, server: Server, live: _Live, secrets: dict) -> None:
        if live.ended:
            return
        live.task = asyncio.current_task()
        live.stop = asyncio.Event()
        with tempfile.TemporaryFile("w+", encoding="utf-8", errors="replace") as log:
            try:
                await self._serve(server, live, secrets, log)
                live.state, live.message = "stopped", ""
            except asyncio.CancelledError:
                live.state, live.message = "stopped", ""
            except Exception as exc:
                while getattr(exc, "exceptions", None):  # an exception group
                    exc = exc.exceptions[0]
                live.state = "failed"
                live.message = f"{type(exc).__name__}: {exc}".rstrip(": ")
                try:
                    log.seek(0)
                    tail = [ln for ln in log.read()[-2000:].splitlines() if ln.strip()]
                    if tail:
                        live.message += f"\n{tail[-1][:300]}"
                except (OSError, ValueError):
                    pass
            finally:
                live.session, live.tools = None, []
        self.on_change()

    async def _serve(self, server, live, secrets, log) -> None:
        from mcp import ClientSession

        async with self._connect(server, secrets, log) as streams:
            async with ClientSession(streams[0], streams[1]) as session:

                async def ready():
                    await session.initialize()
                    return await self._tools(session)

                live.tools = await asyncio.wait_for(ready(), START_SECONDS)
                live.session, live.state = session, "ready"
                self.on_change()
                await live.stop.wait()
                live.session = None

    @staticmethod
    @contextlib.asynccontextmanager
    async def _connect(server: Server, secrets: dict, log):
        if server.transport == "stdio":
            from mcp.client.stdio import (
                StdioServerParameters,
                get_default_environment,
                stdio_client,
            )

            parameters = StdioServerParameters(
                command=server.command,
                args=list(server.args),
                env={**get_default_environment(), **secrets["env"]},
            )
            async with stdio_client(parameters, errlog=log) as streams:
                yield streams
            return
        import mcp.client.streamable_http as http

        headers = (
            {"Authorization": f"Bearer {secrets['token']}"} if secrets["token"] else {}
        )
        if not hasattr(http, "streamable_http_client"):
            async with http.streamablehttp_client(server.url, headers=headers) as s:
                yield s
            return
        async with http.create_mcp_http_client(headers=headers) as client:
            async with http.streamable_http_client(
                server.url, http_client=client
            ) as streams:
                yield streams

    @staticmethod
    async def _tools(session) -> list:
        page = await session.list_tools()
        tools, cursor = list(page.tools), _get(page, "next_cursor", "nextCursor")
        while cursor and len(tools) < MAX_TOOLS:
            from mcp.types import PaginatedRequestParams

            page = await session.list_tools(
                params=PaginatedRequestParams(cursor=cursor)
            )
            tools += page.tools
            cursor = _get(page, "next_cursor", "nextCursor")
        return tools[:MAX_TOOLS]

    # -- for the chat -----------------------------------------------------------
    def tools(self) -> list:
        """The running servers' tools, as the model gets them."""
        out, taken = [], set()
        for server in sorted(self.servers.values(), key=lambda s: s.id):
            live = self._live.get(server.id)
            if live is None or live.state != "ready":
                continue
            marks = server.read_only
            if server.read_only_for != server.fingerprint:
                marks = []
            for tool in live.tools:
                name = f"{server.id}__" + re.sub(r"[^a-zA-Z0-9_-]", "_", tool.name)
                name = name[:64]
                if name in taken:
                    name = f"{name[:57]}_{_digest(tool.name)[:6]}"
                taken.add(name)
                schema = _get(tool, "input_schema", "inputSchema") or {
                    "type": "object",
                    "properties": {},
                }
                out.append(
                    Tool(
                        name,
                        (tool.description or tool.name)[:2000],
                        schema,
                        reads=tool.name in marks,
                        prepare=None,
                        server=f"{server.id}/{tool.name}",
                        stamp=server.fingerprint,
                    )
                )
        return out

    def call(self, tool: Tool, args: dict, cancel: Cancel) -> dict:
        """Run a server's tool from a worker thread."""
        server_id, name = tool.server.split("/", 1)
        live = self._live.get(server_id)
        server = self.servers.get(server_id)
        if live is None or live.session is None or server is None:
            raise RuntimeError(f"the server {server_id!r} is not running")
        if server.fingerprint != tool.stamp:
            raise RuntimeError(f"the server {server_id!r} was changed; ask again")
        future = self._submit(
            asyncio.wait_for(live.session.call_tool(name, args), CALL_SECONDS)
        )
        while True:
            try:
                result = future.result(0.1)
                break
            except _TIMEOUTS:
                if future.done():
                    raise RuntimeError(
                        f"no answer within {CALL_SECONDS} seconds"
                    ) from None
                if cancel:
                    future.cancel()
                    return {"ok": False, "text": "Stopped by the user while it ran."}
        texts, pictures = [], []
        for block in result.content or ():
            if getattr(block, "type", "") == "text":
                texts.append(block.text)
            elif getattr(block, "type", "") == "image" and len(pictures) < MAX_IMAGES:
                try:
                    data = base64.b64decode(block.data)
                    pictures.append(attach(f"{name}.png", data))
                except ValueError:
                    texts.append("[a picture that could not be read]")
            else:
                texts.append(f"[{getattr(block, 'type', 'content')} left out]")
        structured = _get(result, "structured_content", "structuredContent")
        if not texts and structured is not None:
            texts.append(json.dumps(structured, indent=1, default=str))
        return {
            "ok": not _get(result, "is_error", "isError"),
            "text": "\n".join(texts),
            "attachments": pictures,
        }
