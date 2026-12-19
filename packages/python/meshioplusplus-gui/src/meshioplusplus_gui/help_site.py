"""Read-only, loopback-only browser access to the packaged VitePress site."""

from __future__ import annotations

import mimetypes
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

BASE = "/meshioplusplus/"
ONLINE = "https://loumalouomega.github.io" + BASE
ARCHIVE = Path(__file__).with_name("help.zip")


class _Page(BaseHTTPRequestHandler):
    def log_message(self, *_):
        # Browser asset requests should not appear in the user's console.
        pass

    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        if self.headers.get("Host") != self.server.authority:
            self.send_error(403)
            return
        path = unquote(urlsplit(self.path).path)
        if not path.startswith(BASE):
            self.send_error(404)
            return
        name = path[len(BASE) :]
        if not name or name.endswith("/"):
            name += "index.html"
        try:
            # Look up the exact member. Never resolve a browser path on disk.
            data = self.server.archive.read(name)
        except KeyError:
            if name.startswith(("api/", "viewer/")):
                self.send_response(302)
                self.send_header("Location", ONLINE + self.path[len(BASE) :])
                self.end_headers()
            else:
                self.send_error(404)
            return
        mime = mimetypes.guess_type(name)[0] or "application/octet-stream"
        if name.endswith(".js"):
            mime = "text/javascript"
        self.send_response(200)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        if self.command == "GET":
            self.wfile.write(data)


class HelpSite:
    """One lazily started server per window, shared by every Help page."""

    def __init__(self, path=None):
        self.archive = ZipFile(path or ARCHIVE)
        try:
            self.server = ThreadingHTTPServer(("127.0.0.1", 0), _Page)
        except OSError:
            self.archive.close()
            raise
        self.server.archive = self.archive
        self.server.authority = f"127.0.0.1:{self.server.server_port}"
        self.url = "http://" + self.server.authority + BASE
        self.thread = Thread(target=self.server.serve_forever, args=(0.1,), daemon=True)
        self.thread.start()

    def close(self):
        self.server.shutdown()
        self.thread.join()
        self.server.server_close()
        self.archive.close()
