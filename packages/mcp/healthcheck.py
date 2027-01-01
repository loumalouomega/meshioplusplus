"""HEALTHCHECK of the MCP server's container (``Dockerfile``).

Over HTTP, the server is healthy when ``/api/health`` answers; without the token
it answers 401, and a ``--hosted`` one 404, which show as well that it serves. Over stdio there is no
port to ask, and the container lives as long as the server does.
"""

import os
import sys
import urllib.error
import urllib.request

with open("/proc/1/cmdline", "rb") as f:
    command = f.read().decode(errors="replace").split("\0")
if "--http" not in command:
    sys.exit(0)

port = os.environ.get("MESHIOPLUSPLUS_MCP_PORT") or os.environ.get("PORT") or "8765"
for i, arg in enumerate(command):
    if arg == "--port":
        port = command[i + 1]
    elif arg.startswith("--port="):
        port = arg.split("=", 1)[1]
try:
    urllib.request.urlopen(f"http://127.0.0.1:{port}/api/health", timeout=4)
except urllib.error.HTTPError as exc:
    sys.exit(0 if exc.code in (401, 404) else 1)
except OSError as exc:
    sys.exit(f"no answer on port {port}: {exc}")
