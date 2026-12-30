"""The command line of the MCP server, shared by ``meshioplusplus-mcp`` and the
``mcp`` verb of the CLI. Imports no SDK, so ``--help`` works without the extra."""

import os


def add_args(parser):
    parser.add_argument(
        "--root",
        default=os.environ.get("MESHIOPLUSPLUS_MCP_ROOT") or None,
        help=(
            "confine every tool's input/output paths to this directory "
            "(default: the MESHIOPLUSPLUS_MCP_ROOT env var, else unrestricted)"
        ),
    )
    http = parser.add_argument_group(
        "HTTP front-end",
        "serve the browser dataset manager's JSON API and MCP over HTTP from "
        "this process instead of stdio (needs the [dashboard] extra; "
        "doc/dashboard.md)",
    )
    http.add_argument("--http", action="store_true", help="serve over HTTP")
    http.add_argument(
        "--host",
        default=None,
        help="bind address (default: the MESHIOPLUSPLUS_MCP_HOST env var, else 127.0.0.1)",
    )
    http.add_argument(
        "--port",
        type=int,
        default=None,
        help="port (default: the MESHIOPLUSPLUS_MCP_PORT or PORT env var, else 8765)",
    )
    http.add_argument(
        "--token",
        default=None,
        help="the bearer token to require (default: the MESHIOPLUSPLUS_MCP_TOKEN env "
        "var, else a fresh random one, printed)",
    )
    http.add_argument(
        "--no-token",
        action="store_true",
        help="require no token (only on a machine you alone use; refused with a "
        "--host other than the loopback interface)",
    )
    http.add_argument(
        "--allow-origin",
        action="append",
        default=[],
        metavar="ORIGIN",
        help="an extra browser origin to admit (loopback origins and the hosted "
        "docs site are always admitted); repeatable",
    )
    http.add_argument(
        "--runs-dir",
        default=None,
        help="where training runs land (default: <root or cwd>/runs)",
    )
    http.add_argument(
        "--webhook",
        default=None,
        metavar="URL",
        help="POST a JSON payload to this URL when a training job finishes, "
        "fails or is stopped (server-side by design: a client-supplied URL "
        "would be server-side request forgery)",
    )
