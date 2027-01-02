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
    hosted = parser.add_argument_group(
        "Hosted",
        "serve people who have no files on this machine: each opens a workspace "
        "of its own, confined and limited (Linux; doc/mcp_hosting_plan.md)",
    )
    hosted.add_argument(
        "--hosted", action="store_true", help="with --http: serve workspaces"
    )
    hosted.add_argument(
        "--public-url",
        default=None,
        metavar="URL",
        help="the address the server is reached at, for the links it hands out",
    )
    hosted.add_argument(
        "--fetch-host",
        action="append",
        default=[],
        metavar="HOST",
        help="a host the fetch_url tool may fetch from (default: none, and no "
        "such tool); repeatable",
    )
    hosted.add_argument(
        "--limit",
        action="append",
        default=[],
        metavar="NAME=VALUE",
        help="change a limit: minutes, disk_mb, files, upload_mb, seconds, "
        "memory_mb, threads, workers, workspaces, client_workspaces, "
        "client_requests or client_per_minute; repeatable",
    )
