"""``meshioplusplus mcp``: the MCP server, as ``meshioplusplus-mcp`` runs it.

``uvx`` runs the command a package is named after, so a client that knows only
the package (an MCP registry entry) reaches the server through this verb.
"""

from ..mcp import run
from ..mcp._args import add_args  # noqa: F401


def mcp_cmd(args):
    return run(args)
