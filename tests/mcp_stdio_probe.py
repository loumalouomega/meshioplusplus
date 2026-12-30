"""Start an MCP server from the command line given, over stdio, and check that it
answers ``initialize`` and lists tools (standalone: no pytest, no SDK).

    python tests/mcp_stdio_probe.py [--tools N] -- docker run --rm -i IMAGE

``--tools`` is the number of tools it must list; without it, any.
"""

import argparse
import json
import subprocess
import sys


def probe(command, tools=None):
    def ask(ident, method, params):
        request = {"jsonrpc": "2.0", "method": method, "params": params}
        if ident is not None:
            request["id"] = ident
        server.stdin.write(json.dumps(request) + "\n")
        server.stdin.flush()
        while ident is not None:
            line = server.stdout.readline()
            if not line:
                raise SystemExit(f"the server ended before answering {method}")
            answer = json.loads(line)
            if answer.get("id") == ident:
                if "error" in answer:
                    raise SystemExit(f"{method}: {answer['error']}")
                return answer["result"]

    server = subprocess.Popen(
        command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
    )
    try:
        hello = ask(
            1,
            "initialize",
            {
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": {"name": "probe", "version": "0"},
            },
        )
        ask(None, "notifications/initialized", {})
        names, cursor = [], None
        while True:
            page = ask(2, "tools/list", {"cursor": cursor} if cursor else {})
            names += [tool["name"] for tool in page["tools"]]
            cursor = page.get("nextCursor")
            if not cursor:
                break
        answer = ask(3, "tools/call", {"name": "formats", "arguments": {}})
    finally:
        server.stdin.close()
        try:
            server.wait(30)
        except subprocess.TimeoutExpired:
            server.kill()
    if not names or (tools is not None and len(names) != tools):
        raise SystemExit(f"{len(names)} tools listed, {tools or 'some'} expected")
    if answer.get("isError") or not answer.get("content"):
        raise SystemExit(f"formats: {answer}")
    print(f"{hello['serverInfo']['name']}: {len(names)} tools")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--tools", type=int)
    parser.add_argument("command", nargs="+")
    args = parser.parse_args()
    sys.exit(probe(args.command, args.tools))
