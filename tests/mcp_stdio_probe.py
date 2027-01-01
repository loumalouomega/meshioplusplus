"""Start an MCP server from the command line given, over stdio, and check that it
answers ``initialize`` and lists tools (standalone: no pytest, no SDK).

    python tests/mcp_stdio_probe.py [--tools N] [--meshes] -- docker run --rm -i IMAGE

``--tools`` is the number of tools it must list; without it, any. ``--meshes``
also makes a sphere, clips it and reads the result's summary, all below the
server's root, and checks that a path outside the root is refused.
"""

import argparse
import json
import subprocess
import sys


def probe(command, tools=None, meshes=False):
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

    def call(name, fails=False, **arguments):
        result = ask(4, "tools/call", {"name": name, "arguments": arguments})
        text = "".join(part.get("text", "") for part in result["content"])
        if bool(result.get("isError")) != fails:
            raise SystemExit(f"{name}: {text}")
        return text if fails else json.loads(text)

    def use_meshes():
        ball = call("icosa_sphere", output_path="ball.vtu", subdivisions=2)
        call(
            "clip",
            input_path="ball.vtu",
            output_path="half.vtu",
            origin=[0.0, 0.0, 0.1],
            normal=[0.0, 0.0, 1.0],
        )
        half = call("info", input_path="half.vtu")
        if not 0 < half["num_points"] < ball["num_points"]:
            raise SystemExit(f"clip kept {half['num_points']} of {ball['num_points']}")
        call("info", fails=True, input_path="../ball.vtu")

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
        if meshes:
            use_meshes()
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
    parser.add_argument("--meshes", action="store_true")
    parser.add_argument("command", nargs="+")
    args = parser.parse_args()
    sys.exit(probe(args.command, args.tools, args.meshes))
