"""Ask a hosted MCP server to convert a mesh, as a client with no files there does.

``python tests/mcp_hosted_probe.py http://127.0.0.1:8765 [TOKEN]``, standard library
only: ``ci.yml`` runs it against the container.
"""

import json
import sys
import urllib.request

STL = b"""solid t
facet normal 0 0 1
outer loop
vertex 0 0 0
vertex 1 0 0
vertex 0 1 0
endloop
endfacet
endsolid t
"""


def main(url, token=""):
    headers = {
        "Accept": "application/json, text/event-stream",
        "Content-Type": "application/json",
        "MCP-Protocol-Version": "2025-06-18",
        "Authorization": f"Bearer {token}",
    }

    def call(tool, **arguments):
        params = {"name": tool, "arguments": arguments}
        body = {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": params}
        request = urllib.request.Request(
            url + "/mcp", json.dumps(body).encode(), headers
        )
        with urllib.request.urlopen(request, timeout=120) as answer:
            result = json.load(answer)["result"]
        report = json.loads(result["content"][-1]["text"])
        if "error" in report:
            sys.exit(f"{tool}: {report['error']}")
        return report

    space = call("workspace_open")["workspace"]
    link = call("upload", workspace=space, path="in.stl")["upload_url"]
    put = urllib.request.Request(link, STL, method="PUT")
    urllib.request.urlopen(put, timeout=60).close()
    call("convert", workspace=space, input_path="in.stl", output_path="out.vtu")
    link = call("download", workspace=space, path="out.vtu")["download_url"]
    with urllib.request.urlopen(link, timeout=60) as answer:
        if b"<VTKFile" not in answer.read():
            sys.exit("the mesh that came back is not the one asked for")
    call("workspace_close", workspace=space)
    print("ok: a mesh went in, was converted and came back")


if __name__ == "__main__":
    main(*sys.argv[1:])
