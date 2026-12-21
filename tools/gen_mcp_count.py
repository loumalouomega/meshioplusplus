#!/usr/bin/env python3
"""Verify the MCP tool count in README.md and summarize tool annotations.

Implements roadmap 4.18.8: reads ``TOOL_REGISTRY`` in
``src/python/meshioplusplus/mcp/_tools.py`` via AST (no compiled ``_core``
import required) and checks that ``README.md`` states the exact number of
registered tools instead of a stale hand-typed count.

    python tools/gen_mcp_count.py            # print count & rewrite README.md
    python tools/gen_mcp_count.py --check    # exit 1 if README.md is stale
"""

from __future__ import annotations

import argparse
import ast
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
TOOLS_PY = ROOT / "src" / "python" / "meshioplusplus" / "mcp" / "_tools.py"
README_MD = ROOT / "README.md"
_COUNT_RE = re.compile(r"drives the \d+ tools itself")


def count_registry_tools(path: pathlib.Path = TOOLS_PY) -> int:
    """Count entries in ``TOOL_REGISTRY`` using the Python AST."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "TOOL_REGISTRY" for t in node.targets
        ):
            if isinstance(node.value, ast.Call) and node.value.args:
                arg = node.value.args[0]
                if isinstance(arg, (ast.List, ast.Tuple)):
                    return len(arg.elts)
    raise RuntimeError(f"TOOL_REGISTRY not found in {path}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true", help="fail if README is stale")
    args = parser.parse_args(argv)

    count = count_registry_tools()
    text = README_MD.read_text(encoding="utf-8")
    wanted = f"drives the {count} tools itself"
    m = _COUNT_RE.search(text)
    if m is None:
        print(
            f"Expected pattern {_COUNT_RE.pattern!r} not found in README.md",
            file=sys.stderr,
        )
        return 1
    if m.group(0) == wanted:
        print(f"MCP tool count OK: {count}")
        return 0
    if args.check:
        print(
            f"README.md says {m.group(0)!r}, but TOOL_REGISTRY has {count} tools; "
            "run python tools/gen_mcp_count.py",
            file=sys.stderr,
        )
        return 1
    README_MD.write_text(_COUNT_RE.sub(wanted, text, count=1), encoding="utf-8")
    print(f"Updated README.md to {count} tools")
    return 0


if __name__ == "__main__":
    sys.exit(main())
