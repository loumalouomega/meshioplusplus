#!/usr/bin/env python3
"""Where the C++ compile time goes: a summary of Clang's ``-ftime-trace`` files.

Configure with Clang and the flag, build, then point the script at the tree::

    CC=clang CXX=clang++ CXXFLAGS=-ftime-trace cmake -S . -B /tmp/trace -G Ninja ...
    cmake --build /tmp/trace
    python3 tools/time_trace_report.py /tmp/trace

Three tables: the slowest translation units, the headers and the template
families that cost the most over all of them. A header's time includes the
headers it pulls in, and an instantiation's the ones it triggers, so the rows of
one table overlap and do not add up.
"""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path


def family(name):
    """``std::vector<int>::resize`` -> ``std::vector<>::resize``."""
    while True:
        shorter = re.sub(r"<[^<>]+>", "\0", name)
        if shorter == name:
            return name.replace("\0", "<>")
        name = shorter


def short_path(path, root):
    path = re.sub(r".*/(include/c\+\+/\d+/|lib/[\w.-]+/\d+/include/)", "", path)
    path = str(Path(path)) if not path.startswith("/") else path
    return path.replace(f"{root}/", "").replace("/usr/include/", "")


def read_trace(path):
    """The unit's seconds, and its (kind, name) -> (seconds, count)."""
    events = json.loads(path.read_text(errors="replace")).get("traceEvents", [])
    total = 0.0
    parts = defaultdict(lambda: [0.0, 0])
    sources = []
    for event in events:
        name = event.get("name", "")
        seconds = event.get("dur", 0) / 1e6
        if name == "ExecuteCompiler":
            total = seconds
        elif name in ("InstantiateFunction", "InstantiateClass"):
            entry = parts["template", family(event["args"]["detail"])]
            entry[0] += seconds
            entry[1] += 1
        elif name == "Source" and event.get("ph") in ("X", "b", "e"):
            sources.append((event, seconds))
    # Clang 17 and later write a source as a begin and an end event of one id.
    begun = {}
    for event, seconds in sources:
        detail = event.get("args", {}).get("detail")
        if event["ph"] == "b":
            begun.setdefault(event["id"], []).append((detail, event["ts"]))
            continue
        if event["ph"] == "e":
            detail, start = begun[event["id"]].pop()
            seconds = (event["ts"] - start) / 1e6
        entry = parts["header", detail]
        entry[0] += seconds
        entry[1] += 1
    return total, parts


def print_table(title, rows, top):
    print(f"\n| {title} | Seconds | Units or uses |\n| --- | --- | --- |")
    for name, (seconds, count) in sorted(rows.items(), key=lambda r: -r[1][0])[:top]:
        print(f"| `{name}` | {seconds:.1f} | {count} |")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("build_dir", type=Path)
    parser.add_argument("--top", type=int, default=15)
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parent.parent
    units, headers, templates = {}, {}, {}
    for path in sorted(args.build_dir.rglob("*.json")):
        if not path.with_suffix(".o").exists():
            continue  # not a trace: compile_commands.json and the like
        total, parts = read_trace(path)
        name = str(path.relative_to(args.build_dir)).split(".dir/", 1)[-1]
        name = name.removesuffix(".json")
        units[name] = (total, 1)
        for (kind, detail), (seconds, count) in parts.items():
            table = headers if kind == "header" else templates
            detail = short_path(detail, root) if kind == "header" else detail
            entry = table.setdefault(detail, [0.0, 0])
            entry[0] += seconds
            entry[1] += count
    if not units:
        print(f"no -ftime-trace files under {args.build_dir}", file=sys.stderr)
        return 1
    print(
        f"{len(units)} units, {sum(t for t, _ in units.values()):.0f} s of compiler time"
    )
    print_table("Unit", units, args.top)
    print_table("Header", headers, args.top)
    print_table("Template", templates, args.top)
    return 0


if __name__ == "__main__":
    sys.exit(main())
