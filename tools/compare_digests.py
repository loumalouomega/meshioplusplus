#!/usr/bin/env python3
#  License:         MIT License
#                   SPDX-License-Identifier: MIT
#                   meshio++ default license: LICENSE
"""Compare two platforms' ``meshioplusplus_bench_ops --hash --canonical`` runs.

    meshioplusplus_bench_ops --tier S --runs 1 --hash --canonical [--dump DIR] > a.csv
    python3 tools/compare_digests.py a.csv b.csv [--dumps DIR_A DIR_B] [--allow FILE]

Every row both runs have is equal or not. With the directories of ``--dump`` each
differing row is measured: the largest distance between two numbers of its arrays,
in units in the last place and relative to the array's largest magnitude, or
``structure`` when anything else differs (a count, a connectivity, a label).
``--allow`` names a file of rows that may differ (one per line, ``#`` comments); a
differing row it lacks is an error, and one it has that is equal is reported. See
doc/benchmarks.md, "Across architectures".
"""

import argparse
import csv
import pathlib
import struct
import sys


def digests(path):
    with open(path, encoding="utf-8") as f:
        rows = csv.DictReader(line for line in f if not line.startswith("#"))
        return {(r["op"], r["cells"]): r["digest"] for r in rows if r.get("digest")}


def records(path):
    """``(kind, bytes)`` of every record of a dump."""
    data = pathlib.Path(path).read_bytes()
    out, at = [], 0
    while at < len(data):
        kind, size = struct.unpack_from("<BQ", data, at)
        at += 9
        out.append((kind, data[at : at + size]))
        at += size
    return out


def ordered(value):
    """A double's place among the doubles, so that neighbours differ by one."""
    (bits,) = struct.unpack("<q", struct.pack("<d", value))
    return bits if bits >= 0 else -(bits & 0x7FFFFFFFFFFFFFFF)


def distance(path_a, path_b):
    """``(ulps, relative)`` of the furthest numbers, or ``None`` for another structure."""
    a, b = records(path_a), records(path_b)
    if [(kind, len(data)) for kind, data in a] != [
        (kind, len(data)) for kind, data in b
    ]:
        return None
    ulps, relative = 0, 0.0
    for (kind, x), (_, y) in zip(a, b):
        if x == y:
            continue
        if kind != 1:
            return None
        xs, ys = (struct.unpack(f"<{len(v) // 8}d", v) for v in (x, y))
        scale = max((abs(v) for v in xs if v - v == 0), default=0.0)
        for u, v in zip(xs, ys):
            if u == v or (u != u and v != v):
                continue
            if u - u != 0 or v - v != 0:  # one of them is not finite
                return None
            ulps = max(ulps, abs(ordered(u) - ordered(v)))
            relative = max(relative, abs(u - v) / scale if scale else 0.0)
    return ulps, relative


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("a")
    parser.add_argument("b")
    parser.add_argument("--dumps", nargs=2, metavar=("DIR_A", "DIR_B"))
    parser.add_argument("--allow")
    args = parser.parse_args(argv)

    a, b = digests(args.a), digests(args.b)
    both = [key for key in a if key in b]
    different = [key for key in both if a[key] != b[key]]
    print(
        f"{len(both)} rows in both, {len(both) - len(different)} equal, "
        f"{len(different)} different"
    )
    for name, x, y in ((args.a, a, b), (args.b, b, a)):
        only = sorted(op for op, cells in x if (op, cells) not in y)
        if only:
            print(f"only in {name}: {' '.join(only)}")
    if not both:
        print("error: nothing to compare")
        return 1
    for op, cells in different:
        line = f"  {op}"
        if args.dumps:
            paths = [pathlib.Path(d) / f"{op}_{cells}.bin" for d in args.dumps]
            far = distance(*paths) if all(p.exists() for p in paths) else None
            line += (
                f": {far[0]} ulp, {far[1]:.1e} of the array's largest"
                if far
                else ": structure"
            )
        print(line)
    if not args.allow:
        return 0
    with open(args.allow, encoding="utf-8") as f:
        allowed = {line.split("#")[0].strip() for line in f} - {""}
    names = {op for op, _ in different}
    for op in sorted((allowed & {key[0] for key in both}) - names):
        print(f"note: {op} is allowed to differ and is equal")
    for op in sorted(names - allowed):
        print(f"error: {op} differs and is not in {args.allow}")
    return 1 if names - allowed else 0


if __name__ == "__main__":
    sys.exit(main())
