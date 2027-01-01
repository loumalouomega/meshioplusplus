#!/usr/bin/env python3
"""Measure what this repository still holds of meshio and of meshlane (roadmap 14.2.2).

    python tools/measure_inheritance.py [--meshio DIR] [--meshlane DIR] [--out FILE]

The comparison is by content, not by history: the releases on PyPI are downloaded (or
read from extracted sdists), each of their
Python files is paired with the file at the same place here, and a line counts as
inherited when ``difflib`` aligns it with an equal one. Of meshlane, itself a fork of
meshio, only the lines meshio does not have are counted. A short line (``return
out``) can align by chance, so the counts are upper bounds. Lines are compared without
indentation, comments or the package's own name; blank lines do not count. Test meshes are compared by
SHA-256, which a Git LFS pointer also carries.
"""

from __future__ import annotations

import argparse
import difflib
import hashlib
import pathlib
import re
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
PACKAGE = ROOT / "src" / "python" / "meshioplusplus"
TESTS = ROOT / "tests" / "python"
VERSION = "5.3.5"
MESHLANE_VERSION = "5.6.0"

# Our place of an upstream file that moved.
MOVED = {
    "_cli/_helpers.py": "_cli/_common.py",
}


def lines_of(path):
    """The lines that count: stripped, without comments, `meshio` for our name."""
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = re.sub(r"\s+#.*$", "", line.strip())
        line = re.sub(r"\b(meshioplusplus|meshlane)\b", "meshio", line)
        if line and not line.startswith("#"):
            out.append(line)
    return out


def kept(theirs, ours):
    """The indices of the lines of `theirs` that have an equal, in order, in `ours`."""
    matcher = difflib.SequenceMatcher(None, theirs, ours, autojunk=False)
    return {
        block.a + k
        for block in matcher.get_matching_blocks()
        for k in range(block.size)
    }


def group_of(relative):
    parts = relative.parts
    if len(parts) == 1:
        return "mesh model, dispatch and helpers"
    return "command line" if parts[0] == "_cli" else parts[0]


def candidates(relative, ours):
    """Where an upstream file may be now: the same path, or its package's files."""
    same = ours / MOVED.get(relative.as_posix(), relative.as_posix())
    if same.exists():
        return [same]
    return sorted(same.parent.glob("*.py")) if len(relative.parts) > 1 else []


def measure(theirs_root, ours_root, before_root=None):
    """{group: [upstream lines, lines kept, lines of our files]}; with `before_root`,
    only the lines that the file at the same place there does not have."""
    rows, files = {}, {}
    for path in sorted(theirs_root.rglob("*.py")):
        relative = path.relative_to(theirs_root)
        theirs = lines_of(path)
        if not theirs:
            continue
        old = set()
        if before_root is not None and (before_root / relative).exists():
            old = kept(theirs, lines_of(before_root / relative))
        row = rows.setdefault(group_of(relative), [0, 0, 0])
        row[0] += len(theirs) - len(old)
        best = (0, None)
        for other in candidates(relative, ours_root):
            ours = lines_of(other)
            same = len(kept(theirs, ours) - old)
            best = max(best, (same, other), key=lambda item: item[0])
        if best[1] is not None:
            row[1] += best[0]
            files.setdefault(group_of(relative), set()).add(best[1])
    for group, paths in files.items():
        rows[group][2] = sum(len(lines_of(path)) for path in paths)
    return rows


def digest(path):
    """The SHA-256 of a file's content, or the one its Git LFS pointer names."""
    data = path.read_bytes()
    if data.startswith(b"version https://git-lfs"):
        return re.search(rb"oid sha256:([0-9a-f]{64})", data).group(1).decode()
    return hashlib.sha256(data).hexdigest()


def meshes(theirs_root, ours_root):
    """(upstream's mesh files, how many are here with the same content, ours)"""
    ours = [p for p in ours_root.rglob("*") if p.is_file()]
    known = {digest(p) for p in ours}
    theirs = [p for p in theirs_root.rglob("*") if p.is_file()]
    return len(theirs), sum(digest(p) in known for p in theirs), len(ours)


def count(root, *patterns):
    return sum(
        len(lines_of(p))
        for pattern in patterns
        for p in root.rglob(pattern)
        if "__pycache__" not in p.parts
    )


def percent(part, whole):
    return f"{100 * part / whole:.0f} %" if whole else "—"


def render(sdist, meshlane):
    code = measure(sdist / "src" / "meshio", PACKAGE)
    tests = measure(sdist / "tests", TESTS)
    theirs = [sum(row[i] for row in code.values()) for i in range(3)]
    test_row = [sum(row[i] for row in tests.values()) for i in range(3)]
    lane = measure(meshlane / "src" / "meshlane", PACKAGE, sdist / "src" / "meshio")
    lane = {name: row for name, row in lane.items() if row[1] >= 10}
    package_lines = count(PACKAGE, "*.py")
    test_lines = count(TESTS, "*.py")
    n_theirs, n_same, n_ours = meshes(sdist / "tests" / "meshes", TESTS / "meshes")
    out = [
        "# What comes from meshio",
        "",
        "Written by `python tools/measure_inheritance.py`; its docstring says how a "
        "line is counted. Edit the script, not this file.",
        "",
        f"Against meshio {VERSION}, the release this project stays compatible with. "
        "Lines are Python lines without blanks and comments.",
        "",
        "| | meshio's | still here | of this project's |",
        "| --- | ---: | ---: | ---: |",
        f"| Python package | {theirs[0]:,} | {theirs[1]:,} "
        f"({percent(theirs[1], theirs[0])}) | {package_lines:,} "
        f"({percent(theirs[1], package_lines)} inherited) |",
        f"| Python tests | {test_row[0]:,} | {test_row[1]:,} "
        f"({percent(test_row[1], test_row[0])}) | {test_lines:,} "
        f"({percent(test_row[1], test_lines)} inherited) |",
        f"| Test meshes, files with the same content | {n_theirs:,} | {n_same:,} "
        f"({percent(n_same, n_theirs)}) | {n_ours:,} |",
        "",
        "The C++ core, the bindings of the other languages, the native command line, "
        "the browser viewer and the desktop application have no counterpart in "
        "meshio, which is pure Python; a C++ reader ported from a Python one that "
        "began as meshio's inherits its knowledge of the format and is credited "
        "through that row.",
        "",
        "## By part",
        "",
        "The share is of meshio's lines; the last column is the size of the files "
        "here that hold them.",
        "",
        "| Part of meshio | its lines | still here | share | our files |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    order = sorted(code.items(), key=lambda item: (-item[1][1] / item[1][0], item[0]))
    for name, (total, same, ours) in order:
        out.append(
            f"| {name} | {total:,} | {same:,} | {percent(same, total)} | {ours:,} |"
        )
    out += [
        "",
        "## From meshlane",
        "",
        f"What [meshlane](https://pypi.org/project/meshlane/) {MESHLANE_VERSION}, "
        "Simvia's fork of meshio, added to meshio's files, and how much of it is here. "
        "Parts with fewer than ten such lines are left out. `CITATION.cff` and "
        "`CHANGELOG.md` credit each change taken from it.",
        "",
        "| Part of meshlane | lines it added | here | our files |",
        "| --- | ---: | ---: | ---: |",
    ]
    for name, (total, same, ours) in sorted(lane.items(), key=lambda i: -i[1][1]):
        out.append(f"| {name} | {total:,} | {same:,} | {ours:,} |")
    total = [sum(row[i] for row in lane.values()) for i in range(2)]
    out.append(f"| **together** | {total[0]:,} | {total[1]:,} | |")
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    for name in ("meshio", "meshlane"):
        parser.add_argument(
            f"--{name}", type=pathlib.Path, help=f"{name}'s extracted sdist"
        )
    parser.add_argument(
        "--out", type=pathlib.Path, default=ROOT / "paper" / "INHERITED.md"
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folders = []
        for name, version in (("meshio", VERSION), ("meshlane", MESHLANE_VERSION)):
            folder = getattr(args, name)
            if folder is None:
                from run_upstream_meshio_tests import download_sdist

                folder = pathlib.Path(tmp) / name
                folder.mkdir()
                folder = download_sdist(folder, version, name)
            folders.append(folder)
        args.out.write_text(render(*folders), encoding="utf-8")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
