#!/usr/bin/env python3
"""Differential replay of a fuzz corpus through C++ _core and Python twins (roadmap 3.12.2).

For each input file in a format's corpus directory, reads it once through the
C++ core (``MESHIOPLUSPLUS_STRICT_CORE=1``) and once through the format's
pure-Python twin, reporting inputs where one reads and the other raises or where
the point/cell counts disagree.

Usage:
    python tools/fuzz/diff_engines.py --format off --corpus path/to/corpus
"""

from __future__ import annotations

import argparse
import importlib
import os
import pathlib
import sys


def _read_python_twin(fmt: str, path: pathlib.Path):
    mod = importlib.import_module(f"meshioplusplus.{fmt}._{fmt}")
    return mod.read(str(path))


def _read_core(fmt: str, path: pathlib.Path):
    import meshioplusplus as mio

    old = os.environ.get("MESHIOPLUSPLUS_STRICT_CORE")
    os.environ["MESHIOPLUSPLUS_STRICT_CORE"] = "1"
    try:
        return mio.read(str(path), file_format=fmt)
    finally:
        if old is None:
            os.environ.pop("MESHIOPLUSPLUS_STRICT_CORE", None)
        else:
            os.environ["MESHIOPLUSPLUS_STRICT_CORE"] = old


def diff_corpus(fmt: str, corpus_dir: pathlib.Path, limit: int = 0) -> list[str]:
    findings: list[str] = []
    files = sorted(p for p in corpus_dir.iterdir() if p.is_file())
    if limit > 0:
        files = files[:limit]

    for path in files:
        core_mesh = None
        py_mesh = None
        core_err = None
        py_err = None

        try:
            core_mesh = _read_core(fmt, path)
        except Exception as exc:
            core_err = f"{type(exc).__name__}: {exc}"

        try:
            py_mesh = _read_python_twin(fmt, path)
        except Exception as exc:
            py_err = f"{type(exc).__name__}: {exc}"

        if (core_err is None) != (py_err is None):
            findings.append(
                f"{path.name}: accept mismatch (core={core_err or 'OK'}, py={py_err or 'OK'})"
            )
        elif core_mesh is not None and py_mesh is not None:
            c_pts = len(core_mesh.points)
            p_pts = len(py_mesh.points)
            c_cells = sum(len(b.data) for b in core_mesh.cells)
            p_cells = sum(len(b.data) for b in py_mesh.cells)
            if c_pts != p_pts or c_cells != p_cells:
                findings.append(
                    f"{path.name}: count mismatch (core=({c_pts} pts, {c_cells} cells), "
                    f"py=({p_pts} pts, {p_cells} cells))"
                )
    return findings


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--format", required=True, help="Format name (e.g. off, stl, medit)."
    )
    parser.add_argument(
        "--corpus", required=True, type=pathlib.Path, help="Corpus directory."
    )
    parser.add_argument(
        "--limit", type=int, default=0, help="Max files to replay (0 = all)."
    )
    args = parser.parse_args(argv)

    if not args.corpus.is_dir():
        print(
            f"diff_engines: corpus directory not found: {args.corpus}", file=sys.stderr
        )
        return 2

    findings = diff_corpus(args.format, args.corpus, limit=args.limit)
    for line in findings:
        print(f"FINDING [{args.format}]: {line}")
    print(f"diff_engines [{args.format}]: {len(findings)} finding(s).")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
