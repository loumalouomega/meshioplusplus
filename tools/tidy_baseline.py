#!/usr/bin/env python3
"""Merge ``tidy_report.py`` batch reports into per-family baselines (roadmap 3.5.1).

    tidy_baseline.py REPORT.json [REPORT.json ...] [--out tools/tidy]

Each report is a ``tidy_report.py`` JSON (a full run or one ``--file`` batch).  Findings
are deduplicated by ``(file, line, column, check)``, restricted to the checks enabled in
``.clang-tidy`` and written to ``<out>/<family>.json`` (``bugprone``, ``cert``, ...) as
sorted ``{file, line, check, message}`` records.  ``tidy_report.py --baseline`` reads
these files; its comparison ignores line numbers.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIELDS = ("file", "line", "check", "message")


def enabled_checks(tool: str = "clang-tidy") -> set[str]:
    out = subprocess.check_output(
        [tool, "--list-checks", "--config-file", str(ROOT / ".clang-tidy")],
        text=True,
        cwd=ROOT,
    )
    return {
        line.strip() for line in out.splitlines() if "-" in line and ":" not in line
    }


def merge(reports: list[pathlib.Path], enabled: set[str]) -> dict[str, list[dict]]:
    seen: dict[tuple, dict] = {}
    for path in reports:
        report = json.loads(path.read_text(encoding="utf-8"))
        if not report.get("complete"):
            raise SystemExit(f"{path}: incomplete report")
        for diag in report["diagnostics"]:
            if diag["check"] not in enabled:
                continue
            key = (diag["file"], diag["line"], diag["column"], diag["check"])
            seen.setdefault(key, {f: diag[f] for f in FIELDS})
    # A clean family keeps its (empty) file: CI passes every file as a baseline.
    families: dict[str, list[dict]] = {c.split("-", 1)[0]: [] for c in enabled}
    for key in sorted(seen):
        families.setdefault(key[3].split("-", 1)[0], []).append(seen[key])
    return families


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reports", nargs="+", type=pathlib.Path)
    parser.add_argument("--out", type=pathlib.Path, default=ROOT / "tools" / "tidy")
    args = parser.parse_args(argv)
    families = merge(args.reports, enabled_checks())
    args.out.mkdir(parents=True, exist_ok=True)
    for old in args.out.glob("*.json"):
        old.unlink()
    for name, diags in sorted(families.items()):
        # One record per line keeps baseline diffs reviewable.
        rows = "".join(
            json.dumps(d, separators=(",", ":")) + ",\n" for d in diags
        ).removesuffix(",\n")
        rows = f"\n{rows}\n" if rows else ""
        (args.out / f"{name}.json").write_text(
            f'{{"schema_version":1,"family":"{name}","diagnostics":[{rows}]}}\n',
            encoding="utf-8",
        )
        print(f"{name}: {len(diags)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
