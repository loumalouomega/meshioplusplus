#!/usr/bin/env python3
"""Name the MIT licence by its SPDX tag in the banner of every installed header.

The installed headers (``src/cpp/include/meshioplusplus/`` and the C API's
``bindings/c/include/meshioplusplus/``) travel without the repository: through ``cmake --install``, the wheels' ``lib`` directory and the
package managers. ``REUSE.toml`` covers the tree, not a header copied out of it,
so each one names its licence itself. The line goes under ``License:`` in the
banner, where the banner of a new file has it already; a file without the banner
gets the whole of it.

Usage: ``python tools/add_spdx_headers.py [--check]``. The script is idempotent;
``--check`` writes nothing and exits 1 when a header lacks the line (the ``lint``
job of ``ci.yml``).
"""

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HEADERS = ROOT / "src" / "cpp" / "include" / "meshioplusplus"
C_HEADERS = ROOT / "bindings" / "c" / "include" / "meshioplusplus"

TAG = "SPDX-License-" "Identifier:"  # split, or `reuse lint` reads this line as a tag
# "//" in the C++ headers, " *" in the C one.
LICENSE_LINE = re.compile(r"^(//| \*)  License:         MIT License\n", re.M)
# How far into a file the line counts as part of its banner.
BANNER_LINES = 20


def has_spdx(text):
    return any(TAG in line for line in text.split("\n", BANNER_LINES)[:BANNER_LINES])


def banner():
    """The banner every source file starts with, from the header that is its home."""
    lines = (HEADERS / "abi_version.hpp").read_text(encoding="utf-8").splitlines(True)
    end = next(i for i, line in enumerate(lines) if not line.startswith("//"))
    return with_spdx("".join(lines[:end]))


def with_spdx(text):
    """Return ``text`` with the SPDX line in its banner; unchanged if it has one."""
    if has_spdx(text):
        return text
    found = LICENSE_LINE.search(text)
    if found and text.count("\n", 0, found.start()) < BANNER_LINES:
        line = f"{found.group(1)}                   {TAG} MIT\n"
        return text[: found.end()] + line + text[found.end() :]
    return banner() + text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--check",
        action="store_true",
        help="write nothing; exit 1 if a header has no SPDX line",
    )
    ap.add_argument(
        "paths",
        nargs="*",
        type=Path,
        help="headers to handle (default: every installed header)",
    )
    args = ap.parse_args(argv)
    paths = args.paths or [
        *sorted(HEADERS.rglob("*.hpp")),
        *sorted(C_HEADERS.glob("*.h")),
    ]
    missing = 0
    for path in paths:
        text = path.read_text(encoding="utf-8")
        if has_spdx(text):
            continue
        missing += 1
        if args.check:
            print(f"{path}: no {TAG} line")
        else:
            path.write_text(with_spdx(text), encoding="utf-8")
    if args.check and missing:
        print("Run: python tools/add_spdx_headers.py")
        return 1
    print(f"{len(paths)} headers, {missing} {'missing' if args.check else 'changed'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
