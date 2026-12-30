#!/usr/bin/env python3
"""Check that the viewer page committed for the Python wheel is not stale.

``src/python/meshioplusplus/_viewer_assets/viewer.html`` is ``src/viewer`` built
into one file and committed, because a wheel is built without npm. The build
writes into the page what it was built from (``stampSources`` in
``src/viewer/vite.config.mjs``): the SHA-256 of each source in the bundle and the
version of each npm package. This script compares that list with the sources and
with ``src/viewer/package-lock.json``. It needs neither npm nor a build, so the
``lint`` job runs it.

Usage: ``python tools/check_viewer_page.py [page]``.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VIEWER = ROOT / "src" / "viewer"
PAGE = ROOT / "src" / "python" / "meshioplusplus" / "_viewer_assets" / "viewer.html"

STAMP = re.compile(
    r'<script type="application/json" id="viewer-built-from">(.*?)</script>', re.S
)
REBUILD = (
    "The committed viewer page is stale. Build it again:\n"
    "  cd src/viewer && npm ci && npm run build:embed\n"
    "  cp dist-embed/index.html ../python/meshioplusplus/_viewer_assets/viewer.html"
)


def sha256(path):
    """Of the text with LF line endings, as the build hashes it."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def problems(page, viewer=VIEWER):
    """What the page was built from and the tree no longer has, as messages."""
    found = STAMP.search(page.read_text(encoding="utf-8"))
    if not found:
        return [f"{page.name} does not say what it was built from"]
    built = json.loads(found.group(1))
    out = []
    for name, digest in built["files"].items():
        path = viewer / name
        if not path.is_file():
            out.append(f"{name} is gone")
        elif sha256(path) != digest:
            out.append(f"{name} has changed")
    lock = json.loads((viewer / "package-lock.json").read_text(encoding="utf-8"))
    for name, version in built["packages"].items():
        now = lock["packages"].get(name, {}).get("version")
        if now != version:
            package = name.rpartition("node_modules/")[2]
            out.append(f"{package} is {now or 'gone'} in the lock file, not {version}")
    return out


def main(argv=None):
    args = sys.argv[1:] if argv is None else argv
    page = Path(args[0]) if args else PAGE
    found = problems(page)
    for line in found:
        print(line)
    if found:
        print(REBUILD)
        return 1
    print(f"{page.name} is current")
    return 0


if __name__ == "__main__":
    sys.exit(main())
