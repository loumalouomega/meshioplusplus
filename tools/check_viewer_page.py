#!/usr/bin/env python3
"""Check that the viewer builds committed for the Python wheel are not stale.

``viewer.html`` (the offline page) and ``widget.js`` (the Jupyter widget) in
``src/python/meshioplusplus/_viewer_assets/`` are ``src/viewer`` built into one
file each and committed, because a wheel is built without npm. The build writes
into them what they were built from (``src/viewer/tools/stamp-sources.mjs``): the
SHA-256 of each source in the bundle and the version of each npm package. This script compares that list with the sources and
with ``src/viewer/package-lock.json``. It needs neither npm nor a build, so the
``lint`` job runs it.

Usage: ``python tools/check_viewer_page.py [built file ...]``.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VIEWER = ROOT / "src" / "viewer"
ASSETS = ROOT / "src" / "python" / "meshioplusplus" / "_viewer_assets"
PAGE = ASSETS / "viewer.html"
WIDGET = ASSETS / "widget.js"

STAMP = re.compile(
    r'<script type="application/json" id="viewer-built-from">(.*?)</script>'
    r"|\A/\*! viewer-built-from (.*?) \*/$",
    re.S | re.M,
)
REBUILD = (
    "The committed viewer builds are stale. Build them again:\n"
    "  cd src/viewer && npm ci && npm run build:embed && npm run build:widget\n"
    "  cp dist-embed/index.html ../python/meshioplusplus/_viewer_assets/viewer.html\n"
    "  cp dist-widget/widget.js ../python/meshioplusplus/_viewer_assets/widget.js"
)


def sha256(path):
    """Of the text with LF line endings, as the build hashes it."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def problems(page, viewer=VIEWER):
    """What the page was built from and the tree no longer has, as messages."""
    found = STAMP.search(page.read_text(encoding="utf-8"))
    if not found:
        return [f"{page.name} does not say what it was built from"]
    built = json.loads(found.group(1) or found.group(2))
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
    stale = False
    for page in [Path(arg) for arg in args] or [PAGE, WIDGET]:
        found = problems(page)
        for line in found:
            print(f"{page.name}: {line}")
        if found:
            stale = True
        else:
            print(f"{page.name} is current")
    if stale:
        print(REBUILD)
    return int(stale)


if __name__ == "__main__":
    sys.exit(main())
