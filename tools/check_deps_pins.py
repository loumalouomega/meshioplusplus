#!/usr/bin/env python3
"""Compare pinned C/C++ dependency versions in build/deps-pins.sh against upstream releases.

Usage:
    python tools/check_deps_pins.py [--markdown] [--fail-on-outdated]
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import sys
import urllib.error
import urllib.request

REPO = pathlib.Path(__file__).resolve().parents[1]
PINS_FILE = REPO / "build" / "deps-pins.sh"

# Mapping from *_VERSION key in build/deps-pins.sh to upstream GitHub owner/repo.
UPSTREAM_REPOS: dict[str, str] = {
    "HDF5_VERSION": "HDFGroup/hdf5",
    "NETCDF_VERSION": "Unidata/netcdf-c",
    "CGNS_VERSION": "CGNS/CGNS",
    "ZSTD_VERSION": "facebook/zstd",
    "LZ4_VERSION": "lz4/lz4",
    "KAHIP_VERSION": "KaHIP/KaHIP",
    "NETGEN_VERSION": "NGSolve/netgen",
    "MMG_VERSION": "MmgTools/mmg",
    "MANIFOLD_VERSION": "elalish/manifold",
    "OPENVDB_VERSION": "AcademySoftwareFoundation/openvdb",
    "BLOSC_VERSION": "Blosc/c-blosc",
    "ONETBB_VERSION": "uxlfoundation/oneTBB",
    "ZLIB_VERSION": "madler/zlib",
}

_ASSIGN_RE = re.compile(r'^([A-Z0-9_]+)="([^"]*)"')


def parse_pins(path: pathlib.Path = PINS_FILE) -> dict[str, str]:
    pins: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = _ASSIGN_RE.match(line.strip())
        if m:
            pins[m.group(1)] = m.group(2)
    return pins


def normalize_tag(tag: str) -> str:
    s = tag.strip()
    for prefix in ("hdf5_", "hdf5-", "v", "V", "release-"):
        if s.startswith(prefix):
            s = s[len(prefix) :]
            break
    return s.replace("_", ".")


def fetch_latest_release(repo: str, token: str | None = None) -> str | None:
    url = f"https://api.github.com/repos/{repo}/releases/latest"
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "meshioplusplus-deps-pins-check",
    }
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            tag = data.get("tag_name")
            return str(tag) if tag else None
    except (urllib.error.URLError, TimeoutError, ValueError):
        return None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--markdown", action="store_true", help="Emit a Markdown summary table."
    )
    parser.add_argument(
        "--fail-on-outdated",
        action="store_true",
        help="Exit 1 if any tracked pin is behind upstream's latest release.",
    )
    args = parser.parse_args(argv)

    pins = parse_pins()
    token = os.environ.get("GITHUB_TOKEN") or os.environ.get("GH_TOKEN")
    rows: list[tuple[str, str, str, str, str]] = []
    outdated = 0

    for key, repo in UPSTREAM_REPOS.items():
        pinned = pins.get(key, "")
        latest_raw = fetch_latest_release(repo, token=token)
        if latest_raw is None:
            status = "lookup-failed"
            latest_norm = "?"
        else:
            latest_norm = normalize_tag(latest_raw)
            if latest_norm == normalize_tag(pinned):
                status = "up-to-date"
            else:
                status = "outdated"
                outdated += 1
        rows.append((key, repo, pinned, latest_norm, status))

    if args.markdown:
        print("| Pin | Upstream | Pinned | Latest | Status |")
        print("| --- | --- | --- | --- | --- |")
        for key, repo, pinned, latest, status in rows:
            print(f"| `{key}` | `{repo}` | `{pinned}` | `{latest}` | {status} |")
    else:
        for key, repo, pinned, latest, status in rows:
            print(
                f"{key:18s} {repo:22s} pinned={pinned:10s} latest={latest:10s} [{status}]"
            )

    if args.fail_on_outdated and outdated > 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
