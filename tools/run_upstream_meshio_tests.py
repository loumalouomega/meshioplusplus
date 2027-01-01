#!/usr/bin/env python3
"""Run upstream meshio's test suite against meshio++ (roadmap 3.18).

Downloads the latest upstream ``meshio`` sdist from PyPI (or uses an existing
extracted directory via ``--sdist-dir``), injects a ``conftest.py`` that aliases
``meshio`` to ``meshioplusplus``, runs pytest, and compares failures against
``tests/python/upstream_meshio_known.txt``.
"""

from __future__ import annotations

import argparse
import io
import json
import pathlib
import re
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

REPO = pathlib.Path(__file__).resolve().parents[1]
KNOWN_FILE = REPO / "tests" / "python" / "upstream_meshio_known.txt"

_CONFTEST = """\
import importlib
import importlib.machinery
import importlib.util
import sys

import meshioplusplus

sys.modules["meshio"] = meshioplusplus


class _MeshioAliasLoader:
    def __init__(self, mapped):
        self.mapped = mapped

    def create_module(self, spec):
        return importlib.import_module(self.mapped)

    def exec_module(self, module):
        pass


class _MeshioAliasFinder:
    def find_spec(self, fullname, path, target=None):
        if fullname.startswith("meshio."):
            mapped = "meshioplusplus." + fullname[len("meshio.") :]
            spec = importlib.util.find_spec(mapped)
            if spec is not None:
                return importlib.machinery.ModuleSpec(
                    fullname, _MeshioAliasLoader(mapped)
                )
        return None


sys.meta_path.insert(0, _MeshioAliasFinder())
"""


def _load_known(path: pathlib.Path) -> set[str]:
    if not path.is_file():
        return set()
    known = set()
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if line:
            known.add(line)
    return known


def download_sdist(
    dest: pathlib.Path, version: str | None = None, name: str = "meshio"
) -> pathlib.Path:
    """Extract a project's sdist (the latest, or a version's) and return its root."""
    release = f"{version}/" if version else ""
    url = f"https://pypi.org/pypi/{name}/{release}json"
    meta = json.loads(urllib.request.urlopen(url, timeout=30).read())
    sdist_url = [u for u in meta["urls"] if u["packagetype"] == "sdist"][0]["url"]
    raw = urllib.request.urlopen(sdist_url, timeout=60).read()
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
        tf.extractall(dest, filter="data")
    dirs = [p for p in dest.iterdir() if p.is_dir()]
    if not dirs:
        raise RuntimeError("upstream meshio sdist contained no top-level directory")
    return dirs[0]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sdist-dir",
        type=pathlib.Path,
        default=None,
        help="Path to an already-extracted upstream meshio sdist directory.",
    )
    parser.add_argument(
        "--known",
        type=pathlib.Path,
        default=KNOWN_FILE,
        help="Known-failures allowlist file.",
    )
    args = parser.parse_args(argv)

    tmp_ctx = tempfile.TemporaryDirectory() if args.sdist_dir is None else None
    try:
        sdist_dir = (
            args.sdist_dir
            if args.sdist_dir is not None
            else download_sdist(pathlib.Path(tmp_ctx.name))  # type: ignore[union-attr]
        )
        tests_dir = sdist_dir / "tests"
        (tests_dir / "conftest.py").write_text(_CONFTEST, encoding="utf-8")

        proc = subprocess.run(
            [sys.executable, "-m", "pytest", "tests", "--tb=no", "-q"],
            cwd=sdist_dir,
            capture_output=True,
            text=True,
        )
        output = proc.stdout + "\n" + proc.stderr
        failed = set(re.findall(r"^FAILED\s+(\S+)", output, flags=re.MULTILINE))
        known = _load_known(args.known)
        unexpected = sorted(failed - known)
        resolved = sorted(known - failed)

        for line in output.splitlines()[-5:]:
            print(line)
        if resolved:
            print(f"Resolved known failures ({len(resolved)}): {resolved}")
        if unexpected:
            print(
                f"UNEXPECTED upstream meshio failures ({len(unexpected)}):",
                file=sys.stderr,
            )
            for item in unexpected:
                print(f"  {item}", file=sys.stderr)
            return 1
        print(
            f"Upstream meshio compatibility check passed "
            f"({len(failed)} known failure(s), 0 unexpected)."
        )
        return 0
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    sys.exit(main())
