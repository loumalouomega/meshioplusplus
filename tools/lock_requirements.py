#!/usr/bin/env python3
"""Compile ``requirements/*.in`` to the hash-locked ``*.txt`` CI installs.

    python tools/lock_requirements.py [NAME...]           # compile, keep pins
    python tools/lock_requirements.py --upgrade [NAME...] # move them forward
    python tools/lock_requirements.py --check             # fail if one is stale

Each lock holds one resolution for every platform and Python version the project
supports (``uv pip compile --universal``), so a job on any of them installs from
the same file. ``# extras: a b`` in an ``.in`` file adds those extras of
``pyproject.toml``; every set but the stand-alone ones carries the project's own
dependencies. Needs ``uv`` (https://docs.astral.sh/uv/). See
doc/static_analysis.md#locked-ci-requirements.
"""

import argparse
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
REQUIREMENTS = ROOT / "requirements"
HEADER = "python tools/lock_requirements.py"


def command(name, output, upgrade=False):
    """The ``uv`` call that compiles ``requirements/<name>.in`` to ``output``."""
    source = REQUIREMENTS / f"{name}.in"
    text = source.read_text("utf-8")
    call = ["uv", "pip", "compile", "--quiet", "--universal", "--generate-hashes"]
    call += ["--python-version", "3.11"]
    call += ["--custom-compile-command", f"{HEADER} {name}", "-o", str(output)]
    if upgrade:
        call.append("--upgrade")
    extras = re.search(r"^# extras: (.*)$", text, re.M)
    if name == "build" or "-r build.in" in text or "-r test.in" in text:
        call.append("pyproject.toml")
        for extra in extras.group(1).split() if extras else ():
            call += ["--extra", extra]
    return [*call, str(source.relative_to(ROOT))]


def names():
    return sorted(p.stem for p in REQUIREMENTS.glob("*.in"))


def compile_lock(name, output, upgrade=False):
    subprocess.run(command(name, output, upgrade), cwd=ROOT, check=True)


def is_stale(name):
    """Whether compiling again, with the committed pins kept, changes the lock."""
    lock = REQUIREMENTS / f"{name}.txt"
    if not lock.is_file():
        return True
    with tempfile.TemporaryDirectory() as directory:
        fresh = pathlib.Path(directory) / lock.name
        shutil.copyfile(lock, fresh)
        compile_lock(name, fresh)
        return fresh.read_bytes() != lock.read_bytes()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("name", nargs="*", help="sets to compile (default: all)")
    parser.add_argument("--upgrade", action="store_true", help="take the newest")
    parser.add_argument("--check", action="store_true", help="change nothing")
    args = parser.parse_args(argv)
    if shutil.which("uv") is None:
        sys.exit("lock_requirements.py needs uv: https://docs.astral.sh/uv/")
    chosen = args.name or names()
    if unknown := sorted(set(chosen) - set(names())):
        sys.exit(f"no requirements/{unknown[0]}.in")
    if args.check:
        stale = [n for n in chosen if is_stale(n)]
        for name in stale:
            print(f"requirements/{name}.txt is stale: run `{HEADER} {name}`")
        return 1 if stale else 0
    for name in chosen:
        compile_lock(name, REQUIREMENTS / f"{name}.txt", args.upgrade)
        print(f"requirements/{name}.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
