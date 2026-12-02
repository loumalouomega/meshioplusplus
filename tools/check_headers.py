#!/usr/bin/env python3
"""Compile every installed header on its own under ``-Wall -Wextra -Werror`` (roadmap 3.6.5).

    tools/check_headers.py [--cxx g++] [--backend MESHIO|NATIVE|KRATOS ...] [--jobs 4]

A header must be self-contained and warning-free for a consumer whose build treats
warnings as errors, whatever mesh backend that consumer selects. Each header is fed to
the compiler on its standard input, so nothing is written to disk.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
INCLUDE = ROOT / "src" / "cpp" / "include"


def headers() -> list[str]:
    return sorted(p.relative_to(INCLUDE).as_posix() for p in INCLUDE.rglob("*.hpp"))


def check(cxx: str, backend: str, header: str) -> tuple[str, list[str]]:
    command = [
        cxx,
        "-std=c++20",
        "-Wall",
        "-Wextra",
        "-Werror",
        f"-DMESHIOPLUSPLUS_MESH_BACKEND_{backend}",
        f"-I{INCLUDE}",
        f"-I{ROOT / 'bindings' / 'c' / 'include'}",
        f"-I{ROOT / 'src' / 'cpp' / 'third_party' / 'pugixml'}",
        "-fsyntax-only",
        "-x",
        "c++",
        "-",
    ]
    done = subprocess.run(
        command, input=f'#include "{header}"\n', capture_output=True, text=True
    )
    if done.returncode == 0:
        return header, []
    errors = [line for line in done.stderr.splitlines() if "error" in line]
    return header, errors[:2] or [done.stderr.strip()[:200]]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cxx", default="g++")
    parser.add_argument(
        "--backend", action="append", choices=("MESHIO", "NATIVE", "KRATOS")
    )
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args(argv)
    failing = 0
    names = headers()
    for backend in args.backend or ["MESHIO", "NATIVE", "KRATOS"]:
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            for header, errors in pool.map(
                lambda h: check(args.cxx, backend, h), names
            ):
                if errors:
                    failing += 1
                    print(f"{backend}: {header}: {errors[0]}")
        print(f"{args.cxx} {backend}: {len(names)} headers checked")
    return 1 if failing else 0


if __name__ == "__main__":
    sys.exit(main())
