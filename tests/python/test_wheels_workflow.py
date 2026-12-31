"""The add-on wheels and the libraries they link are built by one compiler."""

import re
from pathlib import Path

import pytest

WHEELS = Path(__file__).parents[2] / ".github" / "workflows" / "wheels.yml"


@pytest.mark.skipif(not WHEELS.exists(), reason="needs a source checkout")
def test_the_docker_builds_export_their_compiler():
    """``CC=... CXX=...`` alone on a line sets shell variables that no child sees.

    The libraries were then compiled by the image's default GCC 14 and linked by
    GCC 13, and the Manifold add-on failed at import (``undefined symbol:
    __cxa_call_terminate``).
    """
    text = WHEELS.read_text(encoding="utf-8")
    lines = [line.strip() for line in text.splitlines()]
    assert not [line for line in lines if re.match(r"CC=\S+ CXX=\S+$", line)]
    builds = [
        i
        for i, line in enumerate(lines)
        if re.match(r"sh build/build-\S+\.sh .*\\\$\(nproc\)\"$", line)
        # The musllinux image has one compiler, new enough, so nothing to export.
        and "apk add" not in " ".join(lines[i - 3 : i])
    ]
    assert len(builds) == 6
    for i in builds:
        assert re.match(
            r"export CC=\S*gcc-toolset-13\S*/gcc CXX=\S*gcc-toolset-13\S*/g\+\+ &&$",
            lines[i - 1],
        )


@pytest.mark.skipif(not WHEELS.exists(), reason="needs a source checkout")
def test_one_zlib_pin():
    """The base wheel's zlib (CMake) and the OpenVDB add-on's (a script) agree."""
    root = Path(__file__).parents[2]
    pins = (root / "build" / "deps-pins.sh").read_text(encoding="utf-8")
    cmake = (root / "CMakeLists.txt").read_text(encoding="utf-8")
    assert re.search(r'^ZLIB_SHA256="(\w+)"', pins, re.M)[1] in cmake
    assert "/zlib-" + re.search(r'^ZLIB_VERSION="(.+)"', pins, re.M)[1] in cmake
