"""The source distribution holds every file the build installs from it."""

import pathlib
import re
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[2]


def test_files_cmake_installs_are_in_the_sdist():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    config = config["tool"]["scikit-build"]["sdist"]
    cmake = (ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    # Only the files named by a path in the repository: generated ones are made
    # by the build.
    names = [
        word
        for body in re.findall(r"install\((?:FILES|PROGRAMS)([^)]*)", cmake)
        for word in body.split("DESTINATION")[0].split()
        if "/" in word and (ROOT / word).is_file()
    ]
    assert "tools/paraview-meshioplusplus-plugin.py" in names
    missing = [
        name
        for name in names
        if any(name == e or name.startswith(e + "/") for e in config["exclude"])
        and name not in config["include"]
    ]
    assert not missing
