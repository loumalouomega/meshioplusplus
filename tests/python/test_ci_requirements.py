"""CI installs Python and npm packages from hash-locked files only (roadmap 3.14.8).

``tools/lock_requirements.py --check`` (the ``lint`` job) is what finds a stale
lock: it asks the package index. These tests need no network.
"""

import json
import re
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
REQUIREMENTS = ROOT / "requirements"
WORKFLOWS = sorted((ROOT / ".github" / "workflows").glob("*.yml"))
SETS = sorted(p.stem for p in REQUIREMENTS.glob("*.in"))


def _commands(path):
    """The workflow's lines, comments dropped and continuations joined."""
    lines = [
        line
        for line in path.read_text(encoding="utf-8").splitlines()
        if not line.lstrip().startswith("#")
    ]
    return re.sub(r"\\\n\s*", "", "\n".join(lines)).splitlines()


def _allowed(command):
    """A locked set, or what this repository or an earlier step built."""
    return (
        re.search(r"--require-hashes -r (\{project\}/)?requirements/", command)
        or "--no-index" in command
        or re.search(r"--no-build-isolation --no-deps (-e )?\.", command)
        or re.search(r"--no-deps \S*dist/\S*\.whl", command)
        or "/h5py-bundled/h5py-*.whl" in command
    )


def _packages(name):
    text = (REQUIREMENTS / name).read_text(encoding="utf-8")
    return re.findall(r"^([A-Za-z0-9][A-Za-z0-9._-]*)", text, re.M)


def _normal(name):
    return re.sub(r"[-_.]+", "-", name).lower()


@pytest.mark.parametrize("path", WORKFLOWS, ids=lambda p: p.name)
def test_no_workflow_installs_by_name(path):
    for command in _commands(path):
        if re.search(r"\bpip install\b", command):
            assert _allowed(command), command.strip()
        assert not re.search(r"\bnpm (install|i)\b|\bpipx run\b", command), command
        assert not re.search(r"curl[^|]*\|\s*(ba)?sh\b", command), command


@pytest.mark.parametrize("name", SETS)
def test_every_requirement_is_locked_with_a_hash(name):
    lock = (REQUIREMENTS / f"{name}.txt").read_text(encoding="utf-8")
    entries = re.split(r"\n(?=[a-z0-9])", re.sub(r"(?m)^\s*#.*\n", "", lock))
    locked = set()
    for entry in entries:
        assert "--hash=sha256:" in entry, entry.splitlines()[0]
        locked.add(_normal(re.match(r"[A-Za-z0-9._-]+", entry).group()))
    assert {_normal(p) for p in _packages(f"{name}.in")} <= locked


def test_every_set_is_used_and_exists():
    text = "\n".join(p.read_text(encoding="utf-8") for p in WORKFLOWS)
    used = set(re.findall(r"requirements/([\w-]+)\.txt", text))
    used |= set(re.findall(r"^\s+lock: (\w+)$", text, re.M))
    assert used == set(SETS)


def test_the_gui_set_holds_the_applications_dependencies():
    path = ROOT / "packages" / "python" / "meshioplusplus-gui" / "pyproject.toml"
    project = tomllib.loads(path.read_text(encoding="utf-8"))["project"]
    needed = {d for d in project["dependencies"] if "meshioplusplus" not in d}
    lines = (REQUIREMENTS / "gui.in").read_text(encoding="utf-8").splitlines()
    assert needed <= set(lines)


@pytest.mark.parametrize("folder", ["gltf-validator", "tiles-validator"])
def test_the_validators_are_locked(folder):
    lock = json.loads((REQUIREMENTS / folder / "package-lock.json").read_text("utf-8"))
    declared = json.loads((REQUIREMENTS / folder / "package.json").read_text("utf-8"))
    assert lock["packages"][""]["dependencies"] == declared["dependencies"]
    for name, package in lock["packages"].items():
        assert not name or package["integrity"].startswith("sha512-")
