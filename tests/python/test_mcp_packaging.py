"""What publishes the MCP server and the add-ons agrees with the package (roadmap
4.18.1, 4.18.3, 4.18.5): versions, names and the extras' pins."""

import json
import os
import re
import subprocess
import sys
import tomllib

import pytest

import meshioplusplus

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
VERSION = meshioplusplus.__version__
NAME = "io.github.loumalouomega/meshioplusplus"


def _read(*parts):
    path = os.path.join(ROOT, *parts)
    if not os.path.isfile(path):
        pytest.skip(f"{parts[-1]} is not in this checkout")
    with open(path, encoding="utf-8") as f:
        return f.read()


def test_registry_entry():
    entry = json.loads(_read("server.json"))
    assert entry["name"] == NAME and entry["version"] == VERSION
    assert len(entry["description"]) <= 100  # the registry's limit
    pypi, oci = entry["packages"]
    assert (pypi["identifier"], pypi["version"]) == ("meshioplusplus", VERSION)
    assert oci["identifier"] == f"ghcr.io/loumalouomega/meshioplusplus-mcp:{VERSION}"
    # How the registry checks that both packages are ours.
    assert re.search(
        rf"^<!-- mcp-name: {re.escape(NAME)} -->$", _read("README.md"), re.M
    )
    assert f'io.modelcontextprotocol.server.name="{NAME}"' in _read("Dockerfile")


def test_registry_entry_starts_the_server():
    """The PyPI entry's arguments, less the SDK that uvx adds, are a command line."""
    entry = json.loads(_read("server.json"))
    args = [
        a.get("name") or a["value"] for a in entry["packages"][0]["packageArguments"]
    ]
    assert args == ["mcp", "--root"]
    sdk = tomllib.loads(_read("pyproject.toml"))["project"]["optional-dependencies"]
    assert entry["packages"][0]["runtimeArguments"][0]["value"] == sdk["mcp"][0]
    code = "import sys; from meshioplusplus._cli import main; sys.exit(main())"
    out = subprocess.run(
        [sys.executable, "-c", code, "mcp", "--help"], capture_output=True, text=True
    )
    assert "--root" in out.stdout, out.stderr


def test_desktop_extension():
    manifest = json.loads(_read("packages", "mcp", "bundle", "manifest.json"))
    project = tomllib.loads(_read("packages", "mcp", "bundle", "pyproject.toml"))
    assert manifest["version"] == project["project"]["version"] == VERSION
    assert f"meshioplusplus[mcp]=={VERSION}" in project["project"]["dependencies"]


def test_image_version():
    found = re.findall(r"^ARG VERSION=(.*)$", _read("Dockerfile"), re.M)
    assert found == [VERSION, VERSION]


def test_addons_extra_can_be_installed():
    """One pin nobody can resolve fails the whole install, so ``[addons]`` names
    only what the release workflow publishes (v23.1.1 named openvdb as well), and
    an add-on joins it after its first release."""
    not_on_pypi_yet = {"openvdb"}
    extras = tomllib.loads(_read("pyproject.toml"))["project"]["optional-dependencies"]
    workflow = _read(".github", "workflows", "wheels.yml")
    published = set(re.findall(r"^  publish_(\w+):$", workflow, re.M))
    names = [re.match(r"meshioplusplus-(\w+)==", p).group(1) for p in extras["addons"]]
    assert set(names) == published - not_on_pypi_yet
    for name in names:
        assert extras[name] == [f"meshioplusplus-{name}=={VERSION}"]
