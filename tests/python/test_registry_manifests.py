"""`tools/gen_registry_manifests.py`: what the package registries get for a release."""

import ast
import hashlib
import json
import pathlib
import re
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TOOL = ROOT / "tools" / "gen_registry_manifests.py"

pytestmark = pytest.mark.skipif(not TOOL.exists(), reason="no tools/ in this tree")

VERSION = "99.1.2"
FILES = {
    "sdist": f"meshioplusplus-{VERSION}.tar.gz",
    "archive": f"v{VERSION}.tar.gz",
    "cli": f"meshioplusplus-cli-{VERSION}-windows-x86_64.zip",
    "octave": f"meshioplusplus-octave-{VERSION}.tar.gz",
}


def _run(tmp_path, names):
    assets = tmp_path / "assets"
    assets.mkdir()
    for name in names:
        (assets / FILES[name]).write_bytes(name.encode())
    out = tmp_path / "out"
    cmd = [sys.executable, str(TOOL), "--out", str(out), "--assets", str(assets)]
    done = subprocess.run(
        [*cmd, "--version", f"v{VERSION}"], capture_output=True, text=True, check=True
    )
    return out, done.stdout


@pytest.fixture(scope="module")
def manifests(tmp_path_factory):
    return _run(tmp_path_factory.mktemp("registry"), FILES)[0]


def _sha(name, kind="sha256"):
    return hashlib.new(kind, name.encode()).hexdigest()


def test_conan_center(manifests):
    base = manifests / "conan-center-index" / "recipes" / "meshioplusplus"
    data = (base / "all" / "conandata.yml").read_text()
    assert f'"{VERSION}"' in data and _sha("sdist") in data and FILES["sdist"] in data
    assert f'"{VERSION}"' in (base / "config.yml").read_text()
    recipe = (base / "all" / "conanfile.py").read_text()
    tree = ast.parse(recipe)
    body = next(n for n in tree.body if isinstance(n, ast.ClassDef)).body
    names = {n.name for n in body if isinstance(n, ast.FunctionDef)}
    assert {"source", "validate", "build", "package", "package_info"} <= names
    values = {
        n.targets[0].id: n.value
        for n in body
        if isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
    }
    # The version is config.yml's and the sources are conandata.yml's.
    assert "version" not in values and "exports_sources" not in values
    options = ast.literal_eval(values["options"])
    assert set(options) == set(ast.literal_eval(values["default_options"]))
    # Every option that is asked for is declared, and every one declared is used.
    assert set(re.findall(r"self\.options\.(\w+)", recipe)) <= {*options, "fPIC"}
    for option in set(options) - {"fPIC"}:
        assert f"self.options.{option}" in recipe
    assert (base / "all" / "test_package" / "test_consumer.c").is_file()


def test_vcpkg(manifests):
    port = manifests / "vcpkg" / "ports" / "meshioplusplus"
    portfile = (port / "portfile.cmake").read_text()
    assert f"SHA512 {_sha('archive', 'sha512')}\n" in portfile
    manifest = json.loads((port / "vcpkg.json").read_text())
    assert manifest["version"] == VERSION
    assert set(manifest["default-features"]) <= set(manifest["features"])
    for feature in re.findall(r"^        ([\w-]+) +MESHIOPLUSPLUS_", portfile, re.M):
        assert feature in manifest["features"]
    # Each feature's library has a port, or the feature is one of ours.
    text = json.dumps(manifest)
    assert "no vcpkg port exists" not in text and "supply an install" not in text


@pytest.mark.parametrize(
    "path",
    [
        "conda-forge/recipes/meshioplusplus/recipe.yaml",
        "homebrew/Formula/meshioplusplus.rb",
        "yggdrasil/M/meshioplusplus/build_tarballs.jl",
    ],
)
def test_recipes_that_build_the_sdist(manifests, path):
    text = (manifests / path).read_text()
    assert _sha("sdist") in text and VERSION in text
    assert "@" not in text and "Kept in" not in text
    cmake = (ROOT / "CMakeLists.txt").read_text()
    options = set(re.findall(r"-D(MESHIOPLUSPLUS_\w+)=", text))
    assert options
    for option in options:
        assert re.search(rf"(option|set)\({option}\b", cmake), option


def test_windows_command_line(manifests):
    scoop = json.loads((manifests / "scoop/bucket/meshioplusplus.json").read_text())
    entry = scoop["architecture"]["64bit"]
    assert entry["hash"] == _sha("cli") and entry["url"].endswith(FILES["cli"])
    assert "$version" in scoop["autoupdate"]["architecture"]["64bit"]["url"]
    base = manifests / "winget/manifests/l/loumalouomega/meshioplusplus" / VERSION
    found = {p.name: p.read_text() for p in base.iterdir()}
    assert len(found) == 3
    for text in found.values():
        assert f"PackageVersion: {VERSION}\n" in text
    installer = found["loumalouomega.meshioplusplus.installer.yaml"]
    assert _sha("cli").upper() in installer and "portable" in installer


def test_octave(manifests):
    text = (manifests / "octave/packages/meshioplusplus.yaml").read_text()
    assert _sha("octave") in text and f'- id: "{VERSION}"' in text
    assert "octave (>= 8.0.0)" in text


def test_a_missing_archive_is_left_out_and_said(tmp_path):
    out, printed = _run(tmp_path, ["octave"])
    assert [p.name for p in out.iterdir()] == ["octave"]
    assert f"left out vcpkg: no {FILES['archive']}" in printed
    assert "left out conan, conda, homebrew, julia" in printed


def test_the_nix_package_takes_its_version_from_pyproject():
    flake = (ROOT / "flake.nix").read_text()
    assert "importTOML ./pyproject.toml" in flake
    for name in re.findall(r"^ +\./([\w./-]+)$", flake, re.M):
        assert (ROOT / name).exists(), name
