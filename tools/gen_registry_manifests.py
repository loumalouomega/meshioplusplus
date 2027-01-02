#!/usr/bin/env python3
"""Write what the package registries want for one release (roadmap 4.1).

Each registry keeps a copy of the package's recipe in a repository of its own, in a
shape of its own, with the release's checksums. This writes them all from the files of
this tree and the release's archives, so that they cannot drift from what is tested here:

    conan-center-index/  recipes/meshioplusplus/ of ConanCenter, from conanfile.py
    vcpkg/               ports/meshioplusplus/ of vcpkg, from packages/vcpkg/
    conda-forge/         recipes/meshioplusplus/ of staged-recipes, from packages/conda/
    homebrew/            Formula/meshioplusplus.rb of a tap, from packages/homebrew/
    yggdrasil/           M/meshioplusplus/ of Yggdrasil, from packages/julia/
    scoop/               bucket/meshioplusplus.json, for the Windows command line
    winget/              manifests/l/loumalouomega/meshioplusplus/<version>/
    octave/              packages/meshioplusplus.yaml of gnu-octave/packages

    python tools/gen_registry_manifests.py --out registry --assets release-files

`--assets` is a directory with the release's files: the source distribution on PyPI
(ConanCenter, conda-forge, Homebrew, Yggdrasil: 17 MB, where GitHub's archive of the tag
has the documentation too and is ten times that), that archive as `v<version>.tar.gz`
(vcpkg, whose helper fetches it), the Windows command line (Scoop, winget) and the Octave
package. What an archive is missing for is left out, and said. Nothing is sent
anywhere: a pull request per registry is the maintainers' (doc/packaging.md).
"""

import argparse
import hashlib
import json
import pathlib
import re
import shutil

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = "https://github.com/loumalouomega/meshioplusplus"
DOCS = "https://loumalouomega.github.io/meshioplusplus/"
SUMMARY = "Read, write and operate on scientific meshes"

# Options whose library neither registry has: the consumer would have to supply it, which
# neither accepts. OpenCASCADE they have, but it is a large build that only fit_cad needs.
CONAN_DROPPED = (
    "with_kahip",
    "with_cutcells",
    "with_netgen",
    "with_cgnslib",
    "with_adios2",
    "with_tecio",
    "with_occt",
    "with_eigen",
)
VCPKG_DROPPED = ("kahip", "cutcells", "netgen", "mmg")


def digest(path, name="sha256"):
    h = hashlib.new(name)
    with open(path, "rb") as f:
        while block := f.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def sdist_url(version):
    name = f"meshioplusplus-{version}.tar.gz"
    return f"https://files.pythonhosted.org/packages/source/m/meshioplusplus/{name}"


def project_version():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    return re.search(r'^version = "([^"]+)"', text, re.M).group(1)


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise SystemExit(f"error: {text.count(old)} times in the recipe: {old!r}")
    return text.replace(old, new)


# -- ConanCenter -----------------------------------------------------------------------


def conan_recipe(text):
    """ConanCenter's `all/conanfile.py` from the root one.

    The sources come from the release's archive, the version from `config.yml`, and the
    options of `CONAN_DROPPED` go, with the comments above them.
    """
    text = text[text.index("import os\n") :]
    text = re.sub(r'^    version = "[^"]+"\n', "", text, count=1, flags=re.M)
    start = text.index("    # MIT for meshio++ itself.")
    end = text.index("    description = ", start)
    text = text[:start] + '    license = "MIT"\n' + text[end:]
    text = replace_once(
        text,
        '    settings = "os", "compiler", "build_type", "arch"\n',
        '    package_type = "shared-library"\n'
        '    settings = "os", "compiler", "build_type", "arch"\n',
    )
    text = re.sub(
        r'(?:^        #[^\n]*\n)+(?=^        "with_gidpost": True)',
        "",
        text,
        flags=re.M,
    )
    start = text.index("    # Everything the C API build needs.")
    end = text.index("    def config_options(self):")
    text = text[:start] + text[end:]
    for option in CONAN_DROPPED:
        text = re.sub(
            rf'(?:^        #[^\n]*\n)*^        "{option}": [^\n]*\n',
            "",
            text,
            flags=re.M,
        )
        text = re.sub(
            rf"(?:^        #[^\n]*\n)*^        tc\.cache_variables\[[^\]]+\] = bool\("
            rf"\s*self\.options\.{option}\s*\)\n",
            "",
            text,
            flags=re.M,
        )
        if option in text:
            raise SystemExit(f"error: '{option}' is still in the ConanCenter recipe")
    text = replace_once(
        text,
        "        cmake_layout(self)\n",
        '        cmake_layout(self, src_folder="src")\n',
    )
    text = replace_once(
        text,
        "    def generate(self):\n",
        "    def validate(self):\n"
        "        # The consumer's surface is C; the library itself is C++20.\n"
        "        minimum = MINIMUM.get(str(self.settings.compiler))\n"
        "        if minimum and Version(self.settings.compiler.version) < minimum:\n"
        "            raise ConanInvalidConfiguration(\n"
        '                f"{self.ref} needs {self.settings.compiler} {minimum} or later"\n'
        "            )\n\n"
        "    def source(self):\n"
        "        get(\n"
        "            self,\n"
        '            **self.conan_data["sources"][self.version],\n'
        "            strip_root=True,\n"
        "        )\n\n"
        "    def generate(self):\n",
    )
    text = replace_once(
        text,
        '        tc.cache_variables["MESHIOPLUSPLUS_BUILD_PYTHON"] = False\n',
        '        tc.cache_variables["MESHIOPLUSPLUS_BUILD_PYTHON"] = False\n'
        '        tc.cache_variables["MESHIOPLUSPLUS_WITH_EIGEN"] = False\n'
        '        tc.cache_variables["MESHIOPLUSPLUS_WITH_OCCT"] = False\n',
    )
    text = replace_once(
        text,
        "from conan import ConanFile\n",
        "from conan import ConanFile\nfrom conan.errors import ConanInvalidConfiguration\n",
    )
    text = replace_once(
        text,
        "from conan.tools.files import copy\n",
        "from conan.tools.files import copy, get\n"
        "from conan.tools.scm import Version\n\n"
        'required_conan_version = ">=2.0.9"\n\n'
        "# The first release of each compiler that builds the library's C++20.\n"
        'MINIMUM = {"gcc": "11", "clang": "16", "apple-clang": "15", "msvc": "193"}\n',
    )
    return text


def write_conan(out, version, archive):
    base = out / "conan-center-index" / "recipes" / "meshioplusplus"
    package = base / "all"
    (package / "test_package").mkdir(parents=True)
    text = (ROOT / "conanfile.py").read_text(encoding="utf-8")
    (package / "conanfile.py").write_text(conan_recipe(text), encoding="utf-8")
    (package / "conandata.yml").write_text(
        f'sources:\n  "{version}":\n    url: "{sdist_url(version)}"\n'
        f'    sha256: "{digest(archive)}"\n',
        encoding="utf-8",
    )
    (base / "config.yml").write_text(
        f'versions:\n  "{version}":\n    folder: all\n', encoding="utf-8"
    )
    for name in ("conanfile.py", "CMakeLists.txt", "test_consumer.c"):
        shutil.copyfile(
            ROOT / "packages" / "conan" / name, package / "test_package" / name
        )


# -- vcpkg -----------------------------------------------------------------------------


def write_vcpkg(out, version, archive):
    source = ROOT / "packages" / "vcpkg" / "meshioplusplus"
    port = out / "vcpkg" / "ports" / "meshioplusplus"
    port.mkdir(parents=True)
    text = (source / "portfile.cmake").read_text(encoding="utf-8")
    text = text[text.index("vcpkg_from_github(") :]
    text = replace_once(
        text, "    SHA512 0\n", f"    SHA512 {digest(archive, 'sha512')}\n"
    )
    for feature in VCPKG_DROPPED:
        text, n = re.subn(
            rf"^        {feature} +MESHIOPLUSPLUS_\w+\n", "", text, flags=re.M
        )
        if n != 1:
            raise SystemExit(f"error: no feature '{feature}' in the portfile")
    (port / "portfile.cmake").write_text(text, encoding="utf-8")
    manifest = json.loads((source / "vcpkg.json").read_text(encoding="utf-8"))
    manifest["version"] = version
    manifest["license"] = "MIT"
    manifest["default-features"].remove("occt")
    for feature in VCPKG_DROPPED:
        del manifest["features"][feature]
    (port / "vcpkg.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    shutil.copyfile(source / "usage", port / "usage")


# -- recipes that are templates here ---------------------------------------------------


def write_template(out, source, target, version, archive):
    text = (ROOT / source).read_text(encoding="utf-8")
    text = re.sub(r"^# Kept in meshio\+\+.*\n(?:#.*\n)*\n?", "", text, flags=re.M)
    text = text.replace("@VERSION@", version).replace("@SHA256@", digest(archive))
    if "@" in re.sub(r"\S+@\S+\.\S+", "", text):
        raise SystemExit(f"error: a placeholder is left in {source}")
    target = out / target
    target.parent.mkdir(parents=True)
    target.write_text(text, encoding="utf-8")


def write_conda(out, version, archive):
    recipe = pathlib.Path("conda-forge/recipes/meshioplusplus")
    source = "packages/conda/recipe.yaml"
    write_template(out, source, recipe / "recipe.yaml", version, archive)
    name = "conda_build_config.yaml"
    shutil.copyfile(ROOT / "packages/conda" / name, out / recipe / name)


def write_homebrew(out, version, archive):
    source = "packages/homebrew/meshioplusplus.rb"
    target = "homebrew/Formula/meshioplusplus.rb"
    write_template(out, source, target, version, archive)


def write_julia(out, version, archive):
    source = "packages/julia/build_tarballs.jl"
    target = "yggdrasil/M/meshioplusplus/build_tarballs.jl"
    write_template(out, source, target, version, archive)


# -- the command line of the release ---------------------------------------------------


def write_scoop(out, version, archive):
    folder = archive.name.removesuffix(".zip")
    url = f"{REPO}/releases/download/v{version}/{archive.name}"
    manifest = {
        "version": version,
        "description": f"{SUMMARY}, from the command line.",
        "homepage": DOCS,
        "license": "MIT,LGPL-2.1-only",
        "architecture": {
            "64bit": {"url": url, "hash": digest(archive), "extract_dir": folder}
        },
        "bin": "meshioplusplus.exe",
        "checkver": {"github": REPO},
        "autoupdate": {
            "architecture": {
                "64bit": {
                    "url": url.replace(version, "$version"),
                    "extract_dir": folder.replace(version, "$version"),
                }
            }
        },
    }
    path = out / "scoop" / "bucket" / "meshioplusplus.json"
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(manifest, indent=4) + "\n", encoding="utf-8")


def write_winget(out, version, archive):
    identifier = "loumalouomega.meshioplusplus"
    base = out / "winget" / "manifests" / "l" / "loumalouomega" / "meshioplusplus"
    base = base / version
    base.mkdir(parents=True)
    folder = archive.name.removesuffix(".zip")
    schema = "1.9.0"

    def write(suffix, kind, lines):
        text = (
            "# yaml-language-server: $schema="
            f"https://aka.ms/winget-manifest.{kind}.{schema}.schema.json\n"
            f"PackageIdentifier: {identifier}\nPackageVersion: {version}\n"
            + "".join(f"{line}\n" for line in lines)
            + f"ManifestType: {kind}\nManifestVersion: {schema}\n"
        )
        (base / f"{identifier}{suffix}.yaml").write_text(text, encoding="utf-8")

    write("", "version", ["DefaultLocale: en-US"])
    write(
        ".installer",
        "installer",
        [
            "InstallerType: zip",
            "NestedInstallerType: portable",
            "NestedInstallerFiles:",
            f"- RelativeFilePath: {folder}\\meshioplusplus.exe",
            "  PortableCommandAlias: meshioplusplus",
            "Installers:",
            "- Architecture: x64",
            f"  InstallerUrl: {REPO}/releases/download/v{version}/{archive.name}",
            f"  InstallerSha256: {digest(archive).upper()}",
        ],
    )
    write(
        ".locale.en-US",
        "defaultLocale",
        [
            "PackageLocale: en-US",
            "Publisher: loumalouomega",
            "PublisherUrl: https://github.com/loumalouomega",
            f"PublisherSupportUrl: {REPO}/issues",
            "PackageName: meshio++",
            f"PackageUrl: {DOCS}",
            "License: MIT AND (LGPL-2.1-only WITH OCCT-exception-1.0)",
            f"LicenseUrl: {REPO}/blob/v{version}/LICENSE-BINARIES.md",
            f"ShortDescription: {SUMMARY}, from the command line.",
            "Moniker: meshioplusplus",
            "Tags:",
            "- cad",
            "- fem",
            "- mesh",
            "- vtk",
            f"ReleaseNotesUrl: {REPO}/releases/tag/v{version}",
        ],
    )


# -- Octave ----------------------------------------------------------------------------


def write_octave(out, version, archive):
    text = (ROOT / "bindings/octave/meshioplusplus/DESCRIPTION").read_text(
        encoding="utf-8"
    )
    date = re.search(r"^Date: (\S+)", text, re.M).group(1)
    octave = re.search(r"^Depends: (octave .*)$", text, re.M).group(1)
    body = re.search(r"^Description: (.*(?:\n .*)*)", text, re.M).group(1)
    words = " ".join(body.split())
    icon = ("far fa-copyright", "fas fa-rss", "fas fa-code-branch", "fas fa-book")
    links = zip(
        icon,
        ("MIT", "news", "repository", "package documentation"),
        (
            f"{REPO}/blob/master/LICENSE",
            f"{REPO}/releases/",
            REPO,
            f"{DOCS}octave",
        ),
    )
    lines = ["---", 'layout: "package"', 'permalink: "meshioplusplus/"']
    lines += ["description: >-", f"  {words}"]
    lines += [f'icon: "{DOCS}logo-icon.png"', "links:"]
    for name, label, url in links:
        lines += [f'- icon: "{name}"', f'  label: "{label}"', f'  url: "{url}"']
    lines += ["maintainers:", '- name: "The meshio++ developers"']
    lines += [f'  contact: "{REPO}/issues"', "versions:"]
    lines += [f'- id: "{version}"', f'  date: "{date}"']
    lines += [f'  sha256: "{digest(archive)}"']
    lines += [f'  url: "{REPO}/releases/download/v{version}/{archive.name}"']
    lines += ["  depends:", f'  - "{octave}"', '  - "pkg"', "---"]
    path = out / "octave" / "packages" / "meshioplusplus.yaml"
    path.parent.mkdir(parents=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=pathlib.Path, required=True)
    parser.add_argument("--assets", type=pathlib.Path, required=True)
    parser.add_argument("--version", default=project_version())
    args = parser.parse_args(argv)
    if args.out.exists() and any(args.out.iterdir()):
        raise SystemExit(f"error: {args.out} is not empty")
    version = args.version.removeprefix("v")

    def asset(name, *writers):
        path = args.assets / name
        if not path.is_file():
            print(f"left out {', '.join(w.__name__[6:] for w in writers)}: no {name}")
            return
        for writer in writers:
            writer(args.out, version, path)

    sdist = (write_conan, write_conda, write_homebrew, write_julia)
    asset(f"meshioplusplus-{version}.tar.gz", *sdist)
    asset(f"v{version}.tar.gz", write_vcpkg)
    asset(f"meshioplusplus-cli-{version}-windows-x86_64.zip", write_scoop, write_winget)
    asset(f"meshioplusplus-octave-{version}.tar.gz", write_octave)
    for path in sorted(p for p in args.out.rglob("*") if p.is_file()):
        print(path)


if __name__ == "__main__":
    main()
