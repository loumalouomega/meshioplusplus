"""Bundle the VitePress site in wheels and source distributions."""

import shutil
import subprocess
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from setuptools import setup
from setuptools.command.build_py import build_py
from setuptools.command.sdist import sdist

DOC = Path(__file__).resolve().parent.parent.parent.parent / "doc"
ARCHIVE = Path("meshioplusplus_gui") / "help.zip"


def bundle(destination):
    # A wheel built from our sdist already has the site, including local search.
    if (Path("src") / ARCHIVE).is_file():
        return
    npm = shutil.which("npm")
    if not npm or not (DOC / "package.json").is_file():
        raise RuntimeError(
            "Building desktop help requires npm and the repository's doc folder."
        )
    if not (DOC / "node_modules/vitepress").is_dir():
        subprocess.run(
            [
                npm,
                "install",
                "--no-audit",
                "--no-fund",
                "--ignore-scripts",
                "--no-package-lock",
            ],
            cwd=DOC,
            check=True,
        )
    subprocess.run([npm, "run", "docs:build"], cwd=DOC, check=True)
    site = DOC / ".vitepress/dist"
    for page in ("index.html", "gui.html", "hashmap.json"):
        if not (site / page).is_file():
            raise RuntimeError(f"Missing desktop help page {page}")
    with ZipFile(destination / ARCHIVE, "w", ZIP_DEFLATED) as archive:
        for path in sorted(site.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(site))


class BuildDesktop(build_py):
    def run(self):
        super().run()
        if not self.editable_mode:
            bundle(Path(self.build_lib))


class DesktopSource(sdist):
    def make_release_tree(self, base_dir, files):
        super().make_release_tree(base_dir, files)
        bundle(Path(base_dir) / "src")


setup(cmdclass={"build_py": BuildDesktop, "sdist": DesktopSource})
