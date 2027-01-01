"""The R package's ``configure``, which takes the C library from a release archive."""

import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest

PACKAGE = Path(__file__).resolve().parents[2] / "bindings" / "r" / "meshioplusplus"

pytestmark = pytest.mark.skipif(
    sys.platform == "win32" or not PACKAGE.is_dir(), reason="needs a POSIX checkout"
)


@pytest.fixture
def package(tmp_path):
    """A copy of the package, and an archive laid out as ``build_c_library.sh`` does."""
    copy = tmp_path / "meshioplusplus"
    shutil.copytree(PACKAGE, copy, ignore=shutil.ignore_patterns("*.o", "*.so"))
    folder = tmp_path / "meshioplusplus-c-1.2.3-linux-x86_64"
    for name in ("include/meshioplusplus/meshioplusplus.h", "lib/libmeshioplusplus.so"):
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        (folder / name).write_text("")
    archive = tmp_path / "library.tar.gz"
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(folder, folder.name)
    return copy, archive


def _configure(package, **env):
    env = {"PATH": "/usr/bin:/bin", "PKG_CONFIG_LIBDIR": "/nowhere", **env}
    return subprocess.run(
        ["sh", "configure"], cwd=package, env=env, capture_output=True, text=True
    )


def test_the_library_of_an_archive_goes_into_the_package(package):
    copy, archive = package
    run = _configure(copy, MESHIOPLUSPLUS_ARCHIVE=str(archive))
    assert run.returncode == 0, run.stderr
    library = copy / "inst" / "meshioplusplus-c"
    assert (library / "lib" / "libmeshioplusplus.so").is_file()
    assert (library / "include" / "meshioplusplus" / "meshioplusplus.h").is_file()
    assert sorted(p.name for p in library.iterdir()) == ["include", "lib"]
    makevars = (copy / "src" / "Makevars").read_text()
    assert "-L../inst/meshioplusplus-c/lib -lmeshioplusplus" in makevars
    if sys.platform.startswith("linux"):
        # make turns `$$` into `$`, and the quotes keep the shell away from it.
        assert "'$$ORIGIN/../meshioplusplus-c/lib'" in makevars
    subprocess.run(["sh", "cleanup"], cwd=copy, check=True)
    assert not library.exists()


def test_without_a_library_it_says_how_to_get_one(package):
    run = _configure(package[0])
    assert run.returncode != 0
    assert "MESHIOPLUSPLUS_DOWNLOAD=1" in run.stderr
