"""The plugins of doc/c_plugins.md, compiled from the page and loaded.

One is C99 and one is Rust; neither links meshio++. Each runs in a process of its
own, because plugins are looked for once, when the first provider is asked for.
"""

import os
import pathlib
import re
import shutil
import subprocess
import sys

import pytest

from meshioplusplus import _core

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAGE = (ROOT / "doc" / "c_plugins.md").read_text(encoding="utf-8")
SUFFIX = ".dylib" if sys.platform == "darwin" else ".so"

pytestmark = [
    pytest.mark.skipif(_core is None, reason="needs the compiled core"),
    pytest.mark.skipif(sys.platform == "win32", reason="Unix compiler command lines"),
]

SCRIPT = """
import sys
import numpy as np
import meshioplusplus as mio

points = [[i, j, 0] for i in range(9) for j in range(2)]
quads = [[2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1] for i in range(8)]
mesh = mio.Mesh(points, [("quad", quads)], cell_data={"w": [np.arange(1, 9)]})
name = sys.argv[1]
labels = mio.partition_labels(mesh, 4, method=name)
print(np.concatenate(labels).tolist())
try:
    mio.partition_labels(mesh, 4, method=name, weights="w")
except Exception as exc:
    print(type(exc).__name__, exc)
"""


def _code(language):
    (block,) = re.findall(rf"```{language}\n(.*?)```", PAGE, re.S)
    return block


def _partition(tmp_path, name):
    env = dict(os.environ, MESHIOPLUSPLUS_PLUGIN_PATH=str(tmp_path / "plugins"))
    out = subprocess.run(
        [sys.executable, "-c", SCRIPT, name], capture_output=True, text=True, env=env
    )
    assert out.returncode == 0, out.stderr
    return out.stdout.splitlines()


def test_the_c_plugin_of_the_page(tmp_path):
    compiler = shutil.which(os.environ.get("CC", "cc"))
    if compiler is None:
        pytest.skip("no C compiler")
    (tmp_path / "plugins").mkdir()
    (tmp_path / "stripes.c").write_text(_code("c"), encoding="utf-8")
    command = [compiler, "-std=c99", "-pedantic", "-Wall", "-Wextra", "-Werror"]
    command += ["-shared", "-fPIC", f"-I{ROOT / 'src' / 'cpp' / 'include'}"]
    command += [str(tmp_path / "stripes.c"), "-o"]
    command += [str(tmp_path / "plugins" / f"meshioplusplus_plugin_stripes{SUFFIX}")]
    subprocess.run(command, check=True)
    labels, error = _partition(tmp_path, "stripes")
    assert labels == "[0, 0, 1, 1, 2, 2, 3, 3]"
    assert "stripes: weights are not taken into account" in error


def test_the_rust_plugin_of_the_page(tmp_path):
    compiler = shutil.which("rustc")
    if compiler is None:
        pytest.skip("no Rust compiler")
    (tmp_path / "plugins").mkdir()
    (tmp_path / "stripes.rs").write_text(_code("rust"), encoding="utf-8")
    command = [
        compiler,
        "--edition",
        "2021",
        "--crate-type",
        "cdylib",
        "-O",
        "-Dwarnings",
    ]
    command += [str(tmp_path / "stripes.rs"), "-o"]
    command += [str(tmp_path / "plugins" / f"meshioplusplus_plugin_rust{SUFFIX}")]
    subprocess.run(command, check=True)
    labels, error = _partition(tmp_path, "rust-stripes")
    assert labels == "[0, 0, 1, 1, 2, 2, 3, 3]"
    assert "rust-stripes: no weights" in error
