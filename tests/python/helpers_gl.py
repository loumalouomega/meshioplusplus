"""Whether this environment can render off screen.

Offscreen OpenGL can segfault natively on a headless runner with no GL, which
no ``except`` catches and which aborts the whole pytest process: probe it
once, in a child process, before a test draws.
"""

import functools
import importlib.util
import subprocess
import sys

import pytest

_PROBE = (
    "import vtkmodules.vtkRenderingOpenGL2;"
    "from vtkmodules.vtkRenderingCore import vtkRenderWindow;"
    "w = vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetSize(8, 8);"
    "w.Render()"
)


@functools.lru_cache(maxsize=None)
def offscreen_gl_status() -> int:
    """Exit code of a child process that renders one frame (0: it can)."""
    return subprocess.run(
        [sys.executable, "-c", _PROBE], capture_output=True
    ).returncode


def require_offscreen_gl() -> None:
    """Skip the calling test where a frame cannot be rendered off screen."""
    code = offscreen_gl_status()
    if code != 0:
        pytest.skip(f"no offscreen OpenGL (probe exit {code})")


needs_qtbot = pytest.mark.skipif(
    importlib.util.find_spec("pytestqt") is None,
    reason="pytest-qt is not installed",
)
