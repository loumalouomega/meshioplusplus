"""ASTM E2807 E57 terrestrial LiDAR point clouds (.e57, roadmap 2.4.6.3)."""

import os

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._e57 import read as _py_read
from ._e57 import write as _py_write


def read(filename, scan=None, apply_pose=True):
    """Read an E57 point cloud: one ``vertex`` block per ``data3D`` scan with its
    rigid pose applied (or a single scan via ``scan=``), plus ``intensity`` and
    ``red``/``green``/``blue`` point data when present."""
    if isinstance(filename, (str, os.PathLike)) and hasattr(_core, "e57_read"):
        try:
            return _core.e57_read(
                os.fspath(filename),
                scan=-1 if scan is None else int(scan),
                apply_pose=bool(apply_pose),
            )
        except Exception as exc:
            if not core_declined(exc, "e57", "read", filename):
                raise
    return _py_read(filename, scan=scan, apply_pose=apply_pose)


def write(filename, mesh):
    """Write a mesh's points (and optional intensity/RGB) as an E57 file."""
    if isinstance(filename, (str, os.PathLike)) and hasattr(_core, "e57_write"):
        try:
            return _core.e57_write(os.fspath(filename), mesh)
        except Exception as exc:
            if not core_declined(exc, "e57", "write", filename):
                raise
    return _py_write(filename, mesh)


register_format("e57", [".e57"], read, {"e57": write})

__all__ = ["read", "write"]
