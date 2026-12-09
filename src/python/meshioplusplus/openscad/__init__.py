"""OpenSCAD (``.scad``, ``.csg``): read as CAD B-rep through OpenCASCADE.

Two-stage CAD import (modeled after FreeCAD and CAD-Preview):

1. A ``.scad`` script is evaluated to an OpenSCAD ``.csg`` tree by invoking a
   user-installed ``openscad`` executable as a separate process (``-D``
   parameter overrides, ``--backend``, ``OPENSCADPATH``, and a timeout
   backstop). A ``.csg`` input skips this stage and works without ``openscad``
   installed.
2. The ``.csg`` tree is parsed in C++ and built into an OpenCASCADE B-rep,
   converted to NURBS, and triangulated via the same pipeline as
   :func:`meshioplusplus.step.read` and :func:`meshioplusplus.iges.read`.

Read-only. Requires OpenCASCADE (``meshioplusplus[occt]`` /
``-DMESHIOPLUSPLUS_WITH_OCCT=ON``).
"""

import json
import math

from .. import _core
from .._files import is_buffer
from .._helpers import register_format
from ..step import _NEEDS_OCCT


def _format_scad_value(value):
    """Format a Python value as an OpenSCAD literal for ``-D name=expr``."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        if not math.isfinite(value):
            raise ValueError(f"meshio++: openscad: non-finite -D value {value!r}")
        return repr(value)
    if isinstance(value, str):
        return json.dumps(value)
    if isinstance(value, (list, tuple)):
        return "[" + ",".join(_format_scad_value(v) for v in value) + "]"
    raise TypeError(
        f"meshio++: openscad: unsupported -D value type {type(value).__name__!r}"
    )


def _normalize_defines(defines):
    if defines is None:
        return []
    items = defines.items() if isinstance(defines, dict) else defines
    out = []
    for name, value in items:
        if not isinstance(name, str) or not name:
            raise ValueError(f"meshio++: openscad: invalid -D variable name {name!r}")
        out.append((name, _format_scad_value(value)))
    return out


def available(binary=""):
    """Return whether an ``openscad`` executable can be found for ``.scad`` scripts."""
    if _core is None or not hasattr(_core, "openscad_available"):
        return False
    return bool(_core.openscad_available(str(binary) if binary else ""))


def read(
    filename,
    deflection=0.0,
    angular_deflection=0.5,
    heal=False,
    sew_tolerance=0.0,
    use_max_fn=16,
    defines=None,
    backend="",
    library_paths=None,
    binary="",
    timeout_ms=120000,
):
    """Read an OpenSCAD ``.scad`` or ``.csg`` file as a CAD triangulation and B-rep.

    :param deflection: chordal deflection (length; at most 0 takes 1e-3 of the
        bounding-box diagonal).
    :param angular_deflection: angular deflection in radians.
    :param heal: run ``ShapeFix_Shape`` and sewing before extracting NURBS.
    :param sew_tolerance: sewing tolerance (length; 0 automatic when ``heal``).
    :param use_max_fn: faceting threshold (default 16): cylinders resolving to
        at most ``use_max_fn`` segments become faceted N-gon prisms; above it
        they become analytic cylinders.
    :param defines: mapping or sequence of ``(name, value)`` overrides passed
        to ``openscad -D name=value`` (``.scad`` only).
    :param backend: OpenSCAD geometry engine (``""`` / ``"auto"``, ``"cgal"``,
        or ``"manifold"``; falls back to ``OPENSCAD_BACKEND``).
    :param library_paths: sequence of directories prepended to ``OPENSCADPATH``.
    :param binary: explicit path to the ``openscad`` binary; empty checks
        ``OPENSCAD_BINARY``, ``MESHIOPLUSPLUS_OPENSCAD``, and ``PATH``.
    :param timeout_ms: evaluation timeout in milliseconds (default 120000).
    :raises NotImplementedError: without OpenCASCADE, or for ``.scad`` without
        an installed ``openscad`` executable.
    """
    if is_buffer(filename, "r"):
        raise NotImplementedError("meshio++: openscad: reading needs a file path")
    from .._plugins import load_plugins

    load_plugins()
    reader = getattr(_core, "openscad_read", None) if _core is not None else None
    if reader is None or not getattr(_core, "__has_occt__", False):
        raise NotImplementedError(f"meshio++: openscad: {_NEEDS_OCCT}")
    lib_paths = [str(p) for p in library_paths] if library_paths else []
    return reader(
        str(filename),
        float(deflection),
        float(angular_deflection),
        bool(heal),
        float(sew_tolerance),
        int(use_max_fn),
        _normalize_defines(defines),
        str(backend) if backend else "",
        lib_paths,
        str(binary) if binary else "",
        int(timeout_ms),
    )


register_format("openscad", [".scad", ".csg"], read, {})

__all__ = ["available", "read"]
