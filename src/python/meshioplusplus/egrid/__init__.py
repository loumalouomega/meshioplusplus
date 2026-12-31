"""Eclipse binary ``.egrid`` grids with their ``.init`` and ``.unrst`` results (roadmap
2.4.11): C++ core for real file paths, the Python reference otherwise."""

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._egrid import read as _py_read
from ._egrid import time_values as _py_time_values
from ._egrid import write as _py_write


def read(
    filename,
    pinch_tolerance=0.0,
    drop_inactive=False,
    mapaxes=False,
    siblings=True,
    points_only=False,
    arrays=None,
    time_step=0,
):
    """Read a corner-point grid as hexahedra, as :func:`meshioplusplus.grdecl.read`
    does, with the results beside it.

    The static arrays of the ``.init`` and one report step of the ``.unrst`` (or of the
    ``.x0000`` files) become cell data, NaN (0 for integers) on inactive cells;
    ``time_step`` picks the step (negatives from the end), its time in
    ``field_data["meshio:time"]``. ``siblings=False`` reads the grid alone.
    """
    if arrays is not None:
        arrays = list(arrays)
    options = {
        "pinch_tolerance": pinch_tolerance,
        "drop_inactive": drop_inactive,
        "mapaxes": mapaxes,
        "siblings": siblings,
        "points_only": points_only,
        "arrays": arrays,
        "time_step": time_step,
    }
    try:
        return _core.egrid_read(str(filename), **options)
    except Exception as exc:
        if not core_declined(exc, "egrid", "read", filename):
            raise
    return _py_read(filename, **options)


def time_values(filename):
    """The time of every report step beside a grid, as ``DOUBHEAD`` has it (days)."""
    try:
        return list(_core.egrid_time_values(str(filename)))
    except Exception as exc:
        if not core_declined(exc, "egrid", "read", filename):
            raise
    return _py_time_values(filename)


def write(filename, mesh, dims=None):
    """Write ``nx * ny * nz`` hexahedra whose points lie on straight pillars, in single
    precision, and their cell data as the ``.init`` beside the file (active cells only).
    ``dims`` as in :func:`meshioplusplus.grdecl.write`."""
    try:
        _core.egrid_write(
            str(filename), mesh, None if dims is None else [int(n) for n in dims]
        )
        return
    except Exception as exc:
        if not core_declined(exc, "egrid", "write", filename):
            raise
    _py_write(filename, mesh, dims=dims)


register_format("egrid", [".egrid"], read, {"egrid": write})

__all__ = ["read", "write", "time_values"]
