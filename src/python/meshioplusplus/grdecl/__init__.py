"""Eclipse ``.grdecl`` corner-point decks (roadmap 2.4.11): C++ core for real file
paths, the Python reference otherwise."""

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._grdecl import read as _py_read
from ._grdecl import write as _py_write


def read(
    filename,
    pinch_tolerance=0.0,
    drop_inactive=False,
    mapaxes=False,
    points_only=False,
    arrays=None,
    time_step=0,
):
    """Read a corner-point deck and the files it ``INCLUDE``s as hexahedra, ``i``
    fastest, with ``z`` the depth.

    Keywords with one value per cell (``PORO``, ``SATNUM``) are cell data under their
    own names, ``ACTNUM`` is ``eclipse:actnum``; the dimensions, pillars, map axes and
    non-neighbour connections are ``eclipse:*`` field data. ``pinch_tolerance`` merges
    corners of one pillar closer in depth than it, ``drop_inactive`` leaves out the cells
    ``ACTNUM`` switches off, and ``mapaxes`` moves the points to map coordinates.
    """
    if arrays is not None:
        arrays = list(arrays)
    try:
        return _core.grdecl_read(
            str(filename),
            pinch_tolerance=pinch_tolerance,
            drop_inactive=drop_inactive,
            mapaxes=mapaxes,
            points_only=points_only,
            arrays=arrays,
            time_step=time_step,
        )
    except Exception as exc:
        if not core_declined(exc, "grdecl", "read", filename):
            raise
    return _py_read(
        filename,
        pinch_tolerance=pinch_tolerance,
        drop_inactive=drop_inactive,
        mapaxes=mapaxes,
        points_only=points_only,
        arrays=arrays,
        time_step=time_step,
    )


def write(filename, mesh, dims=None):
    """Write ``nx * ny * nz`` hexahedra whose points lie on straight pillars. ``dims``
    are the cells along each axis, by default ``field_data["eclipse:dims"]`` or
    ``meshio:structured:0``; cell data goes out under names of up to 8 capitals."""
    try:
        _core.grdecl_write(
            str(filename), mesh, None if dims is None else [int(n) for n in dims]
        )
        return
    except Exception as exc:
        if not core_declined(exc, "grdecl", "write", filename):
            raise
    _py_write(filename, mesh, dims=dims)


register_format("grdecl", [".grdecl"], read, {"grdecl": write})

__all__ = ["read", "write"]
