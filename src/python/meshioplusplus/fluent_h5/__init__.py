"""Ansys Fluent HDF5 case and data files (.cas.h5, .msh.h5, .dat.h5)."""

from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._fluent_h5 import read as _py_read
from ._fluent_h5 import write as _py_write


def read(filename, data=None, sibling_data=True):
    """Read an Ansys Fluent HDF5 case (``.cas.h5``) or mesh (``.msh.h5``) (C++ core,
    Python fallback).

    ``data`` names a ``.dat.h5`` file whose variables become cell data (NaN on the
    cells a variable has no value for); a ``.cas.h5`` reads the ``.dat.h5`` beside it
    unless ``sibling_data=False``. The mesh, the regions and the names are those
    :func:`meshioplusplus.ansys.read` gives a legacy ``.cas``.
    """
    if not is_buffer(filename, "r") and hasattr(_core, "fluent_h5_read"):
        try:
            return _core.fluent_h5_read(
                str(filename), "" if data is None else str(data), bool(sibling_data)
            )
        except Exception as exc:
            if not core_declined(exc, "fluent_h5", "read", filename):
                raise
    return _py_read(filename, data=data, sibling_data=sibling_data)


def write(filename, mesh):
    """Write a mesh as an Ansys Fluent HDF5 case (C++ core, Python fallback).

    The cells, zones, names and types are those :func:`meshioplusplus.ansys.write` gives
    a legacy file. A ``.cas.h5`` gets its cell data in the ``.dat.h5`` beside it, each
    array under Fluent's name for it (``pressure`` is ``SV_P``) or its own; a
    ``.msh.h5`` holds the mesh alone.
    """
    if hasattr(_core, "fluent_h5_write"):
        try:
            _core.fluent_h5_write(str(filename), mesh)
            return
        except Exception as exc:
            if not core_declined(exc, "fluent_h5", "write", filename):
                raise
    _py_write(filename, mesh)


register_format("fluent_h5", [".cas.h5", ".msh.h5"], read, {"fluent_h5": write})

__all__ = ["read", "write"]
