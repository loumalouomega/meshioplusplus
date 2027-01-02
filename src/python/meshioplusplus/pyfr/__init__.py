"""PyFR HDF5 mesh (.pyfrm) and solution (.pyfrs) format (roadmap 2.4.9.1)."""

import os

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._pyfr import read as _py_read
from ._pyfr import write as _py_write


def read(filename, solution=None, discontinuous=False):
    """Read a PyFR ``.pyfrm`` HDF5 mesh.

    ``solution`` names a ``.pyfrs`` file whose values are read with it, as a mean per
    cell. With ``discontinuous`` every element gets nodes of its own and the values are
    the solution's polynomials at them, as point data.
    """
    if isinstance(filename, (str, os.PathLike)) and hasattr(_core, "pyfr_read"):
        sol = os.fspath(solution) if solution is not None else ""
        try:
            return _core.pyfr_read(
                os.fspath(filename), solution=sol, discontinuous=discontinuous
            )
        except Exception as exc:
            if not core_declined(exc, "pyfr", "read", filename):
                raise
    return _py_read(filename, solution=solution, discontinuous=discontinuous)


def write(filename, mesh):
    """Write a mesh as a PyFR ``.pyfrm`` HDF5 file."""
    if isinstance(filename, (str, os.PathLike)) and hasattr(_core, "pyfr_write"):
        try:
            return _core.pyfr_write(os.fspath(filename), mesh)
        except Exception as exc:
            if not core_declined(exc, "pyfr", "write", filename):
                raise
    return _py_write(filename, mesh)


register_format("pyfr", [".pyfrm"], read, {"pyfr": write})

__all__ = ["read", "write"]
