from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._amrex import read as _py_read
from ._amrex import write as _py_write


def read(filename, points_only=False, arrays=None, time_step=0):
    """Read an AMReX (BoxLib) plotfile: the directory, or the ``Header`` in it.

    One cell block per level, the coarsest first, box after box, each box with nodes of
    its own. ``cell_data["vtkhdf:amr:level"]`` and ``cell_data["vtkhdf:amr:blanked"]``
    (1 where a finer level covers the cell) are what :mod:`meshioplusplus.vtkhdf` makes
    of an ``OverlappingAMR``, which such a mesh can be written as. The variables become
    cell data (``amrexvec_<name>_x``, ``_y``, ``_z`` the vector ``<name>``), nodal
    multifabs point data, and the time ``field_data["meshio:time"]``. Particles are not
    read. A plotfile is one step, so ``time_step`` is 0 or -1.
    """
    if not is_buffer(filename, "r"):
        try:
            return _core.amrex_read(
                str(filename),
                points_only=points_only,
                arrays=arrays,
                time_step=time_step,
            )
        except Exception as exc:
            if not core_declined(exc, "amrex", "read", filename):
                raise
    return _py_read(
        filename, points_only=points_only, arrays=arrays, time_step=time_step
    )


def write(filename, mesh):
    """Write a mesh of lattices as an AMReX plotfile, creating the directory if needed.

    The mesh has one block of hexahedra or quads per level, the coarsest first, laid out
    as :func:`read` makes them; a single uniform grid is one level. Cell data become the
    variables and point data a nodal multifab, all as 64-bit reals.
    """
    if not is_buffer(filename, "w"):
        try:
            _core.amrex_write(str(filename), mesh)
            return
        except Exception as exc:
            if not core_declined(exc, "amrex", "write", filename):
                raise
    return _py_write(filename, mesh)


# A directory, not a file: no extension maps to it; sniff_format finds it.
register_format("amrex", [], read, {"amrex": write})

__all__ = ["read", "write"]
