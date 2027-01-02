"""Nek5000 / NekRS binary .re2 meshes and #std .fld fields (roadmap 2.4.9.2)."""

from .. import _core  # noqa: F401
from .._helpers import register_format
from .._shims import plain_shims, series_read_shim, time_values_shim
from ._nek5000 import read as _py_read  # noqa: F401
from ._nek5000 import time_values as _py_time_values  # noqa: F401
from ._nek5000 import write as _py_write  # noqa: F401

read = series_read_shim(
    __name__,
    "nek5000",
    """Read a Nek5000 / NekRS ``.re2`` mesh, ``#std`` field file (``.fld``,
    ``run0.f00001``) or ``.nek5000`` file, whose steps ``time_step`` picks from.

    A step that several files hold is read whole, and one without coordinates takes them
    from another step of the run beside it.
    """,
)
_, write = plain_shims(
    __name__,
    "nek5000",
    "",
    """Write a 2-D quad or 3-D hexahedron mesh as a Nek5000 ``#v002`` ``.re2`` file.

    Side regions are the boundary conditions, by their tags (``W``, ``v``, ...); a name
    ``bc2:t`` is a condition of the second solved field, the temperature.
    """,
)
time_values = time_values_shim(
    __name__,
    "nek5000",
    """The times of the steps a ``.nek5000`` file lists, or of a field file.""",
)

register_format("nek5000", [".re2", ".fld", ".nek5000"], read, {"nek5000": write})

__all__ = ["read", "write", "time_values"]
