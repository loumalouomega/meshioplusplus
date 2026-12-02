"""Nek5000 / NekRS binary .re2 mesh and #std .fld spectral-element format (roadmap 2.4.9.2)."""

from .. import _core  # noqa: F401
from .._helpers import register_format
from .._shims import plain_shims
from ._nek5000 import read as _py_read  # noqa: F401
from ._nek5000 import write as _py_write  # noqa: F401

read, write = plain_shims(
    __name__,
    "nek5000",
    """Read a Nek5000 / NekRS binary ``.re2`` mesh (``#v002``/``#v004``) or ``#std``
    ``.fld``/``.f00001`` spectral-element field file.""",
    """Write a 2-D quad or 3-D hexahedron mesh as a Nek5000 ``#v002`` ``.re2`` file.""",
)

register_format("nek5000", [".re2", ".fld"], read, {"nek5000": write})

__all__ = ["read", "write"]
