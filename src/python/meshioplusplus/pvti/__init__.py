"""VTK XML parallel index ``.pvti``: a whole structured grid placed from its pieces. The C++ core reads and writes it, with a Python twin."""

from .. import _pvtk_structured as _ps
from .._helpers import register_format


def read(filename, piece=None):
    """Read a ``.pvti`` index: every piece placed by its ``Extent`` in ``WholeExtent``
    (shared planes become one layer of points), one ``piece_<i>`` cell region each, or
    one piece with ``piece=``."""
    return _ps.read_with_core(filename, "pvti", piece=piece)


def write(filename, mesh, binary=True, **kwargs):
    """Write a ``.pvti`` index and its ``.vti`` piece(s), splitting by
    ``partition:part`` when every part is an axis-aligned box."""
    _ps.write_with_core(filename, mesh, "pvti", binary=binary, **kwargs)


register_format("pvti", [".pvti"], read, {"pvti": write})

__all__ = ["read", "write"]
