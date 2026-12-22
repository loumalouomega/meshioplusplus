"""FreeSurfer surfaces (roadmap 2.4.4): C++ core for real file paths, the Python
reference otherwise."""

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._freesurfer import read as _py_read
from ._freesurfer import write as _py_write
from ._freesurfer import write_annot as _py_write_annot
from ._freesurfer import write_curv as _py_write_curv


def read(filename, curv=None, annot=None):
    """Read a FreeSurfer triangle surface (``lh.pial``, ``rh.white``, ...).

    ``curv`` names curv files (``lh.thickness``...), each read as point data named
    after the file without its ``lh.``/``rh.`` prefix; ``annot`` names an annot file,
    read as the ``freesurfer:annot`` point data (structure index, -1 for none) and
    one point region per colour-table entry.
    """
    if isinstance(curv, (str, bytes)) or hasattr(curv, "__fspath__"):
        curv = [curv]
    try:
        return _core.freesurfer_read(
            str(filename),
            [str(c) for c in curv or []],
            "" if annot is None else str(annot),
        )
    except Exception as exc:
        if not core_declined(exc, "freesurfer", "read", filename):
            raise
    return _py_read(filename, curv=curv, annot=annot)


def write(filename, mesh):
    """Write one triangle block as a FreeSurfer triangle surface."""
    try:
        _core.freesurfer_write(str(filename), mesh)
        return
    except Exception as exc:
        if not core_declined(exc, "freesurfer", "write", filename):
            raise
    _py_write(filename, mesh)


def write_curv(filename, mesh, array_name):
    """Write a scalar ``point_data`` array as a new-format FreeSurfer ``.curv`` file."""
    try:
        _core.freesurfer_write_curv(str(filename), mesh, str(array_name))
        return
    except Exception as exc:
        if not core_declined(exc, "freesurfer", "write_curv", filename):
            raise
    _py_write_curv(filename, mesh, array_name)


def write_annot(filename, mesh, array_name="freesurfer:annot"):
    """Write point parcellation labels and colour table as a FreeSurfer ``.annot`` file."""
    try:
        _core.freesurfer_write_annot(str(filename), mesh, str(array_name))
        return
    except Exception as exc:
        if not core_declined(exc, "freesurfer", "write_annot", filename):
            raise
    _py_write_annot(filename, mesh, array_name=array_name)


register_format(
    "freesurfer",
    [".pial", ".white", ".inflated", ".orig", ".smoothwm", ".sphere"],
    read,
    {"freesurfer": write},
)

__all__ = ["read", "write", "write_curv", "write_annot"]
