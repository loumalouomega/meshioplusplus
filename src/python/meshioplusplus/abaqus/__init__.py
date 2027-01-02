from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._abaqus import read as _py_read
from ._abaqus import write as _py_write


def read(filename):
    """Read an Abaqus .inp file.

    The C++ core handles the whole format the Python reference does — ``*NODE``,
    ``*ELEMENT`` (including a trailing ``ELSET=``), ``*NSET``/``*ELSET`` (with
    ``GENERATE`` and set-of-set references) and ``*INCLUDE`` — plus ``*SURFACE``,
    which becomes a ``side`` region. A deck of ``*PART``s placed by the
    ``*INSTANCE``s of an ``*ASSEMBLY`` is read part by part, with regions named
    ``<assembly>/<instance>/<set>`` and each instance's placement in
    ``field_data["abaqus:transform:<assembly>/<instance>"]``. The Python reader
    stays as the fallback for anything the C++ path raises on.
    """
    if not is_buffer(filename, "r"):
        try:
            return _core.abaqus_read(str(filename))
        except Exception as exc:
            if not core_declined(exc, "abaqus", "read", filename):
                raise
    return _py_read(filename)


def write(filename, mesh, float_fmt=None, translate_cell_names=True):
    """Write an Abaqus .inp file.

    Coordinates take at most 20 characters, the most Abaqus and CalculiX read: the shortest
    text that reads back as the number, or the most digits that fit. ``float_fmt`` is a format
    specification to use instead, such as ``".16e"``. Named regions are written as ``*NSET`` / ``*ELSET`` / ``*SURFACE``, so a mesh
    carrying sets no longer needs the Python writer.
    """
    if float_fmt is None and translate_cell_names and not is_buffer(filename, "w"):
        try:
            _core.abaqus_write(str(filename), mesh)
            return
        except Exception as exc:
            if not core_declined(exc, "abaqus", "write", filename):
                raise
    return _py_write(
        filename, mesh, float_fmt=float_fmt, translate_cell_names=translate_cell_names
    )


register_format("abaqus", [".inp"], read, {"abaqus": write})

__all__ = ["read", "write"]
