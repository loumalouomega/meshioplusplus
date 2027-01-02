from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._exodus import TimeSeriesWriter as _PyTimeSeriesWriter
from ._exodus import read as _py_read
from ._exodus import write as _py_write

_HAS_NETCDF = getattr(_core, "__has_netcdf__", False)

TimeSeriesWriter = getattr(_core, "ExodusTimeSeriesWriter", _PyTimeSeriesWriter)


def read(filename, time_step=0, piece=None):
    """Read an Exodus II file (C++ core when built with netCDF, Python fallback).

    :param time_step: which step of a multi-step file to materialize; 0 (the
        default) is the first, negative counts from the end. Out of range is an
        error naming the available count.
    :param piece: for a Nemesis family (``mesh.e.4.0`` and its siblings, which a
        read of any member or of the missing base reads whole, merged by the
        number maps), read this member alone; negative counts from the end.
    """
    if _HAS_NETCDF and not is_buffer(filename, "r"):
        try:
            return _core.exodus_read(str(filename), time_step=time_step, piece=piece)
        except Exception as exc:
            # A recognised refusal from the core retries on the Python twin (see
            # `core_declined`). A genuine user error (an out-of-range time step)
            # is not lost -- the twin implements the same rule and raises the
            # same way, so declining costs a slower answer, not a wrong one.
            if not core_declined(exc, "exodus", "read", filename):
                raise
    return _py_read(filename, time_step=time_step, piece=piece)


def write(filename, mesh):
    """Write an Exodus II file (C++ core when built with netCDF, Python fallback)."""
    # `mesh.info` and `mesh.qa_records` (the file's info and QA records) ride the
    # binding's ExodusInfo side channel, so both engines write them.
    if _HAS_NETCDF and not is_buffer(filename, "w"):
        try:
            _core.exodus_write(str(filename), mesh)
            return
        except Exception as exc:
            if not core_declined(exc, "exodus", "write", filename):
                raise
    return _py_write(filename, mesh)


register_format(
    "exodus", [".e", ".exo", ".ex2", ".exii", ".g", ".gen"], read, {"exodus": write}
)

__all__ = ["read", "write", "TimeSeriesWriter"]
