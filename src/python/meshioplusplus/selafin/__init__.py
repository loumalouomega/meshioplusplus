"""TELEMAC Selafin results (roadmap 2.4.3.4): C++ core for real file paths, the
Python reference otherwise."""

from .. import _core  # noqa: F401
from .._fallback import core_declined
from .._helpers import register_format
from .._shims import series_shims
from ._selafin import SeriesWriter as _PySeriesWriter
from ._selafin import read as _py_read  # noqa: F401
from ._selafin import time_values as _py_time_values  # noqa: F401
from ._selafin import write as _py_write  # noqa: F401

read, write, time_values = series_shims(
    __name__,
    "selafin",
    """Read a Selafin file's mesh and one time step (0 the first, negatives from the
    end): each variable is point data, its unit in ``field_data["selafin:unit:*"]``;
    ``IPOBO`` is ``selafin:ipobo``; a 3-D file's ``ELEVATION Z`` is the points' z.""",
    """Write a 2-D triangle or quad mesh as a one-step double-precision Selafin file.""",
    """Every complete step's time.""",
    selective=False,
)


class SeriesWriter:
    """Streaming multi-step writer for TELEMAC Selafin (``.slf``) time series."""

    def __init__(self, filename):
        self._filename = str(filename)
        self._cpp = None
        self._py = None
        if hasattr(_core, "SelafinSeriesWriter"):
            try:
                self._cpp = _core.SelafinSeriesWriter(self._filename)
            except Exception as exc:
                if not core_declined(exc, "selafin", "write", self._filename):
                    raise
        if self._cpp is None:
            self._py = _PySeriesWriter(self._filename)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False

    def write(self, time, mesh):
        if self._cpp is not None:
            self._cpp.write(float(time), mesh)
        else:
            self._py.write(float(time), mesh)

    def close(self):
        if self._cpp is not None:
            self._cpp.close()
        elif self._py is not None:
            self._py.close()

    @property
    def num_steps(self):
        return self._cpp.num_steps if self._cpp is not None else self._py.num_steps


register_format("selafin", [".slf", ".srf"], read, {"selafin": write})

__all__ = ["read", "write", "time_values", "SeriesWriter"]
