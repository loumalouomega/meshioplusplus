"""UGRID-conventions NetCDF meshes (roadmap 2.4.3.2): C++ core for real file paths,
the ``netCDF4`` reference otherwise."""

from .. import _core  # noqa: F401
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from .._shims import time_values_shim, write_shim
from ._ugrid_nc import SeriesWriter as _PySeriesWriter
from ._ugrid_nc import read as _py_read  # noqa: F401
from ._ugrid_nc import time_values as _py_time_values  # noqa: F401
from ._ugrid_nc import write as _py_write  # noqa: F401

write = write_shim(
    __name__, "ugrid_nc", """Write a 1-D, 2-D, or 3-D mesh as UGRID NetCDF."""
)
time_values = time_values_shim(
    __name__, "ugrid_nc", """Every step's time (empty for a static file)."""
)


def read(filename, time_step: int = 0, piece=None):
    """Read a UGRID NetCDF mesh: one ``mesh_topology``'s nodes, volumes
    (tetra/pyramid/wedge/hexahedron), faces (grouped by node count) and edges,
    its ``node``/``volume``/``face``/``edge`` data, and one step of a time
    series (``time_step``; 0 is the first, negatives count from the end, its
    time in ``field_data["meshio:time"]``).

    ``piece`` picks the mesh of a file with several, such as the 1-D and 2-D
    meshes of a Delft3D-FM model, by position (0 is the first in the file,
    negatives count from the end). By default the first of the highest dimension
    is read, with a warning that names the others.
    """
    if not is_buffer(filename, "r"):
        try:
            return _core.ugrid_nc_read(str(filename), int(time_step), piece)
        except Exception as exc:
            if not core_declined(exc, "ugrid_nc", "read", filename):
                raise
    return _py_read(filename, time_step=time_step, piece=piece)


class SeriesWriter:
    """Write a multi-step UGRID NetCDF file (uses C++ core when available)."""

    def __init__(self, filename):
        self._filename = str(filename)
        self._cpp = None
        self._py = None
        if hasattr(_core, "UgridNcSeriesWriter"):
            try:
                self._cpp = _core.UgridNcSeriesWriter(self._filename)
            except Exception as exc:
                if not core_declined(exc, "ugrid_nc", "write", self._filename):
                    raise
        if self._cpp is None:
            self._py = _PySeriesWriter(self._filename)

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()

    def write_points_cells(self, mesh):
        if self._cpp is not None:
            self._cpp.write_points_cells(mesh)
        else:
            self._py.write_points_cells(mesh)

    def write_data(self, time, mesh):
        if self._cpp is not None:
            self._cpp.write_data(float(time), mesh)
        else:
            self._py.write_data(
                float(time), point_data=mesh.point_data, cell_data=mesh.cell_data
            )

    def write_step(self, time, mesh):
        if self._cpp is not None:
            self._cpp.write_step(float(time), mesh)
        else:
            self._py.write_step(float(time), mesh)

    def write(self, time, mesh):
        self.write_step(time, mesh)

    def close(self):
        if self._cpp is not None:
            self._cpp.close()
        elif self._py is not None:
            self._py.close()


register_format("ugrid_nc", [".nc"], read, {"ugrid_nc": write})

__all__ = ["read", "write", "time_values", "SeriesWriter"]
