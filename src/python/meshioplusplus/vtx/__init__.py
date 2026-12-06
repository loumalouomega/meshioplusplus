from .. import _core
from .._helpers import register_format
from . import _fides
from ._vtx import read as _py_read
from ._vtx import time_values as _py_time_values
from ._write import SeriesWriter as _PySeriesWriter
from ._write import write as _py_write

_HAS_ADIOS2 = getattr(_core, "__has_adios2__", False)


def read(
    filename, points_only=False, arrays=None, time_step=0, ghosts="keep", schema="auto"
):
    """Read one step of a DOLFINx VTX file (an ADIOS2 ``.bp`` directory).

    ``schema`` is ``"auto"`` (a file with a ``Fides_Data_Model`` attribute is read as
    Fides, any other as VTX), ``"vtx"`` or ``"fides"`` (the ``unstructured_single``,
    ``unstructured``, ``uniform`` and ``rectilinear`` data models; ``ghosts`` does not
    apply).

    The steps are the file's ADIOS2 steps, each with its time in
    ``field_data["meshio:time"]``; a step without mesh variables (a
    ``VTXMeshPolicy.reuse`` file) takes the mesh of the last step that has one.
    The MPI ranks' blocks are concatenated as ParaView merges them;
    ``ghosts="drop"`` instead welds every ghost point onto its owner through
    ``vtkOriginalPointIds``, which gives the serial mesh.

    Needs a core built with ``MESHIOPLUSPLUS_WITH_ADIOS2=ON`` or the ``adios2``
    Python package (``pip install meshioplusplus[adios2]``).
    """
    # No fallback from a core built with ADIOS2: the native reader is the whole
    # of this format, and the Python twin would load the `adios2` package's own
    # ADIOS2 libraries into a process that already holds the core's.
    if schema not in ("auto", "vtx", "fides"):
        raise ValueError(
            f"meshio++: schema must be 'auto', 'vtx' or 'fides', got '{schema}'"
        )
    if _HAS_ADIOS2:
        # the native reader tells the schemas apart by the file's attributes
        return _core.vtx_read(
            str(filename),
            points_only=points_only,
            arrays=arrays,
            time_step=time_step,
            ghosts=ghosts,
        )
    if schema == "fides" or (schema == "auto" and _is_fides(filename)):
        return _fides.read(filename, points_only, arrays, time_step)
    return _py_read(filename, points_only, arrays, time_step, ghosts)


def _is_fides(filename):
    """Whether a ``.bp`` file carries the Fides schema (needs the ``adios2`` package)."""
    try:
        return _fides.is_fides(filename)
    except (
        Exception
    ):  # NOSONAR  # noqa: BLE001: not readable here, the VTX reader reports it
        return False


def time_values(filename):
    """The ``step`` time of every step (the step index where it is absent)."""
    if _HAS_ADIOS2:
        return list(_core.vtx_time_values(str(filename)))
    if _is_fides(filename):
        return _fides.time_values(filename)
    return _py_time_values(filename)


def write(filename, mesh, schema="vtx"):
    """Write a DOLFINx VTX file (an ADIOS2 ``.bp`` directory) holding one step:
    the mesh at ``field_data["meshio:time"]`` in ``VTXWriter``'s layout (a
    ``vtk.xml`` schema, ``geometry``, ``connectivity``, ``types``, one variable
    per point or cell array). Cells are written as the ``VTK_LAGRANGE_*`` types
    DOLFINx uses where the node order allows. A mesh of several cell types, or
    whose cells carry ``partition:part`` values of several parts, is one block per
    cell type (and part), each holding the points it uses, with the ghost arrays
    and the ``meshio.shared_points`` attribute that make the reader weld them
    back into one mesh. ``schema="fides"`` writes ParaView's Fides schema instead
    (``Fides_*`` attributes; ``unstructured_single`` for one cell type, else
    ``unstructured``) for ``FidesReader``. Needs a core built with ``MESHIOPLUSPLUS_WITH_ADIOS2=ON``
    or the ``adios2`` Python package (``pip install meshioplusplus[adios2]``).
    """
    if schema not in ("vtx", "fides"):
        raise ValueError(f"meshio++: schema must be 'vtx' or 'fides', got '{schema}'")
    if _HAS_ADIOS2:
        if schema == "fides":
            return _core.fides_write(str(filename), mesh)
        return _core.vtx_write(str(filename), mesh)
    if schema == "fides":
        return _fides.write(filename, mesh)
    return _py_write(filename, mesh)


class SeriesWriter:
    """Write a time series into one VTX file, a step per mesh;
    ``write_sequence(path, steps, file_format="vtx")`` uses it. ``mesh_policy``
    is DOLFINx's ``VTXMeshPolicy``: ``"update"`` (the default) writes the mesh at
    every step, ``"reuse"`` at the first only, which needs the same points and
    cells at every step (``write_sequence(..., mesh_policy="reuse")`` passes it on).
    ``schema="fides"`` writes the Fides schema (see ``write``), the mesh at every step.

    >>> with meshioplusplus.vtx.SeriesWriter("u.bp") as w:
    ...     for time, mesh in steps:
    ...         w.write(time, mesh)
    """

    def __init__(self, filename, mesh_policy="update", schema="vtx"):
        if schema not in ("vtx", "fides"):
            raise ValueError(
                f"meshio++: schema must be 'vtx' or 'fides', got '{schema}'"
            )
        if schema == "fides" and mesh_policy != "update":
            raise ValueError("meshio++: the Fides schema writes the mesh at every step")
        if _HAS_ADIOS2:
            self._core = (
                _core.FidesSeriesWriter(str(filename))
                if schema == "fides"
                else _core.VtxSeriesWriter(str(filename), mesh_policy)
            )
            self._py = None
        elif schema == "fides":
            self._core, self._py = None, _fides.SeriesWriter(filename)
        else:
            self._core, self._py = None, _PySeriesWriter(filename, mesh_policy)

    def write(self, time, mesh):
        if self._core is not None:
            self._core.write(float(time), mesh)
        else:
            self._py.write(time, mesh)

    def close(self):
        if self._core is not None:
            self._core.finalize()
            self._core = None
        if self._py is not None:
            self._py.close()
            self._py = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


register_format("vtx", [".bp"], read, {"vtx": write})

__all__ = ["read", "write", "time_values", "SeriesWriter"]
