"""The Fides schema of ``vtx``: ADIOS2 ``.bp`` files ParaView's ``FidesReader`` opens.

Fides (the ADIOS2 visualization schema ParaView's ``FidesWriter`` writes) describes a
mesh with ``Fides_*`` attributes that name the ADIOS variables holding it, where
DOLFINx's VTX layout (``_vtx.py``, ``_write.py``) describes it with a ``vtk.xml``
attribute. This module writes the ``unstructured_single`` and ``unstructured`` data
models and reads those plus ``uniform`` and ``rectilinear`` (read as the points and
hexahedra, quads or lines of the grid), one step of the file per mesh.

The Python twin of the Fides half of ``src/cpp/src/formats/vtx.cpp``.
"""

from __future__ import annotations

import numpy as np

from .. import _ghosts  # noqa: F401  (keeps the ghost names importable from here)
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._files import is_buffer
from .._mesh import Mesh
from .._vtk_common import meshio_to_vtk_order, meshio_to_vtk_type, vtk_cells_from_data

__all__ = ["is_fides", "read", "write", "time_values", "SeriesWriter"]

TIME_KEY = "meshio:time"
# Fides_Cell_Type name <-> VTK id, the cell types of the unstructured_single model
_SINGLE = {
    "vertex": 1,
    "line": 3,
    "triangle": 5,
    "quad": 9,
    "tetrahedron": 10,
    "hexahedron": 12,
    "wedge": 13,
    "pyramid": 14,
}
_SINGLE_NAME = {v: k for k, v in _SINGLE.items()}
_RESERVED = {"coordinates", "connectivity", "cell_types", "num_verts", "time"}


def _adios2():
    from .._interop import _require

    return _require("adios2", "adios2", "reading or writing a Fides (.bp) file")


def _rfail(message):
    raise ReadError(f"VTX (.bp, Fides): {message}")


def _wfail(message):
    raise WriteError(f"VTX (.bp, Fides): {message}")


def _strings(stream, name):
    value = stream.read_attribute_string(name)
    if isinstance(value, str):
        return [value]
    return [str(v) for v in value]


def is_fides(filename):
    """True when the file carries a ``Fides_Data_Model`` attribute."""
    adios2 = _adios2()
    found = False
    with adios2.Stream(str(filename), "r") as stream:
        for _ in stream.steps():
            found = found or "Fides_Data_Model" in stream.available_attributes()
    return found


# --------------------------------------------------------------------- write


class _Model:
    def __init__(self, mesh):
        points = np.asarray(mesh.points, dtype=np.float64)
        n = len(points)
        points = points.reshape(n, -1)
        self.points = np.zeros((n, 3))
        self.points[:, : min(3, points.shape[1])] = points[:, :3]
        conns, types, counts = [], [], []
        for block in mesh.cells:
            data = np.asarray(block.data, dtype=np.int64)
            if not len(data):
                continue
            if block.type not in meshio_to_vtk_type:
                _wfail(f"cell type '{block.type}' has no VTK type")
            if data.min() < 0 or data.max() >= n:
                _wfail(
                    f"a '{block.type}' cell refers to a point the mesh does not have"
                )
            order = meshio_to_vtk_order(block.type)
            if order is not None and data.shape[1] == len(order):
                data = data[:, order]
            conns.append(data.ravel())
            types.append(np.full(len(data), meshio_to_vtk_type[block.type], np.uint8))
            counts.append(np.full(len(data), data.shape[1], np.int32))
        if not conns:
            _wfail("the mesh has no cells")
        self.connectivity = np.concatenate(conns)
        self.types = np.concatenate(types)
        self.counts = np.concatenate(counts)
        self.ncells = len(self.types)
        kinds = np.unique(self.types)
        self.single = len(kinds) == 1 and int(kinds[0]) in _SINGLE_NAME
        self.point_names, self.cell_names = [], []
        for name in sorted(mesh.point_data):
            if _usable(name, mesh.point_data[name], n, "point"):
                self.point_names.append(name)
        self.cell = {}
        for name in sorted(mesh.cell_data):
            arrays = [np.asarray(a) for a in mesh.cell_data[name]]
            joined = np.concatenate(arrays) if arrays else None
            if _usable(name, joined, self.ncells, "cell"):
                self.cell[name] = joined
                self.cell_names.append(name)
        self.widths = [_width_of(mesh.point_data[n]) for n in self.point_names] + [
            _width_of(self.cell[n]) for n in self.cell_names
        ]
        self.signature = (
            n,
            self.ncells,
            self.single,
            tuple(self.point_names),
            tuple(self.cell_names),
        )

    def write_attributes(self, stream):
        w = stream.write_attribute
        w("Fides_Data_Model", "unstructured_single" if self.single else "unstructured")
        w("Fides_Coordinates_Variable", "coordinates")
        w("Fides_Connectivity_Variable", "connectivity")
        if self.single:
            w("Fides_Cell_Type", _SINGLE_NAME[int(self.types[0])])
        else:
            w("Fides_Cell_Types_Variable", "cell_types")
            w("Fides_Num_Vertices_Variable", "num_verts")
        w("Fides_Time_Variable", "time")
        names = self.point_names + self.cell_names
        if names:
            self.vectors = ["true" if width == 3 else "false" for width in self.widths]
            w("Fides_Variable_List", names)
            w(
                "Fides_Variable_Associations",
                ["points"] * len(self.point_names)
                + ["cell_set"] * len(self.cell_names),
            )
            w("Fides_Variable_Vectors", self.vectors)

    def put_step(self, stream, mesh, time):
        stream.begin_step()
        _put(stream, "time", np.array(float(time)))
        _put(stream, "coordinates", self.points)
        _put(stream, "connectivity", self.connectivity)
        if not self.single:
            _put(stream, "cell_types", self.types)
            _put(stream, "num_verts", self.counts)
        for name in self.point_names:
            _put(stream, name, _storable(mesh.point_data[name]))
        for name in self.cell_names:
            _put(stream, name, _storable(self.cell[name]))
        stream.end_step()


def _width_of(values):
    a = np.asarray(values)
    return a.shape[1] if a.ndim == 2 else 1


def _put(stream, name, values):
    if values.ndim == 0:
        stream.write(name, values)
    else:
        shape = list(values.shape)
        stream.write(name, values, shape, [0] * len(shape), shape)


def _storable(values):
    a = np.ascontiguousarray(values)
    return a.astype(np.uint8) if a.dtype == np.bool_ else a


def _usable(name, values, rows, what):
    if name in _RESERVED:
        warn(
            f"VTX (.bp, Fides): {what} data '{name}' is a reserved name and is not written"
        )
        return False
    a = np.asarray(values)
    if a.dtype.kind not in "fiub" or a.ndim == 0 or a.shape[0] != rows or a.ndim > 2:
        warn(f"VTX (.bp, Fides): {what} data '{name}' is not written")
        return False
    return True


def _time_of(mesh):
    fd = getattr(mesh, "field_data", {}) or {}
    if TIME_KEY in fd:
        return float(np.asarray(fd[TIME_KEY]).reshape(-1)[0])
    return 0.0


def write(filename, mesh):
    """Write one step of a Fides file (an ADIOS2 ``.bp`` directory)."""
    if is_buffer(filename, "w"):
        _wfail("cannot be written to a stream")
    model = _Model(mesh)
    with _adios2().Stream(str(filename), "w") as stream:
        model.write_attributes(stream)
        model.put_step(stream, mesh, _time_of(mesh))


class SeriesWriter:
    """A Fides file with a step per mesh; every step has the first step's mesh
    size, cell kind and array names."""

    def __init__(self, filename):
        if is_buffer(filename, "w"):
            _wfail("cannot be written to a stream")
        self._stream = _adios2().Stream(str(filename), "w")
        self._model = None
        self._steps = 0

    def write(self, time, mesh):
        model = _Model(mesh)
        if self._model is None:
            self._model = model
            model.write_attributes(self._stream)
        elif model.signature != self._model.signature:
            _wfail(
                f"series: step {self._steps}'s points, cells or arrays differ from "
                "the first step's; write one file per step with '{step}'"
            )
        model.put_step(self._stream, mesh, float(time))
        self._steps += 1

    def close(self):
        if self._stream is not None:
            self._stream.close()
            self._stream = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


# ---------------------------------------------------------------------- read


def _grid_cells(counts):
    """The hexahedra, quads or lines of a structured grid of ``counts`` points
    per axis (x fastest, as VTK and Fides number them)."""
    dims = [int(c) for c in counts]
    live = [i for i, c in enumerate(dims) if c > 1]
    idx = np.arange(int(np.prod(dims))).reshape(dims[::-1])  # [z, y, x]
    if not live:
        return "vertex", idx.reshape(-1, 1)
    corners = []

    def pick(offs):
        s = [slice(None)] * 3
        for axis, o in zip(live, offs):
            s[2 - axis] = slice(o, dims[axis] - 1 + o)
        return idx[tuple(s)].ravel()

    if len(live) == 1:
        return "line", np.stack([pick((0,)), pick((1,))], axis=1)
    if len(live) == 2:
        for o in ((0, 0), (1, 0), (1, 1), (0, 1)):
            corners.append(pick(o))
        return "quad", np.stack(corners, axis=1)
    for o in (
        (0, 0, 0),
        (1, 0, 0),
        (1, 1, 0),
        (0, 1, 0),
        (0, 0, 1),
        (1, 0, 1),
        (1, 1, 1),
        (0, 1, 1),
    ):
        corners.append(pick(o))
    return "hexahedron", np.stack(corners, axis=1)


def _axes_points(xs, ys, zs):
    gz, gy, gx = np.meshgrid(zs, ys, xs, indexing="ij")
    return np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)


def _scalar(stream, name):
    return np.asarray(stream.read(name))


def _read_step(filename, step_request, points_only, arrays):
    adios2 = _adios2()
    times = []
    model, option, wanted = None, {}, []
    with adios2.Stream(str(filename), "r") as stream:
        for _ in stream.steps():
            if model is None:
                attrs = stream.available_attributes()
                if "Fides_Data_Model" not in attrs:
                    _rfail(f"'{filename}' has no Fides_Data_Model attribute")
                model = _strings(stream, "Fides_Data_Model")[0]
                option = {
                    n: _strings(stream, n) for n in attrs if n.startswith("Fides_")
                }
            wanted.append(None)
    nsteps = len(wanted)
    if not nsteps:
        _rfail(f"'{filename}' holds no step")
    if not -nsteps <= step_request < nsteps:
        raise ReadError(
            f"meshio++: time step {step_request} requested, but this file has "
            f"{nsteps} time steps"
        )
    step = step_request % nsteps
    time_name = option.get("Fides_Time_Variable", [None])[0]
    names = option.get("Fides_Variable_List", [])
    where = option.get("Fides_Variable_Associations", ["points"] * len(names))
    out = {}
    with adios2.Stream(str(filename), "r") as stream:
        for k, _ in enumerate(stream.steps()):
            var = stream.available_variables()
            if time_name and time_name in var:
                times.append(float(_scalar(stream, time_name).ravel()[0]))
            else:
                times.append(float(k))
            if k != step:
                continue

            def get(key):
                return _scalar(stream, option[key][0])

            if model in ("unstructured_single", "unstructured"):
                points = get("Fides_Coordinates_Variable").astype(np.float64)
                points = points.reshape(-1, 3)
                conn = get("Fides_Connectivity_Variable").astype(np.int64).ravel()
                if model == "unstructured_single":
                    cell = option.get("Fides_Cell_Type", [None])[0]
                    if cell not in _SINGLE:
                        _rfail(f"unknown Fides_Cell_Type '{cell}'")
                    width = _width(_SINGLE[cell])
                    if width is None or len(conn) % width:
                        _rfail("the connectivity does not fit the cell type")
                    types = np.full(len(conn) // width, _SINGLE[cell], np.int64)
                    counts = np.full(len(types), width, np.int64)
                else:
                    types = get("Fides_Cell_Types_Variable").astype(np.int64).ravel()
                    counts = get("Fides_Num_Vertices_Variable").astype(np.int64).ravel()
                    if len(types) != len(counts) or counts.sum() != len(conn):
                        _rfail(
                            "the cell types, vertex counts and connectivity disagree"
                        )
                offsets = np.cumsum(counts)
            elif model == "uniform":
                dims = _scalar(stream, option["Fides_Dimensions"][0]).astype(int)
                org = _scalar(stream, option["Fides_Origin"][0]).astype(float)
                spc = _scalar(stream, option["Fides_Spacing"][0]).astype(float)
                dims = np.resize(np.append(dims.ravel(), [1, 1, 1])[:3], 3)
                axes = [
                    (
                        org.ravel()[i] + spc.ravel()[i] * np.arange(dims[i])
                        if i < org.size
                        else np.zeros(dims[i])
                    )
                    for i in range(3)
                ]
                points = _axes_points(*axes)
                ctype, cdata = _grid_cells(dims)
                conn, types, offsets = _flat(ctype, cdata)
            elif model == "rectilinear":
                axes = []
                for key in ("X", "Y", "Z"):
                    nm = option.get(f"Fides_{key}_Variable")
                    axes.append(
                        _scalar(stream, nm[0]).astype(float).ravel()
                        if nm
                        else np.zeros(1)
                    )
                points = _axes_points(*axes)
                ctype, cdata = _grid_cells([len(a) for a in axes])
                conn, types, offsets = _flat(ctype, cdata)
            else:
                _rfail(f"the Fides data model '{model}' is not read")
            point_data, cell_raw = {}, {}
            if not points_only:
                for name, assoc in zip(names, where):
                    if arrays is not None and name not in arrays:
                        continue
                    if name not in var:
                        continue
                    values = _scalar(stream, name)
                    if values.ndim == 1 and values.size == len(points) * 3:
                        values = values.reshape(-1, 3)
                    (point_data if assoc == "points" else cell_raw)[name] = values
            out = (points, conn, offsets, types, point_data, cell_raw)
    points, conn, offsets, types, point_data, cell_raw = out
    if points_only:
        return Mesh(points, [], field_data={TIME_KEY: np.array([times[step]])})
    cells, cell_data = vtk_cells_from_data(conn, offsets, types, cell_raw)
    mesh = Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data={TIME_KEY: np.array([times[step]], dtype=np.float64)},
    )
    mesh.time_values = list(times)
    return mesh


def _width(vtk_type):
    return {1: 1, 3: 2, 5: 3, 9: 4, 10: 4, 12: 8, 13: 6, 14: 5}.get(vtk_type)


def _flat(ctype, cdata):
    vtk = _SINGLE[ctype]
    order = meshio_to_vtk_order(ctype)
    data = cdata[:, order] if order is not None else cdata
    n, w = data.shape
    return (
        data.ravel().astype(np.int64),
        np.full(n, vtk, np.int64),
        np.arange(1, n + 1, dtype=np.int64) * w,
    )


def read(filename, points_only=False, arrays=None, time_step=0):
    return _read_step(filename, time_step, points_only, arrays)


def time_values(filename):
    adios2 = _adios2()
    times, name = [], None
    with adios2.Stream(str(filename), "r") as stream:
        for k, _ in enumerate(stream.steps()):
            if k == 0 and "Fides_Time_Variable" in stream.available_attributes():
                name = _strings(stream, "Fides_Time_Variable")[0]
            if name and name in stream.available_variables():
                times.append(float(_scalar(stream, name).ravel()[0]))
            else:
                times.append(float(k))
    return times
