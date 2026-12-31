"""Selafin and UGRID files against MDAL, the mesh library QGIS reads them with.

MDAL (MIT, on conda-forge) is called through its C API. Set ``MESHIOPLUSPLUS_MDAL_LIB``
to ``libmdal.so`` where the loader does not find it; without the library the module is
skipped.
"""

import ctypes
import ctypes.util
import os

import numpy as np
import pytest

import meshioplusplus as mio

from .test_selafin import _slf


class _Mdal:
    """The few calls the tests need."""

    def __init__(self, path):
        self.lib = lib = ctypes.CDLL(path)
        pointer, text, integer = ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int
        doubles, integers = (ctypes.POINTER(t) for t in (ctypes.c_double, integer))
        handles = "LoadMesh DR_name driverFromName CreateMesh M_vertexIterator"
        handles += " M_faceIterator M_datasetGroup G_dataset M_addDatasetGroup"
        for name in handles.split():
            getattr(lib, "MDAL_" + name).restype = pointer
        for name in ("G_name", "M_driverName"):
            getattr(lib, "MDAL_" + name).restype = text
        lib.MDAL_G_hasScalarData.restype = ctypes.c_bool
        lib.MDAL_D_time.restype = ctypes.c_double
        lib.MDAL_LoadMesh.argtypes = [text]
        lib.MDAL_driverFromName.argtypes = [text]
        one = "CloseMesh CreateMesh M_vertexCount M_faceCount M_driverName"
        one += " M_faceVerticesMaximumCount M_datasetGroupCount M_vertexIterator"
        one += " M_faceIterator VI_close FI_close G_name G_hasScalarData G_dataLocation"
        one += " G_datasetCount G_closeEditMode D_time D_valueCount"
        for name in one.split():
            getattr(lib, "MDAL_" + name).argtypes = [pointer]
        lib.MDAL_M_datasetGroup.argtypes = [pointer, integer]
        lib.MDAL_G_dataset.argtypes = [pointer, integer]
        lib.MDAL_VI_next.argtypes = [pointer, integer, doubles]
        lib.MDAL_FI_next.argtypes = [pointer, integer, integers, integer, integers]
        lib.MDAL_D_data.argtypes = [pointer, integer, integer, integer, pointer]
        lib.MDAL_M_addVertices.argtypes = [pointer, integer, doubles]
        lib.MDAL_M_addFaces.argtypes = [pointer, integer, integers, integers]
        lib.MDAL_SaveMesh.argtypes = [pointer, text, text]
        lib.MDAL_M_addDatasetGroup.argtypes = [pointer, text, integer]
        lib.MDAL_M_addDatasetGroup.argtypes += [ctypes.c_bool, pointer, text]
        lib.MDAL_G_addDataset.argtypes = [pointer, ctypes.c_double, doubles, integers]
        lib.MDAL_G_addDataset.restype = pointer

    def _ok(self):
        status = self.lib.MDAL_LastStatus()
        assert status == 0, f"MDAL status {status}"

    def read(self, path):
        """``(points, faces, {name: (location, times, values)})``."""
        lib = self.lib
        lib.MDAL_ResetStatus()
        mesh = lib.MDAL_LoadMesh(os.fspath(path).encode())
        self._ok()
        assert mesh
        points = np.zeros((lib.MDAL_M_vertexCount(mesh), 3))
        walk = lib.MDAL_M_vertexIterator(mesh)
        doubles = ctypes.POINTER(ctypes.c_double)
        got = lib.MDAL_VI_next(walk, len(points), points.ctypes.data_as(doubles))
        assert got == len(points)
        lib.MDAL_VI_close(walk)
        count = lib.MDAL_M_faceCount(mesh)
        ends = np.zeros(count, dtype=np.int32)
        nodes = np.zeros(count * lib.MDAL_M_faceVerticesMaximumCount(mesh), np.int32)
        walk = lib.MDAL_M_faceIterator(mesh)
        integers = ctypes.POINTER(ctypes.c_int)
        got = lib.MDAL_FI_next(
            walk,
            count,
            ends.ctypes.data_as(integers),
            len(nodes),
            nodes.ctypes.data_as(integers),
        )
        assert got == count
        lib.MDAL_FI_close(walk)
        faces = [f.tolist() for f in np.split(nodes[: ends[-1]], ends[:-1])]
        groups = {}
        for i in range(lib.MDAL_M_datasetGroupCount(mesh)):
            group = lib.MDAL_M_datasetGroup(mesh, i)
            width = 1 if lib.MDAL_G_hasScalarData(group) else 2
            times, values = [], []
            for k in range(lib.MDAL_G_datasetCount(group)):
                data = lib.MDAL_G_dataset(group, k)
                times.append(lib.MDAL_D_time(data))
                rows = np.zeros((lib.MDAL_D_valueCount(data), width))
                got = lib.MDAL_D_data(data, 0, len(rows), width - 1, rows.ctypes.data)
                assert got == len(rows)
                values.append(rows.squeeze(-1) if width == 1 else rows)
            name = lib.MDAL_G_name(group).decode()
            groups[name] = (lib.MDAL_G_dataLocation(group), times, values)
        self._ok()
        lib.MDAL_CloseMesh(mesh)
        return points, faces, groups

    def write(self, path, driver, points, faces, fields=()):
        """Save a mesh, then point fields ``(name, times, values)`` into the same file."""
        lib = self.lib
        lib.MDAL_ResetStatus()
        doubles, integers = (ctypes.POINTER(t) for t in (ctypes.c_double, ctypes.c_int))
        handle = lib.MDAL_driverFromName(driver.encode())
        mesh = lib.MDAL_CreateMesh(handle)
        xyz = np.ascontiguousarray(points, dtype=float)
        lib.MDAL_M_addVertices(mesh, len(xyz), xyz.ctypes.data_as(doubles))
        sizes = np.array([len(f) for f in faces], dtype=np.int32)
        nodes = np.concatenate([np.asarray(f) for f in faces]).astype(np.int32)
        lib.MDAL_M_addFaces(
            mesh,
            len(sizes),
            sizes.ctypes.data_as(integers),
            nodes.ctypes.data_as(integers),
        )
        self._ok()
        name = os.fspath(path).encode()
        lib.MDAL_SaveMesh(mesh, name, driver.encode())
        self._ok()
        lib.MDAL_CloseMesh(mesh)
        if not fields:
            return
        mesh = lib.MDAL_LoadMesh(name)
        for label, times, values in fields:
            rows = [np.ascontiguousarray(v, dtype=float) for v in values]
            group = lib.MDAL_M_addDatasetGroup(
                mesh, label.encode(), 1, rows[0].ndim == 1, handle, name
            )
            for time, row in zip(times, rows):
                lib.MDAL_G_addDataset(group, time, row.ctypes.data_as(doubles), None)
            lib.MDAL_G_closeEditMode(group)
            self._ok()
        lib.MDAL_CloseMesh(mesh)


@pytest.fixture(scope="module")
def mdal():
    path = os.environ.get("MESHIOPLUSPLUS_MDAL_LIB") or ctypes.util.find_library("mdal")
    if not path:
        pytest.skip("libmdal is not here")
    return _Mdal(path)


POINTS = np.array([[0.0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [3, 0.5, 0]])
TRIANGLES = [[0, 1, 2], [0, 2, 3], [1, 4, 2]]


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    """The package's reader and writer, or the Python twin's."""
    if request.param == "python":
        return lambda fmt: __import__(f"meshioplusplus.{fmt}._{fmt}", fromlist=["read"])
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    return lambda fmt: getattr(mio, fmt)


def test_mdal_reads_a_selafin_series_we_wrote(mdal, engine, tmp_path):
    rng = np.random.default_rng(0)
    steps = [(3600.0 * k, rng.random(5), rng.random((5, 2))) for k in range(3)]
    with engine("selafin").SeriesWriter(tmp_path / "a.slf") as writer:
        for time, depth, velocity in steps:
            data = {"WATER DEPTH": depth}
            data["VELOCITY U"], data["VELOCITY V"] = velocity.T.copy()
            mesh = mio.Mesh(POINTS, [("triangle", TRIANGLES)], point_data=data)
            writer.write(time, mesh)
    points, faces, groups = mdal.read(tmp_path / "a.slf")
    np.testing.assert_array_equal(points, POINTS)
    assert faces == TRIANGLES
    assert sorted(groups) == ["velocity", "water depth"]  # MDAL pairs U with V
    for name, column in (("water depth", 1), ("velocity", 2)):
        location, times, values = groups[name]
        assert location == 1 and times == [0.0, 1.0, 2.0]  # hours
        for got, step in zip(values, steps):
            np.testing.assert_array_equal(got, step[column])


@pytest.mark.parametrize("double", [False, True])
def test_mdal_and_we_read_a_selafin_file_alike(mdal, engine, tmp_path, double):
    """Single and double precision, a date record and an origin."""
    _slf(tmp_path / "a.slf", double=double, date=True, origin=(1000, -20))
    points, faces, groups = mdal.read(tmp_path / "a.slf")
    for step in (0, 1):
        mesh = engine("selafin").read(tmp_path / "a.slf", time_step=step)
        np.testing.assert_array_equal(mesh.points, points)
        assert mesh.cells[0].data.tolist() == faces
        (depth,) = [v[2][step] for k, v in groups.items() if k.startswith("water")]
        np.testing.assert_array_equal(mesh.point_data["WATER DEPTH"], depth)


def test_we_read_the_selafin_mdal_writes(mdal, engine, tmp_path):
    depth = [np.arange(5.0), np.arange(5.0) / 3]
    mdal.write(
        tmp_path / "a.slf",
        "SELAFIN",
        POINTS,
        TRIANGLES,
        [("depth", [0.0, 1.5], depth)],
    )
    assert mio.selafin.time_values(tmp_path / "a.slf") == [0.0, 5400.0]
    for step, want in enumerate(depth):
        mesh = engine("selafin").read(tmp_path / "a.slf", time_step=step)
        np.testing.assert_array_equal(mesh.points, POINTS)
        assert mesh.cells[0].data.tolist() == TRIANGLES
        np.testing.assert_array_equal(mesh.point_data["depth"], want)


MIXED = [("triangle", [[1, 4, 2]]), ("quad", [[0, 1, 2, 3]])]


@pytest.fixture
def ugrid_nc(engine, request):
    pytest.importorskip("netCDF4")
    core = "core" in request.node.callspec.id
    if core and not getattr(mio._core, "__has_netcdf__", False):
        pytest.skip("this build has no netCDF")
    return engine("ugrid_nc")


def test_mdal_reads_the_ugrid_we_wrote(mdal, ugrid_nc, tmp_path):
    mesh = mio.Mesh(
        POINTS,
        MIXED,
        point_data={"h": np.arange(5.0)},
        cell_data={"c": [np.array([1.0]), np.array([2.0])]},
    )
    ugrid_nc.write(tmp_path / "a.nc", mesh)
    points, faces, groups = mdal.read(tmp_path / "a.nc")
    np.testing.assert_array_equal(points, POINTS)
    assert faces == [[1, 4, 2], [0, 1, 2, 3]]
    assert groups["h"][0] == 1 and groups["h"][2][0].tolist() == [0, 1, 2, 3, 4]
    assert groups["c"][0] == 2 and groups["c"][2][0].tolist() == [1.0, 2.0]


def test_we_read_the_ugrid_mdal_writes(mdal, ugrid_nc, tmp_path):
    mdal.write(tmp_path / "a.nc", "Ugrid", POINTS, [[1, 4, 2], [0, 1, 2, 3]])
    mesh = ugrid_nc.read(tmp_path / "a.nc")
    np.testing.assert_array_equal(mesh.points, POINTS)
    assert [(c.type, c.data.tolist()) for c in mesh.cells] == MIXED
    # MDAL marks the coordinates and the connectivity as variables of the mesh: not data
    assert list(mesh.point_data) == ["mesh2d_node_z"] and not mesh.cell_data
