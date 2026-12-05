"""CGNS facet data onto the ``meshio:side_of`` convention (roadmap 8.4):
``FaceCenter``/``EdgeCenter`` FlowSolutions and ``BCDataSet_t`` arrays.

``facet_data_cgnslib.cgns`` was written by cgnslib 3.4 itself
(tests/python/meshes/cgns/README.md); the other cases are derived from it with
h5py.
"""

import contextlib
import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus.cgns import _cgns

h5py = pytest.importorskip("h5py")

FIXTURE = pathlib.Path(__file__).parent / "meshes" / "cgns" / "facet_data_cgnslib.cgns"
NAN = np.nan


def _lfs(path):
    if path.stat().st_size < 1024 and path.read_bytes().startswith(b"version https"):
        pytest.skip(f"{path.name} is a Git LFS pointer")
    return path


def _engines():
    out = [pytest.param(_cgns.read, id="python")]
    if getattr(mio._core, "__has_hdf5__", False):
        out.insert(
            0, pytest.param(lambda p: mio.read(p, file_format="cgns"), id="core")
        )
    return out


def _blocks(mesh, name):
    return [np.asarray(b) for b in mesh.cell_data[name]]


def _same(a, b):
    np.testing.assert_array_equal(a, b)  # NaN == NaN for assert_array_equal


@pytest.mark.parametrize("read", _engines())
def test_face_center_and_bc_data_land_on_their_faces(read):
    mesh = read(_lfs(FIXTURE))
    assert [c.type for c in mesh.cells] == ["hexahedron", "quad"]
    heat = _blocks(mesh, "HeatFlux")
    _same(heat[0], [NAN, NAN])
    _same(heat[1], [NAN, NAN, 50.0, 60.0])
    temperature = _blocks(mesh, "Temperature")
    _same(temperature[1], [300.0, 310.0, NAN, NAN])
    side_of = _blocks(mesh, "meshio:side_of")
    _same(side_of[0], [[-1, -1], [-1, -1]])
    # Bottom faces are each hexahedron's facet 4 (z = 0), top faces facet 5.
    _same(side_of[1], [[0, 4], [1, 4], [0, 5], [1, 5]])


def _edit(tmp_path, change):
    out = tmp_path / "edited.cgns"
    shutil.copy(_lfs(FIXTURE), out)
    with h5py.File(out, "r+") as f:
        change(f["Base/Blocks"])
    return out


def _set_array(group, name, values):
    del group[name][" data"]
    group[name].create_dataset(" data", data=np.asarray(values, dtype=np.float64))


@pytest.mark.parametrize("read", _engines())
def test_zone_wide_face_center_covers_every_face_in_section_order(read, tmp_path):
    def change(zone):
        del zone["TopFaces/PointList"]
        _set_array(zone["TopFaces"], "HeatFlux", [1.0, 2.0, 3.0, 4.0])

    mesh = read(_edit(tmp_path, change))
    _same(_blocks(mesh, "HeatFlux")[1], [1.0, 2.0, 3.0, 4.0])
    assert (_blocks(mesh, "meshio:side_of")[1] >= 0).all()


@pytest.mark.parametrize("read", _engines())
def test_vertex_bc_data_is_point_data(read, tmp_path):
    def change(zone):
        ds = zone["ZoneBC/Floor/FloorData"]
        pl = ds.create_group("PointList")
        pl.attrs["label"] = np.bytes_("IndexArray_t")
        pl.create_dataset(" data", data=np.array([1, 2, 3], dtype=np.int32))
        gl = ds.create_group("GridLocation")
        gl.attrs["label"] = np.bytes_("GridLocation_t")
        gl.create_dataset(" data", data=np.frombuffer(b"Vertex", dtype=np.int8))
        _set_array(ds["DirichletData"], "Temperature", [1.0, 2.0, 3.0])

    mesh = read(_edit(tmp_path, change))
    temperature = np.asarray(mesh.point_data["Temperature"])
    _same(temperature[:3], [1.0, 2.0, 3.0])
    assert np.isnan(temperature[3:]).all()
    assert "Temperature" not in mesh.cell_data


@pytest.mark.parametrize("read", _engines())
def test_bc_data_named_like_a_solution_array_gets_a_suffix(read, tmp_path):
    def change(zone):
        dirichlet = zone["ZoneBC/Floor/FloorData/DirichletData"]
        dirichlet.move("Temperature", "HeatFlux")

    with pytest.warns(UserWarning) if read is _cgns.read else contextlib.nullcontext():
        mesh = read(_edit(tmp_path, change))
    _same(_blocks(mesh, "HeatFlux")[1], [NAN, NAN, 50.0, 60.0])
    _same(_blocks(mesh, "HeatFlux@bc")[1], [300.0, 310.0, NAN, NAN])


def test_engines_agree(tmp_path):
    if not getattr(mio._core, "__has_hdf5__", False):
        pytest.skip("C++ core built without HDF5")
    core = mio.read(_lfs(FIXTURE), file_format="cgns")
    python = _cgns.read(FIXTURE)
    assert sorted(core.cell_data) == sorted(python.cell_data)
    for name in core.cell_data:
        for a, b in zip(core.cell_data[name], python.cell_data[name]):
            _same(np.asarray(a), np.asarray(b))
