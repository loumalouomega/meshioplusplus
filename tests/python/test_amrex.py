"""Tests for AMReX plotfiles."""

import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core
from meshioplusplus._exceptions import ReadError, WriteError
from meshioplusplus.amrex import _amrex

DATA = pathlib.Path(__file__).resolve().parent / "meshes" / "amrex"
LEVEL, BLANKED = "vtkhdf:amr:level", "vtkhdf:amr:blanked"


def _core_read(path, **kwargs):
    return _core.amrex_read(str(path), **kwargs)


def _core_write(path, mesh):
    _core.amrex_write(str(path), mesh)


ENGINES = [
    pytest.param(_amrex.read, _amrex.write, id="python"),
    pytest.param(_core_read, _core_write, id="core"),
]


@pytest.fixture(params=[e.values[0] for e in ENGINES], ids=["python", "core"])
def read(request):
    return request.param


@pytest.fixture(params=[e.values[1] for e in ENGINES], ids=["python", "core"])
def write(request):
    return request.param


def _same(a, b, rtol=0.0):
    np.testing.assert_allclose(a.points, b.points, rtol=0, atol=1e-14)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    for left, right in ((a.cell_data, b.cell_data), (a.point_data, b.point_data)):
        assert set(left) == set(right)
        for name in left:
            x, y = left[name], right[name]
            for u, v in zip(x, y) if isinstance(x, list) else [(x, y)]:
                assert u.shape == v.shape
                np.testing.assert_allclose(u, v, rtol=rtol, err_msg=name)
    assert a.field_data == b.field_data


CASES = {
    "plt1d": (1, [8, 8], np.float64),
    "plt2d": (2, [64, 32, 64], np.float64),
    "plt2d_v2": (2, [64, 32], np.float64),
    "plt2d_f3": (2, [64, 32], np.float32),
    "plt2d_v4": (2, [64, 32], np.float64),
    "plt3d": (3, [512, 128], np.float64),
}


@pytest.mark.parametrize("name", CASES)
def test_values_are_what_amrex_wrote(read, name):
    dim, cells, dtype = CASES[name]
    mesh = read(DATA / name)
    kind = {1: "line", 2: "quad", 3: "hexahedron"}[dim]
    assert [(c.type, len(c.data)) for c in mesh.cells] == [(kind, n) for n in cells]
    np.testing.assert_allclose(
        mesh.points.min(0), [-1, -0.75, -0.5][:dim] + [0] * (3 - dim)
    )
    np.testing.assert_allclose(
        mesh.points.max(0), [1, 1.25, 1.5][:dim] + [0] * (3 - dim)
    )
    second = "xvel" if name == "plt3d" else "x velocity"
    assert set(mesh.cell_data) == {"density", second, LEVEL, BLANKED}
    tol = 1e-6 if dtype == np.float32 else 1e-14
    for lv, block in enumerate(mesh.cells):
        x, y, z = mesh.points[block.data].mean(1).T
        density = mesh.cell_data["density"][lv]
        assert density.dtype == dtype
        np.testing.assert_allclose(density, 1 + x + 2 * y + 4 * z, atol=tol)
        np.testing.assert_allclose(mesh.cell_data[second][lv], lv + x * y / 3, atol=tol)
        assert set(mesh.cell_data[LEVEL][lv]) == {lv}
    if dim == 1:
        nodal = mesh.point_data["amrexvec_nu_x"][:, None]
    else:
        nodal = mesh.point_data["nu"]
    np.testing.assert_allclose(nodal, mesh.points[:, :dim], atol=1e-14)
    np.testing.assert_array_equal(mesh.field_data["meshio:time"], [0.125])


def test_blanked_cells_are_those_a_finer_level_covers(read):
    mesh = read(DATA / "plt2d")
    for lv, block in enumerate(mesh.cells):
        x, y = mesh.points[block.data].mean(1).T[:2]
        want = np.zeros(len(x), bool)
        if lv + 1 < len(mesh.cells):
            fine = mesh.cells[lv + 1].data.reshape(-1, 16, 4)
            for box in mesh.points[fine.reshape(len(fine), -1)]:
                lo, hi = box.min(0), box.max(0)
                want |= (x > lo[0]) & (x < hi[0]) & (y > lo[1]) & (y < hi[1])
        np.testing.assert_array_equal(mesh.cell_data[BLANKED][lv], want)
    assert [int(b.sum()) for b in mesh.cell_data[BLANKED]] == [8, 16, 0]


def test_indices_that_do_not_start_at_zero(read):
    mesh = read(DATA / "plt2d_shift")
    np.testing.assert_allclose(mesh.points.min(0), [-1, -0.75, 0])
    np.testing.assert_allclose(mesh.points.max(0), [1, 1.25, 0])


def test_engines_agree_and_header_stands_for_directory():
    for name in [*CASES, "plt2d_shift"]:
        _same(_core_read(DATA / name), _amrex.read(DATA / name))
        _same(_core_read(DATA / name / "Header"), _amrex.read(DATA / name / "Header"))


def test_narrowed_reads(read):
    mesh = read(DATA / "plt2d", arrays=["density", "nu"])
    assert set(mesh.cell_data) == {"density"}
    assert set(mesh.point_data) == {"nu"}
    assert not mesh.field_data
    mesh = read(DATA / "plt2d", points_only=True)
    assert not mesh.cell_data and not mesh.point_data and not mesh.field_data
    assert len(mesh.points) == 231
    assert len(read(DATA / "plt2d", time_step=-1).points) == 231
    with pytest.raises(ReadError, match="time step 1"):
        read(DATA / "plt2d", time_step=1)


def test_metadata_reads_the_headers_only(tmp_path):
    shutil.copytree(DATA / "plt3d", tmp_path / "p")
    for file in (tmp_path / "p").rglob("*_D_*"):
        file.unlink()
    meta = mio.read_metadata(tmp_path / "p")
    mesh = _core_read(DATA / "plt3d")
    assert meta["format"] == "amrex" and not meta["fell_back_to_full_read"]
    assert meta["num_points"] == len(mesh.points)
    assert [b["num_cells"] for b in meta["cell_blocks"]] == [512, 128]
    assert meta["cell_data_names"] == sorted(mesh.cell_data)
    assert meta["point_data_names"] == ["nu"]
    assert meta["time_values"] == [0.125]


@pytest.mark.parametrize("name", ["plt2d", "plt2d_f3", "plt2d_shift", "plt3d"])
def test_round_trip(tmp_path, read, write, name):
    mesh = read(DATA / name)
    write(tmp_path / "out", mesh)
    _same(read(tmp_path / "out"), mesh)


def test_engines_write_the_same_bytes(tmp_path):
    mesh = _core_read(DATA / "plt2d")
    rng = np.random.default_rng(1)
    mesh.cell_data["w"] = [rng.random((len(c.data), 2)) for c in mesh.cells]
    mesh.cell_data["t"] = [rng.random((len(c.data), 4)) for c in mesh.cells]
    mesh.cell_data["n"] = [np.full(len(c.data), np.nan) for c in mesh.cells]
    mesh.cell_data["i"] = [np.arange(len(c.data), dtype=np.int32) for c in mesh.cells]
    _core_write(tmp_path / "c", mesh)
    _amrex.write(tmp_path / "p", mesh)
    files = sorted(p.relative_to(tmp_path / "c") for p in (tmp_path / "c").rglob("*"))
    assert len(files) == 16
    for file in files:
        if (tmp_path / "c" / file).is_file():
            one, two = (tmp_path / d / file for d in "cp")
            assert one.read_bytes() == two.read_bytes(), file
    back = _core_read(tmp_path / "c")
    np.testing.assert_array_equal(back.cell_data["w"][1], mesh.cell_data["w"][1])
    np.testing.assert_array_equal(
        back.cell_data["t_3"][2], mesh.cell_data["t"][2][:, 3]
    )
    assert np.isnan(back.cell_data["n"][0]).all()
    assert back.cell_data["i"][0].dtype == np.float64


def test_a_uniform_grid_is_one_level(tmp_path, read, write):
    mesh = mio.grid((4, 3, 2), origin=(1, 2, 3), spacing=(0.5, 0.25, 0.1))
    mesh.cell_data["c"] = [np.arange(24.0)]
    write(tmp_path / "plt", mesh)
    back = read(tmp_path / "plt")
    np.testing.assert_allclose(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    np.testing.assert_array_equal(back.cell_data["c"][0], np.arange(24.0))
    assert not back.cell_data[BLANKED][0].any()


def test_a_mesh_without_data(tmp_path, read, write):
    mesh = mio.grid((4, 3, 2))
    write(tmp_path / "plt", mio.Mesh(mesh.points, mesh.cells))
    back = read(tmp_path / "plt")
    assert set(back.cell_data) == {LEVEL, BLANKED}
    assert len(back.cells[0].data) == 24


def test_converts_to_and_from_an_overlapping_amr(tmp_path):
    pytest.importorskip("h5py")
    mesh = mio.read(DATA / "plt3d")
    mio.write(tmp_path / "a.vtkhdf", mesh, dataset_type="OverlappingAMR")
    amr = mio.read(tmp_path / "a.vtkhdf")
    mio.write(tmp_path / "b", amr, file_format="amrex")
    back = mio.read(tmp_path / "b")
    np.testing.assert_allclose(back.points, mesh.points)
    for name in (LEVEL, BLANKED, "density", "xvel"):
        for x, y in zip(back.cell_data[name], mesh.cell_data[name]):
            np.testing.assert_array_equal(x, y)


def test_a_directory_is_sniffed_and_globbed(tmp_path):
    assert mio.sniff_format(DATA / "plt2d") == "amrex"
    assert mio.sniff_format(DATA / "plt2d" / "Header") == "amrex"
    mesh = mio.read(DATA / "plt2d")
    for step in (0, 5, 10):
        mesh.field_data["meshio:time"] = np.array([0.5 * step])
        mio.write(tmp_path / f"plt{step}", mesh, file_format="amrex")
    (tmp_path / "plt_other").mkdir()
    got = [(t, len(m.points)) for t, m in mio.read_sequence(tmp_path / "plt*")]
    assert got == [(0.0, 231), (2.5, 231), (5.0, 231)]


def test_sequence_times_come_from_the_core_too(tmp_path):
    for step in (0, 1):
        shutil.copytree(DATA / "plt2d", tmp_path / f"plt{step}")
    got = _core.sequence_entries([], str(tmp_path / "plt*"), "", [], "auto", False)
    assert [e["time"] for e in got] == [0.125, 0.125]


def _moved(mesh, points):
    return mio.Mesh(points, mesh.cells)


def test_what_a_plotfile_cannot_hold_is_refused(tmp_path, write):
    def refuse(mesh, match):
        with pytest.raises(WriteError, match=match):
            write(tmp_path / "x", mesh)
        assert not (tmp_path / "x" / "Header").exists()

    grid = mio.grid((4, 3, 2))
    refuse(mio.Mesh(grid.points, [("tetra", [[0, 1, 5, 20]])]), "hexahedra or quads")
    bent = grid.points.copy()
    bent[7] += 0.1
    refuse(_moved(grid, bent), "level 0 is no list of boxes")

    mesh = _core_read(DATA / "plt3d")
    first = 8 * 5**3  # the points of level 0
    away = mesh.points.copy()
    away[first:] += [2.0, 0, 0]
    refuse(_moved(mesh, away), "level 1 reaches out of level 0")
    uneven = mesh.points.copy()
    corner = uneven[first:].min(0)
    uneven[first:] = corner + (uneven[first:] - corner) * [1, 0.5, 1]
    refuse(_moved(mesh, uneven), "refine every axis by the same number")
    grid.cell_data["two\nlines"] = [np.zeros(24)]
    refuse(grid, "a name of one line")


def test_a_blank_in_a_name_warns(tmp_path, capfd):
    mesh = mio.grid((2, 2, 2))
    mesh.cell_data["a b"] = [np.zeros(8)]
    _amrex.write(tmp_path / "x", mesh)
    assert "a blank in a name" in capfd.readouterr().err


DAMAGE = {
    "version": ("Header", "HyperCLaw-V1.1", "HyperCLaw-V9", "not the header"),
    "dimension": ("Header", "\n2\n0.125", "\n7\n0.125", "is no dimension"),
    "cell size": ("Header", "\n0.25 0.25 ", "\n0.25 -1 ", "is not positive"),
    "short": ("Header", "Level_1/Cell\n", "", "damaged|expected|ends|open"),
    "grids": ("Header", "\n1 2 0.125", "\n1 3 0.125", "expected|Header says"),
    "box": ("Level_0/Cell_H", "((0,0) (3,3)", "((0,0) (-3,3)", "empty or damaged"),
    "big box": ("Level_0/Cell_H", "((0,0) (3,3)", "((0,0) (99999,3)", "too short"),
    "face": ("Level_0/Cell_H", "((0,0) (3,3) (0,0))", "((0,0) (3,3) (1,0))", "faces"),
    "offset": (
        "Level_0/Cell_H",
        "Cell_D_00000 0",
        "Cell_D_00000 99999",
        "past the end",
    ),
    "file": ("Level_0/Cell_H", "Cell_D_00000 0", "Cell_D_00009 0", "cannot open"),
    "multifab": ("Level_0/Cell_H", "1\n1\n2\n0\n", "9\n1\n2\n0\n", "version 9"),
}


@pytest.mark.parametrize("name", DAMAGE)
def test_damaged_files_are_refused(tmp_path, read, name):
    file, old, new, match = DAMAGE[name]
    shutil.copytree(DATA / "plt2d", tmp_path / "p")
    path = tmp_path / "p" / file
    text = path.read_bytes().decode()
    assert old in text
    path.write_bytes(text.replace(old, new, 1).encode())
    with pytest.raises(ReadError, match=match):
        read(tmp_path / "p")


def test_a_damaged_fab_is_refused(tmp_path, read):
    shutil.copytree(DATA / "plt2d", tmp_path / "p")
    path = tmp_path / "p" / "Level_2" / "Cell_D_00000"
    whole = path.read_bytes()
    path.write_bytes(whole[:-8])
    with pytest.raises(ReadError, match="ends before the values"):
        read(tmp_path / "p")
    path.write_bytes(whole.replace(b"(64 11 52", b"(64 11 51"))
    with pytest.raises(ReadError, match="neither 32- nor 64-bit"):
        read(tmp_path / "p")


def test_reals_of_the_other_byte_order(tmp_path, read):
    shutil.copytree(DATA / "plt2d", tmp_path / "p")
    for path in (tmp_path / "p").rglob("*_D_*"):
        data, out = path.read_bytes(), b""
        for fab in data.split(b"FAB ")[1:]:
            head, values = fab.split(b"\n", 1)
            head = head.replace(b"(8 7 6 5 4 3 2 1)", b"(1 2 3 4 5 6 7 8)")
            values = np.frombuffer(values, "<f8").astype(">f8").tobytes()
            out += b"FAB " + head + b"\n" + values
        assert len(out) == len(data)
        path.write_bytes(out)
    _same(read(tmp_path / "p"), _amrex.read(DATA / "plt2d"))


def test_vtk_reads_what_is_written(tmp_path, write):
    vtk = pytest.importorskip("vtk")
    if not hasattr(vtk, "vtkAMReXGridReader"):
        pytest.skip("this VTK has no AMReX reader")
    from vtk.util.numpy_support import vtk_to_numpy

    for name in ("plt2d_shift", "plt3d"):
        mesh = _core_read(DATA / name)
        path = tmp_path / name
        write(path, mesh)
        reader = vtk.vtkAMReXGridReader()
        reader.SetFileName(str(path))
        reader.UpdateInformation()
        reader.GetCellDataArraySelection().EnableAllArrays()
        reader.GetPointDataArraySelection().EnableAllArrays()
        reader.SetMaxLevel(9)
        reader.Update()
        out = reader.GetOutput()
        assert out.GetNumberOfLevels() == len(mesh.cells)
        points = []
        for lv in range(len(mesh.cells)):
            grids = [
                out.GetDataSetAsImageData(lv, b)
                for b in range(out.GetNumberOfBlocks(lv))
            ]
            points += [
                g.GetPoint(p) for g in grids for p in range(g.GetNumberOfPoints())
            ]
            got = {
                key: np.concatenate(
                    [vtk_to_numpy(g.GetCellData().GetArray(key)) for g in grids]
                )
                for key in ("density", "xvel", "vtkGhostType")
            }
            np.testing.assert_array_equal(got["density"], mesh.cell_data["density"][lv])
            np.testing.assert_array_equal(got["xvel"], mesh.cell_data["xvel"][lv])
            np.testing.assert_array_equal(
                got["vtkGhostType"] & 8 != 0, mesh.cell_data[BLANKED][lv].astype(bool)
            )
        np.testing.assert_allclose(points, mesh.points, atol=1e-14)
