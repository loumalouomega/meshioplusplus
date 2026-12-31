"""Tests for Nek5000 / NekRS binary .re2 meshes and #std .fld field files."""

import pathlib
import struct

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import ReadError, WriteError, _core
from meshioplusplus._regions import Region
from meshioplusplus.nek5000 import _nek5000

FIXTURES = pathlib.Path(__file__).resolve().parent / "meshes" / "nek5000"


def _core_read(path, **options):
    return _core.nek5000_read(str(path), **options)


@pytest.fixture(params=["core", "python"])
def read(request):
    return _core_read if request.param == "core" else _nek5000.read


@pytest.fixture(params=["core", "python"])
def write(request):
    if request.param == "python":
        return _nek5000.write
    return lambda path, mesh: _core.nek5000_write(str(path), mesh)


def test_re2_v002_round_trip_and_side_regions(tmp_path):
    """2-D quad and 3-D hexahedron .re2 meshes + side BCs round-trip in both engines."""
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0]],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 2, 3], [1, 4, 5, 2]], dtype=np.int64))],
        regions=[
            Region("v", "side", np.array([[0, 3]], dtype=np.int64)),
            Region("O", "side", np.array([[1, 1]], dtype=np.int64)),
        ],
    )
    for tag, write in (("core", mio.nek5000.write), ("py", _nek5000.write)):
        path = tmp_path / f"mesh_{tag}.re2"
        write(path, mesh)
        for read in (mio.nek5000.read, _nek5000.read):
            back = read(path)
            assert [c.type for c in back.cells] == ["quad"]
            assert len(back.points) == 6
            assert back.cells[0].data.shape == (2, 4)
            rmap = {r.name: r for r in back.regions}
            assert set(rmap) == {"v", "O"}
            np.testing.assert_array_equal(rmap["v"].entries, [[0, 3]])
            np.testing.assert_array_equal(rmap["O"].entries, [[1, 1]])


def test_fld_spectral_element_high_order_and_big_endian(tmp_path):
    """#std .fld spectral-element file (nx=ny=3, big-endian, XUPT) matches in both engines."""
    path = tmp_path / "run0.f00001"
    nx = ny = 3
    nz = 1
    nel = 1
    endian = ">"  # test automatic byte-swap detection!

    with open(path, "wb") as f:
        hdr = f"#std 4 {nx} {ny} {nz} {nel} {nel} 2.5000000E+00 10 0 1 XUPT".encode(
            "ascii"
        ).ljust(132, b" ")
        f.write(hdr)
        f.write(struct.pack(f"{endian}f", 6.54321))
        f.write(struct.pack(f"{endian}i", 1))  # elmap
        # Lexicographic 3x3 GLL grid on [0, 1]^2
        xs, ys = [], []
        for j in range(ny):
            for i in range(nx):
                xs.append(0.5 * i)
                ys.append(0.5 * j)
        f.write(np.asarray(xs, dtype=f"{endian}f4").tobytes())
        f.write(np.asarray(ys, dtype=f"{endian}f4").tobytes())
        # Velocity u = x, v = 2*y
        f.write(np.asarray(xs, dtype=f"{endian}f4").tobytes())
        f.write(np.asarray([2.0 * y for y in ys], dtype=f"{endian}f4").tobytes())
        # Pressure = x + y
        f.write(
            np.asarray([x + y for x, y in zip(xs, ys)], dtype=f"{endian}f4").tobytes()
        )
        # Temperature = 300 + x
        f.write(np.asarray([300.0 + x for x in xs], dtype=f"{endian}f4").tobytes())

    core_m = mio.nek5000.read(path)
    py_m = _nek5000.read(path)
    for m in (core_m, py_m):
        assert [c.type for c in m.cells] == ["quad9"]
        assert m.cells[0].data.shape == (1, 9)
        assert m.field_data["meshio:time"][0] == pytest.approx(2.5)
        # VTK Lagrange quad corners are indices 0..3: (0,0), (1,0), (1,1), (0,1)
        np.testing.assert_allclose(
            m.points[:4, :2], [[0, 0], [1, 0], [1, 1], [0, 1]], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["velocity"][:, 0], m.points[:, 0], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["velocity"][:, 1], 2.0 * m.points[:, 1], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["pressure"], m.points[:, 0] + m.points[:, 1], atol=1e-6
        )
        np.testing.assert_allclose(
            m.point_data["temperature"], 300.0 + m.points[:, 0], atol=1e-6
        )
    np.testing.assert_allclose(core_m.points, py_m.points)
    np.testing.assert_allclose(
        core_m.point_data["pressure"], py_m.point_data["pressure"]
    )


# --- a file Nek5000 wrote ---------------------------------------------------------------


@pytest.mark.parametrize("name", ["eddy_uv0.f00002", "eddy_uv.nek5000"])
def test_a_file_nek5000_wrote(read, name):
    """The ranges and sums are what VTK 9.7.3's vtkNek5000Reader gives."""
    mesh = read(FIXTURES / name)
    assert [(c.type, c.data.shape) for c in mesh.cells] == [
        ("VTK_LAGRANGE_QUADRILATERAL", (256, 64))
    ]
    assert mesh.field_data["meshio:time"] == [0.01]
    velocity, pressure = mesh.point_data["velocity"], mesh.point_data["pressure"]
    np.testing.assert_allclose(velocity.sum(0), [16384, 4915.2, 0], rtol=1e-6)
    np.testing.assert_allclose(velocity.min(0), [-0.97452796, -1.3965384, 0])
    np.testing.assert_allclose(velocity.max(0), [2.9745271, 1.9965388, 0])
    np.testing.assert_allclose(pressure.min(), -3.5310326, rtol=1e-7)
    np.testing.assert_allclose(pressure.max(), 1.3546183, rtol=1e-7)
    assert mio.nek5000.time_values(FIXTURES / name) == [0.01]


def test_vtk_reads_the_same(tmp_path, read):
    vtk = pytest.importorskip("vtk")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkNek5000Reader()
    reader.SetFileName(str(FIXTURES / "eddy_uv.nek5000"))
    reader.UpdateInformation()
    for k in range(reader.GetNumberOfPointArrays()):
        reader.SetPointArrayStatus(reader.GetPointArrayName(k), 1)
    reader.Update()
    out = reader.GetOutput()
    mesh = read(FIXTURES / "eddy_uv.nek5000")

    # Both element by element; VTK keeps the file's order of the points of one.
    def rows(points, *arrays):
        table = np.column_stack([points, *arrays]).astype("f4").reshape(256, 64, -1)
        return [t[np.lexsort(np.round(t.T[:2], 5))] for t in table]

    data = out.GetPointData()
    theirs = rows(
        vtk_to_numpy(out.GetPoints().GetData()),
        vtk_to_numpy(data.GetArray("Velocity")),
        vtk_to_numpy(data.GetArray("Pressure")),
    )
    ours = rows(mesh.points, mesh.point_data["velocity"], mesh.point_data["pressure"])
    np.testing.assert_array_equal(ours, theirs)

    # The nodes are in the order VTK has them in: its cells cover the square.
    mio.write(tmp_path / "a.vtu", mesh)
    grid = vtk.vtkXMLUnstructuredGridReader()
    grid.SetFileName(str(tmp_path / "a.vtu"))
    size = vtk.vtkCellSizeFilter()
    size.SetInputConnection(grid.GetOutputPort())
    size.Update()
    area = vtk_to_numpy(size.GetOutput().GetCellData().GetArray("Area")).sum()
    np.testing.assert_allclose(area, 4 * np.pi**2, rtol=1e-6)


def test_the_steps_of_a_run():
    path = FIXTURES / "eddy_uv.nek5000"
    assert mio.read_metadata(path)["time_values"] == [0.01]
    assert [t for t, _ in mio.read_sequence(path)] == [0.01]
    with pytest.raises(ReadError, match="step"):
        mio.read(path, time_step=1)
    # A field file has no extension of its own; its first bytes tell what it is.
    assert mio.read(FIXTURES / "eddy_uv0.f00002").field_data["meshio:time"] == [0.01]


# --- small runs, for what that file does not have ---------------------------------------


def _field_file(path, ids, n=3, dim=3, files=1, fid=0, code="XUPTS02", time=0.5, **kw):
    """A row of unit cubes (or squares) along x, `ids` of `total` in this file."""
    total, word = kw.get("total", len(ids)), kw.get("word", 4)
    nz = n if dim == 3 else 1
    head = (
        f"#std {word} {n:2d} {n:2d} {nz:2d} {len(ids):10d} {total:10d} {time:20.13E} "
        f"{3:9d} {fid:6d} {files:6d} {code}"
    )
    g = np.linspace(0, 1, n)
    z, y, x = np.meshgrid(g if dim == 3 else [0.0], g, g, indexing="ij")
    out = [head.encode().ljust(132), struct.pack("<f", 6.54321)]
    out.append(np.asarray(ids, "<i4").tobytes())
    where = [np.stack([x + i - 1, y, z])[:dim] for i in ids]
    names = {"X": lambda p: p, "U": lambda p: 2 * p, "P": lambda p: p[:1] + p[1:2]}
    names["T"] = lambda p: 7 * p[:1]
    for letter in code[: code.find("S") if "S" in code else None]:
        out += [names[letter](p).astype(f"<f{word}").tobytes() for p in where]
    for k in range(int(code[-2:]) if "S" in code else 0):
        out += [(p[:1] + k).astype(f"<f{word}").tobytes() for p in where]
    path.write_bytes(b"".join(out))


def _check(mesh, count, dim=3):
    p = mesh.points
    corners = p[np.concatenate([c.data for c in mesh.cells])[:, 0]]
    np.testing.assert_array_equal(corners[:, 0], np.arange(count))
    np.testing.assert_allclose(mesh.point_data["velocity"], 2 * p)
    np.testing.assert_allclose(mesh.point_data["pressure"], p[:, 0] + p[:, 1])
    np.testing.assert_allclose(mesh.point_data["temperature"], 7 * p[:, 0])
    np.testing.assert_allclose(mesh.point_data["scalar_1"], p[:, 0] + 1)


@pytest.mark.parametrize("word", [4, 8])
@pytest.mark.parametrize(
    "n,dim,name",
    [
        (2, 2, "quad"),
        (3, 2, "quad9"),
        (4, 2, "VTK_LAGRANGE_QUADRILATERAL"),
        (2, 3, "hexahedron"),
        (3, 3, "hexahedron27"),
        (5, 3, "VTK_LAGRANGE_HEXAHEDRON"),
    ],
)
def test_every_order(tmp_path, read, n, dim, name, word):
    _field_file(tmp_path / "a0.f00001", [2, 3, 1], n=n, dim=dim, word=word)
    mesh = read(tmp_path / "a0.f00001")
    assert [c.type for c in mesh.cells] == [name]
    _check(mesh, 3)
    if name == "hexahedron27":  # its last seven: the faces' centres and its own
        middle = mesh.points[mesh.cells[0].data[0, 20:]]
        h = 0.5
        want = [(0, h, h), (1, h, h), (h, 0, h), (h, 1, h), (h, h, 0), (h, h, 1)]
        np.testing.assert_allclose(middle, [*want, (h, h, h)])


def test_a_step_in_several_files(tmp_path, read):
    for fid, ids in enumerate(([4, 1], [3], [5, 2])):
        kw = {"files": 3, "fid": fid, "total": 5}
        _field_file(tmp_path / f"run{fid}.f00001", ids, **kw)
        (tmp_path / f"A{fid}").mkdir()
        _field_file(tmp_path / f"A{fid}" / f"run{fid}.f00001", ids, **kw)
    for name in ("run0.f00001", "run2.f00001", "A1/run1.f00001"):
        _check(read(tmp_path / name), 5)
    (tmp_path / "a.nek5000").write_text("filetemplate: A%01d/run%01d.f%05d")
    (tmp_path / "a.nek5000").write_text(
        "filetemplate: A%01d/run%01d.f%05d\nfirsttimestep: 1\nnumtimesteps: 1\n"
    )
    _check(read(tmp_path / "a.nek5000"), 5)
    (tmp_path / "run1.f00001").unlink()
    with pytest.raises(ReadError, match="missing"):
        read(tmp_path / "run0.f00001")
    (tmp_path / "run0.f00001").rename(tmp_path / "copy.f00001")
    with pytest.raises(ReadError, match="one of 3 files"):
        read(tmp_path / "copy.f00001")


def test_a_step_without_coordinates(tmp_path, read):
    """Nek writes them once unless the mesh moves."""
    _field_file(tmp_path / "a0.f00001", [2, 1], time=1.0)
    for k in (2, 3):
        _field_file(tmp_path / f"a0.f0000{k}", [1, 2], code="UPTS02", time=float(k))
    (tmp_path / "a.nek5000").write_text(
        "filetemplate: a%01d.f%05d\nfirsttimestep: 1\nnumtimesteps: 3\n"
    )
    for mesh in (
        read(tmp_path / "a0.f00003"),
        read(tmp_path / "a.nek5000", time_step=-1),
    ):
        _check(mesh, 2)
        assert mesh.field_data["meshio:time"] == [3.0]
    only = read(tmp_path / "a0.f00003", arrays=["pressure"])
    assert set(only.point_data) == {"pressure"}
    assert not read(tmp_path / "a0.f00003", points_only=True).point_data

    _field_file(tmp_path / "a0.f00001", [2, 1, 3])
    with pytest.raises(ReadError, match="another mesh"):
        read(tmp_path / "a0.f00003")
    (tmp_path / "a0.f00001").unlink()
    with pytest.raises(ReadError, match="coordinates"):
        read(tmp_path / "a0.f00003")


@pytest.mark.parametrize(
    "text",
    [
        "",
        "nothing",
        "filetemplate: a.f",
        "filetemplate: a%s.f%05d",
        "filetemplate: a%01d.f%05d numtimesteps: 0",
        "filetemplate: a%01d.f%05d firsttimestep: x",
        "filetemplate: a%01d.f%05d firsttimestep: 9",
    ],
)
def test_a_damaged_metafile(tmp_path, read, text):
    (tmp_path / "a.nek5000").write_text(text)
    with pytest.raises(ReadError):
        read(tmp_path / "a.nek5000")


def test_damaged_field_files(tmp_path, read):
    path = tmp_path / "a0.f00001"
    _field_file(path, [1, 2])
    good = path.read_bytes()
    for bad in (
        good[:-1],
        good[:140],
        good[:100],
        good.replace(b"#std 4", b"#std 5"),
        good.replace(b"  3  3  3", b"  3  4  3"),
        good.replace(b"  3  3  3", b" 99 99 99"),
        good.replace(b"         2          2", b"2000000000          2"),
        good.replace(b"         2          2", b"        -2          2"),
        good.replace(b"5.0000000000000E-01", b"half               "),
    ):
        assert bad != good
        path.write_bytes(bad)
        with pytest.raises(ReadError):
            read(path)


# --- .re2 -------------------------------------------------------------------------------


def _two_cubes(regions, **field_data):
    x, y, z = np.meshgrid([0.0, 1, 2], [0.0, 1], [0.0, 1], indexing="ij")
    at = np.arange(12).reshape(3, 2, 2)
    cells = [
        [at[i, 0, 0], at[i + 1, 0, 0], at[i + 1, 1, 0], at[i, 1, 0]]
        + [at[i, 0, 1], at[i + 1, 0, 1], at[i + 1, 1, 1], at[i, 1, 1]]
        for i in range(2)
    ]
    points = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    return mio.Mesh(
        points,
        [("hexahedron", np.array(cells))],
        field_data=field_data,
        regions=[Region(k, "side", np.array(v)) for k, v in regions.items()],
    )


_RECORD = np.dtype([("n", "<f8", 7), ("tag", "S8")])


def _conditions(raw, cells, corners):
    """The records after the elements, as the file has them."""
    at = 84 + cells * (1 + corners * (3 if corners == 8 else 2)) * 8
    assert raw[at : at + 8] == bytes(8)  # no curved sides
    at, out = at + 8, []
    while at < len(raw):
        n = int(np.frombuffer(raw, "<f8", 1, at)[0])
        out.append(np.frombuffer(raw, _RECORD, n, at + 8))
        at += 8 + n * _RECORD.itemsize
    return out


def test_sides_and_fields_of_a_re2(tmp_path, read, write):
    """Nek numbers the sides y-, x+, y+, x-, z-, z+ (checked against pymech 2.0.1)."""
    regions = {
        "v  ": [[0, 0]],
        "O": [[1, 1]],
        "P": [[0, 2], [0, 3]],
        "W": [[0, 4], [1, 5]],
        "bc2:t": [[0, 0], [1, 1]],
    }
    links = np.array([[0, 2, 0, 3], [0, 3, 0, 2]])
    mesh = _two_cubes(regions, **{"nek5000:periodic": links})
    write(tmp_path / "a.re2", mesh)
    raw = (tmp_path / "a.re2").read_bytes()
    assert raw[:80] == b"#v002        2  3        2".ljust(80)
    first, second = _conditions(raw, 2, 8)
    assert [(r["tag"].strip(), *r["n"][:4]) for r in first] == [
        (b"O", 2, 2, 0, 0),
        (b"P", 1, 1, 1, 3),
        (b"P", 1, 3, 1, 1),
        (b"W", 1, 5, 0, 0),
        (b"W", 2, 6, 0, 0),
        (b"v", 1, 4, 0, 0),
    ]
    assert [(r["tag"].strip(), *r["n"][:2]) for r in second] == [
        (b"t", 1, 4),
        (b"t", 2, 2),
    ]
    back = read(tmp_path / "a.re2")
    assert {r.name.strip(): r.entries.tolist() for r in back.regions} == {
        k.strip(): v for k, v in regions.items()
    }
    np.testing.assert_array_equal(back.field_data["nek5000:periodic"], links)
    np.testing.assert_array_equal(
        back.points[back.cells[0].data], mesh.points[mesh.cells[0].data]
    )


def test_a_periodic_side_alone(tmp_path, write, capfd):
    links = np.array([[0, 2, 1, 3]])
    write(
        tmp_path / "a.re2", _two_cubes({"P": [[0, 2]]}, **{"nek5000:periodic": links})
    )
    assert "1 periodic side" in capfd.readouterr().err
    (records,) = _conditions((tmp_path / "a.re2").read_bytes(), 2, 8)
    assert not records["n"][0, 2:].any()
    with pytest.raises(WriteError, match="side 6"):
        write(tmp_path / "a.re2", _two_cubes({"W": [[0, 6]]}))


def test_what_a_re2_says_and_the_mesh_does_not(tmp_path, read, capfd):
    mio.nek5000.write(tmp_path / "a.re2", _two_cubes({}))
    raw = (tmp_path / "a.re2").read_bytes()
    cut = len(raw) - 16
    records = np.zeros(3, _RECORD)
    records["n"][:, :3] = [[1, 4, 2.5], [1, 2, 0], [2, 6, 0]]
    records["tag"] = [b"T", b"E", b"W"]
    (tmp_path / "a.re2").write_bytes(
        raw[:cut]
        + struct.pack("<d", 1)
        + records[:1].tobytes()
        + struct.pack("<d", 3)
        + records.tobytes()
    )
    mesh = read(tmp_path / "a.re2")
    err = capfd.readouterr().err
    assert "1 curved side" in err and "conditions T are not read" in err
    assert mesh.field_data["nek5000:num_curved"] == [1]
    assert {r.name: r.entries.tolist() for r in mesh.regions} == {
        "T": [[0, 0]],
        "W": [[1, 5]],
    }
    for bad in (
        raw[:60],
        raw[:200],
        raw[:-4],
        raw[:cut] + struct.pack("<d", 9),
        raw[:cut] + struct.pack("<d", -1),
        raw[:cut] + struct.pack("<d", np.nan),
        raw.replace(b"        2  3", b"999999999  3", 1),
        raw.replace(b"        2  3", b"        2  4", 1),
        raw.replace(b"        2  3", b"        x  3", 1),
    ):
        (tmp_path / "a.re2").write_bytes(bad)
        with pytest.raises(ReadError):
            read(tmp_path / "a.re2")


def test_both_engines_write_the_same_bytes(tmp_path):
    mesh = _two_cubes({"v": [[1, 2]], "W": [[0, 4]], "bc3:I": [[1, 1]], "P": [[0, 1]]})
    _core.nek5000_write(str(tmp_path / "a.re2"), mesh)
    _nek5000.write(tmp_path / "b.re2", mesh)
    assert (tmp_path / "a.re2").read_bytes() == (tmp_path / "b.re2").read_bytes()
