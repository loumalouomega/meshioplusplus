"""EnSight files as producers other than meshio++ write them: EnSight 6, several
steps in one file, structured variables, and variables with gaps. Every file is
built here; the reading was compared with VTK's readers on its own samples."""

import struct

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus.ensight import _ensight


@pytest.fixture(params=["core", "python"])
def read(request):
    return _core.ensight_read if request.param == "core" else _ensight.read


def _call(read, path, step=0):
    return read(str(path), step)


def _case(tmp_path, geo, variables="", kind="ensight gold", time="", suffix=".case"):
    path = tmp_path / ("run" + suffix)
    path.write_text(
        f"FORMAT\ntype: {kind}\n\nGEOMETRY\nmodel: {geo}\n\nVARIABLE\n{variables}\n{time}"
    )
    return path


def _six(values):
    """EnSight 6's ``6e12.5`` lines; a negative number leaves no blank."""
    lines = [values[i : i + 6] for i in range(0, len(values), 6)]
    return "".join("".join(f"{v:12.5e}" for v in line) + "\n" for line in lines)


def _text(s):
    return s.encode().ljust(80, b"\0")


POINTS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (2, 0, -1)]


def _v6_geo(mode, ids=(3, 1, 2, 5, 4), conn=((3, 1, 2, 5), (1, 4, 2))):
    given = mode in ("given", "ignore")
    rows = "".join((f"{i:8d}" if given else "") + _six(p) for i, p in zip(ids, POINTS))
    cell = f"{9:8d}" if given else ""
    return (
        f"EnSight 6\nby hand\nnode id {mode}\nelement id {mode}\ncoordinates\n"
        f"{5:8d}\n{rows}"
        f"part 3\nquad\nquad4\n{1:8d}\n{cell}{''.join(f'{v:8d}' for v in conn[0])}\n"
        f"part 5\ntriangle\ntria3\n{1:8d}\n{cell}{''.join(f'{v:8d}' for v in conn[1])}\n"
    )


@pytest.mark.parametrize(
    "mode, expected",
    [
        ("given", ([0, 1, 2, 3], [1, 4, 2])),  # nodes by their ids
        ("ignore", ([2, 0, 1, 4], [0, 3, 1])),  # by position, as VTK reads it
        ("assign", ([2, 0, 1, 4], [0, 3, 1])),
    ],
)
def test_ensight_6_ascii(tmp_path, read, mode, expected):
    (tmp_path / "g.geo").write_text(_v6_geo(mode))
    (tmp_path / "v").write_text("v\n" + _six([float(i) for i in range(15)]))
    (tmp_path / "e").write_text(
        "e\npart 3\nquad4\n" + _six([1, 2, 3]) + "part 5\ntria3\n" + _six([4, -5, -6])
    )
    mesh = _call(
        read,
        _case(
            tmp_path,
            "g.geo",
            "vector per node: v v\nvector per element: e e",
            kind="ensight",
        ),
    )
    np.testing.assert_allclose(mesh.points, POINTS)
    assert [c.type for c in mesh.cells] == ["quad", "triangle"]
    assert [c.data.tolist() for c in mesh.cells] == [[expected[0]], [expected[1]]]
    np.testing.assert_allclose(mesh.point_data["v"], np.arange(15.0).reshape(5, 3))
    np.testing.assert_allclose(np.vstack(mesh.cell_data["e"]), [[1, 2, 3], [4, -5, -6]])
    assert [int(p[0]) for p in mesh.cell_data["ensight:part"]] == [3, 5]


def _v6_block(binary, order):
    """A 3x2x2 structured part next to a triangle, and its per-node and
    per-element vectors, whose component order depends on the encoding."""
    ni, nj, nk = 3, 2, 2
    lattice = [(i, j, k) for k in range(nk) for j in range(nj) for i in range(ni)]
    free = [(9, 9, 9), (10, 9, 9), (9, 10, 9)]
    planar = [p[c] for c in range(3) for p in lattice]
    nodal = np.arange(36.0).reshape(12, 3)
    cellwise = np.arange(6.0).reshape(2, 3)
    shared = np.arange(100.0, 109.0).reshape(3, 3)
    if not binary:
        geo = (
            f"d\nd\nnode id off\nelement id off\ncoordinates\n{3:8d}\n"
            + "".join(_six(p) for p in free)
            + f"part 1\nblock\nblock iblanked\n{ni:8d}{nj:8d}{nk:8d}\n"
            + "".join(_six(planar[c * 12 : c * 12 + 12]) for c in range(3))
            + "".join(f"{v:8d}" for v in [1] * 11 + [0])
            + f"\npart 2\ntri\ntria3\n{1:8d}\n{1:8d}{2:8d}{3:8d}\n"
        )
        v = "v\n" + _six(shared.ravel().tolist()) + "part 1\nblock\n"
        v += "".join(_six(nodal[:, c].tolist()) for c in range(3))
        e = "e\npart 1\nblock\n" + "".join(_six(cellwise[:, c]) for c in range(3))
        e += "part 2\ntria3\n" + _six([7, 8, 9])
        return geo.encode(), v.encode(), e.encode(), nodal, cellwise, shared

    def ints(*values):
        return struct.pack(f"{order}{len(values)}i", *values)

    def floats(values):
        values = np.ravel(values)
        return struct.pack(f"{order}{len(values)}f", *values)

    records = ["C Binary", "d", "d", "node id off", "element id off", "coordinates"]
    geo = b"".join(map(_text, records)) + ints(3) + floats(free)
    geo += _text("part 1") + _text("block") + _text("block iblanked")
    geo += ints(ni, nj, nk) + floats(planar) + ints(*[1] * 11, 0)
    geo += _text("part 2") + _text("tri") + _text("tria3") + ints(1, 1, 2, 3)
    v = _text("v") + floats(shared) + _text("part 1") + _text("block") + floats(nodal)
    e = _text("e") + _text("part 1") + _text("block") + floats(cellwise)
    e += _text("part 2") + _text("tria3") + floats([7, 8, 9])
    return geo, v, e, nodal, cellwise, shared


@pytest.mark.parametrize("binary, order", [(False, "<"), (True, "<"), (True, ">")])
def test_ensight_6_structured_part(tmp_path, read, binary, order):
    geo, v, e, nodal, cellwise, shared = _v6_block(binary, order)
    for name, data in (("g.geo", geo), ("v", v), ("e", e)):
        (tmp_path / name).write_bytes(data)
    mesh = _call(
        read,
        _case(
            tmp_path,
            "g.geo",
            "vector per node: v v\nvector per element: e e",
            kind="ensight",
        ),
    )
    assert [c.type for c in mesh.cells] == ["hexahedron", "triangle"]
    assert mesh.points.shape == (15, 3)
    np.testing.assert_allclose(mesh.points[3:6], [[0, 0, 0], [1, 0, 0], [2, 0, 0]])
    np.testing.assert_allclose(mesh.point_data["v"], np.vstack([shared, nodal]))
    np.testing.assert_allclose(mesh.cell_data["e"][0], cellwise)
    np.testing.assert_allclose(mesh.cell_data["e"][1], [[7, 8, 9]])
    assert mesh.point_data["ensight:iblank"].tolist() == [1] * 14 + [0]
    assert list(mesh.field_data["meshio:structured:0"]) == [3, 2, 2]


GOLD = (
    "d\nd\nnode id assign\nelement id assign\n"
    "part\n         1\nfirst\ncoordinates\n         4\n"
    "0.0\n1.0\n1.0\n0.0\n0.0\n0.0\n1.0\n1.0\n0.0\n0.0\n0.0\n0.0\n"
    "tria3\n         2\n         1         2         3\n         1         3         4\n"
    "part\n         2\nsecond\ncoordinates\n         3\n"
    "5.0\n6.0\n5.0\n5.0\n5.0\n6.0\n0.0\n0.0\n0.0\n"
    "tria3\n         1\n         1         2         3\n"
)


def test_gaps_in_variables_are_nan(tmp_path, read):
    (tmp_path / "g.geo").write_text(GOLD)
    # undef: the value that stands for "none" comes first; part 2 is left out.
    (tmp_path / "u").write_text("u\npart\n1\ncoordinates undef\n-9.0\n1\n-9.0\n3\n4\n")
    # partial: how many, which, and their values.
    (tmp_path / "p").write_text("p\npart\n1\ntria3 partial\n1\n2\n7.5\n")
    mesh = _call(
        read,
        _case(tmp_path, "g.geo", "scalar per node: u u\nscalar per element: p p"),
    )
    nan = np.nan
    np.testing.assert_equal(mesh.point_data["u"], [1, nan, 3, 4, nan, nan, nan])
    np.testing.assert_equal(mesh.cell_data["p"][0], [nan, 7.5])
    np.testing.assert_equal(mesh.cell_data["p"][1], [nan])


@pytest.mark.parametrize(
    "text, message",
    [
        ("v\npart\n7\ntria3\n1\n2\n", "part 7"),
        ("v\npart\n1\nquad4\n1\n2\n", "'quad4'"),
        ("v\npart\n1\ntria3 partial\n3\n1\n2\n2\n1\n1\n1\n", "more values"),
    ],
)
def test_a_variable_the_geometry_has_no_place_for(tmp_path, read, text, message):
    (tmp_path / "g.geo").write_text(GOLD)
    (tmp_path / "v").write_text(text)
    with pytest.raises(meshioplusplus.ReadError, match=message):
        _call(read, _case(tmp_path, "g.geo", "scalar per element: v v"))


def test_structured_variables(tmp_path, read):
    (tmp_path / "g.geo").write_text(
        "d\nd\nnode id given\nelement id given\npart\n1\nb\nblock rectilinear\n"
        "3 2 1\n0\n1\n2\n0\n5\n0\n"
    )
    nodal = np.arange(18.0).reshape(6, 3)
    (tmp_path / "v").write_text(
        "v\npart\n1\nblock\n" + "".join(f"{x}\n" for x in nodal.T.ravel())
    )
    (tmp_path / "e").write_text("e\npart\n1\nblock\n3\n4\n")
    mesh = _call(
        read,
        _case(tmp_path, "g.geo", "vector per node: v v\nscalar per element: e e"),
    )
    np.testing.assert_allclose(mesh.point_data["v"], nodal)
    np.testing.assert_allclose(mesh.cell_data["e"][0], [3, 4])


def test_ids_after_a_block_are_skipped(tmp_path, read):
    """EnSight Gold puts a block's ids after its coordinates."""
    (tmp_path / "g.geo").write_text(
        "d\nd\nnode id given\nelement id given\npart\n1\nb\nblock\n3 1 1\n"
        "0\n1\n2\n0\n0\n0\n0\n0\n0\n11\n12\n13\n21\n22\n"
        "part\n2\nc\nblock uniform\n2 1 1\n0\n0\n0\n1\n1\n1\n"
    )
    mesh = _call(read, tmp_path / "g.geo")
    assert [len(c.data) for c in mesh.cells] == [2, 1]
    np.testing.assert_allclose(mesh.points[:3, 0], [0, 1, 2])


@pytest.mark.parametrize("binary", [False, True])
def test_several_steps_in_one_file(tmp_path, read, binary):
    """A file set: each step between BEGIN and END TIME STEP records."""

    def geo(x):
        if not binary:
            return (
                "BEGIN TIME STEP\nd\nd\nnode id off\nelement id off\npart\n1\np\n"
                f"coordinates\n2\n0\n{x}\n0\n0\n0\n0\nbar2\n1\n1 2\nEND TIME STEP\n"
            ).encode()
        names = ["BEGIN TIME STEP", "d", "d", "node id off", "element id off", "part"]
        return (
            b"".join(map(_text, names))
            + struct.pack(">i", 1)
            + _text("p")
            + _text("coordinates")
            + struct.pack(">i6f", 2, 0, x, 0, 0, 0, 0)
            + _text("bar2")
            + struct.pack(">3i", 1, 1, 2)
            + _text("END TIME STEP")
        )

    def values(a, b):
        if not binary:
            return (
                f"BEGIN TIME STEP\nt\npart\n1\ncoordinates\n{a}\n{b}\nEND TIME STEP\n"
            ).encode()
        return (
            _text("BEGIN TIME STEP")
            + _text("t")
            + _text("part")
            + struct.pack(">i", 1)
            + _text("coordinates")
            + struct.pack(">2f", a, b)
            + _text("END TIME STEP")
        )

    head = _text("C Binary") if binary else b""
    (tmp_path / "g.geo").write_bytes(head + geo(1) + geo(2) + geo(3))
    (tmp_path / "t").write_bytes(values(1, 2) + values(3, 4) + values(5, 6))
    case = _case(
        tmp_path,
        "1 1 g.geo",
        "scalar per node: 1 1 t t",
        time="TIME\ntime set: 1\nnumber of steps: 3\ntime values: 0 0.5 1\n"
        "FILE\nfile set: 1\nnumber of steps: 3\n",
    )
    for step in range(3):
        mesh = _call(read, case, step)
        assert mesh.points[1, 0] == step + 1
        assert mesh.point_data["t"].tolist() == [2 * step + 1, 2 * step + 2]
    assert _call(read, case, -1).points[1, 0] == 3


def test_time_sets_of_other_lengths(tmp_path, read):
    """The requested step counts in the set with the most steps; another set gives
    its last step that is not after that time. ``filename numbers`` lists names."""
    for name, x in (("g1.geo", 1.0), ("g5.geo", 2.0)):
        (tmp_path / name).write_text(GOLD.replace("0.0\n1.0\n", f"0.0\n{x}\n", 1))
    for i, number in enumerate((2, 3, 7, 11)):
        (tmp_path / f"v{number:02d}").write_text(
            f"v\npart\n1\ncoordinates\n{i}\n{i}\n{i}\n{i}\n"
        )
    case = _case(
        tmp_path,
        "1 g*.geo",
        "scalar per node: 2 v v**",
        time="TIME\ntime set: 1\nnumber of steps: 2\nfilename numbers: 1\n 5\n"
        "time values: 0 2.5\n"
        "time set: 2\nnumber of steps: 4\nfilename numbers: 2 3\n7 11\n"
        "time values: 0 1\n2 3\n",
    )
    got = [_call(read, case, step) for step in range(4)]
    assert [m.point_data["v"][0] for m in got] == [0, 1, 2, 3]
    assert [m.points[1, 0] for m in got] == [1, 1, 1, 2]
    meta = meshioplusplus.read_metadata(case)
    assert list(meta["time_values"]) == [0, 1, 2, 3]


def test_polyhedra_split_by_node_count_keep_their_values(tmp_path, read):
    """One ``nfaced`` section becomes a block per node count, and a per-element
    variable still has one section for it."""
    tet = [[1, 2, 3], [1, 2, 4], [2, 3, 4], [1, 3, 4]]
    pyramid = [[1, 2, 5, 3], [1, 2, 4], [2, 5, 4], [5, 3, 4], [3, 1, 4]]
    cells = [tet, pyramid, tet]
    faces = [f for c in cells for f in c]
    coords = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0)], float)
    (tmp_path / "g.geo").write_text(
        "d\nd\nnode id off\nelement id off\npart\n1\np\ncoordinates\n5\n"
        + "".join(f"{x}\n" for x in coords.T.ravel())
        + "nfaced\n3\n"
        + "".join(f"{len(c)}\n" for c in cells)
        + "".join(f"{len(f)}\n" for f in faces)
        + "".join(" ".join(map(str, f)) + "\n" for f in faces)
    )
    (tmp_path / "e").write_text("e\npart\n1\nnfaced\n10\n20\n30\n")
    mesh = _call(read, _case(tmp_path, "g.geo", "scalar per element: e e"))
    got = {c.type: d.tolist() for c, d in zip(mesh.cells, mesh.cell_data["e"])}
    assert got == {"polyhedron4": [10, 30], "polyhedron5": [20]}


def test_encas_and_lower_case_header(tmp_path, read):
    """Ansys writes ``.encas``, and some producers ``C binary``."""
    mesh = meshioplusplus.Mesh(
        np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]), [("triangle", [[0, 1, 2]])]
    )
    meshioplusplus.write(tmp_path / "a.encas", mesh)
    assert (tmp_path / "a.geo").exists()
    data = (tmp_path / "a.geo").read_bytes()
    assert data.startswith(b"C Binary")
    (tmp_path / "a.geo").write_bytes(data.replace(b"C Binary", b"C binary", 1))
    out = _call(read, tmp_path / "a.encas")
    np.testing.assert_allclose(out.points, mesh.points)
    assert meshioplusplus.read(tmp_path / "a.encas").cells[0].type == "triangle"


@pytest.mark.parametrize(
    "token, value", [("1.5D+02", 150), ("1.5-102", 1.5e-102), ("-2.5+100", -2.5e100)]
)
def test_fortran_numbers(tmp_path, read, token, value):
    (tmp_path / "g.geo").write_text(GOLD.replace("5.0\n6.0", f"{token}\n6.0", 1))
    assert _call(read, tmp_path / "g.geo").points[4, 0] == pytest.approx(value)


@pytest.mark.parametrize("binary", [False, True])
def test_damaged_files_are_read_errors(tmp_path, read, binary):
    """Cut and overwritten files end in a ReadError or in a mesh."""
    geo, v, e, *_ = _v6_block(binary, "<")
    case = _case(
        tmp_path,
        "g.geo",
        "vector per node: v v\nvector per element: e e",
        kind="ensight",
    )
    rng = np.random.default_rng(7)
    files = {"g.geo": geo, "v": v, "e": e}
    for trial in range(120):
        for name, data in files.items():
            (tmp_path / name).write_bytes(data)
        name = ("g.geo", "g.geo", "v", "e")[trial % 4]
        data = bytearray(files[name])
        if trial % 3 == 0:
            data = data[: rng.integers(0, len(data))]
        else:
            at = rng.integers(0, len(data) - 4)
            data[at : at + 4] = rng.bytes(4) if binary else b"9999"
        (tmp_path / name).write_bytes(bytes(data))
        try:
            _call(read, case)
        except meshioplusplus.ReadError:
            pass
