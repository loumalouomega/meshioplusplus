"""Ansys Fluent's HDF5 cases (.cas.h5) and data files (.dat.h5)."""

import gzip
import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, ReadError, WriteError, _core
from meshioplusplus.ansys import _ansys
from meshioplusplus.fluent_h5 import _fluent_h5

h5py = pytest.importorskip("h5py")

FIXTURES = pathlib.Path(__file__).resolve().parent / "meshes" / "fluent_vtk"
ROOM = FIXTURES / "room.cas.h5"

_ENGINES = [
    pytest.param(
        "core",
        marks=pytest.mark.skipif(
            not hasattr(_core, "fluent_h5_read"), reason="a core without HDF5"
        ),
    ),
    "python",
]


@pytest.fixture(params=_ENGINES)
def read(request):
    if request.param == "python":
        return _fluent_h5.read

    def core(path, data=None, sibling_data=True):
        return _core.fluent_h5_read(str(path), data or "", sibling_data)

    return core


# The sum of each variable by VTK 9.7.3's vtkFLUENTCFFReader, which reads the cells'
# values and not the faces'.
_VTK = {
    "body_forces": [0.0, -13.0106],
    "ted": 6416.2167,
    "density": 5383.5821,
    "dpm_partition": 0.0,
    "enthalpy": -59430438.1357,
    "tke": 656.5483,
    "mu_lam": 0.0776,
    "mu_turb": 16.4382,
    "pressure": 133146.2192,
    "temperature": 1234298.4618,
    "x_velocity": 374.9637,
    "y_velocity": -201.7398,
}


def test_a_case_fluent_wrote(read):
    mesh = read(ROOM)
    assert mesh.points.shape == (4565, 2)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("quad", 4338),
        ("line", 232),
        ("line", 100),
        ("line", 100),
        ("line", 10),
        ("line", 10),
    ]
    assert {(r.name, r.tag, r.dim, len(r.entries)) for r in mesh.regions} == {
        ("fluid", 2, 2, 4338),
        ("wall-4", 4, 1, 232),
        ("wall-5", 5, 1, 100),
        ("wall-6", 6, 1, 100),
        ("inlet", 7, 1, 10),
        ("outlet", 8, 1, 10),
    }
    kind = mesh.field_data["fluent:zone_type:inlet"].tobytes()
    assert kind == b"velocity-inlet"
    for name, total in _VTK.items():
        np.testing.assert_allclose(mesh.cell_data[name][0].sum(0), total, atol=1e-3)
    # A face variable is on the boundary cells alone.
    assert np.isnan(mesh.cell_data["yplus"][0]).all()
    np.testing.assert_allclose(mesh.cell_data["yplus"][1].sum(), 60701.6611, atol=1e-3)


def test_a_case_in_both_forms(tmp_path, read):
    """The legacy form of the same case gives the same mesh and names."""
    for name in ("room.cas", "room.dat"):
        packed = FIXTURES / f"{name}.gz"
        (tmp_path / name).write_bytes(gzip.decompress(packed.read_bytes()))
    a, b = meshioplusplus.ansys.read(tmp_path / "room.cas"), read(ROOM)
    np.testing.assert_allclose(a.points, b.points)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    assert set(a.cell_data) <= set(b.cell_data)
    assert set(a.field_data) == set(b.field_data)
    for x, y in zip(a.cell_data["pressure"], b.cell_data["pressure"]):
        np.testing.assert_allclose(x, y, rtol=1e-5)


def test_the_data_file(tmp_path, read):
    shutil.copy(ROOM, tmp_path / "a.cas.h5")
    assert set(read(tmp_path / "a.cas.h5").cell_data) == {"ansys:zone"}
    data = str(FIXTURES / "room.dat.h5")
    assert "pressure" in read(tmp_path / "a.cas.h5", data=data).cell_data
    assert "pressure" not in read(ROOM, sibling_data=False).cell_data


def test_by_extension(tmp_path):
    assert meshioplusplus.read(ROOM).cells[0].type == "quad"
    shutil.copy(ROOM, tmp_path / "a.msh.h5")
    assert meshioplusplus.read(tmp_path / "a.msh.h5").cells[0].type == "quad"


# --- small files, for what the case above does not have --------------------------------


def _write_case(path, points, faces, cell_types, cell_zones=None, **groups):
    """``faces``: ``[(zone, zone type, [(nodes, c0, c1), ...]), ...]``, ids from 1."""
    rows = [f for _, _, fs in faces for f in fs]

    def section(group, name, data, first=1, **attrs):
        d = group.create_dataset(name, data=data)
        d.attrs["minId"], d.attrs["maxId"] = [first], [first + len(d) - 1]
        return d

    def table(group, columns):
        for name, values in columns.items():
            group.create_dataset(name, data=np.asarray(values))

    with h5py.File(path, "w") as f:
        m = f.create_group("meshes/1")
        m.attrs["dimension"] = [points.shape[1]]
        m.attrs["nodeCount"] = [len(points)]
        m.attrs["faceCount"] = [len(rows)]
        m.attrs["cellCount"] = [len(cell_types)]
        section(m.create_group("nodes/coords"), "1", points)
        n = m.create_group("faces/nodes/1")
        n.attrs["minId"], n.attrs["maxId"] = [1], [len(rows)]
        n["nnodes"] = np.array([len(r[0]) for r in rows], np.int16)
        n["nodes"] = np.array([i for r in rows for i in r[0]], np.uint32)
        for k, name in ((1, "c0"), (2, "c1")):
            section(m.create_group(f"faces/{name}"), "1", [r[k] for r in rows])
        ends = np.cumsum([len(fs) for _, _, fs in faces])
        table(
            m.create_group("faces/zoneTopology"),
            {
                "id": [z for z, _, _ in faces],
                "zoneType": [t for _, t, _ in faces],
                "minId": [e - len(fs) + 1 for e, (_, _, fs) in zip(ends, faces)],
                "maxId": ends,
            },
        )
        c = m.create_group("cells/ctype/1")
        c.attrs["minId"], c.attrs["maxId"] = [1], [len(cell_types)]
        c.attrs["elementType"] = [0]
        c["cell-types"] = np.array(cell_types, np.int16)
        zones = cell_zones or [(1, 1, len(cell_types))]
        table(
            m.create_group("cells/zoneTopology"),
            {
                "id": [z[0] for z in zones],
                "minId": [z[1] for z in zones],
                "maxId": [z[2] for z in zones],
            },
        )
        for name, (first, kids) in groups.items():
            t = m.create_group(name.replace("_", "/") + "/1")
            t.attrs["minId"], t.attrs["maxId"] = [first], [first + len(kids) - 1]
            t["nkids"] = np.array([len(k) for k in kids], np.int16)
            t["kids"] = np.array([i for k in kids for i in k], np.uint32)


def _box_faces(corners):
    """The six faces of a hexahedron, each with its normal outward."""
    a, b, c, d, e, f, g, h = corners
    return [
        (a, d, c, b),
        (e, f, g, h),
        (a, b, f, e),
        (b, c, g, f),
        (c, d, h, g),
        (d, a, e, h),
    ]


def _refined(path, large_type):
    """A unit cube beside two half cubes: the face at x = 1 is in the file whole and in
    two halves."""
    points, index = [], {}

    def node(*p):
        if p not in index:
            points.append(p)
            index[p] = len(points)
        return index[p]

    def box(x0, x1, y0, y1):
        return [
            node(x, y, z)
            for z in (0.0, 1.0)
            for x, y in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))
        ]

    boxes = [
        box(0.0, 1.0, 0.0, 1.0),
        box(1.0, 1.5, 0.0, 0.5),
        box(1.0, 1.5, 0.5, 1.0),
    ]
    owned = {}
    for cell, corners in enumerate(boxes, 1):
        for f in _box_faces(corners):
            owned.setdefault(frozenset(f), []).append((cell, f))
    interior, wall, refined = [], [], []
    large = frozenset(_box_faces(boxes[0])[3])
    for key, sides in owned.items():
        cell, f = sides[0]
        if key == large:
            refined.append((f[::-1], 1, 0))
        elif len(sides) == 2:
            interior.append((f[::-1], cell, sides[1][0]))
        elif cell > 1 and all(points[i - 1][0] == 1.0 for i in f):
            interior.append((f, 1, cell))  # its normal points into the large cube
        else:
            wall.append((f[::-1], cell, 0))
    faces = [(5, 2, interior), (6, 3, wall), (7, 31, refined)]
    n = len(interior) + len(wall)
    kids = [i for i, f in enumerate(interior, 1) if f[1] == 1]
    assert len(kids) == 2 and len(refined) == 1
    _write_case(
        path,
        np.array(points),
        faces,
        [large_type, 4, 4],
        faces_tree=(n + 1, [kids]),
    )


def test_a_refined_face(tmp_path, read):
    """A hexahedron keeps the large face; a polyhedron takes the small ones."""
    path = tmp_path / "a.cas.h5"
    _refined(path, 4)
    mesh = read(path)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("hexahedron", 3),
        ("quad", 13),
    ]
    volume = [np.ptp(mesh.points[c], axis=0).prod() for c in mesh.cells[0].data]
    np.testing.assert_allclose(volume, [1.0, 0.25, 0.25])
    assert meshioplusplus.compute_quality(mesh)["num_inverted"] == 0

    _refined(path, 7)
    mesh = read(path)
    by_type = {c.type: c.data for c in mesh.cells}
    assert len(by_type["hexahedron"]) == 2 and len(by_type["quad"]) == 13
    (cell,) = by_type["polyhedron10"]
    assert sorted(len(f) for f in cell) == [4] * 7


def test_a_refined_cell(tmp_path, read):
    """The cells that adaption split are left out, in 2-D."""
    points = np.array(
        [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1], [3, 0], [3, 1]], float
    )
    # Cell 1 is split into 2 and 3; cell 4 is beside them.
    wall = [((2, 1), 2, 0), ((1, 4), 2, 0), ((4, 5), 2, 0)]
    wall += [((3, 2), 3, 0), ((5, 6), 3, 0)]
    wall += [((7, 3), 4, 0), ((8, 7), 4, 0), ((6, 8), 4, 0)]
    wall = [(f[::-1], a, b) for f, a, b in wall]
    parent = [((1, 3), 1, 0), ((4, 1), 1, 0), ((6, 4), 1, 0)]
    interior = [((2, 5), 2, 3), ((3, 6), 3, 4)]
    _write_case(
        tmp_path / "a.cas.h5",
        points,
        [(5, 2, interior), (6, 3, wall), (7, 31, parent)],
        [3, 3, 3, 3],
        cells_tree=(1, [[2, 3]]),
    )
    mesh = read(tmp_path / "a.cas.h5")
    assert [(c.type, len(c.data)) for c in mesh.cells] == [("quad", 3), ("line", 8)]
    assert sorted(map(sorted, mesh.cells[0].data.tolist())) == [
        [0, 1, 3, 4],
        [1, 2, 4, 5],
        [2, 5, 6, 7],
    ]
    assert {(r.name, r.tag) for r in mesh.regions} == {("zone_1", 1), ("zone_6", 6)}


def _tetra(path):
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    wall = [((1, 2, 3), 1, 0), ((1, 4, 2), 1, 0), ((2, 4, 3), 1, 0), ((1, 3, 4), 1, 0)]
    _write_case(path, points, [(6, 3, wall)], [2])


def test_the_pieces_of_an_interface(tmp_path, read):
    """They have no nodes, or are left to the faces they are pieces of."""
    path = tmp_path / "a.cas.h5"
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    faces = [((1, 2, 3), 1, 0), ((1, 4, 2), 1, 0), ((2, 4, 3), 1, 0), ((1, 3, 4), 1, 0)]
    pieces = [((), 1, 1), ((1, 2, 3), 1, 1)]
    _write_case(path, points, [(9, 2, pieces), (6, 3, faces)], [2])
    with h5py.File(path, "r+") as f:
        f["meshes/1/faces/interface/nciTopology"] = np.array(
            [[9, 1, 2, 0, 0]], np.uint64
        )
    mesh = read(path)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("tetra", 1),
        ("triangle", 4),
    ]


def test_phases_and_names(tmp_path, read):
    path = tmp_path / "a.cas.h5"
    _tetra(path)
    with h5py.File(tmp_path / "a.dat.h5", "w") as f:
        for i, name in enumerate(
            ("SV_P", "SV_P_M1", "SV_U_MEAN", "SV_Y_0", "SV_UDM_I", "SV_O"), 1
        ):
            for phase in ("phase-1", "phase-2"):
                d = f.create_dataset(
                    f"results/1/{phase}/cells/{name}/1",
                    data=[float(i) if phase == "phase-1" else -float(i)],
                )
                d.attrs["minId"], d.attrs["maxId"] = [1], [1]
        for k, name in enumerate(("1", "2")):  # the faces 1-2 and 4, not 3
            d = f.create_dataset(
                f"results/1/phase-1/faces/SV_P/{name}", data=[[7.0, 8.0], [9.0]][k]
            )
            d.attrs["minId"], d.attrs["maxId"] = [[1], [4]][k], [[2], [4]][k]
        f["results/1/phase-1/cells/fields"] = b"SV_P;"
    mesh = read(path)
    names = ["pressure", "pressure_m1", "x_velocity_mean", "y_0", "udm_i", "sdr"]
    assert set(mesh.cell_data) == {"ansys:zone", *names} | {
        f"phase-2:{n}" for n in names
    }
    for i, name in enumerate(names, 1):
        assert mesh.cell_data[name][0] == [i]
        assert mesh.cell_data[f"phase-2:{name}"][0] == [-i]
    np.testing.assert_array_equal(mesh.cell_data["pressure"][1], [7, 8, np.nan, 9])


def _damage(name):
    def cut(f):
        del f[name]

    return cut


def _set(name, attribute, value):
    def change(f):
        f[name].attrs[attribute] = [value]

    return change


def _replace(name, values):
    def change(f):
        attrs = dict(f[name].attrs)
        del f[name]
        f[name] = np.asarray(values)
        f[name].attrs.update(attrs)

    return change


@pytest.mark.parametrize(
    "damage",
    [
        _damage("meshes"),
        _damage("meshes/1/nodes"),
        _damage("meshes/1/cells/zoneTopology"),
        _damage("meshes/1/faces/nodes/1/nnodes"),
        _set("meshes/1", "dimension", 4),
        _set("meshes/1", "nodeCount", 2**40),
        _set("meshes/1", "nodeCount", -1),
        _set("meshes/1", "faceCount", 2**40),
        _set("meshes/1", "cellCount", 2**40),
        _set("meshes/1/nodes/coords/1", "maxId", 2**62),
        _set("meshes/1/faces/c0/1", "minId", -(2**62)),
        _replace("meshes/1/faces/nodes/1/nodes", [99] * 12),
        _replace("meshes/1/faces/nodes/1/nodes", [1] * 11),
        _replace("meshes/1/faces/nodes/1/nnodes", [-3, 6, 6, 3]),
        _replace("meshes/1/faces/c0/1", [1]),
        _replace("meshes/1/faces/zoneTopology/maxId", [2**62]),
        _replace("meshes/1/cells/zoneTopology/maxId", [2**62]),
    ],
)
def test_a_damaged_case(tmp_path, read, damage):
    path = tmp_path / "a.cas.h5"
    _tetra(path)
    assert read(path).cells[0].type == "tetra"
    with h5py.File(path, "r+") as f:
        damage(f)
    with pytest.raises(ReadError):
        read(path)


def test_not_a_case(tmp_path, read):
    (tmp_path / "a.cas.h5").write_bytes(b"(0 not HDF5)")
    for name in ("a.cas.h5", "missing.cas.h5"):
        with pytest.raises(ReadError):
            read(tmp_path / name)


# --- writing: both forms, from both engines ---------------------------------------------


@pytest.fixture(params=_ENGINES)
def write(request, monkeypatch):
    """Writes a file of either form with one engine."""
    if request.param == "python":
        writers = {".h5": _fluent_h5.write, "": _ansys.write}
    else:
        writers = {
            ".h5": lambda path, mesh: _core.fluent_h5_write(str(path), mesh),
            "": lambda path, mesh: _core.ansys_write(str(path), mesh, True),
        }
    return lambda path, mesh: writers[".h5" if str(path).endswith(".h5") else ""](
        path, mesh
    )


def _zones(mesh):
    return {(r.name, r.tag, r.dim, len(r.entries)) for r in mesh.regions}


@pytest.mark.parametrize("ext", [".cas", ".cas.h5"])
def test_a_case_written_again(tmp_path, write, ext):
    a = meshioplusplus.read(ROOM)
    write(tmp_path / f"a{ext}", a)
    b = meshioplusplus.read(tmp_path / f"a{ext}")
    np.testing.assert_array_equal(a.points, b.points)
    assert _zones(a) == _zones(b)
    for x, y in zip(a.cells, b.cells):
        assert (x.type, len(x.data)) == (y.type, len(y.data))
    lost = set(a.cell_data) - set(b.cell_data)
    # Variables a legacy data file has no number for.
    assert lost == (
        set()
        if ext == ".cas.h5"
        else {
            "artificial_wall_flag",
            "dpm_partition",
            "dt_bc_source",
            "heat_flux_sensible",
            "wall_vv",
        }
    )
    for name in b.cell_data:
        for x, y in zip(a.cell_data[name], b.cell_data[name]):
            np.testing.assert_array_equal(x, y)
    for name in ("inlet", "outlet", "wall-4", "fluid"):
        key = f"fluent:zone_type:{name}"
        assert bytes(a.field_data[key]) == bytes(b.field_data[key])


def _every_type():
    """A cube of each of five shapes apart from each other, two zones."""
    unit = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        + [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
        dtype=float,
    )
    points = np.concatenate([unit + [3 * k, 0, 0] for k in range(4)])
    cells = [
        ("hexahedron", [list(range(8))]),
        ("tetra", [[8, 9, 11, 12]]),
        ("pyramid", [[16, 17, 18, 19, 20]]),
        ("wedge", [[24, 25, 27, 28, 29, 31]]),
        ("quad", [[0, 3, 2, 1]]),
    ]
    zone = [np.array([k]) for k in (5, 5, 5, 6, 9)]
    pressure = [np.array([k], dtype=np.float32) for k in (1, 2, 3, 4, 5)]
    return Mesh(points, cells, cell_data={"ansys:zone": zone, "pressure": pressure})


@pytest.mark.parametrize("ext", [".cas", ".cas.h5"])
def test_mixed_zones(tmp_path, write, ext):
    write(tmp_path / f"a{ext}", _every_type())
    mesh = meshioplusplus.read(tmp_path / f"a{ext}")
    volume = {"hexahedron": 1, "tetra": 2, "pyramid": 3, "wedge": 4}
    found = dict(zip((c.type for c in mesh.cells), mesh.cell_data["pressure"]))
    assert {k: float(found[k][0]) for k in volume} == volume
    marked = [
        float(p[0])
        for z, p in zip(mesh.cell_data["ansys:zone"], mesh.cell_data["pressure"])
        if z[0] == 9
    ]
    assert marked == [5]


@pytest.mark.skipif(not hasattr(_core, "fluent_h5_write"), reason="no HDF5 core")
def test_both_engines_write_the_same_datasets(tmp_path):
    for k, mesh in enumerate((_every_type(), meshioplusplus.read(ROOM))):
        for d in ("core", "python"):
            (tmp_path / d).mkdir(exist_ok=True)
        _core.fluent_h5_write(str(tmp_path / "core" / f"{k}.cas.h5"), mesh)
        _fluent_h5.write(tmp_path / "python" / f"{k}.cas.h5", mesh)
        for ext in ("cas", "dat"):
            with (
                h5py.File(tmp_path / "core" / f"{k}.{ext}.h5") as a,
                h5py.File(tmp_path / "python" / f"{k}.{ext}.h5") as b,
            ):
                names, other = [], []
                a.visit(names.append)
                b.visit(other.append)
                assert names == other
                for name in names:
                    assert {n: (v.dtype, v[0]) for n, v in a[name].attrs.items()} == {
                        n: (v.dtype, v[0]) for n, v in b[name].attrs.items()
                    }
                    if isinstance(a[name], h5py.Dataset):
                        assert a[name].dtype == b[name].dtype
                        assert a[name].shape == b[name].shape
                        assert a[name][()].tobytes() == b[name][()].tobytes()


def test_the_name_of_a_dataset(tmp_path, write, capfd):
    names = {
        "pressure": "phase-1/cells/SV_P",
        "tke_m1": "phase-1/cells/SV_K_M1",
        "udm_i": "phase-1/cells/SV_UDM_I",
        "phase-2:vof": "phase-2/cells/SV_VOF",
        "Temp": "phase-1/cells/Temp",  # Fluent has no name for it
    }
    mesh = Mesh(np.eye(4, 3), [("tetra", [[0, 1, 2, 3]])])
    mesh.cell_data = {n: [np.array([float(k)])] for k, n in enumerate(names)}
    mesh.cell_data["a/b"] = [np.array([1.0])]
    write(tmp_path / "a.cas.h5", mesh)
    with h5py.File(tmp_path / "a.dat.h5") as f:
        for k, path in enumerate(names.values()):
            assert f[f"results/1/{path}/1"][()] == [k]
    assert "a/b" in capfd.readouterr().err
    assert set(meshioplusplus.read(tmp_path / "a.cas.h5").cell_data) == {
        "ansys:zone",
        *names,
    }


@pytest.mark.parametrize("ext", ["", ".h5"])
def test_a_mesh_file_has_no_data_file(tmp_path, write, ext, capfd):
    write(tmp_path / f"a.msh{ext}", _every_type())
    assert [p.name for p in tmp_path.iterdir()] == [f"a.msh{ext}"]
    # A case without data leaves an older data file, and says so.
    write(tmp_path / f"a.cas{ext}", _every_type())
    assert (tmp_path / f"a.dat{ext}").exists()
    capfd.readouterr()
    mesh = _every_type()
    del mesh.cell_data["pressure"]
    write(tmp_path / f"a.cas{ext}", mesh)
    assert "earlier case" in capfd.readouterr().err


@pytest.mark.parametrize("ext", ["", ".h5"])
def test_the_type_of_a_zone(tmp_path, write, ext):
    mesh = _every_type()
    mesh.regions = [
        meshioplusplus.Region("top", "cell", [4], tag=9, dim=2),
        meshioplusplus.Region("block", "cell", [0, 1, 2], tag=5, dim=3),
    ]
    for given, want in (("outflow", "outflow"), ("periodic", "wall"), ("?", "wall")):
        for name, kind in (("top", given), ("block", "solid")):
            mesh.field_data[f"fluent:zone_type:{name}"] = np.frombuffer(
                kind.encode(), dtype=np.uint8
            )
        write(tmp_path / f"a.msh{ext}", mesh)
        found = meshioplusplus.read(tmp_path / f"a.msh{ext}").field_data
        assert bytes(found["fluent:zone_type:top"]).decode() == want
        assert bytes(found["fluent:zone_type:block"]) == b"solid"


def test_what_a_case_cannot_hold(tmp_path, write):
    line = Mesh(np.zeros((2, 3)), [("line", [[0, 1]])])
    with pytest.raises(WriteError):
        write(tmp_path / "a.cas.h5", line)
    with pytest.raises(WriteError):
        write(tmp_path / "missing" / "a.cas.h5", _every_type())


@pytest.mark.parametrize("ext", [".cas", ".cas.h5"])
def test_vtk_reads_a_written_case(tmp_path, write, ext):
    pytest.importorskip("vtk")
    from vtkmodules.util.numpy_support import vtk_to_numpy

    if ext == ".cas":
        from vtkmodules.vtkIOGeometry import vtkFLUENTReader as Reader
    else:
        pytest.importorskip("vtkmodules.vtkIOFLUENTCFF")
        from vtkmodules.vtkIOFLUENTCFF import vtkFLUENTCFFReader as Reader

    write(tmp_path / f"a{ext}", _every_type())
    reader = Reader()
    reader.SetFileName(str(tmp_path / f"a{ext}"))
    reader.UpdateInformation()
    reader.EnableAllCellArrays()
    reader.Update()
    out = reader.GetOutput()
    first, second = out.GetBlock(0), out.GetBlock(1)
    assert [first.GetCellType(k) for k in range(3)] == [12, 10, 14]
    assert second.GetCellType(0) == 13
    name = "PRESSURE" if ext == ".cas" else "SV_P"
    values = vtk_to_numpy(first.GetCellData().GetArray(name))
    np.testing.assert_array_equal(values, [1, 2, 3])
