"""Tests for PyFR HDF5 meshes (.pyfrm) and solutions (.pyfrs)."""

import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core
from meshioplusplus._regions import Region
from meshioplusplus.pyfr import _pyfr

h5py = pytest.importorskip("h5py")

DATA = pathlib.Path(__file__).resolve().parent / "meshes" / "pyfr"

NAMES_2D = ["rho", "rhou", "rhov", "E"]


def _core_read(path, solution="", discontinuous=False):
    return _core.pyfr_read(
        str(path), solution=str(solution), discontinuous=discontinuous
    )


def _core_write(path, mesh):
    _core.pyfr_write(str(path), mesh)


def _py_read(path, solution=None, discontinuous=False):
    return _pyfr.read(str(path), solution or None, discontinuous)


READS = [pytest.param(_py_read, id="python")]
WRITES = [pytest.param(_pyfr.write, id="python")]
if getattr(_core, "__has_hdf5__", False) and hasattr(_core, "pyfr_read"):
    READS.append(pytest.param(_core_read, id="core"))
    WRITES.append(pytest.param(_core_write, id="core"))
reads = pytest.mark.parametrize("read", READS)
writes = pytest.mark.parametrize("write", WRITES)


def _regions(mesh):
    return {r.name: np.asarray(r.entries).tolist() for r in mesh.regions}


def _contents(path):
    """Every dataset and attribute but the identifier, which hashes the bytes."""
    out = {}

    def visit(name, item):
        if isinstance(item, h5py.Dataset):
            out[name] = item[()]
        for key, value in item.attrs.items():
            out[f"{name}@{key}"] = np.asarray(value)

    with h5py.File(path, "r") as f:
        f.visititems(visit)
    return out


# --- against PyFR's own export --------------------------------------------------------


@pytest.mark.parametrize(
    "name, types, sides",
    [
        (
            "half",
            [("VTK_LAGRANGE_TRIANGLE", 2, 10), ("VTK_LAGRANGE_QUADRILATERAL", 13, 16)],
            {"cut": 4, "far": 8, "wall": 4},
        ),
        (
            "mixed",
            [
                ("tetra10", 1, 10),
                ("hexahedron27", 1, 27),
                ("wedge18", 2, 18),
                ("pyramid14", 2, 14),
            ],
            {"periodic_x_l": 1, "periodic_x_r": 1, "wall": 18},
        ),
    ],
)
@reads
def test_mesh_and_solution_are_what_pyfr_exports(read, name, types, sides):
    mesh = read(DATA / f"{name}.pyfrm", DATA / f"{name}.pyfrs", True)
    assert sorted((c.type, *c.data.shape) for c in mesh.cells) == sorted(types)
    assert {k: len(v) for k, v in _regions(mesh).items()} == sides
    assert mesh.field_data["meshio:time"] == pytest.approx([1e-07])

    ref = np.load(DATA / "exports.npz")
    points, rho = ref[f"{name}_points"], mesh.point_data["rho"]
    velocity = np.column_stack(
        [
            mesh.point_data[k] / rho
            for k in ("rhou", "rhov", "rhow")[: 2 if name == "half" else 3]
        ]
    )
    kinetic = 0.5 * rho * (velocity**2).sum(axis=1)
    pressure = 0.4 * (mesh.point_data["E"] - kinetic)
    for i, x in enumerate(mesh.points):
        # Several elements have a node here, each with its own values.
        near = np.flatnonzero(np.abs(points - x).max(axis=1) < 1e-10)
        assert np.abs(ref[f"{name}_rho"][near] - rho[i]).min() < 1e-12
        # Of these PyFR interpolates its own values at the solution points.
        assert np.abs(ref[f"{name}_p"][near] - pressure[i]).min() < 1e-3
        u = ref[f"{name}_u"][near, : velocity.shape[1]]
        assert np.abs(u - velocity[i]).max(axis=1).min() < 1e-3


@reads
def test_high_order_cells_are_in_vtk_s_node_order(read):
    """PyFR's export writes the same types, node by node."""
    ref = np.load(DATA / "exports.npz")
    cells = np.split(ref["half_conn"], ref["half_offsets"][1:-1])
    cells = [ref["half_points"][c] for c in cells]
    mesh = read(DATA / "half.pyfrm")
    ours = [x for c in mesh.cells for x in mesh.points[c.data]]
    assert len(cells) == len(ours)
    for x in ours:  # the export has its curved elements first
        want = cells[np.argmin([np.abs(x.mean(0) - y.mean(0)).max() for y in cells])]
        if len(x) == 10:  # and its triangles from their last corner
            want = want[[1, 2, 0, 5, 6, 7, 8, 3, 4, 9]]
        np.testing.assert_allclose(x, want, atol=1e-12)


@reads
def test_the_sides_lie_on_their_boundaries(read):
    """`half` is the ring between radii 0.4 and 1, cut along x = 0."""
    for name in ("half", "half_v2"):
        mesh = read(DATA / f"{name}.pyfrm")
        corners = [
            c.data[:, :3] if "TRIANGLE" in c.type else c.data[:, :4] for c in mesh.cells
        ]
        corners = [row for block in corners for row in block]
        ends = {}
        for region, entries in _regions(mesh).items():
            ends[region] = np.array(
                [
                    mesh.points[[corners[c][s], corners[c][(s + 1) % len(corners[c])]]]
                    for c, s in entries
                ]
            )
        assert sorted(ends) == ["cut", "far", "wall"]
        np.testing.assert_allclose(ends["cut"][..., 0], 0.0, atol=1e-10)
        radius = np.linalg.norm(ends["far"], axis=-1)
        np.testing.assert_allclose(radius, 1.0, atol=1e-10)
        radius = np.linalg.norm(ends["wall"], axis=-1)
        np.testing.assert_allclose(radius, 0.4, atol=1e-10)


@reads
def test_the_layout_of_pyfr_1_and_2(read):
    """The same case from PyFR 2.1: the same elements and sides."""
    new = read(DATA / "half.pyfrm", DATA / "half.pyfrs")
    old = read(DATA / "half_v2.pyfrm", DATA / "half_v2.pyfrs")
    assert [(c.type, c.data.shape) for c in new.cells] == [
        (c.type, c.data.shape) for c in old.cells
    ]
    assert len(old.points) == len(np.unique(np.round(old.points, 12), axis=0))
    centers = [
        np.concatenate([m.points[c.data].mean(axis=1) for c in m.cells])
        for m in (new, old)
    ]
    match = [int(np.abs(centers[0] - x).sum(axis=1).argmin()) for x in centers[1]]
    assert sorted(match) == list(range(15))
    np.testing.assert_allclose(centers[0][match], centers[1], atol=1e-12)
    sides = {k: sorted([match[c], s] for c, s in v) for k, v in _regions(old).items()}
    # A triangle's or a quadrilateral's first node may differ between the two.
    assert {k: [c for c, _ in v] for k, v in sides.items()} == {
        k: [c for c, _ in sorted(v)] for k, v in _regions(new).items()
    }
    assert sorted(old.cell_data) == sorted(NAMES_2D)
    # The mean of a curved element's point values is near its mean, not equal to it.
    for key in NAMES_2D:
        a = np.concatenate(new.cell_data[key])[match]
        b = np.concatenate(old.cell_data[key])
        np.testing.assert_allclose(a, b, rtol=5e-3, atol=5e-3)
    with pytest.raises(mio.ReadError, match="PyFR 1 or 2 does not say"):
        read(DATA / "half_v2.pyfrm", DATA / "half_v2.pyfrs", True)


@reads
def test_cell_values_are_the_means_of_the_polynomials(read):
    mesh = read(DATA / "half.pyfrm", DATA / "half.pyfrs")
    assert sorted(mesh.cell_data) == sorted(NAMES_2D) and not mesh.point_data
    # Solution points of quadrilaterals are Gauss-Legendre: the mean is their quadrature.
    x, w = np.polynomial.legendre.leggauss(3)
    with h5py.File(DATA / "half.pyfrs", "r") as f:
        values = f["soln/p2-quad"][()]
        points = f["soln/p2-quad"].attrs["pts"]
    weights = [
        w[abs(x - p[0]).argmin()] * w[abs(x - p[1]).argmin()] / 4 for p in points
    ]
    k = [c.type for c in mesh.cells].index("VTK_LAGRANGE_QUADRILATERAL")
    for v, name in enumerate(NAMES_2D):
        np.testing.assert_allclose(
            mesh.cell_data[name][k], values[:, v] @ weights, rtol=1e-13
        )


def test_engines_agree():
    if len(READS) < 2:
        pytest.skip("no HDF5 in the core")
    for name in ("half", "mixed", "half_v2"):
        for args in ((), (DATA / f"{name}.pyfrs",)):
            a = _py_read(DATA / f"{name}.pyfrm", *args)
            b = _core_read(DATA / f"{name}.pyfrm", *args)
            np.testing.assert_array_equal(a.points, b.points)
            assert [(c.type, c.data.tolist()) for c in a.cells] == [
                (c.type, c.data.tolist()) for c in b.cells
            ]
            assert _regions(a) == _regions(b)
            assert sorted(a.cell_data) == sorted(b.cell_data)
            for key, blocks in a.cell_data.items():
                np.testing.assert_allclose(
                    np.concatenate(blocks),
                    np.concatenate(b.cell_data[key]),
                    rtol=1e-13,
                    atol=1e-14,
                )


# --- writing --------------------------------------------------------------------------


@pytest.mark.parametrize("name", ["half", "mixed"])
@writes
def test_written_files_are_pyfr_s_own(tmp_path, write, name):
    """What PyFR's importer made of the same mesh, dataset by dataset."""
    write(tmp_path / "x.pyfrm", _py_read(DATA / f"{name}.pyfrm"))
    got, want = _contents(tmp_path / "x.pyfrm"), _contents(DATA / f"{name}.pyfrm")
    assert sorted(got) == sorted(want)
    codec = [c["codec"].tolist() for c in (got, want)]
    assert sorted(codec[0]) == sorted(codec[1])
    for key, value in want.items():
        if key in ("codec", "mesh-uuid"):
            continue
        a, b = got[key], value
        if (
            getattr(b, "dtype", None) is not None
            and b.dtype.names
            and "faces" in b.dtype.names
        ):
            # The same neighbours, though the codec may list the names in another order.
            for f in ("nodes", "curved"):
                np.testing.assert_array_equal(a[f], b[f])
            np.testing.assert_array_equal(a["faces"]["off"], b["faces"]["off"])
            names = [np.array(c)[t["faces"]["cidx"]] for c, t in zip(codec, (a, b))]
            np.testing.assert_array_equal(*names)
        elif key.startswith("periodic/"):
            names = [np.array(c)[t["cidx"]] for c, t in zip(codec, (a, b))]
            np.testing.assert_array_equal(*names)
            np.testing.assert_array_equal(a["off"], b["off"])
        elif b.dtype.names:
            np.testing.assert_allclose(a["location"], b["location"], atol=1e-15)
            np.testing.assert_array_equal(a["valency"], b["valency"])
        elif b.dtype.kind == "f":
            np.testing.assert_allclose(a, b, atol=1e-14)
        else:
            np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("name", ["half", "mixed"])
@writes
def test_a_gmsh_mesh_becomes_what_pyfr_imports(tmp_path, write, name):
    """The mesh PyFR imported, read and written here: the same curved elements and
    boundaries as in PyFR's file."""
    write(tmp_path / "x.pyfrm", mio.read(DATA / f"{name}.msh"))
    got, want = _contents(tmp_path / "x.pyfrm"), _contents(DATA / f"{name}.pyfrm")
    eles = [k for k in want if k.startswith("eles/") and "@" not in k]
    assert eles == [k for k in got if k.startswith("eles/") and "@" not in k]

    def census(contents, k):
        codec = np.array(contents["codec"].tolist())
        names = codec[contents[k]["faces"]["cidx"]]
        corner = contents["nodes"]["location"][contents[k]["nodes"]].mean(axis=1)
        curved = contents[k]["curved"]
        rows = zip(np.round(corner, 9) + 0.0, curved, names)
        return sorted((*x.tolist(), bool(c), *sorted(n.tolist())) for x, c, n in rows)

    for k in eles:
        assert census(got, k) == census(want, k)
    assert [k for k in got if k.startswith("periodic")] == [
        k for k in want if k.startswith("periodic")
    ]


CUBE = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ],
    dtype=float,
)


@writes
def test_round_trip_of_side_regions(tmp_path, write):
    named = [[0, 0], [0, 3]], [[0, 1], [0, 2], [0, 4], [0, 5]]
    mesh = mio.Mesh(
        CUBE,
        [("hexahedron", np.arange(8).reshape(1, 8))],
        regions=[
            Region("inlet", "side", np.array(named[0])),
            Region("wall", "side", np.array(named[1])),
        ],
    )
    write(tmp_path / "x.pyfrm", mesh)
    for read in (p.values[0] for p in READS):
        back = read(tmp_path / "x.pyfrm")
        np.testing.assert_array_equal(back.points, CUBE)
        assert [(c.type, c.data.tolist()) for c in back.cells] == [
            ("hexahedron", [list(range(8))])
        ]
        assert _regions(back) == {"inlet": named[0], "wall": named[1]}


@writes
def test_unnamed_boundary_sides_are_named(tmp_path, write):
    mesh = mio.Mesh(
        CUBE,
        [("hexahedron", np.arange(8).reshape(1, 8))],
        regions=[Region("wall", "side", np.array([[0, 5]]))],
    )
    write(tmp_path / "x.pyfrm", mesh)
    back = _py_read(tmp_path / "x.pyfrm")
    assert _regions(back) == {
        "boundary": [[0, s] for s in range(5)],
        "wall": [[0, 5]],
    }


@writes
def test_boundary_cells_and_periodic_regions(tmp_path, write):
    """Lines with a region name a boundary, `periodic_x_l` and `_r` a pair."""
    points = np.array(
        [[x, y] for y in (0.0, 1.0) for x in (0.0, 1.0, 2.0)], dtype=float
    )
    mesh = mio.Mesh(
        points,
        [
            ("quad", np.array([[0, 1, 4, 3], [1, 2, 5, 4]])),
            ("line", np.array([[0, 1], [1, 2], [3, 4], [4, 5], [3, 0], [2, 5]])),
        ],
        regions=[
            Region("wall", "cell", np.array([2, 3, 4, 5])),
            Region("periodic_x_l", "cell", np.array([6])),
            Region("periodic_x_r", "cell", np.array([7])),
        ],
    )
    write(tmp_path / "x.pyfrm", mesh)
    with h5py.File(tmp_path / "x.pyfrm", "r") as f:
        codec = [c.decode() for c in f["codec"][()]]
        assert [c for c in codec if c.startswith("bc/")] == ["bc/wall"]
        rows = f["periodic/x"][()]
        faces = f["eles/quad"][()]["faces"]
    assert [[codec[c] for c in r] for r in rows["cidx"]] == [
        ["eles/quad/3", "eles/quad/1"]
    ]
    assert rows["off"].tolist() == [[0, 1]]
    assert (faces["off"][0, 3], faces["off"][1, 1]) == (1, 0)
    for read in (p.values[0] for p in READS):
        assert _regions(read(tmp_path / "x.pyfrm")) == {
            "periodic_x_l": [[0, 3]],
            "periodic_x_r": [[1, 1]],
            "wall": [[0, 0], [0, 2], [1, 0], [1, 2]],
        }


@pytest.mark.parametrize(
    "points, cells, match",
    [
        (CUBE, [("polygon3", [[0, 1, 2]])], "unsupported"),
        (np.zeros((6, 3)), [("vertex", [[0]])], "no cells"),
        (np.random.RandomState(0).rand(8, 3), [("quad8", [list(range(8))])], "unsup"),
        (CUBE, [("quad", [[4, 5, 6, 7]])], "z = 0"),
        (
            np.vstack([CUBE, [[2, 0, 0], [0.5, 0, 0], [1, 0.5, 0]]]),
            [
                ("triangle", [[0, 1, 2]]),
                ("triangle6", [[0, 1, 2, 9, 10, 3]]),
            ],
            "orders",
        ),
        (
            np.vstack([CUBE[:4], [[0.5, 0.5, 0]]]),
            [("triangle", [[0, 1, 2], [0, 1, 3], [0, 1, 4]])],
            "more than two",
        ),
    ],
)
@writes
def test_what_pyfr_cannot_hold_is_refused(tmp_path, write, points, cells, match):
    mesh = mio.Mesh(points, [(t, np.array(c)) for t, c in cells])
    with pytest.raises(mio.WriteError, match=match):
        write(tmp_path / "x.pyfrm", mesh)


# --- parts and damage -----------------------------------------------------------------


@reads
def test_a_solution_of_a_region(tmp_path, read):
    """PyFR's writer plugin can keep only some elements, listed in `-idxs`."""
    path = tmp_path / "part.pyfrs"
    shutil.copy(DATA / "half.pyfrs", path)
    whole = read(DATA / "half.pyfrm", path)
    keep = np.array([7, 2, 11])
    with h5py.File(path, "r+") as f:
        g = f["soln"]
        values, pts = g["p2-quad"][()], g["p2-quad"].attrs["pts"]
        for k in ("p2-tri", "p2-tri-parts", "p2-quad", "p2-quad-parts"):
            del g[k]
        g["p2-quad"] = values[keep]
        g["p2-quad"].attrs["pts"] = pts
        g["p2-quad-idxs"] = keep
    part = read(DATA / "half.pyfrm", path)
    for name in NAMES_2D:
        for block, a, b in zip(
            whole.cells, whole.cell_data[name], part.cell_data[name]
        ):
            want = np.full(len(a), np.nan)
            if "QUAD" in block.type:
                want[keep] = a[keep]
            np.testing.assert_array_equal(b, want)


@reads
def test_the_solution_of_another_mesh_is_refused(read):
    with pytest.raises(mio.ReadError, match="another mesh"):
        read(DATA / "half.pyfrm", DATA / "mixed.pyfrs")


def _set(path, change):
    with h5py.File(path, "r+") as f:
        change(f)


def _replace(f, name, member, value):
    rows = f[name][()]
    rows[member[0]] = value if len(member) == 1 else rows[member[0]]
    if len(member) > 1:
        rows[member[0]][member[1]] = value
    f[name][...] = rows


@pytest.mark.parametrize(
    "change",
    [
        lambda f: f.__delitem__("codec"),
        lambda f: f.__delitem__("eles/tri"),
        lambda f: _replace(f, "eles/tri", ("nodes",), 10**6),
        lambda f: _replace(f, "eles/tri", ("nodes",), -1),
        lambda f: _replace(f, "eles/tri", ("faces", "cidx"), 99),
        lambda f: _replace(f, "eles/tri", ("faces", "cidx"), -7),
    ],
)
@reads
def test_damaged_meshes_are_refused_or_read_in_part(tmp_path, read, change):
    path = tmp_path / "x.pyfrm"
    shutil.copy(DATA / "half.pyfrm", path)
    _set(path, change)
    try:
        mesh = read(path)
    except mio.ReadError:
        return
    # Without its triangles the mesh still has its quadrilaterals.
    assert [c.type for c in mesh.cells] == ["VTK_LAGRANGE_QUADRILATERAL"]


@reads
def test_not_a_pyfr_file(tmp_path, read):
    with h5py.File(tmp_path / "x.pyfrm", "w") as f:
        f["other"] = 1
    with pytest.raises(mio.ReadError, match="neither"):
        read(tmp_path / "x.pyfrm")
    (tmp_path / "y.pyfrm").write_bytes(b"not HDF5")
    with pytest.raises(mio.ReadError):
        read(tmp_path / "y.pyfrm")
    with pytest.raises(mio.ReadError):
        read(DATA / "half.pyfrm", tmp_path / "y.pyfrm")
