"""Exodus files as other tools lay them out, on both engines.

The committed files come from VTK's test data (``meshes/exodus_vtk/README.md``),
the values asserted from ``ncdump``; the rest is built here through netCDF4.
"""

import gzip
import pathlib
import shutil

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus._exceptions import ReadError
from meshioplusplus.exodus import _exodus as py_exodus

netCDF4 = pytest.importorskip("netCDF4")

FILES = pathlib.Path(__file__).resolve().parent / "meshes" / "exodus_vtk"

_ENGINES = [pytest.param(py_exodus.read, id="python")]
if getattr(_core, "__has_netcdf__", False):
    _ENGINES.append(pytest.param(lambda p: _core.exodus_read(str(p)), id="cpp"))
engines = pytest.mark.parametrize("read", _ENGINES)

_CUBE = np.array(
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
    float,
)


def _names(nc, name, dim, values):
    nc.createDimension(dim, len(values))
    var = nc.createVariable(name, "S1", (dim, "len_string"))
    for k, value in enumerate(values):
        var[k] = np.array(list(value.ljust(33, "\0")), "S1")


def _start(path, points, times=(0.0,)):
    nc = netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET")
    nc.createDimension("len_string", 33)
    nc.createDimension("time_step", None)
    nc.createDimension("num_nodes", len(points))
    for k, axis in enumerate("xyz"):
        nc.createVariable("coord" + axis, "f8", ("num_nodes",))[:] = points[:, k]
    nc.createVariable("time_whole", "f8", ("time_step",))[:] = np.asarray(times)
    return nc


def _block(nc, k, elem_type, rows):
    rows = np.asarray(rows)
    nc.createDimension(f"num_el_in_blk{k}", rows.shape[0])
    nc.createDimension(f"num_nod_per_el{k}", rows.shape[1])
    var = nc.createVariable(
        f"connect{k}", "i4", (f"num_el_in_blk{k}", f"num_nod_per_el{k}")
    )
    var.elem_type = elem_type
    var[:] = rows


def _regions(mesh):
    return {
        (r.name, r.kind): (r.tag, np.asarray(r.entries).tolist()) for r in mesh.regions
    }


@engines
def test_a_variable_absent_from_a_block_is_nan_there(read, tmp_path):
    # A zero of `elem_var_tab`: there is no vals_elem_var1eb2, and the variables
    # of the other blocks stay with their own cells.
    path = tmp_path / "t.e"
    with _start(path, _CUBE) as nc:
        _block(nc, 1, "TETRA", [[1, 2, 3, 5], [2, 3, 4, 5]])
        _block(nc, 2, "HEX8", [[1, 2, 3, 4, 5, 6, 7, 8]])
        _block(nc, 3, "TETRA", [[1, 2, 4, 5]])
        _names(nc, "name_elem_var", "num_elem_var", ["p", "q", "n"])
        for name, dim, dtype, values in (
            ("vals_elem_var1eb3", "num_el_in_blk3", "f4", [3.0]),
            ("vals_elem_var1eb1", "num_el_in_blk1", "f4", [1.0, 2.0]),
            ("vals_elem_var2eb2", "num_el_in_blk2", "f8", [7.0]),
            ("vals_elem_var3eb1", "num_el_in_blk1", "i4", [4, 5]),
        ):
            nc.createVariable(name, dtype, ("time_step", dim))[0] = values
    mesh = read(path)
    nan = np.nan
    for name, expected in (
        ("p", [[1.0, 2.0], [nan], [3.0]]),
        ("q", [[nan, nan], [7.0], [nan]]),
        ("n", [[4, 5], [nan], [nan]]),
    ):
        for got, want in zip(mesh.cell_data[name], expected):
            np.testing.assert_array_equal(got, want)
    assert mesh.cell_data["p"][1].dtype == np.float32
    assert {a.dtype for a in mesh.cell_data["n"]} == {np.dtype(float)}


@engines
def test_values_that_do_not_fit_their_block_are_refused(read, tmp_path):
    path = tmp_path / "t.e"
    with _start(path, _CUBE) as nc:
        _block(nc, 1, "TETRA", [[1, 2, 3, 5], [2, 3, 4, 5]])
        _names(nc, "name_elem_var", "num_elem_var", ["p"])
        nc.createDimension("three", 3)
        var = nc.createVariable("vals_elem_var1eb1", "f8", ("time_step", "three"))
        var[0] = [1, 2, 3]
    with pytest.raises(ReadError, match="do not fit block 1"):
        read(path)


@engines
def test_a_nodal_variable_without_values_is_refused(read, tmp_path):
    path = tmp_path / "t.e"
    with _start(path, _CUBE) as nc:
        _block(nc, 1, "TETRA", [[1, 2, 3, 5]])
        _names(nc, "name_nod_var", "num_nod_var", ["p", "q"])
        nc.createVariable("vals_nod_var1", "f8", ("time_step", "num_nodes"))[0] = 1.0
    with pytest.raises(ReadError, match="nodal variable 'q'"):
        read(path)


@engines
def test_block_names_follow_the_file_block_number(read, tmp_path):
    # Block 1 has no elements (no connect1), and connect3 comes before connect2.
    path = tmp_path / "t.e"
    with _start(path, _CUBE) as nc:
        _names(nc, "eb_names", "num_el_blk", ["empty", "steel", "copper"])
        nc.createVariable("eb_prop1", "i4", ("num_el_blk",))[:] = [10, 20, 30]
        _block(nc, 3, "TETRA", [[1, 2, 4, 5]])
        _block(nc, 2, "TETRA", [[1, 2, 3, 5], [2, 3, 4, 5]])
    mesh = read(path)
    assert [len(c.data) for c in mesh.cells] == [2, 1]
    regions = _regions(mesh)
    assert regions[("steel", "cell")] == (20, [0, 1])
    assert regions[("copper", "cell")] == (30, [2])


@engines
def test_polyhedra_split_by_node_count_keep_their_values(read, tmp_path):
    # A cube, a tetrahedron and a second cube in one NFACED block: the mesh has
    # the cubes in one block and the tetrahedron in the next.
    points = np.vstack([_CUBE, _CUBE + [3, 0, 0], _CUBE[[0, 1, 3, 4]] + [6, 0, 0]])
    cube = [[1, 4, 3, 2], [5, 6, 7, 8], [1, 2, 6, 5], [2, 3, 7, 6], [3, 4, 8, 7]]
    cube.append([4, 1, 5, 8])
    tetra = [[17, 19, 18], [17, 18, 20], [18, 19, 20], [19, 17, 20]]
    path = tmp_path / "t.e"
    with _start(path, points) as nc:
        faces = cube + [[n + 8 for n in f] for f in cube] + tetra
        nc.createDimension("num_fa_in_blk1", len(faces))
        nc.createDimension("num_nod_per_fa1", sum(map(len, faces)))
        nc.createVariable("fbconn1", "i4", ("num_nod_per_fa1",))[:] = sum(faces, [])
        nc.createVariable("fbepecnt1", "i4", ("num_fa_in_blk1",))[:] = [
            len(f) for f in faces
        ]
        nc.createDimension("num_el_in_blk1", 3)
        nc.createDimension("num_fac_per_el1", 16)
        var = nc.createVariable("facconn1", "i4", ("num_fac_per_el1",))
        var.elem_type = "NFACED"
        var[:] = [*range(1, 7), *range(13, 17), *range(7, 13)]
        nc.createVariable("ebepecnt1", "i4", ("num_el_in_blk1",))[:] = [6, 4, 6]
        nc.createDimension("num_elem", 4)
        nc.createVariable("elem_num_map", "i4", ("num_elem",))[:] = [70, 50, 60, 40]
        _block(nc, 2, "TETRA", [[17, 18, 19, 20]])
        _names(nc, "eb_names", "num_el_blk", ["poly", "plain"])
        _names(nc, "name_elem_var", "num_elem_var", ["p"])
        nc.createVariable("vals_elem_var1eb1", "f8", ("time_step", "num_el_in_blk1"))[
            0
        ] = [1, 2, 3]
        nc.createVariable("vals_elem_var1eb2", "f8", ("time_step", "num_el_in_blk2"))[
            0
        ] = [4]
        nc.createDimension("num_att_in_blk1", 1)
        nc.createVariable("attrib1", "f8", ("num_el_in_blk1", "num_att_in_blk1"))[:] = [
            [10],
            [20],
            [30],
        ]
        nc.createDimension("num_side_ss1", 1)
        nc.createVariable("elem_ss1", "i4", ("num_side_ss1",))[:] = [4]
        nc.createVariable("side_ss1", "i4", ("num_side_ss1",))[:] = [1]
    mesh = read(path)
    assert [c.type for c in mesh.cells] == ["polyhedron8", "polyhedron4", "tetra"]
    x_min = [
        points[np.unique(np.concatenate(cell))][:, 0].min()
        for block in mesh.cells[:2]
        for cell in block.data
    ]
    assert x_min == [0, 3, 6]
    assert [a.tolist() for a in mesh.cell_data["p"]] == [[1, 3], [2], [4]]
    attribute = mesh.cell_data["exodus:attr:attribute1"]
    assert [a.tolist() for a in attribute[:2]] == [[10, 30], [20]]
    ids = [np.asarray(a).tolist() for a in mesh.cell_data["global:cell_id"]]
    assert ids == [[70, 60], [50], [40]]
    regions = _regions(mesh)
    assert regions[("poly", "cell")][1] == [0, 1, 2]
    assert regions[("plain", "cell")][1] == [3]
    assert [e[0] for e in regions[("Sideset 1", "side")][1]] == [3]


@engines
@pytest.mark.parametrize(
    "elem_type, nodes, expected",
    [
        ("HEX", 8, "hexahedron"),
        ("HEX", 20, "hexahedron20"),
        ("HEX", 27, "hexahedron27"),
        ("tetra", 10, "tetra10"),
        ("TET4", 4, "tetra"),
        ("TETRA4", 4, "tetra"),
        ("SHELL", 3, "triangle"),
        ("SHELL", 4, "quad"),
        ("TRI", 6, "triangle6"),
        ("TRUSS", 2, "line"),
        ("BEAM", 3, "line3"),
        ("PYRA", 5, "pyramid"),
        ("WEDGE", 18, "wedge18"),
    ],
)
def test_the_node_count_decides_within_a_family(
    read, elem_type, nodes, expected, tmp_path
):
    path = tmp_path / "t.e"
    with _start(path, np.random.default_rng(0).random((nodes, 3))) as nc:
        _block(nc, 1, elem_type, [range(1, nodes + 1)])
    assert [c.type for c in read(path).cells] == [expected]


@engines
def test_an_unknown_node_count_is_refused(read, tmp_path):
    path = tmp_path / "t.e"
    with _start(path, np.zeros((15, 3))) as nc:
        _block(nc, 1, "TETRA15", [range(1, 16)])
    with pytest.raises(ReadError, match="unknown element type TETRA15"):
        read(path)


@engines
def test_nodal_values_of_the_first_layout(read, tmp_path):
    # Before large-model files, one vals_nod_var(time_step, num_nod_var, num_nodes).
    path = tmp_path / "t.e"
    with _start(path, _CUBE, times=(0.0, 1.0)) as nc:
        _block(nc, 1, "HEX8", [range(1, 9)])
        _names(nc, "name_nod_var", "num_nod_var", ["p", "q"])
        var = nc.createVariable(
            "vals_nod_var", "f8", ("time_step", "num_nod_var", "num_nodes")
        )
        var[:] = np.arange(32.0).reshape(2, 2, 8)
    mesh = read(path)
    np.testing.assert_array_equal(mesh.point_data["p"], np.arange(8.0))
    np.testing.assert_array_equal(mesh.point_data["q"], np.arange(8.0, 16.0))


@engines
def test_face_tables_with_a_row_per_face(read):
    # fbconn{k}(faces, nodes per face), without fbepecnt{k}. It overran the
    # core's buffer; VTK 9.6 aborts on it.
    mesh = read(FILES / "face_table.exo")
    assert [c.type for c in mesh.cells] == ["polyhedron6"]
    faces = [np.asarray(f).tolist() for f in mesh.cells[0].data[0]]
    assert faces == [[0, 4, 1], [0, 1, 2, 3], [1, 4, 5, 2], [0, 3, 5, 4], [2, 5, 3]]


@engines
def test_polyhedra_of_two_blocks_sharing_a_face(read):
    mesh = read(FILES / "shared_face_polyhedra.exo")
    assert sum(len(c.data) for c in mesh.cells) == 2
    regions = _regions(mesh)
    assert regions[("MATERIAL_ID_10000", "cell")] == (10000, [0])
    assert regions[("MATERIAL_ID_20000", "cell")] == (20000, [1])


@engines
def test_edge_and_face_connectivity_beside_the_nodes(read):
    # facconn1(elements, faces) beside connect1: the hexahedra's faces, not
    # polyhedra. The variable is on block 1 alone.
    mesh = read(FILES / "edgeFaceElem.exii")
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("hexahedron", 2),
        ("tetra", 1),
    ]
    values = mesh.cell_data["EPSTRN"]
    assert np.isfinite(values[0]).all() and np.isnan(values[1]).all()


@engines
def test_wedge18_lists_its_verticals_before_the_top_ring(read):
    mesh = read(FILES / "wedge18.e")
    (block,) = mesh.cells
    assert block.type == "wedge18"
    p = mesh.points[block.data[0]]
    pairs = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
    np.testing.assert_allclose(p[6:15], [(p[a] + p[b]) / 2 for a, b in pairs])
    quads = [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)]
    np.testing.assert_allclose(p[15:18], [p[list(q)].mean(0) for q in quads])


@engines
def test_assemblies_written_by_ioss(read, tmp_path):
    # The assemblies of SEACAS's own example, checked against ncdump: six of
    # element blocks and two of assemblies, one of them two levels deep.
    path = tmp_path / "a.g"
    with gzip.open(FILES / "Assembly-Example.g.gz") as src, open(path, "wb") as dst:
        shutil.copyfileobj(src, dst)
    mesh = read(path)
    blocks = {
        "Odd": (1, 3, 5, 7),
        "Even": (2, 4, 6, 8),
        "Prime": (2, 3, 5, 7),
        "Low": (1, 2, 3, 4),
        "High": (5, 6, 7, 8),
        "Mid": (3, 4, 5, 6),
    }
    got = {
        a["name"]: (a["id"], a["type"], a["members"]) for a in mesh.exodus_assemblies
    }
    ids = {"Odd": 100, "Even": 200, "Prime": 300, "Low": 500, "High": 600, "Mid": 700}
    for name, members in blocks.items():
        assert got.pop(name) == (ids[name], 1, [f"block_{b}" for b in members])
    assert got == {
        "Top": (400, 16, ["Odd", "Even", "Prime"]),
        "Conglomerate": (800, 16, ["Top", "High", "Mid"]),
    }
    regions = _regions(mesh)
    cells = regions[("Conglomerate/Top/Prime", "cell")][1]
    assert cells == [8 * (b - 1) + k for b in blocks["Prime"] for k in range(8)]
    assert len(regions[("Conglomerate", "cell")][1]) == 64


def test_a_g_file_is_plot3d_or_exodus_by_its_content(tmp_path):
    path = tmp_path / "m.g"
    with _start(path, _CUBE) as nc:
        _block(nc, 1, "HEX8", [range(1, 9)])
    assert [c.type for c in meshioplusplus.read(path).cells] == ["hexahedron"]
    if getattr(_core, "__has_netcdf__", False):
        assert meshioplusplus.read_metadata(path)["format"] == "exodus"
    assert meshioplusplus.detect(path)[0][0] == "exodus"
    # A write never lets the file it replaces choose: `.g` is PLOT3D's.
    grid = meshioplusplus.Mesh(
        _CUBE[[0, 1, 3, 2, 4, 5, 7, 6]],
        [("hexahedron", [[0, 1, 3, 2, 4, 5, 7, 6]])],
        field_data={"plot3d:dims": np.array([[2, 2, 2]])},
    )
    meshioplusplus.write(path, grid)
    assert path.read_bytes()[:3] != b"CDF"
    back = meshioplusplus.read(path)
    assert np.asarray(back.field_data["plot3d:dims"]).tolist() == [[2, 2, 2]]
