import functools
import io
import pathlib
import re

import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.tri_mesh,
        helpers.tri_mesh_2d,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        helpers.tri_quad_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
    ],
)
def test(mesh, tmp_path):
    helpers.write_read(
        tmp_path,
        meshioplusplus.nastran.write,
        meshioplusplus.nastran.read,
        mesh,
        1.0e-13,
    )


@pytest.mark.parametrize("filename", ["cylinder.fem", "cylinder_cells_first.fem"])
def test_reference_file(filename):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "nastran" / filename

    mesh = meshioplusplus.read(filename)

    # points
    assert np.isclose(mesh.points.sum(), 16.5316866)

    # cells
    ref_num_cells = {
        "line": 241,
        "triangle": 171,
        "quad": 721,
        "pyramid": 1180,
        "tetra": 5309,
    }
    assert {
        cell_block.type: cell_block.data.sum() for cell_block in mesh.cells
    } == ref_num_cells


def test_long_format():
    filename = io.StringIO(
        "BEGIN BULK\n"
        "GRID*    43                             1.50000000000000 0.0\n"
        "*        0.\n"
        "ENDDATA\n"
    )

    mesh = meshioplusplus.read(filename, "nastran")

    # points
    assert len(mesh.points) == 1
    assert np.isclose(mesh.points.sum(), 1.5)


# --- OptiStruct / HyperMesh decks, both engines -------------------------------
#
# ``optistruct_mixed.fem`` is written by ``tools/gen_optistruct_fixture.py`` (not
# by meshio++); the cylinder decks were exported by HyperMesh 2017.3 and
# ``composite_plate_2022.fem`` comes from pyNastran (BSD-3-Clause).

from meshioplusplus import _core  # noqa: E402
from meshioplusplus.nastran import _nastran as py_nastran  # noqa: E402

MESHES = pathlib.Path(__file__).resolve().parent / "meshes" / "nastran"
DECKS = [
    "cylinder.fem",
    "cylinder_cells_first.fem",
    "optistruct_mixed.fem",
    "composite_plate_2022.fem",
]


@pytest.fixture(params=["core", "python"])
def read(request):
    return _core.nastran_read if request.param == "core" else py_nastran.read


def _regions(mesh):
    return {(r.kind, r.name, r.dim, r.tag): r.entries.tolist() for r in mesh.regions}


def test_hypermesh_component_is_a_region(read):
    # The done-when of roadmap §1.1: a HyperMesh-exported deck reads with its
    # component as a named region ($HMNAME COMP comes after the elements).
    mesh = read(str(MESHES / "cylinder.fem"))
    num_cells = sum(len(c) for c in mesh.cells)
    assert _regions(mesh) == {("cell", "misc1", -1, 1): list(range(num_cells))}


def test_optistruct_mixed(read, capfd):
    mesh = read(str(MESHES / "optistruct_mixed.fem"))
    assert [c.type for c in mesh.cells] == [
        "hexahedron20",
        "tetra10",
        "quad",
        "triangle",
        "line",
    ]
    assert _regions(mesh) == {
        ("cell", "solids", 3, 10): [0, 1],  # $HMMOVE with THRU
        ("cell", "shells", 2, 20): [2, 3],  # $HMMOVE with single ids
        ("cell", "beams", 1, 30): [4],  # through its property id only
        ("cell", "empty", -1, 40): [],  # named, no members
        ("point", "base_nodes", -1, 1): [0, 1],  # SET GRID with THRU, $HMSET
        ("cell", "set_2", -1, 2): [0, 2, 4],  # free-field SET ELEM, no name
    }
    assert mesh.cell_data["nastran:ref"][0].tolist() == [1]
    assert mesh.cell_data["nastran:ref"][4].tolist() == [7]
    err = " ".join(capfd.readouterr().err.split())
    assert "CONM2 (1), CONTACT (1), DESVAR (1), DRESP1 (2), TIE (1)" in err
    assert "PSOLID" not in err and "MAT1" not in err
    # quadratic node order: every mid-edge node on its edge's midpoint
    p = mesh.points
    hexa = mesh.cells[0].data[0]
    for k, (a, b) in enumerate(
        [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4)]
        + [(0, 4), (1, 5), (2, 6), (3, 7)]
    ):
        assert np.allclose(p[hexa[8 + k]], (p[hexa[a]] + p[hexa[b]]) / 2)
    tet = mesh.cells[1].data[0]
    for k, (a, b) in enumerate([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]):
        assert np.allclose(p[tet[4 + k]], (p[tet[a]] + p[tet[b]]) / 2)


def test_optistruct_sets_and_property_components(read):
    mesh = read(str(MESHES / "composite_plate_2022.fem"))
    regions = _regions(mesh)
    assert regions[("cell", "Plate", 2, 1)] == list(range(100))
    assert len(regions[("cell", "ALL", 2, 3)]) == 100
    assert len(regions[("point", "hinge_edges", -1, 2)]) == 40
    assert len(regions[("point", "center_point_load", -1, 1)]) == 1


@pytest.mark.parametrize("deck", DECKS)
def test_engines_agree(deck):
    a = _core.nastran_read(str(MESHES / deck))
    b = py_nastran.read(str(MESHES / deck))
    assert np.array_equal(a.points, b.points)
    assert [(c.type, c.data.tolist()) for c in a.cells] == [
        (c.type, c.data.tolist()) for c in b.cells
    ]
    assert _regions(a) == _regions(b)
    for name in set(a.cell_data) | set(b.cell_data):
        assert [x.tolist() for x in a.cell_data[name]] == [
            x.tolist() for x in b.cell_data[name]
        ]
    assert {k: v.tolist() for k, v in a.point_data.items()} == {
        k: v.tolist() for k, v in b.point_data.items()
    }


def test_errors(read, tmp_path):
    path = tmp_path / "bad.bdf"
    path.write_text("SOL 101\nCEND\n")
    with pytest.raises(meshioplusplus.ReadError, match="BEGIN BULK"):
        read(str(path))
    path.write_text("BEGIN BULK\nCTETRA  1       1       1       2       3\nENDDATA\n")
    with pytest.raises(meshioplusplus.ReadError, match="3 nodes"):
        read(str(path))
    path.write_text("BEGIN BULK\nCTRIA3  1       1       1       2       3\nENDDATA\n")
    with pytest.raises(meshioplusplus.ReadError, match="grid 1"):
        read(str(path))


@pytest.mark.parametrize(
    "write", [_core.nastran_write, py_nastran.write], ids=["core", "python"]
)
def test_regions_round_trip_as_components(write, tmp_path, capfd):
    tet10 = helpers.tet10_mesh.cells[0].data
    mesh = meshioplusplus.Mesh(
        helpers.tet10_mesh.points, [("tetra10", np.vstack([tet10, tet10]))]
    )
    mesh.cell_data["nastran:ref"] = [np.array([3, 0], dtype=np.int64)]
    Region = meshioplusplus.Region
    mesh.regions = [
        Region("both", "cell", np.array([0, 1]), 3, 6),  # overlaps: dropped
        Region("first", "cell", np.array([0]), 3, 5),
        Region("nodes", "point", np.array([1]), -1, 2),  # points: dropped
    ]
    path = tmp_path / "out.bdf"
    write(str(path), mesh)
    text = path.read_text()
    assert "CTETRA_" not in text and "CTETRA  " in text
    # regions are taken in (kind, name, dim, tag) order: "both" wins
    assert '$HMNAME COMP                   6"both"' in text
    err = " ".join(capfd.readouterr().err.split())
    assert "'first' overlaps" in err and "'nodes' dropped" in err
    back = meshioplusplus.nastran.read(str(path))
    assert _regions(back) == {("cell", "both", 3, 6): [0, 1]}
    assert back.cell_data["nastran:ref"][0].tolist() == [3, 0]
    mesh.regions = [Region("bad", "cell", np.array([2]))]
    with pytest.raises(meshioplusplus.WriteError, match="names cell 2 of 2"):
        write(str(path), mesh)


def test_hypermesh_blocks_are_identical(tmp_path):
    mesh = meshioplusplus.Mesh(helpers.tri_mesh.points, helpers.tri_mesh.cells)
    mesh.regions = [meshioplusplus.Region('a "q"', "cell", np.array([0, 1]))]
    _core.nastran_write(str(tmp_path / "c.bdf"), mesh)
    py_nastran.write(str(tmp_path / "p.bdf"), mesh)

    def block(p):
        lines = p.read_text().splitlines()
        return lines[lines.index("$") :]

    assert block(tmp_path / "c.bdf") == block(tmp_path / "p.bdf")
    assert block(tmp_path / "c.bdf")[-2] == "$HMNAME COMP                   1\"a 'q'\""


def test_ids_agree_between_engines(tmp_path):
    from meshioplusplus import _core
    from meshioplusplus.nastran import _nastran

    path = tmp_path / "ids.bdf"
    path.write_text(
        "BEGIN BULK\n"
        "GRID,10,,0.,0.,0.\nGRID,20,,1.,0.,0.\nGRID,30,,1.,1.,0.\nGRID,40,,0.,1.,0.\n"
        "CTRIA3,7,1,10,20,30\nCTRIA3,9,1,10,30,40\nCQUAD4,12,1,10,20,30,40\n"
        "ENDDATA\n"
    )
    native = _core.nastran_read(str(path))
    twin = _nastran.read(str(path))
    assert native.points_id.tolist() == twin.points_id.tolist() == [10, 20, 30, 40]
    assert [a.tolist() for a in native.cells_id] == [a.tolist() for a in twin.cells_id]


@pytest.mark.parametrize("point_format", ["free", "fixed-large", "fixed-small"])
@pytest.mark.parametrize("writer", ["public", "python"])
def test_point_formats_extreme_coordinates(tmp_path, point_format, writer):
    # Roadmap 1.3: negative full-mantissa values, tiny and huge coordinates must
    # fit each field width without raising AssertionError.
    pts = np.array(
        [
            [-0.123456789012345, 3.1415926535897932, 0.0],
            [-1.23456789012345e-100, 1.23456789012345e100, -1.0e-10],
            [1.0e308, -1.0e-308, 123456789.0],
        ],
        dtype=np.float64,
    )
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))])
    path = tmp_path / f"extreme_{point_format}_{writer}.bdf"
    write_fn = meshioplusplus.nastran.write if writer == "public" else py_nastran.write
    write_fn(str(path), mesh, point_format=point_format)
    back = py_nastran.read(str(path))
    rtol = 0.5 if point_format == "fixed-small" else 1e-8
    assert back.points.shape == pts.shape
    np.testing.assert_allclose(back.points, pts, rtol=rtol, atol=0.0)


def test_a_deck_without_begin_bulk(read, tmp_path):
    """An include or punch file, and what Gmsh writes."""
    path = tmp_path / "gmsh.bdf"
    path.write_text(
        "$ Created by Gmsh\n"
        "GRID,1,0,0.00E+00,0.00E+00,3.000000\n"
        "GRID,2,0,1.00E+00,0.00E+00,0.00E+00\n"
        "GRID,3,0,0.00E+00,2.00E+00,0.00E+00\n"
        "CTRIA3,1,4,1,2,3\n"
        "ENDDATA\n"
    )
    mesh = read(str(path))
    assert mesh.points.tolist() == [[0, 0, 3], [1, 0, 0], [0, 2, 0]]
    assert mesh.cells[0].data.tolist() == [[0, 1, 2]]
    assert mesh.cell_data["nastran:ref"][0].tolist() == [4]


_WRITERS = {
    "core": _core.nastran_write,
    **{
        f"{p}-{c}": functools.partial(py_nastran.write, point_format=p, cell_format=c)
        for p in ("fixed-small", "fixed-large", "free")
        for c in ("fixed-small", "fixed-large", "free")
    },
}


@pytest.mark.parametrize("name", list(_WRITERS))
def test_bars_carry_an_orientation(name, tmp_path):
    points = np.array([[0, 0, 0], [2, 1, 0], [2, 1, -3.0]])
    mesh = meshioplusplus.Mesh(points, [("line", [[0, 1], [1, 2], [2, 0]])])
    path = tmp_path / "bars.bdf"
    _WRITERS[name](str(path), mesh)
    _, lines = path.read_text().split("BEGIN BULK")
    axes = [
        [float(x) for x in re.split(r"[,\s]+", line.replace("*", " ").strip())[-3:]]
        for line in re.sub(r"\*1\S*\s*\n\*1\S*", "", lines).splitlines()
        if line.startswith("CBAR")
    ]
    assert axes == [[0, 0, 1], [0, 1, 0], [0, 1, 0]]
    for read in (_core.nastran_read, py_nastran.read):
        back = read(str(path))
        assert back.cells[0].data.tolist() == [[0, 1], [1, 2], [2, 0]]


@pytest.mark.parametrize("name", list(_WRITERS))
@pytest.mark.parametrize(
    "mesh, card",
    [
        (helpers.line_mesh, "CBAR"),
        (helpers.tri_mesh, "CTRIA3"),
        (helpers.triangle6_mesh, "CTRIA6"),
        (helpers.quad_mesh, "CQUAD4"),
        (helpers.quad8_mesh, "CQUAD8"),
        (helpers.tet_mesh, "CTETRA"),
        (helpers.tet10_mesh, "CTETRA"),
        (helpers.pyramid_mesh, "CPYRAM"),
        (helpers.wedge_mesh, "CPENTA"),
        (helpers.hex_mesh, "CHEXA"),
        (helpers.hex20_mesh, "CHEXA"),
    ],
    ids=lambda x: x if isinstance(x, str) else None,
)
def test_pynastran_reads_the_deck(name, mesh, card, tmp_path):
    bdf = pytest.importorskip("pyNastran.bdf.bdf", exc_type=ImportError)
    path = tmp_path / "out.bdf"
    _WRITERS[name](str(path), mesh)
    # A punch file: pyNastran wants an executive section before BEGIN BULK
    text = path.read_text().replace("BEGIN BULK\n", "").replace("ENDDATA\n", "")
    path.write_text(text)
    model = bdf.BDF(debug=False, log=None)
    model.read_bdf(str(path), punch=True, xref=False)
    assert {e.type for e in model.elements.values()} == {card}
    got = np.array([model.nodes[k + 1].xyz for k in range(len(mesh.points))])
    points = np.zeros((len(mesh.points), 3))
    points[:, : mesh.points.shape[1]] = mesh.points
    assert np.allclose(got, points, atol=1e-5)
    corners = {"CBAR": 2, "CTRIA3": 3, "CTRIA6": 3, "CQUAD4": 4, "CQUAD8": 4}
    corners |= {"CTETRA": 4, "CPYRAM": 5, "CPENTA": 6, "CHEXA": 8}
    assert [
        [n - 1 for n in model.elements[k].node_ids[: corners[card]]]
        for k in sorted(model.elements)
    ] == [row[: corners[card]].tolist() for c in mesh.cells for row in c.data]
