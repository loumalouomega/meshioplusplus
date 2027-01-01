import pathlib
import shutil
import subprocess

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._skin import _CELL_FACES

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.tri_mesh,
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
        tmp_path, meshioplusplus.abaqus.write, meshioplusplus.abaqus.read, mesh, 1.0e-15
    )


@pytest.mark.parametrize(
    "filename, ref_sum, ref_num_cells, ref_num_cell_sets",
    [
        # A part-based deck (roadmap 8.5) adds its instance's cell region
        # (`Assembly/Part-1-1`) to its sets, now `/` paths under it.
        ("UUea.inp", 4950.0, 50, 11),
        ("nle1xf3c.inp", 32.215275528, 12, 3),
        ("element_elset.inp", 6.0, 2, 3),
        # The `*ELSET` lives in the `*INCLUDE`d file. It used to be dropped —
        # `_abaqus.py`'s `merge()` carried points and cells across but left
        # cell sets behind under a TODO. Both readers now carry it. The file
        # is a lone `*PART`, placed under its own name, so the count is the
        # part's region plus `ParametricModel/elBm_set`.
        ("wInclude_main.inp", 1.5, 2, 2),
    ],
)
def test_reference_file(filename, ref_sum, ref_num_cells, ref_num_cell_sets):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "abaqus" / filename

    mesh = meshioplusplus.read(filename)

    assert np.isclose(np.sum(mesh.points), ref_sum)
    assert sum(len(cells.data) for cells in mesh.cells) == ref_num_cells
    assert len(mesh.cell_sets) == ref_num_cell_sets


def test_elset(tmp_path):
    points = np.array(
        [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.5, 0.0], [0.0, 0.5, 0.0]]
    )
    cells = [
        ("triangle", np.array([[0, 1, 2]])),
        ("triangle", np.array([[0, 1, 3]])),
    ]
    cell_sets = {
        "right": [np.array([0]), np.array([])],
        "left": [np.array([]), np.array([1])],
    }
    mesh_ref = meshioplusplus.Mesh(points, cells, cell_sets=cell_sets)

    filepath = tmp_path / "test.inp"
    meshioplusplus.abaqus.write(filepath, mesh_ref)
    mesh = meshioplusplus.abaqus.read(filepath)

    assert np.allclose(mesh_ref.points, mesh.points)

    assert len(mesh_ref.cells) == len(mesh.cells)
    for ic, cell in enumerate(mesh_ref.cells):
        assert cell.type == mesh.cells[ic].type
        assert np.allclose(cell.data, mesh.cells[ic].data)

    assert sorted(mesh_ref.cell_sets.keys()) == sorted(mesh.cell_sets.keys())
    for k, v in mesh_ref.cell_sets.items():
        for ic in range(len(mesh_ref.cells)):
            assert np.allclose(v[ic], mesh.cell_sets[k][ic])


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.tri_mesh,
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
def test_python_twin_roundtrip(mesh, tmp_path):
    """Directly exercise _abaqus.py even when the C++ _core extension is present (roadmap 3.11.5)."""
    from meshioplusplus.abaqus import _abaqus

    helpers.write_read(tmp_path, _abaqus.write, _abaqus.read, mesh, 1.0e-15)


@pytest.mark.parametrize(
    "filename, ref_sum, ref_num_cells, ref_num_cell_sets",
    [
        ("UUea.inp", 4950.0, 50, 11),
        ("nle1xf3c.inp", 32.215275528, 12, 3),
        ("element_elset.inp", 6.0, 2, 3),
        ("wInclude_main.inp", 1.5, 2, 2),
    ],
)
def test_python_twin_reference_files(
    filename, ref_sum, ref_num_cells, ref_num_cell_sets
):
    from meshioplusplus.abaqus import _abaqus

    this_dir = pathlib.Path(__file__).resolve().parent
    path = this_dir / "meshes" / "abaqus" / filename
    mesh = _abaqus.read(path)
    assert np.isclose(np.sum(mesh.points), ref_sum)
    assert sum(len(cells.data) for cells in mesh.cells) == ref_num_cells
    assert len(mesh.cell_sets) == ref_num_cell_sets


def test_python_twin_nset_elset_generate_and_buffers(tmp_path):
    import io

    from meshioplusplus.abaqus import _abaqus

    deck = """*HEADING
Test deck
** comment line
*NODE
1, 0.0, 0.0, 0.0
2, 1.0, 0.0, 0.0
3, 0.0, 1.0, 0.0
4, 1.0, 1.0, 0.0
*ELEMENT, TYPE=S3, ELSET=TRIS
10, 1, 2, 3
11, 2, 4, 3
*NSET, NSET=EXPLICIT_NODES
1, 2, 3
*NSET, NSET=GEN_NODES, GENERATE
1, 4, 1
*ELSET, ELSET=GEN_ELEMS, GENERATE
10, 11, 1
*END
"""
    inp = tmp_path / "deck.inp"
    inp.write_text(deck, encoding="utf-8")
    mesh = _abaqus.read(inp)
    assert len(mesh.points) == 4
    assert len(mesh.cells) == 1
    assert mesh.cells[0].type == "triangle"
    assert len(mesh.cells[0].data) == 2
    assert "EXPLICIT_NODES" in mesh.point_sets
    assert "GEN_NODES" in mesh.point_sets
    assert "TRIS" in mesh.cell_sets
    assert "GEN_ELEMS" in mesh.cell_sets

    # Write through buffer and read back through buffer
    buf = io.StringIO()
    _abaqus.write(buf, mesh)
    buf.seek(0)
    mesh2 = _abaqus.read_buffer(buf)
    assert np.allclose(mesh2.points, mesh.points)
    assert len(mesh2.cells[0].data) == 2


# -- decks Abaqus and CalculiX accept --------------------------------------------------------


def _writers():
    from meshioplusplus import _core
    from meshioplusplus.abaqus._abaqus import write

    return {"core": _core.abaqus_write, "python": write}


#: Corner coordinates of the unit cells, and the edges whose middles the quadratic ones add.
_CORNERS = {
    "line": [(0, 0, 0), (1, 0, 0)],
    "triangle": [(0, 0, 0), (1, 0, 0), (0, 1, 0)],
    "quad": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
    "tetra": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "pyramid": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0.5, 0.5, 1)],
    "wedge": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)],
    "hexahedron": [
        (x, y, z) for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))
    ],
}
_MIDDLES = {
    "line3": ("line", "01"),
    "triangle6": ("triangle", "01 12 20"),
    "quad8": ("quad", "01 12 23 30"),
    "tetra10": ("tetra", "01 12 20 03 13 23"),
    "wedge15": ("wedge", "01 12 20 34 45 53 03 14 25"),
    "hexahedron20": ("hexahedron", "01 12 23 30 45 56 67 74 04 15 26 37"),
}
_VOLUMES = {"tetra": 1 / 6, "wedge": 0.5, "hexahedron": 1.0}
_SHEAR = np.array([[2, 0.3, 0.2], [0.1, 3, 0.4], [0.25, 0.15, 5]])


def _cell_mesh(cell_type, planar=False):
    """Two sheared cells of a type, side by side."""
    base, edges = _MIDDLES.get(cell_type, (cell_type, ""))
    points = np.array(_CORNERS[base], dtype=float)
    middles = [(points[int(a)] + points[int(b)]) / 2 for a, b in edges.split()]
    points = np.array([*points, *middles]) @ _SHEAR.T
    points = np.vstack([points, points + [10, 0, 0]])
    cells = np.arange(len(points)).reshape(2, -1)
    return meshioplusplus.Mesh(points[:, : 2 if planar else 3], [(cell_type, cells)])


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize(
    "cell_type, name, planar_name",
    [
        ("line", "B31", "B21"),
        ("line3", "B32", "B22"),
        ("triangle", "S3", "CPS3"),
        ("triangle6", "STRI65", "CPS6"),
        ("quad", "S4", "CPS4"),
        ("quad8", "S8R", "CPS8"),
        ("tetra", "C3D4", None),
        ("tetra10", "C3D10", None),
        ("pyramid", "C3D5", None),
        ("wedge", "C3D6", None),
        ("wedge15", "C3D15", None),
        ("hexahedron", "C3D8", None),
        ("hexahedron20", "C3D20", None),
    ],
)
def test_element_types_written(tmp_path, engine, cell_type, name, planar_name):
    for planar, want in ((False, name), (True, planar_name)):
        if want is None:
            continue
        path = str(tmp_path / "a.inp")
        mesh = _cell_mesh(cell_type, planar)
        _writers()[engine](path, mesh)
        text = pathlib.Path(path).read_text()
        assert f"*ELEMENT, TYPE={want}\n" in text
        # What both programs read of a data line.
        rows = [row for row in text.splitlines() if row[:1].isdigit()]
        data = [row.rstrip(",").split(",") for row in rows]
        assert max(len(row) for row in data) <= 16
        assert max(len(entry.strip()) for row in data for entry in row) <= 20
        back = meshioplusplus.read(path)
        assert back.cells[0].type == cell_type
        np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
        np.testing.assert_array_equal(back.points, mesh.points)


def test_coordinates_fit_twenty_characters(tmp_path):
    """The shortest text that reads back as the number, cut where that is too wide."""
    values = [0.1, -1e-300, 1 / 3, -1 / 3, -1e22 / 7, 1.5, -np.pi / 1000, np.pi * 1e-9]
    mesh = meshioplusplus.Mesh(
        np.reshape([*values, 0], (3, 3)), [("vertex", [[0]])][:0]
    )
    files = []
    for engine, write in _writers().items():
        path = tmp_path / f"{engine}.inp"
        write(str(path), mesh)
        files.append(path.read_bytes())
        back = meshioplusplus.read(path).points.ravel()[:-1]
        np.testing.assert_allclose(back, values, rtol=1e-13, atol=0)
        np.testing.assert_array_equal(
            back[[0, 1, 2, 5]], np.array(values)[[0, 1, 2, 5]]
        )
    assert files[0] == files[1]
    assert b"\n1, 0.1, -1e-300, 0.3333333333333333\n" in files[0]


@pytest.mark.parametrize("engine", ["core", "python"])
def test_names_and_shell_edges(tmp_path, engine):
    """A name with a blank or a comma is quoted; a shell's edges are E1.., a plane
    element's S1.. ."""
    for planar in (False, True):
        mesh = _cell_mesh("quad", planar)
        mesh.regions = [
            meshioplusplus.Region("left, upper", "point", [0, 3]),
            meshioplusplus.Region("2nd", "cell", [1], dim=2),
            meshioplusplus.Region("an edge", "side", [[1, 2]]),
        ]
        path = str(tmp_path / "a.inp")
        _writers()[engine](path, mesh)
        text = pathlib.Path(path).read_text()
        assert '*NSET, NSET="left, upper"\n' in text
        assert f"2, {'S' if planar else 'E'}3\n" in text
        for read in (meshioplusplus.read, meshioplusplus.abaqus._abaqus.read):
            back = {r.name: r for r in read(path).regions}
            assert sorted(back) == ["2nd", "an edge", "left, upper"]
            assert back["an edge"].entries.tolist() == [[1, 2]]
            assert back["left, upper"].entries.tolist() == [0, 3]


def test_quoted_set_references(tmp_path):
    path = tmp_path / "a.inp"
    path.write_text(
        "*NODE\n1, 0., 0.\n2, 1., 0.\n3, 1., 1.\n"
        '*ELEMENT, TYPE=CPE3, ELSET="one, two"\n1, 1, 2, 3\n'
        '*ELSET, ELSET=all\n"one, two"\n'
        '*SURFACE, NAME=s, TYPE=ELEMENT\n"one, two", S2\n'
    )
    for read in (meshioplusplus.read, meshioplusplus.abaqus._abaqus.read):
        back = {r.name: r.entries.tolist() for r in read(path).regions}
        assert back == {"one, two": [0], "all": [0], "s": [[0, 1]]}


@pytest.mark.parametrize(
    "name, cell_type",
    [
        ("CPE8R", "quad8"),
        ("CPS6", "triangle6"),
        ("CAX4RH", "quad"),
        ("S6", "triangle6"),
        ("DC3D20", "hexahedron20"),
        ("SC8R", "hexahedron"),
        ("M3D9R", "quad9"),
        ("C3D5", "pyramid"),
        ("B33", "line"),
        ("B23H", "line"),
        ("PIPE32", "line3"),
        ("SAX1", "line"),
        ("FRAME3D", "line"),
        ("c3d8rt", "hexahedron"),
        ("C3D15V", None),
        ("SPRINGA", None),
        ("S", None),
    ],
)
def test_element_families_read(tmp_path, name, cell_type):
    """The shape of an element the table does not list comes from its name."""
    path = tmp_path / "a.inp"
    count = 20 if cell_type is None else len(_cell_mesh_points(cell_type))
    nodes = "".join(f"{i + 1}, {i}., {i * i}., 0.\n" for i in range(count))
    ids = [1, *range(1, count + 1)]
    rows = [", ".join(map(str, ids[i : i + 16])) for i in range(0, len(ids), 16)]
    path.write_text(f"*NODE\n{nodes}*ELEMENT, TYPE={name}\n" + ",\n".join(rows) + "\n")
    for read in (
        meshioplusplus._core.abaqus_read,
        meshioplusplus.abaqus._abaqus.read,
    ):
        if cell_type is None:
            with pytest.raises(meshioplusplus.ReadError):
                read(str(path))
        else:
            assert read(str(path)).cells[0].type == cell_type


def _cell_mesh_points(cell_type):
    from meshioplusplus._common import num_nodes_per_cell

    return range(num_nodes_per_cell[cell_type])


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize(
    "cell_type", ["tetra", "tetra10", "wedge", "wedge15", "hexahedron", "hexahedron20"]
)
def test_calculix_runs_the_deck(tmp_path, engine, cell_type):
    """CalculiX's own volumes, and for a pressure on each face the force on its nodes,
    which is the face's area along its normal."""
    ccx = shutil.which("ccx")
    if ccx is None:
        pytest.skip("needs ccx (Ubuntu: apt install calculix-ccx)")
    mesh = _cell_mesh(cell_type)
    base = _MIDDLES.get(cell_type, (cell_type,))[0]
    cell = mesh.cells[0].data[1]
    for facet, (_, _, local) in enumerate(_CELL_FACES[base]):
        corners = mesh.points[cell[list(local)]]
        normal = sum(
            np.cross(a - corners[0], b - corners[0])
            for a, b in zip(corners[1:], corners[2:])
        )
        on_face = cell[np.abs((mesh.points[cell] - corners[0]) @ normal) < 1e-9]
        rest = np.setdiff1d(np.arange(len(mesh.points)), on_face)
        mesh.regions = [
            meshioplusplus.Region("body", "cell", [0, 1], dim=3),
            meshioplusplus.Region("the rest", "point", rest),
            meshioplusplus.Region("face", "point", on_face),
            meshioplusplus.Region("load", "side", [[1, facet]]),
        ]
        deck = tmp_path / f"f{facet}.inp"
        _writers()[engine](str(deck), mesh)
        with open(deck, "a") as f:
            f.write(
                "*MATERIAL, NAME=M\n*ELASTIC\n210000, 0.3\n"
                "*SOLID SECTION, ELSET=body, MATERIAL=M\n*STEP\n*STATIC\n"
                '*BOUNDARY\n"the rest", 1, 3\n*DSLOAD\nload, P, 1.\n'
                "*EL PRINT, ELSET=body\nEVOL\n"
                "*NODE PRINT, NSET=face, TOTALS=ONLY\nRF\n*END STEP\n"
            )
        out = subprocess.run(
            [ccx, "-i", deck.stem], cwd=tmp_path, capture_output=True, text=True
        ).stdout
        assert "*ERROR" not in out
        rows = [r.split() for r in deck.with_suffix(".dat").read_text().splitlines()]
        volumes = [float(r[1]) for r in rows if len(r) == 2 and r[0] in "12"]
        want = _VOLUMES[base] * np.linalg.det(_SHEAR)
        np.testing.assert_allclose(volumes, [want] * 2, rtol=1e-5)
        # A linear cell held by one or two nodes can turn, and has no such answer.
        if len(rest) - len(cell) > 2:
            force = [float(x) for x in rows[-1]]
            np.testing.assert_allclose(force, -normal / 2, rtol=1e-5, atol=1e-5)
