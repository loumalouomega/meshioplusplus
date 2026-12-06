import pathlib

import numpy as np
import pytest

import meshioplusplus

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
