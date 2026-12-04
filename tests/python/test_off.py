import pathlib

import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        # helpers.empty_mesh,
        helpers.tri_mesh,
        helpers.quad_mesh,
        helpers.polygon_mesh_one_cell,
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.off.write, meshioplusplus.off.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.off")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.off")


def test_quad_faces():
    # https://github.com/loumalouomega/meshioplusplus/issues/35 — OFF files
    # with non-triangular (here: quad) faces used to be rejected outright.
    this_dir = pathlib.Path(__file__).resolve().parent
    mesh = meshioplusplus.read(this_dir / "meshes" / "off" / "cube_example.off")
    assert mesh.points.shape == (8, 3)
    assert len(mesh.cells) == 1
    assert mesh.cells[0].type == "quad"
    assert mesh.cells[0].data.shape == (6, 4)


def test_quad_and_triangulated_cube_agree():
    # Same cube, once as 6 quads and once pre-triangulated into 12 triangles
    # (2 per quad) — both should describe the same geometry.
    this_dir = pathlib.Path(__file__).resolve().parent
    quad = meshioplusplus.read(this_dir / "meshes" / "off" / "cube_example.off")
    tri = meshioplusplus.read(
        this_dir / "meshes" / "off" / "cube_example_as_triangs.off"
    )

    assert np.array_equal(quad.points, tri.points)
    assert quad.cells[0].type == "quad"
    assert quad.cells[0].data.shape == (6, 4)
    assert tri.cells[0].type == "triangle"
    assert tri.cells[0].data.shape == (12, 3)


def test_mixed_face_blocks(tmp_path):
    # Faces are grouped by vertex count into separate triangle/quad/polygon
    # runs; a run boundary is drawn whenever the count changes.
    mesh = meshioplusplus.Mesh(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.5, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        [
            ("triangle", [[0, 1, 2], [0, 1, 4]]),
            ("polygon", [[0, 1, 5, 6, 3]]),
        ],
    )
    helpers.write_read(
        tmp_path, meshioplusplus.off.write, meshioplusplus.off.read, mesh, 1.0e-15
    )


def test_python_twin_direct(tmp_path):
    """Directly exercise off/_off.py (roadmap 3.11.3 mutation spike)."""
    from meshioplusplus.off import _off

    # 2-D mesh write pads z=0; mixed face runs split on vertex-count change
    pts2d = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    mesh2d = meshioplusplus.Mesh(
        pts2d, [("triangle", [[0, 1, 2]]), ("quad", [[0, 1, 2, 3]])]
    )
    out = tmp_path / "direct.off"
    _off.write(out, mesh2d)
    read_back = _off.read(out)
    assert read_back.points.shape == (4, 3)
    assert np.allclose(read_back.points[:, :2], pts2d)
    assert np.allclose(read_back.points[:, 2], 0.0)
    assert [b.type for b in read_back.cells] == ["triangle", "quad"]

    # Comments and blank lines before counts
    commented = tmp_path / "commented.off"
    commented.write_text(
        "OFF\n\n# leading comment\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n",
        encoding="utf-8",
    )
    m_c = _off.read(commented)
    assert m_c.points.shape == (3, 3)
    assert len(m_c.cells) == 1 and m_c.cells[0].type == "triangle"

    # Bad header refused
    bad = tmp_path / "bad.off"
    bad.write_text("NOT_OFF\n0 0 0\n", encoding="utf-8")
    with pytest.raises(meshioplusplus.ReadError):
        _off.read(bad)
