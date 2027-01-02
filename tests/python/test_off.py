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


V = "0 0 0\n1 0 0\n1 1 0\n0 1 0\n0 0 1\n"


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    from meshioplusplus.off import _off

    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    return meshioplusplus.off if request.param == "core" else _off


def _read(engine, tmp_path, text):
    path = tmp_path / "a.off"
    path.write_text(text)
    return engine.read(path)


@pytest.mark.parametrize(
    "text",
    [
        "OFF\n5 1 0\n" + V + "3 0 1 2\n",
        # ModelNet's files, and the counts on the header's line.
        "OFF5 1 0\n" + V + "3 0 1 2\n",
        "OFF 5 1 0\n" + V + "3 0 1 2\n",
        # No number of edges, and no keyword, which the format allows.
        "OFF\n5 1\n" + V + "3 0 1 2\n",
        "5 1 0\n" + V + "3 0 1 2\n",
        # Comments and blank lines anywhere.
        "# a\n\nOFF # b\n# c\n5 1 0\n"
        + V.replace("\n", " # v\n#\n\n")
        + "3 0 1 2 # f\n",
        # Values wherever the lines break.
        "OFF\n5 1 0\n" + V.replace("\n", " ") + "3\n0 1\n2\n",
        "OFF\n5 1 0\n" + V.replace(" ", "\n") + "3 0 1 2\n",
    ],
)
def test_layouts(engine, tmp_path, text):
    mesh = _read(engine, tmp_path, text)
    assert mesh.points[:, 2].tolist() == [0, 0, 0, 0, 1]
    assert [(c.type, c.data.tolist()) for c in mesh.cells] == [
        ("triangle", [[0, 1, 2]])
    ]
    assert not mesh.point_data and not mesh.cell_data


def test_colors_of_faces(engine, tmp_path):
    mesh = _read(
        engine,
        tmp_path,
        "OFF\n5 4 0\n" + V + "3 0 1 2 255 0 0\n3 0 1 4\n4 0 1 2 3 0 255 0 128\n2 0 4\n",
    )
    assert [c.type for c in mesh.cells] == ["triangle", "quad", "line"]
    colors = mesh.cell_data["off:color"]
    nan = np.nan
    assert np.array_equal(
        colors[0], [[255, 0, 0, nan], [nan, nan, nan, nan]], equal_nan=True
    )
    assert colors[1].tolist() == [[0, 255, 0, 128]]
    assert np.isnan(colors[2]).all()
    path = tmp_path / "b.off"
    engine.write(path, mesh)
    lines = path.read_text().splitlines()
    assert lines[-4:] == [
        "3 0 1 2 255 0 0",
        "3 0 1 4",
        "4 0 1 2 3 0 255 0 128",
        "2 0 4",
    ]
    # One value is an index into a color map.
    mesh = _read(engine, tmp_path, "OFF\n5 2 0\n" + V + "3 0 1 2 1\n3 0 1 4 0\n")
    assert mesh.cell_data["off:color"][0].tolist() == [1, 0]


def test_what_vertices_carry(engine, tmp_path):
    text = (
        "STCNOFF\n2 1 0\n0 0 0 0 0 1 1 0 0 1 0.5 0.25\n1 0 0 0 1 0 0 1 0 1 1 1\n1 1\n"
    )
    mesh = _read(engine, tmp_path, text)
    assert mesh.points.tolist() == [[0, 0, 0], [1, 0, 0]]
    assert mesh.point_data["off:normal"].tolist() == [[0, 0, 1], [0, 1, 0]]
    assert mesh.point_data["off:color"].tolist() == [[1, 0, 0, 1], [0, 1, 0, 1]]
    assert mesh.point_data["off:texture"].tolist() == [[0.5, 0.25], [1, 1]]
    assert mesh.cells[0].type == "vertex"
    path = tmp_path / "b.off"
    engine.write(path, mesh)
    written = path.read_text().splitlines()
    assert written[0] == "STCNOFF"
    # Reals from 0 to 1 keep their decimal point: "1" would be 1 of 255.
    assert " 1.0 0.0 0.0 1.0 " in written[-3]
    again = engine.read(path)
    for name, data in mesh.point_data.items():
        assert np.array_equal(again.point_data[name], data)
    # Colors without the prefix, as some programs write them.
    mesh = _read(engine, tmp_path, "OFF\n2 0 0\n0 0 0 255 0 0\n1 0 0 0 255 0\n")
    assert mesh.points.tolist() == [[0, 0, 0], [1, 0, 0]]
    assert mesh.point_data["off:color"].tolist() == [[255, 0, 0], [0, 255, 0]]


@pytest.mark.parametrize(
    "text, match",
    [
        ("OFF\n5 1 0\n" + V + "3 0 1 9\n", "index 9"),
        ("OFF\n5 1 0\n" + V + "3 0 1 -1\n", "index -1"),
        ("OFF\n5 1 0\n" + V + "0\n", "face of 0"),
        ("OFF\n5 1 0\n" + V + "3 0 1\n", "not enough face vertex"),
        ("OFF\n5 1 0\n0 0 0\n", "not enough vertex"),
        ("OFF\n5 1 0\n" + V + "3 0 x 2\n", "x"),
        ("OFF BINARY\n", "binary"),
        ("4OFF\n1 0 0\n0 0 0 1\n", "three dimensions"),
        ("PLY\n", "first line"),
        ("", "first line"),
    ],
)
def test_refusals(engine, tmp_path, text, match):
    with pytest.raises(meshioplusplus.ReadError, match=match):
        _read(engine, tmp_path, text)
