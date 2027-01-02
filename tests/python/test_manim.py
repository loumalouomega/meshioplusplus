"""The manim bridge (doc/manim.md): the payload, which needs no manim, and the
``VGroup`` built from it, which does."""

import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._manim import Fit, _to_manim_payload

needs_manim = pytest.mark.skipif(
    not mio.has_manim(), reason="ManimCommunity is not installed"
)


def _faces(payload):
    return [payload.face(f) for f in range(payload.num_faces)]


def _areas(payload):
    """The area of every (planar or nearly planar) face, in the mesh's own units."""
    out = []
    for corners in _faces(payload):
        p = payload.fit.undo(corners)
        fan = np.cross(p[1:-1] - p[0], p[2:] - p[0]).sum(axis=0)
        out.append(np.linalg.norm(fan) / 2)
    return np.array(out)


def test_the_payload_imports_no_manim():
    code = (
        "import sys; sys.modules['manim'] = None\n"
        "import meshioplusplus as mio\n"
        "from meshioplusplus._interop import _require\n"
        "from meshioplusplus._manim import _to_manim_payload\n"
        "assert _to_manim_payload(mio.box((2, 2, 2))).num_faces == 24\n"
        "assert not mio.has_manim()\n"
        "try:\n    mio.to_manim(mio.box())\n"
        "except ImportError as exc:\n    assert 'meshioplusplus[manim]' in str(exc)\n"
        "else:\n    raise AssertionError\n"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_a_volume_mesh_shows_its_skin_with_whole_faces():
    mesh = mio.box((2, 3, 1))
    payload = _to_manim_payload(mesh)
    assert payload.ops == ["extract_surface"]
    assert payload.num_faces == 2 * (2 * 3 + 2 * 1 + 3 * 1)
    assert set(np.diff(payload.face_start)) == {4}  # a quad stays a quad
    assert payload.vertices.dtype == np.float64
    assert payload.face_nodes.dtype == payload.face_cell.dtype == np.int64
    assert payload.face_block.dtype == np.int32
    assert np.isclose(_areas(payload).sum(), 6.0)
    # Each face belongs to the cell it is on: all its corners are that cell's.
    for corners, cell in zip(_faces(payload), payload.face_cell):
        own = mesh.points[mesh.cells[0].data[cell]]
        for p in payload.fit.undo(corners):
            assert np.isclose(own, p).all(axis=1).any()

    tets = _to_manim_payload(mio.box((2, 2, 2), cell_type="tetra"))
    assert set(np.diff(tets.face_start)) == {3}


def test_face_cells_are_global_over_blocks():
    points = [[0, 0], [1, 0], [1, 1], [0, 1], [2, 0], [2, 1]]
    mesh = mio.Mesh(
        points, [("triangle", [[0, 1, 2], [0, 2, 3]]), ("quad", [[1, 4, 5, 2]])]
    )
    payload = _to_manim_payload(mesh)
    assert payload.face_cell.tolist() == [0, 1, 2]
    assert payload.face_block.tolist() == [0, 0, 1]
    assert np.diff(payload.face_start).tolist() == [3, 3, 4]
    assert not payload.vertices[:, 2].any()


def test_polygons_and_polyhedra_are_faces():
    points = [[0, 0, 0], [2, 0, 0], [3, 1, 0], [1, 2, 0], [-1, 1, 0], [1, -2, 0]]
    mesh = mio.Mesh(points, [("polygon", [[0, 1, 2, 3, 4], [0, 5, 1]])])
    payload = _to_manim_payload(mesh)
    assert np.diff(payload.face_start).tolist() == [5, 3]
    split = _to_manim_payload(mesh, triangulate=True)
    assert split.face_cell.tolist() == [0, 0, 0, 1]
    assert np.isclose(_areas(split).sum(), _areas(payload).sum())


def test_triangulate_keeps_the_parents():
    mesh = mio.box((2, 1, 1))
    payload = _to_manim_payload(mesh, edges="triangle")
    whole = _to_manim_payload(mesh)
    assert payload.ops == ["extract_surface", "simplexify"]
    assert payload.num_faces == 2 * whole.num_faces
    assert np.bincount(payload.face_cell).tolist() == [10, 10]
    curved = mio.convert_cells(mesh, "elevate", order=2, full=True)
    assert "linearize" in _to_manim_payload(curved, triangulate=True).ops


def test_a_curved_edge_is_sampled():
    # One triangle6 whose hypotenuse bulges to a quarter circle's midpoint.
    h = np.sqrt(0.5)
    points = [[0, 0], [1, 0], [0, 1], [0.5, 0], [h, h], [0, 0.5]]
    mesh = mio.Mesh(points, [("triangle6", [[0, 1, 2, 3, 4, 5]])])
    payload = _to_manim_payload(mesh, edge_samples=16)
    assert np.diff(payload.face_start).tolist() == [48]
    corners = payload.fit.undo(payload.face(0))
    assert np.isclose(corners[24], [h, h, 0]).all()  # the node itself is met
    assert np.isclose(corners[16], [1, 0, 0]).all()
    # The parabola through the three nodes, whose area is known.
    area = 0.5 + 2 / 3 * np.sqrt(2) * (1 - h)
    assert np.isclose(_areas(payload)[0], area, rtol=2e-3)
    straight = _to_manim_payload(mesh, edge_samples=1)
    assert np.diff(straight.face_start).tolist() == [3]


@pytest.mark.parametrize("base", ["triangle", "quad", "hexahedron", "tetra", "line"])
@pytest.mark.parametrize("order", [2, 3])
def test_elevated_flat_cells_keep_their_outline(base, order):
    if base == "line":
        mesh = mio.Mesh([[0, 0], [1, 0], [1, 1]], [("line", [[0, 1], [1, 2]])])
    elif base in ("triangle", "quad"):
        mesh = mio.rectangle((2, 2), cell_type=base)
    else:
        mesh = mio.box((1, 1, 1), cell_type=base)
    high = mio.convert_cells(mesh, "elevate", order=order, full=True)
    linear, payload = _to_manim_payload(mesh), _to_manim_payload(high)
    if base == "line":
        assert np.diff(payload.line_start).tolist() == [9, 9]
        assert np.allclose(payload.line(1)[[0, -1]], linear.line(1))
        steps = np.diff(payload.line(1), axis=0)
        assert np.allclose(steps, steps[0])  # equally spaced, so in node order
        return
    assert payload.num_faces == linear.num_faces
    assert np.isclose(_areas(payload).sum(), _areas(linear).sum())
    assert np.allclose(payload.fit.center, linear.fit.center)


@pytest.mark.parametrize("cell_type", ["triangle", "quad"])
@pytest.mark.parametrize("order", [2, 3, 5])
def test_the_edges_of_a_high_order_disk_follow_the_circle(cell_type, order):
    mesh = mio.disk(1.0, 1, cell_type=cell_type, order=order)
    payload = _to_manim_payload(mesh, edge_samples=24)
    assert payload.num_faces == len(mesh.cells[0])
    rings = [payload.fit.undo(corners) for corners in _faces(payload)]
    for ring in rings:
        # No step goes back: the nodes inside an edge are taken in its order.
        steps = np.linalg.norm(np.diff(ring, axis=0, append=ring[:1]), axis=1)
        assert steps.max() < 4 * steps.min()
    area = _areas(payload).sum()
    straight = _areas(_to_manim_payload(mesh, edge_samples=1)).sum()
    assert abs(area - np.pi) < 0.1 * abs(straight - np.pi)


def test_solids_of_high_order_are_drawn_by_their_corners():
    for mesh in (
        mio.box((2, 1, 1), order=3),
        mio.convert_cells(mio.box((2, 1, 1)), "elevate", order=4, full=True),
    ):
        payload = _to_manim_payload(mesh)
        assert payload.num_faces == 10 and "corners" in payload.notes[0]
        assert np.isclose(_areas(payload).sum(), 6.0)
        assert _to_manim_payload(mesh, shrink=0.5).num_faces == 12
        assert mesh.cells[0].type.lower().find("hexahedron") >= 0


def test_colours_are_colorize_s():
    mesh = mio.box((2, 2, 1))
    mesh.cell_data["c"] = [np.arange(4.0)]
    mesh.point_data["p"] = mesh.points[:, 0]
    colored, report = mio.colorize(mesh, "c", cmap="turbo", return_report=True)
    payload = _to_manim_payload(mesh, color_by="c", cmap="turbo", opacity=0.5)
    rgb = np.stack([colored.cell_data[n][0] for n in ("red", "green", "blue")], axis=1)
    assert np.array_equal(payload.face_rgba[:, :3], rgb[payload.face_cell] / 255)
    assert set(payload.face_rgba[:, 3]) == {0.5}
    assert payload.scalar_range == (report["vmin"], report["vmax"]) == (0.0, 3.0)
    assert (payload.scalar_name, payload.cmap) == ("c", "turbo")

    # The range is the whole field's, though the skin does not show all of it.
    solid = mio.box((3, 3, 3))
    values = np.zeros(27)
    values[13] = 9.0  # the cell inside
    solid.cell_data["c"] = [values]
    assert _to_manim_payload(solid, color_by="c").scalar_range == (0.0, 9.0)

    by_point = _to_manim_payload(mesh, color_by="p", cmap="grey")
    x = np.array([c[:, 0].mean() for c in _faces(by_point)])
    x = (x - x.min()) / (x.max() - x.min())
    assert np.allclose(by_point.face_rgba[:, 0], x, atol=2 / 255)
    with pytest.raises(ValueError, match="nothere"):
        _to_manim_payload(mesh, color_by="nothere")


def test_feature_edges_follow_their_faces():
    mesh = mio.box((2, 2, 2))
    payload = _to_manim_payload(mesh, edges="feature", edge_color="#ff0000")
    # 12 edges of the cube, 2 pieces each, once for each of the two faces.
    assert len(payload.line_face) == 48
    assert set(payload.line_cell) == {-1}
    assert np.array_equal(payload.line_rgba[0], [1, 0, 0, 1])
    for k, face in enumerate(payload.line_face):
        corners = payload.face(face)
        for p in payload.line(k):
            assert np.isclose(corners, p).all(axis=1).any()
    flat = _to_manim_payload(mio.rectangle((2, 2)), edges="feature")
    assert len(flat.line_face) == 8  # the open boundary alone
    smooth = _to_manim_payload(mio.torus(nu=48, nv=24), edges="feature")
    assert len(smooth.line_face) == 0


def test_lines_points_and_nothing():
    points = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    lines = mio.Mesh(points, [("line", [[0, 1], [1, 2]])])
    lines.cell_data["c"] = [np.array([0.0, 1.0])]
    payload = _to_manim_payload(lines, color_by="c", cmap="grey")
    assert payload.line_cell.tolist() == [0, 1]
    assert payload.line_rgba[:, 0].tolist() == [0.0, 1.0]
    assert not len(payload.point_nodes) and not payload.num_faces

    cloud = _to_manim_payload(mio.Mesh(points, []))
    assert len(cloud.point_nodes) == 3 == len(cloud.point_rgba)
    empty = _to_manim_payload(mio.Mesh(np.empty((0, 3)), []))
    assert empty.vertices.shape == (0, 3) and not empty.num_faces

    dot = _to_manim_payload(mio.Mesh([[5.0, 5.0, 5.0]], []))
    assert dot.fit.scale == 1.0 and any("no extent" in n for n in dot.notes)


def test_shrunk_cells_are_apart():
    mesh = mio.box((2, 2, 2))
    payload = _to_manim_payload(mesh, shrink=0.5)
    assert payload.num_faces == 8 * 6
    assert np.isclose(_areas(payload).sum(), 8 * 6 * 0.25 * 0.25)
    # Every cell has its own vertices, about its own centre.
    assert len(payload.vertices) == 8 * 8
    centers = mesh.points[mesh.cells[0].data].mean(axis=1)
    for corners, cell in zip(_faces(payload), payload.face_cell):
        away = np.abs(payload.fit.undo(corners) - centers[cell]).max()
        assert np.isclose(away, 0.125)
    with pytest.raises(ValueError, match="shrink"):
        _to_manim_payload(mesh, shrink=1.5)


def test_the_fit_undoes_itself_far_from_the_origin():
    offset = np.array([4.5e5, 4.6e6, 120.0])  # metres of a UTM zone
    mesh = mio.box((2, 1, 1), size=(2.0, 1.0, 0.5))
    mesh.points += offset
    payload = _to_manim_payload(mesh, fit_height=4.0)
    assert np.isclose(np.ptp(payload.vertices, axis=0), [4, 2, 1]).all()
    assert np.allclose(payload.vertices.max(axis=0), -payload.vertices.min(axis=0))
    back = payload.fit.undo(payload.vertices)
    assert np.abs(back - mesh.points[payload.vertex_stencil[:, 0]]).max() < 1e-8

    other = _to_manim_payload(mio.box((1, 1, 1)), fit=payload.fit)
    assert other.fit.scale == payload.fit.scale
    assert np.allclose(Fit([1, 1, 1], 2.0).apply([2, 1, 1]), [2, 0, 0])


def test_gather_moves_fields_to_the_vertices():
    mesh = mio.convert_cells(mio.rectangle((2, 2)), "elevate", order=2, full=True)
    payload = _to_manim_payload(mesh, shrink=0.8)
    assert np.allclose(payload.gather(np.ones(len(mesh.points))), 1.0)
    flat = _to_manim_payload(mesh)
    assert np.allclose(
        flat.gather(mesh.points[:, :2]), flat.fit.undo(flat.vertices)[:, :2]
    )


def test_too_many_faces_are_refused():
    mesh = mio.box((4, 4, 4))
    with pytest.raises(ValueError, match="96 faces.*max_faces=50.*decimate"):
        _to_manim_payload(mesh, max_faces=50)
    assert _to_manim_payload(mesh, max_faces=None).num_faces == 96
    with pytest.raises(ValueError, match="unknown edges"):
        _to_manim_payload(mesh, edges="all")


def test_the_input_is_not_modified():
    mesh = mio.box((2, 2, 2))
    mesh.point_data["p"] = mesh.points[:, 0]
    before = mesh.copy()
    _to_manim_payload(mesh, color_by="p", edges="triangle", shrink=0.9)
    assert np.array_equal(mesh.points, before.points)
    assert set(mesh.point_data) == {"p"} and not mesh.cell_data


@needs_manim
def test_the_group_has_one_polygon_per_face():
    mesh = mio.box((2, 2, 2))
    mesh.cell_data["c"] = [np.arange(8.0)]
    group = mio.to_manim(mesh, color_by="c", edges="feature", opacity=0.75)
    payload = group.meshio_payload
    assert len(group) == payload.num_faces + len(payload.line_face)
    for face, rgba in zip(group, payload.face_rgba):
        assert np.allclose(face.get_fill_color().to_rgb(), rgba[:3], atol=1 / 255)
        assert face.get_fill_opacity() == 0.75 and face.shade_in_3d
    corners = group[5].get_vertices()
    assert np.allclose(corners[:4], payload.face(5))
    dots = mio.to_manim(mio.Mesh([[0.0, 0, 0], [1, 0, 0]], []))
    assert len(dots) == 2


@needs_manim
def test_a_scene_draws_the_near_faces_over_the_far_ones(tmp_path):
    import manim

    # A small red square in front of a large blue one, given far to near and
    # near to far: the picture may not depend on the order.
    square = np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]], dtype=float)
    points = np.concatenate([2 * square, 0.5 * square + [0, 0, 1]])
    pixels = []
    for order in ([0, 1], [1, 0]):
        quads = np.arange(8).reshape(2, 4)[order]
        mesh = mio.Mesh(points, [("quad", quads)])
        mesh.cell_data["near"] = [np.array(order, dtype=float)]

        class Scene(manim.ThreeDScene):
            def construct(self):
                self.add(mio.to_manim(mesh, color_by="near", cmap="grey"))

        with manim.tempconfig(
            {"dry_run": True, "quality": "low_quality", "media_dir": str(tmp_path)}
        ):
            scene = Scene()
            scene.render()
            pixels.append(scene.renderer.get_frame().copy())
    assert np.array_equal(*pixels)
    height, width = pixels[0].shape[:2]
    assert pixels[0][height // 2, width // 2, :3].min() > 200
    assert pixels[0][height // 4, width // 2, :3].max() < 60
