"""Streamlines through a vector point field."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _flow():
    """A grid with a uniform field (1, 0, 0)."""
    pts = np.array([[i, j, 0.0] for i in range(5) for j in range(3)])
    tri = []
    for i in range(4):
        for j in range(2):
            a, b = i * 3 + j, (i + 1) * 3 + j
            tri += [[a, b, b + 1], [a, b + 1, a + 1]]
    m = mio.Mesh(pts, [("triangle", np.array(tri))])
    m.point_data["u"] = np.tile([1.0, 0.0, 0.0], (len(pts), 1))
    m.point_data["p"] = pts[:, 0].copy()
    return m


def test_lines_follow_the_flow_and_stop_at_the_boundary():
    s = Session()
    s.add(_flow(), "flow")
    doc, reasons = s.trace_streamlines(
        "u", [[0.0, 1.0, 0.0]], 0.5, 100, document="flow"
    )
    pts = np.asarray(doc.mesh.points)
    assert reasons == ["left domain"]
    assert pts[:, 1] == pytest.approx(1.0) and np.all(np.diff(pts[:, 0]) > 0)
    assert pts[:, 0].max() <= 4.0
    assert s.active == doc.name
    # A uniform flow of speed 1: speed 1 everywhere, residence time = distance.
    pd = doc.mesh.point_data
    assert pd["speed"] == pytest.approx(1.0)
    assert pd["residence_time"][0] == 0.0
    assert pd["residence_time"] == pytest.approx(pts[:, 0] - pts[0, 0])


def test_stagnation_and_errors():
    s = Session()
    m = _flow()
    m.point_data["u"] = np.zeros_like(m.point_data["u"])
    s.add(m, "still")
    with pytest.raises(ValueError, match="no streamline"):
        s.trace_streamlines("u", [[1, 1, 0]], 0.1)
    s.add(_flow(), "flow")
    for args, exc in (
        (("nope", [[0, 0, 0]], 0.1), KeyError),
        (("p", [[0, 0, 0]], 0.1), ValueError),
        (("u", [[0, 0, 0]], 0.0), ValueError),
    ):
        with pytest.raises(exc):
            s.trace_streamlines(*args, document="flow")


def test_dock(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = StreamlineDock(win)
    assert dock.trace() is None and "No vector" in dock.status.text()
    win.session.add(_flow(), "flow")
    assert dock.refresh() == ["u"]
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.step.setValue(0.5)
    doc = dock.trace()
    assert doc is not None and "5 streamline(s)" in dock.status.text()
    assert "5 left domain" in dock.status.text()
    dock.start.setText("a")
    assert dock.trace() is None and "Cannot trace" in dock.status.text()


class _Series:
    """Three steps of a uniform flow whose speed doubles each second."""

    times = [0.0, 1.0, 2.0]

    def __init__(self, base):
        self.base = base

    def __len__(self):
        return 3

    def __getitem__(self, i):
        m = mio.Mesh(self.base.points.copy(), self.base.cells)
        m.point_data["u"] = np.tile([1.0 + i, 0.0, 0.0], (len(m.points), 1))
        return self.times[i], m


def _series_session():
    s = Session()
    doc = s.add(_flow(), "flow")
    doc.series = _Series(doc.mesh)
    doc.step = 0
    return s


def test_pathlines_follow_a_changing_field():
    from meshioplusplus_gui.streamlines import interpolate_in_time, pathline

    assert interpolate_in_time([0, 1, 2], np.array([0.0, 10.0, 20.0]), 1.5) == 15.0
    assert interpolate_in_time([0, 1], np.array([0.0, 1.0]), 3.0) is None
    # x' = t gives x = t^2 / 2 (RK4 is exact for it).
    line, when, why = pathline(
        lambda x, t: np.array([t, 0.0, 0.0]) if t <= 2.0 + 1e-9 else None,
        [0, 0, 0],
        0.0,
        0.5,
        max_steps=10,
    )
    assert why == "left time range"
    assert line[-1][0] == pytest.approx(when[-1] ** 2 / 2)
    assert when[-1] == pytest.approx(2.0)
    s = _series_session()
    doc, reasons = s.trace_pathlines("u", [[0, 1, 0]], 0.25, max_steps=100)
    pts = doc.mesh.points
    # u = 1 + t, so x = t + t^2/2: it reaches the grid's far side (x = 4) just
    # as the recorded time ends.
    assert reasons == ["left time range"] and "time" in doc.mesh.point_data
    t = doc.mesh.point_data["time"]
    assert pts[-1][0] == pytest.approx(t[-1] + t[-1] ** 2 / 2, rel=1e-6)
    back, why = s.trace_pathlines(
        "u", [[3, 1, 0]], 0.25, backward=True, document="flow"
    )
    assert why == ["left time range"] or why == ["left domain"]
    assert back.mesh.point_data["time"][0] == pytest.approx(2.0)
    assert pts[-1][0] == pytest.approx(4.0, rel=1e-6)
    plain = Session()
    plain.add(_flow(), "x")
    with pytest.raises(RuntimeError):
        plain.trace_pathlines("u", [[0, 0, 0]], 0.1)


def test_pathline_dock(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series_session()
    dock = StreamlineDock(win)
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.step.setValue(0.25)
    doc = dock.trace_pathlines()
    assert doc is not None and "5 pathline(s)" in dock.status.text()
    dock.release.setText("later")
    assert dock.trace_pathlines() is None
    assert "Cannot trace pathlines" in dock.status.text()
    dock.release.setText("")
    win.session.add(_flow(), "plain")
    assert dock.trace_pathlines() is None and "not a series" in dock.status.text()


def test_streaklines_connect_the_released_particles(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    s = _series_session()
    doc, dropped = s.trace_streaklines(
        "u", [[0, 1, 0]], 0.1, observe_time=1.5, releases=4
    )
    pts = doc.mesh.points
    t = doc.mesh.point_data["release_time"]
    assert dropped == [0] and len(pts) == 4 and len(doc.mesh.cells[0].data) == 3
    # u = 1 + t: a particle released at r is, at 1.5, at (1.5 + 1.125) - (r + r^2/2);
    # the earliest release is farthest downstream.
    expect = (1.5 + 1.125) - (t + t**2 / 2)
    assert pts[:, 0] == pytest.approx(expect, abs=0.2)
    assert pts[0][0] > pts[-1][0]
    with pytest.raises(ValueError):
        s.trace_streaklines("u", [[0, 1, 0]], 0.1, observe_time=0.0, document="flow")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series_session()
    dock = StreamlineDock(win)
    dock.start.setText("0 1")
    dock.end.setText("0 1")
    dock.count.setValue(2)
    dock.step.setValue(0.1)
    assert dock.trace_streaklines() is not None
    assert "2 streakline(s)" in dock.status.text()
    dock.observe.setText("zz")
    assert dock.trace_streaklines() is None
    assert "Cannot trace streaklines" in dock.status.text()


def test_seed_placement_from_the_viewport(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow(), "flow")
    dock = StreamlineDock(win)
    assert dock.use_picked(dock.start) is None
    assert "Click a point" in dock.status.text()
    assert dock.preview_seeds() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    win.scene.last_pick_position = (0.5, 0.25, 0.0)
    assert dock.use_picked(dock.start) == [0.5, 0.25, 0.0]
    assert dock.start.text() == "0.5 0.25 0"
    win.scene.last_pick_position = (0.5, 2.0, 0.0)
    dock.use_picked(dock.end)
    dock.count.setValue(3)
    seeds = dock.preview_seeds()
    assert seeds.shape == (3, 3) and seeds[1].tolist() == pytest.approx([0.5, 1.125, 0])
    assert len(win.scene._overlay_actors) >= 1
    dock.start.setText("q")
    assert dock.preview_seeds() is None and "Cannot preview" in dock.status.text()


def test_ring_and_patch_seeds(qtbot):
    from meshioplusplus_gui.streamlines import seeds_on_patch, seeds_on_ring
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    ring = seeds_on_ring([1, 2, 3], [0, 0, 5], 2.0, 8)
    assert ring.shape == (8, 3)
    assert np.linalg.norm(ring - [1, 2, 3], axis=1) == pytest.approx(2.0)
    assert ring[:, 2] == pytest.approx(3.0)
    tilted = seeds_on_ring([0, 0, 0], [1, 1, 0], 1.0, 6)
    assert tilted @ np.array([1, 1, 0]) == pytest.approx(np.zeros(6), abs=1e-12)
    with pytest.raises(ValueError):
        seeds_on_ring([0, 0, 0], [0, 0, 0], 1.0, 4)
    patch = seeds_on_patch([0, 0, 1], [2, 4, 1], 3)
    assert patch.shape == (9, 3) and patch[:, 2] == pytest.approx(1.0)
    assert patch[0].tolist() == [0, 0, 1] and patch[-1].tolist() == [2, 4, 1]
    with pytest.raises(ValueError):
        seeds_on_patch([0, 0, 0], [1, 0, 0], 3)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow(), "flow")
    dock = StreamlineDock(win)
    dock.start.setText("1 1 0")
    dock.end.setText("1 1 1")
    dock.count.setValue(4)
    dock.shape.setCurrentText("ring")
    assert dock.seed_points().shape == (4, 3)
    dock.end.setText("3 2 0")
    dock.shape.setCurrentText("patch")
    assert dock.seed_points().shape == (16, 3)
    doc = dock.trace()
    assert doc is not None and "16 streamline(s)" in dock.status.text()


def test_trajectory_table_and_groups(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.streamlines import (
        group_trajectories,
        split_lines,
        trajectory_stats,
    )
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    cells = [[0, 1], [1, 2], [3, 4]]
    assert split_lines(cells) == [[0, 1, 2], [3, 4]]
    pts = np.array([[0, 0, 0], [1, 0, 0], [3, 0, 0], [0, 1, 0], [0, 2, 0.0]])
    rows = trajectory_stats(pts, cells, ["left domain", "stagnation"], np.arange(5.0))
    assert [r["length"] for r in rows] == [3.0, 1.0]
    assert [r["duration"] for r in rows] == [2.0, 1.0]
    assert group_trajectories(rows) == {"left domain": [0], "stagnation": [1]}
    assert trajectory_stats(pts, cells, ["x"])[0]["reason"] is None
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series_session()
    win.scene = Scene(win.session)
    dock = StreamlineDock(win)
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.step.setValue(0.5)
    dock.trace_pathlines()
    assert dock.table.rowCount() == 5
    assert dock.table.item(0, 3).text() != ""  # a pathline has a duration
    assert sum(len(v) for v in dock.groups().values()) == 5
    line = dock.highlight(2)
    assert len(line) >= 2 and len(win.scene._overlay_actors) >= 1
    assert dock.highlight(99) is None


def test_group_lines_by_exit_patch(qtbot):
    from meshioplusplus_gui.streamlines import exit_patches, patch_centres
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    flow = _flow()
    tris = flow.cells[0].data
    cx = flow.points[tris].mean(axis=1)[:, 0]
    flow.cell_sets = {
        "inlet": [np.flatnonzero(cx < 1.0)],
        "outlet": [np.flatnonzero(cx > 3.0)],
    }
    patches = patch_centres(flow)
    assert sorted(patches) == ["inlet", "outlet"]
    assert all(c[:, 0].max() < 1.0 for c in [patches["inlet"]])
    ends = [[4.0, 1.0, 0.0], [0.1, 1.0, 0.0], [2.0, 1.0, 0.0]]
    got = exit_patches(ends, patches)
    assert [g[0] for g in got] == ["outlet", "inlet", "inlet"]
    near = exit_patches(ends, patches, within=0.5)
    assert near[0][0] == "outlet" and near[2][0] == "none"
    assert exit_patches([[0, 0, 0]], {}) == [("none", float("inf"))]
    only = patch_centres(flow, ["outlet", "missing"])
    assert list(only) == ["outlet"]
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(flow, "flow")
    dock = StreamlineDock(win)
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.count.setValue(3)
    dock.step.setValue(0.5)
    assert dock.group_by_exit_patch() == {}
    assert dock.trace() is not None
    groups = dock.group_by_exit_patch(source="flow")
    assert groups and sum(len(v) for v in groups.values()) == 3
    assert set(groups) <= {"inlet", "outlet", "none"}
    assert "->" in dock.table.item(0, 4).text()
    plain = Session()
    plain.add(_flow(), "p")
    win2 = QMainWindow()
    qtbot.addWidget(win2)
    win2.session = plain
    d2 = StreamlineDock(win2)
    d2.rows = [dict(index=0, end=[0, 0, 0], reason=None)]
    d2.table.setRowCount(1)
    assert d2.group_by_exit_patch() == {}
    assert "no named boundary patch" in d2.status.text()


def test_tubes_coloured_by_speed(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow(), "flow")
    dock = StreamlineDock(win)
    assert dock.show_tubes() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    assert dock.show_tubes() is None and "Trace some lines" in dock.status.text()
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.count.setValue(2)
    dock.step.setValue(0.5)
    dock.trace()
    n = dock.show_tubes()
    assert n > 0 and "coloured by speed" in dock.status.text()
    assert len(win.scene._tube_actors) == 1
    dock.tube_colour.setCurrentText("time")
    assert dock.show_tubes() is None and "no 'time'" in dock.status.text()
    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0.0]])
    assert win.scene.show_tubes(pts, [[0, 1], [1, 2]], 0.1, [1, 2, 3]) == 2
    assert len(win.scene._tube_actors) == 1  # the earlier tubes were replaced
    with pytest.raises(ValueError):
        win.scene.show_tubes(pts, [[0, 1]], 0.0)
    with pytest.raises(ValueError):
        win.scene.show_tubes(pts, [[0, 5]], 0.1)
    with pytest.raises(ValueError):
        win.scene.show_tubes(pts, [[0, 1]], 0.1, [1, 2])
    assert win.scene.show_tubes(None) == 0 and not win.scene._tube_actors


def test_grid_seeds_and_clipping(qtbot):
    from meshioplusplus_gui.streamlines import clip_seeds, seeds_in_grid
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    grid = seeds_in_grid([0, 0, 0], [1, 2, 3], 3)
    assert grid.shape == (27, 3) and grid[0].tolist() == [0, 0, 0]
    assert grid[-1].tolist() == [1, 2, 3]
    assert seeds_in_grid([0, 0, 1], [1, 1, 1], 2).shape == (4, 3)
    with pytest.raises(ValueError):
        seeds_in_grid([0, 0, 0], [1, 1, 1], 0)
    pts = np.array([[x, y, 0.0] for x in range(5) for y in range(3)])
    seeds = np.array([[1, 1, 0], [1, 1, 5], [20, 20, 0], [1.2, 1.1, 0.1]])
    kept, mask = clip_seeds(seeds, pts)
    assert mask.tolist() == [True, False, False, True] and len(kept) == 2
    assert len(clip_seeds(seeds, pts, within=100.0)[0]) == 4
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow(), "flow")
    dock = StreamlineDock(win)
    dock.start.setText("-5 -5 0")
    dock.end.setText("5 5 0")
    dock.shape.setCurrentText("grid")
    dock.count.setValue(5)
    assert len(dock.seed_points()) == 25
    dock.clip.setChecked(True)
    clipped = dock.seed_points()
    assert 0 < len(clipped) < 25
    dock.start.setText("50 50 0")
    dock.end.setText("60 60 0")
    with pytest.raises(ValueError):
        dock.seed_points()
    assert dock.trace() is None and "clipped away" in dock.status.text()


def test_vortex_fields_of_a_solid_body_rotation(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    cube = mio.box(dims=(4, 4, 4), cell_type="tetra")
    p = cube.points
    cube.point_data["u"] = np.column_stack([-p[:, 1], p[:, 0], np.zeros(len(p))])
    s = Session()
    s.add(cube, "cube")
    rep = s.add_vortex_fields("u")
    assert rep["arrays"] == ["u:vorticity_magnitude", "u:q_criterion", "u:lambda2"]
    pd = s.documents["cube"].mesh.point_data
    assert pd["u:vorticity_magnitude"] == pytest.approx(2.0)  # curl = 2 omega
    assert pd["u:q_criterion"] == pytest.approx(1.0)  # 0.5 * |W|^2 = omega^2
    assert (pd["u:lambda2"] < 0).all()
    s.undo()
    assert "u:q_criterion" not in s.documents["cube"].mesh.point_data
    with pytest.raises(KeyError):
        s.add_vortex_fields("missing")
    cube.point_data["scalar"] = p[:, 0].copy()
    s.add(cube, "c2")
    with pytest.raises(ValueError):
        s.add_vortex_fields("scalar")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = StreamlineDock(win)
    assert dock.add_vortex() is None and "No vector" in dock.status.text()
    win.session.add(cube, "c3")
    dock.refresh()
    dock.field.setCurrentText("u")
    dock.vortex_method.setCurrentText("least-squares")
    out = dock.add_vortex()
    assert out["method"] == "least-squares" and "least-squares" in dock.status.text()


def test_arrows_at_physical_distances(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.streamlines import arrow_marks
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [5, 5, 5], [5, 6, 5.0]])
    cells = [[0, 1], [1, 2], [3, 4]]
    verts, segs, tips = arrow_marks(pts, cells, 0.75)
    assert tips[:2, 0].tolist() == pytest.approx([0.75, 1.5])  # line one
    assert len(tips) == 2 + 1 and tips[2].tolist() == pytest.approx([5, 5.75, 5])
    assert len(verts) == 3 * len(tips) and len(segs) == 2 * len(tips)
    # The barbs sit behind the tip, along the line.
    assert (verts[0][0] < tips[0][0]) and (verts[2][0] < tips[0][0])
    assert verts[0].tolist() != verts[2].tolist()
    with pytest.raises(ValueError):
        arrow_marks(pts, cells, 0.0)
    assert len(arrow_marks(pts, cells, 50.0)[2]) == 0
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series_session()
    dock = StreamlineDock(win)
    assert dock.show_arrows() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    assert dock.show_arrows() is None and "Trace some lines" in dock.status.text()
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.count.setValue(2)
    dock.step.setValue(0.25)
    dock.trace_pathlines()
    dock.arrow_spacing.setValue(0.3)
    n = dock.show_arrows()
    assert n >= 2 and f"{n} arrow(s)" in dock.status.text()
    assert len(win.scene._overlay_actors) == 1
    dock.arrow_spacing.setValue(1000.0)
    assert dock.show_arrows() == 0 and "shorter than" in dock.status.text()


def test_ribbon_mesh_is_flat_and_follows_the_hint():
    from meshioplusplus_gui.streamlines import ribbon_mesh

    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 1, 0.0]])
    cells = [[0, 1], [1, 2], [2, 3]]
    verts, tris, src = ribbon_mesh(pts, cells, 0.4)
    assert len(verts) == 8 and len(tris) == 6 and src[:2] == [0, 0]
    # Each pair of corners is 0.4 apart and square to the line.
    gap = verts[1::2] - verts[::2]
    assert np.linalg.norm(gap, axis=1) == pytest.approx(0.4)
    assert abs(gap[0] @ np.array([1.0, 0, 0])) < 1e-9
    # A hint along z keeps the strip's side perpendicular to it (in the xy plane).
    hint = np.tile([0.0, 0.0, 1.0], (4, 1))
    _, _, _ = ribbon_mesh(pts, cells, 0.4, hint=hint)
    v2, _, _ = ribbon_mesh(pts, cells, 0.4, hint=hint)
    assert np.allclose((v2[1::2] - v2[::2])[:, 2], 0.0)
    with pytest.raises(ValueError):
        ribbon_mesh(pts, cells, 0.0)
    with pytest.raises(ValueError):
        ribbon_mesh(pts, cells, 1.0, hint=hint[:2])
    assert len(ribbon_mesh(pts, [], 1.0)[1]) == 0


def test_dock_adds_ribbons(qtbot):
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series_session()
    dock = StreamlineDock(win)
    assert dock.make_ribbons() is None and "Trace some lines" in dock.status.text()
    dock.start.setText("0 0")
    dock.end.setText("0 2")
    dock.count.setValue(2)
    dock.step.setValue(0.25)
    dock.trace_pathlines()
    n = dock.make_ribbons()
    assert n > 0 and "ribbon triangle" in dock.status.text()
    doc = win.session.documents["ribbons"]
    assert len(doc.mesh.cells[0].data) == n and "time" in doc.mesh.point_data


def test_clip_seeds_to_a_box_or_a_region(qtbot):
    from meshioplusplus_gui.streamlines import clip_seeds_to_box, clip_seeds_to_region
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    seeds = np.array([[0.5, 0.5, 0], [3, 3, 0], [0, 0, 0.0]])
    kept, mask = clip_seeds_to_box(seeds, [1, 1, 1], [-1, -1, -1])
    assert mask.tolist() == [True, False, True] and len(kept) == 2
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [9, 9, 9], [9, 8, 9], [8, 9, 9.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2], [3, 4, 5]]))],
        cell_sets={"Near": [np.array([0])]},
    )
    _, mask = clip_seeds_to_region(
        np.array([[0.2, 0.2, 0], [9, 9, 9.0]]), mesh, "Near", within=1.0
    )
    assert mask.tolist() == [True, False]
    with pytest.raises(ValueError):
        clip_seeds_to_region(seeds, mesh, "Nope")
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mesh, "m")
    dock = StreamlineDock(win)
    dock.start.setText("-1 0 0")
    dock.end.setText("10 0 0")
    dock.count.setValue(12)
    assert len(dock.seed_points()) == 12
    dock.clip_to.setText("box 0 -1 -1 5 1 1")
    assert 0 < len(dock.seed_points()) < 12
    dock.clip_to.setText("box 1 2")
    with pytest.raises(ValueError):
        dock.seed_points()
    dock.clip_to.setText("Near")
    assert len(dock.seed_points()) < 12


def _flow_dock(qtbot, session):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.streamline_dock import StreamlineDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = session
    win.scene = Scene(session)
    return StreamlineDock(win)


def test_coarse_preview_limits_lattice_before_tracing(qtbot):
    session = Session()
    session.add(_flow(), "flow")
    dock = _flow_dock(qtbot, session)
    dock.count.setValue(500)
    dock.end.setText("2 2 1")
    dock.shape.setCurrentText("grid")
    dock.clip_to.setText("box 0 0 0 2 2 0")
    assert len(dock.preview_seeds()) == 16
    assert "6 steady tracks" in dock.status.text()
    assert dock.count.value() == 500
    assert list(session.documents) == ["flow"]
    dock.count.setValue(10)
    assert len(dock.seed_points()) == 100
    dock.clip_to.setText("box 5 5 5 6 6 6")
    assert dock.preview_seeds() is None
    assert not dock.window.scene._overlay_actors


def test_inspect_samples_after_a_seed_cannot_move(qtbot):
    flow = _flow()
    flow.cell_sets = {"inlet": [np.array([0])]}
    session = Session()
    session.add(flow, "flow")
    dock = _flow_dock(qtbot, session)
    dock.scalar.setCurrentText("p")
    dock.start.setText("4 1")
    dock.end.setText("0 1")
    dock.count.setValue(2)
    dock.step.setValue(1)
    dock.max_steps.setValue(3)
    doc = dock.trace()
    assert dock.groups() == {"max_steps": [0]}
    assert "seeds without a track: 1" in dock.status.text()
    assert dock.rows[0]["duration"] == pytest.approx(3)
    assert np.all(doc.mesh.point_data["seed_id"] == 1)
    assert doc.mesh.point_data["sample:p"] == pytest.approx([0, 1, 2, 3])
    dock.table.selectRow(0)
    dock.sample_index.setValue(3)
    assert "sample:p = 2" in dock.sample_label.text()
    assert "residence_time = 2" in dock.sample_label.text()
    dock.exit_distance.setValue(0.5)
    dock.exit_button.click()
    assert dock.rows[0]["patch"] == "trapped"
    assert dock.mark_ends() == 1
    assert dock.window.scene.overlay_handles[0] == pytest.approx([3, 1, 0])
    dock.tube_colour.setCurrentText("sample:p")
    assert dock.show_tubes() == 3
    assert dock.make_ribbons() > 0
    assert session.document().view.color_by == "point:sample:p"


class _ScalarSeries(_Series):
    def __getitem__(self, i):
        t, mesh = super().__getitem__(i)
        mesh.point_data["p"] = mesh.points[:, 0] * 0 + 10 * t
        return t, mesh


def test_transient_sample_times_and_reverse_releases(qtbot):
    session = _series_session()
    source = session.document()
    source.series = _ScalarSeries(source.mesh)
    dock = _flow_dock(qtbot, session)
    dock.count.setValue(1)
    dock.scalar.setCurrentText("p")
    dock.release.setText("0.25")
    dock.observe.setText("1.1")
    dock.step.setValue(0.5)
    dock.max_steps.setValue(2)
    doc = dock.trace_pathlines()
    data = doc.mesh.point_data
    assert data["time"] == pytest.approx([0.25, 0.75, 1.1])
    assert data["sample:p"] == pytest.approx(10 * data["time"])
    assert data["speed"] == pytest.approx(1 + data["time"])
    assert dock.groups() == {"end time": [0]}
    session.activate("flow")
    dock.backward.setChecked(True)
    dock.start.setText("4 1")
    dock.release.setText("1.5")
    dock.observe.setText("0.5")
    dock.releases.setValue(4)
    streak = dock.trace_streaklines()
    values = streak.mesh.point_data
    assert values["release_time"] == pytest.approx([1.5, 1.25, 1, 0.75])
    assert values["sample:p"] == pytest.approx(5)
    assert values["residence_time"] == pytest.approx([1, 0.75, 0.5, 0.25])
    assert dock.lines_doc == streak.name
    assert dock.group_by_exit_patch() == {}
    session.activate("flow")
    dock.observe.setText("1.7")
    assert dock.trace_pathlines() is None
    assert "direction" in dock.status.text()
    assert dock.lines_doc == streak.name


def test_pathlines_require_fixed_positions_and_valid_intervals():
    session = _series_session()
    for stop in (-1, 0, 3, np.nan):
        with pytest.raises(ValueError):
            session.trace_pathlines("u", [[0, 0, 0]], 0.3, stop_time=stop)

    class Moving(_Series):
        def __getitem__(self, i):
            t, mesh = super().__getitem__(i)
            mesh.points[:, 0] += i
            return t, mesh

    session.document().series = Moving(_flow())
    with pytest.raises(ValueError, match="node positions"):
        session.trace_pathlines("u", [[0, 0, 0]], 0.25)
