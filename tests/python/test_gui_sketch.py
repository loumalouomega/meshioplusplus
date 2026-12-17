"""Parametric sketch text, solving and the sketch dock."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import sketch_script as ss  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402

PTS = "0 0\n3 0.2\n3.5 2\n0 2"
CON = "fix 0\nhorizontal 0 1\nvertical 1 2\nhorizontal 2 3\ndistance 0 1 w\ndistance 1 2 h"


def test_parameters_resolve_in_order():
    assert ss.parse_parameters("h = w / 2  # half\nw = 4") == {"w": 4.0, "h": 2.0}
    with pytest.raises(ValueError):
        ss.parse_parameters("a = b\nb = a")
    with pytest.raises(ValueError):
        ss.parse_parameters("no equals")


def test_rectangle_solves_to_parameters():
    sk = ss.build(PTS, CON, "w = 4\nh = w / 2")
    rep = sk.solve()
    assert rep["converged"]
    assert sk.points[2] == pytest.approx([4.0, 2.0], abs=1e-6)
    assert sk.points[3] == pytest.approx([0.0, 2.0], abs=1e-6)
    assert sk.conflicting() == []


def test_bad_constraints_are_named():
    for text in ("bogus 0 1", "distance 0 1", "fix 9", "horizontal a 1"):
        with pytest.raises(ValueError):
            ss.build(PTS, text, "")


def test_dock_solves_and_creates(qtbot):
    from meshioplusplus_gui.ui.sketch_dock import SketchDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SketchDock(win)
    assert dock.create() is None and "Solve" in dock.status.text()
    rep = dock.solve()
    assert rep["converged"] and "Solved" in dock.status.text()
    doc = dock.create()
    pts = np.asarray(doc.mesh.points)
    assert pts.shape == (4, 3) and pts[2] == pytest.approx([4.0, 2.0, 0.0], abs=1e-6)
    dock.constraints.setPlainText("bogus")
    assert dock.solve() is None and "Invalid sketch" in dock.status.text()


def test_arc_passes_through_its_points():
    pts = ss.arc_points([1, 0], [0, 1], [-1, 0], segments=8)
    assert (
        len(pts) == 9
        and pts[0] == pytest.approx([1, 0])
        and pts[-1] == pytest.approx([-1, 0])
    )
    assert np.linalg.norm(pts, axis=1) == pytest.approx([1.0] * 9)
    assert pts[4] == pytest.approx([0, 1], abs=1e-12)
    # the other way round the circle when the middle point is on that side
    low = ss.arc_points([1, 0], [0, -1], [-1, 0], segments=8)
    assert low[4] == pytest.approx([0, -1], abs=1e-12)
    # a short arc does not take the long way
    short = ss.arc_points(
        [1, 0], [np.cos(0.1), np.sin(0.1)], [np.cos(0.2), np.sin(0.2)], 4
    )
    assert short[:, 1].max() == pytest.approx(np.sin(0.2))
    with pytest.raises(ValueError, match="collinear"):
        ss.arc_points([0, 0], [1, 0], [2, 0])


def test_arc_text_and_geometry():
    assert ss.parse_arcs("arc 0 1 2 # c\n", 3) == [(0, 1, 2)]
    for bad in ("arc 0 1", "line 0 1 2", "arc 0 1 x", "arc 0 1 5", "arc 0 0 1"):
        with pytest.raises(ValueError):
            ss.parse_arcs(bad, 3)
    pts = np.array([[1.0, 0], [0, 1.0], [-1.0, 0]])
    world, cells = ss.to_geometry(pts, [(0, 1, 2)], segments=4, closed=False)
    assert len(world) == 3 + 5 and len(cells) == 2 + 4
    assert cells.max() == len(world) - 1


def test_dock_creates_arcs(qtbot):
    from meshioplusplus_gui.ui.sketch_dock import SketchDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SketchDock(win)
    dock.points.setPlainText("1 0\n0 1\n-1 0")
    dock.constraints.setPlainText("fix 0")
    dock.solve()
    dock.arcs.setPlainText("arc 0 1 9")
    assert dock.create() is None and "Cannot create" in dock.status.text()
    dock.arcs.setPlainText("arc 0 1 2")
    doc = dock.create()
    assert len(doc.mesh.points) == 3 + 17 and len(doc.mesh.cells[0].data) == 3 + 16


def test_preview_in_the_viewport(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.sketch_dock import SketchDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SketchDock(win)
    assert dock.preview() is None and "Solve" in dock.status.text()
    dock.solve()
    assert dock.preview() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    updates = []
    win.scene.overlay_changed = lambda: updates.append(len(win.scene._overlay_actors))
    assert dock.preview() == 4
    assert len(win.scene._overlay_actors) == 1
    dock.clear_preview()
    assert win.scene._overlay_actors == []
    assert updates == [1, 0]
    import numpy as np
    import pytest

    with pytest.raises(ValueError):
        win.scene.show_overlay_lines(np.zeros((2, 2)), [[0, 1]])
    with pytest.raises(ValueError):
        win.scene.show_overlay_lines(np.zeros((2, 3)), [[0, 5]])


def test_parallel_equal_coincident_and_arc_radius():
    from meshioplusplus_gui import sketch_script as ss

    sk = ss.build(
        "0 0\n4 0.3\n0 2\n3 2.4\n5 5\n0.1 -0.1",
        "fix 0\nfix 1\nfix 2\nparallel 0 1 2 3\nequal 0 1 2 3\ncoincident 5 0",
    )
    rep = sk.solve()
    assert rep["converged"]
    p = sk.points
    assert (p[1] - p[0])[0] * (p[3] - p[2])[1] - (p[1] - p[0])[1] * (p[3] - p[2])[
        0
    ] == pytest.approx(0, abs=1e-8)
    assert np.linalg.norm(p[3] - p[2]) == pytest.approx(np.linalg.norm(p[1] - p[0]))
    assert p[5] == pytest.approx(p[0], abs=1e-8)
    arc = ss.build("1 0\n0 1.2\n-1 0", "fix 0\nfix 2\nradius 0 1 2 2")
    assert arc.solve()["converged"]
    q = arc.points
    # the circle through the three points has radius 2
    a, b, c = (np.linalg.norm(q[i] - q[j]) for i, j in ((0, 1), (1, 2), (2, 0)))
    area2 = abs(
        (q[1] - q[0])[0] * (q[2] - q[0])[1] - (q[1] - q[0])[1] * (q[2] - q[0])[0]
    )
    assert a * b * c / (2 * area2) == pytest.approx(2.0, abs=1e-6)
    line = ss.build("0 0\n1 0\n2 0", "fix 0\nfix 1\nfix 2\nradius 0 1 2 1")
    line.solve()
    assert line.conflicting()
    for bad in ("radius 0 1 2", "parallel 0 1 2", "equal 0 1"):
        with pytest.raises(ValueError):
            ss.build("0 0\n1 0\n2 0\n3 0", bad)


def test_tangent_line_touches_the_arc():
    from meshioplusplus_gui import constraint_solver as cs
    from meshioplusplus_gui import sketch_script as ss

    # arc through (1,0), (0,1), (-1,0) is the unit circle; the line starts
    # above it and the solver lowers the line's endpoints to touch it
    sk = ss.build(
        "1 0\n0 1\n-1 0\n-1 1.4\n1 1.3",
        "fix 0\nfix 1\nfix 2\nfix 3\ntangent 3 4 0 1 2",
    )
    assert sk.solve()["converged"]
    centre, radius = cs._circle(*sk.points[:3])
    a, b = sk.points[3], sk.points[4]
    d = b - a
    gap = abs(d[0] * (centre - a)[1] - d[1] * (centre - a)[0]) / np.linalg.norm(d)
    assert radius == pytest.approx(1.0) and gap == pytest.approx(radius, abs=1e-7)
    assert cs._circle(np.zeros(2), np.ones(2), 2 * np.ones(2)) is None
    for bad in ("tangent 0 1 2 3", "tangent 0 1 2 3 4 5"):
        with pytest.raises(ValueError):
            ss.build("0 0\n1 0\n2 0\n3 0\n4 0", bad)


def test_sketch_point_from_a_click(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.sketch_dock import SketchDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.scene = SimpleNamespace(last_pick_position=None)
    dock = SketchDock(win)
    assert dock.append_picked() is None and "Click a point" in dock.status.text()
    win.scene.last_pick_position = (2.0, 3.0, 0.0)
    n = len(dock.points.toPlainText().splitlines())
    xy = dock.append_picked()
    assert len(dock.points.toPlainText().splitlines()) == n + 1
    assert sorted(abs(c) for c in xy) == pytest.approx([2.0, 3.0])
    dock.normal.setText("0 0 0")
    assert dock.append_picked() is None and "Cannot use" in dock.status.text()
