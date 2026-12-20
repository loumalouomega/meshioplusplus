"""Probing a point field along a path."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _mesh():
    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0.0]])
    tri = np.array([[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]])
    m = mio.Mesh(pts, [("triangle", tri)])
    m.point_data["x"] = pts[:, 0].copy()
    m.point_data["vec"] = pts.copy()
    return m


def test_probe_hits_node_values_exactly():
    s = Session()
    s.add(_mesh(), "m")
    r = s.probe_path([[0, 0, 0], [2, 0, 0]], "x", samples=3)
    assert r["s"] == pytest.approx([0, 1, 2]) and r["length"] == pytest.approx(2)
    assert r["value"] == pytest.approx([0, 1, 2])
    assert r["distance"] == pytest.approx([0, 0, 0])
    far = s.probe_path([[0, 0, 0], [0, 0, 5]], "x", samples=3)
    assert far["distance"].max() == pytest.approx(5.0)
    for args, exc in (
        (([[0, 0, 0], [1, 0, 0]], "nope"), KeyError),
        (([[0, 0, 0], [1, 0, 0]], "vec"), ValueError),
        (([[0, 0, 0]], "x"), ValueError),
        (([[0, 0, 0], [1, 0, 0]], "x", 1), ValueError),
    ):
        with pytest.raises(exc):
            s.probe_path(*args)


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = ProbeDock(win)
    assert dock.probe() is None and "No scalar" in dock.status.text()
    assert dock.export() is None and "Probe a path" in dock.status.text()
    win.session.add(_mesh(), "m")
    assert dock.refresh() == ["x"]
    dock.vertices.setPlainText("0 0\n2 0")
    r = dock.probe()
    assert r["value"][-1] == pytest.approx(2.0) and "length 2" in dock.status.text()
    dock.plot.grab()
    assert dock.export() is None and "output file" in dock.status.text()
    dock.path.setText(str(tmp_path / "p.csv"))
    lines = dock.export().read_text().splitlines()
    assert lines[0].startswith("s,x,y,z,value,distance_to_node,corner,reason")
    assert lines[0].endswith("owner_nodes,weights")
    first = lines[1].split(",")
    assert len(first) == 10 and first[7] in ("on node", "interpolated")
    assert len(first[8].split()) == len(first[9].split())
    assert sum(float(w) for w in first[9].split()) == pytest.approx(1.0)
    dock.vertices.setPlainText("1 2 3 4")
    assert dock.probe() is None and "Cannot probe" in dock.status.text()


def test_pick_and_show_path(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = ProbeDock(win)
    assert dock.append_picked() is None and "Click a point" in dock.status.text()
    assert dock.show_path() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    assert dock.append_picked() is None
    win.scene.last_pick_position = (0.5, 0.25, 0.0)
    assert dock.append_picked() == [0.5, 0.25, 0.0]
    assert dock.vertices.toPlainText().splitlines()[-1] == "0.5 0.25 0"
    assert dock.show_path() == 2 and len(win.scene._overlay_actors) == 1
    dock.vertices.setPlainText("0 0 0")
    assert dock.show_path() == 0 and win.scene._overlay_actors == []


def test_moving_probe(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = Scene(win.session)
    win.session.add(_mesh(), "m")
    dock = ProbeDock(win)
    assert dock.move_probe(0.5) is None and "Probe a path first" in dock.status.text()
    dock.vertices.setPlainText("0 0 0\n2 0 0")
    dock.samples.setValue(5)
    dock.field.setCurrentText("x")
    dock.probe()
    assert dock.result["points"][-1] == pytest.approx([2, 0, 0])
    mid = dock.move_probe(0.5)
    assert mid["index"] == 2 and mid["value"] == pytest.approx(1.0)
    assert "x = 1" in dock.status.text() and len(win.scene._overlay_actors) == 1
    assert dock.move_probe(7)["index"] == 4
    dock.position.setValue(500)
    assert dock.status.text().startswith("s = 1:")
    dock.position.setValue(0)
    assert dock.status.text().startswith("s = 0:")


class _Steps:
    """Three steps: nodes drift right by 0.5 per step; the field is x*time."""

    times = [0.0, 1.0, 2.0]

    def __init__(self, base):
        self.base = base

    def __len__(self):
        return 3

    def __getitem__(self, i):
        pts = self.base.points + np.array([0.5 * i, 0, 0])
        m = mio.Mesh(pts, self.base.cells)
        m.point_data["f"] = pts[:, 0] * self.times[i]
        m.point_data["u"] = np.tile([0.5 * i, 0.0, 0.0], (len(pts), 1))
        return self.times[i], m


def _series():
    s = Session()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    doc = s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "m")
    doc.series = _Steps(doc.mesh)
    doc.mesh = doc.series[0][1]
    return s


def test_probe_over_time_fixed_and_material():
    s = _series()
    mat = s.probe_over_time([1, 0, 0], "f", "material", displacement="u")
    assert mat["node"] == 1 and mat["time"].tolist() == [0.0, 1.0, 2.0]
    # The node's x is 1, 1.5, 2 and the field x * t.
    assert mat["value"].tolist() == pytest.approx([0.0, 1.5, 4.0])
    assert mat["reference"][2][0] == pytest.approx(2.0)
    assert mat["current"][2][0] == pytest.approx(3.0)
    fixed = s.probe_over_time([1, 0, 0], "f", "spatial")
    assert fixed["node"] is None and fixed["reference"][1].tolist() == [1, 0, 0]
    assert fixed["value"].shape == (3,)
    with pytest.raises(ValueError):
        s.probe_over_time([0, 0, 0], "f", "other")
    plain = Session()
    plain.add(mio.Mesh(np.zeros((3, 3)), [("triangle", np.array([[0, 1, 2]]))]), "p")
    with pytest.raises(RuntimeError):
        plain.probe_over_time([0, 0, 0], "f")


def test_probe_dock_history(qtbot):
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = _series()
    dock = ProbeDock(win)
    dock.field.clear()
    assert dock.probe_history() is None and "No scalar" in dock.status.text()
    dock.refresh()
    dock.history_point.setText("1 0")
    dock.history_mode.setCurrentText("material")
    res = dock.probe_history()
    assert res["node"] == 1 and "at node 1" in dock.status.text()
    dock.history_point.setText("x")
    assert dock.probe_history() is None
    assert "Cannot probe over time" in dock.status.text()


def _flow_mesh():
    xs, ys = np.meshgrid(np.linspace(0, 4, 9), np.linspace(-2, 2, 9))
    pts = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(xs.size)])
    m = mio.Mesh(pts, [("vertex", np.arange(len(pts)).reshape(-1, 1))])
    m.point_data["u"] = np.column_stack(
        [pts[:, 1] + 3.0, np.ones(len(pts)), np.zeros(len(pts))]
    )
    m.point_data["p"] = pts[:, 1].copy()
    return m


def test_gauges_offset_the_path_and_project_vectors():
    from meshioplusplus_gui.paths import offset_points, project, tangents

    t = tangents([[0, 0, 0], [1, 0, 0], [1, 1, 0]])
    assert t[0].tolist() == pytest.approx([1, 0, 0])
    assert t[1].tolist() == pytest.approx([0.7071068, 0.7071068, 0], abs=1e-6)
    assert t[2].tolist() == pytest.approx([0, 1, 0])
    up = offset_points([[0, 0, 0], [1, 0, 0]], 0.5)
    assert up[0].tolist() == pytest.approx([0, 0.5, 0])
    assert offset_points([[0, 0, 0], [0, 0, 1]], 2.0)[0].tolist() == [2, 0, 0]
    assert offset_points([[0, 0, 0], [1, 0, 0]], 1.0, [0, 0, 5])[0][2] == 1.0
    with pytest.raises(ValueError):
        offset_points([[0, 0, 0], [1, 0, 0]], 1.0, [0, 0, 0])
    v = np.array([[2.0, 3.0, 0.0]])
    tan = np.array([[1.0, 0.0, 0.0]])
    assert project(v, tan)[0] == 2.0 and project(v, tan, "normal")[0] == 3.0
    assert project(v, tan, "magnitude")[0] == pytest.approx(13**0.5)
    assert project(v, tan, "normal", [0, -1, 0])[0] == -3.0
    with pytest.raises(ValueError):
        project(v, tan, "bogus")
    s = Session()
    s.add(_flow_mesh(), "flow")
    path = [[0.5, 0.0, 0.0], [3.5, 0.0, 0.0]]
    tang = s.probe_path_vector(path, "u", "tangent", samples=5)
    # u_x = y + 3 = 3 on y = 0; inverse-distance sampling is exact on nodes
    assert tang["value"] == pytest.approx(3.0, abs=0.2)
    norm = s.probe_path_vector(path, "u", "normal", samples=5)
    assert norm["value"] == pytest.approx(1.0)
    back = s.probe_path_vector(path[::-1], "u", "tangent", samples=5)
    assert back["value"] == pytest.approx(-3.0, abs=0.2)
    with pytest.raises(ValueError):
        s.probe_path_vector(path, "u", "x", samples=5)
    s.add(_flow_mesh(), "g")
    s.active = "g"
    with pytest.raises(ValueError):
        s.probe_path_vector(path, "u", samples=1)
    out = s.probe_gauges(path, "p", [0.0, 1.0], normal=[0, 1, 0], samples=4)
    assert out["gauges"][1]["value"].mean() > out["gauges"][0]["value"].mean()
    assert out["offsets"] == [0.0, 1.0] and len(out["gauges"]) == 2
    with pytest.raises(ValueError):
        s.probe_gauges(path, "p", [], samples=4)


def test_dock_gauges_and_vector(qtbot):
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = ProbeDock(win)
    dock.field.clear()
    assert dock.probe_gauges() is None and "No scalar" in dock.status.text()
    assert dock.probe_vector() is None and "No vector" in dock.status.text()
    win.session.add(_flow_mesh(), "flow")
    dock.refresh()
    assert dock.vector_field.currentText() == "u"
    dock.vertices.setPlainText("0.5 0 0\n3.5 0 0")
    dock.offsets.setText("0 1 -1")
    res = dock.probe_gauges()
    assert len(res["gauges"]) == 3 and "3 gauge(s)" in dock.status.text()
    assert len(dock.plot.curves) == 3
    dock.component.setCurrentText("normal")
    out = dock.probe_vector()
    assert out["value"] == pytest.approx(1.0) and "normal" in dock.status.text()
    dock.offsets.setText("a")
    assert (
        dock.probe_gauges() is None and "Cannot probe the gauges" in dock.status.text()
    )


def test_sampling_modes_and_exact_corners():
    from meshioplusplus_gui.paths import Path, sample_positions

    path = Path([[0, 0, 0], [2, 0, 0], [2, 1, 0]])  # length 3, corner at s = 2
    s, c = sample_positions(path, "samples", 4)
    assert s.tolist() == pytest.approx([0, 1, 2, 3]) and c.tolist() == [
        True,
        False,
        True,
        True,
    ]
    s, c = sample_positions(path, "spacing", 0.8)
    assert s[-1] == 3.0 and 2.0 not in s.tolist()
    s, c = sample_positions(path, "spacing", 0.8, keep_corners=True)
    assert 2.0 in s.tolist() and c.sum() == 3
    s, c = sample_positions(path, "segment", 2)
    assert s.tolist() == pytest.approx([0, 1, 2, 2.5, 3]) and c.sum() == 3
    for bad in (("samples", 1), ("spacing", 0), ("segment", 0), ("bogus", 3)):
        with pytest.raises(ValueError):
            sample_positions(path, *bad)
    sess = Session()
    sess.add(_flow_mesh(), "flow")
    out = sess.probe_path(
        [[0.5, 0, 0], [2.5, 0, 0], [2.5, 1, 0]],
        "p",
        0.7,
        mode="spacing",
        keep_corners=True,
    )
    assert out["corner"].sum() == 3 and out["s"][-1] == pytest.approx(3.0)
    assert len(out["value"]) == len(out["s"]) == len(out["distance"])
    assert sess.probe_path([[0, 0, 0], [1, 0, 0]], "p", 5)["value"].shape == (5,)


def test_dock_sampling_choices(qtbot):
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow_mesh(), "flow")
    dock = ProbeDock(win)
    dock.vertices.setPlainText("0.5 0 0\n2.5 0 0\n2.5 1 0")
    dock.mode.setCurrentText("spacing")
    dock.spacing.setValue(0.7)
    dock.corners.setChecked(True)
    res = dock.probe()
    assert res["corner"].sum() == 3 and "on a vertex" in dock.status.text()
    dock.mode.setCurrentText("segment")
    dock.samples.setValue(4)
    assert len(dock.probe()["s"]) == 9


def test_probe_reports_owners_weights_and_gap_reasons():
    s = Session()
    s.add(_flow_mesh(), "flow")
    out = s.probe_path(
        [[0.0, -2.0, 0.0], [0.25, -2.0, 0.0], [9.0, -2.0, 0.0]],
        "p",
        0.25,
        mode="spacing",
    )
    assert out["nodes"].shape[0] == len(out["s"]) == len(out["reason"])
    assert out["weights"].sum(axis=1) == pytest.approx(1.0)
    assert out["reason"][0] == "on node"
    assert out["weights"][0].max() == 1.0
    assert "interpolated" in out["reason"]
    far = s.probe_path([[0.0, 0.0, 0.0], [20.0, 0.0, 0.0]], "p", 5)
    assert "outside the mesh bounds" in far["reason"]
    assert far["reason"][0] == "on node"


def test_interval_highlight_follows_the_chart(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow_mesh(), "flow")
    win.scene = Scene(win.session)
    dock = ProbeDock(win)
    assert dock.highlight_interval() is None and "Probe a path" in dock.status.text()
    dock.vertices.setPlainText("0.5 0 0\n2.5 0 0\n2.5 1 0")
    dock.samples.setValue(7)
    dock.probe()
    dock.interval_from.setValue(1.5)
    dock.interval_to.setValue(2.5)
    iv = dock.highlight_interval()
    # The corner at s = 2 lies inside the interval, so it is a vertex of the line.
    assert iv["points"].tolist() == [[2.0, 0, 0], [2.5, 0, 0], [2.5, 0.5, 0]]
    assert iv["samples"] >= 2 and iv["minimum"] <= iv["mean"] <= iv["maximum"]
    assert len(win.scene._overlay_actors) == 1
    dock.interval_from.setValue(2.5)
    dock.interval_to.setValue(2.5)
    assert dock.highlight_interval() is None and "empty" in dock.status.text()


def test_dragging_on_the_chart_picks_the_interval(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow_mesh(), "flow")
    win.scene = Scene(win.session)
    dock = ProbeDock(win)
    dock.vertices.setPlainText("0.5 0 0\n2.5 0 0\n2.5 1 0")
    dock.samples.setValue(7)
    dock.probe()
    plot = dock.plot
    plot.resize(404, 140)
    lo, hi = plot.x_range()
    assert plot.x_at(-50) == lo and plot.x_at(10_000) == hi

    def send(kind, x):
        ev = QMouseEvent(
            kind,
            QPointF(x, 20),
            plot.mapToGlobal(QPointF(x, 20)),
            Qt.LeftButton,
            Qt.LeftButton,
            Qt.NoModifier,
        )
        {
            QEvent.MouseButtonPress: plot.mousePressEvent,
            QEvent.MouseMove: plot.mouseMoveEvent,
            QEvent.MouseButtonRelease: plot.mouseReleaseEvent,
        }[kind](ev)

    a, b = plot.pixel_at(lo + 0.25 * (hi - lo)), plot.pixel_at(lo + 0.75 * (hi - lo))
    send(QEvent.MouseButtonPress, a)
    send(QEvent.MouseMove, b)
    send(QEvent.MouseButtonRelease, b)
    assert dock.interval_from.value() == pytest.approx(lo + 0.25 * (hi - lo), abs=1e-5)
    assert dock.interval_to.value() == pytest.approx(lo + 0.75 * (hi - lo), abs=1e-5)
    assert dock.interval["samples"] >= 2 and plot.selection is not None
    assert len(win.scene._overlay_actors) == 1
    # a click without a drag leaves the interval alone
    before = (dock.interval_from.value(), dock.interval_to.value())
    send(QEvent.MouseButtonPress, 100)
    send(QEvent.MouseButtonRelease, 101)
    assert (dock.interval_from.value(), dock.interval_to.value()) == before


class _Moving:
    """A triangle whose nodes translate by (i, 0, 0) at step i; f = node x."""

    times = [0.0, 1.0, 2.0]

    def __init__(self, base):
        self.base = base

    def __len__(self):
        return 3

    def __getitem__(self, i):
        pts = self.base.points + np.array([float(i), 0, 0])
        m = mio.Mesh(pts, self.base.cells)
        m.point_data["f"] = np.array([0.0, 3.0, 6.0]) * (1 + i)
        m.point_data["u"] = np.tile([float(i), 0.0, 0.0], (3, 1))
        return self.times[i], m


def test_element_probe_keeps_its_barycentric_place():
    from meshioplusplus_gui.paths import locate_in_simplices

    pts = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0.0]])
    tri = np.array([[0, 1, 2]])
    owner, bary = locate_in_simplices(pts, tri, [1, 1, 0])
    assert owner == 0 and bary.tolist() == pytest.approx([1 / 3, 1 / 3, 1 / 3])
    assert locate_in_simplices(pts, tri, [3, 3, 0]) is None
    assert locate_in_simplices(pts, tri, [1, 1, 1]) is None
    tet = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    o, b = locate_in_simplices(tet, np.array([[0, 1, 2, 3]]), [0.25, 0.25, 0.25])
    assert b.tolist() == pytest.approx([0.25] * 4)
    with pytest.raises(ValueError):
        locate_in_simplices(pts, np.array([[0, 1]]), [0, 0, 0])
    s = Session()
    doc = s.add(mio.Mesh(pts, [("triangle", tri)]), "m")
    doc.series = _Moving(doc.mesh)
    doc.mesh = doc.series[0][1]
    res = s.probe_over_time([1, 1, 0], "f", "element", displacement="u")
    # The field scales by (1 + i) and the point's weights are 1/3 each:
    # value = (1 + i) * (0 + 3 + 6) / 3.
    assert res["value"].tolist() == pytest.approx([3.0, 6.0, 9.0])
    assert res["reference"][2].tolist() == pytest.approx([1, 1, 0])
    # At step 2 the nodes sit 2 to the right, plus the displacement field's 2.
    assert res["current"][2].tolist() == pytest.approx([5, 1, 0])
    with pytest.raises(ValueError):
        s.probe_over_time([9, 9, 0], "f", "element")


def test_dock_element_probe(qtbot):
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    pts = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0.0]])
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    doc = win.session.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "m")
    doc.series = _Moving(doc.mesh)
    doc.mesh = doc.series[0][1]
    dock = ProbeDock(win)
    dock.history_point.setText("1 1 0")
    dock.history_mode.setCurrentText("element")
    res = dock.probe_history()
    assert res["value"].tolist() == pytest.approx([3.0, 6.0, 9.0])
    assert "in element 0" in dock.status.text()


def test_circle_through_three_points(qtbot):
    from meshioplusplus_gui.paths import circle_through
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    pts, centre, r = circle_through([1, 0, 0], [0, 1, 0], [-1, 0, 0], 9)
    assert centre.tolist() == pytest.approx([0, 0, 0]) and r == pytest.approx(1.0)
    assert np.linalg.norm(pts, axis=1) == pytest.approx(1.0)
    assert pts[0].tolist() == pytest.approx([1, 0, 0])
    assert pts[-1].tolist() == pytest.approx([-1, 0, 0])
    assert pts[4].tolist() == pytest.approx([0, 1, 0], abs=1e-12)  # passes b
    # The other way round: b below, so the arc goes through y = -1.
    low, _, _ = circle_through([1, 0, 0], [0, -1, 0], [-1, 0, 0], 9)
    assert low[4].tolist() == pytest.approx([0, -1, 0], abs=1e-12)
    full, c3, r3 = circle_through([2, 0, 5], [0, 2, 5], [-2, 0, 5], 5, full=True)
    assert c3.tolist() == pytest.approx([0, 0, 5]) and r3 == pytest.approx(2.0)
    np.testing.assert_array_equal(full[-1], full[0])
    with pytest.raises(ValueError):
        circle_through([0, 0, 0], [1, 0, 0], [2, 0, 0])
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = ProbeDock(win)
    dock.vertices.setPlainText("1 0 0\n0 1 0")
    assert dock.fit_circle() is None and "three vertices" in dock.status.text()
    dock.vertices.setPlainText("1 0 0\n0 1 0\n-1 0 0")
    dock.samples.setValue(9)
    out = dock.fit_circle()
    assert out["radius"] == pytest.approx(1.0)
    assert len(dock._vertices()) == 9 and "radius 1" in dock.status.text()


def test_sampling_by_angle_on_an_arc():
    from meshioplusplus_gui.paths import Path, circle_through, sample_positions

    arc, centre, _ = circle_through([1, 0, 0], [0, 1, 0], [-1, 0, 0], 181)
    path = Path(arc)
    s, c = sample_positions(path, "angle", 30, centre=[0, 0, 0])
    assert len(s) == 7  # 0, 30, ... 180 degrees
    assert s[-1] == pytest.approx(path.length) and s[3] == pytest.approx(
        path.length / 2
    )
    pts = path.at(s)
    ang = np.degrees(np.arctan2(pts[:, 1], pts[:, 0]))
    assert ang == pytest.approx([0, 30, 60, 90, 120, 150, 180], abs=1e-6)
    s2, _ = sample_positions(path, "angle", 50)  # centre defaults to the mean
    assert len(s2) >= 3
    with pytest.raises(ValueError):
        sample_positions(path, "angle", 0)
    with pytest.raises(ValueError):
        sample_positions(Path([[0, 0, 0], [1, 0, 0]]), "angle", 10, centre=[0, 0, 0])
    with pytest.raises(ValueError):
        sample_positions(
            Path([[1, 0, 0], [2, 0, 0], [3, 0, 0]]), "angle", 10, centre=[0, 0, 0]
        )
    sess = Session()
    sess.add(_flow_mesh(), "flow")
    out = sess.probe_path(arc.tolist(), "p", 45, mode="angle", centre=[0, 0, 0])
    assert len(out["s"]) >= 2


def test_dock_angle_sampling(qtbot):
    from meshioplusplus_gui.paths import circle_through
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_flow_mesh(), "flow")
    dock = ProbeDock(win)
    arc, _, _ = circle_through([1, 0, 0], [0, 1, 0], [-1, 0, 0], 91)
    dock.vertices.setPlainText("\n".join(" ".join(map(str, p)) for p in arc))
    dock.mode.setCurrentText("angle")
    dock.spacing.setValue(45.0)
    dock.centre.setText("0 0")
    res = dock.probe()
    assert len(res["s"]) == 5
    dock.centre.setText("1")
    assert dock.probe() is None and "angle centre" in dock.status.text()


def _box_surface():
    pts = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)], float)
    quads = np.array(
        [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ]
    )
    return mio.Mesh(pts, [("quad", quads)])


def test_path_from_a_plane_cut(qtbot):
    from meshioplusplus_gui.paths import chain_segments, plane_cut_paths
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    chain = chain_segments(
        [[[0, 0, 0], [1, 0, 0]], [[2, 0, 0], [1, 0, 0]], [[5, 5, 5], [6, 5, 5]]]
    )
    assert [len(c) for c in chain] == [3, 2]
    assert chain[0][:, 0].tolist() in ([0, 1, 2], [2, 1, 0])
    box = _box_surface()
    rings = box.cells[0].data.tolist()
    cut = plane_cut_paths(box.points, rings, [0, 0, 0.5], [0, 0, 1])
    assert len(cut) == 1 and np.allclose(cut[0][0], cut[0][-1])
    assert cut[0][:, 2] == pytest.approx(0.5) and len(cut[0]) == 5
    assert plane_cut_paths(box.points, rings, [0, 0, 5], [0, 0, 1]) == []
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(box, "box")
    dock = ProbeDock(win)
    line = dock.path_from_cut()
    assert len(line) == 5 and "closed" in dock.status.text()
    assert len(dock._vertices()) == 5
    dock.cut_origin.setText("0 0 9")
    assert dock.path_from_cut() is None and "does not cut" in dock.status.text()
    dock.cut_normal.setText("1 0")
    assert dock.path_from_cut() is None and "Cannot cut" in dock.status.text()


def test_path_along_feature_edges(qtbot):
    from meshioplusplus_gui.paths import feature_edge_paths
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    box = _box_surface()
    rings = box.cells[0].data.tolist()
    lines = feature_edge_paths(box.points, rings, 30.0)
    # A closed box has 12 sharp edges; three meet at each corner, so the
    # chains are broken up at the corners.
    assert sum(len(c) - 1 for c in lines) == 12
    assert all(len(c) >= 2 for c in lines)
    # A flat sheet has no sharp edge inside, only its free boundary.
    sheet = [[0, 1, 3, 2]]
    flat = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    ring = feature_edge_paths(flat, sheet, 30.0)
    assert len(ring) == 1 and np.allclose(ring[0][0], ring[0][-1])
    assert feature_edge_paths(flat, sheet, 30.0, include_boundary=False) == []
    # A coarse angle limit hides the 90-degree box edges.
    assert feature_edge_paths(box.points, rings, 120.0) == []
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(box, "box")
    dock = ProbeDock(win)
    assert len(dock.path_from_features()) >= 2
    assert "sharp edges" in dock.status.text()
    dock.feature_angle.setValue(120.0)
    assert dock.path_from_features() is None and "no sharp edge" in dock.status.text()


def test_drag_path_in_viewport(qtbot, tmp_path, monkeypatch):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui import viewport_drag as vd
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_mesh(), "m")
    win.vtk_widget.GetRenderWindow().SetSize(600, 300)
    camera = win.scene.renderer.GetActiveCamera()
    camera.SetPosition(1, 0.5, 10)
    camera.SetFocalPoint(1, 0.5, 0)
    camera.ParallelProjectionOn()
    camera.SetParallelScale(1.5)

    def cursor(point):
        x, y, _ = vd.to_display(win.scene.renderer, point)
        win.vtk_widget.SetEventInformation(round(x), round(y))

    dock = win.probe_dock
    dock.refresh()
    dock.vertices.setPlainText("0, 0\n\n1 0")
    dock.samples.setValue(3)
    dock.probe()
    win.set_pick_mode("handles")
    cursor([1, 0, 0])
    dock.show_path()
    assert win.scene._overlay_actors[0].GetMapper().GetInput().GetNumberOfVerts() == 2
    win._on_left_press(None, None)
    assert win._source_handle is None
    dock.show()
    win._on_left_press(None, None)
    cursor([2, 0, 0])
    win._on_mouse_move(None, None)
    assert dock._vertices()[1] == pytest.approx([2, 0, 0], abs=0.01)
    assert dock.vertices.toPlainText().startswith("0, 0\n\n")
    assert dock.result["length"] == pytest.approx(2, abs=0.01)
    assert dock.plot.curves[0][1] == pytest.approx([0, 1, 2], abs=0.02)
    win._on_left_release(None, None)
    assert win._source_handle is None

    dock.probe_gauges()
    win._on_left_press(None, None)
    cursor([1, 0, 0])
    win._on_mouse_move(None, None)
    assert len(dock.plot.curves) == 3
    assert dock.gauges["gauges"][0]["length"] == pytest.approx(1, abs=0.01)
    assert dock.result is None  # no stale scalar samples for CSV export
    dock.offsets.setText("invalid")
    cursor([2, 0, 0])
    win._on_mouse_move(None, None)
    assert not dock.plot.curves
    win._on_left_release(None, None)

    dock.vertices.setPlainText("0 0 1\n2 0 1\n1 1 1\n0 0 1")
    dock.show_path()
    dock.probe_vector()
    cursor([0, 0, 1])
    win._on_left_press(None, None)
    cursor([1, 0, 1])
    win._on_mouse_move(None, None)
    win._on_left_release(None, None)
    rows = dock._vertices()
    assert rows[0] == rows[-1]
    assert rows[0] == pytest.approx([1, 0, 1], abs=0.01)
    assert dock.result["component"] == "tangent"
    assert dock.result["points"][0] == pytest.approx(rows[0])
    win.scene.show_overlay_lines(None)
    assert win._grab_handle(*win.vtk_widget.GetEventPosition()) is None
    dock.show_path()
    dock.vertices.setPlainText("unfinished")
    assert win._grab_handle(*win.vtk_widget.GetEventPosition()) is None
