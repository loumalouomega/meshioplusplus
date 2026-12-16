"""Conformal interfaces between surface documents."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _quad(x0, nodes_shift=0.0):
    pts = np.array([[x0, 0, 0], [x0 + 1, 0, 0], [x0 + 1, 1, 0], [x0, 1, 0.0]])
    pts[:, 2] += nodes_shift
    return mio.Mesh(pts, [("quad", np.array([[0, 1, 2, 3]]))])


def _box_faces(x0):
    """A closed unit cube made of quads, from x0 to x0 + 1."""
    p = np.array(
        [[x0 + i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], float
    )
    q = [
        [0, 1, 3, 2],
        [4, 6, 7, 5],
        [0, 4, 5, 1],
        [2, 3, 7, 6],
        [0, 2, 6, 4],
        [1, 5, 7, 3],
    ]
    return mio.Mesh(p, [("quad", np.array(q))])


def test_touching_cubes_share_one_interface():
    s = Session()
    s.add(_box_faces(0.0), "left")
    s.add(_box_faces(1.0), "right")
    s.add(_box_faces(10.0), "far")
    rep = s.shared_interfaces()
    assert rep["interfaces"] == {("left", "right"): 1}
    assert rep["merged_nodes"] == 4
    # each touching cube's shared face is not outer; the far cube keeps all six
    assert rep["outer"]["left"] == 5 and rep["outer"]["far"] == 6
    assert rep["outer"]["right"] == 5


def test_tolerance_decides_what_is_the_same_node():
    s = Session()
    s.add(_quad(0.0), "a")
    s.add(_quad(0.0, nodes_shift=1e-6), "b")
    assert s.shared_interfaces(tolerance=1e-9)["interfaces"] == {}
    assert s.shared_interfaces(tolerance=1e-3)["interfaces"] == {("a", "b"): 1}
    assert s.shared_interfaces(documents=["a"])["interfaces"] == {}


def test_dock(qtbot):
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TopologyDock(win)
    assert dock.analyse() is None and "Open at least one" in dock.status.text()
    win.session.add(_box_faces(0.0), "left")
    win.session.add(_box_faces(1.0), "right")
    rep = dock.analyse()
    assert dock.interfaces.rowCount() == 1 and dock.interfaces.item(0, 2).text() == "1"
    assert dock.outer.rowCount() == 2 and "1 interface" in dock.status.text()
    assert rep["merged_nodes"] == 4


def test_select_shared_cells(qtbot):
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TopologyDock(win)
    assert dock.select_shared() is None and "Find shared faces" in dock.status.text()
    win.session.add(_box_faces(0.0), "left")
    win.session.add(_box_faces(1.0), "right")
    win.session.add(_box_faces(10.0), "far")
    rep = dock.analyse()
    assert len(rep["shared_cells"]["left"]) == 1 and rep["shared_cells"]["far"] == []
    win.session.document("left")
    win.session.active = "left"
    assert dock.select_shared() == rep["shared_cells"]["left"]
    win.session.active = "far"
    assert (
        dock.select_shared() == [] and "no cell on a shared face" in dock.status.text()
    )


def test_leaks_are_the_holes_of_the_shell(qtbot):
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    s.add(_box_faces(0.0), "closed")
    assert s.shared_interfaces()["leaks"] == []
    open_box = _box_faces(5.0)
    box = mio.Mesh(open_box.points, [("quad", np.array(open_box.cells[0].data[:5]))])
    s.add(box, "open")
    leaks = s.shared_interfaces()["leaks"]
    assert len(leaks) == 1 and leaks[0]["edges"] == 4 and len(leaks[0]["nodes"]) == 4
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    dock = TopologyDock(win)
    dock.analyse()
    assert dock.leaks.rowCount() == 1 and "1 leak(s)" in dock.status.text()
    from meshioplusplus_gui import shared_topology as st

    groups = st.leak_groups([(0, 1), (1, 2), (5, 6)])
    assert [len(g["edges"]) for g in groups] == [2, 1]


def test_show_leaks_in_the_viewport(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TopologyDock(win)
    assert dock.show_leaks() is None and "Find shared faces" in dock.status.text()
    box = _box_faces(0.0)
    win.session.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    dock.analyse()
    assert dock.show_leaks() is None and "no viewport" in dock.status.text()
    win.scene = Scene(win.session)
    assert dock.show_leaks() == 4 and len(win.scene._overlay_actors) == 1
    win.session.close("open")
    win.session.add(_box_faces(5.0), "closed")
    dock.analyse()
    assert dock.show_leaks() == 0 and win.scene._overlay_actors == []


def test_seeds_inside_and_outside_the_shell(qtbot):
    from meshioplusplus_gui import shared_topology as st
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    s.add(_box_faces(0.0), "cube")
    res = s.classify_seeds([[0.5, 0.5, 0.5], [3, 3, 3], [0.2, 0.7, 0.1]])
    assert res["inside"] == [True, False, True]
    assert res["watertight"] and res["leaks"] == 0 and res["suspect"] == [None] * 3
    assert st.triangulate([(0, 1, 2, 3)]) == [(0, 1, 2), (0, 2, 3)]
    # two touching cubes: the shared wall is interior, both halves are inside
    s.add(_box_faces(1.0), "next")
    both = s.classify_seeds([[0.5, 0.5, 0.5], [1.5, 0.5, 0.5], [1.0, 0.5, 0.5]])
    assert both["inside"][:2] == [True, True] and both["watertight"]
    # an open box is not watertight: the answer says so
    s2 = Session()
    box = _box_faces(0.0)
    s2.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    rep = s2.classify_seeds([[0.5, 0.5, 0.5]])
    assert not rep["watertight"] and rep["leaks"] == 1
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TopologyDock(win)
    assert dock.classify() is None and "add at least one seed" in dock.status.text()
    dock.seeds.setPlainText("0.5 0.5")
    assert dock.classify() is None and "expected x y z" in dock.status.text()
    dock.seeds.setPlainText("0.5 0.5 0.5\n9 9 9")
    assert dock.classify() is None and "open a surface" in dock.status.text()
    win.session.add(_box_faces(0.0), "cube")
    assert dock.classify()["inside"] == [True, False]
    assert "seed 1 inside; seed 2 outside" in dock.status.text()


def test_farfield_in_body_lengths_and_blockage(qtbot):
    from meshioplusplus_gui import shared_topology as st
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    lo, hi = st.farfield_box([0, 0, 0], [2, 1, 1], 0, 1, 3, 0.5)
    assert lo.tolist() == [-2, -1, -1] and hi.tolist() == [8, 2, 2]
    ratio = st.blockage_ratio([0, 0, 0], [2, 1, 1], lo, hi, 0)
    assert ratio == pytest.approx(1 / 9)
    for args in (
        ([0, 0, 0], [2, 1, 1], 3, 1, 1, 1),
        ([0, 0, 0], [0, 1, 1], 0, 1, 1, 1),
        ([0, 0, 0], [2, 1, 1], 0, -1, 1, 1),
    ):
        with pytest.raises(ValueError):
            st.farfield_box(*args)
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = TopologyDock(win)
    assert dock.farfield() is None and "Cannot size" in dock.status.text()
    win.session.add(_box_faces(0.0), "cube")
    dock.axis.setCurrentText("x")
    res = dock.farfield()
    assert res["low"].tolist() == [-2, -2, -2] and res["high"].tolist() == [6, 3, 3]
    assert res["blockage"] == pytest.approx(1 / 25)
    assert "blockage ratio 0.04" in dock.status.text()
    dock.extents["side"].setValue(0.5)
    res = dock.farfield()
    assert res["blockage"] == pytest.approx(0.25)
    assert "high: walls will affect the flow" in dock.status.text()


def test_nearest_leak_to_a_seed(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    box = _box_faces(0.0)
    s.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    rep = s.classify_seeds([[0.5, 0.5, 0.5]])
    assert rep["suspect"][0]["leak"] == 0
    assert rep["suspect"][0]["centre"] == pytest.approx([0.5, 0.5, 0.5], abs=0.51)
    closed = Session()
    closed.add(_box_faces(0.0), "c")
    assert closed.classify_seeds([[0.5, 0.5, 0.5]])["suspect"] == [None]
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    win.scene = Scene(s)
    dock = TopologyDock(win)
    dock.seeds.setPlainText("0.5 0.5 0.5")
    dock.classify()
    assert "Nearest opening to seed 1: leak 1" in dock.status.text()
    assert len(win.scene._overlay_actors) == 1


def test_oriented_far_field(qtbot):
    from meshioplusplus_gui import shared_topology as st
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    frame = st.flow_frame([1, 1, 0])
    assert frame @ frame.T == pytest.approx(np.eye(3))
    assert frame[0] == pytest.approx(np.array([1, 1, 0]) / np.sqrt(2))
    with pytest.raises(ValueError):
        st.flow_frame([0, 0, 0])
    cube = _box_faces(0.0).points
    along_x = st.oriented_farfield(cube, [1, 0, 0], 2, 5, 2)
    assert along_x["blockage"] == pytest.approx(1 / 25)
    assert np.ptp(along_x["corners"][:, 0]) == pytest.approx(8)
    tilted = st.oriented_farfield(cube, [1, 1, 0], 2, 5, 2)
    assert len(tilted["corners"]) == 8 and tilted["blockage"] < 0.2
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_box_faces(0.0), "cube")
    dock = TopologyDock(win)
    dock.direction.setText("1 1")
    assert dock.farfield() is None and "three numbers" in dock.status.text()
    dock.direction.setText("1 0 0")
    res = dock.farfield()
    assert res["blockage"] == pytest.approx(1 / 25)
    assert "Aligned box" in dock.status.text()


def test_leak_path_leaves_the_model():
    from meshioplusplus_gui import shared_topology as st

    pts = np.array([[0.0, 0, 0], [1, 1, 1]])
    path = st.leak_path(pts, [0.5, 0.5, 0.5], [1.0, 0.5, 0.5])
    assert path.shape == (3, 3)
    assert path[0].tolist() == [0.5, 0.5, 0.5] and path[1].tolist() == [1.0, 0.5, 0.5]
    # Straight along +x, ending beyond the bounding box.
    assert path[2][0] > 1.0 and path[2][1:].tolist() == pytest.approx([0.5, 0.5])
    # A seed on the opening still heads away from the model centre.
    away = st.leak_path(pts, [1.0, 0.5, 0.5], [1.0, 0.5, 0.5])
    assert away[2][0] > 1.0
    s = Session()
    box = _box_faces(0.0)
    s.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    rep = s.classify_seeds([[0.5, 0.5, 0.5]])["suspect"][0]
    assert len(rep["path"]) == 3
    end = np.asarray(rep["path"][2])
    assert (end < -0.0).any() or (end > 1.0).any()


def test_cavity_preview_keeps_innermost_shell(qtbot):
    from meshioplusplus_gui import shared_topology as st
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    outer = _box_faces(0.0)
    inner = mio.Mesh(outer.points * 0.2 + 0.4, outer.cells)
    s = Session()
    s.add(outer, "outer")
    s.add(inner, "inner")
    res = s.preview_cavities([[0.5, 0.5, 0.5], [0.1, 0.1, 0.1], [5.0, 5.0, 5.0]])
    assert res["shells"] == 2
    assert len(res["enclosing"][0]) == 2 and len(res["enclosing"][1]) == 1
    assert res["enclosing"][2] == [] and res["kept"][2] is None
    # The seed in the hole keeps the inner shell; the other the outer one.
    assert res["kept"][0] != res["kept"][1]
    assert res["edges"] and max(max(e) for e in res["edges"]) < len(res["points"])
    labels = st.shell_components([(0, 1, 2), (2, 3, 4), (7, 8, 9)])
    assert labels.tolist() == [0, 0, 1]
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    dock = TopologyDock(win)
    assert dock.preview_cavities() is None and "at least one" in dock.status.text()
    dock.seeds.setPlainText("0.5 0.5 0.5\n0.1 0.1 0.1")
    out = dock.preview_cavities()
    assert out["kept"][0] is not None and "2 of 2 seed(s)" in dock.status.text()


def test_trapped_void_is_reported():
    outer = _box_faces(0.0)
    inner = mio.Mesh(outer.points * 0.2 + 0.4, outer.cells)
    s = Session()
    s.add(outer, "outer")
    s.add(inner, "inner")
    res = s.preview_cavities([[0.1, 0.1, 0.1]])
    assert len(res["nested"]) == 1 and len(res["voids"]) == 1
    reached = s.preview_cavities([[0.5, 0.5, 0.5]])
    assert reached["voids"] == [] and reached["nested"] == res["nested"]


def test_cap_leaks_closes_the_shell(qtbot):
    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    box = _box_faces(0.0)
    s.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    assert s.classify_seeds([[0.5, 0.5, 0.5]])["watertight"] is False
    res = s.cap_leaks()
    assert res["caps"] == 1 and res["document"] in s.documents
    assert s.classify_seeds([[0.5, 0.5, 0.5]])["watertight"] is True
    assert s.classify_seeds([[0.5, 0.5, 0.5]])["inside"] == [True]
    s.close(res["document"])
    assert s.classify_seeds([[0.5, 0.5, 0.5]])["watertight"] is False
    closed = Session()
    closed.add(_box_faces(0.0), "c")
    assert closed.cap_leaks() is None
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    dock = TopologyDock(win)
    assert dock.cap_leaks()["caps"] == 1 and "Capped 1" in dock.status.text()


def test_cap_the_leak_nearest_a_click(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.topology_dock import TopologyDock
    from PySide6.QtWidgets import QMainWindow

    s = Session()
    box = _box_faces(0.0)
    s.add(mio.Mesh(box.points, [("quad", box.cells[0].data[:5])]), "open")
    k, dist = s.nearest_leak([0.5, 0.5, 1.0])
    assert k == 0 and dist <= 1.0
    closed = Session()
    closed.add(_box_faces(0.0), "c")
    assert closed.nearest_leak([0, 0, 0]) is None
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = s
    win.scene = SimpleNamespace(last_pick_position=None)
    dock = TopologyDock(win)
    assert dock.cap_picked_leak() is None and "Click the opening" in dock.status.text()
    win.scene.last_pick_position = (0.5, 0.5, 1.0)
    assert dock.cap_picked_leak()["caps"] == 1
    assert "Capped leak 1" in dock.status.text()
