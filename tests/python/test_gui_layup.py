"""Laminate layup text, ABD summary and ply failure."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import layup_text as lt  # noqa: E402

MAT = dict(E1=140e9, E2=10e9, G12=5e9, nu12=0.3)
STR = dict(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=250e6, S=70e6)


def test_parse_plies():
    assert lt.parse_plies("0 1\n90, 2 # top") == [(0.0, 1.0), (90.0, 2.0)]
    for bad in ("", "0", "0 x", "0 -1"):
        with pytest.raises(ValueError):
            lt.parse_plies(bad)


def test_symmetric_layup_has_no_coupling():
    sym = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0], symmetric=True)
    assert sym["symmetric"] and sym["ply_count"] == 4
    assert sym["thickness"] == pytest.approx(4e-3)
    unsym = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0])
    assert not unsym["symmetric"]
    assert np.allclose(sym["abd"], sym["abd"].T)


def test_failure_flags_the_weak_ply():
    # a 0/90 laminate in tension along x: the 90 ply is the first to fail
    low = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0])
    assert low["failed"] == [] and low["index"][1] > low["index"][0]
    high = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [0.01, 0, 0])
    assert high["worst"] in high["failed"]


def test_dock(qtbot):
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LayupDock(win)
    res = dock.analyse()
    assert res and dock.table.rowCount() == 3 and "Tsai-Wu" in dock.status.text()
    assert "unsymmetric" in dock.status.text()
    dock.symmetric.setChecked(True)
    assert dock.analyse()["symmetric"] and dock.table.rowCount() == 6
    dock.strain.setText("1 2")
    assert dock.analyse() is None and "three strain" in dock.status.text()
    dock.strain.setText("0.001 0 0")
    dock.plies.setPlainText("0 0")
    assert dock.analyse() is None and "positive" in dock.status.text()


def _plate():
    import meshioplusplus as mio

    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1.0]])
    tri = np.array([[0, 1, 2], [0, 2, 3]])
    return mio.Mesh(pts, [("triangle", tri)])


def test_fibre_directions_project_and_rotate():
    from meshioplusplus_gui import orientation as ori

    m = _plate()
    d, fb = ori.fibre_directions(m.points, m.cells[0].data, [1, 0, 0])
    assert d == pytest.approx(np.tile([1.0, 0, 0], (2, 1))) and fb == 0
    d, _ = ori.fibre_directions(m.points, m.cells[0].data, [1, 0, 0], 90)
    assert d == pytest.approx(np.tile([0, 1.0, 0], (2, 1)), abs=1e-12)
    # a reference along the normal has no in-plane part: use the first edge
    d, fb = ori.fibre_directions(m.points, m.cells[0].data, [0, 0, 1])
    assert fb == 2 and d[0] == pytest.approx([1, 0, 0])
    with pytest.raises(ValueError):
        ori.fibre_directions(m.points, m.cells[0].data, [0, 0, 0])


def test_session_and_dock_assign(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = LayupDock(win)
    assert dock.orient() is None and "Cannot assign" in dock.status.text()
    win.session.add(_plate(), "p")
    dock.offset.setValue(45)
    rep = dock.orient()
    assert (
        rep == dict(cells=2, fallback=0) and "'fibre_direction'" in dock.status.text()
    )
    d = win.session.documents["p"].mesh.cell_data["fibre_direction"][0]
    assert d[0] == pytest.approx([2**-0.5, 2**-0.5, 0])
    win.session.undo()
    assert "fibre_direction" not in win.session.documents["p"].mesh.cell_data
    dock.reference.setText("1 0")
    assert dock.orient() is None


def test_fibre_arrows_in_the_scene(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.scene = Scene(win.session)
    dock = LayupDock(win)
    win.session.add(_plate(), "p")
    assert dock.orient()["cells"] == 2
    assert "Showing 2 arrow(s)" in dock.status.text()
    assert len(win.scene._vector_actors) == 1
    dock.hide_directions()
    assert win.scene._vector_actors == []
    with pytest.raises(ValueError, match="no cell data"):
        win.scene.show_cell_vectors("missing")
    assert win.scene.show_cell_vectors("fibre_direction") == 2


def test_circumferential_fibre_field(qtbot):
    from meshioplusplus_gui import orientation as ori
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    pts = np.array(
        [[1, 0, 0], [3, 0, 0], [2, 1, 0], [0, 1, 0], [0, 3, 0], [-1, 2, 0]], float
    )
    cells = np.array([[0, 1, 2], [3, 4, 5]])
    ref = ori.circumferential_reference(pts, cells, [0, 0, 0], [0, 0, 1])
    d, _ = ori.fibre_directions(pts, cells, ref)
    centroid = pts[cells].mean(axis=1)
    for row, c in zip(d, centroid):
        assert np.dot(row, c) == pytest.approx(0, abs=1e-12)
        assert np.linalg.norm(row) == pytest.approx(1)
        assert row[2] == 0 and np.cross(c, row)[2] > 0  # counter-clockwise
    with pytest.raises(ValueError):
        ori.circumferential_reference(pts, cells, [0, 0, 0], [0, 0, 0])
    with pytest.raises(ValueError):
        ori.fibre_directions(pts, cells, np.ones((3, 3)))
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    import meshioplusplus as mio

    win.session.add(mio.Mesh(pts, [("triangle", cells)]), "p")
    dock = LayupDock(win)
    dock.axis.setText("0 0 0 0 0")
    assert dock.orient() is None and "6 numbers" in dock.status.text()
    dock.axis.setText("0 0 0 0 0 1")
    assert dock.orient()["cells"] == 2
    got = win.session.documents["p"].mesh.cell_data["fibre_direction"][0]
    assert got == pytest.approx(d)


def test_direction_field_from_expressions(qtbot):
    from meshioplusplus_gui import orientation as ori
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    pts = np.array(
        [[1, 0, 0], [3, 0, 0], [2, 1, 0], [0, 1, 0], [0, 3, 0], [-1, 2, 0]], float
    )
    cells = np.array([[0, 1, 2], [3, 4, 5]])
    swirl = ori.expression_reference(pts, cells, ("-y", "x", "0"))
    circ = ori.circumferential_reference(pts, cells, [0, 0, 0], [0, 0, 1])
    assert swirl == pytest.approx(circ)
    scaled = ori.expression_reference(pts, cells, ("2*x + 1", "0", "-z"))
    assert scaled[0][0] == pytest.approx(2 * pts[cells[0]].mean(axis=0)[0] + 1)
    with pytest.raises(ValueError):
        ori.expression_reference(pts, cells, ("x", "y"))
    with pytest.raises(ValueError, match="use only x, y and z"):
        ori.expression_reference(pts, cells, ("x", "y", "w"))
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mio.Mesh(pts, [("triangle", cells)]), "p")
    dock = LayupDock(win)
    dock.field_expr.setText("-y, x, 0")
    assert dock.orient()["cells"] == 2
    got = win.session.documents["p"].mesh.cell_data["fibre_direction"][0]
    d, _ = ori.fibre_directions(pts, cells, circ)
    assert got == pytest.approx(d)
    dock.field_expr.setText("x, y")
    assert dock.orient() is None and "three expressions" in dock.status.text()


def test_direction_field_from_samples(qtbot):
    from meshioplusplus_gui import orientation as ori
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [9, 0, 0], [10, 0, 0], [9, 1, 0.0]]
    )
    cells = np.array([[0, 1, 2], [3, 4, 5]])
    rows = [[0, 0, 0, 1, 0, 0], [10, 0, 0, 0, 1, 0]]
    ref = ori.table_reference(pts, cells, rows)
    assert ref[0] == pytest.approx([1, 0, 0], abs=0.05)
    assert ref[1] == pytest.approx([0, 1, 0], abs=0.05)
    exact = ori.table_reference(pts, cells[:1], [[1 / 3, 1 / 3, 0, 0, 0, 1]])
    assert exact[0].tolist() == [0, 0, 1]
    with pytest.raises(ValueError):
        ori.table_reference(pts, cells, [[1, 2, 3]])
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mio.Mesh(pts, [("triangle", cells)]), "p")
    dock = LayupDock(win)
    dock.samples.setPlainText("0 0 0 1 0 0\n10 0 0 0 1 0")
    assert dock.orient()["cells"] == 2
    got = win.session.documents["p"].mesh.cell_data["fibre_direction"][0]
    assert got[0][0] > 0.9 and got[1][1] > 0.9
    dock.samples.setPlainText("1 2 3")
    assert dock.orient() is None and "Cannot assign" in dock.status.text()


def test_samples_load_from_a_file(qtbot, tmp_path):
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LayupDock(win)
    assert dock.load_samples() is None and "Cannot load" in dock.status.text()
    good = tmp_path / "s.csv"
    good.write_text("x,y,z,dx,dy,dz\n# c\n0,0,0,1,0,0\n\n1,0,0,0,1,0\n")
    dock.samples_file.setText(str(good))
    assert dock.load_samples() == 2
    assert len(dock.samples.toPlainText().splitlines()) == 2
    bad = tmp_path / "b.csv"
    bad.write_text("0 0 0 1 0\n")
    dock.samples_file.setText(str(bad))
    assert dock.load_samples() is None and "expected 6" in dock.status.text()


def test_dock_draws_the_stacking_order(qtbot):
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LayupDock(win)
    dock.plies.setPlainText("0 0.1\n45 0.2")
    dock.symmetric.setChecked(True)
    assert dock.analyse() is not None
    assert [a for a, _ in dock.stack.plies] == [0.0, 45.0, 45.0, 0.0]
    assert dock.stack.grab().width() > 0  # paints without error
    dock.plies.setPlainText("oops")
    dock.analyse()
