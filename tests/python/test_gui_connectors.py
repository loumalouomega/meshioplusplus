import pytest

from meshioplusplus_gui import connectors as cn


def test_validation_and_transmitted_dofs():
    c = cn.Connector("s1", "spring", (1, 2), released=("rx", "ry", "rz"), value=1e3)
    assert c.validate().transmitted() == ["ux", "uy", "uz"]
    for bad in (
        cn.Connector("a", "weld", (1, 2)),
        cn.Connector("a", "rigid", (1, 1)),
        cn.Connector("a", "spring", (1, 2), value=0.0),
        cn.Connector("a", "rigid", (1, 2), released=("qq",)),
        cn.Connector("a", "rigid", (1, 2), basis=((1, 1, 0), (0, 1, 0), (0, 0, 1))),
    ):
        with pytest.raises(ValueError):
            bad.validate()


def test_solver_representations():
    s = cn.Connector(
        "s1", "spring", (1, 2), released=("uz", "rx", "ry", "rz"), value=50.0
    )
    text = cn.solver_card(s, "calculix")
    assert "SPRING2" in text and text.count("*SPRING") == 2 and "50" in text
    assert "CONN3D2" in cn.solver_card(s, "abaqus")
    r = cn.Connector("r1", "rigid", (3, 4))
    assert "RIGID BODY" in cn.solver_card(r) and "BEAM" in cn.solver_card(r, "abaqus")
    with pytest.raises(ValueError):
        cn.solver_card(r, "nastran")


def test_conflicts_trace_to_their_source():
    cs = [
        cn.Connector("r1", "rigid", (1, 2)),
        cn.Connector("r2", "rigid", (2, 1)),
        cn.Connector("r3", "rigid", (5, 2)),
        cn.Connector("s", "spring", (7, 8), value=1.0),
    ]
    found = {k: (names, d) for k, names, d in cn.conflicts(cs)}
    assert found["duplicate"][0] == ["r1", "r2"]
    assert found["duplicate rigid"][0] == ["r1", "r2"]
    assert found["over-constrained node"][0] == ["r1", "r3"]
    fixed = {1: {"ux", "uy"}, 2: {"uy"}}
    out = cn.conflicts(cs[:1], fixed)
    assert out == [("restraint conflict", ["r1"], ["uy"])]
    assert cn.dof_graph(cs[:1]) == [(1, 2, "r1")]


def test_connector_dock_lists_conflicts_and_cards():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication, QMainWindow

    from meshioplusplus_gui.ui.connector_dock import ConnectorDock, parse_connectors

    QApplication.instance() or QApplication([])
    dock = ConnectorDock(QMainWindow())
    assert dock.check() == []
    assert "SPRING2" in dock.report.toPlainText()
    dock.text.setPlainText("a rigid 1 2\nb rigid 2 1")
    assert dock.check()
    assert "duplicate" in dock.report.toPlainText()
    dock.text.setPlainText("a weld 1 2")
    assert dock.check() is None and "Cannot check" in dock.report.toPlainText()
    with pytest.raises(ValueError):
        parse_connectors("only three words")


def test_connector_overlay_draws_lines_and_a_tripod_and_reports_missing_nodes():
    import numpy as np

    cs = [
        cn.Connector("s1", "spring", (0, 1), value=1.0),
        cn.Connector("s2", "spring", (0, 9), value=1.0),
    ]
    pos = {0: [0, 0, 0], 1: [2, 0, 0]}
    verts, segs, missing = cn.overlay(cs, pos, scale=0.5)
    assert missing == ["s2"] and len(segs) == 4 and len(verts) == 8
    assert np.allclose(verts[3], [2, 0, 0]) or np.allclose(verts[3], [1, 1, 0])
    assert np.allclose(verts[2], [1, 0, 0])  # tripod starts at the midpoint
    assert segs.max() < len(verts)
    v, s, m = cn.overlay([], pos)
    assert v.shape == (0, 3) and s.shape == (0, 2) and m == []


def test_connector_dock_draws_through_the_scene():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import numpy as np
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.connector_dock import ConnectorDock

    QApplication.instance() or QApplication([])
    drawn = []

    class Scene:
        def show_overlay_lines(self, v, s, color=None):
            drawn.append((len(v), len(s)))
            return len(s)

    class Host(QMainWindow):
        session = Session()
        scene = Scene()

    host = Host()
    host.session.add(mio.Mesh(np.array([[0, 0, 0], [2, 0, 0.0]]), []), "m")
    dock = ConnectorDock(host)
    dock.text.setPlainText("a spring 0 1 5\nb spring 0 7 5")
    assert dock.draw() == 4 and drawn == [(8, 4)]
    assert "no such node for b" in dock.report.toPlainText()
    dock.text.setPlainText("oops")
    assert dock.draw() is None and "Cannot draw" in dock.report.toPlainText()
    mesh = host.session.document().mesh
    mesh.point_data["displacement"] = np.array([[0, 0, 0], [0, 0.5, 0.0]])
    dock.text.setPlainText("a spring 0 1 4")
    (row,) = dock.motion()
    assert "axial 0," in row and "shear 0.5" in row and "force 0, 2, 0" in row
    mesh.point_data["d2"] = np.array([[0, 0, 0], [1.0, 0.5, 0.0]])
    dock.series.setText("displacement, d2")
    out = dock.plot_series()
    assert out["a"]["axial"] == [0.0, 1.0] and len(dock.plot.curves) == 2
    assert dock.plot.grab().width() > 0
    dock.series.setText("displacement")
    assert dock.plot_series() is None and "Cannot plot" in dock.report.toPlainText()
    # without named fields an opened result series supplies the steps
    import copy

    steps = []
    for t, scale in ((0.0, 0.0), (0.5, 1.0), (1.0, 3.0)):
        m = copy.deepcopy(mesh)
        m.point_data["displacement"] = np.array([[0, 0, 0], [scale, 0, 0.0]])
        steps.append((t, m))
    host.session.document().series = steps
    dock.series.setText("")
    out = dock.plot_series()
    assert out["a"]["axial"] == [0.0, 1.0, 3.0]
    assert dock.plot.curves[0][0] == [0.0, 0.5, 1.0]
    steps[1][1].point_data.pop("displacement")
    assert dock.plot_series() is None and "step 1" in dock.report.toPlainText()
    host.session.document().series = None
    dock.series.setText("displacement, d2")
    dock.series.setText("displacement, missing")
    assert dock.plot_series() is None and dock.plot.curves == []
    dock.field.setText("nope")
    assert dock.motion() is None and "no point field" in dock.report.toPlainText()


def test_relative_motion_force_and_result_table_in_the_local_basis():
    import numpy as np

    rot = ((0, 1, 0), (-1, 0, 0), (0, 0, 1))  # local x along global y
    c = cn.Connector("s", "spring", (0, 1), basis=rot, released=("uz",), value=10.0)
    disp = np.array([[0, 0, 0], [0.3, 0.5, 0.7]])
    rel = cn.relative_motion(c, disp)
    assert rel["axial"] == pytest.approx(0.5)
    assert rel["local"] == pytest.approx([0.5, -0.3, 0.7])
    assert rel["shear"] == pytest.approx(np.hypot(0.3, 0.7))
    assert cn.connector_force(c, disp) == pytest.approx([5.0, -3.0, 0.0])
    assert cn.connector_force(cn.Connector("r", "rigid", (0, 1)), disp) is None
    assert "local_rotation" in cn.relative_motion(c, disp, np.zeros((2, 3)))
    rows = cn.result_table([c], {"t1": disp, "t2": 2 * disp})
    assert [r[:2] for r in rows] == [("s", "t1"), ("s", "t2")]
    assert rows[1][2] == pytest.approx(1.0)
