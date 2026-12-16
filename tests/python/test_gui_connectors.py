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
