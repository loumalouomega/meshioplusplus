"""Workflow tools: every calculator runs headless and in the dock."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("meshioplusplus_gui")
wt = pytest.importorskip("meshioplusplus_gui.workflow_tools")


@pytest.mark.parametrize("key", [c[0] for c in wt.CALCULATORS])
def test_every_calculator_runs_with_defaults(key):
    assert wt.run(key).strip()


def test_calculator_content():
    assert "Fastener" in wt.run("fasteners")
    assert "symmetric" in wt.run("laminate")
    assert "Still needed: material:density" in wt.run("capability", problem="modal")
    assert "undefined steel" in wt.run("deck", text="*SOLID SECTION, MATERIAL=steel")
    assert "Invalid curve" in wt.run("curve", pairs="0, 0, 0, 1")
    assert "laminar" in wt.run("thermal", velocity=0.1)
    with pytest.raises(KeyError):
        wt.run("nope")


def test_dock(qtbot):
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.workflow_dock import WorkflowDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    d = WorkflowDock(win)
    assert d.tabs.count() == len(wt.CALCULATORS)
    assert "layers" in d.calculate("sweep")
    d.fields["capability"]["problem"][0].setPlainText("magic")
    assert d.calculate("capability").startswith("Cannot calculate")
    d.fields["curve"]["pairs"][0].setPlainText("1, 2, 3")
    assert "Cannot calculate" in d.calculate("curve")


def test_main_window_exposes_the_dock(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    w.commands["workflow_tools"].trigger()
    assert w.workflow_dock.objectName() == "workflowDock"
