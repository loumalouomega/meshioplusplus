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
    assert "1 errors, 1 warnings" in wt.run("log")
    assert "element 12" in wt.run("log")
    assert wt.run("design", kind="factorial", samples=2).startswith("4 cases")
    assert wt.run("design").startswith("8 cases")
    assert wt.run("loads") == "Combination at t=5: 16.5"
    assert "area = 800" in wt.run("parameters")
    assert "Dominant frequency 1" in wt.run("spectrum")
    assert "Ctrl+Q" in wt.run("extensions")
    assert "global=search vs text=kill" in wt.run("shortcuts")
    assert "alice" not in wt.run("redact")
    assert "Length 6.2" in wt.run("stream")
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
