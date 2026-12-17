"""Case readiness against problem requirements and solver features."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")


def test_dock(qtbot):
    from meshioplusplus_gui.ui.capability_dock import CapabilityDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = CapabilityDock(win)
    dock.problem.setCurrentText("static_structural")
    assert dock.provided.count() == 3
    r = dock.check()
    assert r["missing"] == ["bc:fixed", "load", "material:elastic"]
    assert "Still needed: bc:fixed, load, material:elastic" in dock.status.text()
    dock.define("material:elastic", "bc:fixed", "load")
    r = dock.check()
    assert r["missing"] == [] and "Ready to run" in dock.status.text()
    assert "Solver" not in dock.status.text()
    dock.features.setPlainText("material:elastic\nload")
    r = dock.check()
    assert r["unsupported"] == ["bc:fixed"]
    assert "Solver does not declare: bc:fixed" in dock.status.text()
    assert r["outputs"] == ["displacement", "stress"]
    dock.problem.setCurrentText("flow")
    assert dock.provided.count() == 3 and dock.check()["missing"]
