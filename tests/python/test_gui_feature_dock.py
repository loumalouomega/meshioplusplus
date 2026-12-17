"""Feature tree dock: dependencies, suppression, rollback."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")


def _dock(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.feature_dock import FeatureDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = FeatureDock(win)
    assert (
        dock.add("base") and dock.add("hole", ["base"]) and dock.add("fillet", ["hole"])
    )
    return dock


def _states(dock):
    return [dock.table.item(r, 2).text() for r in range(dock.table.rowCount())]


def test_add_validates(qtbot):
    dock = _dock(qtbot)
    assert not dock.add("base") and "Cannot add" in dock.status.text()
    assert not dock.add("x", ["nope"]) and "unknown" in dock.status.text()
    assert not dock.add("   ") and "Enter a feature name" in dock.status.text()


def test_suppress_and_rollback(qtbot):
    dock = _dock(qtbot)
    assert dock.suppress() is None and "Select a feature" in dock.status.text()
    dock.select("hole")
    assert dock.suppress() == ["fillet"]
    assert _states(dock) == ["active", "suppressed", "blocked by a suppressed feature"]
    dock.unsuppress()
    dock.select("hole")
    dock.roll_back()
    assert _states(dock) == ["active", "active", "rolled back"]
    dock.roll_forward()
    assert _states(dock) == ["active"] * 3


def test_delete_only_leaves(qtbot):
    dock = _dock(qtbot)
    dock.select("base")
    assert not dock.delete() and "used by" in dock.status.text()
    dock.select("fillet")
    assert dock.delete() and dock.table.rowCount() == 2
