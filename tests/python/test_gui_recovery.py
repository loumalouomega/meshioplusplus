"""Nodal averaging of cell results with jump detection."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _mesh(values=(1.0, 3.0, 100.0)):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0.0], [9, 9, 9]])
    tri = np.array([[0, 1, 2], [1, 3, 2], [1, 4, 3]])
    m = mio.Mesh(pts, [("triangle", tri)])
    m.cell_data["s"] = [np.array(values)]
    return m


def test_recover_averages_and_flags():
    s = Session()
    s.add(_mesh(), "m")
    rep = s.recover_field("s")
    pd = s.documents["m"].mesh.point_data
    assert pd["s:nodal"][0] == 1.0  # one cell
    assert pd["s:nodal"][1] == pytest.approx((1 + 3 + 100) / 3)
    assert np.isnan(pd["s:nodal"][5]) and rep["unused"] == 1 and rep["nodes"] == 5
    assert rep["max_jump"] > 0.5 and 1 in rep["flagged"] and 0 not in rep["flagged"]
    s.undo()
    assert "s:nodal" not in s.documents["m"].mesh.point_data
    with pytest.raises(KeyError):
        s.recover_field("nope")


def test_smooth_field_is_not_flagged():
    s = Session()
    s.add(_mesh((10.0, 10.0, 10.0)), "m")
    assert s.recover_field("s")["flagged"] == []


def test_dock(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.recover() is None and "No scalar" in dock.status.text()
    win.session.add(_mesh(), "m")
    assert dock.refresh() == ["s"]
    assert dock.select_flagged() == [] and "No flagged" in dock.status.text()
    assert dock.recover()["flagged"]
    assert dock.select_flagged() == [0, 1, 2] and "3 cell" in dock.status.text()
