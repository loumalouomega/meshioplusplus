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


def test_integration_samples_of_a_cell():
    from meshioplusplus_gui.stress_recovery import sample_report

    field = np.array([[1.0, 3.0, 2.0], [5.0, 5.0, 5.0]])
    rep = sample_report(field, 0)
    assert rep["samples"].tolist() == [1.0, 3.0, 2.0]
    assert rep["mean"] == pytest.approx(2.0)
    assert rep["spread"] == pytest.approx(2.0 / 3.0)
    assert sample_report(field, 1)["spread"] == 0.0
    tensor = np.zeros((1, 2, 3))
    tensor[0, 1] = [1, 2, 3]
    rep = sample_report(tensor, 0)
    assert rep["mean"].tolist() == [0.5, 1.0, 1.5] and rep["spread"] == pytest.approx(1)
    with pytest.raises(ValueError, match="cells, samples"):
        sample_report(np.zeros(4), 0)
    with pytest.raises(IndexError):
        sample_report(field, 2)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    mesh.cell_data["sig"] = [np.array([[1.0, 3.0]]), np.array([[5.0, 7.0]])]
    mesh.cell_data["flat"] = [np.array([1.0]), np.array([2.0])]
    s = Session()
    s.add(mesh, "m")
    got = s.integration_samples("sig", 1)
    assert got["mean"] == pytest.approx(6.0) and got["cell"] == 1
    with pytest.raises(ValueError):
        s.integration_samples("flat", 0)
    with pytest.raises(KeyError):
        s.integration_samples("nope", 0)


def test_dock_inspects_integration_samples(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.inspect_samples() is None and "No integration-point" in (
        dock.status.text()
    )
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]])), ("triangle", np.array([[1, 3, 2]]))],
    )
    mesh.cell_data["sig"] = [np.array([[1.0, 3.0, 2.0]]), np.array([[5.0, 7.0, 6.0]])]
    win.session.add(mesh, "m")
    dock.refresh()
    assert dock.sample_field.count() == 1
    dock.sample_cell.setValue(1)
    rep = dock.inspect_samples()
    assert rep["mean"] == pytest.approx(6.0) and dock.sample_table.rowCount() == 3
    assert "Cell 1: 3 sample(s)" in dock.status.text()
    dock.sample_cell.setValue(9)
    assert dock.inspect_samples() is None and "Cannot inspect" in dock.status.text()


def test_dock_colours_the_model_by_the_jump_index(qtbot):
    from meshioplusplus_gui.ui.recovery_dock import RecoveryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = RecoveryDock(win)
    assert dock.show_jump() is None and "No scalar" in dock.status.text()
    win.session.add(_mesh(), "m")
    dock.refresh()
    assert dock.show_jump() == "s:jump"  # averages first
    view = win.session.documents["m"].view
    assert view.color_by == "point:s:jump" and tuple(view.range) == (0.0, 1.0)
    assert "from 0 (smooth) to 1" in dock.status.text()
    assert dock.show_jump() == "s:jump"  # already averaged: no second edit
