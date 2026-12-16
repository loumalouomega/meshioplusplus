"""Size-field editor over the active document."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402
from meshioplusplus_gui.size_field import Source  # noqa: E402


def _mesh():
    pts = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 0.0]])
    return mio.Mesh(pts, [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))])


def test_session_evaluates_and_attaches():
    s = Session()
    s.add(_mesh(), "m")
    rep = s.evaluate_size_field([Source([0, 0, 0], 0.1)], 1.0)
    assert rep["minimum"] == pytest.approx(0.1)
    assert rep["maximum"] <= 1.0 and rep["gradation"] > 1.0 and rep["cells"] > 0
    assert "size_field" not in s.documents["m"].mesh.point_data
    s.evaluate_size_field([Source([0, 0, 0], 0.1)], 1.0, attach=True)
    assert len(s.documents["m"].mesh.point_data["size_field"]) == 4
    s.undo()
    assert "size_field" not in s.documents["m"].mesh.point_data


def test_dock(qtbot):
    from meshioplusplus_gui.ui.size_field_dock import SizeFieldDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SizeFieldDock(win)
    assert dock.evaluate() is None and "Cannot evaluate" in dock.status.text()
    dock.a.setText("nonsense")
    assert dock.add_source() is None and "Invalid" in dock.status.text()
    dock.a.setText("0 0")
    dock.kind.setCurrentText("line")
    assert dock.add_source() is not None and dock.table.rowCount() == 1
    win.session.add(_mesh(), "m")
    dock.attach.setChecked(True)
    rep = dock.evaluate()
    assert rep and "gradation" in dock.status.text()
    assert "size_field" in win.session.documents["m"].mesh.point_data
    dock.clear()
    assert dock.table.rowCount() == 0
