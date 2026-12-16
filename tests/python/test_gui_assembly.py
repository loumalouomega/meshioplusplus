"""Assembly placement and interference through the session and the dock."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _cube(offset=0.0):
    pts = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    mesh = mio.Mesh(pts + [offset, 0, 0], [("vertex", np.arange(8).reshape(-1, 1))])
    mesh.point_data["id"] = np.arange(8.0)
    return mesh


def test_place_moves_points_and_keeps_data_and_undo():
    s = Session()
    s.add(_cube(), "a")
    before = s.document("a").mesh.cells[0].data.copy()
    box = s.place_document("a", (2, 0, 0))
    assert box["min"] == [2, 0, 0] and box["max"] == [3, 1, 1]
    m = s.document("a").mesh
    assert np.array_equal(m.cells[0].data, before) and "id" in m.point_data
    s.place_document("a", (0, 0, 0), ((0, 0, 1), 90))
    assert np.allclose(s.document("a").mesh.points.min(0), [-1, 2, 0])
    s.undo()
    assert np.allclose(s.document("a").mesh.points.min(0), [2, 0, 0])


def test_interference_depends_on_placement_and_tolerance():
    s = Session()
    s.add(_cube(), "a")
    s.add(_cube(0.5), "b")
    s.add(_cube(5.0), "c")
    pairs = s.interference()
    assert pairs == [dict(first="a", second="b", penetration=0.5)]
    assert s.interference(tolerance=0.6) == []
    s.place_document("b", (2, 0, 0))  # now 2.5 to 3.5, clear of a and c
    assert s.interference() == []
    s.place_document("b", (2, 0, 0))  # now 4.5 to 5.5, into c
    assert s.interference() == [dict(first="b", second="c", penetration=0.5)]
    assert s.interference(documents=["a", "b"]) == []
    assert s.interference(documents=["b", "c"])[0]["second"] == "c"


def test_dock(qtbot):
    from meshioplusplus_gui.ui.assembly_dock import AssemblyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AssemblyDock(win)
    assert dock.place() is None and "Open a part first" in dock.status.text()
    win.session.add(_cube(), "a")
    win.session.add(_cube(0.5), "b")
    dock.refresh()
    assert dock.part.count() == 2
    assert len(dock.check()) == 1 and dock.table.item(0, 2).text() == "0.5"
    dock.part.setCurrentText("b")
    dock.shift[0].setValue(4.0)
    assert dock.place()["min"] == [4.5, 0, 0]
    assert dock.check() == [] and "No interference" in dock.status.text()
