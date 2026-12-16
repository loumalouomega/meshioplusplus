"""Parametric sketch text, solving and the sketch dock."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import sketch_script as ss  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402

PTS = "0 0\n3 0.2\n3.5 2\n0 2"
CON = "fix 0\nhorizontal 0 1\nvertical 1 2\nhorizontal 2 3\ndistance 0 1 w\ndistance 1 2 h"


def test_parameters_resolve_in_order():
    assert ss.parse_parameters("h = w / 2  # half\nw = 4") == {"w": 4.0, "h": 2.0}
    with pytest.raises(ValueError):
        ss.parse_parameters("a = b\nb = a")
    with pytest.raises(ValueError):
        ss.parse_parameters("no equals")


def test_rectangle_solves_to_parameters():
    sk = ss.build(PTS, CON, "w = 4\nh = w / 2")
    rep = sk.solve()
    assert rep["converged"]
    assert sk.points[2] == pytest.approx([4.0, 2.0], abs=1e-6)
    assert sk.points[3] == pytest.approx([0.0, 2.0], abs=1e-6)
    assert sk.conflicting() == []


def test_bad_constraints_are_named():
    for text in ("bogus 0 1", "distance 0 1", "fix 9", "horizontal a 1"):
        with pytest.raises(ValueError):
            ss.build(PTS, text, "")


def test_dock_solves_and_creates(qtbot):
    from meshioplusplus_gui.ui.sketch_dock import SketchDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = SketchDock(win)
    assert dock.create() is None and "Solve" in dock.status.text()
    rep = dock.solve()
    assert rep["converged"] and "Solved" in dock.status.text()
    doc = dock.create()
    pts = np.asarray(doc.mesh.points)
    assert pts.shape == (4, 3) and pts[2] == pytest.approx([4.0, 2.0, 0.0], abs=1e-6)
    dock.constraints.setPlainText("bogus")
    assert dock.solve() is None and "Invalid sketch" in dock.status.text()
