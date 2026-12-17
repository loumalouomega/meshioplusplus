"""Hole filling keeps cell numbering and named sets, and can be undone."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _open_tetrahedron():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    tris = [[0, 2, 1], [0, 1, 3], [1, 2, 3]]  # the fourth face (0, 3, 2) is missing
    return mio.Mesh(pts, [("triangle", np.array(tris))])


def _directed_edges(mesh):
    out = []
    for block in mesh.cells:
        for r in np.asarray(block.data):
            out += [(int(r[k]), int(r[(k + 1) % len(r)])) for k in range(len(r))]
    return out


def test_fill_closes_the_surface_with_consistent_orientation():
    s = Session()
    s.add(_open_tetrahedron(), "t")
    s.define_selection("tris", target="element", ids=[0, 1])
    assert [len(x) for x in s.boundary_loops()] == [3]
    report = s.fill_holes()
    assert report["filled"] == 1 and report["added_cells"] == 1
    assert report["remaining"] == 0 and report["changed_sets"] == {}
    edges = _directed_edges(s.document().mesh)
    assert len(set(edges)) == len(edges) == 12  # no edge used twice the same way
    assert all((b, a) in set(edges) for a, b in edges)  # watertight
    assert list(s.evaluate_selection("tris")) == [0, 1]
    assert s.repair_log() == [dict(op="fill_holes", loops=[0], added=1)]
    s.undo()
    assert len(s.boundary_loops()) == 1
    with pytest.raises(ValueError):
        s.fill_holes([5])


def test_closed_surface_has_nothing_to_fill():
    s = Session()
    s.add(_open_tetrahedron(), "t")
    s.fill_holes()
    with pytest.raises(ValueError):
        s.fill_holes()


def test_dock(qtbot):
    from meshioplusplus_gui.ui.surgery_dock import SurgeryDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_open_tetrahedron(), "t")
    dock = SurgeryDock(win)
    assert len(dock.find()) == 1 and dock.loops.count() == 1
    dock.fill(False)
    assert "Select a loop first" in dock.status.text()
    dock.loops.item(0).setSelected(True)
    assert dock.fill(False)["filled"] == 1
    assert "named sets unchanged" in dock.status.text() and dock.loops.count() == 0
    assert dock.log.count() == 1
    assert dock.undo() and dock.loops.count() == 1 and dock.log.count() == 0
