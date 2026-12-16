"""Linked plot panels built from recorded time histories."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")


def _curve(field, label, scale):
    t = [0.0, 1.0, 2.0]
    return dict(field=field, label=label, times=t, values=[scale * x for x in t])


def test_dock(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.composition_dock import CompositionDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = CompositionDock(win)
    assert dock.build() is None and "Record a time history" in dock.status.text()
    assert dock.read() is None and "Build the panels" in dock.status.text()
    mesh = mio.Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))])
    doc = win.session.add(mesh, "m")
    doc.histories.extend(
        [
            _curve("T", "T 1", 10.0),
            _curve("T", "T 2", 20.0),
            _curve("u", "u 1", 0.5),
            dict(field="short", label="x", times=[0.0], values=[1.0]),
        ]
    )
    comp = dock.build()
    assert [p.name for p in comp.panels] == ["T", "u"]
    assert "2 panel(s) on a 1 x 2 grid" in dock.status.text()
    dock.cursor.setValue(1.5)
    values = dock.read()
    assert values["T"] == {"T 1": 15.0, "T 2": 30.0} and values["u"]["u 1"] == 0.75
    assert dock.table.rowCount() == 3
