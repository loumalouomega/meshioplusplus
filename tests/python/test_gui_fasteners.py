"""Fastener patterns and rigid-plate load sharing."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import fastener_text as ft  # noqa: E402


def test_pattern_and_share():
    pts = ft.circular((0, 0), 10, 4)
    assert pts[1] == pytest.approx([0, 10], abs=1e-12)
    res = ft.analyse(pts, (0, -400), 0.0, 8.0, 4.0)
    assert res["share"][:, 1] == pytest.approx([-100] * 4)
    assert res["peak"] == pytest.approx(100.0)
    assert res["bearing"] == pytest.approx(100 / 32)
    assert res["preload"] is None
    # a moment adds a tangential share; forces still sum to the applied force
    res = ft.analyse(pts, (0, 0), 200.0, 8.0, 4.0, torque=10.0)
    assert res["share"].sum(axis=0) == pytest.approx([0, 0], abs=1e-9)
    assert res["peak"] == pytest.approx(200 / (4 * 10))
    assert res["preload"] == pytest.approx(10 / (0.2 * 8))


def test_errors():
    for text in ("", "1", "1 x"):
        with pytest.raises(ValueError):
            ft.parse_points(text)
    with pytest.raises(ValueError):
        ft.circular((0, 0), 0, 3)
    with pytest.raises(ValueError):
        ft.analyse(ft.circular((0, 0), 1, 3), (1, 0), 0, 0, 1)


def test_dock(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.fastener_dock import FastenerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = FastenerDock(win)
    res = dock.analyse()
    assert (
        res and dock.table.rowCount() == 6 and "Critical fastener" in dock.status.text()
    )
    dock.kind.setCurrentText("listed")
    dock.listed.setPlainText("0 0\n10 0")
    dock.fx.setValue(0)
    dock.fy.setValue(-50)
    assert dock.analyse()["peak"] == pytest.approx(25.0)
    doc = dock.add_points()
    assert doc.name == "fasteners" and len(doc.mesh.points) == 2
    dock.listed.setPlainText("oops")
    assert dock.analyse() is None and "Cannot analyse" in dock.status.text()
    assert dock.add_points() is None
