"""Laminate layup text, ABD summary and ply failure."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import layup_text as lt  # noqa: E402

MAT = dict(E1=140e9, E2=10e9, G12=5e9, nu12=0.3)
STR = dict(Xt=1500e6, Xc=1200e6, Yt=50e6, Yc=250e6, S=70e6)


def test_parse_plies():
    assert lt.parse_plies("0 1\n90, 2 # top") == [(0.0, 1.0), (90.0, 2.0)]
    for bad in ("", "0", "0 x", "0 -1"):
        with pytest.raises(ValueError):
            lt.parse_plies(bad)


def test_symmetric_layup_has_no_coupling():
    sym = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0], symmetric=True)
    assert sym["symmetric"] and sym["ply_count"] == 4
    assert sym["thickness"] == pytest.approx(4e-3)
    unsym = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0])
    assert not unsym["symmetric"]
    assert np.allclose(sym["abd"], sym["abd"].T)


def test_failure_flags_the_weak_ply():
    # a 0/90 laminate in tension along x: the 90 ply is the first to fail
    low = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [1e-4, 0, 0])
    assert low["failed"] == [] and low["index"][1] > low["index"][0]
    high = lt.analyse([(0, 1e-3), (90, 1e-3)], MAT, STR, [0.01, 0, 0])
    assert high["worst"] in high["failed"]


def test_dock(qtbot):
    from meshioplusplus_gui.ui.layup_dock import LayupDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LayupDock(win)
    res = dock.analyse()
    assert res and dock.table.rowCount() == 3 and "Tsai-Wu" in dock.status.text()
    assert "unsymmetric" in dock.status.text()
    dock.symmetric.setChecked(True)
    assert dock.analyse()["symmetric"] and dock.table.rowCount() == 6
    dock.strain.setText("1 2")
    assert dock.analyse() is None and "three strain" in dock.status.text()
    dock.strain.setText("0.001 0 0")
    dock.plies.setPlainText("0 0")
    assert dock.analyse() is None and "positive" in dock.status.text()
