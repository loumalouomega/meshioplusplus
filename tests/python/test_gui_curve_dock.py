"""Material curve table parsing, fit and dock."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import curve_text  # noqa: E402

# E = 200 GPa, yield near 250 MPa, hardening 2 GPa
TABLE = "0 0\n0.00125 250e6\n0.01 267.5e6\n0.02 287.5e6\n0.03 307.5e6"
ELASTIC = "0 0\n0.0005 100e6\n0.001 200e6\n0.00125 250e6\n" + TABLE.split("\n", 2)[2]


def test_parse_errors_name_the_line():
    with pytest.raises(ValueError, match="line 2"):
        curve_text.parse("0 0\n1")
    with pytest.raises(ValueError, match="line 1"):
        curve_text.parse("a b")
    e, s = curve_text.parse("0,0 # origin\n1;2")
    assert list(e) == [0, 1] and list(s) == [0, 2]


def test_analyse():
    res = curve_text.analyse(ELASTIC)
    assert res["problems"] == []
    assert res["modulus"] == pytest.approx(2e11, rel=1e-6)
    assert 2.5e8 <= res["yield_stress"] <= 2.7e8
    assert res["hardening"] == pytest.approx(2e9, rel=0.05)
    assert curve_text.analyse("0 0\n0 1")["problems"]
    assert curve_text.analyse("0 0\n0.01 1e6\n0.02 2e6")["problems"]


def test_dock(qtbot, tmp_path):
    from meshioplusplus_gui.ui.curve_dock import CurveDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = CurveDock(win)
    dock.text.setPlainText("1 x")
    assert dock.fit() is None and "Invalid table" in dock.status.text()
    f = tmp_path / "c.txt"
    f.write_text(ELASTIC)
    dock.path.setText(str(f))
    assert dock.load() and dock.fit()["modulus"] > 0
    assert "yield" in dock.status.text() and len(dock.plot.curves) == 2
    dock.plot.grab()
    dock.path.setText(str(tmp_path / "missing"))
    assert not dock.load() and "Cannot read" in dock.status.text()
    dock.text.setPlainText("0 0\n0 1")
    assert dock.fit()["problems"] and "Unusable" in dock.status.text()
