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


def test_assign_to_problem(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.curve_dock import CurveDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = CurveDock(win)
    assert dock.assign() is None and "Fit a usable curve" in dock.status.text()
    dock.text.setPlainText(ELASTIC)
    dock.fit()
    assert dock.assign() is None and "Cannot add material" in dock.status.text()
    win.session.new_problem("linear_elasticity")
    mat = dock.assign()
    stored = win.session.problem.materials["fitted_steel"]
    assert stored is mat and stored.provenance == "fitted from curve"
    assert stored.properties["YOUNG_MODULUS"] == pytest.approx(2e11, rel=1e-6)
    assert stored.properties["POISSON_RATIO"] == pytest.approx(0.3)
    assert 2.5e8 <= stored.properties["YIELD_STRESS"] <= 2.7e8
    dock.material.setText("  ")
    assert dock.assign() is None and "needs a name" in dock.status.text()


def test_temperature_tables():
    t = curve_text.parse_temperature_tables(
        "YOUNG_MODULUS 20:200e9 300:180e9, 600:150e9\nDENSITY 20:7850 600:7800 # c"
    )
    assert t["YOUNG_MODULUS"] == [(20.0, 200e9), (300.0, 180e9), (600.0, 150e9)]
    for bad in (
        "E 20:1",
        "E 20:1 20:2",
        "E 20:1 x",
        "E 1:1 2:y",
        "E 1:1 2:2\nE 1:1 2:2",
    ):
        with pytest.raises(ValueError):
            curve_text.parse_temperature_tables(bad)
    assert curve_text.parse_temperature_tables("") == {}


def test_assign_with_tables(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.curve_dock import CurveDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.new_problem("linear_elasticity")
    dock = CurveDock(win)
    dock.text.setPlainText(ELASTIC)
    dock.fit()
    dock.tables.setPlainText("YOUNG_MODULUS 20:200e9 600:100e9")
    mat = dock.assign()
    assert mat.evaluate_property("YOUNG_MODULUS", 310.0) == pytest.approx(150e9)
    dock.tables.setPlainText("YOUNG_MODULUS 20:1")
    assert dock.assign() is None and "Cannot add material" in dock.status.text()
