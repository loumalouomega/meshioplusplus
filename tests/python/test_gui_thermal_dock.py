"""Thermal and flow setup guidance."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import thermal_setup as ts  # noqa: E402

ARGS = dict(
    velocity=5.0, length=0.1, nu=1.5e-5, alpha=2.1e-5, k_fluid=0.026,
    k_solid=200.0, rho=2700.0, cp=900.0, volume=1e-4, area=6e-3, dx=2e-3,
)  # fmt: skip


def test_report_chains_the_numbers():
    r = ts.report(**ARGS)
    assert r["reynolds"] == pytest.approx(5 * 0.1 / 1.5e-5)
    assert r["regime"] == "turbulent"  # Re 33333 is above the pipe limit
    assert r["film_coefficient"] == pytest.approx(r["nusselt"] * 0.026 / 0.1)
    assert r["biot"] < 0.1 and "lumped model acceptable" in r["notes"]
    assert r["explicit_step"] == pytest.approx(0.5 * 4e-6 / (2 * 200 / (2700 * 900)))
    assert r["time_constant"] == pytest.approx(
        2700 * 900 * 1e-4 / (r["film_coefficient"] * 6e-3)
    )


def test_bad_inputs_are_named():
    with pytest.raises(ValueError, match="dx, volume"):
        ts.report(**{**ARGS, "dx": 0.0, "volume": -1.0})


def test_dock(qtbot):
    from meshioplusplus_gui.ui.thermal_dock import ThermalDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = ThermalDock(win)
    res = dock.check()
    assert res and "Re " in dock.status.text() and "lumped" in dock.status.text()
    dock.fields["k_solid"].setValue(0.5)
    assert "resolve temperature gradients" in dock.check()["notes"]
    dock.fields["dx"].setValue(0.0)
    assert dock.check() is None and "must be positive: dx" in dock.status.text()
