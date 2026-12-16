"""Boundary-layer stack design."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import bl_design as bl  # noqa: E402

ARGS = dict(y_plus=1, velocity=10, length=1, nu=1.5e-5, ratio=1.2,
            thickness=0.02, core_size=0.01)  # fmt: skip


def test_plan_reaches_the_thickness():
    r = bl.plan(**ARGS)
    assert r["total"][-1] >= 0.02 > r["total"][-2]
    assert r["heights"][0] == pytest.approx(r["first"])
    assert r["heights"][1] / r["heights"][0] == pytest.approx(1.2)
    assert r["transition"] == pytest.approx(0.01 / r["last"])
    assert bl.plan(**{**ARGS, "y_plus": 30})["first"] > 20 * r["first"]


def test_bad_inputs():
    with pytest.raises(ValueError, match="positive: nu"):
        bl.plan(**{**ARGS, "nu": 0})
    with pytest.raises(ValueError, match="at least 1"):
        bl.plan(**{**ARGS, "ratio": 0.9})
    with pytest.raises(ValueError, match="not below"):
        bl.plan(**{**ARGS, "thickness": 1e-6})


def test_dock(qtbot):
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = BoundaryLayerDock(win)
    res = dock.design()
    assert (
        dock.table.rowCount() == res["count"] and "layer(s) reach" in dock.status.text()
    )
    dock.fields["core_size"].setValue(10.0)
    dock.design()
    assert "abrupt" in dock.status.text()
    dock.fields["ratio"].setValue(1.0)
    assert dock.design()["count"] > res["count"]
    dock.fields["velocity"].setValue(0.0)
    assert dock.design() is None and "Cannot design" in dock.status.text()
