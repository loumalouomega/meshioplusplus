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


def test_solve_stack_for_each_unknown():
    from meshioplusplus_gui import bl_design as bl

    t = bl.stack_thickness(1e-3, 1.2, 10)
    assert t == pytest.approx(1e-3 * (1.2**10 - 1) / 0.2)
    assert bl.stack_thickness(2.0, 1.0, 5) == 10.0
    assert bl.solve_stack(first=1e-3, ratio=1.2, count=10)["thickness"] == (
        pytest.approx(t)
    )
    f = bl.solve_stack(ratio=1.2, count=10, thickness=t)
    assert f["first"] == pytest.approx(1e-3) and f["solved"] == "first"
    r = bl.solve_stack(first=1e-3, count=10, thickness=t)
    assert r["ratio"] == pytest.approx(1.2, rel=1e-9)
    n = bl.solve_stack(first=1e-3, ratio=1.2, thickness=t * 0.99)
    assert n["count"] == 10 and n["achieved"] >= t * 0.99
    assert bl.solve_stack(first=0.5, ratio=1.0, thickness=2.0)["count"] == 4
    for bad in (
        dict(first=1e-3, ratio=1.2, count=10, thickness=1.0),
        dict(first=1e-3, ratio=1.2),
        dict(first=-1, ratio=1.2, count=3),
        dict(first=1.0, ratio=0.5, count=3),
        dict(first=1.0, ratio=1.2, count=2.5),
        dict(first=1.0, ratio=1.2, thickness=0.5),
        dict(first=1.0, count=5, thickness=2.0),
    ):
        with pytest.raises(ValueError):
            bl.solve_stack(**bad)
    a = bl.assumptions(1.0, 10.0, 1.0, 1.5e-5)
    assert a["reynolds"] == pytest.approx(10 / 1.5e-5) and "flat plate" in a["model"]


def test_dock_solves_and_states_assumptions(qtbot):
    from meshioplusplus_gui.ui.bl_dock import BoundaryLayerDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = BoundaryLayerDock(win)
    dock.design()
    assert "Assumes flat plate" in dock.status.text()
    dock.solve_for.setCurrentText("thickness")
    dock.first_height.setValue(1e-3)
    dock.count.setValue(10)
    dock.fields["ratio"].setValue(1.2)
    res = dock.solve()
    assert res["thickness"] == pytest.approx(0.025959, rel=1e-3)
    assert dock.table.rowCount() == 10
    assert dock.fields["thickness"].value() == pytest.approx(res["thickness"], rel=1e-6)
    dock.solve_for.setCurrentText("ratio")
    assert dock.solve()["ratio"] == pytest.approx(1.2, rel=1e-5)
    dock.solve_for.setCurrentText("count")
    dock.fields["ratio"].setValue(0.5)
    assert dock.solve() is None and "Cannot solve" in dock.status.text()
