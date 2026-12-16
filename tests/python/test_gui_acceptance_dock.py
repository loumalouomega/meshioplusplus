"""Acceptance dashboard over per-cell quality."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.acceptance import Criterion  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _mesh():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [30, 0.0, 0]])
    tri = np.array([[0, 1, 2], [1, 3, 2], [1, 4, 3]])
    return mio.Mesh(pts, [("triangle", tri)])


def test_session_check():
    s = Session()
    s.add(_mesh(), "m")
    metrics = s.acceptance_metrics()
    assert metrics and all(len(v) == 3 for v in metrics.values())
    name = "aspect_ratio" if "aspect_ratio" in metrics else next(iter(metrics))
    report, ok = s.check_acceptance([Criterion(name, "<=", 1e9)])
    assert ok and report[0]["count"] == 0
    with pytest.raises(KeyError):
        s.check_acceptance([Criterion("nope", ">=", 0)])


def test_dock(qtbot):
    from meshioplusplus_gui.ui.acceptance_dock import AcceptanceDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AcceptanceDock(win)
    assert dock.check() is None and "Add a criterion" in dock.status.text()
    name = "aspect_ratio"
    dock.add_criterion(Criterion(name, "<=", 1e9))
    assert dock.check() is None and "Cannot check" in dock.status.text()
    win.session.add(_mesh(), "m")
    metrics = win.session.acceptance_metrics()
    if name not in metrics:
        pytest.skip("no aspect_ratio metric")
    assert dock.check() is True and dock.table.item(0, 1).text() == "pass"
    worst = float(metrics[name].max())
    dock.add_criterion(Criterion(name, "<=", worst * 0.5))
    assert dock.check() is False
    assert dock.table.item(1, 1).text() == "FAIL"
    cells = dock.select_violations()
    assert cells and "Selected" in dock.status.text()
