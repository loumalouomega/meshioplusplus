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


def test_trend_over_successive_checks():
    from meshioplusplus_gui.acceptance import trend

    def rep(**fractions):
        return [dict(metric=k, fraction=v) for k, v in fractions.items()]

    runs = [
        ("a", rep(x=0.4, y=0.1, z=0.2)),
        ("b", rep(x=0.1, y=0.1)),
        ("c", rep(x=0.0, y=0.3)),
    ]
    result = trend(runs)
    assert sorted(result) == ["x", "y"]
    assert result["x"]["direction"] == "improving"
    assert result["x"]["fractions"] == [0.4, 0.1, 0.0]
    assert result["y"]["direction"] == "worsening"
    assert trend(runs[:2])["y"]["direction"] == "flat"
    with pytest.raises(ValueError):
        trend(runs[:1])


def test_dock_trend(qtbot):
    from meshioplusplus_gui.ui.acceptance_dock import AcceptanceDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_mesh(), "m")
    dock = AcceptanceDock(win)
    assert dock.show_trend() is None and "No trend yet" in dock.status.text()
    metrics = win.session.acceptance_metrics()
    if "aspect_ratio" not in metrics:
        pytest.skip("no aspect_ratio metric")
    dock.add_criterion(Criterion("aspect_ratio", "<=", 1e9))
    dock.check()
    assert dock.show_trend() is None
    dock.check()
    result = dock.show_trend()
    assert result["aspect_ratio"]["direction"] == "flat"
    assert "aspect_ratio: flat" in dock.status.text()


def test_adapt_refines_until_accepted(qtbot):
    from meshioplusplus_gui.ui.acceptance_dock import AcceptanceDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AcceptanceDock(win)
    assert dock.adapt() is None and "Add a criterion" in dock.status.text()
    win.session.add(_mesh(), "m")
    metrics = win.session.acceptance_metrics()
    if "aspect_ratio" not in metrics:
        pytest.skip("no aspect_ratio metric")
    dock.add_criterion(Criterion("aspect_ratio", "<=", 1e9))
    result = dock.adapt()
    assert result["accepted"] and len(result["history"]) == 1
    assert len(win.session.documents["m"].mesh.cells[0].data) == 3  # unchanged
    dock.criteria.clear()
    worst = float(metrics["aspect_ratio"].max())
    dock.add_criterion(Criterion("aspect_ratio", "<=", worst * 0.9))
    result = dock.adapt(max_cycles=2)
    assert len(result["history"]) >= 2
    assert len(win.session.documents["m"].mesh.cells[0].data) > 3
    win.session.undo()
    assert len(win.session.documents["m"].mesh.cells[0].data) == 3


def test_remesh_the_surface(qtbot):
    from meshioplusplus_gui.ui.acceptance_dock import AcceptanceDock
    from PySide6.QtWidgets import QMainWindow

    n = 12
    xs, ys = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    pts = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(n * n)])
    tris = []
    for j in range(n - 1):
        for i in range(n - 1):
            a = j * n + i
            tris += [[a, a + 1, a + n], [a + 1, a + n + 1, a + n]]
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AcceptanceDock(win)
    assert dock.remesh() is None and "Cannot remesh" in dock.status.text()
    win.session.add(mio.Mesh(pts, [("triangle", np.array(tris))]), "grid")
    dock.clusters.setValue(40)
    rep = dock.remesh()
    assert rep["before"] == 2 * (n - 1) ** 2 and 0 < rep["after"] < rep["before"]
    assert "Remeshed" in dock.status.text()
    win.session.undo()
    assert len(win.session.documents["grid"].mesh.cells[0].data) == rep["before"]


def test_remesh_the_volume(qtbot):
    from meshioplusplus_gui.ui.acceptance_dock import AcceptanceDock
    from PySide6.QtWidgets import QMainWindow

    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        + [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]],
        float,
    )
    quads = np.array(
        [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [1, 2, 6, 5]]
        + [[0, 4, 7, 3]]
    )
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AcceptanceDock(win)
    assert dock.remesh_volume() is None and "Cannot remesh the volume" in (
        dock.status.text()
    )
    win.session.add(mio.Mesh(pts, [("quad", quads)]), "box")
    dock.cell_size.setValue(0.25)
    rep = dock.remesh_volume()
    assert rep["before"] == 6 and rep["after"] > 100
    assert rep["cells_across"] == pytest.approx(4.0)
    assert win.session.documents["box"].mesh.cells[0].type == "tetra"
    assert "Volume remeshed" in dock.status.text()
    win.session.undo()
    assert win.session.documents["box"].mesh.cells[0].type == "quad"
    # The other method is passed through to remesh_volume.
    assert dock.volume_method.currentData() == "stuffing"
    stuffed = np.asarray(
        mio.remesh_volume(win.session.documents["box"].mesh, cell_size=0.25).points
    )
    dock.volume_method.setCurrentIndex(dock.volume_method.findData("cut"))
    assert dock.remesh_volume()["after"] > 100
    points = np.asarray(win.session.documents["box"].mesh.points)
    assert points.shape != stuffed.shape or not np.allclose(points, stuffed)
    win.session.undo()
    with pytest.raises(ValueError):
        win.session.remesh_volume(0)
    dock.gradation.setValue(1.0)
    assert dock.gradation.value() == 1.0
