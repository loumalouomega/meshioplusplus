"""Two bad patches, one repaired and one out of budget (roadmap 20.23)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402

CRITERIA = [("min_angle", ">=", 25.0)]


def _two_patches():
    """A 9 x 5 grid with one distorted node near each end."""
    nx, ny = 9, 5
    pts = np.array([(i, j, 0.0) for i in range(nx) for j in range(ny)])
    tris = []
    for i in range(nx - 1):
        for j in range(ny - 1):
            a, b = i * ny + j, (i + 1) * ny + j
            tris += [[a, b, b + 1], [a, b + 1, a + 1]]
    pts[2 * ny + 2] = (2.85, 2.05, 0)
    pts[6 * ny + 2] = (6.85, 2.05, 0)
    tris = np.array(tris)
    return mio.Mesh(pts, [("triangle", tris)], cell_sets={"left": [np.arange(16)]})


def test_repair_one_and_exhaust_the_budget_on_the_other():
    s = Session()
    s.add(_two_patches(), "plate")
    clusters = s.failure_clusters(CRITERIA)
    assert len(clusters) == 2 and clusters[0]["severity"] >= clusters[1]["severity"]
    first = s.adapt_cluster(CRITERIA, 0, operation="smooth")
    assert first["accepted"] and first["clusters_left"] == 1
    mesh = s.document().mesh
    remaining = s.failure_clusters(CRITERIA)[0]["cells"]
    second = s.adapt_cluster(
        CRITERIA, 0, operation="refine", cell_budget=len(mesh.cells[0]) + 1
    )
    assert second["stop"] == "budget" and second["clusters_left"] == 1
    assert s.document().mesh is mesh  # last acceptable revision, failures intact
    assert second["failing"] == sorted(remaining)


def test_protection_stagnation_brush_and_matrix():
    s = Session()
    s.add(_two_patches(), "plate")
    failing = s.failure_clusters(CRITERIA)[0]["cells"]
    out = s.adapt_cluster(CRITERIA, 0, operation="refine", protected=failing)
    assert out["stop"] == "protected region changed"
    out = s.adapt_cluster(CRITERIA, 0, operation="refine", cell_budget=10**6)
    assert out["stop"] == "stagnated"
    brushed = s.brush_failures("min_angle", 0.0, 25.0)
    assert len(brushed["components"]) == 2 and "<" in brushed["expression"]
    rows = s.pass_table(
        {"a": CRITERIA, "b": [("scaled_jacobian", ">=", 0.5)]}
    )
    status = {(r["profile"], r["group"]): r["status"] for r in rows}
    assert status[("a", "family triangle")] == "fail"
    assert status[("b", "family triangle")] == "missing"
    assert ("a", "region left") in status


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_two_patches(), "plate")
    dock = win.clusters_dock
    dock.criteria.setPlainText("min_angle >= 25")
    assert len(dock.find()) == 2
    dock.clusters.selectRow(0)
    dock.jump()
    assert dock.brush()["cells"]
    assert dock.adapt()["accepted"]
    assert "cluster(s) left" in dock.status.text()
