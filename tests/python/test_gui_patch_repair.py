"""Repair a distorted patch beside a fixed port (roadmap 20.22)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.patch_repair import Patch, min_angles  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _grid():
    """A flat 4 x 4 grid with one badly dragged node; a port on the left edge."""
    n = 5
    pts = np.array([(i, j, 0.0) for i in range(n) for j in range(n)])
    tris = []
    for i in range(n - 1):
        for j in range(n - 1):
            a, b, c, d = i * n + j, (i + 1) * n + j, (i + 1) * n + j + 1, i * n + j + 1
            tris += [[a, b, c], [a, c, d]]
    pts[12] = (2.9, 2.05, 0)  # node (2, 2)
    tris = np.array(tris)
    port = [i for i, t in enumerate(tris) if np.all(pts[t][:, 0] <= 1)]
    return mio.Mesh(
        pts,
        [("triangle", tris)],
        point_data={"u": pts[:, 0].copy()},
        cell_data={"mat": [np.arange(len(tris))]},
        cell_sets={"port": [np.array(port)]},
        point_sets={"port": np.arange(n)},
    )


def test_quality_improves_without_moving_protected_nodes_and_one_undo():
    s = Session()
    s.add(_grid(), "plate")
    before = s.document().mesh
    report = s.patch_start(below=20.0, rings=1)
    assert report["min_quality"] < 20
    locked = set(report["locked"])
    assert set(range(5)) <= locked
    trials = s.patch_alternatives()
    assert trials[0]["name"] == "smooth" and trials[0]["min_quality"] > 25
    s.patch_accept(0)
    commit = s.patch_commit()
    after = s.document().mesh
    assert commit["after"] > commit["before"]
    moved = np.flatnonzero(
        np.linalg.norm(np.asarray(after.points) - np.asarray(before.points), axis=1)
    )
    assert set(moved.tolist()) and not set(moved.tolist()) & locked
    s.undo()
    back = s.document().mesh
    assert np.array_equal(back.cells[0].data, before.cells[0].data)
    assert np.array_equal(back.points, before.points)
    assert np.array_equal(back.cell_data["mat"][0], before.cell_data["mat"][0])
    assert set(back.cell_sets) == {"port"}


def test_drag_locks_split_collapse_transfers_and_replay():
    s = Session()
    s.add(_grid(), "plate")
    s.patch_start(below=20.0, rings=2, lock_perimeter=True)
    with pytest.raises(ValueError, match="locked"):
        s.patch_step("drag", 0, (0.5, 0.5, 0))
    out = s.patch_step("drag", 12, (2.0, 2.0, 0), along="surface")
    assert out["min_quality"] > 40
    with pytest.raises(ValueError, match="inverts"):
        s.patch_step("drag", 12, (4.0, 4.0, 0), along="free")
    s.patch_step("split", 12, 17)
    transfers = s.patch_transfers()
    assert transfers["interpolated_nodes"] and not transfers["unsupported"]
    s.patch_commit()
    mesh = s.document().mesh
    u = _grid().point_data["u"]
    assert np.isclose(mesh.point_data["u"][-1], (u[12] + u[17]) / 2)
    assert len(mesh.cell_data["mat"][0]) == len(mesh.cells[0].data)
    s.undo()
    s.patch_start(below=20.0, rings=2)
    assert s.patch_replay()["min_quality"] > 0


def test_a_lost_point_set_needs_a_decision():
    mesh = _grid()
    mesh.point_sets = {"mid": np.array([12])}
    patch = Patch(mesh, range(len(mesh.cells[0])), lock_sets=False)
    patch.collapse(7, 12)
    with pytest.raises(ValueError, match="decide"):
        patch.result()
    decisions = patch.transfers()["unsupported"]
    out = patch.result(decisions)
    assert len(out.points) == len(mesh.points) - 1
    assert min_angles(out.points, out.cells[0].data).min() > 0


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_grid(), "plate")
    dock = win.patch_dock
    assert dock.start()["min_quality"] < 20
    assert dock.rank()
    dock.trials.selectRow(0)
    dock.accept()
    assert "min angle" in dock.status.text()
    dock.transfers()
    dock.commit()
    qtbot.waitUntil(lambda: any("patch_commit" in line for line in win.session.log))
