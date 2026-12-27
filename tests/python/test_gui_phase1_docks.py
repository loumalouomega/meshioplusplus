"""Tests for Phase 1 interactive Qt docks and 3D VTK gizmos (roadmap 19.1)."""

from __future__ import annotations

import sys

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("PySide6")
pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _sample_box_mesh() -> mio.Mesh:
    mesh = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    pts = np.asarray(mesh.points, dtype=float)
    mesh.point_data["T"] = (pts[:, 0] * 10.0 + pts[:, 1]).astype(float)
    return mesh


def test_clip_plane_dock_smooth_and_crinkle_non_mutating(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.viewport_grid import ClipPlaneDock

    session = Session()
    mesh = _sample_box_mesh()
    n_pts_before = len(mesh.points)
    n_cells_before = sum(len(b) for b in mesh.cells)
    session.add(mesh, "box")

    scene = Scene(session)
    dock = ClipPlaneDock(session, scene)
    qtbot.addWidget(dock)

    dock.center_on_active()
    state = dock.apply_clip()
    assert state["crinkle"] is False
    assert scene.clip_plane_state() is not None
    assert scene._clip_plane_actor is not None

    dock.crinkle_cb.setChecked(True)
    dock.invert_cb.setChecked(True)
    state2 = dock.apply_clip()
    assert state2["crinkle"] is True
    assert state2["invert"] is True

    dock.clear_clip()
    assert scene.clip_plane_state() is None
    assert scene._clip_plane_actor is None
    # Source mesh must remain completely untouched
    assert len(session.document("box").mesh.points) == n_pts_before
    assert sum(len(b) for b in session.document("box").mesh.cells) == n_cells_before


def test_quality_and_diagnostics_dock(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.quality_dock import QualityDiagnosticsDock

    session = Session()
    session.add(_sample_box_mesh(), "box")
    scene = Scene(session)
    dock = QualityDiagnosticsDock(session, scene)
    qtbot.addWidget(dock)

    review = dock.run_quality_review()
    assert review is not None
    assert review.total_cells > 0
    assert dock.hist_table.rowCount() > 0

    # Clicking first histogram bin highlights cells without error
    dock._on_hist_clicked(0, 0)
    dock.clear_highlight()
    assert not scene._cell_highlight_actor.GetVisibility()

    report = dock.run_diagnostics()
    assert report is not None and report["volume"]
    dock.diagnose_tab.operation.setCurrentText("clean")
    assert not dock.apply_repair_btn.isEnabled()
    assert dock.preview_repair() is not None
    assert dock.apply_repair_btn.isEnabled()
    assert dock.apply_repair() is True
    assert session.log[-1] == "session.apply('clean', return_report=True)"


def test_measurement_dock_and_scene_overlays(qtbot, tmp_path):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.measurement_dock import MeasurementDock

    session = Session()
    session.add(_sample_box_mesh(), "box")
    scene = Scene(session)
    dock = MeasurementDock(session, scene)
    qtbot.addWidget(dock)

    dim_d = dock.add_distance(0, 1, label="Edge1")
    assert dim_d is not None and dim_d.value > 0.0
    dim_a = dock.add_angle(0, 1, 2, label="Corner1")
    assert dim_a is not None
    assert dock.table.rowCount() == 2
    assert len(scene._measurement_actors) == 4  # 2 lines + 2 captions

    props = dock.compute_properties()
    assert "mass" in props or "section" in props

    csv_path = dock.export_csv(tmp_path / "dims.csv")
    assert csv_path.is_file()
    assert "Edge1" in csv_path.read_text(encoding="utf-8")

    dock.clear_all()
    assert dock.table.rowCount() == 0
    assert len(scene._measurement_actors) == 0


def test_calculator_and_entity_table_dock(qtbot, tmp_path):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.calculator_dock import CalculatorTableDock

    session = Session()
    session.add(_sample_box_mesh(), "box")
    scene = Scene(session)
    dock = CalculatorTableDock(session, scene)
    qtbot.addWidget(dock)

    res = dock.evaluate_and_attach("2.0 * T + 1.0", output_name="T_scaled")
    assert res is not None
    doc = session.document("box")
    assert "T_scaled" in doc.mesh.point_data
    assert doc.view.color_by == "point:T_scaled"
    assert "min=" in dock.reduction_label.text()

    tbl_nodes = dock.refresh_table("node")
    assert tbl_nodes is not None and len(tbl_nodes.rows) == len(doc.mesh.points)
    tbl_elems = dock.refresh_table("element")
    assert tbl_elems is not None and dock.entity_table.rowCount() > 0

    dock._on_row_clicked(0, 0)
    assert scene._cell_highlight_actor.GetVisibility()

    csv_path = dock.export_csv(tmp_path / "entities.csv")
    assert csv_path is not None and csv_path.is_file()


def test_run_monitor_dock_live_job_and_frame_loading(qtbot, tmp_path):
    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.run_monitor_dock import RunMonitorDock

    case_dir = tmp_path / "case"
    case_dir.mkdir()
    script = case_dir / "fake_solver.py"
    script.write_text(
        "import pathlib, meshioplusplus as mio\n"
        "print('Step 1 Iter 1 residual = 1.0e-2')\n"
        "print('Step 1 Iter 2 residual = 1.0e-6')\n"
        "print('PROGRESS 100%')\n"
        "m = mio.box(dims=(1, 1, 1), size=(1.0, 1.0, 1.0), cell_type='tetra')\n"
        "mio.write('frame_0001.vtu', m)\n",
        encoding="utf-8",
    )

    mgr = LocalRunManager(tmp_path / "runs")
    mgr.register_profile(
        SolverProfile(
            name="python_fake",
            executable=sys.executable,
            args=["{input_dir}/fake_solver.py"],
        )
    )
    rec = mgr.submit(
        "python_fake", case_dir, expected_outputs=["frame_0001.vtu"], run_id="job1"
    )
    mgr.wait(rec.run_id, timeout=15.0)

    session = Session()
    dock = RunMonitorDock(session, run_manager=mgr)
    qtbot.addWidget(dock)

    dock.refresh()
    assert dock.runs_table.rowCount() == 1
    assert "residual" in dock.stdout_view.toPlainText()
    assert dock.conv_table.rowCount() >= 2

    loaded = dock.load_completed_frames("*.vtu")
    assert len(loaded) == 1
    assert len(session.documents) == 1


def test_viewport_grid_and_main_window_phase1_wiring(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.main_window import MainWindow

    session = Session()
    session.add(_sample_box_mesh(), "box")
    win = MainWindow(session)
    qtbot.addWidget(win)

    assert win.ribbon.tabs.count() == 7
    for key in ("clip", "split_view", "quality_dock", "measure", "calculator", "runs"):
        assert key in win.commands

    assert win.viewport_grid.layout_model.mode == "1_pane"
    win.cycle_viewport_layout()
    assert win.viewport_grid.layout_model.mode == "2_pane"
    assert len(win.viewport_grid.panes) == 2

    # Camera linking propagates camera state to pane_2
    win.viewport_grid.set_link_camera(True)
    win.scene.renderer.GetActiveCamera().SetPosition(3.0, 4.0, 5.0)
    win.viewport_grid.sync_cameras("pane_1")
    p2_pos = win.viewport_grid.panes["pane_2"].scene.camera_state()["position"]
    assert np.allclose(p2_pos, (3.0, 4.0, 5.0))

    win.cycle_viewport_layout()
    assert win.viewport_grid.layout_model.mode == "4_pane"
    assert len(win.viewport_grid.panes) == 4

    win.cycle_viewport_layout()
    assert win.viewport_grid.layout_model.mode == "1_pane"
