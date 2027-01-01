"""Tests for Phase 4 visual pipeline graph, AI/MCP assistant, study/report studio, and local mesh editing (19.4)."""

from __future__ import annotations

import json

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("PySide6")
pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _sample_surface_mesh() -> mio.Mesh:
    # Two-triangle unit square + two more triangles for edge swap / split / cap tests
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ],
        dtype=float,
    )
    tris = np.array([[0, 1, 2], [0, 2, 3]], dtype=np.int64)
    return mio.Mesh(pts, [("triangle", tris)])


def test_19_4_1_pipeline_graph_dock_preview_apply_and_export(
    qtbot, tmp_path, monkeypatch
):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.pipeline_graph_dock import PipelineGraphDock

    session = Session()
    box = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    session.add(box, "box")

    dock = PipelineGraphDock(session)
    qtbot.addWidget(dock)

    dock.add_node("extract_surface")
    dock.add_node("clean", {"weld": True})
    assert len(dock.nodes) == 2
    assert dock.node_list.count() == 2

    # Non-mutating intermediate preview
    prev = dock.preview_node(0)
    assert prev is not None
    assert any(b.type == "triangle" for b in prev.cells)
    # Original document still has tetrahedra
    assert session.document("box").mesh.cells[0].type == "tetra"

    # Apply graph logs through session.apply and is undoable
    assert dock.apply_graph() == 2
    assert any(b.type == "triangle" for b in session.document("box").mesh.cells)
    session.undo()
    session.undo()
    assert session.document("box").mesh.cells[0].type == "tetra"

    jpath = dock.export_json(tmp_path / "pipe.json")
    data = json.loads(jpath.read_text(encoding="utf-8"))
    assert data["Operations"] == [
        {"Op": "ExtractSurface"},
        {"Op": "Clean", "Weld": True},
    ]

    from PySide6.QtWidgets import QFileDialog

    saved = tmp_path / "macro.json"
    files = iter([(str(saved), "CLI pipeline (*.json)"), ("result.pmsh", "")])
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: next(files))
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **k: ("box.obj", ""))
    dock.export_macro_btn.click()
    assert json.loads(saved.read_text()) == dict(
        data, Input={"Path": "box.obj"}, Output={"Path": "result.pmsh"}
    )

    mpath = dock.export_macro(tmp_path / "pipe.py")
    macro_text = mpath.read_text(encoding="utf-8")
    assert "session.apply('extract_surface')" in macro_text
    assert "session.apply('clean', weld=True)" in macro_text


def test_19_4_2_ai_mcp_assistant_dock_preview_and_apply(qtbot, tmp_path):
    from meshioplusplus_gui.chat.mcp_servers import ServerManager
    from meshioplusplus_gui.chat.store import ChatStore
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.assistant_dock import AssistantDock

    session = Session()
    box = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    session.add(box, "box")

    dock = AssistantDock(
        session,
        choice="rules",
        store=ChatStore(tmp_path / "chats"),
        servers=ServerManager(tmp_path / "servers.json"),
        folder=tmp_path / "assistant",
    )
    qtbot.addWidget(dock)

    dock.input.setPlainText("check quality, clean slivers, and extract surface")
    dock.send()
    while dock.running:  # nothing runs before its card is allowed
        qtbot.waitUntil(
            lambda: not dock.running
            or any(c.state == "waiting" for c in dock._cards.values()),
            timeout=15000,
        )
        for card in dock._cards.values():
            if card.state == "waiting":
                card.allow.click()
    assert "box_extract_surface" in session.documents
    assert len(session.log) >= 2
    dock.shutdown()


def test_19_4_3_study_report_studio_dock(qtbot, tmp_path):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.studies import ParameterStudy, StudyParameter
    from meshioplusplus_gui.ui.study_report_dock import StudyReportDock

    session = Session()
    study = ParameterStudy(
        name="grid_convergence",
        parameters=[StudyParameter("h", [0.4, 0.2, 0.1])],
    )

    fail_once = {"flag": True}

    def _runner(params):
        h = params["h"]
        if h == 0.2 and fail_once["flag"]:
            fail_once["flag"] = False
            raise RuntimeError("transient worker error")
        return {"response": 1.0 + 0.5 * (h**2)}

    study.run(_runner)
    dock = StudyReportDock(session, study=study)
    qtbot.addWidget(dock)
    dock.set_study(study, runner=_runner)

    assert dock.study_table.rowCount() == 3
    retried = dock.retry_failed()
    assert retried == 1

    est = dock.compute_gci_from_study("h", "response")
    assert est is not None and est.monotonic is True

    dock.add_note("Second-order mesh convergence confirmed.")
    html_path = dock.export_html(tmp_path / "study_report.html")
    assert html_path.is_file()
    html_text = html_path.read_text(encoding="utf-8")
    assert "Second-order mesh convergence confirmed." in html_text
    assert "Convergence Evidence" in html_text


def test_19_4_4_local_mesh_editing_and_undo_redo(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.mesh_edit_dock import MeshEditDock

    session = Session()
    session.add(_sample_surface_mesh(), "quad")
    dock = MeshEditDock(session)
    qtbot.addWidget(dock)

    # 1. Move vertex (respects locked_nodes and undo)
    assert dock.apply_move_vertex(1, (1.2, 0.0, 0.0), locked_nodes=(1,)) is False
    assert dock.apply_move_vertex(1, (1.2, 0.0, 0.0)) is True
    assert np.allclose(session.document("quad").mesh.points[1], [1.2, 0.0, 0.0])
    session.undo()
    assert np.allclose(session.document("quad").mesh.points[1], [1.0, 0.0, 0.0])

    # 2. Edge swap flips diagonal (0, 2) -> (1, 3)
    assert dock.apply_swap_edge(0, 2) is True
    tris_swapped = np.asarray(session.document("quad").mesh.cells[0].data)
    assert all(1 in row and 3 in row for row in tris_swapped)
    session.undo()

    # 3. Edge split adds midpoint vertex and splits both incident triangles (2 -> 4)
    assert dock.apply_split_edge(0, 2) is True
    assert len(session.document("quad").mesh.points) == 5
    assert len(session.document("quad").mesh.cells[0]) == 4
    session.undo()

    # 4. Delete and cap cell replaces triangle 0 with 3 fan triangles around its centroid
    assert dock.apply_delete_and_cap([0]) is True
    assert len(session.document("quad").mesh.points) == 5
    assert len(session.document("quad").mesh.cells[0]) == 4
    session.undo()

    # 5. 3D brush paint field and region tag
    assert (
        dock.apply_brush_field(
            (0.0, 0.0, 0.0), radius=0.6, value=0.05, field_name="h_size"
        )
        is True
    )
    assert "h_size" in session.document("quad").mesh.point_data
    assert np.isclose(session.document("quad").mesh.point_data["h_size"][0], 0.05)

    assert (
        dock.apply_brush_region((0.5, 0.5, 0.0), radius=1.0, region_name="refined_zone")
        is True
    )
    assert "refined_zone" in session.document("quad").mesh.cell_sets


def test_phase4_main_window_ribbon_wiring(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.main_window import MainWindow

    session = Session()
    session.add(_sample_surface_mesh(), "quad")
    win = MainWindow(session)
    qtbot.addWidget(win)

    assert win.ribbon.tabs.count() == 7
    for key in ("graph", "assistant", "studies", "local_edit"):
        assert key in win.commands
