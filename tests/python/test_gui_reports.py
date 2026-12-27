"""Operation reports and library warnings in the desktop GUI."""

import json

import numpy as np
import pytest
from meshioplusplus_gui import native_log
from meshioplusplus_gui.operations import op_spec, pipeline_document
from meshioplusplus_gui.report_rows import report_rows, write_report
from meshioplusplus_gui.session import Session

import meshioplusplus as mio


def _box():
    return mio.box(dims=(3, 3, 3), cell_type="tetra")


def test_report_rows_and_json(tmp_path):
    report = {
        "a": np.float64(1.5),
        "nested": {"b": [1, 2], "empty": {}},
        "list": [{"k": 1}],
        "long": list(range(20)),
        "inf": float("inf"),
    }
    rows = dict(report_rows(report))
    assert rows["a"] == "1.5"
    assert rows["nested.b"] == "1, 2"
    assert rows["nested.empty"] == "none"
    assert rows["list[0].k"] == "1"
    assert rows["long"].startswith("20 items")
    write_report(tmp_path / "r.json", report)
    assert json.loads((tmp_path / "r.json").read_text())["inf"] == "inf"


def test_parse_warnings():
    text = (
        "meshio warning [a.cpp:1] first\n"
        "noise\n"
        "\x1b[33mWarning: second\x1b[0m\n"
        "meshio warning [a.cpp:2] first\n"
    )
    assert native_log.parse_warnings(text) == ["first", "second"]


def test_session_collects_native_warnings():
    session = Session()
    session.add(_box(), "box")
    events = []
    session.subscribe(lambda event, name: events.append(event))
    session.apply("tet_to_poly", dual="voronoi")
    assert any("side region" in w for w in session.last_warnings)
    assert "warnings" in events
    session.apply("compute_quality")
    assert session.last_warnings == []


def test_report_request_is_logged_and_exports_to_a_pipeline():
    session = Session()
    session.add(_box(), "box")
    assert op_spec("tetrahedralize").has_report
    assert not op_spec("compute_stats").has_report
    session.apply("clean", return_report=True)
    assert isinstance(session.last_result, dict)
    assert session.last_operation == "clean"
    doc = pipeline_document(
        ['session.open("a.vtu")', 'session.apply("clean", return_report=True)'],
        output_path="b.vtu",
    )
    assert doc["Operations"] == [{"Op": "Clean"}]


def test_dialog_and_report_dock(tmp_path):
    pytest.importorskip("PySide6")
    pytest.importorskip("vtk")
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.op_dialog import OperationDialog
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    dialog = OperationDialog(initial="clean")
    assert dialog.report.isEnabled()
    assert "return_report=True" in dialog.build_command()
    dialog.report.setChecked(False)
    assert "return_report" not in dialog.build_command()

    window = MainWindow()
    try:
        window.session.add(_box(), "box")
        window.run_command('session.apply("clean", return_report=True)')
        app.processEvents()
        dock = window.report_dock
        assert dock.report == window.session.last_result
        assert dock.rows.rowCount() > 0
        assert dock.save(tmp_path / "clean.json")
        window.run_command('session.apply("tet_to_poly", dual="voronoi")')
        app.processEvents()
        assert "side region" in dock.warnings_box.toPlainText()
    finally:
        window.close()


def test_polyhedra_are_drawn_by_their_boundary_faces():
    pytest.importorskip("vtk")
    from meshioplusplus_gui.vtk_adapter import surface_of

    mesh = mio.tet_to_poly(_box(), dual="voronoi")
    mesh.cell_data["id"] = [np.arange(len(mesh.cells[0].data))]
    surf = surface_of(mesh)
    owners = np.concatenate(surf.cell_data["surface:parent_cell"])
    assert np.array_equal(np.concatenate(surf.cell_data["id"]), owners)
    # The boundary of the unit box: every face on a side, total area 6.
    area = 0.0
    for block in surf.cells:
        for face in block.data:
            pts = surf.points[face]
            normal = np.cross(pts - pts[0], np.roll(pts, -1, axis=0) - pts[0]).sum(0)
            area += np.linalg.norm(normal) / 2
    assert area == pytest.approx(6.0)
