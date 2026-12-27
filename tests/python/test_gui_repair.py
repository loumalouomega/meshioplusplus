"""Diagnose and repair in the desktop GUI."""

import numpy as np
import pytest
from meshioplusplus_gui.repair_review import comparison_rows, defect_rows, markers
from meshioplusplus_gui.session import Session

import meshioplusplus as mio


def _holed():
    surf = mio.extract_surface(mio.box(dims=(3, 3, 3), cell_type="tetra"))
    cells = np.asarray(surf.cells[0].data)[:-1]
    return mio.Mesh(surf.points, [("triangle", cells)])


def test_rows_and_markers():
    mesh = _holed()
    report = mio.diagnose(mesh)
    rows = {kind: (count, by) for kind, count, by in defect_rows(report)}
    count, fixed_by = rows["boundary_edges"]
    assert count == 3 and "fill_holes" in fixed_by
    cells, points, segments = markers(mesh, report, "boundary_edges")
    assert cells == [] and len(segments) == 3 and points.shape == (6, 3)
    extra = mio.Mesh(np.vstack([mesh.points, [[2, 2, 2]]]), mesh.cells)
    _, points, segments = markers(extra, mio.diagnose(extra), "unreferenced_points")
    assert len(segments) == 3 and np.allclose(points.mean(0), [2, 2, 2])
    repaired = mio.fill_holes(mesh, max_hole_size=1.0)
    changed = dict(
        (k, (a, b)) for k, a, b in comparison_rows(report, mio.diagnose(repaired))
    )
    assert changed["boundary_edges"] == (3, 0)


def test_preview_apply_undo_and_replay():
    pytest.importorskip("PySide6")
    pytest.importorskip("vtk")
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    try:
        window.session.add(_holed(), "holed")
        tab = window.quality_dock.diagnose_tab
        assert tab.run_diagnostics()["verdict"] == "repairable"
        names = [tab.table.item(r, 0).text() for r in range(tab.table.rowCount())]
        tab.show_defect(names.index("boundary_edges"))
        tab.operation.setCurrentText("fill_holes")
        tab.form.widgets["max_hole_size"].setText("1.0")
        assert tab.preview_repair()
        faces = len(window.session.document().mesh.cells[0].data)
        assert tab.apply_repair()
        for _ in range(200):
            app.processEvents()
            if not window._busy:
                break
            QApplication.instance().thread().msleep(20)
        doc = window.session.document()
        assert sum(len(b.data) for b in doc.mesh.cells) > faces
        applied = window.session.log[-1]
        assert applied.startswith("session.apply('fill_holes'")
        window.session.undo()
        assert len(window.session.document().mesh.cells[0].data) == faces
        replay = Session()
        replay.add(_holed(), "holed")
        replay.execute(applied)
        assert (
            mio.diagnose(replay.document().mesh)["surface"]["num_boundary_edges"] == 0
        )
    finally:
        window.close()
