"""Cross-check sorted table positions, source IDs, selection sets and exports."""

import csv
from types import SimpleNamespace

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import needs_qtbot

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.inspection import EntityRows, EntityTable  # noqa: E402


def mixed():
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 1, 0]], dtype=float
    )
    mesh = mio.Mesh(
        points,
        [
            ("triangle", np.array([[0, 1, 2], [0, 2, 3]])),
            ("quad", np.array([[1, 4, 2, 0]])),
        ],
    )
    mesh.point_data["mdpa:id"] = np.array([10, 20, 30, 40, 50])
    mesh.point_data["u"] = points.copy()
    mesh.cell_data["mdpa:id"] = [np.array([72, 13]), np.array([1001])]
    mesh.cell_data["x"] = [np.array([2.0, np.nan]), np.array([10.0])]
    mesh.cell_data["stress"] = [
        np.array([[1.0, 0, 0, 0, 0, 0], [2.0, 0, 0, 0, 0, 0]]),
        np.array([[3.0, 0, 0, 0, 0, 0]]),
    ]
    mesh.cell_sets["edge"] = [np.array([1]), np.array([0])]
    return mesh


def test_block_fields_and_ids():
    mesh = mixed()
    table = EntityTable.from_mesh(mesh, "element", time=0.2)
    assert table.rows[2]["x"] == 10
    assert table.rows[2]["stress.xx"] == 3
    assert table.rows[2]["stress.von_mises"] == pytest.approx(3)
    assert table.rows[2]["time"] == 0.2
    data = EntityRows(mesh, "element", display_ids=True)
    assert data[2]["connectivity"] == [20, 50, 30, 10]
    assert data[2]["id"] == 1001
    nodes = EntityRows(mesh, "node", display_ids=True)
    assert nodes[-1]["u.x"] == 2
    assert nodes[-1]["u"] == pytest.approx(np.sqrt(5))


@needs_qtbot
def test_filtered_sort_selection_and_export(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QInputDialog

    w = MainWindow()
    qtbot.addWidget(w)
    w.session.add(mixed(), "parts")
    w.commands["entities"].trigger()
    d = w.calculator_dock
    d.target_combo.setCurrentText("element")
    d.column.setCurrentText("x")
    d.entity_table.sortByColumn(d.model.keys.index("x"), Qt.DescendingOrder)
    assert d.model.order.tolist() == [2, 0, 1]
    d.region.setCurrentText("edge")
    assert d.model.order.tolist() == [2, 1]
    d.lower.setText("4")
    d._render_rows()
    assert d.model.order.tolist() == [2]
    d.entity_table.selectRow(0)
    d._on_row_clicked(0, 0)
    assert w.scene._highlighted["parts"] == (2,)
    d._frame(d.model.index(0, 0))
    assert w.session.last_result["id"] == 1001
    d.clear_btn.click()
    assert not w.scene._cell_highlight_actor.GetVisibility()
    monkeypatch.setattr(QInputDialog, "getText", lambda *a: ("hot", True))
    d.set_btn.click()
    assert w.session.evaluate_selection("hot").tolist() == [2]
    out = d.export_csv(tmp_path / "filtered.csv")
    with out.open() as stream:
        assert [row["id"] for row in csv.DictReader(stream)] == ["1001"]
    d._reset()
    d.region.setCurrentText("Set · hot")
    assert d.model.order.tolist() == [2]
    d.column.setCurrentText("stress.xx")
    d.colour_btn.click()
    assert w.session.document().view.component == "xx"
    w.session.add(mio.box(dims=(10, 10, 10), cell_type="hexahedron"), "large")
    assert d.entity_table.rowCount() == 1000
    d.model.sort(d.model.keys.index("id"), Qt.DescendingOrder)
    assert d.model.order[0] == 999
    d.target_combo.setCurrentText("node")
    assert d.model.rowCount() == 1331
    monkeypatch.setattr(d, "isVisible", lambda: True)
    d.reveal(SimpleNamespace(document="large", point=1234))
    assert d.entity_table.selected_indices().tolist() == [1234]
    w.session.close()
    assert d.model.rowCount() == 5


@needs_qtbot
def test_excel_data_and_large_ids(qtbot, tmp_path):
    excel = pytest.importorskip("openpyxl")
    from meshioplusplus_gui.ui.entity_table import EntityModel

    mesh = mixed()
    mesh.point_data["mdpa:id"][0] = 10**17 + 1
    mesh.point_data["=formula"] = np.zeros(5)
    model = EntityModel(None)
    model.load(EntityRows(mesh, "node", display_ids=True))
    out = model.export(tmp_path / "nodes.xlsx", model.order)
    book = excel.load_workbook(out)
    assert book.active["B2"].value == str(10**17 + 1)
    assert (
        next(cell for cell in book.active[1] if cell.value == "=formula").data_type
        == "s"
    )
    book.close()


@needs_qtbot
def test_history_from_sorted_row(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt

    class Series:
        times = [0.0, 0.5]

        def __len__(self):
            return 2

        def __getitem__(self, step):
            mesh = mixed()
            mesh.cell_data["stress"][1][:, 0] += step
            return self.times[step], mesh

    w = MainWindow()
    qtbot.addWidget(w)
    doc = w.session.add(mixed(), "run", source="run")
    doc.series = Series()
    w.commands["entities"].trigger()
    d = w.calculator_dock
    d.target_combo.setCurrentText("element")
    d.entity_table.sortByColumn(d.model.keys.index("stress.xx"), Qt.DescendingOrder)
    d.entity_table.selectRow(0)
    d.column.setCurrentText("stress.xx")
    assert d.history_btn.isEnabled()
    d.history_btn.click()
    qtbot.waitUntil(lambda: not w._busy)
    assert doc.histories[0]["id"] == 1001
    assert doc.histories[0]["values"] == [3.0, 4.0]
    w.session.set_step(1)
    assert d.model.rows[2]["stress.xx"] == 4.0
