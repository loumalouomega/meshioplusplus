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


def test_multi_history_single_pass_and_atomic_failures():
    from meshioplusplus_gui.session import Session

    class Series:
        times = [0.0, 1.0, 3.0]
        reads = 0

        def __len__(self):
            return 3

        def __getitem__(self, step):
            self.reads += 1
            mesh = mixed()
            if step:
                mesh.cell_data["mdpa:id"][0][:] = [13, 72]
            return self.times[step], mesh

    s = Session()
    doc = s.add(mixed())
    doc.series = Series()
    curves = s.time_histories("cell", [1001, 72, 1001, 13], "cell:stress", "xx")
    assert doc.series.reads == 3
    assert [c["id"] for c in curves] == [1001, 72, 13]
    assert curves[1]["values"] == [1, 2, 2]
    assert curves[2]["values"] == [2, 1, 1]
    with pytest.raises(KeyError):
        s.time_histories("node", [10, 31], "point:u")
    with pytest.raises(ValueError):
        s.time_histories("node", [], "point:u")

    def cancel(event, name):
        if event == "progress" and s.progress[0] > 0:
            s.cancel()

    s.subscribe(cancel)
    with pytest.raises(mio.CancelledError):
        s.time_histories("node", [20, 10], "point:u")
    assert doc.histories == curves and doc.step == 0
    s.remove_history(1)
    assert doc.histories == [curves[0], curves[2]]


def test_curve_statistics_gaps_and_restarts():
    from meshioplusplus_gui.probe import curve_statistics

    stats = curve_statistics([0, 2, 3, 5, 6], [1, -3, np.nan, 4, 4])
    assert stats["At min"] == 2 and stats["At max"] == 5
    assert stats["Samples"] == 4 and stats["Missing"] == 1
    assert stats["Mean"] == 1.5
    assert stats["RMS"] == pytest.approx(np.sqrt(42 / 4))
    assert stats["Integral"] == 2
    assert "Integral" not in curve_statistics([0, 1, 0], [1, 1, 1])
    assert curve_statistics([0], [np.inf]) == {"Missing": 1, "Samples": 0}


@needs_qtbot
def test_history_comparison_and_chart_export(qtbot, monkeypatch, tmp_path):
    from meshioplusplus_gui.ui.curve_stats import CurveStats
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import QItemSelectionModel, Qt
    from PySide6.QtWidgets import QApplication, QFileDialog

    class Series:
        times = [0.0, 2.0]

        def __len__(self):
            return 2

        def __getitem__(self, step):
            mesh = mixed()
            mesh.cell_data["stress"][1][:, 0] += step
            return self.times[step], mesh

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    doc = w.session.add(mixed(), "run", source="run")
    doc.series = Series()
    w.commands["entities"].trigger()
    d = w.calculator_dock
    d.target_combo.setCurrentText("element")
    d.column.setCurrentText("stress.xx")
    d.entity_table.sortByColumn(d.model.keys.index("stress.xx"), Qt.DescendingOrder)
    for i in [2, 0]:
        d.entity_table.selectionModel().select(
            d.model.index(i, 0), QItemSelectionModel.Select | QItemSelectionModel.Rows
        )
    d.history_btn.click()
    qtbot.waitUntil(lambda: not w._busy)
    assert [c["id"] for c in doc.histories] == [1001, 72]
    p = w.plot_dock
    assert p.history_lines == 2 and p.stats_button.isEnabled()

    def maximum(dialog):
        dialog.copy_table()
        dialog.maximum.click()
        return dialog.result()

    monkeypatch.setattr(CurveStats, "exec", maximum)
    p.stats_button.trigger()
    assert "cell 1001" in QApplication.clipboard().text()
    assert doc.step == 1
    for fmt in ["png", "svg", "pdf"]:
        out = tmp_path / f"plot.{fmt}"
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a: (str(out), ""))
        p.image_button.trigger()
        assert out.stat().st_size > 500

    def remove(dialog):
        dialog.table.setCurrentCell(1, 0)
        dialog.remove.click()
        return dialog.result()

    monkeypatch.setattr(CurveStats, "exec", remove)
    p.stats_button.trigger()
    assert len(doc.histories) == 1 and doc.histories[0]["id"] == 1001


def test_group_history_gaps_and_reordered_ids():
    from meshioplusplus_gui.session import Session

    class Series:
        times = [0.0, 1.0, 2.0]
        reads = 0

        def __len__(self):
            return 3

        def __getitem__(self, step):
            self.reads += 1
            mesh = mixed()
            if step == 1:
                mesh.cell_data["mdpa:id"][0][:] = [13, 72]
                mesh.cell_data["x"][0][:] = [-30.0, 6.0]
            if step == 2:
                mesh.cell_data["x"][0][:] = np.nan
                mesh.cell_data["x"][1][:] = np.inf
            return self.times[step], mesh

    s = Session()
    doc = s.add(mixed())
    doc.series = Series()
    low, avg, high, total = s.time_histories(
        "cell",
        [72, 13, 72],
        "cell:x",
        statistics=("min", "mean", "max", "sum"),
        group="Root",
    )
    assert doc.series.reads == 3 and doc.step == 0
    assert low["counts"] == [1, 2, 0] and low["size"] == 2
    assert low["source_ids"] == [72, 13, None]
    assert high["source_ids"] == [72, 72, None]
    np.testing.assert_allclose(avg["values"], [2, -12, np.nan])
    np.testing.assert_allclose(total["values"], [2, -24, np.nan])
    assert total["source_ids"] == [None] * 3
    with pytest.raises(ValueError):
        s.time_histories("cell", None, "cell:x", statistics=("unknown",))
    whole = s.time_histories("cell", None, "cell:x", statistics=("max",))[0]
    assert whole["source_ids"] == [1001, 1001, None]


@needs_qtbot
def test_group_history_filter_and_peak(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.curve_stats import CurveStats
    from meshioplusplus_gui.ui.main_window import MainWindow

    class Series:
        times = [0.0, 1.0, 1.0]

        def __len__(self):
            return 3

        def __getitem__(self, step):
            mesh = mixed()
            mesh.cell_data["stress"][0][1, 0] += step * 3
            mesh.cell_data["stress"][1][0, 0] += step * 10
            return self.times[step], mesh

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    doc = w.session.add(mixed(), "run", source="run")
    doc.series = Series()
    w.commands["entities"].trigger()
    d = w.calculator_dock
    d.target_combo.setCurrentText("element")
    d.column.setCurrentText("stress.xx")
    d.upper.setText("2")
    d._render_rows()
    assert d.region_history.isEnabled()
    d.region_history.menu().actions()[0].trigger()
    qtbot.waitUntil(lambda: not w._busy)
    assert len(doc.histories) == 3
    assert doc.histories[2]["values"] == [2, 5, 8]
    assert doc.histories[1]["values"] == [1.5, 3, 4.5]
    assert "statistics=" in w.session.log[-1]
    plot = w.plot_dock
    plot._inspect(SimpleNamespace(inaxes=plot.history_axes, xdata=0, ydata=2))
    assert "2/2 finite" in plot.readout.text() and "cell 13" in plot.readout.text()

    def jump(dialog):
        dialog.table.setCurrentCell(2, 0)
        assert dialog.rows[2][0]["At max source"] == "cell 13"
        dialog.maximum.click()
        return dialog.result()

    monkeypatch.setattr(CurveStats, "exec", jump)
    plot.stats_button.trigger()
    assert doc.step == 2
    assert w.session.last_result["id"] == 13
    assert w.session.last_result["entity"] == "cell"


@needs_qtbot
def test_find_coordinates_and_frame_sorted_row(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QInputDialog

    window = MainWindow()
    window.confirm_close = False
    qtbot.addWidget(window)
    window.session.add(mixed(), "parts")
    window.session.set_view(warp_field="u", warp_scale=1.0)
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("xyz 2 2 0", True))
    window.commands["find"].trigger()
    assert window.session.log[-1] == "session.find('node', 30)"
    window.commands["entities"].trigger()
    dock = window.calculator_dock
    dock.target_combo.setCurrentText("element")
    dock.entity_table.sortByColumn(dock.model.keys.index("x"), Qt.DescendingOrder)
    dock.entity_table.selectRow(0)
    qtbot.keyClick(dock.entity_table, Qt.Key_Return)
    assert window.session.last_result["id"] == 1001


@needs_qtbot
def test_chart_samples_keyboard_peak_and_missing_rows(qtbot):
    from meshioplusplus_gui.ui.panels import PlotDock
    from meshioplusplus_gui.ui.samples import SampleDialog
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication

    plot = PlotDock()
    qtbot.addWidget(plot)
    history = dict(
        times=[0, 1, 2],
        values=[1, np.nan, 7],
        label="Load",
        entity="cell",
        source_ids=[30, None, 50],
    )
    plot.refresh(
        SimpleNamespace(
            probes=[], histories=[history], series=True, time=0, pinned_profiles=[]
        )
    )
    dialog = SampleDialog(plot)
    qtbot.addWidget(dialog)
    assert dialog.model.rowCount() == 3
    assert dialog.model.index(1, 2).data() == "Missing"
    dialog.maximum.click()
    assert dialog.table.currentIndex().row() == 2
    qtbot.keyClick(dialog.table, Qt.Key_C, Qt.ControlModifier)
    assert QApplication.clipboard().text().splitlines()[-1].endswith("\t50")
    qtbot.keyClick(dialog.table, Qt.Key_Return)
    assert dialog.request == ("history", (0, 2))
