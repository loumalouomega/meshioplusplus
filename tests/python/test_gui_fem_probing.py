"""Probing and extraction in the desktop GUI: time histories at a node or
cell, the plot CSV export, the slice plane and the per-part results table."""

from __future__ import annotations

import csv

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import needs_qtbot

pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _bar():
    """A hex bar of two regions with a node vector and a cell Voigt stress."""
    mesh = mio.box(dims=(6, 2, 2), size=(3.0, 1.0, 1.0), cell_type="hexahedron")
    x = np.asarray(mesh.points, dtype=float)[:, 0]
    mesh.point_data["displacement"] = np.column_stack(
        [np.zeros_like(x), -0.01 * x**2, np.zeros_like(x)]
    )
    n = sum(len(b) for b in mesh.cells)
    stress = np.zeros((n, 6))
    stress[:, 0] = np.arange(n, dtype=float) + 1.0
    mesh.cell_data["S"] = [stress]
    centres = np.array(
        [np.asarray(mesh.points)[c].mean(axis=0)[0] for c in mesh.cells[0].data]
    )
    mesh.cell_sets = {
        "Root": [np.flatnonzero(centres < 1.5)],
        "Tip": [np.flatnonzero(centres >= 1.5)],
    }
    return mesh


def _series(tmp_path, steps=3):
    paths = []
    for step in range(steps):
        mesh = _bar()
        mesh.point_data["displacement"] *= step + 1
        mesh.cell_data["S"] = [mesh.cell_data["S"][0] * (step + 1)]
        mesh.cell_sets = {}
        path = tmp_path / f"bar_{step}.vtu"
        mio.write(path, mesh)
        paths.append(str(path))
    return sorted(paths)


# -- session -------------------------------------------------------------------------
def test_time_history_node_and_cell(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    s.open_series(_series(tmp_path), name="bar")
    events = []
    s.subscribe(lambda event, name: events.append(event))
    doc = s.document()
    tip = int(np.argmax(np.asarray(doc.mesh.points)[:, 0]))
    curve = s.time_history("node", tip + 1, "point:displacement", "y")
    base = -0.01 * 3.0**2
    np.testing.assert_allclose(curve["values"], [base, 2 * base, 3 * base])
    assert curve["times"] == [float(t) for t in doc.series.times]
    assert curve["label"] == "node %d: displacement · y" % (tip + 1)
    assert "probe" in events and "progress" in events
    assert doc.histories == [curve]
    assert doc.step == 0  # reading the steps does not move the document

    cell = s.time_history("cell", 3, "cell:S", "xx")
    assert cell["values"] == [3.0, 6.0, 9.0]
    with pytest.raises(ValueError):
        s.time_history("node", 1, "cell:S")  # a cell field at a node
    with pytest.raises(KeyError):
        s.time_history("cell", 10_000, "cell:S")
    s.clear_probes()
    assert doc.histories == []


def test_time_history_needs_a_series_and_can_be_cancelled(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_bar(), "bar")
    with pytest.raises(RuntimeError):
        s.time_history("node", 1, "point:displacement")
    s.open_series(_series(tmp_path), name="series")
    s.cancel()  # a stale request is dropped when the read starts
    assert len(s.time_history("node", 1, "point:displacement")["values"]) == 3

    def cancel_on_progress(event, name):
        if event == "progress" and s.progress[0] > 0:
            s.cancel()

    s.subscribe(cancel_on_progress)
    with pytest.raises(mio.CancelledError):
        s.time_history("node", 1, "point:displacement")
    assert len(s.document().histories) == 1


def test_export_plot_csv(tmp_path):
    from meshioplusplus_gui.session import Session, call_text

    s = Session()
    s.open_series(_series(tmp_path), name="bar")
    s.probe((0, 0.5, 0.5), (3, 0.5, 0.5), n=5, field="displacement")
    s.time_history("cell", 1, "cell:S", "von_mises")
    out = tmp_path / "plot.csv"
    s.execute(call_text("session", "export_plot_csv", str(out)))
    rows = list(csv.reader(out.open()))
    assert rows[0] == ["plot", "label", "x", "y"]
    kinds = [r[0] for r in rows[1:]]
    assert (
        kinds.count("probe") == 6
    )  # n segments, n + 1 samples and kinds.count("history") == 3
    assert rows[-1][1] == "cell 1: S · von Mises"
    assert float(rows[-1][3]) == pytest.approx(3.0)


def test_results_table_matches_the_field(tmp_path):
    from meshioplusplus_gui import results_display as rd
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_bar(), "bar")
    rows = s.results_table("cell:S", "xx")
    by = {r["group"]: r for r in rows}
    assert set(by) == {"Root", "Tip", "(all)"}
    values = np.arange(24, dtype=float) + 1.0
    total = by["(all)"]
    assert total["count"] == 24 and total["entity"] == "cell"
    assert (total["min"], total["max"]) == (1.0, 24.0)
    assert total["max_id"] == 24 and total["min_id"] == 1
    assert total["sum"] == pytest.approx(values.sum())
    assert by["Root"]["count"] + by["Tip"]["count"] == 24
    assert by["Tip"]["max"] == 24.0

    s.set_view(color_by="point:displacement", component="y")
    rows = s.results_table(group="block")  # the coloured field by default
    assert rows[-1]["entity"] == "node"
    assert rows[-1]["min"] == pytest.approx(-0.09)
    with pytest.raises(ValueError):
        s.results_table(group="nonsense")
    s.set_view(color_by="part:block")
    with pytest.raises(ValueError):
        s.results_table()

    target = tmp_path / "results.csv"
    s.results_table("cell:S", "xx", path=str(target))
    lines = list(csv.reader(target.open()))
    assert lines[0] == ["entity", *rd.TABLE_COLUMNS]
    assert len(lines) == 4


def test_slice_plane_colours_the_section():
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from vtkmodules.vtkRenderingCore import vtkRenderer, vtkRenderWindow

    s = Session()
    s.add(_bar(), "bar")
    s.set_view(color_by="cell:S", component="xx")
    win = vtkRenderWindow()
    win.SetOffScreenRendering(True)
    renderer = vtkRenderer()
    win.AddRenderer(renderer)
    scene = Scene(s, renderer)
    scene.sync()
    entry = scene._entries["bar"]
    state = scene.set_clip_plane((1.5, 0.5, 0.5), (1, 0, 0), mode="slice")
    assert state["mode"] == "slice"
    assert entry.slice.GetVisibility() and entry.slice_cells > 0
    assert entry.slice_mapper.GetArrayName() == entry.mapper.GetArrayName()
    assert entry.actor.GetProperty().GetOpacity() == pytest.approx(0.12)
    s.set_view(component="von_mises")  # the slice follows the view
    assert entry.slice_mapper.GetArrayName() == entry.mapper.GetArrayName()
    assert entry.slice.GetVisibility()
    with pytest.raises(ValueError):
        scene.set_clip_plane((0, 0, 0), (1, 0, 0), mode="other")
    scene.clear_clip_plane()
    assert not entry.slice.GetVisibility()
    assert entry.actor.GetProperty().GetOpacity() == pytest.approx(1.0)
    win.Finalize()


# -- window --------------------------------------------------------------------------
@needs_qtbot
def test_window_history_table_and_slice(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtWidgets import QFileDialog, QInputDialog

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.open_series(_series(tmp_path), name="bar")
    qtbot.waitUntil(lambda: win.doc_list.count() == 1)
    assert not win.commands["history"].isEnabled()  # nothing coloured
    win.field_box.setCurrentText("cell:S")
    assert win.commands["history"].isEnabled()

    monkeypatch.setattr(
        QInputDialog, "getText", staticmethod(lambda *a, **k: ("cell 4", True))
    )
    win.commands["history"].trigger()
    qtbot.waitUntil(lambda: not win._busy, timeout=10000)
    doc = win.session.document()
    assert win.session.log[-1] == (
        "session.time_history('cell', 4, 'cell:S', component='von_mises')"
    )
    assert len(doc.histories) == 1
    qtbot.waitUntil(lambda: win.plot_dock.history_lines == 1)
    assert win.plot_dock.csv_button.isEnabled()
    out = tmp_path / "curves.csv"
    monkeypatch.setattr(
        QFileDialog,
        "getSaveFileName",
        staticmethod(lambda *a, **k: (str(out), "CSV (*.csv)")),
    )
    win.plot_dock.csv_button.click()
    assert out.exists() and "export_plot_csv" in win.session.log[-1]

    win.commands["results_table"].trigger()
    dock = win.results_table_dock
    assert not dock.isHidden()
    assert dock.field_box.currentData() == "cell:S"
    assert dock.component_box.currentData() == "von_mises"
    assert dock.table.rowCount() == len(dock.rows) >= 1
    assert dock.text().splitlines()[0].startswith("entity\tgroup")
    dock._find_max(dock.table.rowCount() - 1)
    assert win.session.log[-1].startswith("session.find('cell', ")

    win.clip_dock.mode_box.setCurrentIndex(win.clip_dock.mode_box.findData("slice"))
    state = win.clip_dock.apply_clip()
    assert state["mode"] == "slice"
    assert "slice" in win.clip_dock.status_label.text().lower()
    win.clip_dock.clear_clip()
    win.close()


def test_histories_are_saved_with_the_project(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    s.open_series(_series(tmp_path), name="bar")
    curve = s.time_history("node", 2, "point:displacement", "y")
    groups = s.time_histories(
        "cell", None, "cell:S", "xx", statistics=("min", "mean", "max")
    )
    source = tmp_path / "sensor.csv"
    source.write_text("time,reading\n0,2\n1,4\n")
    observations = s.import_history(source, 0, [1])
    output = tmp_path / "curves.csv"
    s.export_plot_csv(str(output))
    assert "observed,Observed · sensor" in output.read_text()
    source.unlink()
    s.document().event_settings = {"upper": 75, "within": 2}
    path = tmp_path / "proj"
    s.save_project(str(path))
    t = Session()
    t.open_project(str(path))
    assert t.documents["bar"].histories == [curve, *groups, *observations]
    assert t.documents["bar"].event_settings == {"upper": 75, "within": 2}


def test_pinned_profiles_survive_project_and_csv(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    doc = s.open_series(_series(tmp_path), name="beam")
    with pytest.raises(ValueError, match="line probe"):
        s.pin_profiles()
    s.probe((-1, 0.5, 0.5), (3, 0.5, 0.5), n=8, field="displacement")
    s.pin_profiles()
    pinned = doc.pinned_profiles[0]
    assert pinned["curves"][0]["y"][0] is None
    s.set_step(2)
    assert s.profiles_modified
    path = str(tmp_path / "study")
    s.save_project(path, portable=True)
    assert not s.profiles_modified
    restored = Session()
    restored.open_project(path)
    assert restored.document().pinned_profiles == [pinned]
    csv_path = tmp_path / "profiles.csv"
    assert restored.export_plot_csv(str(csv_path)) == 18
    with csv_path.open() as stream:
        rows = list(csv.DictReader(stream))
    assert rows[-1]["plot"] == "pinned"
    assert "Step 1" in rows[-1]["label"]
    assert float(rows[8]["y"]) == pytest.approx(3 * float(rows[-1]["y"]))
    restored.unpin_profiles(0)
    assert restored.profiles_modified and restored.document().probes
    restored.pin_profiles()
    restored.clear_probes()
    assert not restored.document().pinned_profiles


@needs_qtbot
def test_timeline_modes_and_physical_time(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.timeline import TimeBar

    class Series:
        times = [0.0, 0.1, 0.35, 1.5, 2.0]

        def __len__(self):
            return len(self.times)

    bar = TimeBar()
    qtbot.addWidget(bar)
    doc = SimpleNamespace(series=Series(), step=0)
    events = []

    def seek(step, final):
        events.append((step, final))
        doc.step = step
        bar.refresh(doc)

    bar.step_requested.connect(seek)
    bar.refresh(doc)
    bar.fps.setValue(20)
    assert bar.timer.interval() == 50
    bar.start.setValue(2)
    bar.end.setValue(4)
    bar.mode.setCurrentText("Once")
    bar.play_button.click()
    bar._tick()
    bar._tick()
    assert events == [(1, False), (2, False), (3, True)]
    assert not bar.timer.isActive()
    bar.mode.setCurrentText("Ping-pong")
    bar.play_button.click()
    for _ in range(3):
        bar._tick()
    assert events[-3:] == [(2, False), (1, False), (2, False)]
    bar.pause()
    bar.mode.setCurrentText("Loop")
    bar.reverse.click()
    bar.play_button.click()
    bar._tick()
    bar._tick()
    assert events[-1] == (3, False)
    bar.time.setText("0.32")
    bar.time.returnPressed.emit()
    assert not bar.timer.isActive() and events[-1] == (2, True)
    bar.full_range()
    assert (bar.start.value(), bar.end.value()) == (1, 5)
    bar.play_button.click()
    count = len(events)
    bar.refresh(None)
    assert not bar.timer.isActive() and len(events) == count


@needs_qtbot
def test_pinned_plot_and_history_seek(qtbot, tmp_path):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    s = win.session
    doc = s.open_series(_series(tmp_path))
    s.probe((0, 0.5, 0.5), (3, 0.5, 0.5), n=5, field="displacement")
    s.time_history("cell", 1, "cell:S", "von_mises")
    bar = win.time_bar
    plot = win.plot_dock
    bar.play_button.click()
    bar._tick()
    plot.pin_button.click()
    assert not bar.timer.isActive()
    assert s.log[-2:] == ["session.set_step(1)", "session.pin_profiles()"]
    assert plot.lines == 2 and plot.history_lines == 1
    plot._jump(
        SimpleNamespace(inaxes=plot.history_axes, button=1, xdata=doc.series.times[2])
    )
    assert doc.step == 2
    assert plot.axes.lines[1].get_linestyle() == "--"
    plot.unpin_button.click()
    assert plot.lines == 1 and plot.history_lines == 1
    plot.hide()
    bar.frame.setValue(1)
    assert plot.isHidden() and doc.step == 0
    s.set_mesh(_bar())
    bar.seek(1)
    assert doc.step == 0 and doc.modified


def test_probe_nodes_original_ids_and_independent_edits():
    from meshioplusplus_gui.session import Session

    s = Session()
    mesh = _bar()
    ids = 100 + 3 * np.arange(len(mesh.points))
    mesh.point_data["mdpa:id"] = ids
    doc = s.add(mesh)
    with pytest.raises(KeyError):
        s.probe_nodes(1, 2)
    with pytest.raises(ValueError):
        s.probe_nodes(100, 100)
    assert not doc.probes
    arc, fields = s.probe_nodes(100, int(ids[-1]), n=4, field="displacement")
    assert len(arc) == 5 and list(fields) == ["displacement"]
    spec = doc.probes[0]
    assert spec.end == tuple(mesh.points[-1])
    s.pin_profiles()
    frozen = doc.pinned_profiles[0]["curves"][0]["y"].copy()
    s.update_probe(0, reverse=True, n=8)
    assert spec.start == tuple(mesh.points[-1]) and spec.n == 8
    with pytest.raises(ValueError):
        s.update_probe(0, n=0)
    s.remove_probe(0)
    assert not doc.probes
    np.testing.assert_equal(doc.pinned_profiles[0]["curves"][0]["y"], frozen)


@needs_qtbot
def test_pick_line_and_chart_sample(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    s = w.session
    doc = s.add(_bar())
    s.set_view(color_by="point:displacement")
    pick = w.commands["pick_probe"]
    pick.trigger()
    a = SimpleNamespace(document=doc.name, point=0, point_id=1)
    w._capture_probe(None)
    w._capture_probe(a)
    w._capture_probe(a)
    assert pick.isChecked() and not doc.probes
    assert w.scene._probe_marks[0][0].GetVisibility()
    w._escape_probe.trigger()
    assert not pick.isChecked() and not w.scene._probe_marks[0][0].GetVisibility()
    pick.trigger()
    w._capture_probe(a)
    n = len(doc.mesh.points)
    w._capture_probe(SimpleNamespace(document=doc.name, point=n - 1, point_id=n))
    assert not pick.isChecked()
    plot = w.plot_dock
    assert plot.selected_profile().field == "displacement"
    assert "probe_nodes" in s.log[-1]
    plot.intervals_requested.emit(0, 4)
    end = np.asarray(doc.mesh.points[-1])
    start = np.asarray(doc.mesh.points[0])
    plot._jump(
        SimpleNamespace(
            inaxes=plot.axes, button=1, xdata=0.53 * np.linalg.norm(end - start)
        )
    )
    np.testing.assert_allclose(plot.sample, (end + start) / 2)
    assert " · " in plot.sample_label
    plot.reverse_requested.emit(0)
    assert doc.probes[0].start == tuple(end)
    plot.remove_requested.emit(0)
    assert not doc.probes and plot.selected_profile() is None
    pick.trigger()
    s.add(_bar(), "another")
    assert not pick.isChecked()


@needs_qtbot
def test_probe_from_data_table(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.calculator_dock import CalculatorTableDock
    from PySide6.QtCore import QItemSelectionModel

    s = Session()
    doc = s.add(_bar())
    dock = CalculatorTableDock(s)
    qtbot.addWidget(dock)
    dock.refresh_table("node")
    dock.column.setCurrentText(next(iter(dock.model.rows.fields)))
    selection = dock.entity_table.selectionModel()
    for i in (4, 0):
        selection.select(
            dock.model.index(i, 0),
            QItemSelectionModel.Select | QItemSelectionModel.Rows,
        )
    assert dock.probe_btn.isEnabled()
    dock.probe_btn.click()
    spec = doc.probes[0]
    assert spec.field == "displacement"
    assert spec.start == tuple(doc.mesh.points[0])
    assert spec.end == tuple(doc.mesh.points[4])


@needs_qtbot
def test_statistics_locates_live_line_peak(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.curve_stats import CurveStats
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    s = w.session
    s.add(_bar())
    s.probe((0, 0.5, 0.5), (3, 0.5, 0.5), n=6)
    s.pin_profiles()
    s.probe((0, 0.5, 0.5), (1, 0.5, 0.5), n=2)
    plot = w.plot_dock

    def locate(dialog):
        assert len(dialog.rows) == 3
        dialog.table.setCurrentCell(2, 0)
        assert not dialog.maximum.isEnabled()
        dialog.table.setCurrentCell(0, 0)
        assert not dialog.remove.isEnabled()
        dialog.maximum.click()
        return dialog.result()

    monkeypatch.setattr(CurveStats, "exec", locate)
    plot.stats_button.trigger()
    assert plot.profiles.currentIndex() == 0
    np.testing.assert_allclose(plot.sample, [3, 0.5, 0.5])


@needs_qtbot
def test_keyboard_probe_and_sample_location(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.samples import SampleDialog
    from PySide6.QtWidgets import QInputDialog

    window = MainWindow()
    window.confirm_close = False
    qtbot.addWidget(window)
    doc = window.session.add(_bar())
    window.session.set_view(color_by="point:displacement")
    answers = iter(("node 1", f"node {len(doc.mesh.points)}"))
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: (next(answers), True))
    window.commands["pick_probe"].trigger()
    window.commands["find"].trigger()
    window.commands["find"].trigger()
    assert len(doc.probes) == 1
    assert "probe_nodes" in window.session.log[-1]

    def choose(dialog):
        dialog.maximum.click()
        dialog.locate.click()
        return dialog.result()

    monkeypatch.setattr(SampleDialog, "exec", choose)
    window.plot_dock.samples_button.trigger()
    assert window.plot_dock.sample is not None
