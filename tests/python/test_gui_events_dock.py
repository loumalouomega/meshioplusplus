"""The limit-events dock: compute, select, step and export (offscreen Qt)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")


class _Bar:
    def __init__(self):
        self.times = []

    def seek_time(self, t):
        self.times.append(t)


class _Window:
    pass


@pytest.fixture
def dock(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.events_dock import EventsDock
    from PySide6.QtWidgets import QMainWindow

    import meshioplusplus as mio

    win = QMainWindow()
    win.session = Session()
    win.time_bar = _Bar()
    doc = win.session.add(mio.Mesh(np.zeros((1, 3)), []), "m")
    t = list(range(12))
    v = [0, 20, 0, 0, 20, 0, 0, 0, 20, 0, 0, 0]
    doc.histories.append(dict(label="h", times=t, values=v))
    d = EventsDock(win)
    qtbot.addWidget(win)
    d.upper.setValue(10)
    d.interp.setCurrentIndex(1)
    return d


def test_compute_select_step_loop_export(dock, tmp_path):
    dock.compute()
    assert dock.table.rowCount() == 3
    assert dock.window.time_bar.times[-1] == 1.0  # first row auto-selected
    dock.step(1)
    assert dock.window.time_bar.times[-1] == 4.0
    dock.step(1)
    dock.step(1)  # past the end without loop: stays
    assert dock.window.time_bar.times[-1] == 8.0
    dock.loop.setChecked(True)
    dock.step(1)
    assert dock.window.time_bar.times[-1] == 1.0
    dock.step(-1)
    assert dock.window.time_bar.times[-1] == 8.0
    assert dock.export_table(str(tmp_path / "e.csv")) == str(tmp_path / "e.csv")
    assert (tmp_path / "e.csv").read_text().startswith("occurrence,")


def test_errors_are_shown_not_raised(dock):
    dock.window.session._require(None).histories.clear()
    dock.compute()
    assert "Plot at least one history" in dock.status.text()
    assert dock.table.rowCount() == 0


def test_band_enables_both_fields(dock):
    dock.kind.setCurrentIndex(2)
    assert dock.upper.isEnabled() and dock.lower.isEnabled()
    dock.kind.setCurrentIndex(1)
    assert not dock.upper.isEnabled()


def test_main_window_exposes_the_dock(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    assert w.events_dock.objectName() == "eventsDock"
    w.commands["events"].trigger()
    assert w.events_dock.isVisible() or not w.isVisible()


def test_duplicate_labels_sources_and_strip(dock, qtbot):
    from PySide6.QtCore import QPoint, Qt

    doc = dock.window.session.document()
    doc.histories.append(dict(doc.histories[0]))
    dock.sync()
    dock.compute()
    assert dock.result["sources"] == {"h": 0, "h (2)": 1}
    dock.source.setCurrentIndex(2)
    assert dock.table.rowCount() == 0 and dock.bar.isHidden()
    dock.compute()
    assert dock.result["sources"] == {"h": 1}
    picked = []
    dock.window._history_peak = lambda index, step: picked.append((index, step))
    _, x, width = list(dock.strip.spans())[1]
    qtbot.mouseClick(dock.strip, Qt.LeftButton, pos=QPoint(x + width // 2, 8))
    dock.go_to_source()
    assert picked == [(1, 4)]
    dock.upper.setValue(30)
    assert dock.result is None and not dock.export.isEnabled()


def test_limits_follow_document_and_reset(dock):
    session = dock.window.session
    doc = session.document()
    dock.follow_up.setValue(1.75)
    dock.save_limits()
    assert session.profiles_modified
    session.add(doc.mesh, "other")
    dock.sync()
    assert dock.upper.value() == 75
    session.activate(doc.name)
    dock.sync()
    assert dock.follow_up.value() == 1.75 and dock.upper.value() == 10
    assert dock.interp.currentData() == "hold"


def test_selection_limit_range_and_report(qtbot):
    import numpy as np
    from meshioplusplus_gui.ui.main_window import MainWindow

    import meshioplusplus as mio

    class Series(list):
        @property
        def times(self):
            return [t for t, _ in self]

    series = Series()
    for i, value in enumerate([5.0, 6.0, 90.0, 6.0, 5.0, 4.0]):
        mesh = mio.Mesh(
            np.eye(3),
            [("triangle", np.array([[0, 1, 2]]))],
            cell_data={"P": [np.array([value])]},
        )
        series.append((2 * i, mesh))
    w = MainWindow(persist_workspace=False)
    qtbot.addWidget(w)
    w.confirm_close = False
    doc = w.session.add(series[0][1], "Pulse")
    doc.series = series
    doc.saved = doc.mesh
    w.session.set_view(color_by="cell:P")
    w.session.select_cells([0])
    dock = w.events_dock
    dock.kind.setCurrentIndex(2)
    dock.from_selection()
    assert len(dock.result["sources"]) == 2 and dock.table.rowCount() == 1
    dock.follow_up.setValue(2)
    dock.set_range()
    assert (w.time_bar.start.value(), w.time_bar.end.value()) == (2, 5)
    dock.go_to_source()
    assert doc.step == 2
    dock.report()
    assert "peak 90" in w.study_report_dock.report.notes[-1]
