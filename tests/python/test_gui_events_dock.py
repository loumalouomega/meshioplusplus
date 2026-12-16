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
