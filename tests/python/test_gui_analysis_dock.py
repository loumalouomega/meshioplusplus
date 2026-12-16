"""The tabbed analysis dock (offscreen Qt)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")


@pytest.fixture
def dock(qtbot):
    import meshioplusplus as mio
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.analysis_dock import AnalysisDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    win.session = Session()
    doc = win.session.add(mio.Mesh(np.zeros((1, 3)), []), "m")
    t = np.arange(0, 2, 0.01)
    doc.histories.append(
        dict(label="sim", times=t.tolist(), values=np.sin(2 * np.pi * 5 * t).tolist())
    )
    doc.histories.append(
        dict(
            label="obs",
            times=t.tolist(),
            values=np.sin(2 * np.pi * 5 * (t - 0.02)).tolist(),
        )
    )
    d = AnalysisDock(win)
    qtbot.addWidget(win)
    return d


def test_signals_tab(dock):
    dock.refresh()
    dock.curve.setCurrentText("sim")
    dock.reference.setCurrentText("obs")
    dock.analyse()
    text = dock.signal_out.text()
    assert "Dominant frequency: 5" in text and "lag" in text
    dock.window.session._require(None).histories.clear()
    dock.refresh()
    dock.analyse()
    assert "Cannot analyse" in dock.signal_out.text()


def test_contrast_tab(dock):
    from PySide6.QtGui import QColor

    assert dock.check_contrast() > 4.5 and "OK" in dock.contrast_out.text()
    dock.set_colors(fg=QColor("#cccccc"))
    assert "Error" in dock.contrast_out.text() or "Warning" in dock.contrast_out.text()


def test_memory_and_size_tabs(dock):
    dock.points.setValue(1000)
    dock.cells.setValue(2000)
    e = dock.estimate()
    assert e["geometry"] == 24000 and "MiB" in dock.memory_out.text()
    assert dock.gradation() == 2.0 and "exceeds" in dock.size_out.text()
    dock.sizes.setText("1")
    assert dock.gradation() is None and "Cannot check" in dock.size_out.text()


def test_main_window_exposes_the_dock(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    w.commands["analysis"].trigger()
    assert w.analysis_dock.objectName() == "analysisDock"
