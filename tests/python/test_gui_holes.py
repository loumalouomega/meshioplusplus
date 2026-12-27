"""The recognised-holes dock."""

import json

import numpy as np
import pytest
from meshioplusplus_gui import hole_patterns
from meshioplusplus_gui.session import Session

import meshioplusplus as mio

from . import hole_plates

pytestmark = pytest.mark.skipif(
    not hasattr(mio._core, "recognize_holes"), reason="needs the C++ core"
)

FOUR = [(x, y, 3.0) for x in (15, 45) for y in (10, 30)]


def _plate():
    return hole_plates.plate(FOUR, (), (60.0, 40.0, 5.0))


def test_rows_and_outline():
    session = Session()
    session.add(_plate(), "plate")
    report = session.recognise_holes()
    rows = hole_patterns.hole_rows(report)
    assert len(rows) == 4 and {r[1] for r in rows} == {"through"}
    assert rows[0][2] == pytest.approx(6.0) and rows[0][4] == "0, 0, 1"
    (pattern,) = hole_patterns.pattern_rows(report)
    assert pattern[2] == 4 and "grid 2 x 2" in pattern[4]
    points, lines = hole_patterns.outline(report, [0])
    centre = np.asarray(report["holes"][0]["centre"])
    radii = np.linalg.norm(points[:32] - centre, axis=1)
    assert np.allclose(radii, 3.0) and len(lines) == 65
    assert np.ptp(points[:, 2]) == pytest.approx(5.0)


def test_dock(tmp_path):
    pytest.importorskip("PySide6")
    pytest.importorskip("vtk")
    from meshioplusplus_gui.ui.main_window import MainWindow
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    try:
        window.session.add(_plate(), "plate")
        dock = window.holes_dock
        assert dock.recognise()
        app.processEvents()
        assert dock.holes.rowCount() == 4 and dock.patterns.rowCount() == 1
        dock.patterns.selectRow(0)
        dock.holes.selectRow(1)
        assert dock.save(tmp_path / "holes.json")
        assert len(json.loads((tmp_path / "holes.json").read_text())["holes"]) == 4
        assert window.session.log[-1] == "session.recognise_holes(0.0)"
    finally:
        window.close()
