"""Quantity and coordinate consistency across desktop result tools."""

import csv

import numpy as np
import pytest

import meshioplusplus as mio

units = pytest.importorskip("meshioplusplus_gui.field_units")
ROT = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]


def mesh(value, unit):
    m = mio.box(dims=(1, 1, 1))
    m.point_data["p"] = np.full(8, float(value))
    m.point_data["v"] = np.tile([1.0, 0.0, 0.0], (8, 1))
    mio.set_field_unit(m, "p", unit)
    return m


def test_catalogue_and_compare():
    from meshioplusplus_gui.reports import compare_results
    from meshioplusplus_gui.result_catalogue import ResultCatalogue

    m = mesh(1, "MPa")
    cat = ResultCatalogue()
    cat.index_mesh(m)
    assert cat.fields["point:p"]["quantity"] == "pressure"
    assert cat.fields["point:p"]["scale"] == 1e6
    assert cat.fields["point:v"]["quantity"] == "unknown"
    assert compare_results(m, mesh(1000, "kPa"), "point:p").max_abs_diff == 0
    with pytest.raises(ValueError, match="Incompatible"):
        compare_results(m, mesh(1000, "mm"), "point:p")


def test_temperatures():
    def spec(u):
        return units.describe(None, "T", u)

    assert units.convert(32, spec("degF"), spec("degC")) == pytest.approx(0)
    assert units.convert(9, spec("delta_degF"), spec("delta_K")) == pytest.approx(5)
    with pytest.raises(ValueError, match="increment"):
        units.convert(1, spec("K"), spec("delta_K"))


def test_dialog_and_rotation(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.field_units_dialog import FieldUnitsDialog

    s = Session()
    doc = s.add(mesh(1, "MPa"), "A")
    dialog = FieldUnitsDialog(doc)
    qtbot.addWidget(dialog)
    unit, axes = dialog.rows["point:v"]
    unit.setText("invalid")
    dialog.accept()
    assert "Unknown" in dialog.error.text()
    unit.setText("mm")
    axes.setText("0 1 0, -1 0 0, 0 0 1")
    dialog.accept()
    s.set_field_units(dialog.definitions)
    assert doc.field_units["point:v"]["basis"] == ROT
    b = s.add(mesh(1, "MPa"), "B")
    b.mesh.point_data["v"][:] = [0, 0.001, 0]
    s.set_field_units({"point:v": {"unit": "m"}})
    assert s.compare("A", "B", "point:v", component="y")["max_abs_diff"] == 0
    assert any("Convert" in line for line in s.log)
    stress = np.array([[1.0, 0, 0, 0, 0, 0]])
    np.testing.assert_allclose(
        units.convert(
            stress,
            units.describe(None, "S", "MPa", ROT),
            units.describe(None, "S", "kPa"),
        ),
        [[0, 1000, 0, 0, 0, 0]],
    )


def test_probe_csv(qtbot, tmp_path):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.probe_dock import ProbeDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    s = win.session = Session()
    s.add(mesh(1, "MPa"))
    s.set_field_units({"point:v": {"unit": "m", "basis": ROT}})
    dock = ProbeDock(win)
    out = tmp_path / "probe.csv"
    dock.path.setText(str(out))
    p = [[0, 0, 0], [0, 1, 0]]
    for result, unit in [
        (s.probe_path(p, "p", 2), "kPa"),
        (s.probe_path_vector(p, "v"), "mm"),
    ]:
        dock.result = result
        dock.csv_unit.setText(unit)
        assert dock.export() == out
        with out.open() as f:
            row = next(csv.DictReader(f))
        assert float(row["value"]) == 1000
        assert row["unit"] == unit


def test_legend(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    for name, value, unit in [("A", 1, "MPa"), ("B", 2000, "kPa")]:
        w.session.add(mesh(value, unit), name)
        w.session.set_view(color_by="point:p")
    grid = w.viewport_grid
    grid.set_mode("2_pane")
    grid.panes["pane_1"].show_document("A")
    pane = grid.panes["pane_2"]
    pane.show_document("B")
    grid.link_range_cb.setChecked(True)
    assert grid.linked_ranges() == {("point:p", None): (1, 2)}
    entry = pane.scene._entries["B"]
    assert entry.grid.GetPointData().GetArray("p").GetRange() == (2, 2)
    assert w.session.document("B").mesh.point_data["p"][0] == 2000
    w.session.set_field_units({"point:p": {"unit": "mm"}}, "B")
    assert grid.linked_ranges() == {}
    grid.set_mode("1_pane")
    w.close()


def test_reopen(tmp_path):
    from meshioplusplus_gui.project import load_project, save_project
    from meshioplusplus_gui.session import Session

    session = Session()
    session.add(mesh(1, "MPa"), "bar")
    session.set_field_units({"point:v": {"unit": "mm", "basis": ROT}})
    path = tmp_path / "units.mioproj"
    save_project(session, path)
    restored = Session()
    load_project(restored, path)
    assert restored.document().field_units == session.document().field_units
