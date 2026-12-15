"""Results comparison in the desktop GUI: A − B documents by ID, by
interpolation and between two steps of one series, the compare dialog and
the split view's linked colour range."""

from __future__ import annotations

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")

from .helpers_gl import needs_qtbot  # noqa: E402
from .test_gui_fem_probing import _bar, _series  # noqa: E402


def _scaled(factor: float):
    mesh = _bar()
    mesh.cell_data["S"] = [mesh.cell_data["S"][0] * factor]
    mesh.point_data["displacement"] = mesh.point_data["displacement"] * factor
    return mesh


def test_compare_by_id_scalar_component():
    from meshioplusplus_gui.session import Session, call_text

    s = Session()
    s.add(_scaled(2.0), "new")
    s.add(_scaled(1.0), "ref")
    s.execute(call_text("session", "compare", "new", "ref", "cell:S", component="xx"))
    summary = s.last_result
    doc = s.document()
    assert doc.name == "new - ref" == summary["document"]
    assert summary["alignment"] == "id"
    assert summary["max_abs_diff"] == pytest.approx(24.0)  # 2·24 − 24
    assert summary["entity"] == "cell" and summary["max_id"] == 24
    assert summary["max_rel_diff"] == pytest.approx(1.0)
    diff = np.concatenate(doc.mesh.cell_data["S_xx_diff"])
    np.testing.assert_allclose(diff, np.arange(24) + 1.0)
    view = doc.view
    assert view.color_by == "cell:S_xx_diff"
    assert view.range == (-24.0, 24.0) and view.cmap == "coolwarm"
    # The inputs are untouched.
    assert "S_xx" not in s.documents["new"].mesh.cell_data


def test_compare_vector_relative_and_errors():
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_scaled(3.0), "a")
    s.add(_scaled(1.0), "b")
    summary = s.compare("a", "b", "point:displacement", mode="relative")
    doc = s.document()
    assert doc.name == "a - b (relative)"
    assert doc.view.color_by == "point:displacement_rel"
    assert doc.view.range is None  # a vector difference has no sign
    assert doc.mesh.point_data["displacement_diff"].shape[1] == 3
    rel = doc.mesh.point_data["displacement_rel"]
    np.testing.assert_allclose(rel[np.isfinite(rel)], 2.0)
    assert summary["max_location"][0] == pytest.approx(3.0)  # the free end
    with pytest.raises(ValueError):
        s.compare("a", "b", "point:displacement", mode="ratio")
    with pytest.raises(ValueError):
        s.compare("a", "b", "part:block")
    with pytest.raises(RuntimeError):
        s.compare("a", "b", "point:displacement", step_a=1)  # not a series


def test_compare_interpolates_between_different_meshes():
    from meshioplusplus_gui.session import Session

    def linear(dims):
        mesh = mio.box(dims=dims, size=(1.0, 1.0, 1.0), cell_type="tetra")
        mesh.point_data["T"] = 2.0 * np.asarray(mesh.points)[:, 0]
        return mesh

    s = Session()
    s.add(linear((3, 3, 3)), "coarse")
    s.add(linear((5, 4, 4)), "fine")
    summary = s.compare("coarse", "fine", "point:T")
    assert summary["alignment"] == "interpolate"
    assert summary["max_abs_diff"] == pytest.approx(0.0, abs=1e-9)
    assert len(s.document().mesh.points) == len(s.documents["fine"].mesh.points)


def test_compare_two_steps_of_a_series(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    s.open_series(_series(tmp_path), name="bar")
    summary = s.compare("bar", "bar", "cell:S", "xx", step_a=2, step_b=0)
    assert summary["document"] == "bar@2 - bar@0"
    assert summary["max_abs_diff"] == pytest.approx(48.0)  # 3·24 − 24
    assert s.documents["bar"].step == 0


# -- window --------------------------------------------------------------------------
@needs_qtbot
def test_linked_range_spans_the_panes(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_scaled(1.0), "low")
    win.session.add(_scaled(4.0), "high")
    for name in ("low", "high"):
        win.session.set_view(color_by="cell:S", component="xx", document=name)
    grid = win.viewport_grid
    grid.set_mode("2_pane")
    grid.panes["pane_1"].show_document("low")
    grid.panes["pane_2"].show_document("high")
    assert grid.linked_ranges() == {}
    grid.link_range_cb.setChecked(True)
    key = ("cell:S", "xx")
    assert grid.linked_ranges() == {key: (1.0, 96.0)}
    for pane in grid.panes.values():
        assert pane.scene.shared_ranges == {key: (1.0, 96.0)}
    low = grid.panes["pane_1"].scene._entries["low"]
    assert low.mapper.GetScalarRange() == (1.0, 96.0)
    # A document with a fixed range keeps it and does not stretch the others.
    win.session.set_view(range=(0.0, 10.0), document="high")
    grid.update_linked_ranges()
    assert grid.linked_ranges() == {key: (1.0, 24.0)}
    grid.set_link_range(False)
    assert grid.panes["pane_1"].scene.shared_ranges == {}
    grid.set_mode("1_pane")
    win.close()


@needs_qtbot
def test_window_compare_dialog_and_panes(qtbot):
    from meshioplusplus_gui.ui.compare_dialog import CompareDialog
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_scaled(1.0), "ref")
    win.session.add(_scaled(2.0), "new")
    win.session.set_view(color_by="cell:S", component="von_mises")
    qtbot.waitUntil(lambda: win.doc_list.count() == 2)
    assert win.commands["compare"].isEnabled()

    dialog = CompareDialog(win.session, win)
    assert dialog.a_box.currentText() == "new"
    assert dialog.b_box.currentText() == "ref"
    assert dialog.field_box.currentData() == "cell:S"
    assert dialog.component_box.currentData() == "von_mises"
    assert not dialog.a_step.isEnabled()
    lines = dialog.commands()
    assert lines == [
        "session.compare('new', 'ref', 'cell:S', component='von_mises')",
        "session.compare('new', 'ref', 'cell:S', mode='relative',"
        " component='von_mises')",
    ]
    added = win.compare(lines)
    assert added == ["new - ref", "new - ref (relative)"]
    assert win.session.log[-2:] == lines
    grid = win.viewport_grid
    assert grid.layout_model.mode == "4_pane" and grid.layout_model.link_range
    shown = [pane.document for pane in grid.panes.values()]
    assert shown == ["new", "ref", "new - ref", "new - ref (relative)"]
    assert "max |A − B|" in win.statusBar().currentMessage()
    grid.set_mode("1_pane")
    win.close()
