"""Desktop field previews, extraction and measurements on reference nodes."""

from types import SimpleNamespace

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import needs_qtbot

pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _block():
    from meshioplusplus_gui.session import Session

    s = Session()
    mesh = mio.box(dims=(4, 4, 4), cell_type="hexahedron")
    x = mesh.points[:, 0].copy()
    mesh.point_data["T"] = x
    mesh.point_data["U"] = np.column_stack((x, x, -x))
    mesh.cell_data["id"] = [np.arange(64)]
    s.add(mesh, "block")
    s.set_view(color_by="point:T")
    return s


def test_threshold_and_contour_overlays():
    from meshioplusplus_gui.render import Scene

    s = _block()
    scene = Scene(s)
    s.subscribe(scene.on_event)
    for mode, count in (("any", 48), ("all", 32)):
        s.set_view(field_filter=(mode, 0, 0.5))
        assert scene.filtered_cell_count("block") == count
    s.set_view(color_by="cell:id", field_filter=("any", 10, 12))
    assert scene.filtered_cell_count("block") == 3
    s.set_view(color_by="point:U", component="z", field_filter=("iso", -0.3, -0.7))
    assert scene.filtered_cell_count("block") == 64
    s.set_view(visible=False)
    assert scene.filtered_cell_count("block") == 0
    s.set_view(visible=True, component="x")
    assert s.document().view.field_filter is None
    assert scene.filtered_cell_count("block") == 0


@pytest.mark.parametrize(
    "spec",
    [("iso",), ("iso", np.nan), ("iso", *range(33)), ("any", 2, 1), ("all", 0, np.inf)],
)
def test_bad_filter_does_not_replace_view(spec):
    s = _block()
    with pytest.raises(ValueError):
        s.set_view(field_filter=spec)
    with pytest.raises(ValueError):
        s.set_view(color_by="cell:id", field_filter=("iso", 5))
    assert s.document().view.color_by == "point:T"


def test_contour_document():
    s = _block()
    source = s.document()
    mesh = s.extract_contours("point:U", [-0.3, -0.7, -0.3], component="z")
    assert s.document().mesh is mesh and not source.view.visible
    assert s.document().view.color_by == "cell:iso:value"
    np.testing.assert_allclose(
        np.unique(np.concatenate(mesh.cell_data["iso:value"])), [-0.7, -0.3]
    )
    assert set(source.mesh.point_data) == {"T", "U"}


def test_node_dimensions_track_mesh_edits():
    s = _block()
    d = s.measure_nodes("distance", [0, 1], tolerance_band=(0, 0.1))
    assert d.status == "out_of_tolerance"
    s.set_mesh(mio.box(dims=(2, 2, 2), cell_type="hexahedron"))
    assert d.status == "stale"
    s.undo()
    assert d.status == "out_of_tolerance"
    s.redo()
    assert d.status == "stale"
    with pytest.raises(ValueError):
        s.measure_nodes("angle", [0, 1, 1])
    s.clear_dimensions()
    assert not s.dimensions


def test_project_round_trip(tmp_path):
    s = _block()
    s.measure_nodes("distance", [0, 1], label="Pitch")
    s.set_view(field_filter=("iso", 0.7, 0.3))
    s.save_project(str(tmp_path / "study"))
    restored = type(s)()
    restored.open_project(str(tmp_path / "study"))
    assert restored.document().view.field_filter == ("iso", 0.3, 0.7)
    assert restored.dimensions[0].label == "Pitch"
    assert not restored.validate_dimensions()


@needs_qtbot
def test_explorer_and_pick_sequence(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    w._confirm_discard = lambda: True
    w.session.add(_block().document().mesh, "block")
    w.session.set_view(color_by="point:T")
    w.commands["explore"].trigger()
    dock = w.field_dock
    dock.refresh()
    dock.set_interval(0, 0.5)
    dock.every.setChecked(True)
    dock.threshold()
    assert w.session.document().view.field_filter == ("all", 0, 0.5)
    from PySide6.QtWidgets import QInputDialog

    monkeypatch.setattr(QInputDialog, "getText", lambda *args: ("Cold", True))
    dock.save_set()
    assert len(w.session.evaluate_selection("Cold")) == 32
    dock.levels.setText("0.5, 0.3")
    dock.preview()
    assert w.session.document().view.field_filter == ("iso", 0.3, 0.5)
    w.commands["measure"].trigger()
    d = w.measurement_dock
    d.mode.setCurrentText("Radius")
    d.pick_button.click()
    d.capture(SimpleNamespace(document="elsewhere"))
    for i in [0, 0, 1, 5]:
        d.capture(SimpleNamespace(document="block", point=i, point_id=i + 1))
    assert not d.pick_kind
    assert w.session.dimensions[0].value == pytest.approx(0.25 / np.sqrt(2))
    d.export_csv(tmp_path / "measure.csv")
    assert "radius" in (tmp_path / "measure.csv").read_text()


def test_threshold_set_follows_signed_component():
    s = _block()
    s.define_selection(
        "low",
        mode="query",
        query=dict(
            kind="threshold", field="point:U", component="z", interval=("any", -0.5, 0)
        ),
    )
    assert len(s.evaluate_selection("low")) == 48
    mesh = s.document().mesh
    mesh.point_data["U"] = -mesh.point_data["U"]
    assert len(s.evaluate_selection("low")) == 16
    s.define_selection(
        "ids",
        mode="query",
        query=dict(kind="threshold", field="cell:id", interval=("all", 2, 4)),
    )
    np.testing.assert_array_equal(s.evaluate_selection("ids"), [2, 3, 4])
