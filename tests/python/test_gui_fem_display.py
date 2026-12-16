"""Results display of the desktop GUI: field components (vector entries, von
Mises, principal values), the deformed shape, min / max markers and colour
range fitting."""

from __future__ import annotations

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import needs_qtbot

pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _cantilever(steps: int = 0):
    """A hexahedral bar bent downwards, with a Voigt stress per cell."""
    mesh = mio.box(dims=(10, 3, 3), size=(4.0, 1.0, 1.0), cell_type="hexahedron")
    x = np.asarray(mesh.points, dtype=float)[:, 0]
    mesh.point_data["displacement"] = np.column_stack(
        [np.zeros_like(x), -0.01 * x**2, np.zeros_like(x)]
    )
    n = sum(len(b) for b in mesh.cells)
    stress = np.zeros((n, 6))
    stress[:, 0] = np.linspace(1.0, 100.0, n)  # xx
    stress[:, 3] = 5.0  # xy
    mesh.cell_data["S"] = [stress]
    return mesh


# -- pure helpers --------------------------------------------------------------------
def test_components_match_hand_computed_values():
    from meshioplusplus_gui import results_display as rd

    assert rd.component_options(1) == []
    assert rd.component_options(3) == ["magnitude", "x", "y", "z"]
    assert "von_mises" in rd.component_options(6)
    assert rd.default_component(6) == "von_mises"
    assert rd.default_component(3) is None

    vec = np.array([[3.0, 4.0, 0.0], [0.0, 0.0, -2.0]])
    np.testing.assert_allclose(rd.component_values(vec, None), [5.0, 2.0])
    np.testing.assert_allclose(rd.component_values(vec, "z"), [0.0, -2.0])

    # uniaxial 100 + shear 5: von Mises sqrt(100^2 + 3*5^2)
    voigt = np.array([[100.0, 0, 0, 5.0, 0, 0]])
    assert rd.component_values(voigt, "von_mises")[0] == pytest.approx(
        np.sqrt(100.0**2 + 3 * 25.0)
    )
    half = 50.0
    radius = np.hypot(half, 5.0)
    assert rd.component_values(voigt, "principal_max")[0] == pytest.approx(
        half + radius
    )
    assert rd.component_values(voigt, "principal_min")[0] == pytest.approx(
        half - radius
    )
    assert rd.component_values(voigt, "xy")[0] == 5.0
    with pytest.raises(ValueError):
        rd.component_values(vec, "von_mises")


def test_ids_prefer_the_readers_original_numbers():
    from meshioplusplus_gui import results_display as rd

    mesh = _cantilever()
    assert rd.id_source(mesh, "node") is None
    assert rd.entity_ids(mesh, "node")[0] == 1  # 1-based by default
    mesh.point_data["nastran:nid"] = np.arange(len(mesh.points)) + 1000
    n = sum(len(b) for b in mesh.cells)
    mesh.cell_data["nastran:eid"] = [np.arange(n) + 5000]
    assert rd.id_source(mesh, "node") == "nastran:nid"
    assert rd.index_of_id(mesh, "node", 1003) == 3
    assert rd.entity_ids(mesh, "cell")[2] == 5002
    with pytest.raises(KeyError):
        rd.index_of_id(mesh, "cell", 1)


def test_auto_warp_scale_and_default_displacement():
    from meshioplusplus_gui import results_display as rd

    mesh = _cantilever()
    assert rd.default_displacement(mesh) == "displacement"
    scale = rd.auto_warp_scale(mesh, "displacement")
    largest = np.linalg.norm(mesh.point_data["displacement"], axis=1).max()
    # the largest displacement becomes about a tenth of the diagonal
    assert scale * largest == pytest.approx(0.1 * rd.bbox_diagonal(mesh), rel=0.05)
    mesh.point_data["displacement"][:] = 0.0
    assert rd.auto_warp_scale(mesh, "displacement") == 1.0


# -- session -------------------------------------------------------------------------
def test_tensor_fields_default_to_von_mises_and_components_follow_the_field():
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_cantilever(), "bar")
    s.set_view(color_by="cell:S")
    assert s.document().view.component == "von_mises"
    s.set_view(component="principal_max")
    s.set_view(color_by="point:displacement")
    assert s.document().view.component is None  # a vector: magnitude
    s.set_view(component="y")
    with pytest.raises(ValueError, match="no component"):
        s.set_view(component="von_mises")
    s.set_view(color_by=None)
    assert s.document().view.component is None
    with pytest.raises(ValueError, match="needs a color_by"):
        s.set_view(component="x")


def test_deform_is_display_only_and_replays(tmp_path):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    mesh = _cantilever()
    s = Session()
    s.add(mesh, "bar")
    scene = Scene(s)
    s.execute("session.deform()")
    view = s.document().view
    assert view.warp_field == "displacement" and view.show_undeformed
    assert view.warp_scale > 1.0
    scene.sync()
    entry = scene._entries["bar"]
    drawn = np.array(
        [entry.grid.GetPoint(i) for i in range(entry.grid.GetNumberOfPoints())]
    )
    tip = mesh.point_data["displacement"][:, 1].min()
    assert drawn[:, 1].min() == pytest.approx(view.warp_scale * tip)  # moved...
    np.testing.assert_array_equal(s.document().mesh.points, mesh.points)  # ...on screen
    assert entry.ghost.GetVisibility()
    assert entry.ghost.GetMapper().GetInput().GetNumberOfCells() > 0

    s.execute("session.set_view(warp_scale=1.0)")
    scene.sync()
    assert entry.grid.GetPoint(0)[1] == pytest.approx(
        mesh.points[0][1] + mesh.point_data["displacement"][0][1]
    )
    s.execute("session.set_view(warp_field=None)")
    scene.sync()
    assert not entry.ghost.GetVisibility()

    macro = tmp_path / "deform.py"
    s.execute("session.deform(scale=2.0, undeformed=False)")
    s.save_macro(macro)
    t = Session()
    t.add(_cantilever(), "bar")
    t.run_macro(str(macro))
    assert t.document().view.warp_scale == 2.0
    assert not t.document().view.show_undeformed

    plain = Session()
    plain.add(mio.box(dims=(2, 2, 2), cell_type="tetra"), "box")
    with pytest.raises(ValueError, match="displacement"):
        plain.deform()


def test_extrema_markers_and_component_colouring():
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_cantilever(), "bar")
    scene = Scene(s)
    s.set_view(color_by="cell:S", show_extrema=True)
    ext = s.extrema()
    assert ext["max"]["entity"] == "cell"
    assert ext["max"]["value"] == pytest.approx(np.sqrt(100.0**2 + 3 * 25.0))
    assert ext["max"]["id"] == ext["max"]["index"] + 1
    scene.sync()
    entry = scene._entries["bar"]
    assert entry.derived == "S · von Mises"
    lo, hi = entry.grid.GetCellData().GetArray(entry.derived).GetRange()
    assert hi == pytest.approx(ext["max"]["value"])
    assert scene.scalar_bar.GetTitle() == "S · von Mises"
    marker, label = entry.extrema["max"]
    assert marker.GetVisibility() and label.GetVisibility()
    assert label.GetInput().strip().startswith("max 100.4 @ cell")

    # markers move with the deformed shape
    s.deform(scale=10.0)
    s.set_view(color_by="point:displacement")
    scene.sync()
    tip = s.extrema()["max"]
    assert tip["location"][1] < -1.0
    assert entry.extrema["max"][1].GetPositionCoordinate().GetValue()[
        1
    ] == pytest.approx(tip["location"][1])
    s.set_view(show_extrema=False)
    scene.sync()
    assert not entry.extrema["max"][0].GetVisibility()


def test_fit_range_modes(tmp_path):
    from meshioplusplus_gui.session import Session

    paths = []
    for step in range(3):
        mesh = _cantilever()
        mesh.point_data["displacement"] *= step + 1
        path = tmp_path / f"bar_{step}.vtu"
        mio.write(path, mesh)
        paths.append(str(path))
    s = Session()
    s.open_series(sorted(paths), name="bar")
    s.set_view(color_by="point:displacement", component="y")
    lo, hi = s.fit_range("data")
    assert hi == pytest.approx(0.0) and lo < 0
    lo_all, _ = s.fit_range("all_steps")
    assert lo_all == pytest.approx(3 * lo)
    assert s.document().view.range == (lo_all, pytest.approx(0.0, abs=1e-9))
    assert s.fit_range("auto") is None and s.document().view.range is None
    with pytest.raises(ValueError):
        s.fit_range("nonsense")


# -- window --------------------------------------------------------------------------
@needs_qtbot
def test_window_component_deform_and_markers(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_cantilever(), "bar")
    qtbot.waitUntil(lambda: win.doc_list.count() == 1)
    assert win.commands["deform"].isEnabled()
    assert win.component_box.isHidden() and win.scale_box.isHidden()
    assert not win.commands["extrema"].isEnabled()  # nothing coloured yet

    win.field_box.setCurrentText("cell:S")
    view = win.session.document().view
    assert view.component == "von_mises"
    assert win.component_box.currentText() == "von Mises"
    assert not win.component_box.isHidden()
    index = win.component_box.findData("principal_max")
    win.component_box.setCurrentIndex(index)
    assert view.component == "principal_max"
    assert win.session.log[-1] == "session.set_view(component='principal_max')"

    win.commands["deform"].trigger()
    qtbot.waitUntil(lambda: view.warp_field == "displacement")
    assert win.deform_box.currentData() == "displacement"
    assert not win.scale_box.isHidden() and not win.ghost_box.isHidden()
    assert win.scale_box.value() == pytest.approx(view.warp_scale)
    assert win.ghost_box.isEnabled() and win.ghost_box.isChecked()
    win.true_scale.click()
    assert view.warp_scale == 1.0

    win.extrema_box.setChecked(True)
    assert view.show_extrema
    assert "max" in win.extrema_label.text() and "@ cell" in win.extrema_label.text()
    win.commands["range_data"].trigger()
    qtbot.waitUntil(lambda: view.range is not None)
    assert "range fixed" in win.extrema_label.text()

    win.deform_box.setCurrentIndex(0)  # (undeformed)
    assert view.warp_field is None
    assert win.scale_box.isHidden() and win.ghost_box.isHidden()
    win.close()


def test_project_keeps_results_view(tmp_path):
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_cantilever(), "bar")
    s.set_view(color_by="cell:S", component="xy", show_extrema=True)
    s.deform(scale=3.0)
    path = tmp_path / "proj"
    s.save_project(str(path))
    t = Session()
    t.open_project(str(path))
    view = t.document().view
    assert view.component == "xy" and view.show_extrema
    assert view.warp_field == "displacement" and view.warp_scale == 3.0
