"""Working selection: grow, shrink, invert, undo and promote (roadmap 21.3)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")


def _folded_strip():
    xs = np.arange(6.0)
    z = np.where(xs > 3, (xs - 3) * 10, 0.0)
    pts = np.array([[x, y, z[int(x)]] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    return mio.Mesh(pts, [("quad", np.array(quads))])


@pytest.fixture
def session():
    from meshioplusplus_gui.session import Session

    s = Session()
    s.add(_folded_strip(), "plate")
    return s


def test_grow_stops_at_the_fold_and_undo_restores(session):
    session.select_cells([0])
    assert session.grow_selection(max_angle=30) == [0, 1, 2]
    assert session.grow_selection(rings=1) == [0, 1, 2, 3]
    assert session.undo_selection() == [0, 1, 2]
    assert session.undo_selection() == [0]
    assert session.redo_selection() == [0, 1, 2]


def test_stop_set_and_shrink_and_invert(session):
    session.define_selection("seam", target="element", ids=[3])
    session.select_cells([0])
    assert session.grow_selection(rings=10, stop_sets=["seam"]) == [0, 1, 2]
    assert session.shrink_selection() == [0, 1]
    assert session.invert_selection() == [2, 3, 4]
    with pytest.raises(ValueError):
        session.select_cells([99])
    session.select_cells([])
    with pytest.raises(ValueError):
        session.grow_selection()


def test_promote_creates_a_named_set(session):
    session.select_cells([1, 2])
    sel = session.promote_selection("pair")
    assert sel.ids == {1, 2} and list(session.evaluate_selection("pair")) == [1, 2]
    session.select_cells([])
    with pytest.raises(ValueError):
        session.promote_selection("none")


def test_dock_buttons(session, qtbot):
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock

    dock = SelectionSetsDock(session)
    qtbot.addWidget(dock)
    session.select_cells([0])
    assert dock.work("grow") == 2
    assert dock.work("undo") == 1
    assert dock.work("invert") == 4
    dock.name_edit.setText("rest")
    assert dock.work("save") == 4 and "rest" in session.selection_sets
    session.select_cells([])
    assert dock.work("grow") == 0 and "Select cells first" in dock.status.text()


def _flat_scene(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock

    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    s = Session()
    s.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    scene = Scene(s)
    cam = scene.renderer.GetActiveCamera()
    scene.renderer.ResetCamera(0, 5, 0, 1, 0, 0)
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    dock = SelectionSetsDock(s, scene)
    qtbot.addWidget(dock)
    return s, scene, dock


def test_rect_lasso_and_brush_pick_from_screen_positions(qtbot):
    s, scene, dock = _flat_scene(qtbot)
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    assert pos.shape == (5, 2) and np.all(np.diff(pos[:, 0]) > 0)
    mid = (pos[1, 0] + pos[2, 0]) / 2
    rect = (0, 0, mid, size[1])
    assert dock.pick_in_view("rect", rect, size=size) == 2
    assert s.working_selection() == [0, 1]
    assert dock.pick_in_view("brush", (*pos[4], 5), size=size, add=True) == 3
    assert s.working_selection() == [0, 1, 4]
    poly = [
        (pos[2, 0] - 5, 0),
        (pos[3, 0] + 5, 0),
        (pos[3, 0] + 5, 300),
        (pos[2, 0] - 5, 300),
    ]
    assert dock.pick_in_view("lasso", poly, size=size) == 2
    assert s.working_selection() == [2, 3]
    assert dock.work("undo") == 3
    with pytest.raises(ValueError):
        dock.pick_in_view("blob", rect, size=size)


def test_pick_without_a_view_size_is_explained(qtbot):
    s, scene, dock = _flat_scene(qtbot)
    assert dock.pick_in_view("rect", (0, 0, 1, 1)) == 0
    assert "no size" in dock.status.text()


def test_window_and_brush_gestures_on_the_main_window(qtbot, tmp_path, monkeypatch):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    pos = w.scene.cell_screen_positions()
    assert len(pos) == 5

    w.set_pick_mode("window")
    w.vtk_widget.SetEventInformation(0, 0)
    w._on_left_press(None, None)
    mid = int((pos[1, 0] + pos[2, 0]) / 2)
    w.vtk_widget.SetEventInformation(mid, 300)
    w._on_left_release(None, None)
    assert w.session.working_selection() == [0, 1]

    w.vtk_widget.SetEventInformation(mid, 300)  # right to left: crossing
    w._on_left_press(None, None)
    w.vtk_widget.SetEventInformation(0, 0)
    w._on_left_release(None, None)
    # cells 0-1 lie wholly inside and cell 2 is only touched: crossing takes it
    assert w.session.working_selection() == [0, 1, 2]

    w.set_pick_mode("brush")
    w.vtk_widget.SetEventInformation(int(pos[4, 0]), int(pos[4, 1]))
    w._on_left_press(None, None)
    assert w.session.working_selection() == [4]


def test_dragging_a_window_previews_what_it_would_pick(qtbot, tmp_path, monkeypatch):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    pos = w.scene.cell_screen_positions()
    mid = int((pos[1, 0] + pos[2, 0]) / 2)
    w.session.select_cells([4])
    w.set_pick_mode("window")
    w.vtk_widget.SetEventInformation(0, 0)
    w._on_left_press(None, None)
    w.PREVIEW_INTERVAL = 0.0
    w.vtk_widget.SetEventInformation(mid, 300)
    w._on_mouse_move(None, None)  # dragging: only a preview
    assert "Would pick 2 cell" in w.statusBar().currentMessage()
    assert w.session.working_selection() == [4]  # nothing committed yet
    w.vtk_widget.SetEventInformation(1, 1)  # a box too small to pick
    assert w.preview_window((0, 0), (1, 1)) == 0
    w.PREVIEW_INTERVAL = 10.0  # throttled: a second move is skipped
    w._last_preview = __import__("time").monotonic()
    w.vtk_widget.SetEventInformation(int(pos[4, 0]), 300)
    w._on_mouse_move(None, None)
    assert "Would pick 2 cell" in w.statusBar().currentMessage()
    w.vtk_widget.SetEventInformation(mid, 300)
    w._on_left_release(None, None)
    assert w.session.working_selection() == [0, 1]
    # abandoning a half-dragged box by changing mode drops the gesture
    w.vtk_widget.SetEventInformation(0, 0)
    w._on_left_press(None, None)
    w.set_pick_mode("off")
    assert w._window_start is None


def test_dragging_the_brush_paints_cells_into_the_selection(
    qtbot, tmp_path, monkeypatch
):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    pos = w.scene.cell_screen_positions()
    w.PREVIEW_INTERVAL = 0.0
    w.set_pick_mode("brush")
    w.vtk_widget.SetEventInformation(int(pos[0, 0]), int(pos[0, 1]))
    w._on_left_press(None, None)
    assert w.session.working_selection() == [0]
    for cell in (1, 2):  # the stroke moves on without releasing
        w.vtk_widget.SetEventInformation(int(pos[cell, 0]), int(pos[cell, 1]))
        w._on_mouse_move(None, None)
    assert w.session.working_selection() == [0, 1, 2]
    w._on_left_release(None, None)
    w.vtk_widget.SetEventInformation(int(pos[4, 0]), int(pos[4, 1]))
    w._on_mouse_move(None, None)  # released: moving no longer paints
    assert w.session.working_selection() == [0, 1, 2]


def test_a_dragged_lasso_selects_the_cells_inside_its_outline(
    qtbot, tmp_path, monkeypatch
):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    pos = w.scene.cell_screen_positions()
    w.PREVIEW_INTERVAL = 0.0
    w.set_pick_mode("lasso")
    x0, x1 = int(pos[1, 0]) - 20, int(pos[2, 0]) + 20  # round cells 1 and 2
    y0, y1 = int(pos[1, 1]) - 40, int(pos[1, 1]) + 40
    outline = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    w.vtk_widget.SetEventInformation(*outline[0])
    w._on_left_press(None, None)
    for point in outline[1:]:
        w.vtk_widget.SetEventInformation(*point)
        w._on_mouse_move(None, None)
    assert "Would pick 2 cell" in w.statusBar().currentMessage()
    assert w.session.working_selection() == []  # still only a preview
    w._on_left_release(None, None)
    assert w.session.working_selection() == [1, 2]
    # a click without an outline picks nothing and leaves the selection alone
    w.vtk_widget.SetEventInformation(5, 5)
    w._on_left_press(None, None)
    w._on_left_release(None, None)
    assert w.session.working_selection() == [1, 2]
    # changing the mode mid-outline drops it
    w._on_left_press(None, None)
    w.set_pick_mode("off")
    assert w._lasso is None


def test_dragging_moves_a_size_field_source_in_the_view_plane(
    qtbot, tmp_path, monkeypatch
):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui import viewport_drag as vd
    from meshioplusplus_gui.size_field import LineSource, Source
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    dock = w.size_field_dock
    dock.show()
    dock.sources = [
        Source([1.0, 0.5, 0.0], 0.1),
        LineSource([3.0, 0.0, 0.0], [4.0, 1.0, 0.0], 0.1),
    ]
    assert [(i, e) for i, e, _ in dock.handles()] == [(0, "a"), (1, "a"), (1, "b")]
    px, py, _ = vd.to_display(w.scene.renderer, [1.0, 0.5, 0.0])
    assert dock.grab_source(px + 3, py - 2) == (0, "a")
    assert dock.grab_source(px + 80, py) is None  # too far from any handle
    w.set_pick_mode("handles")
    w.vtk_widget.SetEventInformation(int(px), int(py))
    w._on_left_press(None, None)
    assert w._source_handle == (dock, (0, "a"))
    tx, ty, _ = vd.to_display(w.scene.renderer, [2.0, 0.25, 0.0])
    w.vtk_widget.SetEventInformation(int(round(tx)), int(round(ty)))
    w._on_mouse_move(None, None)
    moved = dock.sources[0].point
    assert moved[0] == pytest.approx(2.0, abs=0.02) and moved[1] == pytest.approx(
        0.25, abs=0.02
    )
    assert moved[2] == pytest.approx(0.0, abs=1e-6)  # depth kept
    w._on_left_release(None, None)
    assert w._source_handle is None
    # the far end of a line source can be taken as well
    bx, by, _ = vd.to_display(w.scene.renderer, [4.0, 1.0, 0.0])
    w.vtk_widget.SetEventInformation(int(bx), int(by))
    w._on_left_press(None, None)
    assert w._source_handle == (dock, (1, "b"))
    w.set_pick_mode("off")  # leaving the mode drops the grab
    assert w._source_handle is None
    w.set_pick_mode("handles")
    w.vtk_widget.SetEventInformation(0, 0)
    w._on_left_press(None, None)
    assert "No draggable point" in w.statusBar().currentMessage()


def test_pick_filters_by_cell_type(qtbot):
    from meshioplusplus_gui import selection_ops as ops

    blocks = [("triangle", 3), ("quad", 2)]
    assert ops.filter_cell_types([0, 2, 3, 4], blocks, ["quad"]) == [3, 4]
    assert ops.filter_cell_types([0, 3, 9], blocks, ["triangle", "quad"]) == [0, 3]
    assert ops.filter_cell_types([0, 3], blocks, []) == [0, 3]
    s, scene, dock = _flat_scene(qtbot)
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    mid = (pos[1, 0] + pos[2, 0]) / 2
    dock.type_filter.setText("triangle")
    assert dock.pick_in_view("rect", (0, 0, mid, size[1]), size=size) == 0
    dock.type_filter.setText("quad")
    assert dock.pick_in_view("rect", (0, 0, mid, size[1]), size=size) == 2


def test_pick_preview_counts_without_committing(qtbot):
    s, scene, dock = _flat_scene(qtbot)
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    mid = (pos[1, 0] + pos[2, 0]) / 2
    rect = (0, 0, mid, size[1])
    assert dock.pick_in_view("rect", rect, size=size, preview=True) == 2
    assert "Would pick 2" in dock.status.text()
    assert s.working_selection() == []
    assert dock.pick_in_view("rect", rect, size=size) == 2
    assert s.working_selection() == [0, 1]


def test_pick_filters_by_region(qtbot):
    s, scene, dock = _flat_scene(qtbot)
    s.documents["strip"].mesh.cell_sets = {"Left": [np.array([0, 1])]}
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    wide = (0, 0, (pos[2, 0] + pos[3, 0]) / 2, size[1])  # cells 0, 1 and 2
    assert dock.pick_in_view("rect", wide, size=size) == 3
    dock.region_filter.setText("Left")
    assert dock.pick_in_view("rect", wide, size=size) == 2
    assert s.working_selection() == [0, 1]
    dock.region_filter.setText("Nope")
    assert dock.pick_in_view("rect", wide, size=size) == 0
    assert "No cells in region" in dock.status.text()


def test_pick_filters_by_block(qtbot):
    from meshioplusplus_gui import selection_ops as ops

    blocks = [("triangle", 3), ("quad", 2)]
    assert ops.filter_blocks([0, 2, 3, 4], blocks, [1]) == [3, 4]
    assert ops.filter_blocks([0, 3], blocks, []) == [0, 3]
    with pytest.raises(ValueError, match="block 4 does not exist"):
        ops.filter_blocks([0], blocks, [4])
    s, scene, dock = _flat_scene(qtbot)
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    rect = (0, 0, (pos[1, 0] + pos[2, 0]) / 2, size[1])
    dock.block_filter.setText("0")
    assert dock.pick_in_view("rect", rect, size=size) == 2
    dock.block_filter.setText("3")
    assert dock.pick_in_view("rect", rect, size=size) == 0
    assert "does not exist" in dock.status.text()


def test_pick_filters_by_cad_entity(qtbot):
    from meshioplusplus_gui import cad

    assert cad.parse_entities("face 3, e1; F5, edge 1") == ([3, 5], [1])
    assert cad.parse_entities("") == ([], [])
    with pytest.raises(ValueError, match="expected 'face N'"):
        cad.parse_entities("face")
    s, scene, dock = _flat_scene(qtbot)
    mesh = s.documents["strip"].mesh
    sizes = [len(b.data) for b in mesh.cells]
    mesh.cell_data["cad:face"] = [
        np.array([7, 7] + [9] * (sizes[0] - 2)),
        *[np.full(n, 11) for n in sizes[1:]],
    ]
    size = (600, 300)
    pos = scene.cell_screen_positions(size=size)
    wide = (0, 0, (pos[2, 0] + pos[3, 0]) / 2, size[1])  # cells 0, 1 and 2
    assert dock.pick_in_view("rect", wide, size=size) == 3
    dock.entity_filter.setText("face 7")
    assert dock.pick_in_view("rect", wide, size=size) == 2
    assert s.working_selection() == [0, 1]
    dock.entity_filter.setText("face 99")
    assert dock.pick_in_view("rect", wide, size=size) == 0
    assert "No cells on the CAD entities" in dock.status.text()
    dock.entity_filter.setText("nonsense")
    assert dock.pick_in_view("rect", wide, size=size) == 0
    assert "expected 'face N'" in dock.status.text()


def test_dragging_moves_a_streamline_seed_end_and_closed_docks_are_ignored(
    qtbot, tmp_path, monkeypatch
):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui import viewport_drag as vd
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    sd = w.streamline_dock
    sd.start.setText("1 0.2 0")
    sd.end.setText("4 0.8 0")
    px, py, _ = vd.to_display(w.scene.renderer, [1.0, 0.2, 0.0])
    w.set_pick_mode("handles")
    w.vtk_widget.SetEventInformation(int(px), int(py))
    w._on_left_press(None, None)
    assert w._source_handle is None  # the streamline dock is closed
    sd.show()
    w._on_left_press(None, None)
    assert w._source_handle == (sd, "start")
    tx, ty, _ = vd.to_display(w.scene.renderer, [2.0, 0.6, 0.0])
    w.vtk_widget.SetEventInformation(int(round(tx)), int(round(ty)))
    w._on_mouse_move(None, None)
    x, y, z = (float(v) for v in sd.start.text().split())
    assert x == pytest.approx(2.0, abs=0.02) and y == pytest.approx(0.6, abs=0.02)
    assert z == pytest.approx(0.0, abs=1e-6) and sd.end.text() == "4 0.8 0"
    w._on_left_release(None, None)
    assert w._source_handle is None


def test_dragging_moves_a_sketch_point_and_solves_again(qtbot, tmp_path, monkeypatch):
    pytest.importorskip("vtkmodules")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    from meshioplusplus_gui import viewport_drag as vd
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    qtbot.addWidget(w)
    xs = np.arange(6.0)
    pts = np.array([[x, y, 0.0] for y in (0.0, 1.0) for x in xs])
    quads = [[i, i + 1, 6 + i + 1, 6 + i] for i in range(5)]
    w.session.add(mio.Mesh(pts, [("quad", np.array(quads))]), "strip")
    w.vtk_widget.GetRenderWindow().SetSize(600, 300)
    cam = w.scene.renderer.GetActiveCamera()
    cam.SetPosition(2.5, 0.5, 10)
    cam.SetFocalPoint(2.5, 0.5, 0)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    cam.SetParallelScale(1.5)
    sk = w.sketch_dock
    sk.normal.setText("0 0 1")
    sk.constraints.setPlainText("")
    sk.points.setPlainText("1 0\n3 0\n3 1")
    handles = sk.drag_handles()
    assert [i for i, _ in handles] == [0, 1, 2]
    px, py, _ = vd.to_display(w.scene.renderer, handles[2][1])
    assert sk.grab_source(px, py) == 2
    assert sk.grab_source(0, 0) is None
    tx, ty, _ = vd.to_display(w.scene.renderer, [4.0, 0.5, 0.0])
    xy = sk.drag_source(2, int(round(tx)), int(round(ty)))
    assert xy[0] == pytest.approx(4.0, abs=0.02)
    assert xy[1] == pytest.approx(0.5, abs=0.02)
    rows = [ln.split() for ln in sk.points.toPlainText().splitlines()]
    assert float(rows[2][0]) == pytest.approx(4.0, abs=0.02)
    assert sk.sketch is not None, sk.status.text()
    # the pick mode reaches it only while the dock is open
    w.set_pick_mode("handles")
    w.vtk_widget.SetEventInformation(int(round(tx)), int(round(ty)))
    w._on_left_press(None, None)
    assert w._source_handle is None
    sk.show()
    w._on_left_press(None, None)
    assert w._source_handle == (sk, 2)
    w._on_left_release(None, None)


def test_growth_materials_and_seams(session):
    mesh = session.document().mesh
    session.select_cells([0])
    with pytest.raises(ValueError, match="material_id"):
        session.grow_selection(stop_at_material=True)
    mesh.cell_data["material_id"] = [np.array([3, 3, 9, 3, 3])]
    assert session.grow_selection(rings=10, stop_at_material=True) == [0, 1]
    assert session.undo_selection() == [0]
    assert session.grow_selection(max_angle=90, stop_at_material=True) == [0, 1]
    session.select_cells([0, 4])
    session.define_selection("seam", target="element", ids=[1])
    assert session.grow_selection(
        rings=5, stop_at_material=True, stop_sets=["seam"]
    ) == [0, 3, 4]


def test_growth_section_materials(session):
    from types import SimpleNamespace

    mesh = session.document().mesh
    mesh.cell_sets = {
        "left": [np.array([0])],
        "middle": [np.array([1])],
        "right": [np.array([2, 3])],
    }
    session.problem = SimpleNamespace(
        sections=[
            SimpleNamespace(region=region, material=material)
            for region, material in (
                ("left", "steel"),
                ("middle", "steel"),
                ("right", "copper"),
            )
        ]
    )
    session.select_cells([0])
    assert session.grow_selection(rings=10, stop_at_material=True) == [0, 1]
    session.select_cells([3])
    assert session.grow_selection(rings=10, stop_at_material=True) == [2, 3]


@pytest.mark.parametrize("angle", [None, 90])
def test_growth_stops_at_branch_across_blocks(angle):
    from meshioplusplus_gui.session import Session

    mesh = _folded_strip()
    # A third face on the shared edge of cells 1 and 2, in another block.
    points = np.vstack([mesh.points, [2.5, 0.5, 0]])
    mesh = mio.Mesh(
        points, [("quad", mesh.cells[0].data), ("triangle", np.array([[2, 12, 8]]))]
    )
    s = Session()
    s.add(mesh, "branch")
    s.select_cells([0])
    assert s.grow_selection(rings=10, max_angle=angle, stop_at_non_manifold=True) == [
        0,
        1,
    ]
    assert s.undo_selection() == [0]
    assert s.grow_selection(rings=10, max_angle=angle) == list(range(6))


def test_growth_volume_junction():
    from meshioplusplus_gui.session import Session

    mesh = mio.Mesh(
        np.zeros((7, 3)),
        [("tetra", np.array([[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 2, 5], [0, 1, 3, 6]]))],
    )
    s = Session()
    s.add(mesh)
    s.select_cells([0])
    assert s.grow_selection(rings=4, stop_at_non_manifold=True) == [0, 3]


def test_dock_growth_options(session, qtbot):
    from meshioplusplus_gui.ui.selection_dock import SelectionSetsDock

    session.document().mesh.cell_data["material_id"] = [np.array([1, 1, 1, 2, 2])]
    dock = SelectionSetsDock(session)
    qtbot.addWidget(dock)
    session.select_cells([0])
    dock.stop_material.setChecked(True)
    dock.stop_junction.setChecked(True)
    dock.growth_rings.setValue(5)
    dock.work_buttons["grow"].click()
    assert session.working_selection() == [0, 1, 2]
    dock.work_buttons["undo"].click()
    dock.growth_mode.setCurrentIndex(1)
    dock.growth_angle.setValue(90)
    assert "90° · materials · junctions" in dock.growth_toggle.accessibleName()
    dock.work_buttons["grow"].click()
    assert session.working_selection() == [0, 1, 2]


def test_isolation_snapshot_and_restore(qtbot, monkeypatch):
    s, scene, dock = _flat_scene(qtbot)
    s.subscribe(scene.on_event)
    doc = s.document()
    mesh = doc.mesh
    mesh.cell_data["global:cell_id"] = [np.arange(100, 105)]
    dock.isolate_btn.click()
    assert "Select cells first" in dock.status.text()
    assert not dock.isolate_btn.isChecked()
    s.select_cells([1, 3])
    dock.isolate_btn.click()
    assert scene.isolated_cells == (1, 3)
    assert scene.grid().GetNumberOfCells() == 2
    assert scene.highlight_cells([0, 3]) == 1
    monkeypatch.setattr(scene, "pick_elements", lambda x, y: [("strip", 1)])
    scene.last_pick_position = (3.4, 0.3, 0)
    assert scene.query(0, 0).cell_id == 103
    assert dock.pick_in_view("rect", (0, 0, 600, 300), size=(600, 300)) == 2
    s.select_cells([3])
    assert scene.isolated_cells == (1, 3)
    dock.isolate_btn.click()
    assert scene.grid().GetNumberOfCells() == 5
    assert doc.mesh is mesh and not doc.undo
    assert s.working_selection() == [3]
    assert s.undo_selection() == [1, 3]


def test_isolation_of_interior_cell_and_document_switch():
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.vtk_adapter import PARENT_CELL

    s = Session()
    s.add(_folded_strip(), "other")
    mesh = mio.box(dims=(3, 3, 3), cell_type="hexahedron")
    mesh.cell_data["stress"] = [np.arange(27, dtype=float)]
    s.add(mesh, "solid")
    s.set_view(kind="surface", color_by="cell:stress")
    scene = Scene(s)
    s.subscribe(scene.on_event)
    s.select_cells([13])
    scene.isolate_selection()
    assert not scene.shows(s.document("other"))
    grid = scene.grid()
    assert grid.GetNumberOfCells() == 6
    for field in (PARENT_CELL, "stress"):
        assert grid.GetCellData().GetArray(field).GetRange() == (13, 13)
    assert scene.highlight_cells([13]) == 6
    assert PARENT_CELL not in mesh.cell_data
    s.set_view(show_edges=True)
    assert scene.isolated_cells == (13,)
    s.activate("other")
    assert not scene.isolated_cells
    assert scene.shows(s.document("solid"))
    assert scene.grid("solid").GetNumberOfCells() == 54


def test_restore_isolation_from_status_bar(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    w = MainWindow()
    w.confirm_close = False
    qtbot.addWidget(w)
    mesh = _folded_strip()
    mesh.cell_data["stress"] = [np.arange(5, dtype=float)]
    w.session.add(mesh, "strip")
    w.session.set_view(color_by="cell:stress")
    w.session.select_cells([2, 4])
    w.selection_dock.isolate_btn.click()
    assert not w.restore_isolation.isHidden()
    assert float(w.colour_scale.low.text()) == 2
    assert w.scene.grid().GetNumberOfCells() == 2
    w.restore_isolation.click()
    assert w.restore_isolation.isHidden()
    assert w.scene.grid().GetNumberOfCells() == 5
    assert float(w.colour_scale.low.text()) == 0
    assert w.scene._highlighted == {"strip": (2, 4)}
    w.selection_dock.isolate_btn.click()
    w.session.set_view(visible=False)
    assert w.restore_isolation.isHidden()
    assert not w.selection_dock.isolate_btn.isChecked()
