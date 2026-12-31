"""The navigation cube and the Z-up view table it shares with the ribbon."""

import importlib.util

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui", reason="needs meshioplusplus-gui")

from meshioplusplus_gui.views import (  # noqa: E402
    BUTTONS,
    HOME,
    SPAN,
    VIEWS,
    between,
    cube_parts,
    frame,
    is_flat,
    part_name,
    pick,
    rotate,
    view_up,
)

import meshioplusplus as mio  # noqa: E402

from .helpers_gl import needs_qtbot, require_offscreen_gl  # noqa: E402

needs_vtk = pytest.mark.skipif(
    importlib.util.find_spec("vtkmodules") is None, reason="needs vtk"
)


def _box(dz=1.0):
    points = [[x, y, z] for z in (0, dz) for y in (0, 1) for x in (0, 1)]
    cells = np.array([[0, 1, 3, 2, 4, 5, 7, 6]])
    return mio.Mesh(np.array(points, dtype=float), [("hexahedron", cells)])


# -- the table and the geometry --------------------------------------------------------
def test_views_are_z_up_and_right_handed():
    for name, (direction, up) in VIEWS.items():
        view = frame(direction, up)
        np.testing.assert_allclose(view @ view.T, np.eye(3), atol=1e-12)
        assert np.linalg.det(view) == pytest.approx(1)
        if name not in ("top", "bottom"):
            assert up == (0, 0, 1)
    # Looking at the front, +X is to the right.
    np.testing.assert_allclose(frame(*VIEWS["front"])[0], (1, 0, 0), atol=1e-12)
    np.testing.assert_allclose(frame(*VIEWS["top"])[0], (1, 0, 0), atol=1e-12)


def test_the_cube_has_26_parts_with_names():
    parts = cube_parts()
    sizes = sorted(np.count_nonzero(d) for d in parts)
    assert sizes == [1] * 6 + [2] * 12 + [3] * 8
    assert {len(p) for d, p in parts.items() if np.count_nonzero(d) == 1} == {8}
    names = {part_name(d) for d in parts}
    assert len(names) == 26
    assert part_name((0, -1, 0)) == "front"
    assert part_name((1, -1, 1)) == "top front right"


@pytest.mark.parametrize("direction", list(cube_parts()))
def test_every_part_is_picked_where_it_is_drawn(direction):
    view = frame(direction, view_up(direction))
    assert pick(view, 0.5, 0.5) == direction
    # And from the home view, at its own centre, when it faces the camera.
    home = frame(*HOME)
    centre = cube_parts()[direction].mean(axis=0)
    u, v = (0.5 + centre @ home[i] / (2 * SPAN) for i in (0, 1))
    if np.dot(direction, home[2]) > 0.2:
        assert pick(home, u, v) == direction


def test_buttons_do_not_cover_the_cube_or_each_other():
    home = frame(*HOME)
    for name, polygons in BUTTONS.items():
        x, y = np.mean(polygons[0], axis=0)
        if not name.startswith("roll"):
            assert pick(home, x, y) == name
        assert all(0 <= c <= 1 for polygon in polygons for p in polygon for c in p)
    assert pick(home, 0.02, 0.3) is None


def test_rotate_walks_the_camera_and_between_takes_the_short_way():
    front = frame(*VIEWS["front"])
    np.testing.assert_allclose(
        rotate(front, "right", 90), frame(*VIEWS["right"]), atol=1e-12
    )
    np.testing.assert_allclose(rotate(front, "up", 90)[2], VIEWS["top"][0], atol=1e-12)
    np.testing.assert_allclose(rotate(front, "roll", 90)[1], (1, 0, 0), atol=1e-12)
    with pytest.raises(ValueError):
        rotate(front, "sideways", 1)
    right = frame(*VIEWS["right"])
    np.testing.assert_allclose(
        between(front, right, 0.5), rotate(front, "right", 45), atol=1e-12
    )
    back = frame(*VIEWS["back"])
    middle = between(front, back, 0.5)  # a half turn has no single short way
    np.testing.assert_allclose(middle @ middle.T, np.eye(3), atol=1e-9)
    np.testing.assert_allclose(between(front, back, 1.0), back, atol=1e-12)


def test_flat_means_a_sheet_in_xy():
    assert is_flat((0, 1, 0, 2, 5, 5))
    assert not is_flat((0, 1, 0, 2, 0, 1))
    assert not is_flat((0, 1, 0, 0, 0, 0))


# -- the default camera ----------------------------------------------------------------
@needs_vtk
def test_reset_camera_is_isometric_or_top_for_a_sheet():
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session

    session = Session()
    session.add(_box(), "box")
    scene = Scene(session)
    scene.reset_camera()
    camera = scene.renderer.GetActiveCamera()
    towards = -np.array(camera.GetDirectionOfProjection())
    np.testing.assert_allclose(towards, np.array(HOME[0]) / 3**0.5, atol=1e-9)

    session = Session()
    points = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    session.add(mio.Mesh(points, [("triangle", np.array([[0, 1, 2]]))]), "sheet")
    scene = Scene(session)
    scene.reset_camera()
    camera = scene.renderer.GetActiveCamera()
    np.testing.assert_allclose(camera.GetDirectionOfProjection(), (0, 0, -1), atol=1e-9)


# -- the widget ------------------------------------------------------------------------
@pytest.fixture
def window(qtbot):
    pytest.importorskip("PySide6")
    require_offscreen_gl()
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    window.resize(1300, 850)
    window.session.add(_box(), "box")
    window.scene.reset_camera()
    window.scene.renderer.GetRenderWindow().SetSize(900, 600)
    yield window
    window.close()


def _cube(window):
    return window.viewport_grid.panes["pane_1"].nav_cube


def _click(cube, target_xy):
    u, v = target_xy
    x, y, side = cube.rectangle()
    cube._interactor.SetEventInformation(round(x + u * side), round(y + v * side), 0, 0)
    cube._interactor.LeftButtonPressEvent()
    cube._interactor.LeftButtonReleaseEvent()


@needs_qtbot
def test_clicking_parts_and_buttons_turns_the_view(window):
    cube = _cube(window)
    np.testing.assert_allclose(cube.view(), frame(*HOME), atol=1e-6)
    top = cube_parts()[(0, 0, 1)].mean(axis=0)
    _click(cube, [0.5 + top @ cube.view()[i] / (2 * SPAN) for i in (0, 1)])
    np.testing.assert_allclose(cube.view(), frame(*VIEWS["top"]), atol=1e-6)

    cube.activate((0, -1, 0))
    front = frame(*VIEWS["front"])
    np.testing.assert_allclose(cube.view(), front, atol=1e-6)
    distance = np.linalg.norm(
        np.subtract(*map(window.scene.camera_state().get, ("position", "focal_point")))
    )
    for name, axis, degrees in (
        ("right", "right", 45),
        ("left", "right", -45),
        ("up", "up", 45),
        ("down", "up", -45),
        ("roll left", "roll", 45),
        ("roll right", "roll", -45),
        ("opposite", "right", 180),
    ):
        cube.activate((0, -1, 0))
        (
            _click(cube, np.mean(BUTTONS[name][0], axis=0))
            if not name.startswith("roll")
            else cube.activate(name)
        )
        np.testing.assert_allclose(
            cube.view(), rotate(front, axis, degrees), atol=1e-6, err_msg=name
        )
    state = window.scene.camera_state()
    assert np.linalg.norm(
        np.subtract(state["position"], state["focal_point"])
    ) == pytest.approx(distance)
    _click(cube, np.mean(BUTTONS["home"][0], axis=0))
    np.testing.assert_allclose(cube.view(), frame(*HOME), atol=1e-6)


@needs_qtbot
def test_clicks_on_the_cube_do_not_reach_the_pick_modes(window):
    cube = _cube(window)
    seen = []
    for event in ("LeftButtonPressEvent", "LeftButtonReleaseEvent"):
        cube._interactor.AddObserver(event, lambda *_a, e=event: seen.append(e), 5.0)
    window.commands["faces"].trigger()
    _click(cube, (0.5, 0.5))
    assert seen == []
    assert not window.session.selection_sets
    cube._interactor.SetEventInformation(5, 5, 0, 0)
    cube._interactor.LeftButtonPressEvent()
    cube._interactor.LeftButtonReleaseEvent()
    assert seen == ["LeftButtonPressEvent", "LeftButtonReleaseEvent"]
    # Hidden, it takes no clicks at all.
    window.commands["nav_cube"].trigger()
    assert cube.rectangle() is None
    where = 900 - 80, 600 - 80
    cube._interactor.SetEventInformation(*where, 0, 0)
    cube._interactor.LeftButtonPressEvent()
    assert len(seen) == 3
    cube._interactor.LeftButtonReleaseEvent()


@needs_qtbot
def test_dragging_the_cube_orbits_and_hovering_highlights(window):
    cube = _cube(window)
    cube.activate((0, -1, 0))
    x, y, side = cube.rectangle()
    at = cube._interactor
    centre = round(x + side / 2), round(y + side / 2)
    at.SetEventInformation(*centre, 0, 0)
    at.MouseMoveEvent()
    assert cube.hovered == (0, -1, 0)
    assert cube.canvas.toolTip() == "Front view"
    at.LeftButtonPressEvent()
    at.SetEventInformation(centre[0] + 30, centre[1], 0, 0)
    at.MouseMoveEvent()
    at.LeftButtonReleaseEvent()
    view = cube.view()
    np.testing.assert_allclose(view[1], (0, 0, 1), atol=1e-6)
    assert view[2][0] < -0.3  # dragged right: the left side comes round
    at.SetEventInformation(5, 5, 0, 0)
    at.MouseMoveEvent()
    assert cube.hovered is None and cube.canvas.toolTip() == ""


@needs_qtbot
def test_the_menu_changes_projection_and_hides_the_cube(window):
    cube = _cube(window)
    actions = {a.text(): a for a in cube.menu().actions()}
    assert actions["Perspective"].isChecked()
    actions["Orthographic"].trigger()
    assert window.scene.renderer.GetActiveCamera().GetParallelProjection()
    assert window.commands["ortho"].isChecked()
    actions["Hide navigation cube"].trigger()
    assert not window.commands["nav_cube"].isChecked() and not cube.enabled
    assert window.workspace_state()["nav_cube"] is False
    window.restore_workspace({"nav_cube": True})
    assert window.commands["nav_cube"].isChecked() and cube.enabled


@needs_qtbot
def test_every_split_pane_gets_a_cube(window):
    window.viewport_grid.set_mode("2_pane")
    panes = window.viewport_grid.panes
    assert len(panes) == 2
    cubes = [pane.nav_cube for pane in panes.values()]
    assert len({id(c.window) for c in cubes}) == 2
    window.viewport_grid.show_nav_cube(False)
    assert not any(c.enabled for c in cubes)
    window.viewport_grid.set_mode("1_pane")
    assert not window.viewport_grid.panes["pane_1"].nav_cube.enabled


@needs_qtbot
def test_an_animated_turn_ends_on_the_view(window, qtbot):
    cube = _cube(window)
    cube.canvas.isVisible = lambda: True  # animate although nothing is shown
    try:
        cube.activate((1, 0, 0))
        assert cube._turn is not None
        qtbot.waitUntil(lambda: cube._turn is None, timeout=5000)
        np.testing.assert_allclose(cube.view(), frame(*VIEWS["right"]), atol=1e-6)
        # A second click during a turn adds to it.
        cube.activate("up")
        cube.activate("up")
        cube.finish()
        np.testing.assert_allclose(cube.view()[2], (0, 0, 1), atol=1e-6)
        cube.reduce_motion = lambda: True
        cube.activate((0, 1, 0))
        assert cube._turn is None
    finally:
        del cube.canvas.isVisible


@needs_qtbot
def test_snapshots_leave_the_cube_out(qtbot, tmp_path):
    from meshioplusplus_gui.render import Scene, capture_png
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.nav_cube import NavCube
    from PySide6.QtGui import QImage
    from PySide6.QtWidgets import QWidget
    from vtkmodules.vtkRenderingCore import vtkRenderWindow, vtkRenderWindowInteractor

    require_offscreen_gl()
    # A window of its own: a shown one draws nothing without a display.
    view = vtkRenderWindow()
    view.SetOffScreenRendering(1)
    view.SetSize(400, 300)
    interactor = vtkRenderWindowInteractor()
    interactor.SetRenderWindow(view)
    canvas = QWidget()
    canvas.resize(400, 300)
    canvas.GetRenderWindow = lambda: view
    qtbot.addWidget(canvas)
    session = Session()
    session.add(_box(), "box")
    scene = Scene(session)
    view.AddRenderer(scene.renderer)
    scene.sync()
    scene.reset_camera()
    cube = NavCube(scene, canvas)

    def picture(name):
        capture_png(view, scene.renderer, tmp_path / name)
        return QImage(str(tmp_path / name))

    snapshot = picture("with.png")
    assert cube.renderer.GetDraw()  # back on the screen afterwards
    cube.renderer.overlay_control = False
    assert picture("seen.png") != snapshot  # it would show if not left out
    cube.renderer.overlay_control = True
    cube.set_enabled(False)
    assert picture("without.png") == snapshot
