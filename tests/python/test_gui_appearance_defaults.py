"""Viewport defaults (rainbow colour map, white background, black edges) and
the colour bar keeping clear of the model in narrow views."""

import numpy as np
import pytest

pytest.importorskip("vtk")

import meshioplusplus as mio  # noqa: E402

from .helpers_gl import require_offscreen_gl  # noqa: E402


def _bar():
    mesh = mio.box(dims=(12, 4, 2), size=(3.0, 1.0, 0.25), cell_type="hexahedron")
    n = sum(len(b) for b in mesh.cells)
    mesh.cell_data["T"] = [np.linspace(0.0, 1.0, n)]
    return mesh


def test_defaults_rainbow_white_and_black_edges():
    from meshioplusplus_gui.render import COLORMAPS, Scene, lookup_table
    from meshioplusplus_gui.session import Session

    session = Session()
    doc = session.add(_bar(), "bar")
    assert doc.view.cmap == "rainbow" and "rainbow" in COLORMAPS
    scene = Scene(session)
    scene.sync()
    assert scene.renderer.GetBackground() == (1.0, 1.0, 1.0)
    assert not scene.renderer.GetGradientBackground()
    assert scene.scalar_bar.GetLabelTextProperty().GetColor() == (0.0, 0.0, 0.0)
    entry = scene._entries["bar"]
    assert entry.actor.GetProperty().GetEdgeColor() == (0.0, 0.0, 0.0)
    assert entry.edges_actor.GetProperty().GetColor() == (0.0, 0.0, 0.0)

    lut = lookup_table("rainbow")
    first, last = lut.GetTableValue(0), lut.GetTableValue(
        lut.GetNumberOfTableValues() - 1
    )
    assert first[:3] == pytest.approx((0.0, 0.0, 1.0))  # blue ...
    assert last[:3] == pytest.approx((1.0, 0.0, 0.0))  # ... to red
    reverse = lookup_table("rainbow_r")
    assert reverse.GetTableValue(0)[:3] == pytest.approx((1.0, 0.0, 0.0))

    scene.set_background((0.0, 0.0, 0.0))  # high contrast: white text
    assert scene.scalar_bar.GetTitleTextProperty().GetColor() == (1.0, 1.0, 1.0)


@pytest.mark.parametrize("size", [(260, 420), (640, 360)])
def test_the_colour_bar_never_covers_the_fitted_model(size):
    require_offscreen_gl()
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from vtkmodules.vtkRenderingCore import vtkCoordinate, vtkRenderWindow

    session = Session()
    session.add(_bar(), "bar")
    session.set_view(color_by="cell:T")
    scene = Scene(session)
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(*size)
    window.Render()
    scene.reset_camera()
    window.Render()
    assert scene.scalar_bar.GetVisibility() and scene.bar_reserve > 0

    bar_left = (1.0 - scene.bar_reserve) * size[0]
    xmin, xmax, ymin, ymax, zmin, zmax = scene._entries["bar"].actor.GetBounds()
    coord = vtkCoordinate()
    coord.SetCoordinateSystemToWorld()
    xs = []
    for corner in np.array(
        np.meshgrid([xmin, xmax], [ymin, ymax], [zmin, zmax])
    ).T.reshape(-1, 3):
        coord.SetValue(*corner)
        xs.append(coord.GetComputedDoubleDisplayValue(scene.renderer)[0])
    assert min(xs) >= 0.0
    assert max(xs) <= bar_left

    # Hiding the bar gives the room back.
    scene.configure_scalar_bar(visible=False)
    window.Render()
    assert scene.bar_reserve == 0.0
    assert scene.renderer.GetActiveCamera().GetWindowCenter() == (0.0, 0.0)


def test_small_meshes_open_with_edges_and_large_ones_without(monkeypatch):
    from meshioplusplus_gui import session as session_module
    from meshioplusplus_gui.session import Session

    session = Session()
    small = session.add(_bar(), "small")  # 96 cells
    assert small.view.show_edges
    monkeypatch.setattr(session_module, "EDGES_MAX_CELLS", 50)
    large = session.add(_bar(), "large")
    assert not large.view.show_edges
    session.execute("session.set_view(show_edges=True)")
    assert large.view.show_edges


def test_resize_preserves_a_manual_camera_but_refits_the_full_scene():
    require_offscreen_gl()
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    session = Session()
    session.add(_bar(), "bar")
    session.set_view(color_by="cell:T")
    scene = Scene(session)
    scene.sync()
    window = vtkRenderWindow()
    window.SetOffScreenRendering(1)
    window.AddRenderer(scene.renderer)
    window.SetSize(900, 420)
    scene.reset_camera()
    window.Render()
    camera = scene.renderer.GetActiveCamera()
    distance = camera.GetDistance()
    window.SetSize(260, 420)
    window.Render()
    assert camera.GetDistance() > distance
    camera.Dolly(1.3)
    custom = scene.camera_state()
    window.SetSize(900, 420)
    window.Render()
    assert scene.camera_state() == custom
    window.Finalize()
