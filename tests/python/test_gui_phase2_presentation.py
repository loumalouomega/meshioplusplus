"""Tests for Phase 2 post-processing, glyphs, animation, and rendering polish (19.2)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("PySide6")
pytest.importorskip("vtkmodules")
pytest.importorskip("meshioplusplus_gui")


def _sample_field_mesh() -> mio.Mesh:
    mesh = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    pts = np.asarray(mesh.points, dtype=float)
    n = len(pts)
    # Positive scalar field for log-scale testing
    mesh.point_data["stress"] = (pts[:, 0] * 50.0 + 10.0).astype(float)
    # Uniform velocity / mode vector field
    vel = np.zeros((n, 3), dtype=float)
    vel[:, 0] = 1.0
    vel[:, 1] = 0.2 * pts[:, 0]
    mesh.point_data["U"] = vel
    # Voigt 6-component symmetric stress tensor with both tension (+x) and compression (-y)
    voigt = np.zeros((n, 6), dtype=float)
    voigt[:, 0] = 100.0
    voigt[:, 1] = -40.0
    voigt[:, 2] = 15.0
    voigt[:, 3] = 5.0
    mesh.point_data["S"] = voigt
    return mesh


def test_19_2_1_scalar_bar_editor(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.presentation_dock import PresentationDock

    session = Session()
    session.add(_sample_field_mesh(), "box")
    session.set_view(color_by="point:stress", document="box")
    scene = Scene(session)
    dock = PresentationDock(session, scene)
    qtbot.addWidget(dock)

    dock.title_edit.setText("Von Mises")
    dock.unit_edit.setText("MPa")
    dock.bands_spin.setValue(8)
    dock.labels_spin.setValue(6)
    dock.orient_combo.setCurrentText("horizontal")
    dock.log_cb.setChecked(True)
    dock.clamp_cb.setChecked(True)

    cfg = dock.apply_legend()
    assert cfg["title"] == "Von Mises"
    assert cfg["unit"] == "MPa"
    assert cfg["n_bands"] == 8
    assert cfg["log_scale"] is True
    assert scene.scalar_bar.GetTitle() == "Von Mises [MPa]"
    assert scene.scalar_bar.GetNumberOfLabels() == 6
    lut = scene._entries["box"].mapper.GetLookupTable()
    assert lut.GetNumberOfTableValues() == 8
    assert bool(lut.GetUseBelowRangeColor()) is True
    assert bool(lut.GetUseAboveRangeColor()) is True


def test_19_2_2_vector_tensor_and_streamline_actors(qtbot):
    from meshioplusplus_gui.render import Scene
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.presentation_dock import PresentationDock

    session = Session()
    session.add(_sample_field_mesh(), "box")
    scene = Scene(session)
    dock = PresentationDock(session, scene)
    qtbot.addWidget(dock)

    n_vec = dock.show_vector_glyphs("U")
    assert n_vec > 0
    assert scene._vector_actor is not None

    n_ten = dock.show_tensor_glyphs("S")
    assert n_ten > 0
    # Both tension (red) and compression (blue) principal actors created
    assert len(scene._tensor_actors) == 2

    dock.seeds_spin.setValue(4)
    dock.tube_spin.setValue(0.01)
    n_sl = dock.show_streamlines("U")
    assert n_sl > 0
    assert scene._streamline_actor is not None

    dock.clear_flow_overlays()
    assert scene._vector_actor is None
    assert len(scene._tensor_actors) == 0
    assert scene._streamline_actor is None


def test_19_2_3_modal_turntable_flythrough_and_gif_export(tmp_path):
    from meshioplusplus_gui.animation import (
        CameraKeyframe,
        assemble_video,
        export_flythrough_frames,
        export_modal_frames,
        export_turntable_frames,
        harmonic_phase_mesh,
        interpolate_camera,
    )
    from meshioplusplus_gui.session import Session
    from PIL import Image

    mesh = _sample_field_mesh()
    orig_pts = np.array(mesh.points, copy=True)

    # Harmonic phase at pi/2 has cos(pi/2) == 0; at 0 has cos(0) == 1
    m0 = harmonic_phase_mesh(mesh, "U", 0.0, amplitude=0.1)
    m_quarter = harmonic_phase_mesh(mesh, "U", math.pi / 2.0, amplitude=0.1)
    assert np.allclose(mesh.points, orig_pts)  # non-mutating
    assert np.allclose(m_quarter.points, orig_pts, atol=1e-12)
    assert not np.allclose(m0.points, orig_pts)

    # Camera keyframe smooth interpolation
    kfs = [
        CameraKeyframe(0.0, (0.0, 0.0, 5.0)),
        CameraKeyframe(1.0, (5.0, 0.0, 0.0)),
    ]
    mid = interpolate_camera(kfs, 0.5)
    assert np.allclose(mid["position"], [2.5, 0.0, 2.5])

    # Offscreen modal PNGs + GIF assembly
    modal_frames = export_modal_frames(
        mesh,
        "U",
        tmp_path / "modal",
        n_frames=4,
        amplitude=0.1,
        size=(160, 120),
        color_by="point:stress",
    )
    assert len(modal_frames) == 4
    gif_path = assemble_video(modal_frames, tmp_path / "modal.gif", fps=8)
    assert gif_path.is_file()
    with Image.open(gif_path) as im:
        assert getattr(im, "n_frames", 1) == 4

    # Offscreen turntable & flythrough frames
    session = Session()
    session.add(mesh, "box")
    tt_frames = export_turntable_frames(
        session, tmp_path / "turntable", n_frames=4, size=(160, 120)
    )
    assert len(tt_frames) == 4
    ft_frames = export_flythrough_frames(
        session, kfs, tmp_path / "fly", n_frames=3, size=(160, 120)
    )
    assert len(ft_frames) == 3


def test_19_2_4_rendering_polish_and_main_window_wiring(qtbot):
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.main_window import MainWindow

    session = Session()
    # Elevate to quadratic tetra10 to exercise nonlinear subdivision
    lin = _sample_field_mesh()
    quad = mio.convert_cells(lin, mode="elevate", order=2)
    session.add(quad, "quad_box")

    win = MainWindow(session)
    qtbot.addWidget(win)

    assert "style" in win.commands
    assert win.ribbon.tabs.count() == 7

    for preset in ("clay", "cad_crease", "metallic", "default"):
        assert win.presentation_dock.set_shading(preset) == preset

    assert win.presentation_dock.set_subdivision(2) == 2
    assert win.scene._subdivision_level == 2
    assert win.presentation_dock.set_subdivision(0) == 0

    # SSAO toggles cleanly without raising even in offscreen Xvfb
    win.presentation_dock.set_ssao(True)
    win.presentation_dock.set_ssao(False)
    assert win.scene._ssao_enabled is False
