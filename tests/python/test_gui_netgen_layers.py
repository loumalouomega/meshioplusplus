"""Netgen boundary layers with face roles (roadmap 20.21)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
cq = pytest.importorskip("cadquery")

from meshioplusplus_gui import netgen_layers as nl  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _face(shape, axis, value):
    return next(
        i
        for i, f in enumerate(shape.Faces())
        if np.isclose(f.Center().toTuple()[axis], value)
    )


def test_settings_are_checked():
    assert nl.thicknesses(0.1, 3, 2.0) == pytest.approx([0.1, 0.2, 0.4])
    with pytest.raises(ValueError):
        nl.thicknesses(0.0, 3, 1.2)


def test_channel_keeps_roles_and_truncation():
    pytest.importorskip("netgen")
    channel = cq.Workplane().box(2, 1, 0.5, centered=False).val()
    inlet, outlet = _face(channel, 0, 0.0), _face(channel, 0, 2.0)
    side_a, side_b = _face(channel, 1, 0.0), _face(channel, 1, 1.0)
    roles = {inlet: "exclude", outlet: "exclude"}
    roles.update({side_a: "symmetry", side_b: "symmetry"})
    mesh = nl.grow(
        channel, roles, first_height=0.02, layers=2, growth=1.2, max_size=0.3
    )
    points = np.asarray(mesh.points)
    types = {b.type for b in mesh.cells}
    assert {"tetra", "wedge"} <= types
    z = np.unique(np.round(points[:, 2], 4))
    # layers only on the two z walls, at the requested heights
    assert {0.02, 0.044, 0.456, 0.48} <= set(z.tolist())
    assert not np.isin([0.02, 0.044], np.round(points[:, 0], 4)).any()
    assert points.min(0) == pytest.approx([0, 0, 0])
    assert points.max(0) == pytest.approx([2, 1, 0.5])
    assert mio.compute_quality(mesh)["num_inverted"] == 0
    volume = sum(
        np.asarray(v).sum()
        for v in mio.attach_quality(mesh).cell_data["quality:volume"]
    )
    assert volume == pytest.approx(1.0, rel=1e-6)
    with pytest.raises(ValueError, match="no face"):
        nl.grow(channel, {99: "wall"}, first_height=0.1, layers=1)


def test_session_grows_netgen_layers_on_a_cad_document(qtbot):
    pytest.importorskip("netgen")
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.cad_feature("Box", length=2.0, width=1.0, height=0.5)
    dock = win.layer_check_dock
    dock.heights.setText("0.02 0.024")
    dock.size.setValue(0.3)
    assert dock.netgen()
    qtbot.waitUntil(lambda: "netgen layers" in win.session.documents, timeout=60000)


def test_session_requires_a_cad_document():
    s = Session()
    s.add(mio.box(dims=(1, 1, 1)), "m")
    with pytest.raises(ValueError, match="CAD"):
        s.netgen_layers(0.1, 2)
