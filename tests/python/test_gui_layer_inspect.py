"""Narrowing channel previews and layer checks (roadmap 20.21)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _channel():
    """A channel narrowing from 2 wide to 0.3 wide, walls as a closed skin."""
    outline = [(0, 0), (8, 0), (8, 0.3), (4, 1), (4, 2), (0, 2)]
    flat = mio.triangulate_polygon_2d(np.array(outline, float), [], 0.5)
    return mio.extract_surface(mio.extrude(flat, (0, 0, 1), num_layers=1))


def test_ribbons_locate_the_first_fold():
    s = Session()
    s.add(_channel(), "walls")
    heights = [0.1, 0.1, 0.1]
    report = s.layer_ribbons((0, 0, 0.5), (0, 0, 1), heights, inward=True)
    hit = report["collision"]
    assert hit is not None and hit["layer"] == 2
    assert hit["point"][0] > 6  # in the narrow end
    assert s.layer_ribbons((0, 0, 0.5), (0, 0, 1), [0.01])["collision"] is None


def _layered(height=0.1, count=3):
    flat = mio.triangulate_polygon_2d(
        np.array([(0, 0), (2, 0), (2, 2), (0, 2)], float), [], 0.8
    )
    return flat, mio.extrude(flat, (0, 0, height * count), num_layers=count)


def test_section_verifies_count_and_height():
    s = Session()
    flat, layers = _layered()
    s.add(layers, "layers")
    probe = s.probe_layers((0.4, 0.3, 0), (0, 0, 1))
    assert probe["count"] == 3 and np.allclose(probe["heights"], 0.1)
    s.add(
        mio.Mesh(
            np.column_stack(
                [np.asarray(flat.points)[:, :2], np.zeros(len(flat.points))]
            ),
            flat.cells,
        ),
        "wall",
    )
    reach = s.layer_thickness_from_wall("wall", "layers")
    assert np.isclose(reach["mean"], 0.1)


def test_yplus_and_provider_support():
    s = Session()
    flat, _ = _layered()
    values = [np.linspace(10, 60, len(flat.cells[0]))]
    s.add(mio.Mesh(flat.points, flat.cells, cell_data={"yplus": values}), "w")
    report = s.wall_yplus("yplus", 30)
    assert report["above"] > 0 and report["below"] > 0
    with pytest.raises(KeyError):
        s.wall_yplus("nope", 30)
    out = s.layer_provider_options(
        "native", 0.01, 1.2, 5, roles={"sym": "symmetry", "in": "exclude"}
    )
    assert out["options"]["faces_left_out"] == ["in"] and not out["unsupported"]
    assert s.layer_provider_options("netgen", 0.01, 1.2, 5)["unsupported"]


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_channel(), "walls")
    dock = win.layer_check_dock
    dock.plane.setText("0 0 0.5 0 0 1")
    dock.heights.setText("0.1 0.1 0.1")
    assert dock.ribbons()["collision"]["layer"] == 2
    assert "folds" in dock.status.text()
    dock.support()
