"""The Jupyter widget without a front end; tests/viewer/widget.spec.mjs has the
other half, with the same trait names."""

import io
import re

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("anywidget")

from meshioplusplus._widget import _WIDGET_ASSET  # noqa: E402


@pytest.fixture
def cube():
    """Two hexahedra after a lone triangle, so cell numbers are not the block's."""
    points = np.array(
        [[x, y, z] for z in range(3) for y in range(2) for x in range(2)], float
    )
    return mio.Mesh(
        points,
        [
            ("triangle", [[0, 1, 2]]),
            ("hexahedron", [[0, 1, 3, 2, 4, 5, 7, 6], [4, 5, 7, 6, 8, 9, 11, 10]]),
        ],
        point_data={"height": points[:, 2]},
        cell_data={"tag": [np.array([5.0]), np.array([1.0, 2.0])]},
    )


def _drawn(widget):
    return mio.read(io.BytesIO(widget.vtp), "vtp")


def test_the_surface_names_the_meshes_cells_and_points(cube):
    before = (dict(cube.point_data), dict(cube.cell_data))
    surface = _drawn(mio.mesh_widget(cube))
    points = surface.point_data["surface:parent_point"].astype(int)
    np.testing.assert_array_equal(cube.points[points], surface.points)
    cells = np.concatenate(surface.cell_data["surface:parent_cell"])
    tags = np.concatenate(surface.cell_data["tag"])
    # The boundary of the solids: five faces of each hexahedron.
    np.testing.assert_array_equal(tags, np.array([5.0, 1.0, 2.0])[cells.astype(int)])
    assert np.bincount(cells.astype(int)).tolist() == [0, 5, 5]
    assert (dict(cube.point_data), dict(cube.cell_data)) == before


def test_a_mesh_without_volumes_is_drawn_as_it_is():
    mesh = mio.Mesh(
        np.eye(4, 3), [("line", [[0, 1]]), ("triangle", [[0, 1, 2], [1, 2, 3]])]
    )
    surface = _drawn(mio.mesh_widget(mesh))
    cells = np.concatenate(surface.cell_data["surface:parent_cell"])
    assert sorted(cells.tolist()) == [0, 1, 2]


def test_color_by_becomes_the_viewers_key(cube):
    widget = mio.mesh_widget(cube, color_by="tag")
    assert widget.color_key == "cell:tag:-1"
    widget.color_by = "height"
    assert widget.color_key == "point:height:-1"
    widget.color_by = None
    assert widget.color_key == ""
    with pytest.raises(ValueError, match="no data array named 'nope'"):
        widget.color_by = "nope"
    assert widget.color_by is None
    with pytest.raises(ValueError, match="no data array"):
        mio.mesh_widget(cube, color_by="nope")


def test_clip_is_a_position_in_mesh_units(cube):
    widget = mio.mesh_widget(cube, clip=("z", 0.5))
    assert widget.clip_plane == {"axis": 2, "t": 0.25, "flip": True}
    widget.clip = ("x", 1.0, "below")
    assert widget.clip_plane == {"axis": 0, "t": 1.0, "flip": False}
    widget.clip = None
    assert widget.clip_plane is None
    for wrong in ("z", ("w", 1), ("z", 1, "left"), (3, 0.0), 4):
        with pytest.raises(ValueError, match="clip is None or"):
            widget.clip = wrong
    assert widget.clip is None


def test_time_steps_resend_the_surface_and_only_then(cube):
    later = cube.copy()
    later.points = later.points * [1.0, 1.0, 3.0]
    del later.point_data["height"]
    widget = mio.mesh_widget([cube, later], color_by="height", clip=("z", 1.0))
    sent = []
    widget.observe(lambda change: sent.append(change["new"]), "vtp")

    widget.color_by = "tag"
    widget.color_by = "height"
    widget.selection = [1]
    widget.edges = True
    assert sent == []
    widget.time_step = 1
    assert len(sent) == 1 and widget.mesh is later
    # Solid while the array is missing, back when it returns.
    assert widget.color_key == "" and widget.color_by == "height"
    assert widget.clip_plane["t"] == pytest.approx(1 / 6)
    widget.time_step = -2
    assert widget.time_step == 0 and widget.color_key == "point:height:-1"
    assert widget.selection == [1]
    with pytest.raises(Exception, match="time step 2 of 2"):
        widget.time_step = 2


def test_starting_at_a_later_step(cube):
    later = mio.Mesh(cube.points, cube.cells, point_data={"p": cube.points[:, 0]})
    widget = mio.mesh_widget([cube, later], time_step=1, color_by="p")
    assert "p" in _drawn(widget).point_data and widget.color_key == "point:p:-1"


def test_another_mesh_forgets_the_picks(cube):
    widget = mio.mesh_widget([cube, cube], time_step=1)
    widget.picked = {"cell": 1}
    widget.selection = [1, 2]
    triangle = mio.Mesh(np.eye(3), [("triangle", [[0, 1, 2]])])
    widget.mesh = triangle
    assert widget.mesh is triangle and widget.time_step == 0
    assert widget.picked is None and widget.selection == []
    assert len(_drawn(widget).points) == 3
    with pytest.raises(ValueError, match="no mesh to show"):
        widget.mesh = []


def test_view_returns_it(cube):
    widget = mio.view(cube, backend="widget", color_by="tag", height=300)
    assert widget.height == 300 and widget.color_key == "cell:tag:-1"
    with pytest.raises(ValueError, match="cannot render kind='volume'"):
        mio.view(cube, backend="widget", kind="volume")


def test_every_trait_the_front_end_uses_is_synced(cube):
    """A trait renamed on one side only would fail silently in the notebook."""
    module = _WIDGET_ASSET.read_text(encoding="utf-8")
    used = set(re.findall(r"change:(\w+)", module))
    used.discard("")
    synced = set(mio.mesh_widget(cube).traits(sync=True))
    assert {"vtp", "color_key", "clip_plane", "camera", "selection"} <= used <= synced
    assert "picked" in synced


def test_without_anywidget_the_error_names_the_extra(cube, monkeypatch):
    import sys

    from meshioplusplus import _widget

    _widget._widget_class.cache_clear()
    monkeypatch.setitem(sys.modules, "anywidget", None)
    with pytest.raises(ImportError, match=r"meshioplusplus\[widget\]"):
        mio.mesh_widget(cube)
