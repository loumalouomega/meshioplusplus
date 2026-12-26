"""Front-only and through picking, lasso crossing, candidates and readout
(roadmap 20.10)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("PySide6")
pytest.importorskip("meshioplusplus_gui")

from meshioplusplus_gui.selection_ops import lasso_crossing  # noqa: E402
from meshioplusplus_gui.ui.main_window import MainWindow  # noqa: E402

import meshioplusplus as mio  # noqa: E402


def _plates():
    """A front plate at z=1, a back plate at z=0 and a flange folding down
    from the back plate's edge."""
    pts, cells = [], []

    def quad(corners):
        base = len(pts)
        pts.extend(corners)
        cells.append([base, base + 1, base + 2, base + 3])

    quad([[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
    quad([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]])
    quad([[1, 0, 0], [1.3, 0, -0.5], [1.3, 1, -0.5], [1, 1, 0]])
    return mio.Mesh(np.array(pts, float), [("quad", np.array(cells))])


@pytest.fixture
def window(qtbot):
    win = MainWindow()
    qtbot.addWidget(win)
    win.show()
    win.session.add(_plates(), "plates")
    win.scene.renderer.GetActiveCamera().SetPosition(0.5, 0.5, 8)
    win.scene.renderer.GetActiveCamera().SetFocalPoint(0.5, 0.5, 0)
    win.scene.renderer.GetActiveCamera().SetViewUp(0, 1, 0)
    win.scene.renderer.GetActiveCamera().SetParallelProjection(True)
    win.scene.renderer.GetActiveCamera().SetParallelScale(1.2)
    win.scene.sync()
    return win


SIZE = (400, 400)


def _screen(win, xy):
    pos = win.scene.point_screen_positions(size=SIZE)
    return pos


def test_front_only_lasso_selects_one_plate_and_through_finds_both(window):
    dock = window.selection_dock
    pos = window.scene.point_screen_positions(size=SIZE)
    front = pos[:4]
    lo, hi = front.min(axis=0) - 5, front.max(axis=0) + 5
    outline = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1])]
    assert not lasso_crossing(outline) and lasso_crossing(outline[::-1])
    dock.depth_mode.setCurrentText("visible only")
    assert dock.pick_in_view("lasso", outline, crossing=False, size=SIZE) == 1
    assert window.session.working_selection() == [0]
    dock.depth_mode.setCurrentText("through")
    assert dock.pick_in_view("lasso", outline, crossing=False, size=SIZE) == 2
    assert window.session.working_selection() == [0, 1]
    window.session.undo_selection()
    assert window.session.working_selection() == [0]


def test_growth_stops_at_the_fold(window):
    window.session.select_cells([1])
    assert window.session.grow_selection(max_angle=20.0) == [1]
    window.session.select_cells([0, 1])
    window.session.undo_selection()
    assert window.session.working_selection() == [1]


def test_part_and_node_picks(window):
    dock = window.selection_dock
    pos = window.scene.point_screen_positions(size=SIZE)
    lo, hi = pos.min(axis=0) - 5, pos.max(axis=0) + 5
    rect = (lo[0], lo[1], hi[0], hi[1])
    dock.entity_kind.setCurrentText("part")
    assert dock.pick_in_view("rect", rect, crossing=True, size=SIZE) == 3
    dock.entity_kind.setCurrentText("node")
    assert dock.pick_in_view("rect", rect, size=SIZE) == 12
    assert window.session.selection_sets["picked nodes"].target == "node"


def test_readout_and_candidates(window):
    dock = window.selection_dock
    dock.type_filter.setText("quad")
    dock.depth_mode.setCurrentText("visible only")
    assert dock.readout() == "element · visible only · types=quad"
    assert dock.filter_readout.text().endswith("types=quad")
    window.scene.renderer.GetRenderWindow().SetSize(*SIZE)
    centre = window.scene.point_screen_positions(size=window.scene.renderer.GetSize())
    x, y = centre[:4].mean(axis=0)
    found = window.scene.candidates_at(x, y)
    assert [c.cell for c in found] == [0, 1]
    assert all(c.document == "plates" and c.block == 0 for c in found)
    dock.show_candidates(found)
    assert dock.candidates.count() == 2
    assert dock.cycle_candidate(1).cell == 1
    assert dock.cycle_candidate(1).cell == 0
