"""Working selection: grow, shrink, invert, undo and promote (roadmap 21.3)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest

import meshioplusplus as mio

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
