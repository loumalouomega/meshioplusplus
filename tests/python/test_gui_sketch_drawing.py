"""Sketch drawing on a plane: loops, defects, edits and sweeps (roadmap 20.12)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import sketch_geometry as sg  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _tilted(s):
    s.sketch_start("points", points=[[0, 0, 0], [1, 0, 1], [0, 1, 0]])


def test_rounded_slot_with_island_on_a_tilted_face_reports_nesting_and_area():
    s = Session()
    _tilted(s)
    info = s.sketch_plane_info()
    assert np.allclose(np.linalg.norm(info["normal"]), 1)
    s.sketch_draw("slot 0,0 6 2")
    s.sketch_draw("circle 0,0 1")
    s.sketch_draw("circle 0,0 0.25")
    found = s.sketch_domains()
    assert [d["kind"] for d in found] == ["outer", "island"]
    slot_area = 2 * 4 * 1 + np.pi * 4
    assert np.isclose(found[0]["area"], slot_area - np.pi, rtol=0.02)
    assert np.isclose(found[1]["area"], np.pi / 16, rtol=0.02)
    assert s.sketch_defects() == []
    doc = s.sketch_extrude(0.5, [0])
    pts = np.asarray(doc.mesh.points)
    normal = np.array(info["normal"])
    height = pts @ normal
    assert np.isclose(height.max() - height.min(), 0.5)


def test_open_endpoint_is_reported_before_a_solid_is_built():
    s = Session()
    s.sketch_draw("line 0,0 2,0 2,1")
    s.sketch_draw("line @0,0 0,1")
    issues = s.sketch_defects()
    ends = sorted(d["point"] for d in issues if d["kind"] == "open endpoint")
    assert ends == [(0.0, 0.0), (0.0, 1.0)]
    assert s.sketch_domains() == []
    with pytest.raises(ValueError, match="domain"):
        s.sketch_extrude(1.0)
    s.sketch_draw("line 0,1 0,0")
    assert s.sketch_defects() == [] and len(s.sketch_domains()) == 1


def test_relative_polar_tangent_arc_and_spline():
    s = Session()
    s.sketch_draw("line 0,0 @1,0")
    s.sketch_draw("tarc 2,1")
    s.sketch_draw("line @1<90 0,2")
    ents = s._drawing()["entities"]
    assert np.allclose(ents[2]["points"][0], (2, 2))
    arc = np.asarray(ents[1]["points"])
    assert np.allclose(np.linalg.norm(arc - (1, 1), axis=1), 1.0)
    s.sketch_draw("spline 0,0 1,1 2,0")
    assert np.allclose(s._drawing()["entities"][3]["points"][-1], (2, 0))


def test_snap_reports_the_relation_and_can_be_overridden():
    s = Session()
    s.sketch_draw("line 0,0 4,0")
    s.sketch_draw("line 2,-1 2,1")
    assert s.sketch_snap(2.02, 0.01) == ((2.0, 0.0), "intersection")
    assert s.sketch_snap(2.02, 0.01, override="off")[1] == "free"
    assert s.sketch_snap(1.03, 0.02, grid=0.5)[1] == "grid"
    s.sketch_draw("circle 6,0 1")
    (x, y), relation = s.sketch_snap(5.0, 2.0, override="tangent", tol=10)
    assert relation == "tangent" and np.isclose(np.hypot(x - 6, y), 1)


def test_trim_extend_split_offset_mirror_and_undo():
    s = Session()
    s.sketch_draw("line 0,0 4,0")
    s.sketch_draw("line 1,-1 1,1")
    s.sketch_draw("line 3,-1 3,1")
    s.sketch_edit("trim", 0, (2, 0))
    pieces = [e["points"] for e in s._drawing()["entities"][:2]]
    assert pieces == [[(0, 0), (1, 0)], [(3, 0), (4, 0)]]
    s.sketch_undo()
    s.sketch_draw("line 0,3 0,2")
    s.sketch_edit("extend", 3, (0, 2))
    assert s._drawing()["entities"][3]["points"][-1] == (0.0, 0.0)
    s.sketch_edit("split", 0, (2, 0))
    assert len(s._drawing()["entities"]) == 5
    s.sketch_draw("closed 10,0 12,0 12,2 10,2")
    s.sketch_edit("offset", 5, 1.0)
    grown = np.asarray(s._drawing()["entities"][-1]["points"])
    assert np.allclose([grown.min(0), grown.max(0)], [[9, -1], [13, 3]])
    s.sketch_edit("mirror", 5, (0, 0), (0, 1))
    assert np.asarray(s._drawing()["entities"][-1]["points"])[:, 0].max() == -10


def test_crossing_overlap_and_tiny_are_located():
    ents = [
        sg.parse_entity("closed 0,0 2,2 2,0 0,2"),
        sg.parse_entity("line 5,0 6,0"),
        sg.parse_entity("line 5.5,0 7,0"),
        sg.parse_entity("line 9,0 9.00001,0"),
    ]
    kinds = {d["kind"] for d in sg.defects(ents)}
    assert {"crossing", "overlap", "tiny segment", "open endpoint"} <= kinds


def test_face_plane_and_revolve():
    import meshioplusplus as mio

    s = Session()
    s.add(
        mio.Mesh(
            [[0, 0, 1], [1, 0, 1], [0, 1, 1]], [("triangle", [[0, 1, 2]])]
        ),
        "f",
    )
    s.sketch_start("face", cell=0, document="f")
    assert np.allclose(np.abs(s.sketch_plane_info()["normal"]), [0, 0, 1])
    s.sketch_start("datum", datum="xy")
    s.sketch_draw("closed 1,0 2,0 2,1 1,1")
    doc = s.sketch_revolve((0, 0), (0, 1), 360.0, layers=24)
    r = np.hypot(*np.asarray(doc.mesh.points)[:, [0, 2]].T)
    assert np.isclose(r.min(), 1) and np.isclose(r.max(), 2)
    with pytest.raises(ValueError, match="crosses"):
        s.sketch_revolve((1.5, 0), (1.5, 1))


def test_dock(qtbot):
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    dock = win.drawing_dock
    dock.start()
    dock.command.setText("closed 0,0 2,0 2,2 0,2")
    dock.draw()
    dock.command.setText("circle 1,1 0.5")
    dock.draw()
    assert dock.entities.rowCount() == 2
    dock.check()
    assert dock.domain_list.count() == 1 and dock.issues.rowCount() == 0
    dock.entities.selectRow(1)
    dock.operation.setCurrentText("delete")
    dock.edit()
    assert dock.entities.rowCount() == 1
    dock.check()
    dock.extrude()
    assert any("sketch_extrude" in line for line in win.session.log)
