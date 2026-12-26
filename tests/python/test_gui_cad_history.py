"""Feature dependencies, terminations and new solid tools (roadmap 20.14)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

pytest.importorskip("cadquery")
from meshioplusplus_gui import solid  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _volume(s, name=None):
    return solid.model(s.document(name).mesh).shape.Volume()


def _top(s):
    shape = solid.model(s.document().mesh).shape
    faces = shape.Faces()
    return max(
        (i for i, f in enumerate(faces) if f.geomType() == "PLANE"),
        key=lambda i: (faces[i].normalAt().z, faces[i].Center().z),
    )


def _housing():
    s = Session()
    s.cad_feature("Box", length=80, width=50, height=20)
    s.cad_feature("Shell", thickness=3, face=_top(s))
    s.cad_feature("Rib", x=-10, y=-25, x2=-10, y2=25, z=1, thickness=2, height=10)
    s.cad_feature("Rib", x=10, y=-25, x2=10, y2=25, z=1, thickness=2, height=10)
    s.cad_feature("Hole", diameter=5, x=-30, y=0)
    s.cad_feature("PathPattern", source=4, path="0,0,0; 60,0,0", count=3)
    return s


def test_roll_back_edit_wall_and_rebuild_keeps_the_pattern_editable():
    s = _housing()
    full = _volume(s)
    s.cad_rollback(2)
    assert _volume(s) < full
    s.cad_feature("Shell", index=1, thickness=4)
    part = solid.model(s.document().mesh)
    assert part.marker == 2 and len(part.features) == 6
    s.cad_rollback(None)
    assert _volume(s) > full
    s.cad_feature("PathPattern", index=5, count=4)
    assert _volume(s) > 0


def test_deleting_the_support_lists_every_dependent():
    s = _housing()
    deps = [d["index"] for d in s.cad_dependents(0)]
    assert deps == [1, 2, 3, 4, 5]
    with pytest.raises(ValueError, match="supports"):
        s.cad_delete(0)
    assert [d["tool"] for d in s.cad_dependents(4)] == ["PathPattern"]
    with pytest.raises(ValueError, match="6 PathPattern"):
        s.cad_delete(4)
    preview = s.cad_reorder_preview(5, 0)
    assert not preview["ok"] and "cycle" in preview["reason"]
    s.cad_delete(4, cascade=True)
    assert len(solid.model(s.document().mesh).features) == 4


def test_graph_and_highlight():
    s = _housing()
    g = s.cad_graph()
    assert g[0]["children"][:2] == [1, 2]
    faces = s.cad_highlight(4)
    assert faces and s.document().selection["faces"] >= set(faces)


def test_terminations():
    s = Session()
    s.cad_feature("Box", length=10, width=10, height=10)
    top = _top(s)
    info = s.cad_extrude_preview(face=top, distance=4, end="symmetric")
    assert info["travel"] == 2 and info["backward"] == -2
    s.cad_feature("Extrude", face=top, distance=4, end="symmetric")
    assert np.isclose(_volume(s), 1200)
    s.cad_history(1, "delete")
    with pytest.raises(ValueError, match="No valid solid"):
        s.cad_feature("Extrude", face=top, distance=-1, end="through all")


def test_hole_ends_and_up_to_face():
    s = Session()
    s.cad_feature("Box", length=20, width=20, height=10)
    top = _top(s)
    s.cad_feature("Box", length=4, width=4, height=5, x=0, y=0, z=10, mode="Union")
    s.cad_feature("Hole", diameter=2, x=5, y=5, end="blind", depth=4)
    assert np.isclose(_volume(s), 4000 + 80 - np.pi * 4, rtol=1e-6)
    shape = solid.model(s.document().mesh).shape
    boss_top = _top(s)
    s.cad_feature(
        "Extrude",
        face=boss_top,
        end="offset from face",
        to_face=boss_top,
        offset=2,
    )
    assert np.isclose(_volume(s), shape.Volume() + 4 * 4 * 2)
    assert top >= 0


def test_new_tools_and_reference_candidates():
    s = Session()
    s.cad_feature("Box", length=20, width=20, height=10)
    start = _volume(s)
    side = next(
        i
        for i, f in enumerate(solid.model(s.document().mesh).shape.Faces())
        if f.normalAt().x > 0.9
    )
    s.cad_feature("Draft", faces=str(side), angle=5, neutral_z=0)
    assert _volume(s) < start
    s.cad_feature("Countersink", diameter=4, sink=8, x=0, y=0)
    s.cad_feature("VariableFillet", edge=0, radius=1, end_radius=2)
    assert solid.model(s.document().mesh).reads[3]
    found = s.cad_reference_candidates(3)
    assert found[0]["kind"] == "edge" and found[0]["candidates"][0] == 0
    with pytest.raises(ValueError, match="past the end"):
        solid.path_stations("0,0,0;10,0,0", 3, 8.0)


def test_dock_marker_and_dependents(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.run_command("session.cad_feature('Box')")
    win.run_command("session.cad_feature('Hole', diameter=4)")
    qtbot.waitUntil(lambda: bool(win.session.document()))
    dock = win.cad_model_dock if hasattr(win, "cad_model_dock") else win.cad_dock
    dock.current = None
    dock.refresh()
    dock.tree.setCurrentRow(0)
    dock.marker("cad_dependents")
    assert "Hole" in dock.info.text()
    dock.marker("cad_rollback")
    qtbot.waitUntil(lambda: solid.model(win.session.document().mesh).marker == 1)
    dock.current = None
    dock.refresh()
    assert "rolled back" in dock.tree.item(1).text()
    dock.tree.setCurrentRow(0)
    dock.marker("forward")
    qtbot.waitUntil(lambda: solid.model(win.session.document().mesh).marker is None)
    assert solid.model(win.session.document().mesh).marker is None
