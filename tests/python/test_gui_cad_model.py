"""Model creation, exact exchange, editable rebuilds and Qt sketch input."""

import math

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
pytest.importorskip("cadquery")


def _session():
    from meshioplusplus_gui.session import Session

    return Session()


def _volume(doc):
    return doc.mesh._solid_model.shape.Volume()


@pytest.mark.parametrize(
    "tool",
    [
        "Box",
        "Sphere",
        "Cylinder",
        "Cone",
        "Torus",
        "Prism",
        "Sketch",
        "Slot",
        "Revolve",
    ],
)
def test_create(tool):
    from meshioplusplus_gui import cad

    s = _session()
    doc = s.cad_feature(tool)
    assert _volume(doc) > 0
    assert cad.entity_of(doc.mesh, 0) == ("face", 0)
    assert cad.entity_of(cad.edge_overlay(doc.mesh), 0)[0] == "edge"
    if tool == "Sphere":
        assert _volume(doc) == pytest.approx(4 * math.pi * 1000 / 3)
    s.cad_surface()
    assert not hasattr(s.document().mesh, "_solid_model")
    assert s.document().mesh.cells[0].type == "triangle"


def test_rebuild_undo_and_rollback():
    s = _session()
    d = s.cad_feature("Box", length=20, width=10, height=3)
    s.cad_feature("Hole", diameter=4)
    assert _volume(d) == pytest.approx(600 - 12 * math.pi)
    s.cad_feature("Box", index=0, length=30)
    assert _volume(d) == pytest.approx(900 - 12 * math.pi)
    before = d.mesh
    with pytest.raises(ValueError, match="misses"):
        s.cad_feature("Hole", x=100)
    assert d.mesh is before
    s.cad_history(1, "toggle")
    assert _volume(d) == pytest.approx(900)
    s.undo()
    assert d.mesh is before
    s.redo()
    s.cad_history(1, "delete")
    assert len(d.mesh._solid_model.features) == 1


def test_counterbore_starts_on_local_surface():
    s = _session()
    doc = s.cad_feature("Box")
    s.cad_feature("Cylinder", radius=5, height=15, z=10)
    v = _volume(doc)
    s.cad_feature("Counterbore", diameter=4, bore=8, depth=2, x=20)
    assert v - _volume(doc) == pytest.approx(math.pi * (4 * 10 + (16 - 4) * 2))
    t = doc.mesh.cells[0].data
    edges = np.sort(t[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2))
    assert np.all(np.unique(edges, axis=0, return_counts=True)[1] == 2)


@pytest.mark.parametrize(
    "tool",
    [
        "Fillet",
        "Chamfer",
        "Extrude",
        "Move",
        "Mirror",
        "Rotate",
        "Linear",
        "Circular",
        "Scale",
    ],
)
def test_modify(tool):
    s = _session()
    d = s.cad_feature("Box", x=100)
    s.select(edges=[0])
    s.cad_feature(tool)
    assert d.mesh._solid_model.shape.isValid()
    assert not d.selection["edges"]
    if tool in ("Linear", "Circular"):
        assert len(d.mesh._solid_model.shape.Solids()) > 1


def test_boolean_exchange_and_project(tmp_path):
    s = _session()
    d = s.cad_feature("Box")
    cutter = s.cad_feature("Cylinder", mode="New", radius=4)
    s.activate(d.name)
    s.cad_feature("Combine", mode="Subtract", source=cutter.name)
    s.close(cutter.name)
    expected = 24000 - 160 * math.pi
    assert _volume(d) == pytest.approx(expected)
    for ext in (".step", ".brep", ".mppcad"):
        path = str(tmp_path / ("model" + ext))
        s.save(path, document=d.name)
        other = _session()
        loaded = other.open_cad(path)
        assert _volume(loaded) == pytest.approx(expected)
        other.cad_feature("Move", x=1)
        if ext == ".mppcad":
            other.cad_feature("Combine", index=1, mode="Intersect")
            assert _volume(loaded) == pytest.approx(160 * math.pi)
        other.save_project(str(tmp_path / ("project" + ext + ".zip")), archive=True)
        restored = _session()
        restored.open_project(str(tmp_path / ("project" + ext + ".zip")))
        assert _volume(restored.document()) == pytest.approx(_volume(loaded))
        restored.cad_feature(
            "Move", index=len(loaded.mesh._solid_model.features) - 1, x=2
        )


def test_native_cad_tab_and_sketch(qtbot):
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.profile_dialog import ProfileDialog
    from PySide6.QtCore import QPoint, Qt

    w = MainWindow()
    w._confirm_discard = lambda: True
    qtbot.addWidget(w)
    w.commands["cad_Box"].trigger()
    d = w.cad_dock
    assert d.apply.isEnabled()
    d.fields["width"].setValue(20)
    d.apply.click()
    qtbot.waitUntil(lambda: not w._busy, timeout=10000)
    assert _volume(w.session.document()) == pytest.approx(12000)
    w.commands["cad_Fillet"].trigger()
    w.session.select(edges=[1, 4])
    assert d.fields["edges"].text() == "1,4"
    d.tree.setCurrentRow(0)
    d.edit()
    assert d.fields["width"].value() == 20
    d.fields["height"].setValue(8)
    d.apply.click()
    qtbot.waitUntil(lambda: not w._busy)
    assert _volume(w.session.document()) == pytest.approx(9600)
    dialog = ProfileDialog("", False, w)
    qtbot.addWidget(dialog)
    dialog.show()
    for x, y in [(10, 10), (120, 10), (50, 100)]:
        qtbot.mouseClick(dialog.canvas, Qt.LeftButton, pos=QPoint(x, y))
    assert len(dialog.canvas.points) == 3
    assert _volume(_session().cad_feature("Sketch", profile=dialog.text())) > 0


def _recover(holes, bosses=(), size=(60.0, 40.0, 5.0), **options):
    from . import hole_plates

    s = _session()
    s.add(hole_plates.plate(holes, bosses, size), "plate")
    return s, s.recover_hole_pattern(document="plate", **options)


FOUR = [(x, y, 3.0) for x in (15, 45) for y in (10, 30)]


def _feature(doc):
    return doc.mesh._solid_model.features[0]


def _corners(shape):
    """The ends of the straight edges between the outer faces."""
    ends = [
        v.toTuple()
        for e in shape.Edges()
        if e.geomType() == "LINE"
        for v in e.Vertices()
    ]
    points = np.array(ends)
    return np.array([points.min(axis=0), points.max(axis=0)])


def test_hole_grid_diameter_keeps_centres_faces_and_a_boss():
    s, d = _recover(FOUR, [(30, 20, 4.0, 6.0)], model="grid")
    assert _feature(d)["tool"] == "HoleGrid"
    assert _feature(d)["parameters"]["diameter"] == pytest.approx(6, abs=1e-6)
    shape = d.mesh._solid_model.shape
    before, faces = shape.Volume(), len(shape.Faces())
    corners = _corners(shape)
    assert before == pytest.approx(12000 - 180 * math.pi + 96 * math.pi, rel=1e-6)
    assert len(d.selection["faces"]) == 4
    s.cad_feature("HoleGrid", index=0, diameter=8)
    after = d.mesh._solid_model.shape
    # 4 pi (4^2 - 3^2) t = 28 pi t.
    assert before - after.Volume() == pytest.approx(28 * math.pi * 5, rel=1e-5)
    assert len(after.Faces()) == faces
    np.testing.assert_allclose(_corners(after), corners, atol=1e-6)
    walls = [f for f in after.Faces() if f.geomType() == "CYLINDER"]
    centres = set()
    for f in walls:
        surface = f._geomAdaptor()
        c = getattr(surface, "Cylinder", None) or surface.BasisSurface().Cylinder
        c = c()
        if c.Radius() > 3.99 and f.Center().z < 5:
            centres.add((round(c.Location().X(), 4), round(c.Location().Y(), 4)))
    assert centres == {(15, 10), (15, 30), (45, 10), (45, 30)}


def test_hole_grid_pitch_undo_and_refusals(tmp_path):
    s, d = _recover(FOUR, [(30, 20, 4.0, 6.0)], model="grid")
    volume = _volume(d)
    p = _feature(d)["parameters"]
    long = "pitch_x" if p["pitch_x"] > 25 else "pitch_y"
    s.cad_feature("HoleGrid", index=0, **{long: 40})
    assert _volume(d) == pytest.approx(volume, rel=1e-6)
    s.undo()
    before = d.mesh
    # Off the plate, into each other, into the boss.
    for change, message in (
        ({long: 56}, "break through"),
        ({long: 5}, "overlap|break through"),
        ({"diameter": 25}, "overlap|break through"),
        ({"pitch_x": 14, "pitch_y": 0.0}, "positive"),
    ):
        with pytest.raises(ValueError, match=message):
            s.cad_feature("HoleGrid", index=0, **change)
        assert d.mesh is before
    path = str(tmp_path / "plate.mppcad")
    s.save(path, document=d.name)
    other = _session()
    again = other.open_cad(path)
    other.cad_feature("HoleGrid", index=0, diameter=8)
    assert volume - _volume(again) == pytest.approx(140 * math.pi, rel=1e-5)
    other.cad_history(0, "toggle")
    assert _volume(again) == pytest.approx(volume, rel=1e-6)
    with pytest.raises(ValueError, match="Recover"):
        other.cad_feature("HoleCircle", diameter=3)


def test_a_boss_in_the_way_is_refused():
    s, d = _recover([(15 + 15 * i, 20, 3.0) for i in range(3)], [(30, 31, 4.0, 6.0)])
    assert _feature(d)["pattern"]["row"]
    s.cad_feature("HoleGrid", index=0, diameter=12)
    before = d.mesh
    with pytest.raises(ValueError, match="neighbour"):
        s.cad_feature("HoleGrid", index=0, diameter=14.5)
    assert d.mesh is before


def test_hole_circle_blind_holes_and_the_choice_of_a_square():
    from . import hole_plates

    ring = [h + (3.0,) for h in hole_plates.ring(6)]
    s, d = _recover(ring)
    assert _feature(d)["tool"] == "HoleCircle"
    assert _volume(d) == pytest.approx(12000 - 162 * math.pi, rel=1e-6)
    s.cad_feature("HoleCircle", index=0, radius=12, diameter=4)
    assert _volume(d) == pytest.approx(12000 - 72 * math.pi, rel=1e-6)
    with pytest.raises(ValueError, match="model='grid' or 'circle'"):
        _recover(hole_plates.ring(4))
    s, d = _recover(hole_plates.ring(4), model="circle")
    assert _feature(d)["tool"] == "HoleCircle"
    with pytest.raises(ValueError, match="No hole pattern"):
        _recover([(20, 20, 3.0)])


def test_a_hole_pattern_of_an_editable_solid():
    s = _session()
    d = s.cad_feature("Box", length=80, width=40, height=8)
    for x in (-25, 0, 25):
        s.cad_feature("Hole", diameter=6, x=x)
    made = s.recover_hole_pattern(document=d.name)
    assert _volume(made) == pytest.approx(_volume(d), rel=1e-6)
    s.cad_feature("HoleGrid", document=made.name, index=0, diameter=8)
    assert _volume(d) - _volume(made) == pytest.approx(168 * math.pi, rel=1e-5)
