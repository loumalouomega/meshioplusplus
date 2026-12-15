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
