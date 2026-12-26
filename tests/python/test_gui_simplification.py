"""Surface preparation of a thin enclosure (roadmap 20.15)."""

import numpy as np
import pytest

pytest.importorskip("cadquery")
from meshioplusplus_gui import simplification, solid  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _faces(s):
    return solid.model(s.document().mesh).shape.Faces()


def _enclosure():
    """An open box with a 2 mm wall, three 2 mm vents and a 3 mm port."""
    s = Session()
    s.cad_feature("Box", length=60, width=40, height=20)
    top = max(
        (i for i, f in enumerate(_faces(s)) if f.normalAt().z > 0.9),
        key=lambda i: _faces(s)[i].Center().z,
    )
    s.cad_feature("Shell", thickness=2, face=top)
    for x in (-15, 0, 15):
        s.cad_feature("Hole", diameter=2, x=x, y=0)
    s.cad_feature("Hole", diameter=3, x=0, y=10)
    return s


def _holes(found, size):
    return [
        c for c in found if c["kind"] == "small hole" and np.isclose(c["size"], size)
    ]


def test_remove_only_approved_holes_and_keep_the_port():
    s = _enclosure()
    found = s.cad_inventory(3.5)
    vents, port = _holes(found, 2), _holes(found, 3)
    assert len(vents) == 3 and len(port) == 1
    assert {c["group"] for c in vents} == {"small hole 2"}
    keep = {"port": port[0]["faces"]}
    again = s.cad_inventory(3.5, keep=keep)
    assert _holes(again, 3)[0]["protected"] == "kept: port"
    approved = [f for c in vents for f in c["faces"]]
    with pytest.raises(ValueError, match="protected"):
        s.cad_simplify(approved + keep["port"], keep=keep)
    before = s.cad_metrics()
    report = s.cad_simplify(approved, keep=keep)
    assert 0 < report["volume"] < 0.01
    after = s.cad_inventory(3.5)
    assert not _holes(after, 2) and len(_holes(after, 3)) == 1
    assert s.cad_metrics()["volume"] > before["volume"]
    feature = solid.model(s.document().mesh).features[-1]
    assert feature["tool"] == "Defeature" and "port" in feature["parameters"]["recipe"]
    s.cad_history(len(solid.model(s.document().mesh).features) - 1, "delete")
    assert len(_holes(s.cad_inventory(3.5), 2)) == 3


def test_tolerance_needs_an_exception():
    s = _enclosure()
    faces = [f for c in _holes(s.cad_inventory(3.5), 2) for f in c["faces"]]
    with pytest.raises(ValueError, match="tolerance"):
        s.cad_simplify(faces, max_volume_change=1e-7)
    s.cad_simplify(faces, max_volume_change=1e-7, exception="vents do not matter")


def test_midsurface_recovers_the_wall_thickness():
    s = _enclosure()
    doc = s.cad_midsurface(3.0)
    mesh = doc.mesh
    assert np.allclose(mesh.point_data["thickness"], 2)
    clear = mesh.cell_data["ambiguous"][0] == 0
    assert clear.sum() > 0 and len(set(mesh.cell_data["pair"][0])) >= 5
    assert np.allclose(mesh.point_data["offset"], 1)
    with pytest.raises(ValueError, match="no thin wall"):
        simplification.midsurface(solid.model(s.document("Part").mesh).shape, 0.5)


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.cad_feature("Box", length=20, width=20, height=10)
    win.session.cad_feature("Hole", diameter=2, x=0, y=0)
    dock = win.simplify_dock
    dock.target.setValue(3)
    found = dock.find()
    row = next(i for i, c in enumerate(found) if c["kind"] == "small hole")
    dock.table_.selectRow(row)
    assert dock.preview()["volume"] > 0
    dock.remove()
    qtbot.waitUntil(lambda: any("cad_simplify" in line for line in win.session.log))
