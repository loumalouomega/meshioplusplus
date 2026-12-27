"""Assembly placement, mates, clearance and motion (roadmap 20.16)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402


def _box(lo, hi):
    mesh = mio.box(dims=(1, 1, 1), size=tuple(np.subtract(hi, lo)), cell_type="tetra")
    mesh.points = np.asarray(mesh.points) + lo
    return mio.extract_surface(mesh)


def _hinge():
    s = Session()
    s.add(_box((-1, -1, 0), (1, 1, 4)), "pin")
    # an arm that turns about Z and stops against a post
    s.add(_box((1, -0.5, 4), (10, 0.5, 5)), "arm")
    s.add(_box((-0.5, 7, 4), (0.5, 9, 5)), "post")
    s.add(_box((-2, -2, 6), (2, 2, 7)), "washer")
    for part in ("pin", "arm", "post", "washer"):
        s.asm_define(part, part)
    s.asm_add("pin", "pin", grounded=True)
    s.asm_add("post", "post", grounded=True)
    s.asm_add("arm", "arm")
    s.asm_add("w1", "washer")
    s.asm_add("w2", "washer", translation=(0, 0, 3))
    return s


def test_hinge_stops_at_the_known_angle():
    s = _hinge()
    report = s.asm_sweep("arm", (0, 0, 0), (0, 0, 1), 0, 120, ["post"], tolerance=0.2)
    assert report["collided"]
    # the arm's leading face y = 0.5 reaches the post corner (0.5, 7)
    r = np.hypot(0.5, 7)
    stop = np.degrees(np.arctan2(7, 0.5) - np.arcsin(0.5 / r))
    assert abs(report["stop_param"] - stop) < 1.0
    again = s.asm_sweep(
        "arm", (0, 0, 0), (0, 0, 1), *report["interval"], ["post"], tolerance=0.01
    )
    assert again["interval"][1] - again["interval"][0] <= 0.01 + 1e-9
    assert np.allclose(s.assembly().occurrences["arm"]["pose"], np.eye(4))


def test_moving_one_washer_leaves_its_sibling_and_definition():
    s = _hinge()
    definition = s.assembly().definitions["washer"]["points"].copy()
    other = s.assembly().points("w2").copy()
    s.asm_move("w1", translation=(5, 0, 0))
    assert np.allclose(s.assembly().points("w2"), other)
    assert np.allclose(s.assembly().definitions["washer"]["points"], definition)
    s.asm_move("w1", translation=(0, 0, 1), every_copy=True)
    assert np.allclose(s.assembly().points("w2"), other + (0, 0, 1))
    assert [o["name"] for o in s.asm_browser()["washer"]] == ["w1", "w2"]


def test_clearance_kinds_and_suppression():
    s = _hinge()
    kinds = {r["pair"]: r for r in s.asm_interference()}
    assert kinds[("arm", "pin")]["kind"] == "touching"
    s.asm_move("arm", translation=(-0.5, 0, -0.5))
    found = {r["pair"]: r for r in s.asm_interference()}
    assert found[("arm", "pin")]["kind"] == "penetration"
    assert "tolerance" in found[("arm", "pin")]["method"]
    s.asm_flags("arm", suppressed=True)
    assert all("arm" not in r["pair"] for r in s.asm_interference())


def test_mates_report_motion_and_redundancy():
    s = _hinge()
    report = s.asm_mate(
        "concentric", ("pin", (0, 0, 0), (0, 0, 1)), ("arm", (0.5, 0, 0), (0, 0, 1))
    )
    assert report["dof"] == 2 + 12  # arm slides and turns; two washers free
    assert any(m[0] == "arm" and m[1] == "turns about" for m in report["free_motion"])
    report = s.asm_mate(
        "coincident", ("pin", (0, 0, 4), (0, 0, 1)), ("arm", (0, 0, 4), (0, 0, -1))
    )
    assert report["converged"] and report["redundant"] == 2
    with pytest.raises(ValueError, match="contradict"):
        s.asm_mate(
            "offset",
            ("pin", (0, 0, 4), (0, 0, 1)),
            ("arm", (0, 0, 4), (0, 0, -1)),
            value=3,
        )
    assert len(s.assembly().mates) == 2
    s.asm_show()
    assert "assembly" in s.documents


def test_exact_clearance_of_cad_parts():
    pytest.importorskip("cadquery")
    s = Session()
    s.cad_feature("Box", length=10, width=10, height=10, name="A")
    s.asm_define("a", "A")
    s.asm_add("a1", "a")
    s.asm_add("a2", "a", translation=(12, 0, 0))
    r = s.assembly().clearance("a1", "a2")
    assert r["method"] == "exact CAD" and np.isclose(r["value"], 2)
    s.asm_move("a2", translation=(-3, 0, 0))
    assert s.assembly().clearance("a1", "a2")["kind"] == "penetration"


def test_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    win.session.add(_box((0, 0, 0), (1, 1, 1)), "cube")
    dock = win.mates_dock
    dock.refresh()
    dock.document_.setCurrentText("cube")
    dock.define()
    for name in ("c1", "c2"):
        dock.occurrence.setText(name)
        dock.add()
    assert dock.components.rowCount() == 2
    dock.components.selectRow(1)
    dock.translation.setText("2 0 0")
    dock.move()
    qtbot.waitUntil(lambda: any("asm_move" in line for line in win.session.log))
    found = dock.interference()
    assert found == [] or found[0]["kind"] == "clearance"


def _cube(offset=0.0):
    pts = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    mesh = mio.Mesh(pts + [offset, 0, 0], [("vertex", np.arange(8).reshape(-1, 1))])
    mesh.point_data["id"] = np.arange(8.0)
    return mesh


def test_place_moves_points_and_keeps_data_and_undo():
    s = Session()
    s.add(_cube(), "a")
    before = s.document("a").mesh.cells[0].data.copy()
    box = s.place_document("a", (2, 0, 0))
    assert box["min"] == [2, 0, 0] and box["max"] == [3, 1, 1]
    m = s.document("a").mesh
    assert np.array_equal(m.cells[0].data, before) and "id" in m.point_data
    s.place_document("a", (0, 0, 0), ((0, 0, 1), 90))
    assert np.allclose(s.document("a").mesh.points.min(0), [-1, 2, 0])
    s.undo()
    assert np.allclose(s.document("a").mesh.points.min(0), [2, 0, 0])


def test_interference_depends_on_placement_and_tolerance():
    s = Session()
    s.add(_cube(), "a")
    s.add(_cube(0.5), "b")
    s.add(_cube(5.0), "c")
    pairs = s.interference()
    assert pairs == [dict(first="a", second="b", penetration=0.5)]
    assert s.interference(tolerance=0.6) == []
    s.place_document("b", (2, 0, 0))  # now 2.5 to 3.5, clear of a and c
    assert s.interference() == []
    s.place_document("b", (2, 0, 0))  # now 4.5 to 5.5, into c
    assert s.interference() == [dict(first="b", second="c", penetration=0.5)]
    assert s.interference(documents=["a", "b"]) == []
    assert s.interference(documents=["b", "c"])[0]["second"] == "c"


def test_placement_dock(qtbot):
    from meshioplusplus_gui.ui.assembly_dock import AssemblyDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = AssemblyDock(win)
    assert dock.place() is None and "Open a part first" in dock.status.text()
    win.session.add(_cube(), "a")
    win.session.add(_cube(0.5), "b")
    dock.refresh()
    assert dock.part.count() == 2
    assert len(dock.check()) == 1 and dock.table.item(0, 2).text() == "0.5"
    dock.part.setCurrentText("b")
    dock.shift[0].setValue(4.0)
    assert dock.place()["min"] == [4.5, 0, 0]
    assert dock.check() == [] and "No interference" in dock.status.text()
