"""Time functions and load combinations."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import load_text as lt  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def test_parse_functions():
    f = lt.parse_function("table", "0:0 1:10, 2:0")
    assert f(0.5) == 5.0 and f(5) == 0.0
    assert lt.parse_function("ramp", "start=0 end=2 value=4")(1) == 2.0
    assert lt.parse_function("step", "at=1")(0.5) == 0.0
    assert lt.parse_function("sine", "frequency=1 amplitude=2")(0.25) == pytest.approx(
        2
    )
    for kind, text in (
        ("table", "0-1"),
        ("table", "1:0 0:1"),
        ("ramp", "start=0"),
        ("ramp", "start=1 end=1"),
        ("sine", "frequency=0"),
        ("step", "at=1 bogus=2"),
        ("saw", ""),
    ):
        with pytest.raises(ValueError):
            lt.parse_function(kind, text)


def test_factors():
    assert lt.parse_factors("dead 1.35\nlive 1.5 gust # c") == (
        {"dead": 1.35, "live": 1.5},
        {"live": "gust"},
    )
    for bad in ("", "a", "a x", "a 1\na 2"):
        with pytest.raises(ValueError):
            lt.parse_factors(bad)


def _mesh():
    m = mio.Mesh(np.zeros((3, 3)), [("triangle", np.array([[0, 1, 2]]))])
    m.point_data["dead"] = np.array([10.0, 0.0, 0.0])
    m.point_data["live"] = np.array([4.0, 2.0, 0.0])
    return m


def test_session_combines_with_time_function():
    s = Session()
    s.add(_mesh(), "m")
    gust = lt.parse_function("step", "at=1 value=0.5")
    rep = s.combine_point_loads("c", {"dead": 1.35, "live": 1.5}, {"live": gust}, t=2.0)
    assert list(s.documents["m"].mesh.point_data["c"]) == pytest.approx([16.5, 1.5, 0])
    assert rep["scales"] == {"dead": 1.0, "live": 0.5}
    s.undo()
    assert "c" not in s.documents["m"].mesh.point_data
    for args, exc in (
        (("dead", {"dead": 1}), ValueError),
        (("c", {"nope": 1}), KeyError),
        (("", {"dead": 1}), ValueError),
    ):
        with pytest.raises(exc):
            s.combine_point_loads(*args)


def test_dock(qtbot):
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = LoadDock(win)
    assert dock.save() is None and "identifier" in dock.status.text()
    dock.fname.setText("g")
    dock.params.setText("0-1")
    assert dock.save() is None and "Invalid function" in dock.status.text()
    dock.params.setText("0:0 1:2")
    assert dock.save() is not None and "Saved g" in dock.status.text()
    dock.plot.grab()
    dock.factors.setPlainText("dead 1 nofunc")
    assert dock.combine() is None and "unknown function" in dock.status.text()
    win.session.add(_mesh(), "m")
    dock.factors.setPlainText("dead 1 g\nlive 2")
    dock.time.setValue(0.5)
    assert dock.combine() is not None
    assert list(
        win.session.documents["m"].mesh.point_data["combined"]
    ) == pytest.approx([18.0, 4.0, 0.0])


def test_distribute_a_resultant_over_an_edge():
    import numpy as np
    from meshioplusplus_gui.load_functions import distribute_resultant

    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [4, 0, 0.0]])
    seg = [[0, 1], [1, 2], [2, 3]]
    force = [0.0, -100.0, 0.0]
    for profile in ("uniform", "linear", "parabolic"):
        nodes, loads, total = distribute_resultant(pts, seg, force, profile)
        assert nodes == [0, 1, 2, 3]
        assert total == pytest.approx(force)
    _, uniform, _ = distribute_resultant(pts, seg, force, "uniform")
    assert uniform[3, 1] == pytest.approx(-25.0)  # half of the 2 m of 4 m, halved
    _, linear, _ = distribute_resultant(pts, seg, force, "linear")
    assert abs(linear[3, 1]) > abs(linear[0, 1])  # heavier at the far end
    _, para, _ = distribute_resultant(pts, seg, force, "parabolic")
    assert abs(para[1, 1]) + abs(para[2, 1]) > abs(para[0, 1]) + abs(para[3, 1])
    for bad in (
        lambda: distribute_resultant(pts, seg, force, "blob"),
        lambda: distribute_resultant(pts, [], force),
        lambda: distribute_resultant(pts, [[0, 0]], force),
    ):
        with pytest.raises(ValueError):
            bad()


def test_session_distributes_a_load_over_a_region():
    import numpy as np
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 1, 0.0]])
    mesh = mio.Mesh(
        pts,
        [("line", np.array([[0, 1], [1, 2]])), ("line", np.array([[2, 3]]))],
        cell_sets={"Top": [np.array([0, 1]), np.array([], dtype=int)]},
    )
    s = Session()
    s.add(mesh, "beam")
    rep = s.distribute_load("Top", [0, -90.0, 0], "uniform")
    assert rep["nodes"] == 3 and rep["error"] < 1e-9
    field = s.documents["beam"].mesh.point_data["distributed_load"]
    assert field[3].tolist() == [0, 0, 0] and field.sum(axis=0)[1] == pytest.approx(-90)
    s.undo()
    assert "distributed_load" not in s.documents["beam"].mesh.point_data
    with pytest.raises(ValueError, match="no line or surface cells"):
        s.distribute_load("Nope", [0, 1, 0])


def test_dock_distributes_a_force(qtbot):
    import numpy as np
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    mesh = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0.0]]),
        [("line", np.array([[0, 1], [1, 2]]))],
        cell_sets={"Top": [np.arange(2)]},
    )
    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(mesh, "beam")
    dock = LoadDock(win)
    assert dock.distribute() is None and "name the region" in dock.status.text()
    dock.dist_region.setText("Top")
    dock.dist_force.setText("0 -50")
    assert dock.distribute() is None and "three numbers" in dock.status.text()
    dock.dist_force.setText("0 -50 0")
    dock.dist_profile.setCurrentText("parabolic")
    rep = dock.distribute()
    assert rep["total"][1] == pytest.approx(-50) and "recovered total" in (
        dock.status.text()
    )


def test_audit_table_samples_the_effective_factors(qtbot, tmp_path):
    from meshioplusplus_gui.load_functions import TimeFunction, audit_table
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    ramp = TimeFunction("ramp", start=0.0, end=1.0, value=100.0)
    step = TimeFunction("step", at=2.0, value=1.0)
    header, rows = audit_table({"wind": step, "load": ramp}, [0, 0.5, 2], {"load": 2})
    assert header == ["time", "load", "wind"]
    assert rows == [[0.0, 0.0, 0.0], [0.5, 100.0, 0.0], [2.0, 200.0, 1.0]]
    with pytest.raises(ValueError):
        audit_table({}, [0.0])
    with pytest.raises(ValueError):
        audit_table({"a": step}, [])
    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LoadDock(win)
    assert dock.write_audit() is None and "at least one function" in dock.status.text()
    dock.functions["load"] = ramp
    assert dock.write_audit() is None and "name the audit file" in dock.status.text()
    out = tmp_path / "a.csv"
    dock.audit_path.setText(str(out))
    dock.audit_times.setText("0, 1")
    assert dock.write_audit()[1] == [[0.0, 0.0], [1.0, 100.0]]
    assert out.read_text().splitlines() == ["time,load", "0,0", "1,100"]


def test_a_surface_region_takes_a_pressure_like_resultant():
    import numpy as np
    from meshioplusplus_gui.load_functions import distribute_over_faces
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    pts = np.array([[0, 0, 0], [2, 0, 0], [4, 0, 0], [0, 1, 0], [2, 1, 0], [4, 1, 0.0]])
    quads = [[0, 1, 4, 3], [1, 2, 5, 4]]
    force = [0, 0, -80.0]
    for profile in ("uniform", "linear", "parabolic"):
        nodes, loads, total = distribute_over_faces(pts, quads, force, profile)
        assert total == pytest.approx(force) and nodes == list(range(6))
    _, uni, _ = distribute_over_faces(pts, quads, force, "uniform")
    assert uni[0, 2] == pytest.approx(-40 / 3) and uni[1, 2] == pytest.approx(-20.0)
    _, lin, _ = distribute_over_faces(pts, quads, force, "linear")
    assert abs(lin[2, 2]) > abs(lin[0, 2])
    for bad in (
        lambda: distribute_over_faces(pts, quads, force, "blob"),
        lambda: distribute_over_faces(pts, [], force),
        lambda: distribute_over_faces(pts, [[0, 1]], force),
        lambda: distribute_over_faces(pts, [[0, 1, 1]], force),
    ):
        with pytest.raises(ValueError):
            bad()
    mesh = mio.Mesh(
        pts, [("quad", np.array(quads))], cell_sets={"Face": [np.array([0, 1])]}
    )
    s = Session()
    s.add(mesh, "plate")
    rep = s.distribute_load("Face", force, "uniform")
    assert rep["error"] < 1e-9 and rep["nodes"] == 6


def test_case_timeline_ramp_hold_unload_and_problems():
    from meshioplusplus_gui.load_functions import (
        TimeFunction,
        boundary_values,
        case_timeline,
    )

    stages = [("ramp", 0, 1), ("hold", 1, 2), ("unload", 2, 3)]
    tl = case_timeline(stages, [("out", 0, 3, 0.5)])
    assert tl["bounds"] == [0, 1, 2, 3] and tl["problems"] == []
    assert tl["outputs"]["out"] == [0, 0.5, 1, 1.5, 2, 2.5, 3]
    load = TimeFunction("table", times=[0, 1, 2, 3], values=[0, 100, 100, 0])
    rows = {(t, n): (b, a) for t, n, b, a in boundary_values({"F": load}, tl["bounds"])}
    assert rows[(1.0, "F")][0] == pytest.approx(100, abs=1e-6)
    assert rows[(3.0, "F")][1] == pytest.approx(0)
    step = TimeFunction("step", at=2.0, value=5.0)
    _, _, before, after = boundary_values({"S": step}, [2.0])[0]
    assert (before, after) == (0.0, 5.0)
    bad = case_timeline(
        [("a", 0, 1), ("b", 0.5, 2), ("c", 3, 4), ("d", 5, 5)],
        [("o", 0, 9, 0.0), ("p", 0, 9, 1.0)],
    )
    text = " ".join(bad["problems"])
    for word in ("overlap", "gap", "does not end", "positive interval", "outside"):
        assert word in text


def test_dock_checks_the_timeline(qtbot):
    from meshioplusplus_gui.load_functions import TimeFunction
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LoadDock(win)
    dock.functions["F"] = TimeFunction(
        "table", times=[0, 1, 2, 3], values=[0, 100, 100, 0]
    )
    tl, rows = dock.check_timeline()
    assert tl["problems"] == [] and "t=1 F: 100 -> 100" in dock.status.text()
    dock.stage_text.setPlainText("a 0 2\nb 1 3")
    dock.check_timeline()
    assert "overlap" in dock.status.text()
    dock.stage_text.setPlainText("oops")
    assert dock.check_timeline() is None and "Cannot check" in dock.status.text()


def test_imposed_motion_shares_the_time_axis():
    from meshioplusplus_gui.load_functions import case_timeline, motion_at

    stages = [("a", 0, 2), ("b", 2, 4)]
    motions = [("lift", 1, 3, 10.0)]
    assert case_timeline(stages, (), motions)["motions"] == ["lift"]
    assert case_timeline(stages, (), motions)["problems"] == []
    assert motion_at(motions, 0)["lift"] == 0.0
    assert motion_at(motions, 2)["lift"] == pytest.approx(5.0)
    assert motion_at(motions, 9)["lift"] == pytest.approx(10.0)
    bad = case_timeline(stages, (), [("m", 3, 5, 1.0), ("n", 2, 2, 1.0)])
    assert any("outside" in p for p in bad["problems"])
    assert any("does not end" in p for p in bad["problems"])


def test_dock_lists_imposed_motion_at_the_boundaries(qtbot):
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LoadDock(win)
    dock.motion_text.setPlainText("lift 0 3 9")
    tl, _ = dock.check_timeline()
    assert tl["problems"] == [] and "t=1 motion lift: 3" in dock.status.text()
    dock.motion_text.setPlainText("lift 0 3")
    assert dock.check_timeline() is None and "Cannot check" in dock.status.text()


def test_scrubbing_snaps_to_stage_boundaries_and_shows_values(qtbot):
    from meshioplusplus_gui.load_functions import TimeFunction, nearest_boundary
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    assert nearest_boundary([0, 1, 2, 3], 1.4) == 1
    assert nearest_boundary([0, 1, 2, 3], 1.4, 1) == 2
    assert nearest_boundary([0, 1, 2, 3], 1.4, -1) == 1
    assert nearest_boundary([0, 1, 2, 3], 3, 1) == 3
    assert nearest_boundary([], 5) == 5
    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LoadDock(win)
    dock.functions["F"] = TimeFunction(
        "table", times=[0, 1, 2, 3], values=[0, 100, 100, 0]
    )
    assert dock.step_boundary(1) is None  # nothing checked yet
    dock.check_timeline()
    assert dock.scrub_label.text().startswith("t = 0")
    assert dock.step_boundary(1) == 1.0
    assert "t = 1: F 100" in dock.scrub_label.text()
    dock.step_boundary(1)
    dock.step_boundary(1)
    assert dock.scrub.value() == 1000 and "F 0" in dock.scrub_label.text()
    assert dock.step_boundary(-1) == 2.0 and "F 100" in dock.scrub_label.text()


def test_dock_lists_output_intervals_and_flags_bad_ones(qtbot):
    from meshioplusplus_gui.ui.load_dock import LoadDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = LoadDock(win)
    dock.output_text.setPlainText("history 0 3 0.5")
    tl, _ = dock.check_timeline()
    assert len(tl["outputs"]["history"]) == 7
    assert "output history: 7 time(s), 0 to 3" in dock.status.text()
    dock.output_text.setPlainText("history 0 5 1\nbad 0 3 0")
    tl, _ = dock.check_timeline()
    assert any("outside" in p for p in tl["problems"])
    assert any("positive interval" in p for p in tl["problems"])
    dock.output_text.setPlainText("history 0 3")
    assert dock.check_timeline() is None and "Cannot check" in dock.status.text()
