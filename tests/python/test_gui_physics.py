"""Physics set-up helpers (roadmap 20.24 to 20.29)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import fastener_design as fd  # noqa: E402
from meshioplusplus_gui import flow_thermal as ft  # noqa: E402
from meshioplusplus_gui import layup_design as ld  # noqa: E402
from meshioplusplus_gui import load_schedule as ls  # noqa: E402
from meshioplusplus_gui import material_tables as mt  # noqa: E402
from meshioplusplus_gui import problem_schema as ps  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402

PLY = {"E1": 140e3, "E2": 10e3, "G12": 5e3, "nu12": 0.3}


def test_conditional_heat_case():
    s = Session()
    base = {"conductivity": 45.0, "wall": "temperature", "wall_temperature": 300.0}
    form = s.problem_form(base)
    assert "film_coefficient" not in form["visible"]
    assert "wall='convection'" in form["hidden_reasons"]["film_coefficient"]
    conv = {"conductivity": 45.0, "wall": "convection"}
    form = s.problem_form(conv)
    assert "film_coefficient" in form["visible"] and not form["export_allowed"]
    with pytest.raises(ValueError, match="film_coefficient"):
        s.problem_deck_diff(conv)
    conv.update(film_coefficient=20.0, ambient_temperature=293.0, extra=1)
    bad = s.problem_support(conv, "calculix 2.10")["unsupported"]
    assert [b["field"] for b in bad] == ["film_coefficient", "ambient_temperature"]
    assert not s.problem_support(conv, "calculix 2.21")["unsupported"]
    diff = s.problem_deck_diff(conv)
    assert "+*FILM" in diff and "unknown settings: extra" in diff


def test_migration_leaves_the_old_case():
    case = {"version": 1, "values": {"conductivity": 1.0, "h": 5.0}}
    out = ps.migration_preview(ps.HEAT, case)
    assert out["values"]["film_coefficient"] == 5.0 and "h" in case["values"]
    assert ps.compatibility(ps.HEAT, {"old": case})[0]["ok"] is False  # no ambient


def test_material_tables_frames_and_library():
    s = Session()
    out = s.material_table("T,E\n20,210000\n100,200000\n", query=60.0)
    assert out["value"] == pytest.approx(205000) and out["problems"] == []
    with pytest.raises(ValueError, match="outside"):
        s.material_table("T,E\n0,1\n1,2\n", query=3.0)
    dup = s.material_table("T,E\n0,1\n0,2\n1,3\n")["problems"]
    assert "duplicate" in dup[0]
    good = dict(
        E1=140e3,
        E2=10e3,
        E3=10e3,
        G12=5e3,
        G13=5e3,
        G23=3e3,
        nu12=0.3,
        nu13=0.3,
        nu23=0.4,
    )
    assert s.orthotropic_check(**good)["valid"]
    bad = s.orthotropic_check(**{**good, "nu23": 1.2})
    assert not bad["valid"] and any("nu23" in e for e in bad["errors"])
    a = np.linspace(0, 2 * np.pi, 33)[:-1]
    points = np.column_stack([np.cos(a), np.sin(a), np.zeros(32)])
    wrap = mt.wrap_frames(points)
    assert not wrap["jumps"] and wrap["radial_leak"] < 1e-12
    lib = {"steel": {"E": 210}}
    assert s.material_revisions(lib, {"steel": {"E": 200}})[0]["changes"]["E"] == (
        200,
        210,
    )
    new = s.material_update(
        lib, {"steel": {"E": 200}}, ["steel"], [{"name": "r1", "materials": ["steel"]}]
    )
    assert new["stale_runs"] == ["r1"] and new["copies"]["steel"]["E"] == 210


def test_coupon_reversal_and_roll():
    s = Session()
    stack = s.ply_stack([[0, 0.125], [90, 0.125]], PLY, symmetric=True)
    assert stack["thickness"] == pytest.approx(0.5)
    assert stack["from_bottom"] == [0, 90, 90, 0] == stack["from_top"]
    assert stack["symmetric"]
    s.add(
        mio.Mesh(
            np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0.0)]),
            [("triangle", [[0, 1, 2], [0, 2, 3]])],
        ),
        "shell",
    )
    out = s.shell_reversal(0, 0.2)
    assert out["patch"] == [0, 1]
    assert np.allclose(out["top_before"][0][2], 0.1)
    assert np.allclose(out["top_after"][0][2], -0.1)
    zero = s.beam_section_preview("rect", 0.0, b=10, h=20)["rolled"]
    ninety = s.beam_section_preview("rect", 90.0, b=10, h=20)["rolled"]
    assert ninety["ixx"] == pytest.approx(zero["iyy"])
    assert ninety["iyy"] == pytest.approx(zero["ixx"])
    mapped = ld.map_ply_stress(stack, [(0, -0.2, 5.0)])
    assert mapped[0]["angle"] == 0
    assert not s.ply_export_check(stack, "calculix")["supported"]


def test_load_schedule():
    s = Session()
    fn = {"F": [[0, 0], [1, 100], [2, 100], [3, 0]]}
    rows = s.load_scrub(fn, [0, 1, 2, 3])
    assert [r["F"] for r in rows] == [0, 100, 100, 0]
    assert ls.Knots(fn["F"]).jumps() == []
    from meshioplusplus_gui.load_functions import distribute_resultant

    pts = np.array([(0, 0, 0), (1, 0, 0), (2, 0, 0.0)])
    nodal = distribute_resultant(pts, [(0, 1), (1, 2)], [0, 0, 100.0])
    assert np.allclose(nodal[2], [0, 0, 100.0])
    out = s.load_combinations(
        {"dead": 1.0, "contact": 2.0},
        [{"name": "both", "factors": {"dead": 1, "contact": 1}}],
        kinds={"contact": "nonlinear"},
    )
    assert out["flagged_nonlinear"] == ["both"]
    diffs = s.load_audit(fn, {"F": [[0, 0], [1, 90], [2, 90], [3, 0]]}, [1.0])
    assert diffs[0]["here"] == 100


def test_fasteners():
    holes = []
    for i, (x, y) in enumerate([(0, 0), (1, 0), (0, 1), (1, 1)]):
        for z, tag in ((0, "a"), (1, "b")):
            holes.append(
                dict(name=f"{tag}{i}", center=[x, y, z], axis=[0, 0, 1], diameter=6)
            )
    holes += [
        dict(name="a4", center=[2, 2, 0], axis=[0, 0, 1], diameter=6),
        dict(name="b4", center=[2.2, 2, 1], axis=[0, 0, 1], diameter=6),
    ]
    s = Session()
    found = s.bolt_pattern(holes)
    assert len(found["aligned"]) == 4 and found["excluded"] == ["a4", "b4"]
    f = fd.define_fastener("bolt_1", (1, 2), torque=10, diameter=0.006, released=["rz"])
    out = s.fastener_deck([f])
    assert "2, 6, 1.0, 1, 6" not in out["deck"] and "2, 5, 1.0" in out["deck"]
    assert not out["problems"]
    assert s.fastener_deck([f, f])["problems"]
    hist = s.fastener_channels([f], {"bolt_1": [[0, 100, 3, 4]]})
    assert hist["bolt_1"]["shear"] == [5.0]
    with pytest.raises(KeyError):
        s.fastener_channels([f], {"other": [[0, 1, 0, 0]]})


def test_channel_inlet_and_handoff():
    y = np.linspace(0, 1, 11)
    w = np.full(11, 0.1)
    w[[0, -1]] = 0.05
    u = 4 * y * (1 - y)
    mapped = ft.map_inlet(y, y, u, area_weights=w)
    assert mapped["flow"] == pytest.approx((u * w).sum())
    report = ft.channel_balance(y, u, y, u, w, w)
    assert report["balanced"] and report["inflow"] == pytest.approx(mapped["flow"])
    shifted = ft.map_inlet(y, y, u, shift=0.25, area_weights=w)
    assert shifted["uncovered"] == [0, 1, 2]
    s = Session()
    plate = mio.triangulate_polygon_2d(
        np.array([(0, 0), (1, 0), (1, 1), (0, 1)], float), [], 0.4
    )
    src = mio.Mesh(
        plate.points, plate.cells, point_data={"T": np.full(len(plate.points), 350.0)}
    )
    s.add(src, "thermal")
    s.add(plate, "structure")
    out = s.temperature_handoff("thermal", "T", 1.0, 300.0, 1.0)
    assert out["uncovered"] == []
    assert np.allclose(s.document().mesh.point_data["T_mapped"], 350.0)
    assert ft.temperature(20, "C") == pytest.approx(293.15)
    assert ft.temperature(10, "C", difference=True) == 10


def _plates():
    """Two coaxial drilled plates, one hole offset."""

    def ring(cx, cy, z, r=0.2, n=16):
        a = np.linspace(0, 2 * np.pi, n, endpoint=False)
        return np.column_stack([cx + r * np.cos(a), cy + r * np.sin(a), np.full(n, z)])

    meshes = []
    for z, centres in ((0.0, [(1, 1), (3, 1)]), (1.0, [(1, 1), (3.4, 1)])):
        for cx, cy in centres:
            inner = ring(cx, cy, z)
            a = np.linspace(0, 2 * np.pi, 16, endpoint=False)
            square = np.column_stack([np.cos(a), np.sin(a)])
            square /= np.abs(square).max(axis=1)[:, None]
            outer = np.column_stack(
                [cx + 0.5 * square[:, 0], cy + 0.5 * square[:, 1], np.full(16, z)]
            )
            n = len(inner)
            tris = []
            for i in range(n):
                j = (i + 1) % n
                tris += [[i, n + i, n + j], [i, n + j, j]]
            meshes.append(mio.Mesh(np.vstack([inner, outer]), [("triangle", tris)]))
    return mio.merge(meshes)


def test_physics_docks(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    problem = win.problem_schema_dock
    assert not problem.inputs["film_coefficient"].isVisibleTo(problem)
    problem.inputs["wall"].setCurrentText("convection")
    assert problem.inputs["film_coefficient"].isVisibleTo(problem)
    assert "missing required field" in problem.status.text()
    problem.inputs["conductivity"].setText("45")
    problem.inputs["film_coefficient"].setText("20")
    problem.inputs["ambient_temperature"].setText("293")
    problem.solver.setCurrentText("calculix 2.10")
    assert "film_coefficient is unavailable" in problem.status.text()
    assert "*FILM" in problem.preview_deck()
    problem.old_case.setPlainText(
        '{"version": 1, "values": {"conductivity": 1, "h": 3}}'
    )
    problem.migrate()
    problem.apply_migration()
    assert problem.inputs["film_coefficient"].text() == "3"

    material = win.material_table_dock
    assert material.plot_table() is not None and material.chart.series
    assert material.check_stiffness()["valid"]
    load = win.load_schedule_dock
    assert load.chart.series[0][2] == [0, 100, 100, 0]
    load.knot_moved(0, 1, 1.0, 80.0)
    assert load.function()(1.5) == pytest.approx(90.0)
    load.time.setValue(1.0)
    load.step(1)
    assert load.time.value() == 2.0
    assert load.animate()
    load.tick()
    load.animate()
    assert not load.timer.isActive()
    load.deck.setPlainText("0 0\n1 80\n2 100\n3 0")
    assert load.audit() == []

    win.session.add(_plates(), "plates")
    fasteners = win.fastener_design_dock
    fasteners.tolerance.setValue(0.05)
    found = fasteners.match()
    assert len(found["aligned"]) == 1 and len(found["excluded"]) == 2
    deck = fasteners.deck()
    assert "*EQUATION" in deck["deck"]
    fasteners.history.setPlainText("bolt_1,0,10,3,4\nbolt_1,1,20,0,0")
    assert fasteners.plot_channels()["bolt_1"]["shear"] == [5.0, 0.0]

    frames = win.material_table_dock
    frames.axis.setText("0 0 1")
    assert frames.draw_frames() is not None
    doc = win.session.document()
    doc.mesh.cell_data["dir"] = [
        np.tile([1.0, 0, 0], (len(b.data), 1)) for b in doc.mesh.cells
    ]
    frames.method.setCurrentText("direction field")
    frames.axis.setText("dir")
    assert frames.draw_frames()[2] == []
    frames.method.setCurrentText("reference edge")
    frames.axis.setText("0 1")
    assert frames.draw_frames() is not None

    flow = win.flow_thermal_dock
    win.session.select_cells([0, 1, 2, 3])
    flow.axis.setCurrentText("x")
    flow.profile.setPlainText("1.4 0\n2.0 1")
    mapped = flow.preview()
    assert mapped["uncovered"]
    flow.apply()
    qtbot.waitUntil(lambda: "inlet_velocity" in win.session.document().mesh.point_data)
    assert flow.balance()["balanced"]
    for attr in ("layup_design_dock",):
        dock = getattr(win, attr)
        for title in dock.OPERATIONS:
            dock.operation.setCurrentText(title)
            if title == "Reverse shell":
                continue
            assert dock.run_selected() is not None, (title, dock.status.text())


def test_matrix_conditions_and_recovery(tmp_path):
    s = Session()
    rows = ps.matrix(["convection"])
    assert {r[1] for r in rows} == {"feature", "element", "law", "stage", "output"}
    s.add(mio.box(dims=(1, 1, 1), cell_type="tetra"), "b")
    with pytest.raises(ValueError, match="select"):
        s.thermal_condition("film", [10, 20], "C")
    s.select_cells([0, 1])
    film = s.thermal_condition("film", [10, 20], "C")
    assert film["value"] == [10.0, pytest.approx(293.15)]
    plan = s.thermal_condition("ambient schedule", [0, 0, 1, 10], "C")
    assert plan["value"][1][1] == pytest.approx(283.15)
    assert len(s.thermal_conditions()) == 2
    s.job_simulation("a: needs\nb: needs a")
    s.job_save(str(tmp_path / "q.json"))
    out = s.job_restore("a: needs\nb: needs a", str(tmp_path / "q.json"))
    assert out["status"] == {"a": "complete", "b": "complete"}
    report = s.job_resources({"a": {"time": 10}}, {"a": {"time": 15}})
    assert report["a"]["time"]["ratio"] == 1.5


def test_beam_frames_shell_faces_pads_and_connectors():
    from meshioplusplus_gui import beam_chains as bc
    from meshioplusplus_gui import flow_thermal as ft

    pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, 1, 0], [3, 0, 0]], float)
    lines = [[0, 1], [2, 1], [2, 4], [2, 3]]
    out = bc.chain_frames(pts, lines, roll_deg={1: 90.0})
    assert {f["cell"] for f in out} == {0, 1, 2, 3}
    member = {f["cell"]: f for f in out}
    assert member[1]["twisted"] and member[1]["reversed"] != member[0]["reversed"]
    assert np.allclose(member[0]["z"], [0, 0, 1])
    for f in out:
        assert np.allclose(np.cross(f["x"], f["y"]), f["z"])

    s = Session()
    square = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    plates = np.vstack([square, square + (0, 0, 0.5)])
    s.add(mio.Mesh(plates, [("quad", [[0, 1, 2, 3], [4, 7, 6, 5]])]), "p")
    pairs = s.pad_pairs(1.0, 0.2)
    assert len(pairs) == 1 and pairs[0]["gap"] == pytest.approx(0.5)
    assert s.pad_pairs(0.1, 0.2) == []
    faces = s.shell_faces(0.1)
    assert faces["top"][0][2] == pytest.approx(0.05)
    assert ft.patch_conditions("wall", "calculix 2.10")["hidden"] == ["film"]


def test_structural_drawing_docks(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], float)
    win.session.add(
        mio.Mesh(pts, [("quad", [[0, 1, 2, 3]]), ("line", [[0, 1], [1, 2]])]), "m"
    )
    sections = win.layup_design_dock
    assert sections.show_shell()["cells"] == [[0, 1, 2, 3]]
    sections.roll.setText("1=90")
    sections.releases.setText("0=rz")
    frames = sections.show_frames()
    assert [f["twisted"] for f in frames] == [False, True]
    assert frames[0]["releases"] == ["rz"] and "rz" in sections.status.text()
    links = win.fastener_design_dock
    assert links.find_pads() == []
    flow = win.flow_thermal_dock
    flow.kind.setCurrentText("wall")
    flow.patch_solver.setCurrentText("calculix 2.10")
    assert "hidden for this release: film" in flow.controls.text()
