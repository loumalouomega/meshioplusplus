"""Solver and analysis helpers (roadmap 20.30 to 20.36)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import deck_audit as da  # noqa: E402
from meshioplusplus_gui import derived as dv  # noqa: E402
from meshioplusplus_gui import design_study as ds  # noqa: E402
from meshioplusplus_gui import sample_inspect as si  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def _deck(tmp_path, name, ids, load):
    a, b, c, d = ids
    (tmp_path / "mesh").mkdir(exist_ok=True)
    (tmp_path / "mesh" / f"{name}.inc").write_text(
        f"*NODE\n{a}, 0, 0, 0\n{b}, 1, 0, 0\n{c}, 1, 1, 0\n{d}, 0, 1, 0\n"
        f"*ELEMENT, TYPE=S4\n1, {a}, {b}, {c}, {d}\n*NSET, NSET=FIX\n{a}, {d}\n"
    )
    path = tmp_path / f"{name}.inp"
    path.write_text(
        f"*INCLUDE, INPUT=mesh/{name}.inc\n*MYSTERY, A=1\n3, 4\n"
        f"*BOUNDARY\nFIX, 1, 3\n*STEP\n*CLOAD\n{b}, 1, {load}\n*END STEP\n"
    )
    return path


def test_round_trip_with_include_renumbering_and_unknown_card(tmp_path):
    s = Session()
    one = _deck(tmp_path, "one", (1, 2, 3, 4), 10.0)
    two = _deck(tmp_path, "two", (10, 20, 30, 40), 12.0)
    tree = s.deck_tree(one)
    assert tree["tree"]["includes"][0]["file"] == "mesh/one.inc"
    records = {r["keyword"]: r for r in tree["records"]}
    assert records["MYSTERY"]["status"] == "preserved_verbatim"
    assert records["NODE"]["file"] == "mesh/one.inc"
    changes = s.deck_compare(one, two)
    assert [(c["kind"], c.get("name")) for c in changes] == [("record", "CLOAD")]
    assert s.deck_compare(one, two, ignore_renumbering=False)[0]["kind"] == "numbering"
    assert s.deck_line(one, "mesh/one.inc", 2)["nodes"] == [1]
    a = da.include_tree(one)["records"]
    assert da.reimport_check(a, a) == []
    (tmp_path / "loop.inp").write_text("*INCLUDE, INPUT=loop.inp\n")
    with pytest.raises(ValueError, match="cycle"):
        s.deck_tree(tmp_path / "loop.inp")


def test_three_stages_fail_and_retry_once():
    s = Session()
    out = s.job_simulation(
        "mesh: needs\ntransfer: needs mesh\nsolve: needs transfer\nreport: needs mesh",
        fail=["transfer"],
    )
    assert out["status"]["report"] == "complete"
    assert out["status"]["solve"] == "blocked" and "transfer" in out["held"]["solve"]
    done = s.job_retry("transfer")
    assert set(done["status"].values()) == {"complete"}
    assert done["launches"] == {"mesh": 1, "transfer": 2, "solve": 1, "report": 1}
    with pytest.raises(ValueError):
        s.job_retry("transfer")


def test_queue_recovery(tmp_path):
    from meshioplusplus_gui.job_run import Orchestrator

    run = Orchestrator("a: needs\nb: needs a")
    run.status.update(a="complete", b="running")
    run.save(tmp_path / "q.json", external={"b": "job-7"})
    other = Orchestrator("a: needs\nb: needs a")
    assert other.restore(tmp_path / "q.json", confirm=lambda n, i: i == "job-7") == []
    assert other.restore(tmp_path / "q.json") == ["b"]


def test_design_study_with_known_optimum():
    params = {"t": (0.0, 4.0), "w": (0.0, 4.0)}
    s = Session()
    d1 = s.study_design(params, "latin", 30, 5)
    d2 = s.study_design(params, "latin", 30, 5)
    assert d1["rows"] == d2["rows"] and d1["coverage"]["t"] == 1.0
    rows = d1["rows"] + [{"t": 2.0, "w": 2.0}, {"t": 3.9, "w": 3.9}]
    records = [
        {
            "outputs": {
                "f": [(r["t"] - 2) ** 2 + (r["w"] - 2) ** 2],
                "g": [abs(r["t"] - 2)],
            }
        }
        for r in rows
    ]
    records[0] = None
    records[1] = {"invalid_geometry": True}
    records[2] = {"outputs": {"f": [1.0]}}
    out = s.study_analysis(
        rows, {"f": "f", "g": "g"}, records, {"f": "min", "g": "min"}
    )
    status = [r["status"] for r in out["table"][:3]]
    assert status == ["failed", "invalid geometry", "missing output"]
    assert out["pareto"] == [len(rows) - 2]
    assert len(out["table"]) == len(rows)
    sens = s.study_sensitivity(out["table"], "f", ["t", "w"], seed=1)
    assert (
        sens["samples"] == len(rows) - 3
        and sens["ranking"][0]["p05"] <= sens["ranking"][0]["p95"]
    )
    base, cand = out["table"][3], out["table"][-2]
    assert set(ds.candidate_diff(base, cand)["parameters"]) == {"t", "w"}


def test_derived_data():
    t = np.array([0.0, 0.5, 1.7, 2.0, 3.6, 4.0])
    y = 2 * t**2 - 3 * t + 1
    d, missing, _ = dv.rate(t, y)
    assert np.allclose(d, 4 * t - 3) and not missing
    holes = y.copy()
    holes[3] = np.nan
    assert dv.rate(t, holes)[1] == [2, 3, 4, 5]
    assert np.isclose(dv.running_integral([0, 1, 2], [1, 1, 1])[-1], 2)
    s = Session()
    out = s.derived_recipes(
        {"a": [1, 2], "b": [3, 4], "c": [1, 1]},
        {"s": "a + b", "d": "s * 2", "e": "c * 3"},
    )
    assert out["d"] == [8, 12]
    assert s.derived_change("a", [0, 0])["stale"] == ["d", "s"]
    recipes = s.__dict__["_recipes"]
    assert recipes.explain("e", 0)["stale"] is False
    assert recipes.explain("d", 0)["stale"] is True
    frozen = recipes.freeze("d", "r1")
    assert frozen["frozen"] and np.allclose(frozen["values"], [6, 8])
    with pytest.raises(ValueError, match="projection"):
        mixed = dv.Recipes({"p": [1.0], "q": [1.0]}, {"q": "cell"})
        mixed.define("x", "p + q")


def _two_materials():
    pts = np.array([(i, j, 0.0) for i in range(3) for j in range(2)])
    quads = np.array([[0, 2, 3, 1], [2, 4, 5, 3]])
    return mio.Mesh(
        pts,
        [("quad", quads)],
        cell_data={"s": [np.array([[1.0] * 4, [5.0] * 4])], "mat": [np.array([0, 1])]},
    )


def test_material_jump_and_linear_patch():
    s = Session()
    s.add(_two_materials(), "plate")
    node = s.stress_node("s", 2, "mat")
    assert [node["per_material"][g] for g in (0, 1)] == pytest.approx([1, 5])
    assert len(node["contributions"]) == 2
    out = s.stress_methods("s")
    assert out["nodal"][0][2] == pytest.approx(3.0)
    mesh = s.document().mesh
    quad = s.integration_points()
    values = [
        [2 * p["position"][0] - p["position"][1] for p in quad[4 * e : 4 * e + 4]]
        for e in range(2)
    ]
    res = si.compare_methods(mesh.cells[0].data, values, len(mesh.points))
    grad = si.gradient_of_linear_patch(mesh.points, res["nodal"][0])
    assert np.allclose(grad, [2, -1])
    profile = si.through_thickness([0.1, -0.1], [5, 3], side="top", ply=1)
    assert profile["values"] == [5, 3] and profile["ply"] == 1


def test_docks(qtbot, tmp_path, monkeypatch):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    pts = np.array([(i, j, 0.0) for i in range(3) for j in range(3)])
    quads = np.array([[0, 3, 4, 1], [1, 4, 5, 2], [3, 6, 7, 4], [4, 7, 8, 5]])
    u = np.column_stack([-pts[:, 1], pts[:, 0], np.zeros(9)])
    win.session.add(
        mio.Mesh(
            pts,
            [("quad", quads)],
            point_data={"u": u, "ux": u[:, 0], "uy": u[:, 1]},
            cell_data={"s": [np.arange(16.0).reshape(4, 4)]},
        ),
        "m",
    )
    case = _deck(tmp_path, "case", (1, 2, 3, 4), 1.0)
    other = _deck(tmp_path, "case_new", (1, 2, 3, 4), 2.0)

    deck = win.deck_audit_dock
    assert deck.open_deck(str(case))
    assert deck.records.rowCount() > 4 and deck.tree.topLevelItemCount() == 1
    deck.show_file("mesh/case.inc")
    assert deck.select_entities({"nodes": [1]}) == [0]
    deck.search.setText("ELEMENT")
    deck.find_next()
    deck.other.setText(str(other))
    assert len(deck.compare()) == 1
    assert "comments" in deck.save_rewrite()
    assert deck.save_rewrite(str(tmp_path / "out.inp")) == []

    study = win.design_study_dock
    study.count.setValue(6)
    assert study.generate()
    study.bindings.setPlainText("t mesh:size\nw solver:steps")
    assert set(study.apply_case()) == {"mesh:size", "solver:steps"}
    import json

    study.results.setPlainText(
        json.dumps([{"outputs": {"f": [i], "g": [6 - i]}} for i in range(6)])
    )
    study.responses.setText("f=f; g=g")
    study.objectives.setText("f=min; g=min")
    assert len(study.evaluate()["pareto"]) == 6
    study.cases.selectRow(0)
    study.pin()
    study.pick(1)
    assert "parameters" in study.diff_text.toPlainText()
    study.scatter.resize(300, 200)
    study.scatter.grab()
    study.parallel.resize(300, 200)
    study.parallel.grab()

    derived = win.derived_data_dock
    derived.refresh()
    derived.expression.setText("sqrt(ux**2 + uy**2)")
    derived.node.setValue(4)
    inputs, value = derived.preview()
    assert value == pytest.approx(2**0.5)
    derived.units.setText("ux=m; uy=s")
    derived.expression.setText("ux + uy")
    assert derived.preview() is None
    derived.units.setText("")
    derived.name.setText("speed")
    derived.create()
    qtbot.waitUntil(lambda: "speed" in win.session.document().mesh.point_data)
    assert derived.show_provenance()["revision"] == 1
    derived.freeze()
    qtbot.waitUntil(lambda: "speed_r1" in win.session.document().mesh.point_data)
    assert derived.temporal()[1] == []

    stress = win.stress_inspect_dock
    assert len(stress.points()) == 16
    assert stress.compare() and stress.panes.rowCount() == 4
    stress.node.setValue(4)
    assert len(stress.inspect()["contributions"]) == 4
    win.session.select_cells([0, 1])
    assert stress.thickness()["values"]

    large = win.large_model_view_dock
    path = tmp_path / "big.vtu"
    mio.box(dims=(4, 4, 4), cell_type="tetra").write(path)
    large.path.setText(str(path))
    assert large.estimate()["cells"] > 100
    assert large.open_progressive()
    large.budget.setValue(40)
    large.follow.setChecked(True)
    assert large.refine() is not None and "of" in large.badge.text()
    assert large.source_cell(1) >= 0
    large.follow.setChecked(False)
    assert len(large.benchmark()) == 5

    for attr in ("job_simulation_dock", "flow_view_dock"):
        d = getattr(win, attr)
        win.session.activate("m")
        for title in d.OPERATIONS:
            d.operation.setCurrentText(title)
            assert d.run_selected() is not None, (attr, title, d.status.text())


def test_visible_blocks():
    from meshioplusplus_gui import large_models as lm

    a = mio.box(dims=(1, 1, 1), cell_type="tetra")
    b = mio.Mesh(np.asarray(a.points) + (10, 0, 0), [("tetra", a.cells[0].data)])
    both = mio.merge([a, b])
    # frustum x < 5: one inward plane, the others far away
    planes = [-1, 0, 0, 5] + [0, 0, 0, 1] * 5
    seen = lm.visible_blocks(both, planes)
    assert seen == ([0] if len(both.cells) == 2 else [0])
    mesh, source = lm.refine_visible(both, planes, 100)
    assert len(source) == sum(len(c.data) for c in mesh.cells)
