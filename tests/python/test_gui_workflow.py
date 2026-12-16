"""Promoted workflows replayed over fixtures, with caching and recipes."""

import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
wf = pytest.importorskip("meshioplusplus_gui.workflow")
from meshioplusplus_gui.session import Session  # noqa: E402


def _box(n):
    return mio.box(dims=(n, n, n), size=(1.0, 1.0, 1.0), cell_type="tetra")


def _load(session, fixture):
    if fixture is None:
        raise OSError("missing file")
    session.add(fixture, "input")
    return "input"


LOG = [
    "mesh = mio.clean(mesh)",
    "session.set_view(color_by=None)",
    "x = session.document('plate').mesh",
]


def test_promotion_makes_roles_and_flags_picks():
    flow = wf.Workflow.from_log(
        LOG + ["session.select(faces=[1])"], documents=["plate"]
    )
    assert "{doc1}" in flow.steps[2].template and flow.roles == {"doc1": "plate"}
    assert flow.steps[3].needs_pick
    problems = flow.validate()
    assert any("interactive pick" in p for p in problems)
    assert flow.resolve({"doc1": "input"})[2] == "x = session.document('input').mesh"
    dry = flow.dry_run()
    assert dry["interactive"] == [3] and dry["cost"] == 4


def test_replay_isolates_failures_and_caches():
    flow = wf.Workflow.from_log(LOG[:1] + ["raise RuntimeError('bad export')"])
    flow2 = wf.Workflow.from_log(LOG[:1] + ["pass"])
    cache = wf.StepCache()
    fixtures = [_box(2), None, _box(3)]
    rep = wf.run(flow2, fixtures, Session, _load, cache=cache)
    statuses = [rep[f]["status"] for f in fixtures]
    assert statuses == ["ok", "failed", "ok"] and "load" in rep[None]["error"]
    assert cache.misses >= 2
    # a changed last step reuses the cached cleaning of each input
    rep = wf.run(flow, fixtures, Session, _load, cache=cache)
    assert rep[fixtures[0]]["cached"] == 1 and rep[fixtures[0]]["status"] == "failed"
    assert rep[fixtures[2]]["cached"] == 1 and "bad export" in rep[fixtures[2]]["error"]


def test_policy_continue_and_checks():
    flow = wf.Workflow.from_log(["raise RuntimeError('x')", "pass"])
    rep = wf.run(flow, [_box(2)], Session, _load, policy="continue")
    assert rep[list(rep)[0]]["ran"] == 1  # the second step still ran
    flow = wf.Workflow.from_log(["pass"])
    flow.steps[0].check = "never"
    flow.checks["never"] = lambda s, d: False
    rep = wf.run(flow, [_box(2)], Session, _load)
    assert "check 'never' failed" in rep[list(rep)[0]]["error"]


def test_cache_invalidation_reasons():
    cache = wf.StepCache()
    mesh = _box(2)
    cache.put(cache.key("c", wf.mesh_digest(mesh), "v1"), mesh)
    d = wf.mesh_digest(mesh)
    assert cache.invalid_reason("c", d, "v1") is None
    assert cache.invalid_reason("c", d, "v2") == "provider version changed"
    assert cache.invalid_reason("c", "other", "v1") == "input changed"
    assert cache.invalid_reason("z", d, "v1") == "not cached"
    other = _box(3)
    assert wf.mesh_digest(other) != d and wf.mesh_digest(_box(2)) == d


def test_recipe_marks_desktop_steps():
    flow = wf.Workflow.from_log(["mesh = mio.clean(mesh)", "session.select(faces=[1])"])
    text, desktop = wf.recipe(flow, ["a.stl", "b.stl"])
    assert desktop == [2] and "# step 2 needs the desktop" in text
    compile(text, "<recipe>", "exec")
    assert "FIXTURES = ['a.stl', 'b.stl']" in text


def test_builder_dock(qtbot, tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.workflow_builder_dock import WorkflowBuilderDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_box(2), "plate")
    win.session.execute("mesh = mio.clean(mesh)")
    win.session.execute("session.select(faces=[1])")
    dock = WorkflowBuilderDock(win)
    dock.refresh()
    assert dock.log_list.count() == 2 and dock.promote() is None
    dock.log_list.selectAll()
    flow = dock.promote()
    assert len(flow.steps) == 2 and "interactive pick" in dock.summary.text()
    a, b = tmp_path / "a.stl", tmp_path / "b.stl"
    mio.write(str(a), _box(2))
    dock.inputs.setPlainText(f"{a}\n{b}")
    rep = dock.run()
    assert rep[str(b)]["status"] == "failed" and dock.table.rowCount() == 2
    out = dock.export_recipe(str(tmp_path / "r.py"))
    assert (
        "needs the desktop" in open(out).read() and "Steps [2]" in dock.summary.text()
    )


def test_per_part_steps_expand_over_the_documents():
    step = wf.Step("session.namespace.setdefault('seen', []).append('{part}')")
    step.each = True
    flow = wf.Workflow([step, wf.Step("pass")])
    assert flow.resolve(parts=["a", "b"]) == [
        "session.namespace.setdefault('seen', []).append('a')",
        "session.namespace.setdefault('seen', []).append('b')",
        "pass",
    ]
    assert flow.dry_run(parts=["a", "b", "c"])["cost"] == 4
    assert flow.dry_run()["cost"] == 1  # no parts: the per-part step has nothing to do
    holder = {}

    def make():
        holder["s"] = Session()
        return holder["s"]

    def load(session, fixture):
        session.add(fixture, "input")
        session.add(_box(2), "second")
        return "input"

    rep = wf.run(flow, [_box(2)], make, load)
    assert rep[list(rep)[0]]["ran"] == 3 and rep[list(rep)[0]]["status"] == "ok"
    assert sorted(holder["s"].namespace["seen"]) == ["input", "second"]


def test_recipe_loops_over_the_parts():
    step = wf.Step("print('{part}')")
    step.each = True
    text, desktop = wf.recipe(wf.Workflow([step]), ["a.vtu"])
    assert desktop == [] and "for part in list(session.documents):" in text
    assert "replace('__PART__', part)" in text
    compile(text, "recipe", "exec")


def test_builder_marks_per_part_steps_and_previews_the_order(qtbot):
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.workflow_builder_dock import WorkflowBuilderDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_box(2), "plate")
    win.session.add(_box(3), "lid")
    win.session.execute("session.set_view(color_by=None)")
    win.session.execute("x = session.document('plate').mesh")
    dock = WorkflowBuilderDock(win)
    dock.refresh()
    dock.log_list.selectAll()
    dock.per_part.setText("5")
    assert dock.promote() is None and "does not exist" in dock.summary.text()
    dock.per_part.setText("2")
    flow = dock.promote()
    assert flow.steps[1].each and "{part}" in flow.steps[1].template
    assert "3 command(s) in the resolved order" in dock.summary.text()
    assert "Ready" in dock.summary.text()
    assert dock.order[1:] == [
        "x = session.document('plate').mesh",
        "x = session.document('lid').mesh",
    ]


def test_a_saved_selection_replaces_an_interactive_pick(qtbot):
    flow = wf.Workflow.from_log(["pass", "session.select(faces=[1])"])
    assert flow.validate()
    flow.bind_selection(1, {4, 2, 2})
    assert flow.steps[1].template == "session.select_cells([2, 4])"
    assert not flow.validate() and flow.dry_run()["interactive"] == []
    with pytest.raises(ValueError, match="does not need a pick"):
        flow.bind_selection(0, {1})
    with pytest.raises(ValueError, match="does not exist"):
        flow.bind_selection(5, {1})
    other = wf.Workflow.from_log(["session.select(faces=[1])"])
    with pytest.raises(ValueError, match="non-negative"):
        other.bind_selection(0, [])
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.selections import SelectionSet
    from meshioplusplus_gui.ui.workflow_builder_dock import WorkflowBuilderDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_box(2), "plate")
    win.session.execute("session.select(faces=[1])")
    win.session.selection_sets["Flange"] = SelectionSet("Flange", ids={0, 1})
    dock = WorkflowBuilderDock(win)
    dock.refresh()
    dock.log_list.selectAll()
    dock.bind_edit.setText("1=Nope")
    assert dock.promote() is None and "no saved selection" in dock.summary.text()
    dock.bind_edit.setText("1=Flange")
    flow = dock.promote()
    assert flow.steps[0].template == "session.select_cells([0, 1])"
    assert "Ready" in dock.summary.text()


def test_input_types_stop_the_wrong_fixtures_early():
    import numpy as np

    surface = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    cloud = mio.Mesh(np.zeros((2, 3)), [])
    assert wf.input_problem(surface, "") is None
    assert wf.input_problem(surface, "surface") is None
    assert "volume mesh is needed" in wf.input_problem(surface, "volume")
    assert wf.input_problem(_box(2), "volume") is None
    assert wf.input_problem(cloud, "points") is None
    assert "has cells" in wf.input_problem(surface, "points")
    with pytest.raises(ValueError):
        wf.input_problem(surface, "blob")
    flow = wf.Workflow.from_log(["pass"])
    flow.input_type = "volume"
    rep = wf.run(flow, [_box(2), surface], Session, _load)
    assert rep[surface]["status"] == "failed" and "load:" in rep[surface]["error"]
    assert rep[surface]["ran"] == 0


def test_output_type_is_checked_after_the_last_step():
    flow = wf.Workflow.from_log(["pass"])
    flow.output_type = "volume"
    rep = wf.run(flow, [_box(2)], Session, _load)
    assert rep[list(rep)[0]]["status"] == "ok"
    flow.output_type = "surface"
    rep = wf.run(flow, [_box(2)], Session, _load)
    info = rep[list(rep)[0]]
    assert info["status"] == "failed" and "output: a surface mesh" in info["error"]
    assert info["ran"] == 1  # the step ran; only the result was refused


def test_intermediate_results_can_be_typed():
    flow = wf.Workflow.from_log(["pass", "x = 1"])
    flow.steps[0].result_type = "volume"
    rep = wf.run(flow, [_box(2)], Session, _load)
    assert rep[list(rep)[0]]["status"] == "ok" and rep[list(rep)[0]]["ran"] == 2
    flow.steps[0].result_type = "surface"
    rep = wf.run(flow, [_box(2)], Session, _load)
    info = rep[list(rep)[0]]
    assert info["status"] == "failed" and "result: a surface mesh" in info["error"]
    assert info["ran"] == 1  # the second step never ran


def test_builder_sets_step_result_types(qtbot):
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.ui.workflow_builder_dock import WorkflowBuilderDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    win.session.add(_box(2), "plate")
    win.session.execute("x = 1")
    dock = WorkflowBuilderDock(win)
    dock.refresh()
    dock.log_list.selectAll()
    dock.result_edit.setText("1=blob")
    assert dock.promote() is None and "kind must be" in dock.summary.text()
    dock.result_edit.setText("4=volume")
    assert dock.promote() is None and "does not exist" in dock.summary.text()
    dock.result_edit.setText("1=volume")
    assert dock.promote().steps[0].result_type == "volume"
