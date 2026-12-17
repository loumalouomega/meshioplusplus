import pytest
from meshioplusplus_gui import job_graph as jg

TEXT = """mesh: cpu 1; time 2
check: needs mesh
a: needs check; cpu 2; time 3
b: needs check; cpu 2; time 3
report: needs a b
"""


def test_parse_and_order():
    jobs = jg.parse_jobs(TEXT)
    assert [j["name"] for j in jg.order(jobs)][:2] == ["mesh", "check"]
    assert jobs[2]["demand"] == {"cpu": 2.0}
    for bad in ("x", "a: cpu", "a: cpu -1", "a: wat 1", "a:\na:", ""):
        with pytest.raises(ValueError):
            jg.parse_jobs(bad)
    with pytest.raises(ValueError, match="unknown job"):
        jg.order(jg.parse_jobs("a: needs z"))
    with pytest.raises(ValueError, match="cycle"):
        jg.order(jg.parse_jobs("a: needs b\nb: needs a"))


def test_schedule_respects_limits_and_explains_waits():
    jobs = jg.parse_jobs(TEXT)
    rows, waits = jg.schedule(jobs, {"cpu": 4})
    by = {r["name"]: r for r in rows}
    assert by["a"]["start"] == by["b"]["start"] == 3.0
    assert by["report"]["start"] == 6.0
    rows, waits = jg.schedule(jobs, {"cpu": 2})
    by = {r["name"]: r for r in rows}
    assert by["b"]["start"] == by["a"]["end"] and waits["b"] == "waits for cpu"
    with pytest.raises(ValueError, match="above the limit"):
        jg.schedule(jobs, {"cpu": 1})


def test_dock_plans(qtbot):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.job_graph_dock import JobGraphDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    dock = JobGraphDock(win)
    assert dock.plan() is None and "Cannot plan" in dock.status.text()
    dock.text.setPlainText(TEXT)
    dock.cpu.setValue(2)
    rows = dock.plan()
    assert len(rows) == 5 and dock.table.rowCount() == 5
    held = [dock.table.item(r, 3).text() for r in range(5)]
    assert "waits for cpu" in held


def test_licence_and_scratch_limits():
    jobs = jg.parse_jobs("a: licence 1; scratch 5\nb: licence 1; scratch 5")
    rows, waits = jg.schedule(jobs, {"licence": 1})
    assert [r["start"] for r in rows] == [0.0, 1.0] and waits[
        "b"
    ] == "waits for licence"
    rows, waits = jg.schedule(jobs, {"scratch": 10})
    assert [r["start"] for r in rows] == [0.0, 0.0]
    rows, waits = jg.schedule(jobs, {"scratch": 5})
    assert waits["b"] == "waits for scratch"


def test_live_status_follows_the_runs():
    jobs = jg.parse_jobs(TEXT)
    st = jg.live_status(jobs, {})
    assert st["mesh"] == "ready" and st["check"] == "waiting"
    assert st["report"] == "waiting"
    st = jg.live_status(jobs, {"mesh": "complete", "check": "running"})
    assert st["a"] == "waiting" and st["check"] == "running"
    st = jg.live_status(jobs, {"mesh": "complete", "check": "complete"})
    assert st["a"] == st["b"] == "ready"
    st = jg.live_status(jobs, {"mesh": "failed"})
    assert st["check"] == st["a"] == st["report"] == "blocked"
    done, counts = jg.progress(
        jg.live_status(jobs, {"mesh": "complete", "check": "running"})
    )
    assert done == pytest.approx(0.2) and counts["complete"] == 1
    assert jg.progress({}) == (0.0, {})


def test_dock_state_column_tracks_the_manager(qtbot):
    import os
    from types import SimpleNamespace

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.job_graph_dock import JobGraphDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    runs = {}
    win.run_monitor_dock = SimpleNamespace(run_manager=SimpleNamespace(runs=runs))
    dock = JobGraphDock(win)
    dock.text.setPlainText(TEXT)
    dock.plan()

    def column():
        return {
            dock.table.item(r, 0).text(): dock.table.item(r, 4).text()
            for r in range(dock.table.rowCount())
        }

    assert column()["mesh"] == "ready" and "0% complete" in dock.state_label.text()
    runs["mesh_1"] = SimpleNamespace(run_id="mesh_1", status="complete")
    runs["check"] = SimpleNamespace(run_id="check", status="running")
    dock.refresh_state()
    assert column()["mesh"] == "complete" and column()["check"] == "running"
    assert column()["a"] == "waiting" and "20% complete" in dock.state_label.text()
    runs["check"].status = "failed"
    dock.refresh_state()
    assert column()["report"] == "blocked"
    win.run_monitor_dock = None
    assert dock.run_statuses() == {}


def test_launch_ready_submits_in_order():
    from meshioplusplus_gui import job_graph as jg

    jobs = jg.parse_jobs(
        "mesh: run gen case1\nsolve: needs mesh; run fv case1\nplain: needs mesh"
    )
    assert jobs[0]["run"] == ("gen", "case1")
    sent = []
    launched, failed = jg.launch_ready(
        jobs, {}, lambda p, d, run_id: sent.append((run_id, p, d))
    )
    assert launched == ["mesh"] and sent == [("mesh", "gen", "case1")] and not failed
    launched, _ = jg.launch_ready(jobs, {"mesh": "complete"}, lambda *a, **k: 1 / 0)
    assert launched == []
    done, failed = jg.launch_ready(jobs, {"mesh": "complete"}, lambda *a, **k: 1 / 0)
    assert "solve" in failed
    with pytest.raises(ValueError):
        jg.parse_jobs("a: run onlyone")


def test_dock_launches_ready_stages(qtbot):
    from types import SimpleNamespace

    from meshioplusplus_gui.ui.job_graph_dock import JobGraphDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = JobGraphDock(win)
    dock.text.setPlainText("a: run p in1\nb: needs a; run p in2")
    assert dock.launch_ready() is None and "No run manager" in dock.status.text()
    sent = []
    manager = SimpleNamespace(
        runs={}, submit=lambda p, d, run_id: sent.append(run_id) or None
    )
    win.run_monitor_dock = SimpleNamespace(run_manager=manager)
    launched, failed = dock.launch_ready()
    assert launched == ["a"] and sent == ["a"] and "Launched 1" in dock.status.text()
