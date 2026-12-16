"""Solver log diagnostics linked to elements."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meshioplusplus as mio  # noqa: E402

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui.session import Session  # noqa: E402

LOG = """step 1 started
WARNING: element 2 has a negative Jacobian
ERROR: element 3 distorted, material steel missing
ERROR: element 99 unknown
note: converged in 4 iterations
"""


def _dock(qtbot):
    from meshioplusplus_gui.ui.solver_log_dock import SolverLogDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    win.session = Session()
    return win, SolverLogDock(win)


def test_parse_and_filter(qtbot):
    win, dock = _dock(qtbot)
    dock.text.setPlainText(LOG)
    assert (
        len(dock.parse()) == 4
        and "2 error(s), 1 warning(s), 1 note(s)" in dock.status.text()
    )
    dock.level.setCurrentText("error")
    assert dock.table.rowCount() == 2
    assert "material steel" in dock.table.item(0, 3).text()


def test_select_elements(qtbot):
    win, dock = _dock(qtbot)
    dock.text.setPlainText(LOG)
    dock.parse()
    assert dock.select_elements() is None and "Cannot select" in dock.status.text()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]])
    tri = np.array([[0, 1, 2], [1, 3, 2], [0, 1, 3]])
    win.session.add(mio.Mesh(pts, [("triangle", tri)]), "m")
    assert dock.select_elements() == [1, 2]
    assert "1 number(s) out of range" in dock.status.text()
    dock.one_based.setChecked(False)
    assert dock.select_elements() == [2]
    dock.level.setCurrentText("note")
    assert dock.select_elements() == [] and "No mentioned" in dock.status.text()


def test_load(qtbot, tmp_path):
    win, dock = _dock(qtbot)
    dock.path.setText(str(tmp_path / "none.log"))
    assert not dock.load() and "Cannot read" in dock.status.text()
    f = tmp_path / "a.log"
    f.write_text(LOG)
    dock.path.setText(str(f))
    assert dock.load() and "element 2" in dock.text.toPlainText()


CASES = (
    "plate: element 2 5; material steel\nbracket: element 7\nweld: node 4  # no match\n"
)


def test_cases_parse():
    from meshioplusplus_gui import solver_log

    c = solver_log.parse_cases(CASES)
    assert c["plate"] == {"element": {"2", "5"}, "material": {"steel"}}
    for bad in (
        "",
        "x element 1",
        ": element 1",
        "a: bogus 1",
        "a: element",
        "a: element 1\na: node 2",
    ):
        with pytest.raises(ValueError):
            solver_log.parse_cases(bad)


def test_retry_names_affected_cases(qtbot):
    win, dock = _dock(qtbot)
    dock.cases.setPlainText("bad line")
    assert dock.retry() is None and "Cannot read cases" in dock.status.text()
    dock.cases.setPlainText(CASES)
    dock.text.setPlainText(LOG)
    dock.parse()
    assert dock.retry() == ["plate"]
    assert "Retry 1 of 3 case(s): plate" in dock.status.text()
    assert dock.case_table.rowCount() == 3
    states = {
        dock.case_table.item(r, 0).text(): dock.case_table.item(r, 1).text()
        for r in range(3)
    }
    assert states["plate"] in ("failed", "suspect")
    assert sorted(states.values()).count("clean") == 2
    dock.level.setCurrentText("note")
    assert dock.retry() == [] and "No case is named" in dock.status.text()


def test_rerun_queue_gives_up(qtbot):
    from meshioplusplus_gui import solver_log

    rows = [
        dict(case="a", status="failed"),
        dict(case="b", status="failed"),
        dict(case="c", status="suspect"),
        dict(case="d", status="clean"),
    ]
    assert solver_log.rerun_queue(rows, {"b": 2}) == dict(queue=["a"], given_up=["b"])
    assert solver_log.rerun_queue(rows, include_suspect=True)["queue"] == [
        "a",
        "b",
        "c",
    ]
    import pytest

    with pytest.raises(ValueError):
        solver_log.rerun_queue(rows, max_attempts=0)
    win, dock = _dock(qtbot)
    dock.cases.setPlainText("bad line")
    assert dock.rerun() is None and "Cannot plan reruns" in dock.status.text()
    dock.cases.setPlainText(CASES)
    dock.text.setPlainText(LOG)
    dock.parse()
    plan = dock.rerun()
    assert plan["queue"] == ["plate"]
    dock.attempts.setPlainText("plate 2")
    assert "plate" not in dock.rerun()["queue"]


def test_load_the_selected_runs_log(qtbot, tmp_path):
    from types import SimpleNamespace

    win, dock = _dock(qtbot)
    assert dock.load_run_log() is None and "Select a run" in dock.status.text()
    log = tmp_path / "out.log"
    log.write_text(LOG)
    rec = SimpleNamespace(stdout_path=str(log))
    win.run_monitor_dock = SimpleNamespace(
        run_manager=SimpleNamespace(runs={"r1": rec}), _selected_run_id="r1"
    )
    assert dock.load_run_log() == "r1"
    assert dock.diagnostics and dock.status.text().startswith("Run r1: ")
    rec.stdout_path = str(tmp_path / "missing.log")
    assert dock.load_run_log() is None and "Cannot read" in dock.status.text()


def test_relaunch_keeps_the_parent(qtbot, tmp_path):
    import sys
    from types import SimpleNamespace

    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile

    mgr = LocalRunManager(tmp_path / "ws")
    mgr.register_profile(SolverProfile("py", sys.executable, ["-c", "print('ok')"]))
    src = tmp_path / "case"
    src.mkdir()
    (src / "model.txt").write_text("m")
    first = mgr.submit("py", src, run_id="r1")
    mgr.wait("r1", timeout=30)
    again = mgr.relaunch("r1")
    assert again.run_id == "r1_retry1" and again.input_snapshot != first.input_snapshot
    mgr.wait("r1_retry1", timeout=30)
    assert mgr.relaunch("r1").run_id == "r1_retry2"
    assert (tmp_path / "ws" / "r1" / "stdout.log").is_file()
    assert (tmp_path / "ws" / "r1_retry1" / "input" / "model.txt").read_text() == "m"
    win, dock = _dock(qtbot)
    assert dock.relaunch() is None and "Select a run" in dock.status.text()
    win.run_monitor_dock = SimpleNamespace(run_manager=mgr, _selected_run_id="r1")
    rec = dock.relaunch()
    assert rec.run_id == "r1_retry3" and "Started r1_retry3" in dock.status.text()
    mgr.wait("r1_retry2", timeout=30)
    mgr.wait("r1_retry3", timeout=30)


def test_relaunch_only_the_planned_cases(qtbot, tmp_path):
    import sys
    from types import SimpleNamespace

    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile

    win, dock = _dock(qtbot)
    dock.cases.setPlainText(CASES)
    dock.text.setPlainText(LOG)
    dock.parse()
    assert dock.relaunch_planned() is None
    assert "no run manager" in dock.status.text()
    mgr = LocalRunManager(tmp_path / "ws")
    mgr.register_profile(SolverProfile("py", sys.executable, ["-c", "pass"]))
    src = tmp_path / "case"
    src.mkdir()
    (src / "m.txt").write_text("m")
    mgr.submit("py", src, run_id="bracket")
    mgr.wait("bracket", timeout=30)
    win.run_monitor_dock = SimpleNamespace(run_manager=mgr, _selected_run_id=None)
    res = dock.relaunch_planned()
    assert res == dict(started=[], missing=["plate"])
    mgr.submit("py", src, run_id="plate")
    mgr.wait("plate", timeout=30)
    res = dock.relaunch_planned()
    assert res == dict(started=["plate_retry1"], missing=[])
    assert "bracket_retry1" not in mgr.runs  # a clean case is left alone
    mgr.wait("plate_retry1", timeout=30)


def test_failed_runs_are_retried_up_to_the_limit(tmp_path):
    import sys

    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile

    mgr = LocalRunManager(tmp_path / "ws")
    mgr.register_profile(
        SolverProfile("bad", sys.executable, ["-c", "raise SystemExit(3)"])
    )
    mgr.register_profile(SolverProfile("ok", sys.executable, ["-c", "pass"]))
    src = tmp_path / "case"
    src.mkdir()
    (src / "m.txt").write_text("m")
    mgr.submit("bad", src, run_id="a")
    mgr.submit("ok", src, run_id="b")
    mgr.wait("a", timeout=30)
    mgr.wait("b", timeout=30)
    assert mgr.runs["a"].status == "failed" and mgr.runs["b"].status == "complete"
    assert mgr.rerun_failed(max_attempts=3) == ["a_retry1"]
    assert mgr.rerun_failed(max_attempts=3) == []  # the retry is still running or new
    mgr.wait("a_retry1", timeout=30)
    assert mgr.rerun_failed(max_attempts=3) == ["a_retry2"]
    mgr.wait("a_retry2", timeout=30)
    assert mgr.rerun_failed(max_attempts=3) == []  # used all three attempts
    assert sorted(mgr.runs) == ["a", "a_retry1", "a_retry2", "b"]
    import pytest

    with pytest.raises(ValueError):
        mgr.rerun_failed(max_attempts=0)


def test_dock_retries_failed_runs(qtbot, tmp_path):
    import sys
    from types import SimpleNamespace

    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile

    win, dock = _dock(qtbot)
    assert dock.retry_failed() is None and "no run manager" in dock.status.text()
    mgr = LocalRunManager(tmp_path / "ws")
    mgr.register_profile(
        SolverProfile("bad", sys.executable, ["-c", "raise SystemExit(1)"])
    )
    src = tmp_path / "case"
    src.mkdir()
    (src / "m.txt").write_text("m")
    mgr.submit("bad", src, run_id="x")
    mgr.wait("x", timeout=30)
    win.run_monitor_dock = SimpleNamespace(run_manager=mgr, _selected_run_id=None)
    assert dock.retry_failed(2) == ["x_retry1"]
    mgr.wait("x_retry1", timeout=30)
    assert dock.retry_failed(2) == [] and "No failed run" in dock.status.text()


def test_monitor_retries_failed_runs_when_asked(qtbot, tmp_path):
    import sys

    from meshioplusplus_gui.runner import LocalRunManager, SolverProfile
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.run_monitor_dock import RunMonitorDock

    mgr = LocalRunManager(tmp_path / "ws")
    mgr.register_profile(
        SolverProfile("bad", sys.executable, ["-c", "raise SystemExit(1)"])
    )
    src = tmp_path / "case"
    src.mkdir()
    (src / "m.txt").write_text("m")
    mgr.submit("bad", src, run_id="j")
    mgr.wait("j", timeout=30)
    dock = RunMonitorDock(Session(), run_manager=mgr)
    qtbot.addWidget(dock)
    dock.refresh()
    assert sorted(mgr.runs) == ["j"]  # off by default
    dock.auto_retry.setChecked(True)
    dock.refresh()
    assert "j_retry1" in mgr.runs and "Retrying: j_retry1" in dock.status_label.text()
    mgr.wait("j_retry1", timeout=30)
    dock.refresh()
    mgr.wait("j_retry2", timeout=30)
    dock.refresh()
    assert sorted(mgr.runs) == ["j", "j_retry1", "j_retry2"]  # three attempts
