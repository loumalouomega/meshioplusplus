"""Workspace profiles, presentation tracks and the workflow cache."""

import pytest

pytest.importorskip("meshioplusplus_gui")
ws = pytest.importorskip("meshioplusplus_gui.workspace")
pt = pytest.importorskip("meshioplusplus_gui.presentation_tracks")
wc = pytest.importorskip("meshioplusplus_gui.workflow_cache")


def test_workspace_round_trip_and_quick_access():
    w = ws.Workspace("cad", groups=["sketch", "solid"], active_tab="CAD")
    w.pin("a")
    w.pin("b")
    w.pin("a", 1)
    assert w.quick_access == ["b", "a"]
    w.shortcuts[("global", "Ctrl+K")] = "search"
    again = ws.Workspace.from_json(w.to_json())
    assert again == w
    w.reset_quick_access(["x"])
    assert w.quick_access == ["x"]


def test_shortcut_conflicts_by_context():
    s = {
        ("global", "Ctrl+K"): "search",
        ("text", "Ctrl+K"): "kill_line",
        ("viewport", "Ctrl+K"): "search",
        ("sketch", "R"): "rect",
        ("viewport", "R"): "reset_view",
    }
    found = ws.shortcut_conflicts(s)
    assert [c[0] for c in found] == ["Ctrl+K"]
    assert found[0][1][0] == "global" and found[0][2] == ("text", "kill_line")


def test_preview_and_unavailable():
    w = ws.Workspace(groups=["g"], quick_access=["a", "gone"])
    p = ws.preview_import(w, ["a", "g"])
    assert p["unavailable"] == ["gone"] and p["usable_quick_access"] == ["a"]
    assert "reset_workspace" in ws.reachable_after_hiding(ws.Workspace())
    why = ws.explain_unavailable("probe", {"probe": {"field": "Select a field"}}, {})
    assert why == [("field", "Select a field")]


def test_track_modes_and_snapping():
    t = pt.Track("scale", "linear")
    assert t.add(0.97, 0.0, snap=[1.0], tol=0.05) == 1.0
    t.add(3.0, 10.0)
    assert t.value(2.0) == pytest.approx(5.0)
    t.mode = "hold"
    assert t.value(2.0) == 0.0
    t.mode = "ease"
    assert t.value(2.0) == pytest.approx(5.0) and t.value(1.5) < 2.5
    with pytest.raises(ValueError):
        pt.Track("x", "cubic")


def test_discrete_samples_unless_interpolated():
    assert pt.sample_time([0, 1, 2], 1.6) == 1.0
    assert pt.sample_time([0, 1, 2], 1.6, interpolate=True) == 1.6


def test_interrupted_export_resumes_to_same_sequence(tmp_path):
    tr = pt.Track("clip", "linear", [(0.0, 0.0), (4.0, 4.0)])
    manifest = pt.plan_frames([tr], [0, 1, 2, 3, 4])
    for e in manifest[:2]:  # interrupted after two frames
        (tmp_path / f"frame_{e['frame']:05d}.png").write_bytes(b"x")
        pt.record_frame(tmp_path, e)
    todo = pt.pending_frames(manifest, tmp_path)
    assert [e["frame"] for e in todo] == [2, 3, 4]
    changed = pt.plan_frames([tr], [0, 1, 2, 3, 4], {"w": 800})
    assert len(pt.pending_frames(changed, tmp_path)) == 5
    assert manifest == pt.plan_frames([tr], [0, 1, 2, 3, 4])


def test_cache_reruns_only_downstream():
    cache = wc.WorkflowCache()
    calls = []

    def step(name):
        def fn(v, p):
            calls.append(name)
            return v + name + str(p.get("o", ""))

        return fn

    def steps(o):
        return [
            ("mesh", {}, "v1", step("m")),
            ("export", {"o": o}, "v1", step("e")),
        ]

    _, r = cache.run(steps(1), "")
    assert r == {"mesh": "not cached", "export": "not cached"}
    _, r = cache.run(steps(1), "")
    assert r == {"mesh": "cached", "export": "cached"}
    calls.clear()
    _, r = cache.run(steps(2), "")
    assert calls == ["e"] and r["mesh"] == "cached" and r["export"] == "params changed"
    _, r = cache.run([("mesh", {}, "v2", step("m")), steps(2)[1]], "")
    assert r["mesh"] == "provider changed" and r["export"] == "upstream step reran"


def test_command_search_keeps_unavailable_commands_last():
    entries = [
        ("open", "&Open file", True),
        ("probe", "Probe a point", False),
        ("op_clean", "Clean_mesh", True),
        ("op_probe", "Probe over time", True),
    ]
    got = ws.search_commands(entries, "probe")
    assert [k for k, _, _ in got] == ["op_probe", "probe"]
    assert got[1][2] is False  # kept, marked unavailable
    assert ws.search_commands(entries, "")[0][0] == "open"
    assert len(ws.search_commands(entries, "")) == 4
    assert ws.search_commands(entries, "clean mesh")[0][1] == "Clean mesh"
    assert ws.search_commands(entries, "open file")[0][1] == "Open file"
    assert ws.search_commands(entries, "zzz") == []


def test_extension_command_owners_and_example_generator(tmp_path):
    import os
    import subprocess
    import sys
    from pathlib import Path

    from meshioplusplus_gui import extension_check as ec
    from meshioplusplus_gui.automation import DesktopExtension, ExtensionRegistry

    reg = ExtensionRegistry()
    reg.register(DesktopExtension("a", "1", commands={"x": print, "y": print}))
    reg.register(DesktopExtension("b", "1", commands={"x": print}, enabled=False))
    assert ec.command_owners(reg)["x"] == ["a", "b"]
    assert ("x", "b", False) in ec.command_status(reg)
    assert ("y", "a", True) in ec.command_status(reg)
    files = ec.generate_example("demo_ext")
    for fname, text in files.items():
        (tmp_path / fname).write_text(text)
    gui_src = Path(__import__("meshioplusplus_gui").__path__[0]).parent
    out = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(tmp_path)],
        capture_output=True,
        text=True,
        env={
            **os.environ,
            "PYTHONPATH": os.pathsep.join(map(str, (gui_src, tmp_path))),
        },
    )
    assert out.returncode == 0, out.stdout + out.stderr
    with pytest.raises(ValueError):
        ec.generate_example("not a name")


def test_compatibility_kit_passes_the_example_and_fails_a_broken_one():
    from meshioplusplus_gui import extension_check as ec
    from meshioplusplus_gui.automation import DesktopExtension

    ns = {}
    exec(ec.generate_example("kit_demo")["kit_demo.py"], ns)
    rows = ec.compatibility_kit(ns["build"])
    assert len(rows) == 6 and all(ok for _, ok, _ in rows), rows
    rows = ec.compatibility_kit(lambda: DesktopExtension("bad", "1", commands={"x": 3}))
    assert [n for n, ok, _ in rows if not ok] == ["commands are callable"]
    rows = ec.compatibility_kit(lambda: 1 / 0)
    assert not any(
        ok for n, ok, _ in rows if n in ("registers", "commands are callable")
    )


def test_dock_ownership_and_open_close_cycles():
    from meshioplusplus_gui import extension_check as ec
    from meshioplusplus_gui.automation import DesktopExtension, ExtensionRegistry

    reg = ExtensionRegistry()
    reg.register(
        DesktopExtension("a", "1", commands={"x": print}, docks={"Tools": dict})
    )
    reg.register(DesktopExtension("b", "1", docks={"Tools": dict}, enabled=False))
    assert ec.dock_owners(reg) == {"Tools": ["a", "b"]}
    rows = ec.ownership(reg)
    assert ("dock", "Tools", "b", False) in rows and ("command", "x", "a", True) in rows

    class Dock:
        def __init__(self, broken=False):
            self.v, self.broken = False, broken

        def show(self):
            self.v = not self.broken

        def hide(self):
            self.v = False

        def isVisible(self):
            return self.v

    out = dict(
        (n, (ok, d))
        for n, ok, d in ec.dock_cycle_check({"ok": Dock(), "bad": Dock(True)})
    )
    assert out["ok"][0] and not out["bad"][0] and "did not open" in out["bad"][1]
    assert ec.dock_cycle_check({}) == []


def test_undo_and_cancellation_checks():
    import numpy as np
    from meshioplusplus_gui import extension_check as ec

    def good(session):
        doc = session.document("kit")
        import copy

        m = copy.deepcopy(doc.mesh)
        m.point_data["x"] = np.zeros(3)
        session._replace(doc, m, label="ext edit")

    def silent(session):
        session.documents["kit"].mesh.points[0, 0] = 5.0  # bypasses the history

    ok, detail = ec.undo_check(good)
    assert ok, detail
    ok, detail = ec.undo_check(silent)
    assert not ok
    ok, detail = ec.undo_check(lambda s: 1 / 0)
    assert not ok and "ZeroDivisionError" in detail
    assert ec.undo_check(lambda s: None)[0] is False
    ok, detail = ec.cancellation_check()
    assert ok, detail


def test_session_event_and_migration_checks():
    from meshioplusplus_gui import extension_check as ec

    ok, detail = ec.events_check(lambda event, name: None)
    assert ok, detail
    seen = []
    ec.events_check(lambda event, name: seen.append(event))
    assert seen.index("added") < seen.index("changed") < seen.index("removed")

    def boom(event, name):
        if event == "changed":
            raise RuntimeError("listener bug")

    ok, detail = ec.events_check(boom)
    assert not ok and "listener bug" in detail
    ok, detail = ec.migration_check({"a": 1, "b": [2, 3]})
    assert ok, detail
    assert ec.migration_check()[0]


def test_kit_runs_an_extensions_own_listener_and_edit():
    import copy

    from meshioplusplus_gui import extension_check as ec
    from meshioplusplus_gui.automation import DesktopExtension

    def good_edit(session):
        doc = session.document("kit")
        m = copy.deepcopy(doc.mesh)
        m.points = m.points + 1.0
        session._replace(doc, m, label="ext")

    seen = []
    rows = ec.compatibility_kit(
        lambda: DesktopExtension(
            "x", "1", listener=lambda e, n: seen.append(e), edit=good_edit
        )
    )
    assert len(rows) == 8 and all(ok for _, ok, _ in rows), rows
    assert "added" in seen
    assert {n for n, _, _ in rows} >= {
        "session listener behaves",
        "edit is one undoable step",
    }

    def bad_listener(event, name):
        raise RuntimeError("listener bug")

    rows = ec.compatibility_kit(
        lambda: DesktopExtension("x", "1", listener=bad_listener, edit=lambda s: None)
    )
    failed = {n: d for n, ok, d in rows if not ok}
    assert "listener bug" in failed["session listener behaves"]
    assert "changed nothing" in failed["edit is one undoable step"]
