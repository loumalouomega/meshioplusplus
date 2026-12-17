"""Accessibility, size fields, acceptance, studies, scale and diagnostics."""

import zipfile

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
ac = pytest.importorskip("meshioplusplus_gui.accessibility")
sf = pytest.importorskip("meshioplusplus_gui.size_field")
acc = pytest.importorskip("meshioplusplus_gui.acceptance")
de = pytest.importorskip("meshioplusplus_gui.design_exploration")
lm = pytest.importorskip("meshioplusplus_gui.large_models")
db = pytest.importorskip("meshioplusplus_gui.diagnostics_bundle")


def test_contrast_and_cvd():
    assert ac.contrast_ratio((0, 0, 0), (1, 1, 1)) == pytest.approx(21.0)
    assert ac.passes((0, 0, 0), (1, 1, 1))
    assert not ac.passes((0.6, 0.6, 0.6), (1, 1, 1))
    assert ac.passes((0.5, 0.5, 0.5), (1, 1, 1), large=True)
    red, green = (1, 0, 0), (0, 0.6, 0)
    assert ac.distinguishable([red, green, (0, 0, 1)], "deuteranopia", 0.4) == [(0, 1)]
    with pytest.raises(ValueError):
        ac.simulate(red, "none")
    assert ac.status_label("warning") == ("▲", "Warning")
    assert ac.nearest_to_point([[0, 0, 0], [1, 1, 1]], [0.9, 1, 1]) == 1
    assert ac.announce("node", 5, 2.5, "K") == "node 5, 2.5 K"
    assert ac.announce("node", 5, 2.5, "K", last="node 5, 2.5 K") is None
    assert ac.table_rows([0, 1], [2, 3]) == [("0", "2"), ("1", "3")]


def test_size_field():
    pts = np.array([[0.0, 0, 0], [1, 0, 0], [10, 0, 0]])
    near = sf.Source([0, 0, 0], 0.1, radius=0.5, growth=0.5)
    s = sf.evaluate([near], pts, background=2.0)
    assert s[0] == pytest.approx(0.1) and s[1] == pytest.approx(0.35) and s[2] == 2.0
    line = sf.LineSource([0, 0, 0], [10, 0, 0], 0.2, growth=0.0)
    assert sf.evaluate([line], pts, 1.0).tolist() == [0.2, 0.2, 0.2]
    assert sf.gradation([1, 2, 4], np.array([[0, 1], [1, 2]])) == 2.0
    assert sf.compare([2, 2], [1, 4])[:2] == (0.5, 2.0)
    assert sf.estimated_cells([0.5], 1.0) == pytest.approx(8.0)
    with pytest.raises(ValueError):
        sf.Source([0, 0, 0], -1)


def test_acceptance_and_adapt():
    crit = [acc.Criterion("quality", ">=", 0.3, max_fraction=0.1)]
    report, ok = acc.check(crit, {"quality": [0.9] * 9 + [0.1]})
    assert ok and report[0]["cells"] == [9]
    report, ok = acc.check(crit, {"quality": [0.9] * 8 + [0.1, 0.2]})
    assert not ok
    with pytest.raises(KeyError):
        acc.check(crit, {})

    def measure(mesh):
        return {"quality": mesh}

    def refine(mesh, cells):
        mesh = list(mesh)
        for c in cells:
            mesh[c] = 0.9
        return mesh

    final, hist = acc.adapt_loop(
        [0.9, 0.1, 0.1], [acc.Criterion("quality", ">=", 0.3)], measure, refine
    )
    assert final == [0.9] * 3 and [h["accepted"] for h in hist] == [False, True]
    _, hist = acc.adapt_loop(
        [0.1, 0.1], [acc.Criterion("quality", ">=", 0.3)], measure, lambda m, c: m
    )
    assert hist[-1].get("stalled")


def test_design_exploration():
    names, x = de.full_factorial({"a": [1, 2], "b": [10, 20, 30]})
    assert x.shape == (6, 2)
    names, s = de.latin_hypercube({"a": (0, 1), "b": (5, 6)}, 10, seed=3)
    assert all(
        sorted((s[:, k] - lo) * 10 // 1) == list(range(10))
        for k, lo in enumerate((0, 5))
    )
    resp = 3 * s[:, 0] + 0.1 * s[:, 1]
    coef, r2 = de.sensitivity(s, resp)
    assert abs(coef[0]) > 5 * abs(coef[1]) and r2 > 0.99
    assert de.summarize([1, 2, 3, np.nan])["count"] == 3
    assert de.exceedance([1, 5, np.nan, 7], 4) == pytest.approx(2 / 3)
    old = {"c1": {"t": 1, "w": 5}, "c2": {"t": 2, "w": 5}}
    new = {"c1": {"t": 1, "w": 9}, "c2": {"t": 3, "w": 5}, "c3": {"t": 1, "w": 5}}
    assert de.rerun_set(old, new, ["t"]) == ["c2", "c3"]


def test_large_models():
    e = lm.estimate_bytes(1000, 2000, 4, [("point", 1)], frames=3)
    assert e["geometry"] == 24000 and e["fields"] == 24000
    cache = lm.FrameCache(100)
    cache.put(0, "a", 40)
    cache.put(1, "b", 40)
    cache.get(0)
    cache.put(2, "c", 40)
    assert cache.keys() == [0, 2] and cache.evictions == [(1, "budget")]
    cache.drop_except({2})
    assert cache.keys() == [2] and cache.evictions[-1] == (0, "stale")
    assert cache.used <= 100
    with pytest.raises(ValueError):
        cache.put(9, "x", 101)
    sched = lm.FrameScheduler()
    t1, t2 = sched.request(5), sched.request(3)
    assert not sched.complete(t1, "late") and sched.complete(t2, "ok")
    assert sched.active == (3, "ok")
    assert lm.pick_full_resolution(np.array([10, 20, 30]), 1) == 20


def test_diagnostic_bundle_excludes_models(tmp_path):
    log = "opened /home/alice/models/plate.msh for alice"
    b = db.collect({"gui": "1"}, "vtk-gl", ["open", "mesh"], log, include_log=True)
    assert "alice" not in db.redact(log, user="alice")
    assert "/home/alice" not in b["log"]
    assert "log" not in db.collect({}, "x", [], log)
    out = db.write(tmp_path / "d.zip", b)
    assert zipfile.ZipFile(out).namelist() == ["bundle.json"]
    with pytest.raises(ValueError):
        db.write(tmp_path / "e.zip", b, files=["plate.MSH"])


def test_strip_literals_keeps_the_command():
    assert db.strip_literals("session.open('/home/a/x.step', name=\"p\")") == (
        'session.open("…", name="…")'
    )
