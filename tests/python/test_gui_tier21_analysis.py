"""Selection tools, load functions, signals, modal correlation, extensions."""

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
sel = pytest.importorskip("meshioplusplus_gui.selection_ops")
lf = pytest.importorskip("meshioplusplus_gui.load_functions")
sg = pytest.importorskip("meshioplusplus_gui.signal_analysis")
md = pytest.importorskip("meshioplusplus_gui.modal")
ex = pytest.importorskip("meshioplusplus_gui.extension_check")


def test_windows_lasso_brush():
    c = np.array([[0.5, 0.5], [1.5, 0.5], [3, 3]])
    b = np.array([[0, 0, 1, 1], [1.2, 0, 1.8, 1], [2.8, 2.8, 3.2, 3.2]])
    assert list(sel.window_select(c, (0, 0, 1.5, 1))) == [0, 1]
    assert list(sel.window_select(c, (0, 0, 1.5, 1), bounds=b)) == [0]
    assert list(sel.window_select(c, (0, 0, 1.5, 1), crossing=True, bounds=b)) == [0, 1]
    tri = [(0, 0), (4, 0), (0, 4)]
    assert list(sel.lasso_select(c, tri)) == [0, 1]
    assert list(sel.brush_select(c, (0, 0), 1.0)) == [0]
    assert sel.depth_candidates([2.0, 1.0, 1.0], [5, 9, 7]) == [7, 9]


def _strip():
    # five quads in a row; cells 2 and 3 share a "fold" edge
    cells = [[i, i + 1, i + 6, i + 5] for i in range(5)]
    return cells, *sel.adjacency(cells)


def test_grow_shrink_stop_and_angle():
    cells, adj, edges = _strip()
    assert sel.grow({0}, adj) == {0, 1, 2, 3, 4}
    assert sel.grow({0}, adj, rings=2) == {0, 1, 2}
    assert sel.grow({0}, adj, stop={2}) == {0, 1}
    assert sel.shrink({0, 1, 2, 3, 4}, adj) == {0, 1, 2, 3, 4}
    assert sel.shrink({1, 2, 3}, adj) == {2}
    normals = [[0, 0, 1]] * 3 + [[0, 1, 0]] * 2
    assert sel.grow_by_angle({0}, adj, normals, 30) == {0, 1, 2}
    assert sel.non_manifold_cells(edges) == set()


def test_selection_undo_is_separate():
    h = sel.SelectionHistory({1})
    h.set({1, 2})
    h.invert({1, 2, 3})
    assert h.current == {3}
    assert h.undo() == {1, 2}
    assert h.undo() == {1}
    assert h.redo() == {1, 2}
    h.set({9})
    assert h.redo() == {9}


def test_time_functions_and_combinations():
    ramp = lf.TimeFunction("ramp", start=0, end=2, value=10)
    assert ramp(1.0) == pytest.approx(5.0) and ramp(5.0) == 10
    table = lf.TimeFunction("table", times=[0, 1], values=[0, 4])
    assert table(0.5) == pytest.approx(2.0)
    with pytest.raises(ValueError):
        lf.TimeFunction("table", times=[1, 1], values=[0, 1])
    loads = {"dead": [1.0, 2.0], "wind": [3.0, -9.0]}
    c1 = lf.Combination("1.35D", {"dead": 1.35})
    c2 = lf.Combination("D+W", {"dead": 1.0, "wind": 1.5})
    assert list(c2.evaluate(loads, {"wind": ramp}, 2.0)) == [1 + 45, 2 - 135]
    name, vals = lf.governing_combination([c1, c2], loads, 1)
    assert name == "D+W" and vals["1.35D"] == pytest.approx(2.7)
    with pytest.raises(KeyError):
        lf.Combination("x", {"nope": 1}).evaluate(loads)


def test_signals():
    t = np.arange(0, 2, 0.01)
    v = np.sin(2 * np.pi * 5 * t) + 3 + 0.5 * t
    assert sg.dominant_frequency(t, sg.detrend(v)) == pytest.approx(5.0, abs=0.5)
    s = np.sin(2 * np.pi * 2 * t)
    d = np.roll(s, 7)
    assert sg.lag(s, d, 0.01) == pytest.approx(0.07)
    assert sg.moving_average([0, 0, 9, 0, 0], 3).tolist() == [0, 3, 3, 3, 0]
    m = sg.fit_metrics([1, 2, 3], [1, 2, 4])
    assert m["bias"] == pytest.approx(1 / 3)
    g, r = sg.resample([0, 1, 3], [0, 1, 3], 0.5)
    assert r.tolist() == g.tolist()
    with pytest.raises(ValueError):
        sg.spectrum([0, 1, 3], [0, 1, 2])


def test_modal():
    a = np.array([[1.0, 1.0], [1.0, -1.0]])
    b = a[:, ::-1] * np.array([2.0, -3.0])
    assert md.match_modes(a, b) == [(0, 1, 1.0), (1, 0, 1.0)]
    assert md.mac(a, a)[0, 1] == pytest.approx(0.0)
    shapes = np.array([[1.0], [2.0]])
    f = np.linspace(1, 20, 2000)
    h = md.frf(f, [10.0], shapes, 0.02, 0, 1)
    (peak,) = md.resonance_peaks(f, h)
    assert peak[0] == pytest.approx(10.0, abs=0.05)


def test_extension_conflicts_and_settings():
    e = {
        "a": {"shortcuts": {"Ctrl+Q": "x"}, "enabled": True},
        "b": {"shortcuts": {"Ctrl+Q": "y"}, "enabled": False},
    }
    assert ex.conflicts(e) == []
    assert ex.preview_enable(e, "b") == [("Ctrl+Q", [("a", "x"), ("b", "y")])]
    e["b"]["enabled"] = True
    assert len(ex.conflicts(e)) == 1
    e["a"]["enabled"] = False
    assert ex.conflicts(e) == []
    kept, missing = ex.preserve_settings({"a": 1, "gone": 2}, {"a"})
    assert kept == {"a": 1, "gone": 2} and missing == ["gone"]
