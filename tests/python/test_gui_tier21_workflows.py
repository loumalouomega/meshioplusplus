"""Remaining tier 21 kernels: planes, features, topology, decks, paths."""

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")


def mod(name):
    return pytest.importorskip(f"meshioplusplus_gui.{name}")


def test_sketch_planes():
    sp = mod("sketch_planes")
    pl = sp.Plane.from_points([0, 0, 1], [1, 0, 1], [0, 1, 1])
    assert pl.n.tolist() == [0, 0, 1]
    xy = pl.to_local([[2, 3, 5]])
    assert xy.tolist() == [[2, 3]] and pl.distance([[2, 3, 5]])[0] == 4
    assert np.allclose(pl.to_world(xy), [[2, 3, 1]])
    assert np.allclose(pl.project([[2, 3, 5]]), [[2, 3, 1]])
    assert pl.offset(2).origin[2] == 3
    assert sp.snap([1.4, 2.6], 0.5).tolist() == [1.5, 2.5]
    assert np.allclose(sp.snap([1.0, 0.1], 0.001, 45.0), [1.00498756, 0.0], atol=1e-2)
    with pytest.raises(ValueError):
        sp.Plane.from_points([0, 0, 0], [1, 0, 0], [2, 0, 0])


def test_feature_tree():
    ft = mod("feature_tree")
    t = ft.FeatureTree()
    t.add("base")
    t.add("hole", ["base"])
    t.add("fillet", ["hole"])
    t.add("rib", ["base"])
    assert t.dependents("base") == ["hole", "fillet", "rib"]
    assert t.suppress("hole") == ["fillet"]
    assert t.active() == ["base", "rib"]
    t.unsuppress("hole")
    t.rollback = "hole"
    assert t.active() == ["base", "hole"]
    t.rollback = None
    with pytest.raises(ValueError):
        t.delete("base")
    with pytest.raises(KeyError):
        t.add("x", ["nope"])

    def boom(_):
        raise RuntimeError("bad fillet")

    res, failed = t.rebuild(
        {"base": lambda r: 1, "hole": lambda r: 2, "fillet": boom, "rib": lambda r: 3}
    )
    assert set(res) == {"base", "hole", "rib"} and failed == {"fillet": "bad fillet"}
    t.delete("rib")


def test_idealisation():
    ide = mod("idealisation")
    assert ide.is_thin(1, 100) and not ide.is_thin(20, 100)
    mid, th = ide.midsurface([[0, 0, 1], [1, 0, 1]], [[0, 0, -1], [1, 0, -1]])
    assert mid[:, 2].tolist() == [0, 0] and th.tolist() == [2, 2]
    assert ide.small_features([0.5, 4, 0.1], 1) == [0, 2]
    v = [[0, 0, 0], [0.001, 0, 0], [5, 0, 0]]
    assert ide.gaps(v, 0.01)[0][:2] == (0, 1)
    assert ide.sew(v, 0.01).tolist() == [0, 0, 2]


def test_shared_topology():
    st = mod("shared_topology")
    a = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
    b = [[1, 0, 0], [0, 1, 0], [1, 1, 0]]
    pts, maps = st.merge_nodes({"a": a, "b": b})
    assert len(pts) == 4
    faces = {"a": [(0, 1), (1, 2), (2, 0)], "b": [(0, 1), (1, 2), (2, 0)]}
    shared = st.shared_faces(faces, maps)
    assert list(shared.values()) == [["a", "b"]]
    assert len(st.outer_faces(faces, maps)) == 4
    lo, hi = st.enclosure(pts, 1.0)
    assert lo.tolist() == [-1, -1, -1] and hi.tolist() == [2, 2, 1]


def test_section_drawing():
    sd = mod("section_drawing")
    pts = [[0, 0, -1], [0, 0, 1], [1, 0, 2]]
    hit = sd.section_edges(pts, [(0, 1), (1, 2)], [0, 0, 0], [0, 0, 1])
    assert len(hit) == 1 and hit[0][1].tolist() == [0, 0, 0]
    assert sd.dimension([0, 0, 0], [3, 4, 0])["length"] == 5
    segs = sd.hatch([[0, 0], [4, 0], [4, 4], [0, 4]], 1.0, 0.0)
    assert len(segs) == 4 and all(np.isclose(abs(s[1, 0] - s[0, 0]), 4) for s in segs)
    assert sd.title_block("T", "1:2", "mm", "B")["scale"] == "1:2"


def test_blocking():
    bl = mod("blocking")
    a, b = bl.Block("a", (4, 3, 2)), bl.Block("b", (6, 3, 2))
    links = [("a", 0, "b", 0)]
    assert bl.link_check([a, b], links) == [("a", 0, "b", 0, 4, 6)]
    bl.propagate([a, b], links)
    assert a.divisions[0] == 6 and bl.total_cells([a, b]) == 72
    layers = bl.sweep_layers(10.0, 1.0, 2.0)
    assert sum(layers) == pytest.approx(10.0) and layers[:3] == [1, 2, 4]
    with pytest.raises(ValueError):
        bl.Block("x", (0, 1, 1))


def test_bl_design():
    bd = mod("bl_design")
    y = bd.first_height(1.0, 10.0, 1.0, 1.5e-5)
    assert 1e-6 < y < 1e-4
    h, tot = bd.layers(0.1, 1.2, 5)
    assert tot[-1] == pytest.approx(0.1 * (1.2**5 - 1) / 0.2)
    n = bd.count_for_thickness(0.1, 1.2, 1.0)
    assert bd.layers(0.1, 1.2, n)[1][-1] >= 1.0 > bd.layers(0.1, 1.2, n - 1)[1][-1]
    assert bd.collapsed([1, 0.2, 1], 0.5).tolist() == [1]


def test_repair_history():
    rh = mod("repair_history")
    cells = [(0, 1, 2), (0, 2, 3), (0, 3, 4)]  # a fan with a free outer loop
    loops = rh.boundary_loops(cells)
    assert len(loops) == 1 and sorted(loops[0]) == [0, 1, 2, 3, 4]
    assert len(rh.fill_hole([0, 1, 2, 3])) == 2
    assert rh.preserved({"s": [1, 2], "t": [1]}, {"s": [1], "t": [1]}) == {
        "s": ([2], [])
    }
    log = rh.RepairLog()
    log.record("add", n=2)
    log.record("add", n=3)
    assert log.replay({"add": lambda s, n: s + n}, 0) == 5
    assert log.undo()["n"] == 3 and log.replay({"add": lambda s, n: s + n}, 0) == 2


def test_capability_and_thermal_and_connections():
    sc = mod("solver_capability")
    assert sc.missing("modal", {"material:elastic", "bc:fixed"}) == ["material:density"]
    assert sc.solvers_for("flow", {"a": {"flow"}, "b": {"modal"}}) == ["a"]
    assert sc.unsupported("flow", {"material:viscosity"}) == ["bc:inlet", "bc:outlet"]
    assert "temperature" in sc.outputs("heat_transfer")
    with pytest.raises(KeyError):
        sc.missing("magic", [])
    th = mod("thermal_setup")
    assert th.biot(10, 0.01, 200) < 0.1 and th.regime(1000) == "laminar"
    assert th.nusselt_flat_plate(1e5, 0.7) == pytest.approx(
        0.664 * 1e5**0.5 * 0.7 ** (1 / 3)
    )
    assert th.fourier_step(1e-5, 1e-3) == pytest.approx(0.025)
    assert th.time_constant(1000, 4000, 1e-6, 10, 1e-3) == pytest.approx(400.0)
    assert "lumped model acceptable" in th.recommend(0.01, 1e5)
    cn = mod("connections")
    p = cn.circular_pattern([0, 0], 1.0, 4)
    share = cn.shear_share(p, [100, 0])
    assert np.allclose(share, [[25, 0]] * 4)
    twist = cn.shear_share(p, [0, 0], moment=4.0)
    assert np.allclose(np.linalg.norm(twist, axis=1), 1.0)
    assert cn.critical_fastener(cn.shear_share(p, [100, 0], 8.0))[1] > 25
    assert cn.preload(10, 0.01) == pytest.approx(5000)
    assert cn.bearing_stress(1000, 0.01, 0.005) == pytest.approx(2e7)


DECK = """** comment
*NODE
1, 0, 0
*MATERIAL, NAME=steel
*SOLID SECTION, material=steel, ELSET=e
*SOLID SECTION, MATERIAL=brass, ELSET=f
"""


def test_deck_inspection():
    di = mod("deck_inspect")
    blocks = di.parse(DECK)
    assert di.counts(blocks)["NODE"] == 1 and di.names(blocks, "MATERIAL") == ["steel"]
    bad = di.undefined_references(blocks, {"SOLID SECTION": "MATERIAL"})
    assert bad == [(6, "SOLID SECTION", "brass")]
    assert di.round_trips(DECK)
    assert "*SOLID SECTION, ELSET=e, MATERIAL=steel" in di.normalise(blocks)


def test_paths_and_plots():
    pa = mod("paths")
    p = pa.Path([[0, 0], [3, 0], [3, 4]])
    assert p.length == 7 and p.at(5).tolist() == [[3, 2]]
    assert p.nearest([3.2, 1.0]) == pytest.approx(4.0)
    assert len(p.insert(1.5).points) == 4 and p.insert(1.5).length == 7
    s, v = pa.sample(p, lambda x: x[0], 8)
    assert v[0] == 0 and v[-1] == 3
    rows = pa.moving_probe(p, lambda x, t: x[0] * t, [0, 1, 10], 2.0)
    assert rows[1] == (1.0, 2.0, 2.0) and rows[2][1] == 7
    with pytest.raises(ValueError):
        pa.Path([[0, 0]])
    pc = mod("plot_composition")
    a, b = pc.Panel("T", "t", "T", "K"), pc.Panel("P", "t", "P", "Pa")
    a.add("n1", [0, 1, 2], [0, 10, 20])
    b.add("n1", [0, 2], [5, 9])
    comp = pc.Composition([a, b])
    assert comp.set_cursor(1.0) == {"T": {"n1": 10.0}, "P": {"n1": 7.0}}
    assert comp.shared_range() == (0, 2) and comp.mismatched_units() == ["K", "Pa"]
    assert pc.grid_layout(3, 2) == (2, [(0, 0, 1, 1), (0, 1, 1, 1), (1, 0, 1, 2)])
