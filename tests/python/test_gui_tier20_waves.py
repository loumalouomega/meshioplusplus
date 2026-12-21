"""Tests for tier 20 waves 2–6 (20.9, 20.12–20.34, 20.42)."""

from __future__ import annotations

import numpy as np
import pytest


def test_20_9_accessibility_helpers():
    from meshioplusplus_gui import accessibility as acc

    res = acc.check_translucent_contrast((0, 0, 0), (1, 1, 1), 0.8, (0, 0, 0))
    assert res["passes"] is True
    assert acc.locale_independent_float(" 3.14159 ") == pytest.approx(3.14159)
    with pytest.raises(ValueError):
        acc.locale_independent_float("3,14")
    assert acc.format_canonical_float(1234.5) == "1234.5"
    rtl = acc.check_rtl_and_scaling("مرحبا", scale=2.0)
    assert rtl["is_rtl"] is True and rtl["scaled_font_pt"] == 20.0


def test_20_12_sketch_planes_helpers():
    from meshioplusplus_gui import sketch_planes as sp

    plane = sp.Plane([1, 2, 3], [1, 0, 0], [0, 0, 1])
    mat = sp.plane_to_matrix(plane)
    assert np.allclose(mat[:3, 3], [1, 2, 3])
    assert sp.parse_coord("3,4") == (3.0, 4.0)
    assert sp.parse_coord("@1,2", origin=(3, 4)) == (4.0, 6.0)
    px, py = sp.parse_coord("@10<90", origin=(0, 0))
    assert np.isclose(px, 0.0, atol=1e-9) and np.isclose(py, 10.0)
    pt, rel = sp.snap_with_relation((0.05, 0.02), vertices=[(0, 0)], tol=0.2)
    assert pt == (0.0, 0.0) and rel == "vertex"
    defects = sp.check_chain_defects([((0, 0), (1, 0)), ((1, 0), (1, 1e-6))])
    assert defects["tiny_segments"] == [1]
    assert len(defects["open_endpoints"]) == 2
    outer = [(0, 0), (10, 0), (10, 10), (0, 10)]
    hole = [(2, 2), (8, 2), (8, 8), (2, 8)]
    island = [(4, 4), (6, 4), (6, 6), (4, 6)]
    cls = sp.classify_loops([outer, hole, island])
    assert [lp["kind"] for lp in cls["loops"]] == ["outer", "hole", "island"]
    assert np.isclose(cls["net_area"], 100.0 - 36.0 + 4.0)
    assert len(sp.rounded_slot_loop(10.0, 2.0)) >= 10


def test_20_13_constraint_solver_helpers():
    from meshioplusplus_gui.constraint_solver import DesignConfigurations, Sketch

    sk = Sketch([[0, 0], [1, 0], [0, 1], [1, 1]])
    sk.fix(0, [0, 0])
    sk.fix(1, [2, 0])
    sk.distance(0, 1, 5.0)
    sk.solve()
    rep = sk.minimal_conflict_subset()
    assert rep["conflicting"]
    assert 2 in rep["suppress_to_resolve"]
    snap = sk.save_snapshot()
    sk.points[0] = [9, 9]
    sk.restore_snapshot(snap)
    assert np.allclose(sk.points[0], snap[0])

    cfgs = DesignConfigurations({"w": 10, "h": "w * 2"})
    cfgs.add("wide", {"w": 20})
    prev = cfgs.preview_switch("wide", {"plate": ["w"], "label": ["x"]})
    assert prev["affected_features"] == ["plate"]
    assert cfgs.switch("wide")["h"] == 40.0


def test_20_14_feature_tree_helpers():
    from meshioplusplus_gui.feature_tree import FeatureTree, pattern_positions

    ft = FeatureTree()
    ft.add("base")
    ft.add("rib", reads=["base"])
    ft.add("hole", reads=["rib"])
    assert ft.parent_child_graph()["base"]["children"] == ["rib"]
    assert ft.can_reorder("rib", 0)[0] is False
    assert ft.can_reorder("hole", 2)[0] is True
    assert ft.check_delete("base") == ["rib", "hole"]
    with pytest.raises(ValueError, match="cycle"):
        ft.replace_reference("base", "x", "hole")
    assert len(pattern_positions(4, 5.0, skipped=[2])) == 3


def test_20_15_idealisation_helpers():
    from meshioplusplus_gui.idealisation import (
        compare_geometry_metrics,
        inventory_candidates,
    )

    feats = [
        {"name": "vent1", "kind": "hole", "size": 0.5, "tags": []},
        {"name": "vent2", "kind": "hole", "size": 0.5, "tags": []},
        {"name": "port", "kind": "hole", "size": 0.5, "tags": ["pressure_port"]},
    ]
    inv = inventory_candidates(
        feats, target_size=1.0, keep_rules={"pressure_port": "functional port"}
    )
    assert [c["name"] for c in inv["candidates"]] == ["vent1", "vent2"]
    assert inv["protected"][0]["name"] == "port"
    assert inv["groups"][0]["names"] == ["vent1", "vent2"]
    cmp = compare_geometry_metrics(
        {"volume": 10.0, "centroid": [0, 0, 0]},
        {"volume": 9.9, "centroid": [0.01, 0, 0]},
        tolerances={"volume": 0.2, "centroid": 0.05},
    )
    assert cmp["ok"] is True


def test_20_16_to_20_20_helpers(tmp_path):
    from meshioplusplus_gui import blocking, interference, section_drawing
    from meshioplusplus_gui import shared_topology as st
    from meshioplusplus_gui import size_field as sf

    # 20.16
    assert interference.classify_fit(-0.1) == "penetration"
    assert interference.classify_fit(0.0) == "touching"
    assert interference.classify_fit(0.5) == "positive_clearance"
    sw = interference.sweep_collision(lambda t: 1.0 - t, 0.0, 2.0, refine_tol=1e-3)
    assert sw["collided"] and abs(sw["stop_param"] - 1.0) < 1e-2
    tree = interference.ComponentTree()
    tree.add_definition("washer", [[0, 0, 0], [1, 0, 0]])
    tree.add_occurrence("w1", "washer")
    tree.add_occurrence("w2", "washer")
    tree.move_occurrence("w1", [5, 0, 0])
    assert np.allclose(tree.world_points("w2")[0], [0, 0, 0])

    # 20.17
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    caps = st.cap_multiple_ports(pts, {"inlet": [(0, 1), (1, 2), (2, 0)]})
    assert "inlet" in caps and len(caps["inlet"]["triangles"]) == 3
    inv = st.build_patch_inventory([{"name": "in", "role": "inlet", "area": 2.0}])
    assert inv[0]["role"] == "inlet"

    # 20.18
    assert section_drawing.scaled_span(40.0, 1, 2) == 20.0
    dxf = section_drawing.export_dxf_segments([((0, 0), (40, 0))], tmp_path / "a.dxf")
    assert "40" in dxf and "LINE" in dxf
    flagged = section_drawing.flag_detached_callouts(
        [{"ref_id": "h1"}, {"ref_id": "h2"}], {"h1"}
    )
    assert flagged[0]["detached"] is False and flagged[1]["detached"] is True

    # 20.19
    box = sf.BoxSource([0, 0, 0], [1, 1, 1], size=0.1)
    cyl = sf.CylinderSource([0, 0, 0], [0, 0, 2], radius=0.5, size=0.2)
    sizes, winner = sf.combine_sources([box, cyl], [[0.5, 0.5, 0.5]], background=1.0)
    assert np.isclose(sizes[0], 0.1) and int(winner[0]) == 0
    assert sf.gap_size(0.9, 3) == pytest.approx(0.3)
    assert sf.curvature_size(10.0, 10.0) > 0.0

    # 20.20
    og = blocking.ogrid_template(1.0, 2.0, n_circ=16, n_rad=4)
    assert len(og["blocks"]) == 4 and len(og["links"]) == 4
    chain = blocking.conflict_chain(
        [blocking.Block("a", (4, 2, 1)), blocking.Block("b", (6, 2, 1))],
        [("a", 0, "b", 0)],
        locked={("a", 0), ("b", 0)},
    )
    assert chain == [("a", 0), ("b", 0)]
    dist = blocking.edge_distribution(10.0, 4, bias=2.0, symmetric=True)
    assert np.isclose(dist[0], 0.0) and np.isclose(dist[-1], 10.0)


def test_20_21_to_20_25_helpers():
    from meshioplusplus_gui import acceptance, bl_design
    from meshioplusplus_gui import material_curves as mc
    from meshioplusplus_gui import repair_history as rh
    from meshioplusplus_gui import solver_capability as sc

    # 20.21
    yp = bl_design.overlay_y_plus([1.0, 2.0, 0.2], target_y_plus=1.0)
    assert yp["status"] == ["ok", "too_coarse", "too_fine"]
    assert bl_design.provider_bl_options("mmg", first=0.01, count=5, ratio=1.2)[
        "supported"
    ]
    assert not bl_design.provider_bl_options(
        "mmg", first=0.01, count=5, ratio=1.2, strategy="exclude"
    )["supported"]

    # 20.22
    patch = rh.build_repair_patch([0], {0: [1, 2]}, rings=1, locked_nodes=[5])
    assert patch["cells"] == [0, 1, 2] and patch["locked_nodes"] == [5]
    ranked = rh.rank_candidates(
        [{"name": "bad", "min_quality": 0.1}, {"name": "good", "min_quality": 0.8}]
    )
    assert ranked[0]["name"] == "good"

    # 20.23
    clusters = acceptance.cluster_failed_cells([0, 1, 5], {0: [1], 1: [0], 5: []})
    assert len(clusters) == 2 and clusters[0]["kind"] == "patch"
    assert clusters[1]["kind"] == "outlier"
    mat = acceptance.pass_matrix(
        {
            "strict": [
                acceptance.Criterion("q", ">=", 0.5),
                acceptance.Criterion("m", ">=", 0.0),
            ]
        },
        {"q": [0.8, 0.9]},
    )
    assert mat["strict"] == {"q": "pass", "m": "missing"}

    # 20.24
    schema = [
        {"name": "mode", "required": True, "choices": ["conduction", "convection"]},
        {
            "name": "h",
            "required": True,
            "visible_when": {"mode": "convection"},
            "min": 0.0,
        },
    ]
    r1 = sc.evaluate_schema(schema, {"mode": "conduction"})
    assert r1["export_allowed"] is True and "h" in r1["hidden_reasons"]
    r2 = sc.evaluate_schema(schema, {"mode": "convection"})
    assert r2["export_allowed"] is False

    # 20.25
    assert mc.interpolate_with_policy(1.5, [1, 2], [10, 20]) == pytest.approx(15.0)
    with pytest.raises(ValueError):
        mc.interpolate_with_policy(3.0, [1, 2], [10, 20], policy="reject")
    assert mc.validate_stiffness_matrix(np.eye(3))["valid"] is True
    assert mc.validate_stiffness_matrix([[1, 2], [0, 1]])["valid"] is False
    cf = mc.cylindrical_frame([[1, 0, 0], [0, 1, 0]])
    assert np.allclose(cf["tangent"][0], [0, 1, 0])


def test_20_26_to_20_34_and_20_42_helpers(tmp_path):
    from meshioplusplus_gui import beam_sections, connections, deck_inspect
    from meshioplusplus_gui import design_exploration as de
    from meshioplusplus_gui import field_graph as fg
    from meshioplusplus_gui import job_graph, large_models
    from meshioplusplus_gui import load_functions as lf
    from meshioplusplus_gui import stress_recovery as sr
    from meshioplusplus_gui import thermal_setup as ts

    # 20.26
    rot = beam_sections.rotated_principal_axes(10.0, 2.0, 0.0, roll_deg=90.0)
    assert np.isclose(rot["ixx"], 2.0) and np.isclose(rot["iyy"], 10.0)

    # 20.27
    combos = lf.evaluate_combinations(
        {"dead": 10.0, "wind": 5.0},
        [{"name": "nl", "factors": {"dead": 1.0, "wind": 1.0}}],
        linear=False,
    )
    assert combos[0]["valid"] is False

    # 20.28
    holes = [
        {"name": "h1", "center": [0, 0, 0], "axis": [0, 0, 1], "diameter": 1.0},
        {"name": "h2", "center": [0, 0, 2], "axis": [0, 0, 1], "diameter": 1.0},
        {"name": "off", "center": [5, 0, 0], "axis": [0, 0, 1], "diameter": 1.0},
    ]
    res = connections.find_coaxial_holes(holes)
    assert len(res["aligned"]) == 1 and res["excluded"] == ["off"]

    # 20.29
    bal = ts.flux_balance(
        [
            {"patch": "in", "quantity": "mass", "value": 1.0},
            {"patch": "out", "quantity": "mass", "value": -1.0},
        ]
    )
    assert bal["balanced"] is True

    # 20.30
    d1 = "*NODE\n1, 0, 0, 0\n*UNKNOWN\n42\n"
    d2 = "*NODE\n1, 0, 0, 0\n*UNKNOWN\n99\n"
    diff = deck_inspect.semantic_diff(d1, d2)
    assert diff["changed"][0]["keyword"] == "UNKNOWN"
    cls = deck_inspect.classify_records(deck_inspect.parse(d1), {"NODE"})
    assert cls[0]["status"] == "editable" and cls[1]["status"] == "preserved_verbatim"

    # 20.31
    cmp_r = job_graph.compare_resource_use({"solve": {"cpu": 4}}, {"solve": {"cpu": 8}})
    assert cmp_r["solve"]["cpu"]["ratio"] == 2.0
    qp = tmp_path / "queue.json"
    job_graph.save_queue_state(qp, {"mesh": "complete", "solve": "ready"})
    assert job_graph.load_queue_state(qp)["statuses"]["solve"] == "ready"

    # 20.32
    pf = de.pareto_front(
        [[1, 2], [2, 1], [3, 3], [0, 0]], feasible=[True, True, True, False]
    )
    assert pf == [0, 1]

    # 20.33
    times = np.array([0.0, 0.3, 1.1, 2.0])
    vals = times**2 + 2.0 * times + 1.0
    deriv = fg.time_derivative_nonuniform(times, vals)
    assert np.allclose(deriv, 2.0 * times + 2.0)
    frz = fg.freeze_field(vals, "t**2 + 2*t + 1", "rev-1")
    assert frz["frozen"] is True and frz["source_revision"] == "rev-1"

    # 20.34
    by_g, contrib = sr.nodal_average_by_group(
        [[0, 1], [1, 2]], [10.0, 20.0], ["A", "B"], 3
    )
    assert by_g["A"][1] == 10.0 and by_g["B"][1] == 20.0
    assert len(contrib[1]) == 2

    # 20.42
    pmap = large_models.ProxyIdMap([100, 205, 399])
    assert pmap.resolve(1) == 205
    assert large_models.coalesce_seek([1, 2, 7]) == 7
