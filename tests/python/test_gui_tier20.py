"""Tests for tier 20 GUI roadmap features (20.2, 20.3, 20.6, 20.10, 20.11.4)."""

from __future__ import annotations

import numpy as np
from meshioplusplus_gui import project_revisions as pr
from meshioplusplus_gui.problem import (
    BoundaryCondition,
    Material,
    ProblemDefinition,
    SectionAssignment,
)
from meshioplusplus_gui.session import Session

import meshioplusplus as mio


def test_branch_comparison_diffs_assignments_and_run_inputs():
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    s = Session()
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "part")
    prob = ProblemDefinition(name="plate", problem_type="linear_elasticity")
    prob.materials["steel"] = Material(name="steel", properties={"E": 200e9, "nu": 0.3})
    prob.sections.append(
        SectionAssignment(property_id=1, region="all", material="steel", thickness=0.01)
    )
    prob.conditions.append(
        BoundaryCondition(
            name="fix",
            kind="displacement",
            region="left",
            stage=prob.stages[0].name,
            value=[0.0, None, None],
        )
    )
    s.problem = prob
    s.commit_checkpoint()

    s.fork_branch("revised")
    s.problem.conditions.append(
        BoundaryCondition(
            name="load",
            kind="force",
            region="right",
            stage=s.problem.stages[0].name,
            value=[100.0, 0.0, 0.0],
        )
    )
    s.problem.conditions[0].value = [0.0, 0.0, None]
    s.problem.materials["steel"].properties["E"] = 210e9
    s.problem.length_unit = "mm"
    s.commit_checkpoint()

    diff = s.compare_branches("main", "revised")
    assert diff["assignments"]["conditions"]["added"] == ["load"]
    assert diff["assignments"]["conditions"]["changed"] == ["fix"]
    assert diff["assignments"]["conditions"]["removed"] == []
    assert diff["assignments"]["sections"] == {
        "added": [],
        "removed": [],
        "changed": [],
    }
    assert diff["run_inputs"]["materials"]["changed"] == ["steel"]
    assert diff["run_inputs"]["settings"]["changed"] == ["length_unit"]
    assert pr.compare_problems(None, None)["assignments"]["conditions"] == {
        "added": [],
        "removed": [],
        "changed": [],
    }


def _unit_cube_surface():
    """6-face unit cube surface mesh with named side cell_sets."""
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    )
    quads = np.array(
        [
            [0, 3, 2, 1],  # z=0 bottom
            [4, 5, 6, 7],  # z=1 top
            [0, 1, 5, 4],  # y=0 front
            [2, 3, 7, 6],  # y=1 back
            [0, 4, 7, 3],  # x=0 left
            [1, 2, 6, 5],  # x=1 right
        ],
        dtype=np.int64,
    )
    return mio.Mesh(
        pts,
        [("quad", quads)],
        cell_sets={
            "bottom": [np.array([0])],
            "top": [np.array([1])],
            "front": [np.array([2])],
            "back": [np.array([3])],
            "left": [np.array([4])],
            "right": [np.array([5])],
        },
    )


def test_boundary_coverage_unit_cube_one_unassigned_side():
    from meshioplusplus_gui.interfaces import (
        classify_boundary_coverage,
        create_repair_selection,
    )

    cube = _unit_cube_surface()
    conds = [
        BoundaryCondition(
            name="fix_bot", kind="displacement", region="bottom", value=[0, 0, 0]
        ),
        BoundaryCondition(name="load_top", kind="pressure", region="top", value=10.0),
        BoundaryCondition(
            name="sym_front", kind="displacement", region="front", value=[None, 0, None]
        ),
        BoundaryCondition(
            name="sym_back", kind="displacement", region="back", value=[None, 0, None]
        ),
        BoundaryCondition(name="dup_left_a", kind="pressure", region="left", value=1.0),
        BoundaryCondition(name="dup_left_b", kind="pressure", region="left", value=2.0),
    ]
    report = classify_boundary_coverage(cube, conds)
    assert np.isclose(report.total_area, 6.0)
    assert np.isclose(report.unassigned_area, 1.0)
    assert np.isclose(report.conflicting_area, 1.0)
    unassigned = [p for p in report.patches if p.status == "unassigned"]
    assert len(unassigned) == 1
    assert unassigned[0].cell_indices == [5]
    assert np.allclose(unassigned[0].normal, [1.0, 0.0, 0.0])

    s = Session()
    s.add(cube, "cube")
    sel = create_repair_selection(s, "missing_bc", unassigned[0].cell_indices)
    assert sel["ids"] == [5]
    assert sel["count"] == 1


def test_contact_coverage_detects_gap_penetration_and_reversed_normal():
    from meshioplusplus_gui.interfaces import InterfacePair, diagnose_contact_coverage

    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 0.05],
            [1.0, 0.0, 0.05],
            [1.0, 1.0, 0.05],
            [0.0, 1.0, 0.05],
        ]
    )
    # Opposing normals: master faces +Z, secondary faces -Z.
    quads_ok = np.array([[0, 1, 2, 3], [4, 7, 6, 5]], dtype=np.int64)
    mesh_ok = mio.Mesh(
        pts,
        [("quad", quads_ok)],
        cell_sets={"master": [np.array([0])], "secondary": [np.array([1])]},
    )
    pair = InterfacePair("p", "contact", "master", "secondary", tolerance=0.2)
    diag_ok = diagnose_contact_coverage(mesh_ok, pair)
    assert diag_ok.opposing_normals is True
    assert diag_ok.reversed_normal is False
    assert np.isclose(diag_ok.max_gap, 0.05)
    assert np.isclose(diag_ok.max_penetration, 0.0)
    assert np.isclose(diag_ok.unmatched_master_area, 0.0)

    # Flip secondary winding -> same normal -> reversed_normal flagged!
    quads_flip = np.array([[0, 1, 2, 3], [4, 5, 6, 7]], dtype=np.int64)
    mesh_flip = mio.Mesh(
        pts,
        [("quad", quads_flip)],
        cell_sets={"master": [np.array([0])], "secondary": [np.array([1])]},
    )
    diag_flip = diagnose_contact_coverage(mesh_flip, pair)
    assert diag_flip.opposing_normals is False
    assert diag_flip.reversed_normal is True


def test_layered_result_scenes_and_scene_spec():
    import pytest
    from meshioplusplus_gui.layers import LayerStack, ResultLayer
    from meshioplusplus_gui.reports import SceneSpec

    stack = LayerStack()
    iso = ResultLayer(
        name="T_iso",
        document="cfd",
        kind="contour",
        source_field="temperature",
        color_field="speed",
        color_range=(0.0, 20.0),
        cmap="viridis",
        opacity=0.8,
        clip_scope="none",
        params={"values": [350.0]},
        source_revision="rev-2",
    )
    cut = ResultLayer(
        name="p_cut",
        document="cfd",
        kind="slice",
        source_field="pressure",
        color_range=(-100.0, 100.0),
        cmap="coolwarm",
        clip_scope="local",
        params={"origin": [0.5, 0.0, 0.0], "normal": [1.0, 0.0, 0.0]},
        source_revision="rev-2",
    )
    stack.add(iso, grid="shared-grid-obj")
    stack.add(cut, grid="second-should-reuse")
    assert stack.shared_grid("cfd") == "shared-grid-obj"

    stack.cache_derived("T_iso", object(), 1024)
    stack.cache_derived("p_cut", object(), 2048)
    stack.set_visible("T_iso", False)
    assert [leg["layer"] for leg in stack.legends()] == ["p_cut"]
    assert stack.evict_hidden() == ["T_iso"]
    assert stack.memory_report()["total_bytes"] == 2048

    stack.set_visible("T_iso", True)
    stack.reorder(["p_cut", "T_iso"])
    assert [layer.name for layer in stack.layers] == ["p_cut", "T_iso"]

    stack.lock("p_cut", True)
    with pytest.raises(ValueError, match="locked"):
        stack.remove("p_cut")

    dup = stack.duplicate("T_iso")
    assert dup.name == "T_iso (copy)"
    stack.remove(dup.name)

    stack.solo("T_iso")
    assert [layer.name for layer in stack.layers if layer.visible] == ["T_iso"]
    stack.unsolo()
    assert len([layer for layer in stack.layers if layer.visible]) == 2

    missing = stack.validate_sources({"cfd": {"temperature", "pressure"}})
    assert missing == [("T_iso", "speed")]
    assert iso.missing_source == "speed"

    # Round-trip through reports.SceneSpec
    spec = SceneSpec(
        name="thermal-review",
        camera={"position": [1, 2, 3]},
        layers=stack.to_dict()["layers"],
        legends=stack.legends(),
        source_revisions={"cfd": "rev-2"},
        physical_time=1.25,
    )
    reopened = SceneSpec.from_dict(spec.to_dict())
    assert reopened.physical_time == 1.25
    assert reopened.source_revisions == {"cfd": "rev-2"}
    assert len(reopened.legends) == 2
    rebuilt = LayerStack.from_dict({"layers": reopened.layers})
    assert [layer.name for layer in rebuilt.layers] == ["p_cut", "T_iso"]
    assert rebuilt.layers[1].color_field == "speed"


def test_cad_revision_review_bidirectional_and_approval(tmp_path):
    from meshioplusplus_gui.design_handoff import (
        CorrespondenceTable,
        build_correspondence,
        sample_bidirectional_deviation,
    )

    # Outer box identical [0, 10]x[0, 10], internal bore shifted in X by +1.0.
    old_pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [4.0, 4.0, 0.0],
            [5.0, 4.0, 0.0],
            [5.0, 5.0, 0.0],
            [4.0, 5.0, 0.0],
        ]
    )
    new_pts = old_pts.copy()
    new_pts[4:8, 0] += 1.0
    quads = np.array([[0, 1, 2, 3], [4, 5, 6, 7]], dtype=np.int64)
    old_m = mio.Mesh(
        old_pts,
        [("quad", quads)],
        cell_sets={"outer": [np.array([0])], "bore": [np.array([1])]},
    )
    new_m = mio.Mesh(
        new_pts,
        [("quad", quads)],
        cell_sets={"outer": [np.array([0])], "bore": [np.array([1])]},
    )
    dev = sample_bidirectional_deviation(old_m, new_m, tol=1e-3)
    assert np.isclose(dev["symmetric_max_deviation"], np.hypot(0.5, 0.5))
    assert np.isclose(dev["total_uncovered_area"], 2.0)  # 1.0 old + 1.0 new bore wall
    assert dev["old_to_new"]["moved_face_pairs"][0][0] == "bore"

    # Split a loaded face -> export blocked until individually approved; undo restores.
    split_pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ]
    )
    loaded_old = mio.Mesh(
        np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [0.0, 1.0, 0.0]]),
        [("quad", np.array([[0, 1, 2, 3]], dtype=np.int64))],
        cell_sets={"loaded_face": [np.array([0])]},
    )
    loaded_new = mio.Mesh(
        split_pts,
        [("quad", np.array([[0, 1, 4, 3], [1, 2, 5, 4]], dtype=np.int64))],
        cell_sets={"loaded_a": [np.array([0])], "loaded_b": [np.array([1])]},
    )
    tbl = build_correspondence(
        loaded_old,
        loaded_new,
        ["loaded_face"],
        old_hash="aaa111",
        new_hash="bbb222",
    )
    tbl.attach_impacts(
        mesh_sizes={"loaded_face": ["h=0.2"]},
        dimensions={"loaded_face": ["L=2.0"]},
        assignments={"loaded_face": ["pressure=100Pa"]},
    )
    assert tbl.export_blocked is True
    assert len(tbl.pending_approvals) == 1
    assert tbl.entries["loaded_face"].affected_assignments == ["pressure=100Pa"]

    tbl.approve("loaded_face", ["loaded_a", "loaded_b"])
    assert tbl.export_blocked is False
    out = tmp_path / "decisions.json"
    tbl.save_decisions(out)
    reloaded = CorrespondenceTable.load_decisions(out)
    assert reloaded.old_hash == "aaa111"
    assert reloaded.new_hash == "bbb222"
    assert reloaded.entries["loaded_face"].chosen_targets == ["loaded_a", "loaded_b"]

    assert tbl.undo() == "loaded_face"
    assert tbl.export_blocked is True
    assert tbl.entries["loaded_face"].approved is False


def test_precise_viewport_selection_helpers():
    from meshioplusplus_gui.selection_ops import (
        CandidateCycler,
        PickCandidate,
        SelectionFilter,
        brush_select,
        lasso_select,
        pick_visible_or_through,
    )

    flt = SelectionFilter(
        entity_kind="cad_face",
        cell_types=("quad",),
        blocks=(0,),
        cad_ids=(3,),
        through=False,
        crossing=True,
    )
    txt = flt.readout()
    assert "cad_face" in txt and "visible" in txt and "crossing" in txt
    assert flt.apply([0, 1, 2], [("quad", 2), ("triangle", 1)]) == [0, 1]

    # Box 0 strictly inside [0, 10]x[0, 10]; box 1 crosses the boundary.
    centers = np.array([[5.0, 5.0], [10.0, 5.0]])
    bounds = np.array([[2.0, 2.0, 8.0, 8.0], [9.0, 4.0, 12.0, 6.0]])
    poly = np.array([[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]])
    assert lasso_select(centers, poly, crossing=False, bounds=bounds).tolist() == [0]
    assert lasso_select(centers, poly, crossing=True, bounds=bounds).tolist() == [0, 1]

    assert brush_select(
        centers, [5.0, 5.0], 5.0, crossing=False, bounds=bounds
    ).tolist() == [0]
    assert brush_select(
        centers, [5.0, 5.0], 5.0, crossing=True, bounds=bounds
    ).tolist() == [0, 1]

    # Two overlapping plates at z=1.0 and z=2.0.
    assert pick_visible_or_through([10, 20], [2.0, 1.0], through=False) == [20]
    assert pick_visible_or_through([10, 20], [2.0, 1.0], through=True) == [20, 10]

    cycler = CandidateCycler(
        [
            PickCandidate("plate_b", 1, 42, 2.5),
            PickCandidate("plate_a", 0, 7, 1.0),
        ]
    )
    assert cycler.current.document == "plate_a"
    assert "block 0" in cycler.current.label() and "id 7" in cycler.current.label()
    assert cycler.next().document == "plate_b"
    assert cycler.prev().document == "plate_a"
