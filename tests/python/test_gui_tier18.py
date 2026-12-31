"""Tier 18 desktop pre- and post-processing tests (18.1–18.6 + cantilever study)."""

from __future__ import annotations

import math
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pytest

import meshioplusplus as mio

from .helpers_gl import require_offscreen_gl

_SRC = (
    Path(__file__).resolve().parents[2]
    / "packages"
    / "python"
    / "meshioplusplus-gui"
    / "src"
)
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from meshioplusplus_gui.calculator import (  # noqa: E402
    evaluate_formula,
    principal_values,
    reduce_field,
    time_envelope,
    von_mises_stress,
)
from meshioplusplus_gui.measurements import (  # noqa: E402
    export_dimensions_table,
    export_drawing,
    mass_properties,
    measure_angle,
    measure_clearance,
    measure_distance,
    measure_path_length,
    measure_projected_distance,
    measure_radius,
    section_properties,
)
from meshioplusplus_gui.problem import (  # noqa: E402
    BoundaryCondition,
    MaterialLibrary,
    ProblemDefinition,
    SectionAssignment,
    TimeFunction,
    integrate_load_resultant,
)
from meshioplusplus_gui.project import (  # noqa: E402
    AssetRef,
    inspect_project,
    migrate_manifest,
    sha256_file,
)
from meshioplusplus_gui.quality import (  # noqa: E402
    AcceptanceProfile,
    move_node_protected,
    preview_local_edit,
    review_quality,
)
from meshioplusplus_gui.reports import EngineeringReport, compare_results  # noqa: E402
from meshioplusplus_gui.runner import (  # noqa: E402
    LocalRunManager,
    SolverProfile,
    parse_convergence_log,
    scan_completed_frames,
)
from meshioplusplus_gui.selections import (  # noqa: E402
    SelectionSet,
    preview_selection_remap,
)
from meshioplusplus_gui.session import Session  # noqa: E402
from meshioplusplus_gui.solver_export import export_kratos_case  # noqa: E402

try:
    import pytestqt  # noqa: F401
    import qtconsole  # noqa: F401
except ImportError:  # pragma: no cover
    _HAS_QT = False
else:
    _HAS_QT = True


def _unit_box_tets(nx=2, ny=2, nz=2, size=(1.0, 1.0, 1.0)):
    return mio.box(dims=(nx, ny, nz), size=size, cell_type="tetra")


# -- 18.1.1 Portable studies and recovery ------------------------------------
def test_18_1_1_portable_project_recovery_and_relinking(tmp_path):
    # Two identically named source files in different folders
    d1, d2 = tmp_path / "dir_a", tmp_path / "dir_b"
    d1.mkdir()
    d2.mkdir()
    m1 = _unit_box_tets(2, 2, 2, size=(1.0, 1.0, 1.0))
    m2 = _unit_box_tets(2, 2, 2, size=(2.0, 1.0, 1.0))
    mio.write(d1 / "mesh.vtu", m1)
    mio.write(d2 / "mesh.vtu", m2)

    companion_src = tmp_path / "result_companion.json"
    companion_src.write_text('{"tip_u": -0.012}\n', encoding="utf-8")

    s = Session()
    s.open(str(d1 / "mesh.vtu"))
    s.open(str(d2 / "mesh.vtu"))
    assert list(s.documents) == ["mesh", "mesh-2"]
    s.companions.append(
        AssetRef(
            id="comp_res_1",
            kind="result",
            name="tip_summary",
            rel_path="result_companion.json",
            sha256=sha256_file(companion_src),
            original_path=str(companion_src),
        )
    )

    proj_dir = tmp_path / "study_orig"
    s.save_project(
        str(proj_dir),
        portable=True,
        embedded_scripts={
            "danger.py": "raise AssertionError('script must stay inert!')\n"
        },
    )
    s.autosave_project(str(proj_dir), portable=True)

    # Move the entire project to a new location
    moved = tmp_path / "study_moved"
    shutil.move(str(proj_dir), str(moved))

    # Simulate an interrupted save (stray corrupt .tmp file) and remove the companion
    (moved / ".project.mioproj.json.interrupted.tmp").write_text(
        "{corrupt", encoding="utf-8"
    )
    comp_copy = next((moved / "assets").glob("comp_res_1_*"))
    comp_copy.unlink()

    # Read-only inspection flags the missing companion and leaves scripts inert
    insp = inspect_project(moved)
    assert insp.has_autosave
    assert not insp.intact
    assert len(insp.missing) == 1
    assert insp.missing[0].asset_id == "comp_res_1"
    assert insp.missing[0].reason == "missing"

    # Reopen intact revision without executing embedded script
    reopened = Session()
    open_insp = reopened.open_project(str(moved))
    assert list(reopened.documents) == ["mesh", "mesh-2"]
    assert "danger.py" in reopened.embedded_scripts
    assert len(open_insp.missing) == 1
    np.testing.assert_allclose(reopened.document("mesh").mesh.points.max(0), [1, 1, 1])
    np.testing.assert_allclose(
        reopened.document("mesh-2").mesh.points.max(0), [2, 1, 1]
    )

    # Relink missing companion
    relinked = Session()
    ok_insp = relinked.open_project(
        str(moved), relinks={"comp_res_1": str(companion_src)}
    )
    assert ok_insp.intact

    # Portable zip archive round-trip & v0 migration
    archive = tmp_path / "portable.zip"
    relinked.save_project(str(archive), archive=True)
    assert inspect_project(archive).intact
    from_zip = Session()
    from_zip.open_project(str(archive))
    assert list(from_zip.documents) == ["mesh", "mesh-2"]
    assert migrate_manifest({"schema_version": 0})["schema_version"] == 1


# -- 18.1.2 Model tree and independent view layers ---------------------------
def test_18_1_2_model_tree_and_overlapping_display_groups(tmp_path):
    mesh = _unit_box_tets(3, 2, 2)
    n_cells = len(mesh.cells[0])
    # Overlapping SubModelParts (regions)
    mesh.cell_sets = {
        "Body/Left": [np.arange(0, n_cells // 2 + 2, dtype=np.int64)],
        "Body/Right": [np.arange(n_cells // 2 - 2, n_cells, dtype=np.int64)],
    }
    s = Session()
    s.add(mesh, "cantilever")

    # Model tree includes nested Body -> Left/Right and supports search
    tree = s.model_tree()
    assert len(tree) == 1 and tree[0].label == "cantilever"
    filtered = s.model_tree(search="Left")
    assert filtered and any(c.kind == "regions" for c in filtered[0].children)

    # Overlapping display groups + solo one branch
    s.add_display_group("g_left", regions=["Body/Left"], color=(1.0, 0.2, 0.2))
    s.add_display_group("g_right", regions=["Body/Right"], color=(0.2, 0.8, 0.2))
    s.solo_group("g_left")
    assert (
        s.display_groups["g_left"].visible and not s.display_groups["g_right"].visible
    )

    # Preview and export visible subset without modifying original document
    prev = s.preview_visible_subset()
    assert prev["visible_cells"] == n_cells // 2 + 2
    assert prev["total_cells"] == n_cells
    sub_out = tmp_path / "visible_only.vtu"
    s.export_visible_subset(str(sub_out))
    assert len(mio.read(sub_out).cells[0]) == n_cells // 2 + 2

    # Save & reopen project: original cell_sets are untouched
    proj = tmp_path / "mdpa_proj"
    s.save_project(str(proj))
    s2 = Session()
    s2.open_project(str(proj))
    assert set(s2.document().mesh.cell_sets) == {"Body/Left", "Body/Right"}
    assert len(s2.document().mesh.cell_sets["Body/Right"][0]) == len(
        mesh.cell_sets["Body/Right"][0]
    )

    # Explicit promotion to a model region IS undoable
    s2.promote_group_to_region("g_left", region_name="PromotedLeft")
    assert "PromotedLeft" in s2.document().mesh.cell_sets
    s2.undo()
    assert "PromotedLeft" not in s2.document().mesh.cell_sets


# -- 18.1.3 Mesh picking and reusable selection sets -------------------------
def test_18_1_3_selections_queries_booleans_and_renumbering():
    mesh = _unit_box_tets(3, 2, 2, size=(2.0, 1.0, 1.0))
    n_cells = len(mesh.cells[0])
    sparse_ids = np.arange(100, 100 + n_cells * 10, 10, dtype=np.int64)
    mesh.cell_data["original_id"] = [sparse_ids]
    mesh.cell_data["material_id"] = [np.where(np.arange(n_cells) < n_cells // 2, 1, 2)]
    mesh.point_data["T"] = mesh.points[:, 0] * 10.0

    s = Session()
    s.add(mesh, "m")
    s.define_selection(
        "left_half",
        target="element",
        mode="query",
        query={"kind": "bbox", "bbox": (0, 0, 0, 1.0, 1.0, 1.0)},
    )
    s.define_selection(
        "mat1",
        target="element",
        mode="query",
        query={"kind": "material", "material": 1},
    )
    s.define_selection(
        "ring1",
        target="element",
        mode="query",
        query={"kind": "adjacent_ring", "seed": 0, "rings": 1},
    )
    s.define_selection(
        "hot_nodes",
        target="node",
        mode="query",
        query={"kind": "field_range", "field": "T", "lo": 15.0, "hi": 25.0},
    )
    assert len(s.evaluate_selection("left_half")) > 0
    assert len(s.evaluate_selection("mat1")) == n_cells // 2
    assert 0 in s.evaluate_selection("ring1")
    assert len(s.evaluate_selection("hot_nodes")) > 0

    # Boolean ops: union, intersection, subtract, invert
    s.combine_selections("both", "left_half", "mat1", op="intersection")
    s.combine_selections("only_left", "left_half", "mat1", op="subtract")
    s.combine_selections("not_mat1", "mat1", op="invert")
    assert len(s.evaluate_selection("not_mat1")) == n_cells - n_cells // 2

    # Renumbering / remesh remap preview: unique preserved, missing unresolved, duplicate ambiguous
    fixed = SelectionSet(
        name="tracked",
        target="element",
        mode="fixed",
        source_ids={int(sparse_ids[0]), int(sparse_ids[1]), 99999},
    )
    renumbered = mio.Mesh(
        mesh.points.copy(),
        [(mesh.cells[0].type, mesh.cells[0].data[::-1].copy())],
        cell_data={
            "original_id": [
                # sparse_ids[0] appears once (moved), sparse_ids[1] duplicated (ambiguous), 99999 absent
                np.concatenate(
                    [
                        np.array([sparse_ids[1], sparse_ids[1]], dtype=np.int64),
                        sparse_ids[3:][::-1],
                        np.array([sparse_ids[0]], dtype=np.int64),
                    ]
                )[:n_cells]
            ]
        },
    )
    remap = preview_selection_remap(mesh, renumbered, fixed)
    assert not remap.valid
    assert 99999 in remap.unresolved_source_ids
    assert int(sparse_ids[1]) in remap.ambiguous_source_ids
    assert len(remap.mapped_indices) == 1


def test_18_1_3_visible_vs_through_picking():
    require_offscreen_gl()
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.render import Scene
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

    # Two overlapping quads along Z: front at z=1, back at z=0
    pts_front = np.array([[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]], dtype=float)
    pts_back = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    q = [("quad", np.array([[0, 1, 2, 3]]))]
    s = Session()
    s.add(mio.Mesh(pts_front, q), "front")
    s.add(mio.Mesh(pts_back, q), "back")
    scene = Scene(s)
    win = vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.AddRenderer(scene.renderer)
    win.SetSize(300, 300)
    cam = scene.renderer.GetActiveCamera()
    cam.SetPosition(0.5, 0.5, 5.0)
    cam.SetFocalPoint(0.5, 0.5, 0.5)
    cam.SetViewUp(0.0, 1.0, 0.0)
    try:
        win.Render()
    except Exception as exc:  # pragma: no cover
        pytest.skip(f"no offscreen OpenGL: {exc}")

    scene.renderer.SetWorldPoint(0.5, 0.5, 1.0, 1.0)
    scene.renderer.WorldToDisplay()
    dx, dy = scene.renderer.GetDisplayPoint()[:2]
    vis_hits = scene.pick_elements(dx, dy, through=False)
    thru_hits = scene.pick_elements(dx, dy, through=True)
    assert [h[0] for h in vis_hits] == ["front"]
    assert {h[0] for h in thru_hits} == {"front", "back"}
    win.Finalize()


# -- 18.1.4 Preview, history, redo, checkpoints and branching ----------------
def test_18_1_4_preview_transactions_redo_checkpoints_and_branching():
    mesh = _unit_box_tets(3, 3, 3)
    s = Session()
    s.add(mesh, "m")
    s.set_problem(ProblemDefinition(name="p"))
    assert not s.problem.stale

    # 1. Disposable preview + cancel leaves document untouched
    orig_pts = s.document().mesh.points.copy()
    prev = s.preview_operation("smooth", method="laplacian", iterations=2)
    assert prev.diff.geometry_changed
    s.cancel_preview()
    np.testing.assert_array_equal(s.document().mesh.points, orig_pts)

    # 2. Transaction grouping clean + smooth into one undo/redo step
    s.begin_transaction("clean_and_smooth")
    s.apply("clean", weld=True)
    s.apply("smooth", method="laplacian", iterations=2)
    s.commit_transaction()
    after_tx_pts = s.document().mesh.points.copy()
    after_tx_conn = s.document().mesh.cells[0].data.copy()
    assert s.problem.stale

    s.undo()
    np.testing.assert_array_equal(s.document().mesh.points, orig_pts)
    s.redo()
    np.testing.assert_array_equal(s.document().mesh.points, after_tx_pts)
    np.testing.assert_array_equal(s.document().mesh.cells[0].data, after_tx_conn)

    # 3. Named checkpoint + branching preserves saved branch
    cp_a = s.checkpoint("branch_a")
    s.branch_from(s.history_entries()[0]["rev_id"])
    s.apply("extract_surface")
    cp_b = s.checkpoint("branch_b")
    diff = s.diff_revisions("branch_a", "branch_b")
    assert diff.topology_changed
    assert cp_a.rev_id != cp_b.rev_id
    assert len(s.history_entries()) >= 3


# -- 18.1.5 Navigation, themes, presentation and accessibility ---------------
@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_18_1_5_navigation_themes_and_model_tree_dock(qtbot):
    from meshioplusplus_gui.ui.main_window import MainWindow

    win = MainWindow()
    qtbot.addWidget(win)
    # Disabled action tooltip explains why it is disabled
    assert not win.commands["undo"].isEnabled()
    assert "undo" in win.commands["undo"].toolTip().lower()

    win.session.add(_unit_box_tets(), "beam")
    win.commands["back"].trigger()
    win.store_named_camera("rear_check")
    win.commands["bottom"].trigger()
    win.recall_named_camera("rear_check")
    cam = win.scene.renderer.GetActiveCamera()
    assert cam.GetDirectionOfProjection() == pytest.approx((0, -1, 0))

    # Theme cycling: dark -> light -> high_contrast
    assert win.theme == "dark"
    win.cycle_theme()
    assert win.theme == "light"
    win.cycle_theme()
    assert win.theme == "high_contrast"

    # Presentation mode hides docks and restores them
    win.set_presentation_mode(True)
    assert win.ribbon.scroll.isHidden()
    win.set_presentation_mode(False)
    assert not win.ribbon.scroll.isHidden()

    # ModelTreeDock populates and filters
    assert win.model_tree_dock.tree.topLevelItemCount() == 1
    win.model_tree_dock.search.setText("Blocks")
    assert win.model_tree_dock.tree.topLevelItemCount() == 1
    win.close()


# -- 18.2.4 Measurements, sections and drawings ------------------------------
def test_18_2_4_measurements_hollow_cylinder_and_stale_flag(tmp_path):
    # Analytical hollow cylinder: r_in=0.5, r_out=1.0, H=2.0
    r_in, r_out, H, n_theta = 0.5, 1.0, 2.0, 64
    angles = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
    pts = []
    for z in (0.0, H):
        for r in (r_in, r_out):
            for a in angles:
                pts.append([r * math.cos(a), r * math.sin(a), z])
    pts = np.array(pts, dtype=float)
    # Ring offsets: 0=bot_in, 1=bot_out, 2=top_in, 3=top_out
    tris = []
    for i in range(n_theta):
        j = (i + 1) % n_theta
        bi0, bi1 = i, j
        bo0, bo1 = n_theta + i, n_theta + j
        ti0, ti1 = 2 * n_theta + i, 2 * n_theta + j
        to0, to1 = 3 * n_theta + i, 3 * n_theta + j
        # Outer wall (outward)
        tris += [[bo0, bo1, to1], [bo0, to1, to0]]
        # Inner wall (inward towards axis)
        tris += [[bi0, ti1, bi1], [bi0, ti0, ti1]]
        # Top cap (+z)
        tris += [[ti0, to0, to1], [ti0, to1, ti1]]
        # Bottom cap (-z)
        tris += [[bi0, bo1, bo0], [bi0, bi1, bo1]]
    hollow = mio.Mesh(pts, [("triangle", np.array(tris, dtype=np.int64))])

    # Radii via 3 points on inner & outer circles
    d_rin = measure_radius(
        pts[0], pts[n_theta // 3], pts[2 * n_theta // 3], label="Inner R"
    )
    d_rout = measure_radius(
        pts[n_theta],
        pts[n_theta + n_theta // 3],
        pts[n_theta + 2 * n_theta // 3],
        label="Outer R",
    )
    assert d_rin.value == pytest.approx(r_in, rel=1e-6)
    assert d_rout.value == pytest.approx(r_out, rel=1e-6)
    assert measure_distance([0, 0, 0], [0, 0, H]).value == pytest.approx(H)
    assert measure_projected_distance(
        [1, 2, 0], [1, 2, H], [0, 0, 1]
    ).value == pytest.approx(H)
    assert measure_angle([1, 0, 0], [0, 0, 0], [0, 1, 0]).value == pytest.approx(90.0)
    assert measure_path_length(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ).value == pytest.approx(2.0)
    assert measure_clearance(
        [[0, 0, 0]], [[0, 0.5, 0], [2, 0, 0]]
    ).value == pytest.approx(0.5)

    # Mass & volume vs analytic pi*(r_out^2 - r_in^2)*H
    mp = mass_properties(hollow, density=7850.0)
    expected_vol = math.pi * (r_out**2 - r_in**2) * H
    assert mp["volume"] == pytest.approx(expected_vol, rel=0.01)
    assert mp["mass"] == pytest.approx(expected_vol * 7850.0, rel=0.01)

    # Section at z = H/2
    sec = section_properties(hollow, origin=(0, 0, H / 2), normal=(0, 0, 1))
    assert sec["perimeter"] == pytest.approx(2.0 * math.pi * (r_in + r_out), rel=0.01)

    # Open shell MUST refuse solid mass/volume
    open_shell = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float),
        [("triangle", np.array([[0, 1, 2]]))],
    )
    with pytest.raises(ValueError, match="open shell"):
        mass_properties(open_shell)

    # Deleting a referenced face flags its anchored dimension as stale
    s = Session()
    s.add(hollow, "cyl")
    anchored = measure_distance([0, 0, 0], [0, 0, H], face_ids=(5,), document="cyl")
    s.add_dimension(anchored)
    s.set_mesh(open_shell, "cyl")
    assert anchored.status == "stale"

    # Drawing + CSV export
    svg_path = export_drawing(
        open_shell, tmp_path / "sheet.svg", dimensions=[d_rin, d_rout]
    )
    assert svg_path.is_file() and "Inner R" in svg_path.read_text(encoding="utf-8")
    csv_path = export_dimensions_table([d_rin, d_rout], tmp_path / "dims.csv")
    assert csv_path.is_file() and "Outer R" in csv_path.read_text(encoding="utf-8")


# -- 18.3.4 Local mesh editing and quality review ----------------------------
def test_18_3_4_quality_review_and_protected_local_repair(tmp_path):
    # Mixed mesh: 1 inverted tet (original_id=9001) + 1 valid triangle shell (original_id=9002)
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [2, 0, 0], [2, 1, 0]],
        dtype=float,
    )
    # Inverted tet: swap vertices 1 and 2 so signed volume < 0
    cells = [
        ("tetra", np.array([[0, 2, 1, 3]], dtype=np.int64)),
        ("triangle", np.array([[1, 4, 5]], dtype=np.int64)),
    ]
    mixed = mio.Mesh(
        pts,
        cells,
        cell_data={"original_id": [np.array([9001]), np.array([9002])]},
        cell_sets={
            "ShellPart": [np.array([], dtype=np.int64), np.array([0], dtype=np.int64)]
        },
    )

    rev = review_quality(mixed, profile="structural")
    assert not rev.passed
    inv_failures = [f for f in rev.failures if f.metric == "signed_tet_volume"]
    assert len(inv_failures) == 1 and inv_failures[0].original_id == 9001
    assert rev.metrics["signed_tet_volume"].inapplicable_count == 1

    # Save/load custom acceptance profile
    prof_path = AcceptanceProfile("custom_strict", min_scaled_jacobian=0.2).save(
        tmp_path / "profile.json"
    )
    assert AcceptanceProfile.load(prof_path).min_scaled_jacobian == 0.2

    # Repair removes the failure without moving locked nodes or losing any region
    locked = {0, 1, 2, 3}
    preview = preview_local_edit(mixed, "fix_inverted", locked_nodes=locked)
    assert preview["before_failures"] >= 1
    assert preview["after_failures"] == 0
    assert preview["locked_nodes_moved"] == 0
    assert preview["lost_regions"] == []

    # Attempting to move a locked node is refused
    with pytest.raises(ValueError, match="locked"):
        move_node_protected(mixed, 0, [9, 9, 9], locked_nodes=locked)


# -- 18.4 Problem types, materials, BCs and Kratos export --------------------
def test_18_4_problem_materials_bcs_and_kratos_export(tmp_path):
    # 1. Two-stage thermal expansion + validation of mismatched time units
    th = ProblemDefinition(
        name="ThermExp", problem_type="thermal_expansion", time_unit="s"
    )
    assert len(th.stages) == 2 and th.stages[1].handoff_fields == ["TEMPERATURE"]
    th.stages[1].time_unit = "ms"
    issues = th.validate(_unit_box_tets())
    assert any(i.code == "stage_time_unit_mismatch" for i in issues)

    # 2. Material library isolation & beam section frame rotation
    lib = MaterialLibrary()
    prob = ProblemDefinition(name="BeamStudy", problem_type="linear_elasticity")
    prob.add_material_from_library(lib, "Steel_S355")
    # Mutating library leaves case material intact
    lib.materials["Steel_S355"].properties["YOUNG_MODULUS"] = 1.0
    assert prob.materials["Steel_S355"].properties["YOUNG_MODULUS"] == 210e9

    beam_sec = SectionAssignment(
        property_id=1,
        region="Body",
        material="Steel_S355",
        section_type="beam",
        beam_profile={"width": 0.1, "height": 0.2},
    )
    assert beam_sec.strong_axis() == pytest.approx((0.0, 0.0, 1.0))
    beam_sec.frame.rotate(90.0, axis="x")
    assert beam_sec.strong_axis() == pytest.approx((0.0, -1.0, 0.0), abs=1e-12)

    # 3. Pressure resultant on unit square: normal reversal flips sign, refinement preserves magnitude
    sq = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float),
        [("triangle", np.array([[0, 1, 2], [0, 2, 3]]))],
        cell_sets={"LoadFace": [np.array([0, 1])]},
    )
    sq_rev = mio.Mesh(
        sq.points.copy(),
        [("triangle", np.array([[0, 2, 1], [0, 3, 2]]))],
        cell_sets={"LoadFace": [np.array([0, 1])]},
    )
    p_bc = BoundaryCondition("p_top", "pressure", "LoadFace", 100.0)
    r_pos = integrate_load_resultant(sq, p_bc)
    r_neg = integrate_load_resultant(sq_rev, p_bc)
    assert r_pos["resultant"] == pytest.approx([0.0, 0.0, 100.0])
    assert r_neg["resultant"] == pytest.approx([0.0, 0.0, -100.0])

    # Time functions
    tf = TimeFunction("load_ramp", kind="ramp", value=10.0, t_start=0.0, t_end=2.0)
    assert tf.evaluate(1.0) == pytest.approx(5.0)

    # 4. Conflicting prescribed displacements flagged & partial export refused
    box = _unit_box_tets(2, 2, 2)
    n_c = len(box.cells[0])
    box.cell_sets = {"Body": [np.arange(n_c)], "Clamp": [np.array([0])]}
    prob.assign_section(SectionAssignment(1, "Body", "Steel_S355"))
    prob.add_condition(BoundaryCondition("fix1", "displacement", "Clamp", [0, 0, 0]))
    prob.add_condition(BoundaryCondition("fix2", "displacement", "Clamp", [1, 0, 0]))
    with pytest.raises(ValueError, match="conflicting_prescribed_bc"):
        export_kratos_case(box, prob, tmp_path / "bad_case")

    # Remove conflict -> clean deterministic export + preserve user file
    prob.conditions.pop()
    case_dir = tmp_path / "kratos_case"
    case_dir.mkdir()
    user_note = case_dir / "README_USER.txt"
    user_note.write_text("keep me\n", encoding="utf-8")

    rep1 = export_kratos_case(box, prob, case_dir)
    rep2 = export_kratos_case(box, prob, case_dir)
    assert rep2.diff_against_previous == {}
    assert user_note.read_text(encoding="utf-8") == "keep me\n"
    assert (case_dir / "ProjectParameters.json").is_file()
    assert (case_dir / "StructuralMaterials.json").is_file()
    assert rep1.manifest["adapter"] == "kratos_structural"


# -- 18.5 Local run manager and convergence monitor --------------------------
def test_18_5_local_run_manager_and_convergence(tmp_path):
    mgr = LocalRunManager(tmp_path / "runs")
    # 1. Process exits 0 without expected output -> marked incomplete
    script_missing = tmp_path / "emit_no_file.py"
    script_missing.write_text(
        "print('progress: 50%')\nprint('iter=1 residual=1e-2')\nprint('iter=2 residual=1e-7')\nprint('Converged')\n",
        encoding="utf-8",
    )
    mgr.register_profile(
        SolverProfile("mock_missing", sys.executable, [str(script_missing)])
    )
    r1 = mgr.submit("mock_missing", tmp_path, expected_outputs=["final_result.vtu"])
    mgr.wait(r1.run_id, timeout=10.0)
    assert r1.exit_code == 0
    assert r1.status == "incomplete"
    assert not mgr.can_open_results(r1.run_id)
    assert r1.solver_convergence == "converged"

    # 2. Long-running job cancelled cleanly without harming r1
    script_sleep = tmp_path / "sleep_job.py"
    script_sleep.write_text("import time; time.sleep(30)\n", encoding="utf-8")
    mgr.register_profile(
        SolverProfile("mock_sleep", sys.executable, [str(script_sleep)])
    )
    r2 = mgr.submit("mock_sleep", tmp_path)
    time.sleep(0.15)
    mgr.cancel(r2.run_id)
    mgr.wait(r2.run_id, timeout=10.0)
    assert r2.status == "cancelled"
    assert Path(r1.stdout_path).is_file()

    # Reload across restart
    mgr_reloaded = LocalRunManager(tmp_path / "runs")
    assert mgr_reloaded.runs[r1.run_id].status == "incomplete"
    assert mgr_reloaded.runs[r2.run_id].status == "cancelled"

    # 3. Convergence parser: repeated iteration numbers + restart + cutback
    log = (
        "step=0.5\n"
        "iter=1 residual=1.0e-1\n"
        "iter=2 residual=5.0e-3\n"
        "WARNING: cutback reducing time step\n"
        "Restarting from step 0.25\n"
        "iter=1 residual=8.0e-2\n"
        "iter=2 residual=1.0e-7\n"
        "Convergence achieved\n"
    )
    conv = parse_convergence_log(log)
    assert len(conv.segments) == 2
    assert conv.segments[0][0].line_number == 2
    assert conv.segments[1][0].line_number == 6
    assert len(conv.cutbacks) == 1
    assert conv.solver_convergence == "converged"

    # 4. Frame watcher ignores half-written VTU
    out_dir = tmp_path / "frames"
    out_dir.mkdir()
    mio.write(out_dir / "step_0.vtu", _unit_box_tets())
    (out_dir / "step_1.vtu").write_text(
        "<VTKFile type='UnstructuredGrid'><Unstruc", encoding="utf-8"
    )
    complete, incomplete = scan_completed_frames(out_dir, "*.vtu")
    assert [p.name for p in complete] == ["step_0.vtu"]
    assert [p.name for p in incomplete] == ["step_1.vtu"]


# -- 18.6.3 & 18.6.6 Calculator, reductions, comparison & HTML report --------
def test_18_6_calculator_reductions_comparison_and_report(tmp_path):
    mesh = mio.Mesh(
        np.array(
            [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0, 0, 1],
                [1, 0, 1],
                [1, 1, 1],
                [0, 1, 1],
            ],
            dtype=float,
        ),
        [("triangle", np.array([[0, 1, 2], [0, 2, 3], [4, 6, 5], [4, 7, 6]]))],
        point_data={
            "S": np.tile(np.array([100.0, 0.0, 0.0, 0.0, 0.0, 0.0]), (8, 1)),
            "T": np.full(8, 300.0),
            "U": np.zeros(8),
            "V": np.tile(np.array([0.0, 0.0, 5.0]), (8, 1)),
        },
    )
    # Uniaxial stress -> von Mises = 100, principal max = 100
    vm = evaluate_formula(mesh, "von_mises(S)", output_name="vm", units={"S": "MPa"})
    np.testing.assert_allclose(vm.values, 100.0)
    assert vm.unit == "MPa"
    np.testing.assert_allclose(von_mises_stress(mesh.point_data["S"]), 100.0)
    np.testing.assert_allclose(principal_values(mesh.point_data["S"])[:, -1], 100.0)

    # Incompatible units raise ValueError naming offending term
    with pytest.raises(ValueError, match="incompatible units.*U"):
        evaluate_formula(mesh, "T + U", units={"T": "K", "U": "m"})

    # Division by zero flagged
    div = evaluate_formula(mesh, "T / U")
    assert div.division_by_zero_count == 8

    # Opposite faces in uniform flow cancel net flux to 0
    red = reduce_field(mesh, "point:V")
    assert red["surface_flux"] == pytest.approx(0.0, abs=1e-12)

    # Time envelope
    m_step2 = mio.Mesh(mesh.points, mesh.cells, point_data={"T": np.full(8, 350.0)})
    np.testing.assert_allclose(time_envelope([mesh, m_step2], "T", mode="max"), 350.0)

    # Comparison with zero-reference handling + HTML report
    cand = mio.Mesh(
        mesh.points, mesh.cells, point_data={"T": np.full(8, 301.0), "U": np.zeros(8)}
    )
    comp = compare_results(mesh, cand, "point:T", pass_band=2.0)
    assert comp.passed and comp.max_abs_diff == pytest.approx(1.0)
    comp_zero = compare_results(mesh, cand, "point:U")
    assert comp_zero.zero_reference_count == 8

    rep = EngineeringReport(
        title="Verification Report",
        study_id="study_01",
        units={"length": "m", "stress": "MPa"},
        comparisons=[comp.summary()],
        replay_log=["session.open('a.vtu')"],
    )
    html_path = rep.save_html(tmp_path / "report.html")
    text = html_path.read_text(encoding="utf-8")
    assert "Verification Report" in text and "PASS" in text


# -- First usable study: two-material cantilever end-to-end ------------------
def test_first_usable_study_two_material_cantilever_end_to_end(tmp_path):
    """End-to-end GiD-style workflow: two-material cantilever -> validate ->
    export Kratos case -> run external solver -> refine clamp -> re-run ->
    preserve both result sets -> compare tip displacement & reaction balance ->
    generate portable HTML engineering report."""
    # Deterministic external linear Euler-Bernoulli cantilever solver script
    solver_py = tmp_path / "cantilever_solver.py"
    solver_py.write_text(
        """
import json, sys
from pathlib import Path
import numpy as np
import meshioplusplus as mio

in_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2])
params = json.loads((in_dir / "ProjectParameters.json").read_text())
mats = json.loads((in_dir / "StructuralMaterials.json").read_text())
mdpa = next(in_dir.glob("*.mdpa"))
mesh = mio.read(str(mdpa))

L = float(mesh.points[:, 0].max() - mesh.points[:, 0].min())
P = float(params["processes"]["loads_process_list"][0]["Parameters"]["value"][1])
E_eff = float(np.mean([p["Material"]["Variables"]["YOUNG_MODULUS"] for p in mats["properties"]]))
I = (0.1 * 0.1**3) / 12.0  # 0.1m x 0.1m square cross-section

# Analytical tip deflection delta(x) = P * x^2 * (3L - x) / (6 E I)
x = mesh.points[:, 0]
uy = P * (x**2) * (3.0 * L - x) / (6.0 * E_eff * I)
disp = np.column_stack([np.zeros_like(uy), uy, np.zeros_like(uy)])

# Nodal reactions on clamp (x == 0) balance applied load P
clamp_nodes = np.flatnonzero(np.isclose(x, 0.0, atol=1e-9))
react = np.zeros_like(disp)
react[clamp_nodes, 1] = -P / len(clamp_nodes)

res = mio.Mesh(mesh.points, mesh.cells, point_data={"DISPLACEMENT": disp, "REACTION": react})
mio.write(out_dir / "results.vtu", res)
print("iter=1 residual=1.2e-1")
print("iter=2 residual=3.4e-9")
print("Convergence achieved")
""",
        encoding="utf-8",
    )

    def _build_cantilever(nx: int):
        m = mio.box(dims=(nx, 2, 2), size=(1.0, 0.1, 0.1), cell_type="tetra")
        pts = m.points
        conn = m.cells[0].data
        cx = pts[conn].mean(axis=1)[:, 0]
        m.cell_sets = {
            "SteelRoot": [np.flatnonzero(cx <= 0.5)],
            "AlumTip": [np.flatnonzero(cx > 0.5)],
            "Clamp": [np.flatnonzero(np.any(np.isclose(pts[conn, 0], 0.0), axis=1))],
            "LoadEnd": [np.flatnonzero(np.any(np.isclose(pts[conn, 0], 1.0), axis=1))],
        }
        return m

    lib = MaterialLibrary()
    prob = ProblemDefinition(name="Cantilever", problem_type="linear_elasticity")
    prob.add_material_from_library(lib, "Steel_S355")
    prob.add_material_from_library(lib, "Aluminum_6061")
    prob.assign_section(SectionAssignment(1, "SteelRoot", "Steel_S355"))
    prob.assign_section(SectionAssignment(2, "AlumTip", "Aluminum_6061"))
    prob.add_condition(
        BoundaryCondition("clamp_fix", "displacement", "Clamp", [0.0, 0.0, 0.0])
    )
    prob.add_condition(
        BoundaryCondition(
            "tip_load",
            "force",
            "LoadEnd",
            [0.0, -1000.0, 0.0],
            distribution="total_force",
        )
    )

    session = Session()
    session.add(_build_cantilever(nx=4), "coarse")
    session.set_problem(prob)
    assert not [i for i in session.preflight() if i.severity == "error"]

    mgr = LocalRunManager(tmp_path / "solver_runs")
    mgr.register_profile(
        SolverProfile(
            "cantilever_py",
            sys.executable,
            [str(solver_py), "{input_dir}", "{output_dir}"],
        )
    )

    # Run 1: coarse mesh
    c1 = session.export_kratos(str(tmp_path / "case_coarse"), document="coarse")
    r1 = mgr.submit(
        "cantilever_py",
        c1.output_dir,
        expected_outputs=["results.vtu"],
        run_id="coarse_run",
    )
    mgr.wait(r1.run_id, timeout=15.0)
    assert mgr.can_open_results(r1.run_id)
    session.open(str(Path(r1.output_dir) / "results.vtu"), name="res_coarse")

    # Run 2: refined mesh (preserve both result sets)
    session.add(_build_cantilever(nx=8), "fine")
    c2 = session.export_kratos(str(tmp_path / "case_fine"), document="fine")
    r2 = mgr.submit(
        "cantilever_py",
        c2.output_dir,
        expected_outputs=["results.vtu"],
        run_id="fine_run",
    )
    mgr.wait(r2.run_id, timeout=15.0)
    assert mgr.can_open_results(r2.run_id)
    session.open(str(Path(r2.output_dir) / "results.vtu"), name="res_fine")

    # Verify reaction balance == +1000 N (balances -1000 N applied load) on both runs
    red_c = session.reduce_field("point:REACTION", document="res_coarse")
    red_f = session.reduce_field("point:REACTION", document="res_fine")
    assert red_c["sum"][1] == pytest.approx(1000.0, rel=1e-9)
    assert red_f["sum"][1] == pytest.approx(1000.0, rel=1e-9)

    # Compare tip displacement across coarse & fine meshes (via interpolation transfer)
    comp = session.compare_documents(
        "res_coarse", "res_fine", "point:DISPLACEMENT", pass_band=1e-4
    )
    assert comp.alignment == "interpolate"
    assert comp.passed

    # Save portable study & build reproducible HTML report
    proj = tmp_path / "cantilever_study"
    session.save_project(str(proj), title="Two-Material Cantilever Study")
    report = EngineeringReport(
        title="Two-Material Cantilever Study",
        study_id=session.project_id or "",
        units={"length": "m", "force": "N"},
        source_hashes=c2.manifest["files"],
        comparisons=[comp.summary()],
        tables={
            "Reaction Balance": [
                {"run": "coarse", "Ry_N": f"{red_c['sum'][1]:.2f}"},
                {"run": "fine", "Ry_N": f"{red_f['sum'][1]:.2f}"},
            ]
        },
    )
    html_file = report.save_html(proj / "report.html")
    assert (
        html_file.is_file()
        and "Two-Material Cantilever Study" in html_file.read_text(encoding="utf-8")
    )


# -- 18.2.3 Diagnostics, repair and protected openings -----------------------
def test_18_2_3_diagnostics_and_port_protected_repair():
    from meshioplusplus_gui.diagnostics import diagnose_mesh, preview_stitch_repair

    # Open duct along z with two named open ports (z=0 and z=2) + one accidental crack
    # Duplicate one seam vertex by 1e-3 to create an accidental crack
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],  # port_in (z=0)
            [0, 0, 2],
            [1, 0, 2],
            [1, 1, 2],
            [0, 1, 2],  # port_out (z=2)
            [0.001, 0, 0],
            [0.001, 0, 2],  # cracked duplicate of nodes 0 and 4
        ],
        dtype=float,
    )
    tris = np.array(
        [
            [8, 1, 5],
            [8, 5, 9],  # side 0 uses cracked nodes 8, 9
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ],
        dtype=np.int64,
    )
    duct = mio.Mesh(
        pts,
        [("triangle", tris)],
        point_sets={
            "port_in": np.array([0, 1, 2, 3]),
            "port_out": np.array([4, 5, 6, 7]),
        },
    )
    diag = diagnose_mesh(duct)
    assert diag.by_kind("free_edges") is not None

    # Small tolerance closes the crack while preserving both named ports
    ok = preview_stitch_repair(
        duct, tolerance=0.01, protected_ports=("port_in", "port_out")
    )
    assert not ok["requires_review"]
    assert ok["after_loops"] == 2

    # Overly large tolerance would seal the ports -> requires review!
    bad = preview_stitch_repair(
        duct, tolerance=1.0, protected_ports=("port_in", "port_out")
    )
    assert bad["requires_review"] and bad["warnings"]


# -- 18.4.4 Interfaces, periodic pairing and MPC cycles ----------------------
def test_18_4_4_interface_pairing_and_mpc_cycles():
    from meshioplusplus_gui.interfaces import (
        InterfacePair,
        MpcConstraint,
        preview_interface_pairing,
        validate_constraints,
    )

    # Two translated square faces (z=0 and z=1) with permuted node order
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 1, 1],
            [0, 0, 1],
            [1, 1, 1],
            [1, 0, 1],
        ],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 2, 3], [5, 4, 6, 7]]))],
        cell_sets={"Master": [np.array([0])], "Secondary": [np.array([1])]},
    )
    pair = InterfacePair(
        "per_z",
        "periodic",
        "Master",
        "Secondary",
        tolerance=1e-6,
        translation=(0, 0, 1),
    )
    prev = preview_interface_pairing(mesh, pair)
    assert (
        prev.one_to_one_valid and len(prev.matched_pairs) == 4 and prev.opposing_normals
    )

    # Missing corner on secondary breaks 1-to-1 pairing and highlights unmatched master node
    mesh_missing = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 2, 3]])), ("triangle", np.array([[5, 4, 7]]))],
        cell_sets={
            "Master": [np.array([0]), np.array([], dtype=np.int64)],
            "Secondary": [np.array([], dtype=np.int64), np.array([0])],
        },
    )
    prev_bad = preview_interface_pairing(mesh_missing, pair)
    assert not prev_bad.one_to_one_valid and prev_bad.unmatched_master == [2]

    # Dependency cycle detection & resolution
    c1 = MpcConstraint("c1", 1, "UX", [2])
    c2 = MpcConstraint("c2", 2, "UX", [1])
    issues = validate_constraints([c1, c2], num_nodes=8)
    assert any(i["code"] == "dependency_cycle" for i in issues)
    assert validate_constraints([c1], num_nodes=8) == []


# -- 18.5.4 Parameter studies and Richardson / GCI convergence ---------------
def test_18_5_4_parameter_study_and_mesh_convergence():
    from meshioplusplus_gui.studies import (
        ParameterStudy,
        StudyParameter,
        mesh_convergence_estimate,
    )

    # 3 refinements with exact 2nd-order error: f(h) = 1.5 + 0.4 * h^2
    hs = [0.4, 0.2, 0.1]
    fs = [1.5 + 0.4 * h**2 for h in hs]
    est = mesh_convergence_estimate(hs, fs)
    assert est.valid and est.monotonic
    assert est.observed_order == pytest.approx(2.0, rel=1e-6)
    assert est.richardson_extrapolated == pytest.approx(1.5, rel=1e-6)

    # Oscillatory data -> estimate explicitly withheld
    osc = mesh_convergence_estimate([0.4, 0.2, 0.1], [1.6, 1.4, 1.55])
    assert not osc.valid and "oscillatory" in osc.reason.lower()

    # Parameter study with one transient failure -> retry only failed row
    attempts = {"count": 0}
    study = ParameterStudy("sweep", [StudyParameter("h", [0.4, 0.2, 0.1], unit="m")])

    def _eval(params):
        attempts["count"] += 1
        if params["h"] == 0.2 and attempts["count"] == 2:
            raise RuntimeError("transient glitch")
        return {"u": 1.5 + 0.4 * params["h"] ** 2}

    study.run(_eval)
    assert [r.status for r in study.rows] == ["complete", "failed", "complete"]
    study.run(_eval, only_failed=True)
    assert [r.status for r in study.rows] == ["complete", "complete", "complete"]
    assert attempts["count"] == 4  # only the 1 failed row was rerun
