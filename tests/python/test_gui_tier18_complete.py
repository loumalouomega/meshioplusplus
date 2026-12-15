"""Tests for the remaining 19 Tier 18 items (completing all of §18)."""

from __future__ import annotations

import math
import sys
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

from meshioplusplus_gui.adaptation import (  # noqa: E402
    build_size_field,
    partition_and_audit,
    transfer_and_audit,
)
from meshioplusplus_gui.automation import (  # noqa: E402
    DesktopExtension,
    ExtensionRegistry,
    OperationQueue,
    run_headless_study,
)
from meshioplusplus_gui.boundary_layers import (  # noqa: E402
    compute_layer_stack,
    detect_layer_collisions,
    estimate_yplus_first_height,
)
from meshioplusplus_gui.construction import (  # noqa: E402
    ConstructionDocument,
    OpenLoopError,
    circle_loop_segments,
    enclosing_fluid_domain,
    extrude_surface,
    mesh_perforated_plate,
    rect_loop_segments,
    snap_point,
)
from meshioplusplus_gui.design_handoff import (  # noqa: E402
    build_correspondence,
    compare_geometry_revisions,
    export_preparation_manifest,
)
from meshioplusplus_gui.flow_vis import (  # noqa: E402
    integrate_pathlines,
    integrate_streamlines,
    seed_grid,
    seed_line,
)
from meshioplusplus_gui.import_review import (  # noqa: E402
    AssemblyManager,
    inspect_import_file,
)
from meshioplusplus_gui.inspection import (  # noqa: E402
    EntityTable,
    probe_moving_mesh,
    sample_bent_path,
    sample_circular_section,
)
from meshioplusplus_gui.meshing import (  # noqa: E402
    MeshingRecipe,
    estimate_cell_count,
    provider_status,
    run_meshing_recipe,
)
from meshioplusplus_gui.problem import (  # noqa: E402
    BoundaryCondition,
    MaterialLibrary,
    ProblemDefinition,
    SectionAssignment,
)
from meshioplusplus_gui.project import MissingFileIssue  # noqa: E402
from meshioplusplus_gui.reliability import (  # noqa: E402
    BoundedFrameCache,
    build_decimated_proxy,
    system_diagnostics,
)
from meshioplusplus_gui.remote_runner import (  # noqa: E402
    RemoteJobManager,
    RemoteProfile,
    SimulatedSchedulerAdapter,
)
from meshioplusplus_gui.result_catalogue import (  # noqa: E402
    FrameEntry,
    ResultCatalogue,
    TimeNavigator,
    group_result_companions,
    nodal_stress_with_averaging,
)
from meshioplusplus_gui.session import Session  # noqa: E402
from meshioplusplus_gui.structured_mesh import (  # noqa: E402
    MappedBlockSpec,
    check_structured_compatibility,
    elevate_order_with_check,
    generate_mapped_mesh,
)
from meshioplusplus_gui.viewports import (  # noqa: E402
    ClipPlaneFilter,
    ScaleRange,
    ViewportLayout,
    apply_display_clip,
    displaced_display_mesh,
)

try:
    import pytestqt  # noqa: F401
    import qtconsole  # noqa: F401
except ImportError:  # pragma: no cover
    _HAS_QT = False
else:
    _HAS_QT = True


# -- 18.1.1, 18.1.3, 18.1.5, 18.4.1, 18.4.3 (UI & VTK closures) --------------
@pytest.mark.skipif(not _HAS_QT, reason="needs PySide6, qtconsole and pytest-qt")
def test_18_1_and_18_4_ui_closures(qtbot, tmp_path):
    from meshioplusplus_gui.ui.i18n import (
        load_workspace_prefs,
        save_workspace_prefs,
        set_locale,
        tr,
    )
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.problem_dock import ConditionEditDialog, StageEditDialog
    from meshioplusplus_gui.ui.start_page import (
        MissingFileResolverDialog,
        StartPageDialog,
    )

    # 18.1.1.2 StartPageDialog & MissingFileResolverDialog
    start = StartPageDialog()
    qtbot.addWidget(start)
    assert start.tutorial_list.count() >= 3

    issue = MissingFileIssue("a1", "res.vtu", "result", "/missing/res.vtu", "missing")
    resolver = MissingFileResolverDialog([issue])
    qtbot.addWidget(resolver)
    repl = tmp_path / "found.vtu"
    repl.write_text("ok", encoding="utf-8")
    resolver.set_relink("a1", str(repl))
    assert resolver.relinks == {"a1": str(repl)}

    # 18.1.5 i18n & workspace preferences persistence
    set_locale("fr")
    assert tr("Undo") == "Annuler"
    set_locale("en")
    pref_file = save_workspace_prefs({"theme": "light"}, tmp_path / "prefs.json")
    assert load_workspace_prefs(pref_file)["theme"] == "light"

    # 18.4.1.2 ProblemTreeDock + Stage/Condition ParamForm dialogs + 18.4.3.2 BC glyphs
    win = MainWindow()
    qtbot.addWidget(win)
    box = mio.box(dims=(2, 2, 2), cell_type="tetra")
    box.cell_sets = {
        "Body": [np.arange(len(box.cells[0]))],
        "Clamp": [np.array([0])],
        "Load": [np.array([len(box.cells[0]) - 1])],
    }
    win.session.add(box, "beam")
    prob = ProblemDefinition(name="Therm", problem_type="thermal_expansion")
    prob.add_material_from_library(MaterialLibrary(), "Steel_S355")
    prob.assign_section(SectionAssignment(1, "Body", "Steel_S355"))
    bc = BoundaryCondition("load_f", "force", "Load", [0.0, -10.0, 0.0])
    prob.add_condition(bc)
    win.session.set_problem(prob)
    win.problem_dock.refresh()
    assert win.problem_dock.tree.topLevelItemCount() >= 4

    st_dlg = StageEditDialog(prob.stages[0])
    st_dlg.form.set_value("end_time", 5.0)
    st_dlg._apply()
    assert prob.stages[0].end_time == 5.0

    bc_dlg = ConditionEditDialog(bc)
    bc_dlg.form.set_value("region", "Clamp")
    bc_dlg._apply()
    assert bc.region == "Clamp"

    # 18.4.3.2 BC glyphs overlay without mutating mesh geometry
    pts_before = box.points.copy()
    n_actors = win.scene.sync_bc_glyphs(prob, "beam")
    assert n_actors == 1
    win.scene.set_bc_glyphs_visible(False)
    np.testing.assert_array_equal(box.points, pts_before)

    # 18.1.5 grid & hover & fit_selection
    win.scene.set_grid(True, spacing=0.5, extent=2.0)
    assert win.scene._grid_actor is not None
    win.scene.set_hover_cell("beam", 0)
    assert win.scene._hover_actor.GetVisibility()
    assert win.scene.fit_selection("beam")
    win.close()


def test_18_1_3_marquee_and_lasso_picking():
    require_offscreen_gl()
    pytest.importorskip("vtkmodules")
    from meshioplusplus_gui.render import Scene
    from vtkmodules.vtkRenderingCore import vtkRenderWindow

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

    vis = scene.pick_box(0, 0, 300, 300, through=False)
    thru = scene.pick_box(0, 0, 300, 300, through=True)
    assert [d for d, _ in vis] == ["front"]
    assert {d for d, _ in thru} == {"front", "back"}
    win.Finalize()


# -- 18.2.1 Import review, units and assembly structure ----------------------
def test_18_2_1_mm_bracket_imported_twice_into_metre_study(tmp_path):
    # 100mm x 50mm x 20mm bracket -> in metres: 0.1 x 0.05 x 0.02, surface area = 0.016 m^2
    bracket_mm = mio.box(dims=(2, 2, 2), size=(100.0, 50.0, 20.0), cell_type="tetra")
    src = tmp_path / "bracket.vtu"
    mio.write(src, bracket_mm)

    meta = inspect_import_file(src)
    assert meta.file_format == "vtu" and meta.num_points == len(bracket_mm.points)

    s = Session()
    asm = AssemblyManager(study_unit="m")
    i1, d1 = asm.import_instance(
        s, src, part_name="bracket", source_unit="mm", translation=(0, 0, 0)
    )
    i2, d2 = asm.import_instance(
        s, src, part_name="bracket", source_unit="mm", translation=(0.5, 0, 0)
    )
    assert i1.instance_id != i2.instance_id
    np.testing.assert_allclose(d1.mesh.points.max(0), [0.1, 0.05, 0.02])
    np.testing.assert_allclose(d2.mesh.points.min(0), [0.5, 0.0, 0.0])
    assert i1.surface_area == pytest.approx(0.016, rel=1e-6)

    bom = asm.parts_list()
    assert len(bom) == 1 and bom[0]["quantity"] == 2
    assert bom[0]["total_surface_area"] == pytest.approx(0.032, rel=1e-6)
    assert len(asm.exploded_offsets(factor=0.5)) == 2


# -- 18.2.2 Construction geometry for analysis -------------------------------
def test_18_2_2_perforated_plate_and_open_loop_rejection():
    cdoc = ConstructionDocument("plate_prep")
    cdoc.add_point("origin", (0, 0, 0))
    cdoc.add_plane("xy", (0, 0, 0), (0, 0, 1))
    assert snap_point((0.12, 0.01, 0.0), grid_spacing=0.1) == pytest.approx(
        (0.1, 0.0, 0.0)
    )

    outer = rect_loop_segments(2.0, 2.0, origin=(-1.0, -1.0, 0.0))
    hole = circle_loop_segments((0.0, 0.0, 0.0), radius=0.4, n_segments=64)
    plate = mesh_perforated_plate(outer, hole)
    pts = plate.points
    tris = plate.cells[0].data
    area = float(
        (
            0.5
            * np.linalg.norm(
                np.cross(
                    pts[tris[:, 1]] - pts[tris[:, 0]], pts[tris[:, 2]] - pts[tris[:, 0]]
                ),
                axis=1,
            )
        ).sum()
    )
    analytic_area = 4.0 - math.pi * 0.4**2
    assert area == pytest.approx(analytic_area, rel=0.01)

    # Extrusion + enclosing fluid domain
    solid = extrude_surface(plate, (0, 0, 0.2), n_layers=2)
    assert solid.cells[0].type == "wedge"
    fluid = enclosing_fluid_domain(solid, margin=0.5)
    assert fluid.points[:, 0].min() < -1.4

    # Open loop MUST be rejected with highlighted open endpoints
    open_segs = outer[:-1]
    with pytest.raises(OpenLoopError) as exc_info:
        mesh_perforated_plate(open_segs, hole)
    assert len(exc_info.value.open_endpoints) == 2


# -- 18.2.5 Design changes and simulation handoff ----------------------------
def test_18_2_5_revision_comparison_correspondence_and_manifest(tmp_path):
    pts = np.array(
        [[0, 0, 0], [2, 0, 0], [2, 1, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]], dtype=float
    )
    old_flange = mio.Mesh(
        pts[:4],
        [("quad", np.array([[0, 1, 2, 3]]))],
        cell_sets={"LoadedFace": [np.array([0])]},
    )
    # New revision splits LoadedFace into LoadedFace_A and LoadedFace_B
    new_flange = mio.Mesh(
        pts,
        [("quad", np.array([[0, 4, 5, 3], [4, 1, 2, 5]]))],
        cell_sets={"LoadedFace_A": [np.array([0])], "LoadedFace_B": [np.array([1])]},
    )
    diff = compare_geometry_revisions(old_flange, new_flange)
    assert (
        "LoadedFace" in diff["removed_parts"] and "LoadedFace_A" in diff["added_parts"]
    )

    corr = build_correspondence(old_flange, new_flange, ["LoadedFace"])
    assert corr.export_blocked and len(corr.ambiguous) == 1
    assert set(corr.entries["LoadedFace"].targets) == {"LoadedFace_A", "LoadedFace_B"}

    # Stale export is blocked while ambiguous
    with pytest.raises(ValueError, match="blocked"):
        export_preparation_manifest(tmp_path / "handoff.json", correspondence=corr)

    # Resolving unblocks manifest export
    corr.resolve("LoadedFace", ["LoadedFace_A", "LoadedFace_B"])
    manifest = export_preparation_manifest(
        tmp_path / "handoff.json",
        parts=["LoadedFace_A", "LoadedFace_B"],
        correspondence=corr,
    )
    assert manifest["correspondence"]["LoadedFace"]["status"] == "resolved"


# -- 18.3.1 Meshing recipes and provider selection ---------------------------
def test_18_3_1_meshing_recipes_and_missing_provider_fallback():
    status = provider_status()
    assert status["native"].available
    box_surf = mio.extract_surface(mio.box(dims=(3, 3, 3), cell_type="tetra"))

    r_coarse = MeshingRecipe(
        "coarse", target_size=0.4, element_family="tetra", provider="native"
    )
    r_missing = MeshingRecipe(
        "netgen_try",
        target_size=0.4,
        element_family="tetra",
        provider="nonexistent_backend",
    )
    assert estimate_cell_count(box_surf, r_coarse) > 0

    with pytest.raises(RuntimeError, match="unavailable"):
        run_meshing_recipe(box_surf, r_missing, allow_fallback=False)

    res = run_meshing_recipe(box_surf, r_missing, allow_fallback=True)
    assert (
        res["provider_used"] == "native" and res["warnings"] and res["actual_cells"] > 0
    )


# -- 18.3.2 Structured, swept and high-order meshes --------------------------
def test_18_3_2_structured_blocks_compatibility_and_shared_nodes():
    b1 = MappedBlockSpec("left", (0, 0, 0), (1, 1, 1), (2, 3, 2))
    b2_bad = MappedBlockSpec("right", (1, 0, 0), (1, 1, 1), (2, 4, 2))  # ny=4 != 3
    conflicts = check_structured_compatibility([b1, b2_bad])
    assert len(conflicts) == 1 and conflicts[0].axis == "y"
    with pytest.raises(ValueError, match="left.*right"):
        generate_mapped_mesh([b1, b2_bad])

    b2_ok = MappedBlockSpec("right", (1, 0, 0), (1, 1, 1), (2, 3, 2))
    hex_mesh = generate_mapped_mesh([b1, b2_ok])
    assert hex_mesh.cells[0].type == "hexahedron"
    assert len(hex_mesh.cells[0]) == 2 * (2 * 3 * 2)
    # Shared interface nodes welded: (2+2+1)*(3+1)*(2+1) = 60 unique nodes
    assert len(hex_mesh.points) == 60

    elev = elevate_order_with_check(mio.box(dims=(2, 2, 2), cell_type="tetra"))
    assert elev["num_points"] >= 8


# -- 18.3.3 Boundary layers and fluid regions --------------------------------
def test_18_3_3_boundary_layer_stack_and_throat_collision():
    stack = compute_layer_stack(first_height=0.01, growth_ratio=1.2, num_layers=5)
    expected = 0.01 * (1.2**5 - 1.0) / (1.2 - 1.0)
    assert stack.total_thickness == pytest.approx(expected, rel=1e-12)

    yp = estimate_yplus_first_height(
        target_yplus=1.0,
        velocity=10.0,
        density=1.2,
        dynamic_viscosity=1.8e-5,
        characteristic_length=1.0,
    )
    assert yp["first_height"] > 0.0 and "Schlichting" in yp["assumptions"]

    # Narrowing channel: wide section gap = 0.5, parallel throat gap = 0.05 (< 2 * 0.0744)
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 0, 1],
            [0, 0, 1],
            [0, 0.5, 0],
            [1, 0.5, 0],
            [1, 0.5, 1],
            [0, 0.5, 1],
            [1.5, 0, 0],
            [2.5, 0, 0],
            [2.5, 0, 1],
            [1.5, 0, 1],
            [1.5, 0.05, 0],
            [2.5, 0.05, 0],
            [2.5, 0.05, 1],
            [1.5, 0.05, 1],
        ],
        dtype=float,
    )
    tris = np.array(
        [
            [0, 1, 2],
            [0, 2, 3],
            [4, 6, 5],
            [4, 7, 6],
            [8, 9, 10],
            [8, 10, 11],
            [12, 14, 13],
            [12, 15, 14],
        ],
        dtype=np.int64,
    )
    channel = mio.Mesh(
        pts,
        [("triangle", tris)],
        cell_sets={
            "Wall": [np.arange(len(tris))],
            "Inlet": [np.array([], dtype=np.int64)],
        },
    )
    diag = detect_layer_collisions(channel, "Wall", stack)
    assert diag["has_collisions"] and len(diag["colliding_cells"]) > 0
    assert (
        "Inlet" in diag["preserved_boundaries"]
        and "Wall" in diag["preserved_boundaries"]
    )


# -- 18.3.5 Adaptation, transfer and decomposition ---------------------------
def test_18_3_5_size_field_transfer_and_partition_roundtrip():
    coarse = mio.box(dims=(3, 3, 3), cell_type="tetra")
    fine = mio.box(dims=(4, 4, 4), cell_type="tetra")
    coarse.point_data["f"] = coarse.points[:, 0] + 2.0 * coarse.points[:, 1]
    coarse.cell_data["rho"] = [np.full(len(coarse.cells[0]), 2.5)]

    sizes = build_size_field(coarse, "f", h_min=0.05, h_max=0.5, frozen_nodes=[0])
    assert sizes[0] == pytest.approx(0.5) and sizes.min() >= 0.05

    res = transfer_and_audit(
        coarse, fine, point_arrays=["f"], conserved_cell_arrays=["rho"]
    )
    assert res["audit"]["point_coverage"]["f"] == pytest.approx(1.0)
    expected_f = fine.points[:, 0] + 2.0 * fine.points[:, 1]
    np.testing.assert_allclose(res["mesh"].point_data["f"], expected_f, atol=1e-6)
    assert res["audit"]["integral_drift"]["rho"]["relative_drift"] < 1e-6

    part = partition_and_audit(coarse, n_parts=2)
    assert sum(part["weights"]) == len(coarse.cells[0])
    assert part["round_trip_cells_match"]


# -- 18.5.3 Remote and scheduled jobs ----------------------------------------
def test_18_5_3_remote_job_disconnect_reconnect_and_resume(tmp_path):
    inp = tmp_path / "case_in"
    inp.mkdir()
    (inp / "model.mdpa").write_text(
        "Begin ModelPartData\nEnd ModelPartData\n", encoding="utf-8"
    )

    adapter = SimulatedSchedulerAdapter(tmp_path / "remote_fs")
    profile = RemoteProfile(
        "hpc", "cluster.example", "/scratch/job1", scheduler="slurm", mpi_ranks=4
    )
    assert "#SBATCH --ntasks=4" in profile.preview_submission("job1", "kratos")

    mgr1 = RemoteJobManager(tmp_path / "state", adapter)
    rec = mgr1.submit(profile, inp, local_id="cantilever_hpc")
    sid = rec.scheduler_id
    assert sid is not None and adapter.submit_count == 1

    # Disconnect -> unreachable returns "unknown"
    adapter.reachable = False
    assert mgr1.reconcile("cantilever_hpc").status == "unknown"

    # Reopen study after reconnect -> recovers same job WITHOUT resubmission
    adapter.reachable = True
    payload = b"VTK_RESULT_PAYLOAD_" * 100
    adapter.complete_job(sid, {"out.vtu": payload})

    mgr2 = RemoteJobManager(tmp_path / "state", adapter)
    rec2 = mgr2.submit(profile, inp, local_id="cantilever_hpc")
    assert (
        rec2.scheduler_id == sid
        and adapter.submit_count == 1
        and rec2.status == "complete"
    )

    # Pre-seed a partial download and resume with SHA-256 verification
    dl_dir = tmp_path / "downloads"
    dl_dir.mkdir()
    (dl_dir / "out.vtu").write_bytes(payload[:50])
    final = mgr2.download_artifact("cantilever_hpc", "out.vtu", dl_dir)
    assert final.read_bytes() == payload


# -- 18.5.5 Automation and extensibility -------------------------------------
def test_18_5_5_operation_queue_extensions_and_headless(tmp_path):
    a_path, b_path = tmp_path / "a.vtu", tmp_path / "b.vtu"
    mio.write(a_path, mio.box(dims=(2, 2, 2), cell_type="tetra"))
    mio.write(b_path, mio.box(dims=(2, 2, 2), cell_type="tetra"))

    q = OperationQueue()
    q.add("s1", "open", str(a_path))
    q.add("s2", "open", str(b_path))  # multi-document -> pipeline incompatible
    assert q.python_diff()
    with pytest.raises(ValueError, match="s2.*multi-document"):
        q.export_pipeline(output_path=str(tmp_path / "out.vtu"))

    # Headless execution produces identical state
    s = Session()
    q.execute(s)
    assert list(s.documents) == ["a", "b"]

    # Extensions: safe mode disables active plugins; absent plugin settings preserved
    reg = ExtensionRegistry(safe_mode=True)
    reg.register(DesktopExtension("my_ext", "1.0"))
    assert reg.active_extensions() == []
    pres = reg.load_project_plugin_settings({"absent_plugin": {"k": 42}})
    assert pres["absent_plugins"] == ["absent_plugin"]
    assert reg.stored_settings["absent_plugin"]["k"] == 42

    # Headless project validator keeps scripts inert
    proj = tmp_path / "p"
    s.save_project(str(proj))
    diag = run_headless_study(proj)
    assert diag["intact"] and diag["embedded_scripts_inert"]


# -- 18.6.1 Result catalogues and time navigation ----------------------------
def test_18_6_1_restart_navigation_and_material_interface_averaging(tmp_path):
    (tmp_path / "run.post.msh").write_text("", encoding="utf-8")
    (tmp_path / "run.post.res").write_text("", encoding="utf-8")
    groups = group_result_companions(tmp_path)
    assert len(groups["run"]) == 2

    # Irregular series with a restart and coincident time t=1.0
    frames = [
        FrameEntry("f0", segment=0, step=0, time=0.0),
        FrameEntry("f1", segment=0, step=1, time=1.0),
        FrameEntry("f2", segment=1, step=0, time=1.0),  # restart at coincident time
        FrameEntry("f3", segment=1, step=1, time=2.0),
    ]
    nav = TimeNavigator(frames)
    assert nav.select(segment=0, step=1).frame_id == "f1"
    assert nav.select(segment=1, step=0).frame_id == "f2"
    nav.playback_mode = "ping_pong"
    nav.last()
    assert nav.advance().frame_id == "f2"

    # Two cells sharing node 1 & 2 with different stresses on either side of interface
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0]], dtype=float
    )
    mesh = mio.Mesh(
        pts,
        [("quad", np.array([[0, 1, 2, 3], [1, 4, 5, 2]]))],
        cell_data={
            "sigma": [np.array([100.0, 200.0])],
            "material_id": [np.array([1, 2])],
        },
    )
    cat = ResultCatalogue(frames=frames)
    cat.index_mesh(mesh, units={"sigma": "MPa"})
    assert cat.fields["cell:sigma"]["max"] == 200.0

    no_avg = nodal_stress_with_averaging(mesh, "sigma", averaging="none")
    assert sorted(v for _, v in no_avg["per_node_values"][1]) == [100.0, 200.0]
    mat_avg = nodal_stress_with_averaging(mesh, "sigma", averaging="material")
    assert mat_avg["per_node_material"][(1, 1)] == 100.0
    assert mat_avg["per_node_material"][(1, 2)] == 200.0


# -- 18.6.2 Linked viewports, sections and field rendering -------------------
def test_18_6_2_linked_viewports_and_non_mutating_clip():
    layout = ViewportLayout("2_pane")
    layout.link_camera = True
    layout.set_camera("pane_1", {"position": [1, 2, 3]})
    assert layout.panes["pane_2"].camera["position"] == [1, 2, 3]

    aligned = layout.align_time(1.0, {"pane_1": [0.0, 1.0], "pane_2": [0.0, 1.0005]})
    assert aligned["pane_2"]["within_tolerance"]
    assert ScaleRange(mode="symmetric").resolve(np.array([-2.0, 5.0])) == (-5.0, 5.0)

    cube = mio.box(dims=(3, 3, 3), cell_type="tetra")
    cube.point_data["U"] = np.ones_like(cube.points) * 0.1
    warped = displaced_display_mesh(cube, "U", scale=10.0)
    assert warped.points[:, 0].max() == pytest.approx(2.0)
    assert cube.points[:, 0].max() == pytest.approx(1.0)  # original untouched

    before_sum = float(cube.point_data["U"].sum())
    clipped = apply_display_clip(cube, ClipPlaneFilter((0.5, 0.5, 0.5), (1, 0, 0)))
    assert len(clipped.cells[0]) < len(cube.cells[0])
    assert float(cube.point_data["U"].sum()) == before_sum


# -- 18.6.4 Inspection tables, probes and scientific plots -------------------
def test_18_6_4_entity_table_bent_path_and_moving_mesh_probes(tmp_path):
    cube = mio.box(dims=(4, 4, 4), cell_type="tetra")
    cube.point_data["T"] = cube.points[:, 0] + cube.points[:, 1]
    cube.point_data["original_id"] = np.arange(
        100, 100 + len(cube.points), dtype=np.int64
    )

    table = EntityTable.from_mesh(cube, target="node")
    table.selected_ids = {100, 105}
    csv_path = table.export_csv(
        tmp_path / "picked.csv", sort_by="T", only_selected=True
    )
    lines = csv_path.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3  # header + 2 picked rows

    # Bent path on linear field T = x + y
    bent = sample_bent_path(
        cube, [(0.1, 0.1, 0.5), (0.9, 0.1, 0.5), (0.9, 0.9, 0.5)], "T", n_per_seg=10
    )
    expected = bent["points"][:, 0] + bent["points"][:, 1]
    np.testing.assert_allclose(bent["values"], expected, atol=1e-6)
    circ = sample_circular_section(cube, (0.5, 0.5, 0.5), 0.2, "T", n=12)
    assert circ["missing_count"] == 0

    # Moving mesh: translate points by +0.2 in x while keeping nodal T fixed on material
    cube_t1 = mio.Mesh(
        cube.points + np.array([0.2, 0.0, 0.0]),
        cube.cells,
        point_data=dict(cube.point_data),
    )
    pm = probe_moving_mesh(
        [cube, cube_t1],
        [0.0, 1.0],
        "T",
        spatial_point=(0.5, 0.5, 0.5),
        tracked_node_id=100,
    )
    # Material probe stays constant; spatial probe shifts by -0.2 as mesh moves +0.2
    assert pm["material"][0] == pytest.approx(pm["material"][1])
    assert pm["spatial"][1] == pytest.approx(pm["spatial"][0] - 0.2, abs=1e-5)


# -- 18.6.5 Flow visualisation and transient diagnostics ---------------------
def test_18_6_5_streamlines_and_pathlines():
    cube = mio.box(dims=(3, 3, 3), size=(2.0, 2.0, 2.0), cell_type="tetra")
    cube.points = cube.points - 1.0  # [-1, 1]^3
    # Constant velocity -> straight line
    cube.point_data["V"] = np.tile(np.array([1.0, 0.0, 0.0]), (len(cube.points), 1))
    tr_const = integrate_streamlines(
        cube,
        "V",
        seed_line((-0.5, 0, 0), (-0.5, 0.2, 0), 2),
        step_size=0.1,
        max_steps=5,
    )
    assert np.allclose(tr_const[0].points[:, 1], 0.0, atol=1e-6)
    assert len(seed_grid((0, 0, 0), (1, 0, 0), (0, 1, 0), 2, 2)) == 4

    # Solid-body rotation v = (-y, x, 0) -> circular trajectory r = const
    rot_tr = integrate_streamlines(
        cube,
        "V",
        [(0.5, 0.0, 0.0)],
        step_size=0.05,
        max_steps=40,
        sampler=lambda p: np.array([-p[1], p[0], 0.0]),
    )
    radii = np.linalg.norm(rot_tr[0].points[:, :2], axis=1)
    np.testing.assert_allclose(radii, 0.5, atol=1e-4)

    # Pathlines with a time gap -> stops with visible time_gap reason
    pl = integrate_pathlines(
        [cube, cube, cube],
        [0.0, 0.1, 5.0],
        "V",
        [(-0.5, 0.0, 0.0)],
        dt=0.05,
        max_time_gap=1.0,
    )
    assert "time_gap" in pl[0].stop_reason


# -- 18.6.7 Large models and desktop reliability -----------------------------
def test_18_6_7_bounded_frame_cache_proxy_and_diagnostics():
    big = mio.box(dims=(5, 5, 5), cell_type="tetra")
    n_c = len(big.cells[0])
    big.cell_data["original_id"] = [np.arange(1000, 1000 + n_c, dtype=np.int64)]
    proxy = build_decimated_proxy(big, max_cells=50)
    assert len(proxy.proxy_mesh.cells[0]) <= 60
    full_idx, orig_id = proxy.resolve_pick(0)
    assert orig_id == 1000 + full_idx

    # Scrub 100 frames under a 3-frame LRU budget + late revision rejection + release on close
    cache = BoundedFrameCache(max_frames=3)
    for step in range(100):
        cache.get_or_load(step, lambda s: {"step": s})
        assert len(cache) <= 3
    assert cache.active_step == 99

    r_old = cache.request_step(10)
    r_new = cache.request_step(20)
    assert not cache.deliver(10, r_old, {"step": 10})
    assert cache.deliver(20, r_new, {"step": 20})
    assert cache.active_step == 20 and cache.rejected_late_count == 1
    cache.clear()
    assert len(cache) == 0

    diag = system_diagnostics()
    assert "python" in diag and "providers" in diag
