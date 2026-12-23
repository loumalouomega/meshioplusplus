"""The repair operations on the shared fixtures: what each mends, what every one of them
keeps, and that both command lines and both pipeline engines give the same answer. The
C++ suites (``test_split_non_manifold.cpp`` and its neighbours) test the core directly."""

import json
import os
import pathlib
import subprocess

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli import main as cli_main

from . import repair_meshes as rm

pytest.importorskip("meshioplusplus._core")

#: One call of each operation that takes any mesh.
CALLS = {
    "split_non_manifold": {},
    "fill_holes": {"max_hole_size": 0.0},
    "fix_cell_orientation": {},
    "stitch": {},
    "remove_degenerate_faces": {},
    "resolve_self_intersections": {},
    "repair_ladder": {"max_hole_size": 0.0},
}


def _surface(mesh):
    return mio.diagnose(mesh)["surface"]


def _area(mesh):
    p = mesh.points[mesh.cells[0].data]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return 0.5 * np.linalg.norm(n, axis=1).sum()


def _same(a, b):
    """Every byte of two meshes, regions included."""
    assert a.points.tobytes() == b.points.tobytes()
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        assert np.array_equal(x.data, y.data)
    assert list(a.point_data) == list(b.point_data)
    for name in a.point_data:
        assert np.array_equal(a.point_data[name], b.point_data[name], equal_nan=True)
    assert list(a.cell_data) == list(b.cell_data)
    for name in a.cell_data:
        for x, y in zip(a.cell_data[name], b.cell_data[name]):
            assert x.dtype == y.dtype
            nan = np.issubdtype(x.dtype, np.floating)
            assert np.array_equal(x, y, equal_nan=nan)
    assert [r.name for r in a.regions] == [r.name for r in b.regions]
    for x, y in zip(a.regions, b.regions):
        assert np.array_equal(x.entries, y.entries)


def _consistent(mesh):
    """Data has a row for everything and regions name what exists."""
    cells = [len(c.data) for c in mesh.cells]
    for values in mesh.point_data.values():
        assert len(values) == len(mesh.points)
    for blocks in mesh.cell_data.values():
        assert [len(b) for b in blocks] == cells
    for region in mesh.regions:
        ids = np.asarray(region.entries).reshape(len(region.entries), -1)[:, 0]
        end = len(mesh.points) if region.kind == "point" else sum(cells)
        assert ((ids >= 0) & (ids < end)).all()


# --------------------------------------------------------------------------- #
# what holds for all of them                                                   #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("fixture", rm.ALL)
@pytest.mark.parametrize("name", CALLS)
def test_repeatable_consistent_and_the_input_is_left_alone(name, fixture):
    mesh = rm.ALL[fixture]()
    op = getattr(mio, name)
    out, report = op(mesh, return_report=True, **CALLS[name])
    _same(mesh, rm.ALL[fixture]())
    _consistent(out)
    if name != "repair_ladder":
        assert set(report) >= {"defects_remain", "examples", "skipped", "warnings"}
    # A second run finds nothing left to do that the first could.
    again = op(out, **CALLS[name])
    _same(again, op(out, **CALLS[name]))
    if name != "fill_holes":  # `repair:created` marks the last patches only
        _same(again, out)


@pytest.mark.parametrize("name", [*CALLS, "wrap"])
def test_refusals(name):
    op = getattr(mio, name)
    curved = mio.Mesh(np.eye(6, 3), [("triangle6", np.arange(6)[None])])
    if name != "fix_cell_orientation":
        with pytest.raises(ValueError, match="linearize"):
            op(curved)
    bad = {
        "fill_holes": {"density": 0.0},
        "fix_cell_orientation": {"types": ["triangle"]},
        "stitch": {"tolerance": -1.0},
        "remove_degenerate_faces": {"cap_angle": 10.0},
        "resolve_self_intersections": {"ring": -1},
        "repair_ladder": {"steps": ["polish"]},
        "wrap": {"cell_size": 0.0},
    }.get(name)
    if bad:
        with pytest.raises(ValueError):
            op(rm.cube(), **bad)


@pytest.mark.parametrize("name", [n for n in CALLS if n != "fix_cell_orientation"])
def test_a_mixed_mesh_keeps_its_other_blocks(name):
    mesh = rm.mixed()
    out, report = getattr(mio, name)(mesh, return_report=True)
    _same(out, mesh)
    skipped = (
        report["steps"][1]["report"]["skipped"]
        if name == "repair_ladder"
        else report["skipped"]
    )
    assert skipped and "tetra" in json.dumps(skipped)


# --------------------------------------------------------------------------- #
# each one's own                                                               #
# --------------------------------------------------------------------------- #


def test_split_non_manifold():
    out, report = mio.split_non_manifold(rm.touching_cubes(), return_report=True)
    assert len(out.points) == 16 and report["num_points_added"] == 1
    s = _surface(out)
    assert s["num_non_manifold_vertices"] == 0
    assert s["num_components"] == 2 and s["euler_characteristic"] == 4
    for make in (rm.fin, rm.tetrahedra_on_an_edge):
        mesh = make()
        out = mio.split_non_manifold(mesh)
        s = _surface(out)
        assert s["num_non_manifold_edges"] == s["num_non_manifold_vertices"] == 0
        assert len(out.cells[0].data) == len(mesh.cells[0].data)
        # Every new point is a copy of an old one, behind the old ones.
        old = {tuple(p) for p in mesh.points}
        assert {tuple(p) for p in out.points} == old
        assert np.array_equal(out.points[: len(mesh.points)], mesh.points)
    kept = mio.split_non_manifold(rm.fin(), edges=False, vertices=False)
    assert _surface(kept)["num_non_manifold_edges"] == 1


@pytest.mark.parametrize("style", ["fan", "flat", "curved"])
def test_fill_holes_closes_the_open_box(style):
    box = rm.open_box()
    box.cell_data = {
        "part": [np.arange(10)],
        "stress": [np.arange(10.0)],
    }
    out, report = mio.fill_holes(
        box,
        max_hole_size=0.0,
        fill_style=style,
        region_for_new_cells="patch",
        record_parent_ids=True,
        return_report=True,
    )
    s = _surface(out)
    assert s["is_watertight"] and s["is_oriented"]
    assert s["euler_characteristic"] == 2
    assert s["signed_volume"] == pytest.approx(1.0, abs=1e-12)
    assert report["num_holes"] == report["num_holes_filled"] == 1
    assert not report["defects_remain"]
    created = np.concatenate(out.cell_data["repair:created"])
    assert created.dtype == np.int8
    assert created[:10].sum() == 0 and created[10:].all()
    assert len(created) - 10 == report["num_faces_added"]
    # Integers come from a neighbour, floats are not made up.
    assert np.concatenate(out.cell_data["stress"])[10:].tolist() == pytest.approx(
        [np.nan] * (len(created) - 10), nan_ok=True
    )
    assert set(np.concatenate(out.cell_data["part"])[10:]) <= set(range(10))
    assert np.array_equal(
        np.sort(out.regions[0].entries), np.arange(10, len(created), dtype=np.int64)
    )
    parents = np.concatenate(out.cell_data["repair:parent_cell"])
    assert np.array_equal(parents[:10], np.arange(10))
    # The fan's centroid and a refined patch add points, the plain triangulation none.
    flat = mio.fill_holes(box, max_hole_size=0.0, refine=False, fill_value=7.0)
    assert len(flat.points) == 8
    assert np.concatenate(flat.cell_data["stress"])[10:].tolist() == [7.0, 7.0]


def test_a_curved_patch_follows_a_sphere_better_than_a_fan():
    sphere, cut = mio.icosa_sphere(1.0, 3), rm.cut_sphere()
    distance = {}
    for style in ("curved", "fan"):
        out = mio.fill_holes(cut, max_hole_size=0.0, fill_style=style)
        s = _surface(out)
        assert s["is_watertight"] and s["euler_characteristic"] == 2
        distance[style] = mio.hausdorff_distance(out, sphere)["distance"]
    # 0.054 against this faceted sphere, 0.049 against the round one the C++ test takes.
    assert distance["curved"] < 0.055
    assert distance["curved"] < distance["fan"]


def test_fill_holes_limits():
    grid = rm.open_grid()
    out, report = mio.fill_holes(grid, return_report=True)
    _same(out, grid)
    assert report["num_holes_skipped"] == 1 and report["defects_remain"]
    few = mio.fill_holes(rm.open_box(), max_hole_size=0.0, max_hole_edges=3)
    assert _surface(few)["num_boundary_edges"] == 4
    # A region of lines keeps its hole open, and that is no defect.
    box = rm.open_box()
    rim = np.array(mio.diagnose(box)["examples"]["boundary_edges"])
    box = mio.Mesh(
        box.points,
        [*box.cells, ("line", rim)],
        regions=[mio.Region("inlet", "cell", np.arange(10, 14), dim=1)],
    )
    kept, report = mio.fill_holes(
        box, max_hole_size=0.0, keep_boundaries=["inlet"], return_report=True
    )
    assert _surface(kept)["num_boundary_edges"] == 4
    assert not report["defects_remain"]


@pytest.mark.parametrize("cell_type", rm.SOLID_TYPES)
def test_fix_cell_orientation(cell_type):
    mesh = rm.solid(cell_type)
    mesh.cell_data = {"tag": [np.array([5])]}
    out, report = mio.fix_cell_orientation(mesh, return_report=True)
    assert report["num_mirrored_before"] == report["num_flipped"] == 1
    assert report["num_mirrored_after"] == 0 and not report["defects_remain"]
    assert mio.diagnose(out)["verdict"] == "clean"
    assert out.points.tobytes() == mesh.points.tobytes()
    assert out.cell_data["tag"][0].tolist() == [5]
    good = rm.solid(cell_type, mirrored=False)
    _same(mio.fix_cell_orientation(good), good)
    _, report = mio.fix_cell_orientation(
        mesh, types=["hexahedron20"], return_report=True
    )
    assert report["num_cells_checked"] == 0
    assert "not among the types" in report["skipped"][0]["reason"]


def test_a_tangled_cell_is_left_for_untangle():
    mesh = rm.tangled_hexahedron()
    out, report = mio.fix_cell_orientation(mesh, return_report=True)
    _same(out, mesh)
    assert report["num_tangled"] == 1 and report["defects_remain"]
    assert "untangle" in " ".join(report["warnings"])


def test_stitch():
    for soup in (rm.cube_soup(), rm.jittered_soup()):
        out, report = mio.stitch(soup, return_report=True)
        s = _surface(out)
        assert (s["num_points"], s["num_cells"], s["is_watertight"]) == (8, 12, True)
        assert report["num_edges_stitched"] == 18
    junction = rm.t_junction()
    out, report = mio.stitch(junction, return_report=True)
    assert report["num_t_junctions_split"] == 1
    assert _surface(out)["num_t_junctions"] == 0
    assert _area(out) == pytest.approx(_area(junction), abs=1e-12)
    kept = mio.stitch(junction, t_junctions=False)
    assert len(kept.cells[0].data) == 3
    apart = mio.stitch(rm.cube_soup(), only_within_component=True)
    assert len(apart.points) == 36


def test_remove_degenerate_faces():
    mesh = rm.needle_and_cap()
    out, report = mio.remove_degenerate_faces(mesh, return_report=True)
    assert report["num_needles_before"] == report["num_caps_before"] == 1
    assert report["num_needles_after"] == report["num_caps_after"] == 0
    s = _surface(out)
    assert s["num_needles"] == s["num_caps"] == 0
    assert s["is_manifold"]
    assert _area(out) == pytest.approx(_area(mesh), rel=0.01)


def test_resolve_self_intersections():
    # A sphere with one point pushed through its far side.
    sphere = mio.icosa_sphere(1.0, 3)
    points = sphere.points.copy()
    points[points[:, 2].argmax()] = [0.01, 0.02, -1.5]
    out, report = mio.resolve_self_intersections(
        rm.triangles(points, sphere.cells[0].data), return_report=True
    )
    assert report["num_pairs_before"] > 0 == report["num_pairs_after"]
    s = _surface(out)
    assert s["is_watertight"] and s["num_self_intersecting_pairs"] == 0
    # Bodies that overlap are no spike to cut out, and the report says what to use.
    cubes = rm.overlapping_cubes()
    out, report = mio.resolve_self_intersections(cubes, return_report=True)
    _same(out, cubes)
    assert report["defects_remain"] and "wrap" in report["warnings"][0]


def test_wrap():
    out, report = mio.wrap(rm.overlapping_cubes(), cell_size=0.04, return_report=True)
    s = _surface(out)
    assert s["is_watertight"] and s["is_manifold"] and s["is_oriented"]
    assert report["num_components"] == s["num_components"] == 1
    assert 1.8 < s["signed_volume"] < 2.0  # the union is 2 - 1/8
    assert s["num_self_intersecting_pairs"] == 0
    # A sheet encloses nothing; with an offset it is a slab.
    empty, report = mio.wrap(rm.open_grid(), cell_size=0.05, return_report=True)
    assert len(empty.points) == 0 and report["defects_remain"]
    slab = mio.wrap(rm.open_grid(), cell_size=0.03, offset=0.05)
    assert _surface(slab)["is_watertight"]


@pytest.mark.parametrize("cell_size", [0.03, 0.05, 0.055])
def test_wrap_puts_points_on_sharp_edges(cell_size):
    # At 0.03 the lattice misses the edges of the cube by a hair, at 0.05 it meets them.
    cube = rm.cube()
    out = mio.wrap(cube, cell_size=cell_size, sharp_edges=True)
    s = _surface(out)
    assert s["is_watertight"] and s["is_manifold"]
    assert s["num_self_intersecting_pairs"] == 0
    assert s["num_needles"] == 0 and s["num_caps"] <= 2
    assert s["signed_volume"] == pytest.approx(1.0, abs=1e-6)
    corners = np.linalg.norm(out.points[None] - cube.points[:, None], axis=2).min(1)
    assert corners.max() < 1e-3 * cell_size * np.sqrt(3)


def test_wrap_sharp_edges_against_none():
    # Turned, so that no edge of it lies on a lattice plane.
    turn = np.linalg.qr(np.array([[3.0, 1, 0], [1, 4, 1], [0, 1, 5]]))[0]
    turn *= np.sign(np.linalg.det(turn))
    cube = rm.triangles(rm.CUBE_POINTS @ turn.T, rm.CUBE_TRIANGLES)
    options = {"cell_size": 0.05, "return_report": True}
    out, report = mio.wrap(cube, sharp_edges=True, **options)
    assert report["num_feature_points"] >= 8
    cell = 0.05 * np.sqrt(3)
    blunt, report = mio.wrap(cube, **options)
    assert "num_feature_points" not in report
    assert mio.hausdorff_distance(out, cube)["distance"] < 0.05 * cell
    assert mio.hausdorff_distance(blunt, cube)["distance"] > 0.2 * cell
    # A sphere has no sharp edge.
    _, report = mio.wrap(mio.icosa_sphere(1.0, 4), sharp_edges=True, **options)
    assert report["num_feature_points"] == 0


def _slotted_box(width):
    """The unit cube with a slot of this width cut 0.6 deep into its top."""
    a, b = 0.5 - width / 2, 0.5 + width / 2
    outline = [[0, 0], [1, 0], [1, 1], [b, 1], [b, 0.4], [a, 0.4], [a, 1], [0, 1]]
    points = np.array([[x, y, z] for y in (0.0, 1.0) for x, z in outline])
    faces = [[0, 5, 6], [0, 6, 7], [0, 1, 5], [1, 4, 5], [1, 2, 3], [1, 3, 4]]
    cells = faces + [[f[0] + 8, f[2] + 8, f[1] + 8] for f in faces]
    for i in range(8):
        j = (i + 1) % 8
        cells += [[i, i + 8, j], [j, i + 8, j + 8]]
    mesh = rm.triangles(points, cells)
    volume = _surface(mesh)["signed_volume"]
    if volume < 0:
        mesh = rm.triangles(points, np.asarray(cells)[:, [0, 2, 1]])
    s = _surface(mesh)
    assert s["is_watertight"] and s["is_oriented"]
    assert s["signed_volume"] == pytest.approx(1 - 0.6 * width)
    return mesh


def test_wrap_closes_gaps_and_leaves_the_rest():
    options = {"cell_size": 0.04, "relative": False, "sharp_edges": True}
    slotted = _slotted_box(0.1)
    closed = mio.wrap(slotted, close_gaps=0.12, **options)
    assert _surface(closed)["signed_volume"] == pytest.approx(1.0, rel=0.01)
    assert _surface(closed)["is_watertight"]
    # A wider slot stays open, and the outside is where it was.
    wide = _slotted_box(0.3)
    kept = mio.wrap(wide, close_gaps=0.12, **options)
    assert _surface(kept)["signed_volume"] == pytest.approx(1 - 0.18, rel=0.01)
    assert mio.hausdorff_distance(kept, mio.wrap(wide, **options))["distance"] < 0.004


def test_wrap_transfers_data():
    cube = rm.cube()
    points = cube.points
    cube.point_data = {"height": points @ [1.0, 2.0, 3.0]}
    cube.cell_data = {"side": [np.repeat(np.arange(6), 2)]}
    cube.regions = [
        mio.Region("bottom", "cell", np.array([0, 1]), dim=2),
        mio.Region("rest", "cell", np.arange(2, 12), dim=2),
    ]
    out, report = mio.wrap(
        cube, cell_size=0.05, sharp_edges=True, transfer_data=True, return_report=True
    )
    assert report["num_faces_far"] == 0
    assert np.allclose(out.point_data["height"], out.points @ [1.0, 2.0, 3.0])
    regions = {r.name: set(r.entries.tolist()) for r in out.regions}
    assert set(regions) == {"bottom", "rest"}
    assert not regions["bottom"] & regions["rest"]
    assert len(regions["bottom"] | regions["rest"]) == len(out.cells[0].data)
    middles = out.points[out.cells[0].data].mean(axis=1)
    side = np.concatenate(out.cell_data["side"])
    assert np.array_equal(side == 0, middles[:, 2] < 1e-6)
    assert np.array_equal(np.flatnonzero(side == 0), sorted(regions["bottom"]))


@pytest.mark.parametrize("fixture", ["t05", "t13"])
def test_wrap_rebuilds_only_the_defects(fixture):
    mesh = rm.ALL[fixture]()
    count = len(mesh.cells[0].data)
    mesh.cell_data = {"id": [np.arange(count)], "w": [np.linspace(0, 1, count)]}
    out, report = mio.wrap(
        mesh,
        cell_size=0.02,
        local=True,
        rings=0,
        max_hole_size=0,
        return_report=True,
    )
    assert report["num_defects_before"] > 0 == report["num_defects_after"]
    assert not report["defects_remain"]
    assert mio.diagnose(out)["verdict"] == "clean"
    created = np.concatenate(out.cell_data["repair:created"]) == 1
    kept = np.concatenate(out.cell_data["id"])[~created]
    assert len(kept) == count - report["num_faces_removed"]
    assert created.sum() == report["num_faces_added"]
    old = mesh.points[mesh.cells[0].data[kept]]
    new = out.points[np.concatenate([c.data for c in out.cells])[~created]]
    assert old.tobytes() == new.tobytes()
    weights = np.concatenate(out.cell_data["w"])[~created]
    assert weights.tobytes() == mesh.cell_data["w"][0][kept].tobytes()


def test_wrap_local_leaves_a_good_mesh_and_a_named_border_alone():
    cube = rm.cube()
    _same(mio.wrap(cube, cell_size=0.05, local=True), cube)
    box = rm.open_box()
    rim = np.array(mio.diagnose(box)["examples"]["boundary_edges"])
    box = mio.Mesh(
        box.points,
        [*box.cells, ("line", rim)],
        regions=[mio.Region("inlet", "cell", np.arange(10, 14), dim=1)],
    )
    options = {"cell_size": 0.05, "local": True, "max_hole_size": 0}
    assert _surface(mio.wrap(box, **options))["is_watertight"]
    kept = mio.wrap(box, keep_boundaries="inlet", **options)
    assert _surface(kept)["num_boundary_edges"] == 4


@pytest.mark.parametrize(
    "options",
    [
        {"close_gaps": -1.0},
        {"feature_angle": 200.0},
        {"local": True, "offset": 0.1},
        {"local": True, "rings": -1},
    ],
)
def test_wrap_refuses(options):
    with pytest.raises(ValueError):
        mio.wrap(rm.cube(), cell_size=0.1, **options)


def test_repair_ladder_fallback():
    cubes = rm.overlapping_cubes()
    plain, before = mio.repair_ladder(cubes, max_rounds=1, return_report=True)
    assert not before["fully_repaired"]
    same = mio.repair_ladder(cubes, max_rounds=1, fallback="none")
    _same(same, plain)
    for fallback in ("local", "full"):
        out, report = mio.repair_ladder(
            cubes,
            max_rounds=1,
            fallback=fallback,
            fallback_cell_size=0.03,
            return_report=True,
        )
        assert report["fully_repaired"], fallback
        assert report["steps"][-1]["step"] in ("wrap", "remove_degenerate_faces")
        assert _surface(out)["num_components"] == 1
    with pytest.raises(ValueError, match="fallback"):
        mio.repair_ladder(cubes, fallback="magic")
    with pytest.raises(ValueError, match="keep_boundaries"):
        mio.repair_ladder(cubes, fallback="full", keep_boundaries=["inlet"])


def test_repair_ladder():
    for name in ("t02", "t03", "t06", "t07", "t08", "t09", "t10b"):
        out, report = mio.repair_ladder(rm.ALL[name](), return_report=True)
        assert report["fully_repaired"], name
        assert report["after"] == mio.diagnose(out)
        assert report["before"] == mio.diagnose(rm.ALL[name]())
        assert report["rounds"] == report["steps"][-1]["round"]
    out, report = mio.repair_ladder(rm.nested_spheres(), return_report=True)
    # The inner sphere is a cavity's wall: the volume is that of the shell.
    assert report["after"]["surface"]["signed_volume"] == pytest.approx(
        4 / 3 * np.pi * 7, rel=0.02
    )
    out, report = mio.repair_ladder(
        rm.cube_soup(), steps="clean", max_rounds=1, return_report=True
    )
    assert [s["step"] for s in report["steps"]] == ["clean"]
    assert len(out.points) == 8


# --------------------------------------------------------------------------- #
# the command lines                                                            #
# --------------------------------------------------------------------------- #


def _native():
    given = os.environ.get("MESHIOPLUSPLUS_NATIVE_CLI")
    if given:
        return given
    build = pathlib.Path(__file__).resolve().parents[2] / "build"
    found = [p for p in build.glob("*/meshioplusplus") if os.access(p, os.X_OK)]
    found = [p for p in found if p.is_file()]
    return str(max(found, key=os.path.getmtime)) if found else None


CASES = [
    (["split-non-manifold", "t10b"], 0),
    (["split-non-manifold", "t10a", "--no-edges", "--record-parent-ids"], 1),
    (["fill-holes", "t04"], 1),
    (["fill-holes", "t04", "--max-hole-size", "0", "--fill-style", "flat"], 0),
    (["fill-holes", "t04", "--max-hole-size", "3", "--absolute", "--no-refine"], 0),
    (["fill-holes", "t04", "--region-for-new-cells", "p", "--fill-value", "1"], 1),
    (["fill-holes", "t04", "--density", "0"], 2),
    (["fix-cell-orientation", "t16"], 0),
    (["fix-cell-orientation", "t17", "--types", "tetra,hexahedron"], 1),
    (["stitch", "t02"], 0),
    (["stitch", "t11", "--no-t-junctions"], 0),
    (["stitch", "t02", "--tolerance", "1e-9", "--only-within-component"], 0),
    (["remove-degenerate-faces", "t12"], 0),
    (
        ["remove-degenerate-faces", "t12", "--needle-ratio", "0", "--cap-angle", "180"],
        0,
    ),
    (["resolve-self-intersections", "t13"], 1),
    (["resolve-self-intersections", "t13", "--ring", "0"], 0),
    (["wrap", "t13", "--cell-size", "0.1"], 0),
    (["wrap", "t15", "--cell-size", "0.1"], 1),
    (["wrap", "t13", "--cell-size", "-1"], 2),
    (["wrap", "t13", "--cell-size", "0.05", "--sharp-edges", "--transfer-data"], 0),
    (["wrap", "t13", "--cell-size", "0.05", "--close-gaps", "0.1"], 0),
    (["wrap", "t13", "--cell-size", "0.04", "--local", "--rings", "0"], 0),
    (["wrap", "t04", "--cell-size", "0.05", "--local", "--max-hole-size", "0.1"], 1),
    (["wrap", "t04", "--local", "--offset", "0.1"], 2),
    (["repair-ladder", "t08"], 0),
    (["repair-ladder", "t13", "--max-rounds", "1"], 1),
    (["repair-ladder", "t13", "--fallback", "local", "--fallback-cell-size", ".04"], 0),
    (["repair-ladder", "t13", "--fallback", "full", "--fallback-sharp-edges"], 0),
    (["repair-ladder", "t02", "--steps", "clean,stitch"], 0),
    (["repair-ladder", "t02", "--steps", "polish"], 2),
]


@pytest.mark.parametrize("args, status", CASES, ids=[" ".join(c[0]) for c in CASES])
def test_command_lines_agree(tmp_path, capsys, args, status):
    source, target = str(tmp_path / "in.vtu"), str(tmp_path / "out.vtu")
    mio.write(source, rm.ALL[args[1]](), compression=None)
    argv = [args[0], source, target, *args[2:]]
    outputs, meshes = [], []
    for extra in ([], ["--json"], ["--quiet"]):
        assert cli_main(argv + extra) == status
        outputs.append(capsys.readouterr().out)
    assert outputs[2] == ""
    if status != 2:
        json.loads(outputs[1])
        meshes.append(mio.read(target))
    native = _native()
    if native is None:
        pytest.skip("no native CLI in the tree")
    for extra, expected in zip(([], ["--json"], ["--quiet"]), outputs):
        run = subprocess.run([native, *argv, *extra], capture_output=True, text=True)
        assert run.returncode == status, run.stderr
        assert run.stdout == expected
    if status != 2:
        _same(mio.read(target), meshes[0])


# --------------------------------------------------------------------------- #
# the pipeline steps                                                           #
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "fixture, step, counter, value",
    [
        ("t10b", {"Op": "SplitNonManifold"}, "NumPointsAdded", 2),
        (
            "t04",
            {"Op": "FillHoles", "MaxHoleSize": 0, "FillStyle": "fan"},
            "NumHolesFilled",
            1,
        ),
        ("t16", {"Op": "FixCellOrientation", "Types": ["wedge"]}, "NumFlipped", 1),
        ("t02", {"Op": "Stitch", "Tolerance": 1e-6}, "NumPointsMerged", 28),
        ("t12", {"Op": "RemoveDegenerateFaces"}, "NumEdgesFlipped", 1),
        ("t13", {"Op": "ResolveSelfIntersections", "Ring": 0}, "NumFacesRemoved", 12),
        ("t13", {"Op": "Wrap", "CellSize": 0.1}, "NumComponents", 1),
        (
            "t13",
            {"Op": "Wrap", "CellSize": 0.04, "Local": True, "TransferData": True},
            "NumDefectsAfter",
            0,
        ),
        ("t08", {"Op": "RepairLadder", "MaxRounds": 2}, "FullyRepaired", 1),
        (
            "t13",
            {"Op": "RepairLadder", "MaxRounds": 1, "Fallback": "local"},
            "FullyRepaired",
            1,
        ),
    ],
)
def test_pipeline_engines_agree(tmp_path, fixture, step, counter, value):
    from meshioplusplus import _core

    source = str(tmp_path / "in.vtu")
    # Uncompressed: a core without zlib cannot read what the Python writer deflates.
    mio.write(source, rm.ALL[fixture](), compression=None)

    def run(engine):
        target = str(tmp_path / f"{engine}.vtu")
        document = {
            "Version": 1,
            "Input": {"Path": source},
            "Operations": [step],
            "Output": {"Path": target},
        }
        if engine == "core":
            report = _core.run_pipeline_json(json.dumps(document))
        else:
            report = mio.run_pipeline(document)
        return report["steps"][0], mio.read(target)

    report, mesh = run("python")
    assert report[counter] == value
    if not getattr(_core, "__has_json__", False):
        pytest.skip("a core without the JSON pipeline")
    core_report, core_mesh = run("core")
    assert core_report == report
    _same(core_mesh, mesh)
