"""tetrahedralize (roadmap 6.7): tetrahedra filling a closed triangle surface.

Through the Python wrapper: with Netgen, the sphere's CAD skin filled with its
triangles kept and its enclosed volume matched and a box in a box giving two
regions; with the native octree backend, always built, the same skin filled
with its boundary fitted within the reported distance; the report, the
refusals by name, determinism, and the fallback of a core built without
Netgen. The CI ``netgen`` job runs the Netgen tests; the algorithm itself is
tested in the core (``tests/cpp/test_tetrahedralize.cpp``).
"""

import pathlib

import numpy as np
import pytest

import meshioplusplus as mio

try:
    from meshioplusplus import _core
except ImportError:  # pragma: no cover - the numpy-only install
    _core = None

HAS_NETGEN = mio.has_netgen()

needs_core = pytest.mark.skipif(
    not hasattr(_core, "tetrahedralize"), reason="core predates tetrahedralize"
)
needs_netgen = pytest.mark.skipif(
    not HAS_NETGEN, reason="core built without MESHIOPLUSPLUS_WITH_NETGEN"
)

CAD = pathlib.Path(__file__).parent / "meshes" / "cad_json"

_REPORT_KEYS = {
    "num_tetrahedra",
    "num_points",
    "num_new_points",
    "num_regions",
    "num_boundary_triangles",
    "num_boundary_points_added",
    "boundary_preserved",
    "boundary_subdivided",
    "hausdorff_to_surface",
    "min_dihedral_deg",
    "max_dihedral_deg",
    "volume",
    "backend",
    "warnings",
    "surface_changed",
    "num_intersections_resolved",
    "surface_deviation",
    "num_flat_tetrahedra",
    "num_forced_flat_tetrahedra",
}

_BOX_TRIANGLES = np.array(
    [
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ]
)


def _box(lo, hi, inward=False):
    corners = np.array(
        [
            [lo, lo, lo],
            [hi, lo, lo],
            [hi, hi, lo],
            [lo, hi, lo],
            [lo, lo, hi],
            [hi, lo, hi],
            [hi, hi, hi],
            [lo, hi, hi],
        ],
        dtype=float,
    )
    tris = _BOX_TRIANGLES[:, [0, 2, 1]] if inward else _BOX_TRIANGLES
    return corners, tris


def _boxes(*specs):
    points, tris = [], []
    for spec in specs:
        p, t = _box(*spec)
        tris.append(t + sum(len(q) for q in points))
        points.append(p)
    return mio.Mesh(np.vstack(points), [("triangle", np.vstack(tris))])


def _sphere_skin(h=0.3):
    return mio.mesh_cad_surface(mio.read(CAD / "sphere.cad.json"), h)


def _triangles(mesh):
    return np.vstack([c.data for c in mesh.cells if c.type == "triangle"])


def _enclosed_volume(mesh):
    """The volume a closed, outward triangle surface encloses (divergence
    theorem)."""
    p = np.asarray(mesh.points, dtype=float)
    t = _triangles(mesh)
    a, b, c = p[t[:, 0]], p[t[:, 1]], p[t[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


@needs_core
@needs_netgen
def test_the_sphere_is_filled_keeping_its_skin():
    skin = _sphere_skin()
    out, report = mio.tetrahedralize(skin, max_size=0.3, return_report=True)
    assert set(report) == _REPORT_KEYS
    assert report["boundary_preserved"] and report["hausdorff_to_surface"] == 0.0
    assert report["backend"] == "netgen" and report["num_regions"] == 1
    assert report["num_tetrahedra"] > 0 and report["num_new_points"] > 0
    assert 0.0 < report["min_dihedral_deg"] < report["max_dihedral_deg"] < 180.0
    # The tetrahedra fill exactly what the skin encloses, which is within the
    # skin's chordal error of the sphere.
    assert report["volume"] == pytest.approx(_enclosed_volume(skin), rel=1e-9)
    assert report["volume"] == pytest.approx(4 / 3 * np.pi, rel=0.05)
    assert report["volume"] < 4 / 3 * np.pi
    # The input's points first and unchanged, its triangles as given.
    n = len(skin.points)
    assert report["num_points"] == len(out.points) == n + report["num_new_points"]
    np.testing.assert_array_equal(out.points[:n], skin.points)
    np.testing.assert_array_equal(_triangles(out), _triangles(skin))
    assert report["num_boundary_triangles"] == len(_triangles(skin))
    tets = [c for c in out.cells if c.type == "tetra"]
    assert len(tets) == 1 and len(tets[0].data) == report["num_tetrahedra"]
    assert "tetrahedralize:region" in out.cell_data
    # The CAD faces ride along on the triangles.
    assert "cad:face" in out.cell_data


@needs_core
@needs_netgen
@pytest.mark.parametrize("inward", [False, True])
def test_a_box_in_a_box_gives_two_regions(inward):
    surface = _boxes((0.0, 3.0), (1.0, 2.0, inward))
    out, report = mio.tetrahedralize(surface, max_size=0.5, return_report=True)
    assert report["num_regions"] == 2 and report["boundary_preserved"]
    assert report["volume"] == pytest.approx(27.0, rel=1e-12)
    regions = np.concatenate(
        [
            np.asarray(out.cell_data["tetrahedralize:region"][b])
            for b, c in enumerate(out.cells)
            if c.type == "tetra"
        ]
    )
    assert set(regions.tolist()) == {0, 1}


@needs_core
@needs_netgen
def test_two_runs_agree():
    skin = _sphere_skin(0.4)
    a = mio.tetrahedralize(skin, max_size=0.3)
    b = mio.tetrahedralize(skin, max_size=0.3)
    np.testing.assert_array_equal(a.points, b.points)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for ca, cb in zip(a.cells, b.cells):
        np.testing.assert_array_equal(ca.data, cb.data)


@needs_core
@needs_netgen
def test_a_smaller_size_gives_more_tetrahedra():
    skin = _sphere_skin(0.4)
    _, coarse = mio.tetrahedralize(skin, return_report=True)
    _, fine = mio.tetrahedralize(skin, max_size=0.15, return_report=True)
    assert fine["num_tetrahedra"] > coarse["num_tetrahedra"]
    with pytest.raises(ValueError, match="more than 10 tetrahedra .max_cells."):
        mio.tetrahedralize(skin, max_size=0.15, max_cells=10)


@needs_core
def test_refusals_are_by_name():
    box = _boxes((0.0, 1.0))
    for kwargs, name in [
        ({"backend": ""}, "backend"),
        ({"max_size": -1.0}, "max_size"),
        ({"max_volume": float("nan")}, "max_volume"),
        ({"grading": 2.0}, "grading"),
        ({"optimize_steps": 101}, "optimize_steps"),
        ({"optimize_steps": 1.5}, "optimize_steps"),
        ({"max_cells": 0}, "max_cells"),
    ]:
        with pytest.raises(ValueError, match=name):
            mio.tetrahedralize(box, **kwargs)
    # An open surface: a triangle left out.
    open_box = mio.Mesh(box.points, [("triangle", box.cells[0].data[:-1])])
    with pytest.raises(ValueError, match="open edges"):
        mio.tetrahedralize(open_box)
    quads = mio.Mesh(np.eye(4, 3), [("quad", [[0, 1, 2, 3]])])
    with pytest.raises(ValueError, match="quad"):
        mio.tetrahedralize(quads)


@needs_core
@pytest.mark.skipif(HAS_NETGEN, reason="Netgen is built in")
def test_without_netgen_auto_falls_back_and_netgen_is_named():
    box = _boxes((0.0, 1.0))
    with pytest.warns(RuntimeWarning, match="MESHIOPLUSPLUS_WITH_NETGEN"):
        _, report = mio.tetrahedralize(box, return_report=True)
    assert report["backend"] == "octree" and not report["boundary_preserved"]
    with pytest.raises(NotImplementedError, match="MESHIOPLUSPLUS_WITH_NETGEN"):
        mio.tetrahedralize(box, backend="netgen")


@needs_core
def test_auto_takes_netgen_when_built_in():
    _, report = mio.tetrahedralize(_boxes((0.0, 1.0)), return_report=True)
    assert report["backend"] == ("netgen" if HAS_NETGEN else "octree")


@needs_core
def test_the_octree_backend_fits_the_sphere():
    h = 0.3
    skin = _sphere_skin(h)
    out, report = mio.tetrahedralize(skin, backend="octree", return_report=True)
    assert set(report) == _REPORT_KEYS
    assert report["backend"] == "octree" and report["warnings"] == []
    assert not report["boundary_preserved"]
    assert 0.0 < report["hausdorff_to_surface"] < 0.1 * h
    assert report["num_new_points"] == report["num_points"] == len(out.points)
    assert 0.0 < report["min_dihedral_deg"] < report["max_dihedral_deg"] < 180.0
    # The volume differs from the skin's by at most the boundary's distance
    # to it over the skin's area.
    p = np.asarray(skin.points, dtype=float)
    t = _triangles(skin)
    area = (
        0.5
        * np.linalg.norm(
            np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]), axis=1
        ).sum()
    )
    gap = abs(report["volume"] - _enclosed_volume(skin))
    assert gap <= report["hausdorff_to_surface"] * area
    # The triangle block is the tetrahedra's boundary, closed and outward.
    boundary = mio.Mesh(out.points, [("triangle", _triangles(out))])
    assert report["num_boundary_triangles"] == len(_triangles(out))
    assert _enclosed_volume(boundary) == pytest.approx(report["volume"], rel=1e-9)
    # The CAD faces reach the fitted boundary, one Side region per face.
    faces = np.concatenate(
        [
            np.asarray(out.cell_data["cad:face"][b])
            for b, c in enumerate(out.cells)
            if c.type == "triangle"
        ]
    )
    assert (faces >= 0).all()
    sides = [r.name for r in out.regions if r.name.startswith("face:")]
    assert sorted(sides) == [f"face:{v}" for v in sorted(set(faces.tolist()))]
    again = mio.tetrahedralize(skin, backend="octree")
    np.testing.assert_array_equal(again.points, out.points)


@needs_core
def test_the_octree_backend_keeps_two_regions():
    surface = _boxes((0.0, 3.0), (1.0, 2.0))
    out, report = mio.tetrahedralize(
        surface, backend="octree", max_size=0.25, return_report=True
    )
    assert report["num_regions"] == 2 and report["warnings"] == []
    assert report["volume"] == pytest.approx(27.0, rel=0.02)
    regions = np.concatenate(
        [
            np.asarray(out.cell_data["tetrahedralize:region"][b])
            for b, c in enumerate(out.cells)
            if c.type == "tetra"
        ]
    )
    assert set(regions.tolist()) == {0, 1}
    # One mesh over both regions: they share the points of their interface.
    tets = np.vstack([c.data for c in out.cells if c.type == "tetra"])
    shared = np.intersect1d(tets[regions == 0], tets[regions == 1])
    assert len(shared) > 8
    p = np.asarray(out.points)
    assert len(np.unique(p, axis=0)) == len(p)
    with pytest.raises(ValueError, match="max_cells"):
        mio.tetrahedralize(surface, backend="octree", max_cells=10)


@needs_core
def test_the_native_backend_keeps_the_skin():
    skin = _sphere_skin()
    out, report = mio.tetrahedralize(skin, backend="native", return_report=True)
    assert set(report) == _REPORT_KEYS
    assert report["backend"] == "native" and report["warnings"] == []
    assert report["boundary_preserved"] and not report["boundary_subdivided"]
    assert report["num_boundary_points_added"] == 0
    assert report["hausdorff_to_surface"] == 0.0
    n = len(skin.points)
    np.testing.assert_array_equal(np.asarray(out.points)[:n], skin.points)
    np.testing.assert_array_equal(_triangles(out), _triangles(skin))
    assert report["num_new_points"] == len(out.points) - n > 0
    assert report["volume"] == pytest.approx(_enclosed_volume(skin), rel=1e-12)
    assert 0.0 < report["min_dihedral_deg"] < report["max_dihedral_deg"] < 180.0
    sides = [r.name for r in out.regions if r.name.startswith("face:")]
    assert sides != []
    again = mio.tetrahedralize(skin, backend="native")
    np.testing.assert_array_equal(again.points, out.points)
    # A smaller size makes more tetrahedra, on the same skin.
    _, fine = mio.tetrahedralize(
        skin, backend="native", max_size=0.15, return_report=True
    )
    assert fine["num_tetrahedra"] > 2 * report["num_tetrahedra"]
    assert fine["boundary_preserved"]


@needs_core
def test_the_native_backend_shares_the_wall_between_regions():
    surface = _boxes((0.0, 3.0), (1.0, 2.0))
    out, report = mio.tetrahedralize(
        surface, backend="native", strict_boundary=True, return_report=True
    )
    assert report["num_regions"] == 2 and report["boundary_preserved"]
    assert report["volume"] == pytest.approx(27.0, rel=1e-12)
    tets = np.vstack([c.data for c in out.cells if c.type == "tetra"])
    region = np.concatenate(
        [
            np.asarray(out.cell_data["tetrahedralize:region"][b])
            for b, c in enumerate(out.cells)
            if c.type == "tetra"
        ]
    )
    shared = np.intersect1d(tets[region == 0], tets[region == 1])
    np.testing.assert_array_equal(shared, np.arange(8, 16))


@needs_core
def test_the_native_backend_names_what_is_wrong_with_the_surface():
    crossing = _boxes((0.0, 2.0), (1.0, 3.0))
    with pytest.raises(RuntimeError, match=r"triangle \d+ and triangle \d+ cross"):
        mio.tetrahedralize(crossing, backend="native")
    with pytest.raises(ValueError, match="max_cells"):
        mio.tetrahedralize(_sphere_skin(), backend="native", max_cells=10)


@needs_core
def test_a_surface_that_crosses_itself_is_mended_on_request():
    ball = mio.icosa_sphere(1.0, 3)
    n = len(ball.points)
    skin = mio.Mesh(
        np.vstack([ball.points, ball.points + [1.5, 0.0, 0.0]]),
        [("triangle", np.vstack([ball.cells[0].data, ball.cells[0].data + n]))],
    )
    with pytest.raises(RuntimeError, match="cross"):
        mio.tetrahedralize(skin, backend="native")
    with pytest.warns(RuntimeWarning, match="resolve_self_intersections"):
        out, report = mio.tetrahedralize(
            skin, backend="native", resolve_intersections=True, return_report=True
        )
    assert report["surface_changed"] and report["num_intersections_resolved"] > 0
    assert report["surface_deviation"] > 0.0
    boundary = mio.extract_surface(out)
    assert mio.find_intersections(boundary, return_report=True)[1]["clean"]
    same, report = mio.tetrahedralize(
        ball, backend="native", resolve_intersections=True, return_report=True
    )
    assert not report["surface_changed"] and report["surface_deviation"] == 0.0
    np.testing.assert_array_equal(
        same.cells[0].data, mio.tetrahedralize(ball, backend="native").cells[0].data
    )
    with pytest.raises(ValueError, match="resolve_intersections"):
        mio.tetrahedralize(ball, resolve_intersections=1)


@needs_core
def test_backends_are_listed_and_an_unknown_one_is_named():
    """Roadmap 7.7.2: the backend names besides auto, and a name no mesher is
    registered under refused listing them."""
    names = mio.tetrahedralize_backends()
    assert {"native", "octree"} <= set(names) and names == sorted(names)
    assert ("netgen" in names) == HAS_NETGEN
    with pytest.raises(NotImplementedError, match="no-such-mesher"):
        mio.tetrahedralize(_boxes((0.0, 1.0)), backend="no-such-mesher")
    _, report = mio.tetrahedralize(
        _boxes((0.0, 1.0)), backend="octree", return_report=True
    )
    assert report["backend"] == "octree"


@needs_core
@pytest.mark.parametrize("name", ["tetgen", "gmsh"])
def test_an_external_mesher_keeps_the_skin(name):
    """Roadmap 7.7.2: the installed TetGen or Gmsh program, run as a separate
    process, fills the sphere and a box in a box with the surface kept."""
    if name not in mio.tetrahedralize_backends():
        pytest.skip(f"{name} is not installed")
    skin = _sphere_skin(0.3)
    out, report = mio.tetrahedralize(
        skin, backend=name, max_size=0.3, return_report=True
    )
    assert report["backend"] == name
    assert report["boundary_preserved"] is True
    assert report["hausdorff_to_surface"] == 0.0
    n = len(skin.points)
    assert np.array_equal(out.points[:n], skin.points)
    assert report["volume"] == pytest.approx(_enclosed_volume(skin), rel=1e-9)
    two, report = mio.tetrahedralize(
        _boxes((0.0, 3.0), (1.0, 2.0)), backend=name, return_report=True
    )
    assert report["num_regions"] == 2
    assert report["boundary_preserved"] is True
    assert report["volume"] == pytest.approx(27.0)


@needs_core
def test_ftetwild_fits_the_skin():
    """The installed fTetWild program fills the sphere and a box in a box with
    its boundary fitted within its envelope: every point its own, the
    boundary's distance to the skin measured and small, the volume close."""
    if "ftetwild" not in mio.tetrahedralize_backends():
        pytest.skip("fTetWild (FloatTetwild_bin) is not installed")
    skin = _sphere_skin(0.3)
    out, report = mio.tetrahedralize(
        skin, backend="ftetwild", max_size=0.3, return_report=True
    )
    assert report["backend"] == "ftetwild"
    assert report["boundary_preserved"] is False
    assert report["num_new_points"] == report["num_points"]
    # fTetWild's default envelope is 1e-3 of the bounding box diagonal.
    diag = float(np.linalg.norm(np.ptp(skin.points, axis=0)))
    assert 0.0 <= report["hausdorff_to_surface"] < 0.01 * diag
    assert report["volume"] == pytest.approx(_enclosed_volume(skin), rel=0.02)
    assert report["min_dihedral_deg"] > 0.0
    assert report["num_boundary_triangles"] > 0
    assert any(c.type == "triangle" for c in out.cells)
    two, report = mio.tetrahedralize(
        _boxes((0.0, 3.0), (1.0, 2.0)), backend="ftetwild", return_report=True
    )
    assert report["num_regions"] == 2
    assert report["boundary_preserved"] is False
    assert report["volume"] == pytest.approx(27.0, rel=0.01)
    assert any("do not share points" in w for w in report["warnings"])


@needs_core
def test_post_optimize_keeps_the_boundary_and_raises_the_worst():
    """post_optimize runs optimize_volume on each region after the backend:
    the worst dihedral angle is no lower, the volume and the boundary are the
    same, and a non-boolean is refused by name."""
    skin = _sphere_skin(0.3)
    plain, a = mio.tetrahedralize(
        skin, backend="octree", max_size=0.3, return_report=True
    )
    opt, b = mio.tetrahedralize(
        skin, backend="octree", max_size=0.3, post_optimize=True, return_report=True
    )
    assert b["min_dihedral_deg"] >= a["min_dihedral_deg"] - 1e-9
    assert b["volume"] == pytest.approx(a["volume"], rel=1e-12)
    assert b["num_points"] == a["num_points"]
    assert b["num_boundary_triangles"] == a["num_boundary_triangles"]
    tri_a = _triangles(plain)
    tri_b = _triangles(opt)
    assert np.array_equal(np.sort(tri_a, axis=1), np.sort(tri_b, axis=1))
    on_boundary = np.unique(tri_a)
    assert np.array_equal(plain.points[on_boundary], opt.points[on_boundary])
    with pytest.raises(ValueError, match="post_optimize"):
        mio.tetrahedralize(skin, backend="octree", post_optimize=1)


def _thin_plate(n=2, high=0.01):
    """A plate of n x n unit squares, each cut in two: too thin for its triangles."""
    x = [
        (float(i), float(j), k * high)
        for k in range(2)
        for j in range(n + 1)
        for i in range(n + 1)
    ]

    def at(i, j, k):
        return k * (n + 1) ** 2 + j * (n + 1) + i

    quads = []
    for j in range(n):
        for i in range(n):
            quads.append(
                (at(i, j, 0), at(i, j + 1, 0), at(i + 1, j + 1, 0), at(i + 1, j, 0))
            )
            quads.append(
                (at(i, j, 1), at(i + 1, j, 1), at(i + 1, j + 1, 1), at(i, j + 1, 1))
            )
    for i in range(n):
        quads.append((at(i, 0, 0), at(i + 1, 0, 0), at(i + 1, 0, 1), at(i, 0, 1)))
        quads.append((at(i + 1, n, 0), at(i, n, 0), at(i, n, 1), at(i + 1, n, 1)))
        quads.append((at(0, i + 1, 0), at(0, i, 0), at(0, i, 1), at(0, i + 1, 1)))
        quads.append((at(n, i, 0), at(n, i + 1, 0), at(n, i + 1, 1), at(n, i, 1)))
    tris = np.array([t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))])
    return mio.Mesh(
        np.array(x),
        [("triangle", tris)],
        cell_data={"cad:face": [np.arange(len(tris))]},
    )


@needs_core
def test_splitting_the_surface_clears_flat_tetrahedra(tmp_path):
    plate = _thin_plate()
    _, kept = mio.tetrahedralize(plate, backend="native", return_report=True)
    assert kept["num_flat_tetrahedra"] > 0 and kept["boundary_preserved"]
    with pytest.warns(RuntimeWarning, match="split its triangles"):
        out, report = mio.tetrahedralize(
            plate, backend="native", split_surface=True, return_report=True
        )
    assert report["num_flat_tetrahedra"] < kept["num_flat_tetrahedra"]
    assert report["num_boundary_points_added"] > 0
    assert report["boundary_subdivided"] and not report["boundary_preserved"]
    assert report["hausdorff_to_surface"] < 1e-12
    assert report["volume"] == pytest.approx(0.04)

    # Every triangle keeps its area, under its own face.
    def areas(mesh, block):
        q = mesh.points[mesh.cells[block].data]
        a = np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1) / 2
        face = np.asarray(mesh.cell_data["cad:face"][block])
        return np.bincount(face, a, minlength=len(plate.cells[0].data))

    np.testing.assert_allclose(areas(out, 1), areas(plate, 0), atol=1e-12)

    # The pipeline and the command line take it too.
    skin, made = tmp_path / "plate.vtu", tmp_path / "made.vtu"
    plate.write(skin)
    step = {"Op": "Tetrahedralize", "Backend": "native", "SplitSurface": True}
    steps = mio.run_pipeline(
        {
            "Input": {"Path": str(skin)},
            "Operations": [step],
            "Output": {"Path": str(made)},
        }
    )["steps"]
    assert steps[0]["NumBoundaryPointsAdded"] == report["num_boundary_points_added"]
    from meshioplusplus._cli import main

    argv = ["tetrahedralize", str(skin), str(made), "--backend", "native", "--quiet"]
    main([*argv, "--split-surface"])
    assert len(mio.read(made).get_cells_type("tetra")) == (report["num_tetrahedra"])


@needs_core
def test_splitting_the_surface_is_refused_where_it_cannot_be():
    plate = _thin_plate()
    with pytest.raises(ValueError, match="split_surface"):
        mio.tetrahedralize(plate, split_surface=1)
    with pytest.raises(ValueError, match="strict_boundary"):
        mio.tetrahedralize(
            plate, backend="native", split_surface=True, strict_boundary=True
        )
    with pytest.raises(ValueError, match="native backend"):
        mio.tetrahedralize(plate, backend="octree", split_surface=True)
