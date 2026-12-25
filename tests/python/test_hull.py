"""Convex hull and planar Delaunay triangulation of scattered points (roadmap
7.5.1): extreme points only, closed outward surfaces, empty circumcircles, the
terrain keeping its z, the refusals, the pipeline step in both engines."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "convex_hull"), reason="needs the C++ core"
)


def _closed_and_outward(hull):
    tris = hull.cells_dict["triangle"]
    directed = {
        (a, b) for t in tris for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))
    }
    assert len(directed) == 3 * len(tris)
    assert all((b, a) in directed for a, b in directed)
    p = hull.points
    centre = p.mean(axis=0)
    n = np.cross(p[tris[:, 1]] - p[tris[:, 0]], p[tris[:, 2]] - p[tris[:, 0]])
    assert np.all(np.einsum("ij,ij->i", n, p[tris[:, 0]] - centre) > 0)


def test_hull_of_a_cloud_contains_it():
    rng = np.random.default_rng(0)
    pts = rng.normal(size=(3000, 3))
    hull, report = mp.convex_hull(pts, return_report=True)
    _closed_and_outward(hull)
    assert report["dimension"] == 3
    assert report["num_facets"] == 2 * report["num_vertices"] - 4
    ids = hull.point_data["hull:point_id"]
    np.testing.assert_array_equal(hull.points, pts[ids])
    assert np.all(np.diff(ids) > 0)
    tris = hull.cells_dict["triangle"]
    p = hull.points
    n = np.cross(p[tris[:, 1]] - p[tris[:, 0]], p[tris[:, 2]] - p[tris[:, 0]])
    height = np.einsum("tk,tnk->tn", n, pts[None, :, :] - p[tris[:, 0]][:, None, :])
    assert height.max() <= 1e-12
    vol = np.einsum("ij,ij->i", np.cross(p[tris[:, 1]], p[tris[:, 2]]), p[tris[:, 0]])
    assert report["volume"] == pytest.approx(vol.sum() / 6, rel=1e-12)


def test_lattice_keeps_only_the_corners():
    g = np.stack(np.meshgrid(*[np.arange(5.0)] * 3, indexing="ij"), -1).reshape(-1, 3)
    mesh = mp.Mesh(g, [])
    mesh.point_data["id"] = np.arange(len(g))
    hull, report = mp.convex_hull(mesh, return_report=True)
    assert report["num_vertices"] == 8 and report["num_facets"] == 12
    assert report["volume"] == 64.0 and report["area"] == 96.0
    np.testing.assert_array_equal(
        hull.point_data["id"], hull.point_data["hull:point_id"]
    )
    _closed_and_outward(hull)


def test_planar_hull_is_a_counter_clockwise_loop():
    rng = np.random.default_rng(1)
    pts = np.column_stack([rng.random((500, 2)), np.full(500, 2.5)])
    hull, report = mp.convex_hull(pts, return_report=True)
    assert report["dimension"] == 2
    lines = hull.cells_dict["line"]
    assert len(lines) == report["num_vertices"] == report["num_facets"]
    np.testing.assert_array_equal(lines[:, 1], np.roll(lines[:, 0], -1))
    loop = hull.points[lines[:, 0], :2]
    x, y = loop.T
    area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    assert area == pytest.approx(report["area"]) and area > 0
    assert np.all(hull.points[:, 2] == 2.5)
    # dimension=2 on a 3-D cloud takes the x, y footprint
    cloud = rng.normal(size=(400, 3))
    flat = mp.convex_hull(cloud, dimension=2, return_report=True)[1]
    assert flat["dimension"] == 2 and flat["volume"] == 0.0


def test_delaunay_circumcircles_are_empty_and_z_rides_along():
    rng = np.random.default_rng(2)
    xy = rng.random((400, 2))
    z = np.sin(4 * xy[:, 0]) * xy[:, 1]
    terrain = mp.Mesh(np.column_stack([xy, z]), [("vertex", np.arange(400)[:, None])])
    terrain.point_data["z"] = z
    out, report = mp.delaunay_2d(terrain, return_report=True)
    assert [b.type for b in out.cells] == ["triangle"]
    np.testing.assert_array_equal(out.points, terrain.points)
    np.testing.assert_array_equal(out.point_data["z"], z)
    tris = out.cells_dict["triangle"]
    assert report["num_triangles"] == len(tris) == 2 * 400 - report["num_boundary"] - 2
    a, b, c = (xy[tris[:, k]] for k in range(3))

    def cross(u, v):
        return u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]

    assert np.all(cross(b - a, c - a) > 0)  # counter-clockwise
    # circumcentres; no point strictly inside any circumcircle
    d = 2 * cross(b - a, c - a)
    ux = (
        (a**2).sum(1) * (b[:, 1] - c[:, 1])
        + (b**2).sum(1) * (c[:, 1] - a[:, 1])
        + (c**2).sum(1) * (a[:, 1] - b[:, 1])
    ) / d
    uy = (
        (a**2).sum(1) * (c[:, 0] - b[:, 0])
        + (b**2).sum(1) * (a[:, 0] - c[:, 0])
        + (c**2).sum(1) * (b[:, 0] - a[:, 0])
    ) / d
    centre = np.column_stack([ux, uy])
    r2 = ((a - centre) ** 2).sum(1)
    dist2 = ((xy[None, :, :] - centre[:, None, :]) ** 2).sum(-1)
    assert np.all(dist2 >= r2[:, None] * (1 - 1e-9))


def test_delaunay_duplicates_and_grid():
    g = np.stack(np.meshgrid(np.arange(4.0), np.arange(4.0)), -1).reshape(-1, 2)
    pts = np.vstack([g, g[5:6]])
    out, report = mp.delaunay_2d(pts, return_report=True)
    assert report["num_triangles"] == 18 and report["num_duplicates"] == 1
    assert report["num_boundary"] == 12 and report["num_added"] == 0
    assert report["least_angle"] == pytest.approx(45.0)
    assert report["longest_edge"] == pytest.approx(np.sqrt(2.0))
    assert 16 not in out.cells_dict["triangle"]
    again = mp.delaunay_2d(pts)
    np.testing.assert_array_equal(again.cells[0].data, out.cells[0].data)


def test_refusals():
    with pytest.raises(ValueError, match="coplanar"):
        mp.convex_hull(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]]), dimension=3
        )
    with pytest.raises(ValueError, match="collinear"):
        mp.convex_hull(np.array([[0, 0], [1, 1], [2, 2.0]]))
    with pytest.raises(ValueError, match="dimension"):
        mp.convex_hull(np.eye(3), dimension=4)
    with pytest.raises(ValueError, match="non-finite"):
        mp.convex_hull(np.array([[0, 0, 0], [1, 0, 0], [0, np.nan, 1.0]]))
    with pytest.raises(ValueError, match="collinear"):
        mp.delaunay_2d(np.array([[0, 0], [1, 1], [2, 2.0]]))
    with pytest.raises(ValueError, match="exact range"):
        mp.delaunay_2d(np.array([[0, 0], [1e300, 0], [0, 1.0]]))
    with pytest.raises(ValueError, match="array of points"):
        mp.delaunay_2d(np.zeros(5))


@pytest.mark.parametrize(
    "step",
    [
        {"Op": "ConvexHull"},
        {"Op": "ConvexHull", "Dimension": 2},
        {"Op": "Delaunay2D"},
        {"Op": "Delaunay2D", "MaxSize": 0.2, "MinAngle": 20.0},
        {"Op": "Delaunay2D", "Alpha": 0.08},
        {"Op": "Delaunay3D"},
        {"Op": "Delaunay3D", "Alpha": 0.2},
    ],
)
def test_pipeline_step_in_both_engines(tmp_path, step):
    rng = np.random.default_rng(3)
    src = tmp_path / "cloud.vtu"
    pts = rng.random((300, 3))
    mp.write(
        str(src),
        mp.Mesh(pts, [("vertex", np.arange(300)[:, None])]),
        compression=None,  # the build may have no zlib
    )
    doc = {
        "Version": 1,
        "Input": {"Path": str(src)},
        "Operations": [step],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    rep_py = mp.run_pipeline(doc)
    py = mp.read(str(tmp_path / "py.vtu"))
    if not getattr(_core, "__has_json__", False):
        pytest.skip("core built without the JSON pipeline")
    doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    rep_cpp = _core.run_pipeline_json(json.dumps(doc))
    cpp = mp.read(str(tmp_path / "cpp.vtu"))
    np.testing.assert_array_equal(cpp.points, py.points)
    np.testing.assert_array_equal(cpp.cells[0].data, py.cells[0].data)
    assert rep_py["steps"][0] == rep_cpp["steps"][0]


def test_delaunay_2d_options():
    square = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    out, r = mp.delaunay_2d(square, max_size=0.3, min_angle=25.0, return_report=True)
    assert r["num_added"] == len(out.points) - 4 > 0
    assert r["longest_edge"] <= 0.3 + 1e-12 and r["least_angle"] >= 25.0
    assert r["num_forced"] == r["num_unresolved"] == 0 and r["warnings"] == []
    # A budget too small is reported, not hidden.
    _, r = mp.delaunay_2d(square, max_size=0.05, max_points=5, return_report=True)
    assert r["num_added"] <= 5 and r["num_unresolved"] > 0 and r["warnings"]
    # A constraint the Delaunay triangulation does not have.
    kite = np.array([[0.0, 0.0], [4.0, 0.0], [2.0, 0.5], [2.0, -0.5]])
    line = mp.Mesh(kite, [("line", np.array([[0, 1]]))])
    free = mp.delaunay_2d(line)
    out, r = mp.delaunay_2d(line, constraints=True, return_report=True)

    def has(mesh):
        return any({0, 1} <= set(t) for t in mesh.cells_dict["triangle"].tolist())

    assert has(out) and not has(free) and r["num_constraint_edges"] == 1
    # Two squares far apart: alpha drops what bridges them.
    g = np.stack(np.meshgrid(np.arange(4.0), np.arange(4.0)), -1).reshape(-1, 2)
    two = np.vstack([g, g + [10.0, 0.0]])
    out, r = mp.delaunay_2d(two, alpha=1.0, return_report=True)
    assert r["num_triangles"] == 36 and r["num_trimmed"] > 0
    with pytest.raises(ValueError, match="min_angle"):
        mp.delaunay_2d(square, min_angle=70.0)
    with pytest.raises(ValueError, match="alpha"):
        mp.delaunay_2d(two, alpha=1e-3)


def test_delaunay_3d_fills_the_hull_whatever_the_order():
    rng = np.random.default_rng(3)
    cloud = rng.random((300, 3))
    out, r = mp.delaunay_3d(cloud, return_report=True)
    _, hull = mp.convex_hull(cloud, return_report=True)
    assert r["volume"] == pytest.approx(hull["volume"], rel=1e-12)
    assert r["num_hull_facets"] == hull["num_facets"]
    assert r["num_open_edges"] == 0 and r["num_tetrahedra"] == len(out.cells[0].data)
    # A lattice is as cospherical as it gets: no flat cell, no order effect.
    g = np.stack(np.meshgrid(*[np.arange(4.0)] * 3), -1).reshape(-1, 3)
    perm = rng.permutation(len(g))
    a = mp.delaunay_3d(g).cells[0].data
    b = perm[mp.delaunay_3d(g[perm]).cells[0].data]
    assert {tuple(sorted(t)) for t in a.tolist()} == {
        tuple(sorted(t)) for t in b.tolist()
    }
    p = g[a]
    vol = np.einsum(
        "ij,ij->i",
        np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]),
        p[:, 3] - p[:, 0],
    )
    assert vol.min() > 0.0 and vol.sum() / 6.0 == pytest.approx(27.0)


def test_delaunay_3d_alpha_and_refusals():
    g = np.stack(np.meshgrid(*[np.arange(3.0)] * 3), -1).reshape(-1, 3)
    two = np.vstack([g, g + [10.0, 0.0, 0.0], g[:1]])
    out, r = mp.delaunay_3d(two, alpha=1.0, return_report=True)
    assert r["volume"] == pytest.approx(16.0) and r["num_duplicates"] == 1
    assert r["num_trimmed"] > 0 and r["num_open_edges"] == 0
    with pytest.raises(ValueError, match="plane"):
        mp.delaunay_3d(np.c_[g[:, :2], np.zeros(len(g))])
    with pytest.raises(ValueError, match="alpha"):
        mp.delaunay_3d(two, alpha=1e-3)


@pytest.mark.parametrize(
    "argv, key",
    [
        (["delaunay", "--max-size", "0.3", "--min-angle", "25"], "num_added"),
        (["delaunay-3d", "--alpha", "2"], "num_tetrahedra"),
    ],
)
def test_cli_verbs(tmp_path, capsys, argv, key):
    g = np.stack(np.meshgrid(*[np.arange(3.0)] * 3), -1).reshape(-1, 3)
    mp.Mesh(g, [("vertex", np.arange(len(g))[:, None])]).write(tmp_path / "in.vtu")
    out = tmp_path / "out.vtu"
    code = mp._cli.main(
        [argv[0], str(tmp_path / "in.vtu"), str(out), *argv[1:], "--json"]
    )
    assert code in (0, None)
    report = json.loads(capsys.readouterr().out)
    assert report[key] > 0
    assert len(mp.read(out).points) >= len(g)
