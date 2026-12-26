"""Tests for adapt_surface (doc/adapt_surface.md): the bounds it promises, what it
keeps, its refusals, both CLIs' flags and both pipeline engines."""

import json

import numpy as np
import pytest

import meshioplusplus as mp

_core = pytest.importorskip("meshioplusplus._core")


def _cube(n=4):
    """A cube's surface, each side in n x n squares of two triangles."""
    pts, tris = [], []
    g = np.linspace(0.0, 1.0, n + 1)
    for axis in range(3):
        for side in (0.0, 1.0):
            base = len(pts)
            u, v = [a for a in range(3) if a != axis]
            for a in g:
                for b in g:
                    p = np.zeros(3)
                    p[axis], p[u], p[v] = side, a, b
                    pts.append(p)
            flip = (side == 0.0) != (axis == 1)
            for i in range(n):
                for j in range(n):
                    q = base + i * (n + 1) + j
                    a, b, c, d = q, q + n + 1, q + n + 2, q + 1
                    for t in ((a, b, c), (a, c, d)):
                        tris.append(t[::-1] if flip else t)
    pts, inv = np.unique(np.round(pts, 12), axis=0, return_inverse=True)
    return mp.Mesh(pts, [("triangle", inv.reshape(-1)[np.array(tris)])])


def _angles(mesh):
    p = np.asarray(mesh.points)[mesh.cells_dict["triangle"]]
    out = []
    for i in range(3):
        a, b = p[:, (i + 1) % 3] - p[:, i], p[:, (i + 2) % 3] - p[:, i]
        out.append(
            np.degrees(
                np.arctan2(
                    np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ij,ij->i", a, b)
                )
            )
        )
    return np.array(out)


def test_cube_keeps_its_corners_and_its_area():
    cube = _cube()
    before = cube.points.copy()
    out, r = mp.adapt_surface(cube, hmax=0.2, return_report=True)
    np.testing.assert_array_equal(cube.points, before)
    assert r["num_triangles_after"] == len(out.cells_dict["triangle"])
    assert r["num_corners"] == 8 and r["max_deviation"] <= r["hausd"]
    assert r["area_after"] == pytest.approx(6.0, rel=1e-9)
    assert r["min_angle_after"] == pytest.approx(_angles(out).min())
    assert r["min_angle_after"] >= 30.0 and r["num_below_min_angle"] == 0
    corners = {tuple(c) for c in np.round(out.points, 12)}
    assert all((x, y, z) in corners for x in (0, 1) for y in (0, 1) for z in (0, 1))


def test_a_bad_sphere_becomes_a_good_one_within_hausd():
    sphere = mp.uv_sphere(1.0, 48, 24)
    out, r = mp.adapt_surface(sphere, hausd=0.004, return_report=True)
    assert r["min_angle_before"] < 10.0 < 25.0 < r["min_angle_after"]
    assert r["max_deviation"] <= 0.004
    radius = np.linalg.norm(out.points, axis=1)
    assert radius.min() > 1.0 - 0.01 and radius.max() < 1.0 + 0.004
    again = mp.adapt_surface(sphere, hausd=0.004)
    np.testing.assert_array_equal(out.points, again.points)
    np.testing.assert_array_equal(
        out.cells_dict["triangle"], again.cells_dict["triangle"]
    )


def test_materials_frozen_points_and_switches():
    cube = _cube()
    z = np.asarray(cube.points)[cube.cells_dict["triangle"]][:, :, 2].min(axis=1)
    top = z > 1.0 - 1e-9
    cube.cell_data["medit:ref"] = [np.where(top, 2, 1)]
    out = mp.adapt_surface(cube, hmax=0.3)
    ref = out.cell_data["medit:ref"][0]
    z = np.asarray(out.points)[out.cells_dict["triangle"]][:, :, 2].min(axis=1)
    np.testing.assert_array_equal(ref == 2, z > 1.0 - 1e-9)
    frozen = np.zeros(len(cube.points), bool)
    frozen[::7] = True
    out = mp.adapt_surface(cube, hmax=0.5, frozen=frozen)
    kept = {tuple(p) for p in np.asarray(out.points).tolist()}
    assert all(tuple(p) in kept for p in np.asarray(cube.points)[frozen].tolist())
    out, r = mp.adapt_surface(
        cube, collapse=False, split=False, swap=False, smooth=False, return_report=True
    )
    assert r["num_collapsed"] == r["num_split"] == r["num_swapped"] == 0
    assert len(out.points) == len(cube.points)


def test_refusals():
    cube = _cube(2)
    for kwargs, match in (
        ({"hgrad": 0.5}, "hgrad"),
        ({"sizing": "best"}, "sizing"),
        ({"max_iterations": -1}, "max_iterations"),
        ({"size_array": "nope"}, "nope"),
    ):
        with pytest.raises((ValueError, KeyError), match=match):
            mp.adapt_surface(cube, **kwargs)
    tet = mp.Mesh(np.eye(4)[:, :3], [("tetra", [[0, 1, 2, 3]])])
    with pytest.raises(ValueError, match="tetra"):
        mp.adapt_surface(tet)


def test_cli(tmp_path, capsys):
    _cube().write(tmp_path / "in.vtu")
    out = tmp_path / "out.vtu"
    argv = ["adapt-surface", str(tmp_path / "in.vtu"), str(out), "--hmax", "0.3"]
    assert mp._cli.main([*argv, "--json"]) in (0, None)
    report = json.loads(capsys.readouterr().out)
    assert report["num_triangles_after"] == len(mp.read(out).cells_dict["triangle"])
    assert mp._cli.main(argv) in (0, None)
    assert "least angle" in capsys.readouterr().out


@pytest.mark.parametrize(
    "step",
    [
        {"Op": "AdaptSurface", "Hmax": 0.3},
        {"Op": "AdaptSurface", "Hausd": 0.01, "HausdRelative": True, "Sizing": "input"},
        {"Op": "AdaptSurface", "Hmax": 0.4, "PreserveFeatures": False, "MinAngle": 20},
        {"Op": "AdaptSurface", "Hmax": 0.3, "AvoidIntersections": True},
    ],
)
def test_pipeline_step_in_both_engines(tmp_path, step):
    mp.write(str(tmp_path / "in.vtu"), _cube(), compression=None)
    doc = {
        "Version": 1,
        "Input": {"Path": str(tmp_path / "in.vtu")},
        "Operations": [step],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    rep_py = mp.run_pipeline(doc)
    if not getattr(_core, "__has_json__", False):
        pytest.skip("core built without the JSON pipeline")
    doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    rep_cpp = _core.run_pipeline_json(json.dumps(doc))
    a, b = mp.read(str(tmp_path / "py.vtu")), mp.read(str(tmp_path / "cpp.vtu"))
    np.testing.assert_array_equal(a.points, b.points)
    np.testing.assert_array_equal(a.cells[0].data, b.cells[0].data)
    assert rep_py["steps"][0] == rep_cpp["steps"][0]


def test_sheets_closer_than_the_bound_stay_apart():
    points, tris = [], []
    for sheet, n in enumerate((24, 31)):
        g = np.linspace(0.0, 1.0, n + 1)
        x, y = (c.ravel() for c in np.meshgrid(g, g))
        a = (np.arange(n)[:, None] * (n + 1) + np.arange(n)).ravel()
        a += sum(len(p) for p in points)
        tris += [np.c_[a, a + 1, a + n + 2], np.c_[a, a + n + 2, a + n + 1]]
        z = 0.05 * np.sin(9.0 * x) * np.cos(8.0 * y) + 0.02 * sheet
        points.append(np.c_[x, y, z])
    mesh = mp.Mesh(np.vstack(points), [("triangle", np.vstack(tris))])
    out, report = mp.adapt_surface(mesh, hausd=0.06, return_report=True)
    assert report["num_rejected_by_intersection"] == 0
    assert not mp.find_intersections(out, return_report=True)[1]["clean"]
    out, report = mp.adapt_surface(
        mesh, hausd=0.06, avoid_intersections=True, return_report=True
    )
    assert report["num_rejected_by_intersection"] > 0
    assert mp.find_intersections(out, return_report=True)[1]["clean"]
