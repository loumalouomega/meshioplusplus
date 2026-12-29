"""Deformation by a cage (roadmap 17.3.2): mean value coordinates carry an affine
map exactly, Green coordinates a similarity, any cell type rides along, points
outside, refusals, and the pipeline step in both engines."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "deform_cage"), reason="needs the C++ core"
)


def _cage(scale=1.0):
    """The skin of the cube [-scale, scale]^3 as 12 triangles wound outward."""
    pts = np.array(
        [[x, y, z] for z in (-1, 1) for y in (-1, 1) for x in (-1, 1)], float
    )
    tri = [[0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4]]
    tri += [[2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6], [1, 3, 5], [3, 7, 5]]
    return mp.Mesh(scale * pts, [("triangle", np.array(tri))])


def _moved(cage, points):
    return mp.Mesh(points, cage.cells)


def _hexes():
    grid = mp.box((3, 3, 3), origin=(-0.5, -0.5, -0.5))
    grid.point_data["id"] = np.arange(len(grid.points))
    return grid


def test_mean_value_carries_an_affine_map():
    cage, grid = _cage(), _hexes()
    a = np.array([[1.2, 0.3, 0.0], [-0.2, 0.9, 0.4], [0.1, 0.0, 1.5]])
    b = np.array([4.0, -2.0, 1.0])
    out, report = mp.deform_cage(
        grid, cage, _moved(cage, cage.points @ a.T + b), return_report=True
    )
    np.testing.assert_allclose(out.points, grid.points @ a.T + b, atol=1e-12)
    np.testing.assert_array_equal(out.cells[0].data, grid.cells[0].data)
    np.testing.assert_array_equal(out.point_data["id"], grid.point_data["id"])
    assert report["num_nodes_moved"] == len(grid.points)
    assert report["num_outside"] == 0 and report["num_inverted"] == 0


def test_green_carries_a_similarity_and_turns_shapes():
    cage, grid = _cage(), _hexes()
    c, s = np.cos(0.7), np.sin(0.7)
    turn = 1.3 * np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    out = mp.deform_cage(
        grid, cage, _moved(cage, cage.points @ turn.T + 1.0), coordinates="green"
    )
    np.testing.assert_allclose(out.points, grid.points @ turn.T + 1.0, atol=1e-12)
    # A stretched cage is not a similarity: the two kinds part.
    stretched = _moved(cage, cage.points * [2.0, 1.0, 1.0])
    mean = mp.deform_cage(grid, cage, stretched)
    green = mp.deform_cage(grid, cage, stretched, coordinates="green")
    np.testing.assert_allclose(mean.points, grid.points * [2.0, 1.0, 1.0], atol=1e-12)
    assert np.abs(mean.points - green.points).max() > 1e-3


def test_points_outside():
    cage = _cage()
    cloud = mp.Mesh(np.array([[0.0, 0, 0], [3.0, 0, 0]]), [("vertex", [[0], [1]])])
    moved = _moved(cage, cage.points + [0.5, 0.0, 0.0])
    out, report = mp.deform_cage(cloud, cage, moved, return_report=True)
    np.testing.assert_allclose(out.points, cloud.points + [0.5, 0, 0], atol=1e-12)
    assert report["num_outside"] == 1
    with pytest.raises(ValueError, match="outside"):
        mp.deform_cage(cloud, cage, moved, coordinates="green")


def test_refusals():
    cage, grid = _cage(), _hexes()
    with pytest.raises(ValueError, match="harmonic"):
        mp.deform_cage(grid, cage, cage, coordinates="harmonic")
    open_cage = mp.Mesh(cage.points, [("triangle", cage.cells[0].data[:-1])])
    with pytest.raises(ValueError):
        mp.deform_cage(grid, open_cage, open_cage)
    with pytest.raises(ValueError):
        mp.deform_cage(grid, cage, open_cage)
    with pytest.raises(ValueError):
        mp.deform_cage(grid, grid, grid)


def test_pipeline_step_in_both_engines(tmp_path):
    cage, grid = _cage(), _hexes()
    paths = {k: str(tmp_path / f"{k}.vtu") for k in ("in", "cage", "moved")}
    bent = cage.points.copy()
    bent[4:, 0] += 0.5
    mp.write(paths["in"], grid, compression=None)  # the build may have no zlib
    mp.write(paths["cage"], cage, compression=None)
    mp.write(paths["moved"], _moved(cage, bent), compression=None)
    doc = {
        "Version": 1,
        "Input": {"Path": paths["in"]},
        "Operations": [
            {
                "Op": "DeformCage",
                "Cage": paths["cage"],
                "CageDeformed": paths["moved"],
                "Coordinates": "green",
            }
        ],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    rep_py = mp.run_pipeline(doc)
    py = mp.read(str(tmp_path / "py.vtu"))
    want = mp.deform_cage(grid, cage, _moved(cage, bent), coordinates="green")
    np.testing.assert_array_equal(py.points, want.points)
    with pytest.raises(ValueError, match="Cage"):
        mp.apply_operations(grid, [{"Op": "DeformCage", "Cage": paths["cage"]}])
    if not getattr(_core, "__has_json__", False):
        pytest.skip("core built without the JSON pipeline")
    doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    rep_cpp = _core.run_pipeline_json(json.dumps(doc))
    cpp = mp.read(str(tmp_path / "cpp.vtu"))
    np.testing.assert_array_equal(cpp.points, py.points)
    assert rep_py["steps"][0] == rep_cpp["steps"][0]
