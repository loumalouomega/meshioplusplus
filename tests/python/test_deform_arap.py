"""As-rigid-as-possible deformation (roadmap 17.3.1): a rigid motion of the
handles moves the whole mesh rigidly, a bent bar keeps its section, handles from
an array, fixed regions, refusals, and the pipeline step in both engines."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "deform_arap"), reason="needs the C++ core"
)


def _rotation(axis, angle):
    x, y, z = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


def _bar(n=24):
    """An n x 4 x 4 bar of tetrahedra, x in [0, 6], y and z in [-1/2, 1/2]."""
    return mp.box((n, 4, 4), (6.0, 1.0, 1.0), (0.0, -0.5, -0.5), cell_type="tetra")


def _volume(mesh):
    total = 0.0
    for block in mesh.cells:
        if block.type == "tetra":
            p = mesh.points[block.data]
            total += np.linalg.det(p[:, 1:] - p[:, :1]).sum() / 6
    return total


def test_rigid_handles_move_the_mesh_rigidly():
    sphere = mp.icosa_sphere(subdivisions=2)
    turn = _rotation([1, 2, 3], 1.1)
    want = sphere.points @ turn.T + [3.0, -1.0, 2.0]
    ids = [0, 1, 2, 3, 10]
    out, report = mp.deform_arap(
        sphere,
        ids,
        want[ids],
        max_iterations=2000,
        tolerance=1e-10,
        return_report=True,
    )
    assert report["converged"] and report["num_handles"] == 5
    assert report["num_free"] == len(sphere.points) - 5
    assert report["energy"] < 1e-12
    np.testing.assert_allclose(out.points, want, atol=1e-5)
    np.testing.assert_array_equal(out.cells[0].data, sphere.cells[0].data)


def test_a_bent_bar_keeps_its_volume():
    bar = _bar()
    left = np.flatnonzero(bar.points[:, 0] < 0.1)
    right = np.flatnonzero(bar.points[:, 0] > 5.9)
    # The axis laid on a quarter circle of its own length: the right end turns
    # with it.
    centre = np.array([0.0, 6.0 / (np.pi / 2), 0.0])
    flat = bar.points[right] - [6.0, 0.0, 0.0] - centre
    goal = flat @ _rotation([0, 0, 1], np.pi / 2).T + centre
    out, report = mp.deform_arap(
        bar,
        right,
        goal,
        fixed_points=left,
        max_iterations=300,
        return_report=True,
    )
    assert report["num_inverted"] == 0
    assert report["num_fixed"] == len(left)
    np.testing.assert_array_equal(out.points[left], bar.points[left])
    np.testing.assert_allclose(out.points[right], goal, atol=1e-12)
    assert _volume(out) == pytest.approx(_volume(bar), rel=0.05)
    assert report["max_displacement"] == pytest.approx(
        np.linalg.norm(out.points - bar.points, axis=1).max()
    )


def test_handles_from_an_array_and_a_fixed_region():
    plate = mp.disk(1.0, 8, cell_type="triangle")
    moves = np.full((len(plate.points), 3), np.nan)
    rim = np.flatnonzero(np.linalg.norm(plate.points[:, :2], axis=1) > 0.999)
    centre = int(np.argmin(np.linalg.norm(plate.points[:, :2], axis=1)))
    moves[centre] = [0.0, 0.0, 0.4]
    points = np.column_stack([plate.points[:, :2], np.zeros(len(plate.points))])
    mesh = mp.Mesh(
        points, plate.cells, point_data={"move": moves}, point_sets={"rim": rim}
    )
    out, report = mp.deform_arap(
        mesh, handle_array="move", fixed_region="rim", return_report=True
    )
    assert (report["num_handles"], report["num_fixed"]) == (1, len(rim))
    np.testing.assert_array_equal(out.points[rim], points[rim])
    assert out.points[centre, 2] == 0.4
    # The same handle by number, and the original left alone.
    again = mp.deform_arap(
        mesh, [centre], [[*points[centre, :2], 0.4]], fixed_points=rim
    )
    np.testing.assert_array_equal(again.points, out.points)
    np.testing.assert_array_equal(mesh.points, points)
    # Both energies are zero for a rigid motion and differ for a bend.
    spokes = mp.deform_arap(
        mesh, handle_array="move", fixed_region="rim", spokes_and_rims=False
    )
    assert not np.array_equal(spokes.points, out.points)


def test_refusals():
    sphere = mp.icosa_sphere(subdivisions=1)
    with pytest.raises(ValueError, match="handle"):
        mp.deform_arap(sphere)
    with pytest.raises(ValueError, match="handle_positions must be"):
        mp.deform_arap(sphere, [0], np.zeros((1, 4)))
    with pytest.raises(ValueError):
        mp.deform_arap(sphere, [0, 1], np.zeros((1, 3)))
    with pytest.raises(ValueError):
        mp.deform_arap(sphere, [len(sphere.points)], [[0, 0, 0]])
    with pytest.raises(ValueError):
        mp.deform_arap(sphere, [0], [[np.nan, 0, 0]])
    with pytest.raises(ValueError, match="nowhere"):
        mp.deform_arap(sphere, [0], [[0, 0, 0]], fixed_region="nowhere")
    with pytest.raises(ValueError, match="missing"):
        mp.deform_arap(sphere, handle_array="missing")
    with pytest.raises(ValueError):
        mp.deform_arap(sphere, [0], [[0, 0, 0]], max_iterations=0)
    line = mp.Mesh(np.eye(3), [("line", np.array([[0, 1], [1, 2]]))])
    with pytest.raises(ValueError):
        mp.deform_arap(line, [0], [[0, 0, 0]])


def test_pipeline_step_in_both_engines(tmp_path):
    src = tmp_path / "s.vtu"
    sphere = mp.icosa_sphere(subdivisions=2)
    mp.write(str(src), sphere, compression=None)  # the build may have no zlib
    moved = (1.5 * sphere.points[0]).tolist()
    doc = {
        "Version": 1,
        "Input": {"Path": str(src)},
        "Operations": [
            {
                "Op": "DeformArap",
                "HandlePoints": [0],
                "HandlePositions": moved,
                "FixedPoints": [3, 4, 5],
                "MaxIterations": 10,
            }
        ],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    rep_py = mp.run_pipeline(doc)
    py = mp.read(str(tmp_path / "py.vtu"))
    assert rep_py["steps"][0]["NumHandles"] == 1.0
    want = mp.deform_arap(
        sphere, [0], [moved], fixed_points=[3, 4, 5], max_iterations=10
    )
    np.testing.assert_array_equal(py.points, want.points)
    if not getattr(_core, "__has_json__", False):
        pytest.skip("core built without the JSON pipeline")
    doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    rep_cpp = _core.run_pipeline_json(json.dumps(doc))
    cpp = mp.read(str(tmp_path / "cpp.vtu"))
    np.testing.assert_array_equal(cpp.points, py.points)
    assert rep_py["steps"][0] == rep_cpp["steps"][0]
