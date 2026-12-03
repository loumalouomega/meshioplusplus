"""Tests for ASTM E2807 E57 terrestrial LiDAR point clouds (.e57)."""

import numpy as np
import pytest

import meshioplusplus as mio


def test_e57_round_trip_intensity_rgb(tmp_path):
    """Single-scan E57 round-trips coordinates, intensity and RGB."""
    pytest.importorskip("pye57")
    pts = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.5], [0.0, 1.0, 1.0], [1.0, 1.0, 1.5]],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [("vertex", np.arange(4, dtype=np.int64).reshape(-1, 1))],
        point_data={
            "intensity": np.array([0.1, 0.4, 0.7, 1.0], dtype=np.float64),
            "red": np.array([10, 20, 30, 40], dtype=np.uint16),
            "green": np.array([50, 60, 70, 80], dtype=np.uint16),
            "blue": np.array([90, 100, 110, 120], dtype=np.uint16),
        },
    )
    path = tmp_path / "scan.e57"
    mio.write(path, mesh)
    back = mio.read(path)
    assert len(back.cells) == 1 and back.cells[0].type == "vertex"
    assert back.field_data["e57:scan_count"][0] == 1
    np.testing.assert_allclose(back.points, pts, atol=1e-6)
    np.testing.assert_allclose(back.point_data["intensity"], [0.1, 0.4, 0.7, 1.0])
    np.testing.assert_array_equal(back.point_data["red"], [10, 20, 30, 40])
    np.testing.assert_array_equal(back.point_data["green"], [50, 60, 70, 80])
    np.testing.assert_array_equal(back.point_data["blue"], [90, 100, 110, 120])


def test_e57_multi_scan_pose_and_register_rigid(tmp_path):
    """Multi-scan E57 preserves per-scan vertex blocks, pose, scan=, and feeds register_rigid."""
    pye57 = pytest.importorskip("pye57")
    rng = np.random.default_rng(42)
    base = rng.uniform(0.0, 2.0, size=(40, 3))
    path = tmp_path / "two_scans.e57"
    e57 = pye57.E57(str(path), mode="w")
    try:
        e57.write_scan_raw(
            {
                "cartesianX": base[:, 0],
                "cartesianY": base[:, 1],
                "cartesianZ": base[:, 2],
            },
            name="scan0",
        )
        e57.write_scan_raw(
            {
                "cartesianX": base[:, 0],
                "cartesianY": base[:, 1],
                "cartesianZ": base[:, 2],
            },
            name="scan1",
            translation=np.array([0.25, -0.1, 0.05]),
        )
    finally:
        e57.close()

    both = mio.read(path)
    assert both.field_data["e57:scan_count"][0] == 2
    assert len(both.cells) == 2
    assert len(both.points) == 80

    s0 = mio.e57.read(path, scan=0)
    s1 = mio.e57.read(path, scan=1, apply_pose=True)
    s1_raw = mio.e57.read(path, scan=1, apply_pose=False)
    np.testing.assert_allclose(
        s1.points - s0.points,
        np.broadcast_to([0.25, -0.1, 0.05], s0.points.shape),
        atol=1e-6,
    )
    np.testing.assert_allclose(s1_raw.points, s0.points, atol=1e-6)

    # Roadmap 2.4.6 Done-when: register_rigid runs on two E57 scans.
    _mat, rep = mio.register_rigid(s1, s0, method="point_to_point")
    assert rep["rms"] < 1e-3
