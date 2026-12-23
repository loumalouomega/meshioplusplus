"""Tests for the mesh cleanup operation (weld / prune / de-dup)."""

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import clean
from meshioplusplus._clean import _clean_py

from . import repair_meshes


@pytest.mark.parametrize("bad", [3, -1])
@pytest.mark.parametrize(
    "run", [clean, lambda mesh: _clean_py(mesh, True, 0.0, True, True, True)]
)
def test_cells_that_name_missing_points_are_refused(run, bad):
    mesh = meshioplusplus.Mesh(np.eye(3), [("triangle", np.array([[0, 1, bad]]))])
    with pytest.raises(ValueError, match="does not have"):
        run(mesh)


def test_weld_reduces_point_count():
    # node 3 coincides with node 0
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2], [3, 1, 2]]))])
    out, rep = clean(
        mesh,
        weld=True,
        atol=1e-9,
        remove_orphans=False,
        drop_degenerate=False,
        drop_duplicate_cells=False,
        return_report=True,
    )
    assert len(out.points) == 3
    assert rep["points_welded"] == 1
    # connectivity stays in range
    for cb in out.cells:
        assert cb.data.max() < len(out.points)


def test_remove_orphans():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [9, 9, 9]], float)  # node 3 orphan
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))])
    out, rep = clean(mesh, remove_orphans=True, return_report=True)
    assert len(out.points) == 3
    assert rep["points_removed_orphan"] == 1


def test_drop_degenerate_and_duplicate():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    mesh = meshioplusplus.Mesh(
        pts,
        [
            (
                "triangle",
                np.array(
                    [
                        [0, 1, 2],  # keep
                        [0, 1, 2],  # exact duplicate -> dropped
                        [0, 0, 1],  # repeated node -> degenerate
                    ]
                ),
            )
        ],
    )
    out, rep = clean(
        mesh, drop_degenerate=True, drop_duplicate_cells=True, return_report=True
    )
    assert rep["cells_dropped_duplicate"] == 1
    assert rep["cells_dropped_degenerate"] == 1
    assert len(out.cells[0].data) == 1
    for cb in out.cells:
        assert cb.data.max() < len(out.points)


def test_default_no_weld():
    # coincident nodes are NOT welded with the default options
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2], [3, 1, 2]]))])
    out, rep = clean(mesh, return_report=True)
    assert rep["points_welded"] == 0
    # both triangles kept (not identical without welding)
    assert len(out.cells[0].data) == 2


def test_cpp_matches_python():
    core = pytest.importorskip("meshioplusplus._core")
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0], [5, 5, 5]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2], [3, 1, 2]]))])
    res = core.clean(mesh, True, 1e-9, True, True, True)
    ref, _, _, rep = _clean_py(mesh, True, 1e-9, True, True, True)
    assert np.allclose(res["mesh"].points, ref.points)
    assert res["points_welded"] == rep["points_welded"]
    assert res["points_removed_orphan"] == rep["points_removed_orphan"]


def test_sets_remapped():
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [9, 9, 9]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))])
    mesh.point_sets = {"corner": np.array([0, 3])}  # node 3 is an orphan
    out = clean(mesh, remove_orphans=True)
    # orphan node dropped from the set; node 0 remapped to 0
    assert np.array_equal(out.point_sets["corner"], [0])


def test_roundtrip_write_read(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2], [3, 1, 2]]))])
    out = clean(mesh, weld=True, atol=1e-9)
    p = tmp_path / "c.vtu"
    meshioplusplus.write(p, out)
    back = meshioplusplus.read(p)
    assert len(back.points) == len(out.points)


def _twins(mesh, **options):
    """The core's and the reference's answer, which must be the same."""
    pytest.importorskip("meshioplusplus._core")
    out, report = clean(mesh, return_report=True, **options)
    given = dict(
        weld=False,
        atol=1e-8,
        remove_orphans=True,
        drop_degenerate=True,
        drop_duplicate_cells=True,
    )
    ref, _, _, ref_report = _clean_py(mesh, **{**given, **options})
    assert np.array_equal(out.points, ref.points)
    assert [c.type for c in out.cells] == [c.type for c in ref.cells]
    for a, b in zip(out.cells, ref.cells):
        assert np.array_equal(a.data, b.data)
    for name in ref.point_data:
        np.testing.assert_allclose(out.point_data[name], ref.point_data[name])
    for key in ref_report:
        assert report[key] == pytest.approx(ref_report[key]), key
    return out, report


def test_a_relative_tolerance_welds_jitter():
    soup = repair_meshes.jittered_soup()
    out, report = _twins(soup, weld=True, rtol=1e-9)
    assert len(out.points) == 8 and report["points_welded"] == 28
    out, report = _twins(soup, weld=True, rtol=1e-12)
    assert len(out.points) > 8
    with pytest.raises(ValueError):
        clean(soup, weld=True, rtol=-1.0)


def test_degenerate_area_drops_thin_cells():
    mesh = repair_meshes.needle_and_cap()
    assert len(_twins(mesh)[0].cells[0].data) == 7
    pytest.importorskip("meshioplusplus._core")
    out, report = clean(mesh, degenerate_area=0.001, return_report=True)
    assert report["cells_dropped_degenerate"] == 1
    assert len(out.cells[0].data) == 6
    with pytest.raises(ValueError):
        clean(mesh, degenerate_area=-1.0)


def test_the_mean_of_welded_point_data():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0], [1, 1, 0]], float)
    mesh = meshioplusplus.Mesh(
        points,
        [("triangle", np.array([[0, 1, 2], [4, 3, 1]]))],
        point_data={"t": np.array([1.0, 0, 0, 3.0, 0]), "id": np.arange(5)},
    )
    out, _ = _twins(mesh, weld=True, point_data_merge="mean")
    assert out.point_data["t"][0] == 2.0
    assert out.point_data["id"][0] == 0  # integers keep the first point's
    assert _twins(mesh, weld=True)[0].point_data["t"][0] == 1.0
    with pytest.raises(ValueError, match="mean"):
        clean(mesh, point_data_merge="median")
