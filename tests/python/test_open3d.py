"""The Open3D bridge (roadmap 4.3): the payloads anywhere, the rest where Open3D is."""

import gc

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _open3d
from meshioplusplus._interop import InteropError


def _surface():
    return Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]]),
        [("triangle", np.array([[0, 1, 2], [0, 2, 3]]))],
        point_data={
            "T": np.arange(4.0),
            "Normals": np.tile([0.0, 0.0, 1.0], (4, 1)),
            "scan_rgb": np.linspace(0, 1, 12).reshape(4, 3),
        },
        cell_data={"id": [np.array([5, 6])]},
        regions=[Region("low", "point", [0, 1]), Region("one", "cell", [1])],
    )


def _address(array):
    return array.__array_interface__["data"][0]


# --------------------------------------------------------------------------- #
# the payloads: numpy alone                                                   #
# --------------------------------------------------------------------------- #
def test_names_open3d_reads():
    data = _open3d._named_attributes(_surface().point_data)
    assert set(data) == {"T", "Normals", "scan_rgb", "normals", "colors"}
    assert data["normals"] is data["Normals"]
    # a scalar with a colour's name is not one, and three columns are not either
    data = _open3d._named_attributes({"color": np.zeros(3), "v": np.zeros((3, 3))})
    assert set(data) == {"color", "v"}


def test_points_payload_drops_cells_and_shares():
    mesh = _surface()
    points, data, masks, notes = _open3d._to_points_payload(mesh, zero_copy_only=True)
    assert points is np.asarray(mesh.points)
    assert set(data) == {"T", "Normals", "scan_rgb"}
    assert list(masks) == [("point", "low")]
    assert any("cells and cell_data" in note for note in notes)


def test_tetra_payload_splits_volume_cells():
    mesh = meshioplusplus.convert_cells(meshioplusplus.box((2, 1, 1)), "elevate")
    points, tetra, notes = _open3d._to_tetra_payload(mesh)
    assert tetra.shape == (12, 4)
    a, b, c, d = (points[tetra[:, k]] for k in range(4))
    volume = np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6
    assert volume.sum() == pytest.approx(1.0) and (volume > 0).all()
    assert "linearized" in notes[0] and "split" in notes[1]
    with pytest.raises(ValueError, match="no volume cells"):
        _open3d._to_tetra_payload(_surface())


def test_unknown_kind_is_refused_before_the_import():
    with pytest.raises(ValueError, match="auto, triangles, points, tetra"):
        meshioplusplus.to_open3d(_surface(), kind="mesh")


def test_missing_open3d_names_the_extra():
    if meshioplusplus.has_open3d():
        pytest.skip("Open3D is installed")
    with pytest.raises(ImportError, match=r"meshioplusplus\[open3d\]"):
        meshioplusplus.to_open3d(_surface())


# --------------------------------------------------------------------------- #
# gated                                                                       #
# --------------------------------------------------------------------------- #
def test_surface_round_trip_shares_every_buffer():
    pytest.importorskip("open3d")
    mesh = _surface()
    out = meshioplusplus.to_open3d(mesh, zero_copy_only=True)
    assert _address(out.vertex["positions"].numpy()) == _address(mesh.points)
    assert _address(out.triangle["indices"].numpy()) == _address(mesh.cells[0].data)
    assert _address(out.vertex["T"].numpy()) == _address(mesh.point_data["T"])
    legacy = out.to_legacy()
    assert legacy.has_vertex_colors() and legacy.has_vertex_normals()

    back = meshioplusplus.from_open3d(out)
    np.testing.assert_array_equal(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    assert set(back.point_data) == {"T", "Normals", "scan_rgb"}
    np.testing.assert_array_equal(back.cell_data["id"][0], [5, 6])
    assert {(r.kind, r.name, tuple(r.entries)) for r in back.regions} == {
        ("point", "low", (0, 1)),
        ("cell", "one", (1,)),
    }


def test_the_tensors_outlive_the_mesh():
    pytest.importorskip("open3d")

    def make():
        mesh = meshioplusplus.icosa_sphere(1.0, 3)
        return meshioplusplus.to_open3d(mesh), np.array(mesh.points)

    out, points = make()
    gc.collect()
    np.testing.assert_array_equal(out.vertex["positions"].numpy(), points)


def test_points_and_auto():
    o3d = pytest.importorskip("open3d")
    cloud = Mesh(np.random.default_rng(0).random((20, 3)), [])
    cloud.point_data["w"] = np.arange(20.0)
    out = meshioplusplus.to_open3d(cloud)
    assert isinstance(out, o3d.t.geometry.PointCloud)
    back = meshioplusplus.from_open3d(out)
    np.testing.assert_array_equal(back.points, cloud.points)
    np.testing.assert_array_equal(back.point_data["w"], cloud.point_data["w"])
    solid = meshioplusplus.box((2, 2, 2))
    assert isinstance(meshioplusplus.to_open3d(solid), o3d.t.geometry.TriangleMesh)


def test_tetra_mesh():
    o3d = pytest.importorskip("open3d")
    mesh = meshioplusplus.box((1, 1, 1), cell_type="tetra")
    out = meshioplusplus.to_open3d(mesh, kind="tetra")
    assert isinstance(out, o3d.geometry.TetraMesh)
    back = meshioplusplus.from_open3d(out)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    with pytest.raises(InteropError, match="copies"):
        meshioplusplus.to_open3d(mesh, kind="tetra", zero_copy_only=True)


def test_legacy_geometries():
    o3d = pytest.importorskip("open3d")
    sphere = o3d.geometry.TriangleMesh.create_sphere(1.0)
    sphere.compute_vertex_normals()
    mesh = meshioplusplus.from_open3d(sphere)
    assert len(mesh.points) == len(sphere.vertices)
    assert mesh.points.dtype == np.float64
    assert "normals" in mesh.point_data
    lines = o3d.geometry.LineSet.create_from_triangle_mesh(sphere)
    assert meshioplusplus.from_open3d(lines).cells[0].type == "line"
    cloud = o3d.geometry.PointCloud(sphere.vertices)
    assert len(meshioplusplus.from_open3d(cloud).points) == len(sphere.vertices)
    with pytest.raises(TypeError, match="not str"):
        meshioplusplus.from_open3d("sphere")


def test_the_reserved_names_are_not_overwritten():
    pytest.importorskip("open3d")
    mesh = _surface()
    mesh.point_data["positions"] = np.zeros((4, 3))
    out = meshioplusplus.to_open3d(mesh)
    np.testing.assert_array_equal(out.vertex["positions"].numpy(), mesh.points)
