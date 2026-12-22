"""Tests for scikit-fem and xarray interop bridges (roadmap 4.10)."""

import numpy as np
import pytest

from meshioplusplus import _interop
from meshioplusplus._mesh import Mesh
from meshioplusplus._regions import Region


def _unit_tri_mesh():
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]])
    tris = np.array([[0, 1, 2], [1, 3, 2]], dtype=np.int64)
    return Mesh(
        pts,
        [("triangle", tris)],
        point_data={"u": np.array([1.0, 2.0, 3.0, 4.0]), "v": np.ones((4, 3))},
        cell_data={"mat": [np.array([10, 20], dtype=np.int32)]},
        regions=[Region("left", "cell", np.array([0], dtype=np.int64))],
    )


def _unit_hex_mesh():
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
    )
    hexes = np.array([[0, 1, 2, 3, 4, 5, 6, 7]], dtype=np.int64)
    return Mesh(pts, [("hexahedron", hexes)])


def _unit_tet_mesh():
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    tets = np.array([[0, 1, 2, 3]], dtype=np.int64)
    return Mesh(pts, [("tetra", tets)])


# --------------------------------------------------------------------------- #
# Ungated payload tests                                                       #
# --------------------------------------------------------------------------- #


def test_skfem_payload_triangle_and_hex():
    tri = _unit_tri_mesh()
    p = _interop._to_skfem_payload(tri)
    assert p["class_name"] == "MeshTri"
    assert p["p"].shape == (2, 4)
    assert p["t"].shape == (3, 2)
    assert list(p["subdomains"]) == ["left"]
    assert p["subdomains"]["left"].tolist() == [0]

    hx = _unit_hex_mesh()
    ph = _interop._to_skfem_payload(hx)
    assert ph["class_name"] == "MeshHex"
    assert ph["p"].shape == (3, 8)
    assert ph["t"].shape == (8, 1)
    assert ph["t"][:, 0].tolist() == [0, 4, 3, 1, 7, 5, 2, 6]


def test_skfem_payload_errors():
    multi = Mesh(
        np.zeros((4, 3)),
        [("triangle", np.array([[0, 1, 2]])), ("quad", np.array([[0, 1, 2, 3]]))],
    )
    with pytest.raises(_interop.InteropError, match="exactly one cell block"):
        _interop._to_skfem_payload(multi)

    bad_type = Mesh(np.zeros((2, 3)), [("line", np.array([[0, 1]]))])
    with pytest.raises(_interop.InteropError, match="does not support cell type"):
        _interop._to_skfem_payload(bad_type)


def test_xarray_payload_point_and_cell():
    m = _unit_tri_mesh()
    pp = _interop._to_xarray_payload(m, location="point")
    assert pp["dim"] == "point"
    assert pp["coords"]["points"][0] == ("point", "spatial_dim")
    assert pp["data_vars"]["u"][0] == ("point",)
    assert pp["data_vars"]["v"][0] == ("point", "component")
    assert np.array_equal(pp["data_vars"]["u"][1], m.point_data["u"])

    pc = _interop._to_xarray_payload(m, location="cell")
    assert pc["dim"] == "cell"
    assert pc["data_vars"]["mat"][0] == ("cell",)
    assert np.array_equal(pc["data_vars"]["mat"][1], m.cell_data["mat"][0])

    with pytest.raises(_interop.InteropError, match="location"):
        _interop._to_xarray_payload(m, location="invalid")


# --------------------------------------------------------------------------- #
# Gated live-library tests                                                    #
# --------------------------------------------------------------------------- #


def test_skfem_round_trip_and_stiffness():
    skfem = pytest.importorskip("skfem")
    tri = _unit_tri_mesh()
    sm = _interop.to_skfem(tri)
    assert isinstance(sm, skfem.MeshTri)
    assert sm.p.shape == (2, 4)
    assert sm.t.shape == (3, 2)
    assert "left" in sm.subdomains

    back = _interop.from_skfem(sm)
    assert back.cells[0].type == "triangle"
    assert np.allclose(back.points[:, :2], tri.points[:, :2])
    assert np.array_equal(back.cells[0].data, tri.cells[0].data)

    # Verify hex node permutation matches skfem.MeshHex1 coordinates.
    hx = _unit_hex_mesh()
    sh = _interop.to_skfem(hx)
    assert isinstance(sh, skfem.MeshHex)
    ref_hex = skfem.MeshHex()
    assert np.allclose(
        sh.p.T[sh.t[:, 0]],
        ref_hex.p.T[ref_hex.t[:, 0]],
    )
    hx_back = _interop.from_skfem(sh)
    assert np.array_equal(hx_back.cells[0].data, hx.cells[0].data)

    # Verify tet conversion produces a valid skfem.MeshTet.
    tet = _unit_tet_mesh()
    st = _interop.to_skfem(tet)
    assert isinstance(st, skfem.MeshTet)
    assert st.t.shape == (4, 1)


def test_xarray_round_trip():
    xr = pytest.importorskip("xarray")
    m = _unit_tri_mesh()
    ds = _interop.to_xarray(m, location="point")
    assert isinstance(ds, xr.Dataset)
    assert np.array_equal(ds["u"].values, m.point_data["u"])
    assert np.array_equal(ds["v"].values, m.point_data["v"])
    assert np.array_equal(ds.coords["points"].values, m.points)

    dsc = _interop.to_xarray(m, location="cell")
    assert np.array_equal(dsc["mat"].values, m.cell_data["mat"][0])
