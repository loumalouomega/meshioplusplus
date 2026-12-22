"""The intrinsic Delaunay triangulation and the operators over it (roadmap
17.1)."""

import inspect
import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import intrinsic_delaunay, mesh_operator

FLAGGED = (
    mp.mesh_operator,
    mp.geodesic_distance,
    mp.laplacian_eigenmodes,
    mp.spectral_descriptors,
)


def _kite():
    """Two obtuse triangles across their long edge."""
    pts = np.array([[-1.0, 0, 0], [1, 0, 0], [0, 0.1, 0], [0, -0.1, 0]])
    return mp.Mesh(pts, [("triangle", np.array([[0, 1, 2], [1, 0, 3]]))])


def _cylinder(na=16, nz=60, height=2.0, lag=1):
    """A prism of ``na`` flat facets round the unit circle. Each facet's right
    edge is walked ``lag`` rows ahead of its left one: 1 gives near-square
    halves, more gives needles. The points are the same whatever ``lag`` is."""
    angle = 2 * np.pi * np.arange(na) / na
    pts = [
        np.column_stack([np.cos(angle), np.sin(angle), np.full(na, height * j / nz)])
        for j in range(nz + 1)
    ]
    tris = []
    for i in range(na):
        k = (i + 1) % na
        left = right = 0
        while left < nz or right < nz:
            if right < nz and (right < left + lag or left == nz):
                tris.append([left * na + i, right * na + k, (right + 1) * na + k])
                right += 1
            else:
                tris.append([left * na + i, right * na + k, (left + 1) * na + i])
                left += 1
    return mp.Mesh(np.concatenate(pts), [("triangle", np.array(tris))])


def test_one_flip_of_a_kite():
    k, m, report = intrinsic_delaunay(_kite(), sparse=False, return_report=True)
    assert report["num_flips"] == 1 and report["converged"]
    assert (report["num_interior_edges"], report["num_boundary_edges"]) == (1, 4)
    assert (report["num_negative_before"], report["num_negative_after"]) == (1, 0)
    # the angles opposite are pi - 2 atan(0.1), then 2 atan(0.1)
    assert report["min_cotan_weight_before"] == pytest.approx(-4.95)
    assert report["min_cotan_weight_after"] == pytest.approx(4.95)
    assert sorted(map(sorted, report["triangles"].tolist())) == [[0, 2, 3], [1, 2, 3]]
    np.testing.assert_allclose(
        np.sort(report["edge_lengths"], axis=1)[:, 0], 0.2, rtol=1e-14
    )
    assert k[3] == m[3] == (4, 4)
    assert m[2].sum() == pytest.approx(0.2)


def test_the_operators_on_a_needle_cylinder():
    scipy_sparse = pytest.importorskip("scipy.sparse")
    mesh = _cylinder(lag=20)
    before = mesh.points.copy()
    k, m, report = intrinsic_delaunay(mesh, return_report=True)
    assert scipy_sparse.issparse(k)
    assert report["num_negative_before"] > 0.2 * report["num_interior_edges"]
    assert report["num_negative_after"] == 0
    np.testing.assert_array_equal(mesh.points, before)
    # symmetric, constants in the kernel, semidefinite, and the area is kept
    assert abs(k - k.T).max() < 1e-12
    np.testing.assert_allclose(k @ np.ones(len(before)), 0.0, atol=1e-10)
    assert np.linalg.eigvalsh(k.toarray()).min() > -1e-9
    plain = mesh_operator(mesh, "mass_lumped").diagonal().sum()
    assert m.diagonal().sum() == pytest.approx(plain, rel=1e-12)
    # the same points, well triangulated, have the same Laplacian
    good = mesh_operator(_cylinder(lag=1), intrinsic_delaunay=True)
    assert abs(k - good).max() < 1e-9 * abs(good).max()
    # and the flag of mesh_operator is this matrix
    assert (mesh_operator(mesh, intrinsic_delaunay=True) != k).nnz == 0
    lumped = mesh_operator(mesh, "mass_lumped", intrinsic_delaunay=True)
    np.testing.assert_array_equal(lumped.diagonal(), m.diagonal())
    consistent = mesh_operator(mesh, "mass_consistent", intrinsic_delaunay=True)
    assert consistent.sum() == pytest.approx(plain, rel=1e-12)


def test_geodesic_distance_and_eigenmodes_recover():
    needle, good = _cylinder(lag=20), _cylinder(lag=1)
    source = 30 * 16

    def distance(mesh, **kw):
        out = mp.geodesic_distance(mesh, [source], **kw)
        np.testing.assert_array_equal(out.points, mesh.points)
        np.testing.assert_array_equal(out.cells[0].data, mesh.cells[0].data)
        return out.point_data["geodesic:distance"]

    reference = distance(good)
    off = np.abs(distance(needle) - reference).mean()
    on = np.abs(distance(needle, intrinsic_delaunay=True) - reference).mean()
    assert on < 0.01 and on < 0.1 * off

    def modes(mesh, **kw):
        return np.asarray(
            mp.laplacian_eigenmodes(mesh, 6, return_report=True, **kw)[1]["eigenvalues"]
        )

    np.testing.assert_allclose(
        modes(needle, intrinsic_delaunay=True), modes(good), rtol=1e-6, atol=1e-8
    )


def test_spectral_descriptors_flag_does_not_reuse_attached_modes():
    mesh = mp.laplacian_eigenmodes(_cylinder(lag=20), 8)
    _, plain = mp.spectral_descriptors(mesh, num_modes=8, return_report=True)
    out, flagged = mp.spectral_descriptors(
        mesh, num_modes=8, intrinsic_delaunay=True, return_report=True
    )
    assert plain["reused_eigenmodes"] and not flagged["reused_eigenmodes"]
    assert len(out.points) == len(mesh.points)


def test_a_delaunay_mesh_is_left_alone():
    mesh = mp.icosa_sphere(1.0, 2)
    k, _, report = intrinsic_delaunay(mesh, sparse=False, return_report=True)
    assert report["num_flips"] == 0 and report["num_boundary_edges"] == 0
    plain = mesh_operator(mesh, sparse=False)
    np.testing.assert_array_equal(k[1], plain[1])
    np.testing.assert_allclose(k[2], plain[2], rtol=1e-12, atol=1e-14)


def test_refusals_and_defaults():
    for function in FLAGGED:
        parameter = inspect.signature(function).parameters["intrinsic_delaunay"]
        assert parameter.default is False
    with pytest.raises(ValueError, match="gradient"):
        mesh_operator(_kite(), "gradient", intrinsic_delaunay=True)
    with pytest.raises(ValueError):
        intrinsic_delaunay(_kite(), max_flips=-1)
    tet = mp.Mesh(
        np.vstack([np.zeros(3), np.eye(3)]), [("tetra", np.array([[0, 1, 2, 3]]))]
    )
    with pytest.raises(ValueError):
        intrinsic_delaunay(tet)
    with pytest.raises(ValueError):
        mesh_operator(tet, intrinsic_delaunay=True)
    _, _, report = intrinsic_delaunay(
        _cylinder(lag=20), max_flips=5, return_report=True, sparse=False
    )
    assert report["warnings"][0] == "intrinsic_delaunay: stopped at the cap of 5 flips"
    assert report["num_flips"] == 5 and not report["converged"]


def test_cli_verb_flags_and_pipeline(tmp_path, capsys):
    from meshioplusplus._cli._main import main

    src, npz = str(tmp_path / "s.vtu"), str(tmp_path / "k.npz")
    mp.write(src, _cylinder(lag=20))
    assert main(["intrinsic-delaunay", src, npz, "--json"]) in (0, None)
    info = json.loads(capsys.readouterr().out)
    assert info["num_negative_before"] > 0 and info["num_negative_after"] == 0
    data = np.load(npz)
    assert data["triangles"].shape == data["edge_lengths"].shape
    k, _ = intrinsic_delaunay(mp.read(src), sparse=False)
    np.testing.assert_array_equal(data["laplacian_values"], k[2])
    assert tuple(data["laplacian_shape"]) == k[3]

    op = str(tmp_path / "op.npz")
    assert main(["mesh-operator", src, op, "--intrinsic-delaunay"]) in (0, None)
    np.testing.assert_array_equal(np.load(op)["values"], k[2])

    want = mp.geodesic_distance(mp.read(src), [0], intrinsic_delaunay=True)
    want = want.point_data["geodesic:distance"]
    dst = str(tmp_path / "d.vtu")
    argv = ["geodesic", src, dst, "--source", "0", "--intrinsic-delaunay"]
    assert main(argv) in (0, None)
    np.testing.assert_array_equal(mp.read(dst).point_data["geodesic:distance"], want)
    modes = ["eigenmodes", src, dst, "--num-modes", "3", "--intrinsic-delaunay"]
    assert main(modes) in (0, None)

    step = {"Op": "GeodesicDistance", "Sources": [0], "IntrinsicDelaunay": True}
    settings = {
        "Version": 1,
        "Input": {"Path": src},
        "Operations": [step],
        "Output": {"Path": dst},
    }
    mp.run_pipeline(settings)
    np.testing.assert_array_equal(mp.read(dst).point_data["geodesic:distance"], want)
