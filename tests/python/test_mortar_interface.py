"""Mortar coupling of non-matching surfaces (roadmap 15.11)."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "mortar_interface"), reason="needs the C++ core"
)


def _dense(matrix):
    if hasattr(matrix, "toarray"):
        return matrix.toarray()
    indptr, indices, values, shape = matrix
    out = np.zeros(shape)
    rows = np.repeat(np.arange(shape[0]), np.diff(indptr))
    out[rows, indices] = values
    return out


def _annulus(nr, nt, angle, triangles):
    """A flat ring of ``nt`` sectors turned by ``angle``, on straight edges."""
    r = np.linspace(0.5, 1.0, nr + 1)
    # Each ring a polygon: points on the straight edges of a 12-gon, so that
    # both sides cover the same area.
    t = np.arange(nt) * 2 * np.pi / nt + angle
    sector = np.pi / 6
    s = (t % sector) - sector / 2
    radius = np.cos(sector / 2) / np.cos(s)
    x = np.einsum("i,j->ij", r, radius * np.cos(t)).ravel()
    y = np.einsum("i,j->ij", r, radius * np.sin(t)).ravel()
    quads = [
        [
            i * nt + j,
            i * nt + (j + 1) % nt,
            (i + 1) * nt + (j + 1) % nt,
            (i + 1) * nt + j,
        ]
        for i in range(nr)
        for j in range(nt)
    ]
    mesh = mp.Mesh(np.column_stack([x, y, 0 * x]), [("quad", np.array(quads)[:, ::-1])])
    return mp.convert_cells(mesh, mode="simplexify") if triangles else mesh


@pytest.mark.parametrize("basis", ["dual", "standard"])
def test_a_flat_interface_is_exact(basis):
    slave = _annulus(3, 24, 0.0, False)
    master = _annulus(5, 36, 0.0, True)
    r = mp.mortar_interface(slave, master, basis=basis, sparse=False)
    assert r["overlap_area"] == pytest.approx(r["slave_area"], rel=1e-12)
    d, m = _dense(r["d"]), _dense(r["m"])
    p = _dense(r["p"]) if basis == "dual" else np.linalg.solve(m, d)
    linear = lambda q: 1 + 2 * q[:, 0] - 3 * q[:, 1]  # noqa: E731
    np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-12)
    np.testing.assert_allclose(
        p @ linear(master.points), linear(slave.points), atol=1e-12
    )
    rng = np.random.default_rng(0)
    u = rng.normal(size=len(master.points))
    whole = mp.mortar_interface(master, master, basis="standard", sparse=False)
    integral = _dense(whole["m"]).sum(axis=0) @ u
    assert m.sum(axis=0) @ (p @ u) == pytest.approx(integral, abs=1e-12)
    for key in ("d", "m"):
        indptr, indices, _, _ = r[key]
        for a, b in zip(indptr[:-1], indptr[1:]):
            assert np.all(np.diff(indices[a:b]) > 0)
    if basis == "dual":
        np.testing.assert_array_equal(m, np.diag(np.diag(m)))


def _cylinder(nt, nz, angle, triangles):
    t = np.arange(nt) * 2 * np.pi / nt + angle
    z = np.linspace(0, 1, nz + 1)
    pts = [(np.cos(a), np.sin(a), b) for b in z for a in t]
    quads = [
        [
            i * nt + j,
            i * nt + (j + 1) % nt,
            (i + 1) * nt + (j + 1) % nt,
            (i + 1) * nt + j,
        ]
        for i in range(nz)
        for j in range(nt)
    ]
    mesh = mp.Mesh(np.array(pts), [("quad", np.array(quads))])
    return mp.convert_cells(mesh, mode="simplexify") if triangles else mesh


def test_a_turned_cylinder_converges_at_second_order():
    """A 37 degree rotated sliding interface, coarse quads against fine triangles."""
    errors = []
    for k in (1, 2):
        slave = _cylinder(24 * k, 4 * k, 0.0, False)
        master = _cylinder(60 * k, 10 * k, np.radians(37), True)
        r = mp.mortar_interface(slave, master, sparse=False)
        p = _dense(r["p"])
        assert r["num_uncovered"] == 0
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-13)
        errors.append(np.abs(p @ master.points - slave.points).max())
    assert errors[0] < 0.02 and errors[0] / errors[1] > 3.3


def test_quadrature_and_partial_cover():
    slave = mp.rectangle(dims=(4, 4))
    master = mp.convert_cells(
        mp.rectangle(dims=(5, 5), size=(0.6, 1)), mode="simplexify"
    )
    r = mp.mortar_interface(slave, master, return_quadrature=True, sparse=False)
    assert r["overlap_area"] == pytest.approx(0.6)
    assert r["num_partial"] > 0 and r["num_uncovered"] > 0
    cloud = r["quadrature"]
    assert cloud.point_data["mortar:weight"].sum() == pytest.approx(0.6)
    assert cloud.points[:, 0].max() < 0.6
    rows = _dense(r["p"]).sum(axis=1)
    np.testing.assert_allclose(rows[rows != 0], 1, atol=1e-12)
    assert (rows == 0).sum() == r["num_uncovered"]


def test_scipy_and_refusals():
    slave, master = mp.rectangle(dims=(2, 2)), mp.rectangle(dims=(3, 3))
    pytest.importorskip("scipy")
    r = mp.mortar_interface(slave, master)
    np.testing.assert_allclose(r["p"] @ master.points, slave.points, atol=1e-13)
    with pytest.raises(ValueError, match="nowhere"):
        mp.mortar_interface(slave, master, slave_region="nowhere")
    with pytest.raises(ValueError):
        mp.mortar_interface(slave, master, basis="triple")


def test_command(tmp_path, capsys):
    a, b = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mp.write(a, mp.rectangle(dims=(2, 2)))
    mp.write(b, mp.rectangle(dims=(3, 3)))
    npz, cloud = str(tmp_path / "p.npz"), str(tmp_path / "q.vtu")
    args = ["mortar-interface", a, b, npz, "--quadrature", cloud, "--json"]
    assert not mp._cli.main(args)
    report = json.loads(capsys.readouterr().out)
    with np.load(npz) as data:
        assert tuple(data["p_shape"]) == (9, 16)
    assert len(mp.read(cloud).points) == report["num_quadrature"]
