"""Discrete exterior calculus and the Hodge decomposition (roadmap 15.12)."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "dec_operators"), reason="needs the C++ core"
)
sp = pytest.importorskip("scipy.sparse")


def _tets(n=3):
    mesh = mp.convert_cells(mp.box(dims=(n, n, n)), mode="simplexify")
    p = mesh.points.copy()
    inner = np.all((p > 1e-9) & (p < 1 - 1e-9), axis=1)
    rng = np.random.default_rng(1)
    p[inner] += rng.uniform(-0.15, 0.15, (inner.sum(), 3)) / n
    return mp.Mesh(p, mesh.cells)


def _tris(n=8):
    return mp.convert_cells(mp.rectangle(dims=(n, n)), mode="simplexify")


def test_the_complex_is_exact():
    dec = mp.dec_operators(_tets())
    for product in (dec["d1"] @ dec["d0"], dec["d2"] @ dec["d1"]):
        assert np.abs(product.data).max(initial=0) == 0
    assert dec["dim"] == 3
    v, e, f = dec["d0"].shape[1], len(dec["edges"]), len(dec["faces"])
    assert v - e + f - dec["d2"].shape[0] == 1  # Euler, a ball
    assert np.all(dec["edges"][:, 0] < dec["edges"][:, 1])


@pytest.mark.parametrize("make", [_tets, _tris])
def test_the_cotan_star_gives_the_laplacian(make):
    mesh = make()
    dec = mp.dec_operators(mesh)
    ours = dec["d0"].T @ sp.diags(dec["star1"]) @ dec["d0"]
    if dec["dim"] == 2:
        theirs = mp.mesh_operator(mesh, "laplacian")
        assert abs(ours - theirs).max() < 1e-12
    np.testing.assert_allclose(ours @ np.ones(ours.shape[0]), 0, atol=1e-12)
    x = mesh.points[:, 0]
    assert x @ (ours @ x) == pytest.approx(1.0)  # int |grad x|^2 over the unit box


@pytest.mark.parametrize("star", mp._dec_operators.DEC_STARS)
def test_stars_measure_the_mesh(star):
    dec = mp.dec_operators(_tris(), star=star)
    assert dec["star0"].sum() == pytest.approx(1.0)
    assert (1 / dec["star2"]).sum() == pytest.approx(1.0)
    assert len(dec["star3"]) == 0 and dec["d2"].shape[0] == 0
    clamped = mp.dec_operators(_tris(), star=star, positive=True)
    assert clamped["star1"].min() > 0


def test_hodge_separates_planted_parts():
    n = 24
    mesh = _tris(n)
    x, y = np.pi * mesh.points[:, 0], np.pi * mesh.points[:, 1]
    mesh.point_data["U"] = np.column_stack(
        [np.cos(x) * np.sin(y), np.sin(x) * np.cos(y)]
    )  # a gradient
    _, gradient = mp.helmholtz_hodge(mesh, "U", return_report=True)
    assert gradient["energy_exact"] / gradient["energy"] > 0.99
    mesh.point_data["U"] = np.column_stack(
        [np.sin(x) * np.cos(y), -np.cos(x) * np.sin(y)]
    )  # a rotated one, tangent to the boundary
    out, curl = mp.helmholtz_hodge(mesh, "U", return_report=True)
    assert curl["energy_coexact"] / curl["energy"] > 0.99
    parts = sum(curl[f"energy_{k}"] for k in ("exact", "coexact", "harmonic"))
    assert parts == pytest.approx(curl["energy"], rel=1e-10)
    assert out.cell_data["U:coexact"][0].shape == (2 * n * n, 3)
    assert {"U:potential", "U:divergence"} <= set(out.point_data)
    assert {"U:stream", "U:curl"} <= set(out.cell_data)


def test_hodge_of_a_form():
    mesh = _tets()
    dec = mp.dec_operators(mesh)
    rng = np.random.default_rng(4)
    phi = rng.normal(size=len(mesh.points))
    mesh.field_data["w"] = dec["d0"] @ phi
    out, report = mp.helmholtz_hodge(mesh, "w", location="field", return_report=True)
    np.testing.assert_allclose(
        out.field_data["w:exact"], mesh.field_data["w"], atol=1e-9
    )
    back = out.point_data["w:potential"]
    np.testing.assert_allclose(back - back[0], phi - phi[0], atol=1e-9)
    assert report["energy_exact"] == pytest.approx(report["energy"])


def test_refusals():
    quads = mp.rectangle(dims=(2, 2))
    with pytest.raises(ValueError):
        mp.dec_operators(quads)
    with pytest.raises(ValueError):
        mp.dec_operators(_tris(), star="flat")
    with pytest.raises(ValueError, match="nope"):
        mp.helmholtz_hodge(_tris(), "nope")


def test_commands_and_pipeline(tmp_path, capsys):
    mesh = _tris(4)
    mesh.point_data["U"] = mesh.points[:, :2] ** 2
    src, dst = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mp.write(src, mesh)
    npz = str(tmp_path / "dec.npz")
    assert not mp._cli.main(["dec-operators", src, npz, "--json"])
    report = json.loads(capsys.readouterr().out)
    with np.load(npz) as data:
        assert tuple(data["d0_shape"]) == (report["num_edges"], 25)
        assert len(data["star1"]) == report["num_edges"]
    assert not mp._cli.main(["helmholtz-hodge", src, dst, "--array", "U", "--json"])
    assert json.loads(capsys.readouterr().out)["energy"] > 0
    assert "U:potential" in mp.read(dst).point_data
    doc = {
        "Version": 1,
        "Input": {"Path": src},
        "Operations": [{"Op": "HelmholtzHodge", "Array": "U"}],
        "Output": {"Path": dst},
    }
    py = mp.run_pipeline(doc)
    if getattr(_core, "__has_json__", False):
        assert _core.run_pipeline_json(json.dumps(doc))["steps"][0] == py["steps"][0]
