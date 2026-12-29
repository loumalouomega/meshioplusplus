"""Metrics from a field's recovered Hessian (roadmap 15.10.2): a quadratic field
is exact, a shock layer asks for thin cells along it, and MMG follows."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "error_metric"), reason="needs the C++ core"
)


def _box(n, jitter=0.2):
    mesh = mp.convert_cells(mp.box(dims=(n, n, n)), mode="simplexify")
    p = mesh.points.copy()
    inner = np.all((p > 1e-9) & (p < 1 - 1e-9), axis=1)
    rng = np.random.default_rng(5)
    p[inner] += rng.uniform(-jitter, jitter, (inner.sum(), 3)) / n
    return mp.Mesh(p, mesh.cells)


def _tensors(metric):
    m = np.empty((len(metric), 3, 3))
    for k, (i, j) in enumerate(((0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2))):
        m[:, i, j] = m[:, j, i] = metric[:, k]
    return m


def test_a_quadratic_field_gives_its_hessian_everywhere():
    mesh = _box(4)
    x, y, z = mesh.points.T
    mesh.point_data["u"] = x**2 - 2 * x * y + 3 * z**2
    out, report = mp.error_metric(mesh, "u", 1000, return_report=True)
    m = _tensors(out.point_data["metric"])
    w, v = np.linalg.eigh([[2.0, -2, 0], [-2, 0, 0], [0, 0, 6]])
    h = v @ np.diag(np.abs(w)) @ v.T
    scale = m[:, 2, 2] / h[2, 2]
    np.testing.assert_allclose(m, scale[:, None, None] * h, rtol=1e-8, atol=1e-7)
    assert np.ptp(scale) < 1e-7 * scale[0]
    assert report["complexity"] == pytest.approx(1000, rel=1e-8)
    assert report["num_unrecovered"] == 0


def _shock(n=16):
    mesh = _box(n, jitter=0.0)
    mesh.point_data["u"] = np.tanh((mesh.points[:, 0] - 0.5) / 0.1)
    return mesh


def test_a_shock_layer_is_anisotropic():
    mesh = _shock()
    out, report = mp.error_metric(
        mesh, "u", 5000, hmin=1e-3, hmax=0.3, return_report=True
    )
    size = np.linalg.eigvalsh(_tensors(out.point_data["metric"])) ** -0.5
    yz = mesh.points[:, 1:]  # a one-sided patch is less sharp: inside only
    near = np.all((yz > 1e-9) & (yz < 1 - 1e-9), axis=1) & (
        np.abs(np.abs(mesh.points[:, 0] - 0.5) - 0.0625) < 1e-9
    )
    assert (size[near, 0] / size[near, 2]).min() > 100
    assert report["max_anisotropy"] > 10
    assert size.min() >= 1e-3 * (1 - 1e-9) and size.max() <= 0.3 * (1 + 1e-9)


def test_planar_meshes_get_three_components():
    mesh = mp.convert_cells(mp.rectangle(dims=(8, 8)), mode="simplexify")
    mesh.point_data["u"] = mesh.points[:, 0] ** 2 + mesh.points[:, 1] ** 2
    out = mp.error_metric(mesh, "u", 200)
    m = out.point_data["metric"]
    assert m.shape == (len(mesh.points), 3)
    np.testing.assert_allclose(m[:, 0], m[:, 2], rtol=1e-8)
    np.testing.assert_allclose(m[:, 1], 0, atol=1e-6)


@pytest.mark.skipif(not mp.has_mmg(), reason="needs the MMG backend")
def test_mmg_follows_the_shock():
    mesh = _shock()
    metric = mp.error_metric(mesh, "u", 5000, hmin=2e-3, hmax=0.3, gradation=2.0)
    out = mp.adapt(metric, metric="metric")
    p = out.points[out.cells_dict["tetra"]]
    layer = np.abs(p.mean(axis=1)[:, 0] - 0.5) < 0.1
    extent = np.ptp(p[layer], axis=1)
    assert np.median(extent[:, 1:].max(axis=1) / extent[:, 0]) > 10


def test_refusals():
    mesh = _box(2)
    mesh.point_data["u"] = mesh.points[:, 0] ** 2
    mesh.point_data["flat"] = mesh.points[:, 0]
    mesh.point_data["v"] = mesh.points
    for args, match in (
        (("nope", 10), "nope"),
        (("v", 10), "component"),
        (("flat", 10), "Hessian"),
        (("u", 0), "target"),
    ):
        with pytest.raises(ValueError, match=match):
            mp.error_metric(mesh, *args)
    done = mp.error_metric(mesh, "u", 10)
    with pytest.raises(ValueError, match="metric"):
        mp.error_metric(done, "u", 10)


def test_command_and_pipeline(tmp_path, capsys):
    src, dst = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mesh = _box(3)
    mesh.point_data["u"] = (mesh.points**2).sum(axis=1)
    mp.write(src, mesh, compression=None)
    args = ["error-metric", src, dst, "--array", "u", "--target-vertices", "500"]
    assert not mp._cli.main([*args, "--output", "m", "--json"])
    assert json.loads(capsys.readouterr().out)["complexity"] == pytest.approx(500)
    assert mp.read(dst).point_data["m"].shape == (len(mesh.points), 6)
    doc = {
        "Version": 1,
        "Input": {"Path": src},
        "Operations": [{"Op": "ErrorMetric", "Array": "u", "TargetVertices": 500}],
        "Output": {"Path": dst},
    }
    py = mp.run_pipeline(doc)
    assert py["steps"][0]["Complexity"] == pytest.approx(500)
    if getattr(_core, "__has_json__", False):
        assert _core.run_pipeline_json(json.dumps(doc))["steps"][0] == py["steps"][0]
