"""Vortex criteria and wall shear (roadmap 15.7): the analytical flows, the core
against its numpy twin and against VTK, the wall facets, both CLIs' verb and the
pipeline step in both engines."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "vortex_criteria"), reason="needs the C++ core"
)


def _box(n, velocity):
    """An irregular tetrahedral unit cube with ``velocity(x)`` at its points."""
    mesh = mp.convert_cells(mp.box(dims=(n, n, n)), mode="simplexify")
    p = mesh.points.copy()
    inner = np.all((p > 1e-9) & (p < 1 - 1e-9), axis=1)
    rng = np.random.default_rng(3)
    p[inner] += rng.uniform(-0.2, 0.2, (inner.sum(), 3)) / n
    mesh = mp.Mesh(p, mesh.cells)
    mesh.point_data["U"] = velocity(p)
    return mesh


def _linear(p):
    grad = np.array([[0.1, -2.0, 0.0], [1.5, -0.3, 0.4], [0.2, 0.0, 0.2]])
    return p @ grad.T + [0.3, 0.1, 1.0]


def test_a_linear_flow_is_exact():
    mesh = _box(3, _linear)
    grad = np.array([[0.1, -2.0, 0.0], [1.5, -0.3, 0.4], [0.2, 0.0, 0.2]])
    s, w = (grad + grad.T) / 2, (grad - grad.T) / 2
    q = ((w**2).sum() - (s**2).sum()) / 2
    curl = np.array(
        [grad[2, 1] - grad[1, 2], grad[0, 2] - grad[2, 0], grad[1, 0] - grad[0, 1]]
    )
    out = mp.vortex_criteria(mesh, "U")
    want = {
        "q": q,
        "lambda2": np.linalg.eigvalsh(s @ s + w @ w)[1],
        "delta": (q / 3) ** 3 + (np.linalg.det(grad) / 2) ** 2,
        "enstrophy": curl @ curl / 2,
    }
    for name, value in want.items():
        np.testing.assert_allclose(out.cell_data[f"vortex:{name}"][0], value, atol=1e-9)
    assert np.abs(out.cell_data["vortex:helicity"][0]).max() <= 1
    assert "vortex:tau_w" not in out.point_data


def test_q_and_lambda2_are_those_of_gradient():
    mesh = _box(3, lambda p: np.sin(3 * p[:, [1, 2, 0]]))
    out = mp.vortex_criteria(mesh, "U", criteria=["q", "lambda2"])
    for name, op in (("q", "q_criterion"), ("lambda2", "lambda2")):
        one = mp.gradient(mesh, "U", operator=op, output="g")
        np.testing.assert_array_equal(
            out.cell_data[f"vortex:{name}"][0], one.cell_data["g"][0]
        )
    assert sorted(out.cell_data) == ["vortex:lambda2", "vortex:q"]


@pytest.mark.parametrize("location", ["cell", "point"])
def test_the_numpy_twin_agrees(location, monkeypatch):
    mesh = _box(3, lambda p: np.sin(3 * p[:, [1, 2, 0]]) + p)
    kw = dict(criteria=["all"], location=location, viscosity=0.7)
    core, rc = mp.vortex_criteria(mesh, "U", return_report=True, **kw)
    with monkeypatch.context() as patch:
        patch.delattr(_core, "vortex_criteria")
        twin, rt = mp.vortex_criteria(mesh, "U", return_report=True, **kw)
    assert sorted(core.point_data) == sorted(twin.point_data)
    assert sorted(core.cell_data) == sorted(twin.cell_data)
    for name, value in twin.point_data.items():
        np.testing.assert_allclose(core.point_data[name], value, atol=1e-9)
    for name, blocks in twin.cell_data.items():
        for a, b in zip(core.cell_data[name], blocks):
            np.testing.assert_allclose(a, b, atol=1e-9)
    for key, value in rt.items():
        np.testing.assert_allclose(rc[key], value, atol=1e-9)


def test_wall_shear_of_a_channel():
    """Poiseuille flow between z = 0 and z = 1: tau_w = 4 mu U on both walls."""
    mesh = _box(4, lambda p: np.outer(4 * p[:, 2] * (1 - p[:, 2]), [1.0, 0, 0]))
    skin = mp.vortex_criteria(mesh, "U", criteria="wall_shear", wall_facets=True)
    block = next(k for k, b in enumerate(skin.cells) if b.type == "triangle")
    centre = skin.points[skin.cells[block].data].mean(axis=1)
    tau = skin.cell_data["vortex:wall_shear"][block]
    wall = np.abs(centre[:, 2] - 0.5) > 0.5 - 1e-9
    np.testing.assert_allclose(
        tau[wall], np.tile([4.0, 0, 0], (wall.sum(), 1)), atol=1e-9
    )
    assert "meshio:side_of" in skin.cell_data
    assert np.isnan(skin.cell_data["vortex:tau_w"][0]).all()


def test_wall_regions_choose_the_walls():
    mesh = _box(3, lambda p: np.outer(p[:, 2], [2.0, 0, 0]))
    sides = mp.vortex_criteria(mesh, "U", criteria="wall_shear", wall_facets=True)
    assert "vortex:wall" in [r.name for r in sides.regions]
    with pytest.raises(ValueError, match="nowhere"):
        mp.vortex_criteria(mesh, "U", criteria="wall_shear", wall_regions=["nowhere"])


def _error(n):
    """The errors of Q and of the core radius of a Burgers vortex on n^3 cells."""

    def burgers(p, a=1.0, nu=0.02, gamma=1.0):
        d = p[:, :2] - 0.5
        r2 = (d**2).sum(axis=1)
        k = a / (4 * nu)
        swirl = (
            gamma
            / (2 * np.pi)
            * np.where(r2 < 1e-14, k, -np.expm1(-k * r2) / np.maximum(r2, 1e-14))
        )
        return np.column_stack(
            [
                -a * d[:, 0] / 2 - swirl * d[:, 1],
                -a * d[:, 1] / 2 + swirl * d[:, 0],
                a * p[:, 2],
            ]
        )

    mesh = mp.box(dims=(n, n, 2))
    mesh.point_data["U"] = burgers(mesh.points)
    out = mp.vortex_criteria(mesh, "U", criteria=["q", "lambda2"])
    c = mesh.points[mesh.cells[0].data].mean(axis=1)
    h = 1e-5
    grad = np.stack(
        [(burgers(c + h * e) - burgers(c - h * e)) / (2 * h) for e in np.eye(3)], axis=2
    )
    s, w = (grad + grad.transpose(0, 2, 1)) / 2, (grad - grad.transpose(0, 2, 1)) / 2
    q = ((w**2).sum((1, 2)) - (s**2).sum((1, 2))) / 2
    lam = np.linalg.eigvalsh(s @ s + w @ w)[:, 1]
    vortex = out.cell_data["vortex:lambda2"][0] < 0
    return np.abs(out.cell_data["vortex:q"][0] - q).max(), np.mean(vortex != (lam < 0))


def test_a_burgers_vortex_converges_at_second_order():
    (q1, core1), (q2, core2) = _error(20), _error(40)
    assert q1 / q2 > 3.3
    assert core1 < 0.05 and core2 < 0.03


def test_against_vtk():
    pv = pytest.importorskip("pyvista")

    mesh = _box(3, _linear)
    out = mp.vortex_criteria(mesh, "U", criteria=["q", "enstrophy"])
    grid = pv.UnstructuredGrid({pv.CellType.TETRA: mesh.cells[0].data}, mesh.points)
    grid.point_data["U"] = mesh.point_data["U"]
    got = grid.compute_derivative("U", gradient=False, qcriterion=True, vorticity=True)
    np.testing.assert_allclose(
        got["qcriterion"], out.cell_data["vortex:q"][0][0], atol=1e-9
    )
    np.testing.assert_allclose(
        (np.asarray(got["vorticity"]) ** 2).sum(axis=1) / 2,
        out.cell_data["vortex:enstrophy"][0][0],
        atol=1e-9,
    )


def test_refusals():
    mesh = _box(2, _linear)
    with pytest.raises(ValueError, match="speed"):
        mp.vortex_criteria(mesh, "speed")
    with pytest.raises(ValueError, match="swirl"):
        mp.vortex_criteria(mesh, "U", criteria=["swirl"])
    with pytest.raises(ValueError):
        mp.vortex_criteria(mesh, "U", criteria="wall_shear", viscosity=-1.0)
    once = mp.vortex_criteria(mesh, "U")
    with pytest.raises(ValueError, match="vortex:"):
        mp.vortex_criteria(once, "U")
    mp.vortex_criteria(once, "U", overwrite=True)


def test_command(tmp_path, capsys):
    src, dst = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mp.write(src, _box(2, _linear))
    args = ["vortex-criteria", src, dst, "--velocity", "U", "--criteria", "all"]
    assert not mp._cli.main([*args, "--viscosity", "0.5", "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["wall_area"] == pytest.approx(6.0)
    out = mp.read(dst)
    assert "vortex:tau_w" in out.point_data and "vortex:q" in out.cell_data


def test_pipeline_step_in_both_engines(tmp_path):
    src = str(tmp_path / "a.vtu")
    mp.write(src, _box(2, _linear), compression=None)
    doc = {
        "Version": 1,
        "Input": {"Path": src},
        "Operations": [{"Op": "VortexCriteria", "Velocity": "U", "Criteria": ["all"]}],
        "Output": {"Path": str(tmp_path / "py.vtu")},
    }
    py = mp.run_pipeline(doc)
    if not getattr(_core, "__has_json__", False):
        pytest.skip("core built without the JSON pipeline")
    doc["Output"]["Path"] = str(tmp_path / "cpp.vtu")
    assert _core.run_pipeline_json(json.dumps(doc))["steps"][0] == py["steps"][0]
    a, b = mp.read(str(tmp_path / "py.vtu")), mp.read(str(tmp_path / "cpp.vtu"))
    np.testing.assert_array_equal(
        a.cell_data["vortex:delta"][0], b.cell_data["vortex:delta"][0]
    )
