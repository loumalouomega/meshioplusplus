"""POD and DMD of a sequence (roadmap 15.8): the planted modes and rates come
back, in memory and from files, by the snapshots and by the sketch."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "sequence_pod"), reason="needs the C++ core"
)

SIGMA1, SIGMA2, OMEGA, DT = 0.05, 0.12, 2.3, 0.05


def _wake(steps=200, n=10):
    mesh = mp.rectangle(dims=(2 * n, n), size=(2, 1))
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    mean = np.column_stack([1 + y * (1 - y), 0 * x])
    f1 = np.column_stack([np.sin(3 * x) * y, np.cos(3 * x)])
    f2 = np.column_stack([np.cos(3 * x) * y, np.sin(3 * x)])
    out = []
    for k in range(steps):
        t = k * DT
        step = mp.Mesh(mesh.points, mesh.cells)
        step.point_data["U"] = (
            mean
            + np.exp(-SIGMA1 * t) * np.cos(OMEGA * t) * f1
            + np.exp(-SIGMA2 * t) * np.sin(OMEGA * t) * f2
        )
        step.point_data["other"] = x
        out.append((t, step))
    return out


def _mass(mesh):
    quads = mesh.cells_dict["quad"]
    p = mesh.points[quads][:, :, :2]
    d1, d2 = p[:, 2] - p[:, 0], p[:, 3] - p[:, 1]
    area = np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]) / 2
    return np.bincount(quads.ravel(), np.repeat(area / 4, 4), len(mesh.points))


@pytest.mark.parametrize("method", ["snapshots", "randomized"])
def test_pod_modes_are_orthonormal_and_rebuild_the_run(method):
    run = _wake(60)
    out, report = mp.sequence_pod(
        run, "U", num_modes=5, method=method, max_snapshots=16, return_report=True
    )
    k = report["num_modes"]
    modes = np.stack([out.point_data[f"pod:mode_{i}"] for i in range(k)])
    m = _mass(out)
    gram = np.einsum("ipc,p,jpc->ij", modes, m, modes)
    np.testing.assert_allclose(gram, np.eye(k), atol=1e-13)
    assert report["method"] == method and report["captured_energy"] == pytest.approx(1)
    a = out.field_data["pod:time_coefficients"]
    assert a.shape == (60, k)
    for j, (_, step) in enumerate(run):
        back = out.point_data["pod:mean"] + np.einsum("i,ipc->pc", a[j], modes)
        np.testing.assert_allclose(back, step.point_data["U"], atol=1e-11)
    s = out.field_data["pod:singular_values"]
    assert np.all(np.diff(s) <= 0)
    np.testing.assert_allclose(np.linalg.norm(a, axis=0), s, rtol=1e-10)


def test_the_two_routes_agree():
    run = _wake(60)
    a = mp.sequence_pod(run, "U", num_modes=2, method="snapshots")
    b = mp.sequence_pod(run, "U", num_modes=2, method="randomized", max_snapshots=8)
    np.testing.assert_allclose(
        a.field_data["pod:singular_values"],
        b.field_data["pod:singular_values"],
        rtol=1e-10,
    )
    np.testing.assert_allclose(
        np.abs(a.point_data["pod:mode_0"]),
        np.abs(b.point_data["pod:mode_0"]),
        atol=1e-8,
    )


def test_a_long_run_holds_few_steps():
    run = _wake(200)
    _, report = mp.sequence_pod(
        run, "U", num_modes=3, max_snapshots=64, return_report=True
    )
    # Tiles of 32 steps, two at a time: read several times over, never all kept.
    assert 200 < report["num_reads"] <= 200 * (200 // 32 + 3)


def test_dmd_finds_the_planted_rates():
    out, report = mp.sequence_dmd(
        _wake(200), "U", rank=5, delays=2, subtract_mean=False, return_report=True
    )
    assert report["time_step"] == pytest.approx(DT)
    assert report["residual"] < 1e-10
    growth = out.field_data["dmd:growth_rates"]
    omega = 2 * np.pi * out.field_data["dmd:frequencies"]
    found = sorted(zip(np.round(growth, 9), np.round(omega, 9)))
    want = sorted(
        [
            (0, 0),
            (-SIGMA1, OMEGA),
            (-SIGMA1, -OMEGA),
            (-SIGMA2, OMEGA),
            (-SIGMA2, -OMEGA),
        ]
    )
    np.testing.assert_allclose(found, want, atol=1e-9)
    for g, w in want:
        assert np.min(np.hypot(growth - g, omega - w)) < 1e-11


def test_one_step_per_state_misses_a_standing_wave():
    mesh = mp.rectangle(dims=(4, 4))
    run = []
    for k in range(40):
        step = mp.Mesh(mesh.points, mesh.cells)
        step.point_data["u"] = np.cos(0.4 * k) * mesh.points[:, 0]
        run.append(step)
    _, bad = mp.sequence_dmd(run, "u", return_report=True)
    out, good = mp.sequence_dmd(run, "u", delays=2, return_report=True)
    assert bad["residual"] > 0.1 and good["residual"] < 1e-12
    np.testing.assert_allclose(
        2 * np.pi * out.field_data["dmd:frequencies"], [0.4, -0.4], atol=1e-12
    )


def test_from_files_and_the_commands(tmp_path, capsys):
    run = _wake(12)
    for k, (_, step) in enumerate(run):
        mp.write(str(tmp_path / f"s_{k:02d}.vtu"), step)
    pattern = str(tmp_path / "s_*.vtu")
    times = [t for t, _ in run]
    a = mp.sequence_pod(run, "U", num_modes=3)
    b = mp.sequence_pod(pattern, "U", num_modes=3, times=times)
    np.testing.assert_allclose(
        a.field_data["pod:singular_values"], b.field_data["pod:singular_values"]
    )
    np.testing.assert_allclose(b.field_data["pod:times"], times)
    dst = str(tmp_path / "modes.vtu")
    assert not mp._cli.main(
        ["pod", pattern, dst, "--field", "U", "--num-modes", "2", "--json"]
    )
    assert json.loads(capsys.readouterr().out)["num_modes"] == 2
    assert "pod:mode_1" in mp.read(dst).point_data
    assert not mp._cli.main(
        ["dmd", pattern, dst, "--field", "U", "--time-step", str(DT), "--json"]
    )
    assert json.loads(capsys.readouterr().out)["time_step"] == pytest.approx(DT)


def test_refusals():
    run = _wake(4)
    with pytest.raises(ValueError, match="nope"):
        mp.sequence_pod(run, "nope")
    with pytest.raises(ValueError):
        mp.sequence_pod(run[:1], "U")
    with pytest.raises(ValueError):
        mp.sequence_pod(run, "U", num_modes=0)
    with pytest.raises(ValueError, match="does not vary"):
        mp.sequence_pod(run, "other")
    uneven = [(t + (k == 2) * 0.01, m) for k, (t, m) in enumerate(run)]
    with pytest.raises(ValueError, match="evenly"):
        mp.sequence_dmd(uneven, "U")
    other = run[:3] + [(3 * DT, mp.rectangle(dims=(3, 3)))]
    with pytest.raises(ValueError):
        mp.sequence_pod(other, "U")
