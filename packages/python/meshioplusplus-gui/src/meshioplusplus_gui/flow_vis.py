"""Flow visualisation: streamlines, transient pathlines and stopping reasons (18.6.5).

Nothing here imports Qt or VTK. Integrates RK4 streamlines and physical-time
pathlines from point, line, grid or patch seeds with explicit stopping reasons
(``domain_exit``, ``stagnation``, ``max_steps``, ``time_gap``,
``topology_changed``, ``missing_data``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class Trajectory:
    """One integrated streamline or pathline with explicit stopping reason."""

    seed: tuple[float, float, float]
    points: np.ndarray  # (N, 3)
    times: np.ndarray  # (N,)
    stop_reason: str  # domain_exit, stagnation, max_steps, time_gap, topology_changed, missing_data


def seed_line(start, end, n: int = 10) -> list[tuple[float, float, float]]:
    a = np.asarray(start, dtype=float).reshape(3)
    b = np.asarray(end, dtype=float).reshape(3)
    return [
        tuple(float(v) for v in (a + t * (b - a)))
        for t in np.linspace(0.0, 1.0, max(2, n))
    ]


def seed_grid(
    origin, u_vec, v_vec, nu: int = 4, nv: int = 4
) -> list[tuple[float, float, float]]:
    o = np.asarray(origin, dtype=float).reshape(3)
    u = np.asarray(u_vec, dtype=float).reshape(3)
    v = np.asarray(v_vec, dtype=float).reshape(3)
    pts = []
    for s in np.linspace(0.0, 1.0, max(2, nu)):
        for t in np.linspace(0.0, 1.0, max(2, nv)):
            pts.append(tuple(float(c) for c in (o + s * u + t * v)))
    return pts


def _mesh_velocity_sampler(
    mesh, field_name: str
) -> Callable[[np.ndarray], Optional[np.ndarray]]:
    pts = np.asarray(mesh.points, dtype=float)
    lo, hi = pts.min(axis=0), pts.max(axis=0)

    def _sample(p: np.ndarray) -> Optional[np.ndarray]:
        if np.any(p < lo - 1e-9) or np.any(p > hi + 1e-9):
            return None
        tgt = mio.Mesh(p.reshape(1, 3), [("vertex", np.array([[0]], dtype=np.int64))])
        res = mio.interpolate(
            mesh,
            tgt,
            method="barycentric",
            arrays=[field_name],
            default_value=float("nan"),
            on_conflict="overwrite",
        )
        v = np.asarray(res.point_data[field_name], dtype=float).reshape(-1)
        if not np.all(np.isfinite(v)):
            return None
        return v[:3]

    return _sample


def integrate_streamlines(
    mesh,
    field_name: str,
    seeds: list[tuple[float, float, float]],
    *,
    step_size: float = 0.05,
    max_steps: int = 100,
    stagnation_tol: float = 1e-10,
    direction: str = "forward",
    sampler: Optional[Callable[[np.ndarray], Optional[np.ndarray]]] = None,
) -> list[Trajectory]:
    """Integrate RK4 streamlines from ``seeds`` with explicit stopping reasons."""
    if direction not in ("forward", "backward"):
        raise ValueError("direction must be 'forward' or 'backward'")
    sign = 1.0 if direction == "forward" else -1.0
    vel = sampler or _mesh_velocity_sampler(mesh, field_name)
    out: list[Trajectory] = []

    for seed in seeds:
        p = np.asarray(seed, dtype=float).reshape(3)
        pts = [p.copy()]
        ts = [0.0]
        stop_reason = "max_steps"
        for k in range(max_steps):
            k1 = vel(p)
            if k1 is None:
                stop_reason = "domain_exit" if k > 0 else "missing_data"
                break
            if float(np.linalg.norm(k1)) < stagnation_tol:
                stop_reason = "stagnation"
                break
            dt = sign * step_size
            k2 = vel(p + 0.5 * dt * k1)
            if k2 is None:
                stop_reason = "domain_exit"
                break
            k3 = vel(p + 0.5 * dt * k2)
            if k3 is None:
                stop_reason = "domain_exit"
                break
            k4 = vel(p + dt * k3)
            if k4 is None:
                stop_reason = "domain_exit"
                break
            p = p + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if vel(p) is None:
                stop_reason = "domain_exit"
                break
            pts.append(p.copy())
            ts.append((k + 1) * step_size)
        out.append(
            Trajectory(
                seed=tuple(float(v) for v in seed),
                points=np.asarray(pts, dtype=float),
                times=np.asarray(ts, dtype=float),
                stop_reason=stop_reason,
            )
        )
    return out


def integrate_pathlines(
    meshes: list,
    times: list[float],
    field_name: str,
    seeds: list[tuple[float, float, float]],
    *,
    dt: float = 0.05,
    max_time_gap: Optional[float] = None,
) -> list[Trajectory]:
    """Integrate pathlines across physical time; stops on time gaps or topology changes."""
    if len(meshes) != len(times) or len(meshes) < 2:
        raise ValueError("pathlines require at least 2 (mesh, time) frames")
    samplers = [_mesh_velocity_sampler(m, field_name) for m in meshes]
    t_arr = np.asarray(times, dtype=float)
    n_pts_0 = len(meshes[0].points)
    out: list[Trajectory] = []

    for seed in seeds:
        p = np.asarray(seed, dtype=float).reshape(3)
        pts = [p.copy()]
        ts = [float(t_arr[0])]
        t = float(t_arr[0])
        stop_reason = "end_of_series"
        while t < float(t_arr[-1]) - 1e-12:
            idx = int(np.searchsorted(t_arr, t, side="right") - 1)
            idx = max(0, min(len(t_arr) - 2, idx))
            t0, t1 = float(t_arr[idx]), float(t_arr[idx + 1])
            if max_time_gap is not None and (t1 - t0) > max_time_gap:
                stop_reason = f"time_gap ({t1 - t0:g} > {max_time_gap:g})"
                break
            if len(meshes[idx + 1].points) != n_pts_0:
                stop_reason = "topology_changed"
                break
            h = min(dt, t1 - t)
            alpha0 = (t - t0) / max(t1 - t0, 1e-12)
            v0a, v0b = samplers[idx](p), samplers[idx + 1](p)
            if v0a is None or v0b is None:
                stop_reason = "domain_exit"
                break
            v0 = (1.0 - alpha0) * v0a + alpha0 * v0b
            p_mid = p + 0.5 * h * v0
            alpha_m = (t + 0.5 * h - t0) / max(t1 - t0, 1e-12)
            vma, vmb = samplers[idx](p_mid), samplers[idx + 1](p_mid)
            if vma is None or vmb is None:
                stop_reason = "domain_exit"
                break
            vm = (1.0 - alpha_m) * vma + alpha_m * vmb
            p = p + h * vm
            t += h
            pts.append(p.copy())
            ts.append(t)
        out.append(
            Trajectory(
                seed=tuple(float(v) for v in seed),
                points=np.asarray(pts, dtype=float),
                times=np.asarray(ts, dtype=float),
                stop_reason=stop_reason,
            )
        )
    return out
