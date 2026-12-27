"""2-D sketch constraint solving with named design parameters (no Qt)."""

from __future__ import annotations

import ast
import operator

import numpy as np

_OPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
    ast.USub: operator.neg,
}


def evaluate(expr, params):
    """Evaluate an arithmetic expression over named parameters, safely."""

    def go(n):
        if isinstance(n, ast.Expression):
            return go(n.body)
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, ast.Name):
            if n.id not in params:
                raise KeyError(f"unknown parameter {n.id!r}")
            return float(params[n.id])
        if isinstance(n, ast.BinOp) and type(n.op) in _OPS:
            return _OPS[type(n.op)](go(n.left), go(n.right))
        if isinstance(n, ast.UnaryOp) and type(n.op) in _OPS:
            return _OPS[type(n.op)](go(n.operand))
        raise ValueError("unsupported expression")

    return go(ast.parse(str(expr), mode="eval"))


def resolve(definitions):
    """Resolve ``{name: number | expression}`` in dependency order; cycles
    raise ``ValueError``."""
    values, pending = {}, dict(definitions)
    while pending:
        progress = False
        for name, expr in list(pending.items()):
            try:
                values[name] = evaluate(expr, values)
            except KeyError:
                continue
            del pending[name]
            progress = True
        if not progress:
            raise ValueError(f"circular or unknown parameters: {sorted(pending)}")
    return values


def _cross2(u, v):
    """The scalar z component of the cross product of two 2-D vectors."""
    return float(u[0] * v[1] - u[1] * v[0])


def _circle(a, b, c):
    """Centre and radius of the circle through three 2-D points, or ``None``
    when they are collinear."""
    d = 2 * (a[0] * (b[1] - c[1]) + b[0] * (c[1] - a[1]) + c[0] * (a[1] - b[1]))
    if abs(d) < 1e-12:
        return None
    sa, sb, sc = a @ a, b @ b, c @ c
    centre = np.array(
        [
            (sa * (b[1] - c[1]) + sb * (c[1] - a[1]) + sc * (a[1] - b[1])) / d,
            (sa * (c[0] - b[0]) + sb * (a[0] - c[0]) + sc * (b[0] - a[0])) / d,
        ]
    )
    return centre, float(np.linalg.norm(a - centre))


class Sketch:
    """Points are ``(x, y)`` rows of a flat variable vector. Constraints are
    residual functions of the point array; :meth:`solve` runs damped
    Gauss-Newton and reports the remaining degrees of freedom."""

    def __init__(self, points):
        self.points = np.asarray(points, float).copy()
        self.constraints = []

    def distance(self, i, j, d):
        self.constraints.append(
            lambda p, i=i, j=j, d=d: [np.linalg.norm(p[i] - p[j]) - d]
        )

    def horizontal(self, i, j):
        self.constraints.append(lambda p, i=i, j=j: [p[i, 1] - p[j, 1]])

    def vertical(self, i, j):
        self.constraints.append(lambda p, i=i, j=j: [p[i, 0] - p[j, 0]])

    def fix(self, i, xy=None):
        xy = self.points[i].copy() if xy is None else np.asarray(xy, float)
        self.constraints.append(lambda p, i=i, xy=xy: list(p[i] - xy))

    def perpendicular(self, a, b, c, d):
        self.constraints.append(lambda p: [np.dot(p[b] - p[a], p[d] - p[c])])

    def parallel(self, a, b, c, d):
        """Segments ``a-b`` and ``c-d`` have the same direction (or opposite)."""
        self.constraints.append(lambda p: [_cross2(p[b] - p[a], p[d] - p[c])])

    def equal_length(self, a, b, c, d):
        self.constraints.append(
            lambda p: [np.linalg.norm(p[b] - p[a]) - np.linalg.norm(p[d] - p[c])]
        )

    def coincident(self, i, j):
        self.constraints.append(lambda p, i=i, j=j: list(p[i] - p[j]))

    def midpoint(self, m, a, b):
        """Point ``m`` is the middle of the segment ``a-b``."""
        self.constraints.append(lambda p: list(p[m] - 0.5 * (p[a] + p[b])))

    def radius(self, a, b, c, r):
        """The circle through three points (an arc's start, middle and end)
        has radius ``r``. Collinear points have no circle and violate it."""

        def residual(p):
            u, v, w = p[b] - p[a], p[c] - p[b], p[a] - p[c]
            cross = abs(u[0] * (-w[1]) - u[1] * (-w[0]))
            if cross < 1e-12:
                return [1e3]
            return [
                np.linalg.norm(u) * np.linalg.norm(v) * np.linalg.norm(w) / (2 * cross)
                - r
            ]

        self.constraints.append(residual)

    def tangent(self, a, b, c, d, e):
        """The line through points ``a`` and ``b`` touches the arc through
        ``c``, ``d`` and ``e``: the circle's centre is one radius from the
        line."""

        def residual(p):
            circle = _circle(p[c], p[d], p[e])
            direction = p[b] - p[a]
            length = np.linalg.norm(direction)
            if circle is None or length < 1e-12:
                return [1e3]
            centre, radius = circle
            gap = abs(_cross2(direction, centre - p[a])) / length
            return [gap - radius]

        self.constraints.append(residual)

    def residual(self, flat):
        p = flat.reshape(-1, 2)
        return np.array([r for c in self.constraints for r in c(p)], float)

    def jacobian(self, flat, h=1e-7):
        r0 = self.residual(flat)
        J = np.empty((len(r0), len(flat)))
        for k in range(len(flat)):
            x = flat.copy()
            x[k] += h
            J[:, k] = (self.residual(x) - r0) / h
        return J

    def solve(self, tol=1e-10, max_iter=100):
        x = self.points.ravel().copy()
        for it in range(max_iter):
            r = self.residual(x)
            if np.linalg.norm(r) < tol:
                break
            step = np.linalg.lstsq(self.jacobian(x), -r, rcond=None)[0]
            x = x + step
        r = self.residual(x)
        J = self.jacobian(x)
        rank = np.linalg.matrix_rank(J, tol=1e-6) if len(r) else 0
        self.points = x.reshape(-1, 2)
        return dict(
            converged=bool(np.linalg.norm(r) < 1e-8),
            residual=float(np.linalg.norm(r)),
            dof=len(x) - rank,
            iterations=it + 1,
        )

    def conflicting(self):
        """Constraints whose residual stays nonzero after solving."""
        p = self.points
        return [
            k for k, c in enumerate(self.constraints) if np.linalg.norm(c(p)) > 1e-6
        ]

    def concentric(self, a, b, c, d, e, f):
        """Two three-point circles ``(a,b,c)`` and ``(d,e,f)`` share the same centre (20.13.2)."""

        def residual(p):
            c1 = _circle(p[a], p[b], p[c])
            c2 = _circle(p[d], p[e], p[f])
            if c1 is None or c2 is None:
                return [1e3, 1e3]
            return list(c1[0] - c2[0])

        self.constraints.append(residual)

    def symmetry(self, a, b, line_a, line_b):
        """Points ``a`` and ``b`` are mirror-symmetric across line ``line_a-line_b`` (20.13.2)."""

        def residual(p):
            mid = 0.5 * (p[a] + p[b])
            d = p[line_b] - p[line_a]
            length = np.linalg.norm(d)
            if length < 1e-12:
                return [1e3, 1e3]
            # Midpoint lies on axis; chord a-b is perpendicular to axis.
            return [
                _cross2(d, mid - p[line_a]) / length,
                float(np.dot(p[b] - p[a], d)) / length,
            ]

        self.constraints.append(residual)

    def save_snapshot(self):
        """Snapshot current point positions so a failed edit can restore them (20.13.4)."""
        return self.points.copy()

    def restore_snapshot(self, snapshot):
        self.points = np.asarray(snapshot, dtype=float).copy()

    def minimal_conflict_subset(self, tol=1e-6):
        """Identify conflicting constraints and test suppressing each one (20.13.4)."""
        conflicts = self.conflicting()
        if not conflicts:
            return {"conflicting": [], "suppress_to_resolve": []}
        base = self.save_snapshot()
        resolvable = []
        for idx in conflicts:
            trial = Sketch(base.copy())
            trial.constraints = [c for k, c in enumerate(self.constraints) if k != idx]
            res = trial.solve()
            if res["converged"] and res["residual"] < tol:
                resolvable.append(idx)
        return {"conflicting": conflicts, "suppress_to_resolve": resolvable}


class DesignConfigurations:
    """Named design configurations with per-configuration parameter overrides (20.13.5)."""

    def __init__(self, base_params: dict[str, object]):
        self.base_params = dict(base_params)
        self.configs: dict[str, dict[str, object]] = {"default": {}}
        self.active = "default"

    def add(self, name: str, overrides: dict[str, object]) -> None:
        self.configs[str(name)] = dict(overrides)

    def resolve_config(self, name: str) -> dict[str, float]:
        merged = dict(self.base_params)
        merged.update(self.configs[name])
        return resolve(merged)

    def preview_switch(self, name: str, feature_params: dict[str, list[str]]):
        cur = self.resolve_config(self.active)
        nxt = self.resolve_config(name)
        changed = sorted(k for k in set(cur) | set(nxt) if cur.get(k) != nxt.get(k))
        affected = sorted(
            feat for feat, deps in feature_params.items() if set(deps) & set(changed)
        )
        return {"changed_params": changed, "affected_features": affected}

    def switch(self, name: str) -> dict[str, float]:
        if name not in self.configs:
            raise KeyError(name)
        self.active = name
        return self.resolve_config(name)
