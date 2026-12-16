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
