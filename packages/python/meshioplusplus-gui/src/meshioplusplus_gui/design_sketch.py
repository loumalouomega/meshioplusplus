"""A constrained sketch with named parameters, a dimension table and named
configurations (roadmap 20.13).  No Qt.

Constraints are the text lines of :mod:`~.sketch_script`; a line starting with
``ref`` is a measured reference that drives nothing.  The points only change
when a solve converges, so a contradictory edit keeps the last valid shape.
"""

from __future__ import annotations

import re

import numpy as np

from . import sketch_script
from .constraint_solver import DesignConfigurations, evaluate, resolve

_VALUED = ("distance", "radius")


def _definitions(text) -> dict:
    defs = {}
    for n, line in enumerate(text.splitlines(), 1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        name, sep, expr = (x.strip() for x in line.partition("="))
        if not sep or not name.isidentifier():
            raise ValueError(f"parameters line {n}: expected name = value")
        defs[name] = expr
    resolve(defs)
    return defs


class DesignSketch:
    def __init__(self, points, constraints: str, parameters: str = ""):
        self.points = np.asarray(points, float).reshape(-1, 2).copy()
        self.lines = [
            {"text": s.split("#", 1)[0].strip(), "suppressed": False}
            for s in constraints.splitlines()
            if s.split("#", 1)[0].strip()
        ]
        self.configurations = DesignConfigurations(_definitions(parameters))
        #: ``{"feature" | "set" | "recipe": {name: [parameter, ...]}}``
        self.consumers: dict = {}
        for line in self.lines:
            self._parse(line)

    # -- parsing -------------------------------------------------------------
    @staticmethod
    def _words(line):
        words = line["text"].split()
        reference = words[0].lower() == "ref"
        return reference, words[1:] if reference else words

    def _parse(self, line, params=None):
        """The sketch with only ``line``; raises for a line that is wrong."""
        reference, words = self._words(line)
        if reference:
            if not words or words[0].lower() not in _VALUED:
                raise ValueError("only distance and radius can be references")
            words = words + ["1"]
        sk = sketch_script.build(
            "\n".join(f"{x} {y}" for x, y in self.points),
            " ".join(words),
            "\n".join(f"{k} = {v}" for k, v in (params or self.parameters()).items()),
        )
        return sk

    def parameters(self) -> dict:
        return self.configurations.resolve_config(self.configurations.active)

    # -- solving ---------------------------------------------------------------
    def _system(self, points, skip=()):
        params = self.parameters()
        from .constraint_solver import Sketch

        sk = Sketch(points)
        owners = []
        for k, line in enumerate(self.lines):
            if line["suppressed"] or k in skip or self._words(line)[0]:
                continue
            one = self._parse(line, params)
            sk.constraints.extend(one.constraints)
            owners.extend([k] * len(one.constraints))
        return sk, owners

    def solve(self) -> dict:
        sk, owners = self._system(self.points)
        report = sk.solve()
        conflicts, suppress = [], []
        if report["converged"]:
            self.points = sk.points
        else:
            conflicts = sorted({owners[i] for i in sk.conflicting()})
            for k in range(len(self.lines)):
                if self.lines[k]["suppressed"] or self._words(self.lines[k])[0]:
                    continue
                trial, _ = self._system(self.points, skip=(k,))
                if trial.solve()["converged"]:
                    suppress.append(k)
            if suppress:
                conflicts = sorted(set(conflicts) | set(suppress))
        report.update(conflicting=conflicts, suppress_to_resolve=suppress)
        report["point_dof"] = self.point_dof()
        return report

    def preview(self, suppress: int) -> np.ndarray:
        """The points a solve would give with one relation suppressed."""
        sk, _ = self._system(self.points, skip=(suppress,))
        if not sk.solve()["converged"]:
            raise ValueError("suppressing that relation does not solve the sketch")
        return sk.points

    def _null_space(self):
        sk, _ = self._system(self.points)
        flat = sk.points.ravel()
        if not sk.constraints:
            return np.eye(len(flat))
        _, sing, vt = np.linalg.svd(sk.jacobian(flat))
        rank = int(np.sum(sing > 1e-6))
        return vt[rank:].T

    def point_dof(self) -> list:
        """Degrees of freedom (0, 1 or 2) left to each point."""
        null = self._null_space()
        if not null.shape[1]:
            return [0] * len(self.points)
        return [
            int(np.linalg.matrix_rank(null[2 * i : 2 * i + 2], tol=1e-6))
            for i in range(len(self.points))
        ]

    def drag(self, point: int, x: float, y: float) -> np.ndarray:
        """Move a point as far towards ``(x, y)`` as the constraints allow,
        carrying the rest of the sketch with it."""
        null = self._null_space()
        rows = null[2 * point : 2 * point + 2]
        if not null.shape[1] or np.allclose(rows, 0):
            raise ValueError(f"point {point} cannot move")
        for _ in range(4):
            move = np.array([x, y]) - self.points[point]
            coeff = np.linalg.lstsq(rows, move, rcond=None)[0]
            trial = self.points.ravel() + null @ coeff
            sk, _ = self._system(trial.reshape(-1, 2))
            if not sk.solve()["converged"]:
                raise ValueError("the drag leaves no valid shape")
            self.points = sk.points
            null = self._null_space()
            rows = null[2 * point : 2 * point + 2]
        return self.points[point]

    # -- dimensions --------------------------------------------------------------
    def dimensions(self) -> list:
        """Every dimension line: driving ones with their expression and value,
        references with what they measure now."""
        out = []
        params = self.parameters()
        for k, line in enumerate(self.lines):
            reference, words = self._words(line)
            kind = words[0].lower()
            if kind not in _VALUED:
                continue
            count = 2 if kind == "distance" else 3
            idx = [int(w) for w in words[1 : count + 1]]
            p = self.points
            if kind == "distance":
                measured = float(np.linalg.norm(p[idx[0]] - p[idx[1]]))
            else:
                from .constraint_solver import _circle

                circle = _circle(*(p[i] for i in idx))
                measured = float(circle[1]) if circle else float("nan")
            expr = None if reference else words[-1]
            out.append(
                dict(
                    line=k,
                    kind=kind,
                    points=idx,
                    driving=not reference,
                    expression=expr,
                    value=None if reference else evaluate(expr, params),
                    measured=measured,
                    suppressed=line["suppressed"],
                )
            )
        return out

    def set_suppressed(self, line: int, on: bool = True) -> None:
        self.lines[line]["suppressed"] = bool(on)

    def set_dimension(self, line: int, expression: str) -> dict:
        """Change one driving dimension and solve; the text stays as typed
        even when it conflicts, so the conflict can be fixed."""
        reference, words = self._words(self.lines[line])
        if reference or words[0].lower() not in _VALUED:
            raise ValueError("choose a driving dimension")
        evaluate(expression, self.parameters())
        self.lines[line]["text"] = " ".join(words[:-1] + [expression.replace(" ", "")])
        return self.solve()

    def set_parameter(self, name: str, expression: str) -> dict:
        base = self.configurations.base_params
        if name not in base:
            raise KeyError(name)
        trial = {**base, name: expression}
        resolve(trial)
        self.configurations.base_params = trial
        return self.solve()

    # -- configurations ------------------------------------------------------------
    def add_configuration(self, name: str, overrides: dict) -> None:
        unknown = set(overrides) - set(self.configurations.base_params)
        if unknown:
            raise KeyError(f"unknown parameters: {sorted(unknown)}")
        self.configurations.add(name, overrides)
        self.configurations.resolve_config(name)

    def register_consumer(self, kind: str, name: str, parameters) -> None:
        if kind not in ("feature", "set", "recipe"):
            raise ValueError("kind must be feature, set or recipe")
        self.consumers.setdefault(kind, {})[name] = list(parameters)

    def preview_configuration(self, name: str) -> dict:
        report = self.configurations.preview_switch(name, {})
        changed = set(report["changed_params"])

        def uses(line):
            expr = line["text"].split()[-1]
            return changed & set(re.findall(r"[A-Za-z_]\w*", expr))

        affected = {
            kind: sorted(n for n, deps in items.items() if set(deps) & changed)
            for kind, items in self.consumers.items()
        }
        affected["constraints"] = [k for k, line in enumerate(self.lines) if uses(line)]
        return dict(changed=sorted(changed), affected=affected)

    def switch_configuration(self, name: str) -> dict:
        previous = self.configurations.active
        self.configurations.switch(name)
        report = self.solve()
        if not report["converged"]:
            self.configurations.switch(previous)
        report["active"] = self.configurations.active
        return report


__all__ = ["DesignSketch"]
