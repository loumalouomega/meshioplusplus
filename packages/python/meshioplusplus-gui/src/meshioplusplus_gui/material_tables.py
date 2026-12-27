"""Tabulated laws with units, ranges and policies; orthotropic checks,
cylindrical frames and library comparison (roadmap 20.25).  No Qt."""

from __future__ import annotations

import csv
import io

import numpy as np

from .material_curves import (
    cylindrical_frame,
    interpolate_with_policy,
    validate_stiffness_matrix,
)


class Table:
    """``values`` against one named axis, with units and a source revision."""

    def __init__(
        self,
        axis,
        unit,
        x,
        y,
        *,
        value="value",
        value_unit="",
        revision="",
        policy="reject",
    ):
        self.axis, self.unit = axis, unit
        self.value, self.value_unit = value, value_unit
        self.revision, self.policy = revision, policy
        self.x = np.asarray(x, float)
        self.y = np.asarray(y, float)

    @classmethod
    def from_csv(cls, text, **meta):
        rows = [r for r in csv.reader(io.StringIO(text)) if r]
        head = rows[0]
        data = np.array(rows[1:], float)
        meta.setdefault("value", head[1])
        return cls(head[0], meta.pop("unit", ""), data[:, 0], data[:, 1], **meta)

    def problems(self, gap_factor: float = 5.0) -> list:
        out = []
        if len(self.x) != len(self.y) or len(self.x) < 2:
            return ["the table needs two or more matching points"]
        step = np.diff(self.x)
        for i in np.flatnonzero(step == 0):
            out.append(f"duplicate abscissa {self.x[i]:g} at rows {i + 1} and {i + 2}")
        if np.any(step < 0):
            out.append("abscissae are not sorted")
        positive = step[step > 0]
        if len(positive) > 2:
            typical = np.median(positive)
            for i in np.flatnonzero(step > gap_factor * typical):
                out.append(f"gap from {self.x[i]:g} to {self.x[i + 1]:g}")
        return out

    def at(self, q):
        bad = [p for p in self.problems() if "gap" not in p]
        if bad:
            raise ValueError("; ".join(bad))
        return interpolate_with_policy(q, self.x, self.y, policy=self.policy)

    def record(self) -> dict:
        return dict(
            axis=self.axis,
            unit=self.unit,
            value=self.value,
            value_unit=self.value_unit,
            revision=self.revision,
            policy=self.policy,
            limits=[float(self.x.min()), float(self.x.max())],
        )


def orthotropic_stiffness(E1, E2, E3, G12, G13, G23, nu12, nu13, nu23):
    """The 6 x 6 stiffness of an orthotropic solid and why it is invalid."""
    errors = [
        f"{n} must be positive"
        for n, v in (
            ("E1", E1),
            ("E2", E2),
            ("E3", E3),
            ("G12", G12),
            ("G13", G13),
            ("G23", G23),
        )
        if not v > 0
    ]
    if errors:
        return dict(valid=False, errors=errors, matrix=None)
    S = np.zeros((6, 6))
    S[0, 0], S[1, 1], S[2, 2] = 1 / E1, 1 / E2, 1 / E3
    S[0, 1] = S[1, 0] = -nu12 / E1
    S[0, 2] = S[2, 0] = -nu13 / E1
    S[1, 2] = S[2, 1] = -nu23 / E2
    S[3, 3], S[4, 4], S[5, 5] = 1 / G23, 1 / G13, 1 / G12
    for n, value, a, b in (
        ("nu12", nu12, E1, E2),
        ("nu13", nu13, E1, E3),
        ("nu23", nu23, E2, E3),
    ):
        if value**2 >= a / b:
            errors.append(f"{n}^2 must be below the ratio of its moduli")
    if np.linalg.det(S) == 0:
        return dict(
            valid=False, errors=errors + ["the compliance is singular"], matrix=None
        )
    C = np.linalg.inv(S)
    report = validate_stiffness_matrix(C, tol=1e-6 * np.abs(C).max())
    errors += report["errors"]
    return dict(valid=not errors, errors=errors, matrix=C)


def wrap_frames(points, axis=(0, 0, 1), origin=(0, 0, 0), normals=None) -> dict:
    """Cylindrical frames with a report of degenerate bases and of jumps
    between neighbouring points (a seam shows as none)."""
    frames = cylindrical_frame(points, axis=axis, origin=origin)
    pts = np.asarray(points, float)
    tang = frames["tangent"]
    ax = np.asarray(axis, float) / np.linalg.norm(axis)
    rel = pts - origin
    angle = None
    jumps = []
    if len(pts) > 1:
        u = np.cross(ax, [1, 0, 0] if abs(ax[0]) < 0.9 else [0, 1, 0])
        u /= np.linalg.norm(u)
        angle = np.arctan2(rel @ np.cross(ax, u), rel @ u)
        order = np.lexsort((angle, rel @ ax))
        for i, j in zip(order, np.roll(order, -1)):
            if np.dot(tang[i], tang[j]) < 0:
                jumps.append((int(i), int(j)))
    tangent_error = float(
        np.abs(np.einsum("ij,ij->i", tang, rel - np.outer(rel @ ax, ax))).max()
    )
    return dict(
        frames=frames,
        degenerate=[i for i, d in enumerate(frames["degenerate"]) if d],
        jumps=jumps,
        radial_leak=tangent_error,
    )


def compare_library(library, case_copies) -> list:
    """Case materials that differ from the library, with the changed keys."""
    out = []
    for name, copy_ in case_copies.items():
        current = library.get(name)
        if current is None:
            out.append(dict(material=name, status="missing from library", changes={}))
            continue
        changes = {
            k: (copy_.get(k), current.get(k))
            for k in sorted(set(copy_) | set(current))
            if copy_.get(k) != current.get(k)
        }
        if changes:
            out.append(dict(material=name, status="differs", changes=changes))
    return out


def apply_revision(library, case_copies, names, runs=()) -> dict:
    """Update the chosen copies; every run that used one is stale."""
    updated = {n: dict(library[n]) for n in names}
    stale = sorted(r["name"] for r in runs if set(r.get("materials", ())) & set(names))
    return dict(copies={**case_copies, **updated}, stale_runs=stale)
