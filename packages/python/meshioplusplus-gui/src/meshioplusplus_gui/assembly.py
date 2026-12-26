"""Assemblies of repeated parts: occurrences, mates, clearance and motion
(roadmap 20.16).  No Qt.

A definition is a closed triangle surface (with its CAD shape when it came
from one); an occurrence places a definition rigidly.  Mate features are given
in the definition's own coordinates.
"""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from .interference import rotation, sweep_collision

MATE_KINDS = ("coincident", "concentric", "offset", "angle")


def transform(points, pose):
    return np.asarray(points, float) @ pose[:3, :3].T + pose[:3, 3]


def pose_from(translation=(0, 0, 0), axis=(0, 0, 1), angle=0.0, pivot=(0, 0, 0)):
    """A turn about ``axis`` through ``pivot`` followed by a translation."""
    out = np.eye(4)
    if angle:
        r = rotation(axis, angle)
        pivot = np.asarray(pivot, float)
        out[:3, :3] = r
        out[:3, 3] = pivot - r @ pivot
    out[:3, 3] += np.asarray(translation, float)
    return out


def _sample(points, triangles, spacing):
    """Points over the surface no further than ``spacing`` apart."""
    corners = points[triangles]
    edges = corners - np.roll(corners, 1, axis=1)
    longest = np.linalg.norm(edges, axis=2).max(axis=1)
    n = np.clip(np.ceil(longest / spacing).astype(int), 1, 40)
    out = [points]
    for k in np.unique(n):
        u, v = np.mgrid[0 : k + 1, 0 : k + 1] / k
        keep = u + v <= 1 + 1e-12
        w = np.stack([1 - u[keep] - v[keep], u[keep], v[keep]], axis=1)
        out.append(np.einsum("ij,tjk->tik", w, corners[n == k]).reshape(-1, 3))
    return np.unique(np.round(np.vstack(out), 9), axis=0)


class Assembly:
    def __init__(self):
        self.definitions: dict = {}
        self.occurrences: dict = {}
        self.mates: list = []

    # -- components ------------------------------------------------------------
    def add_definition(self, name, points, triangles, shape=None):
        self.definitions[name] = dict(
            points=np.asarray(points, float)[:, :3].copy(),
            triangles=np.asarray(triangles, int),
            shape=shape,
        )

    def add(self, name, definition, pose=None, *, grounded=False):
        if definition not in self.definitions:
            raise KeyError(definition)
        if name in self.occurrences:
            raise ValueError(f"{name!r} exists")
        self.occurrences[name] = dict(
            definition=definition,
            pose=np.eye(4) if pose is None else np.asarray(pose, float),
            visible=True,
            suppressed=False,
            grounded=bool(grounded),
        )

    def move(self, name, translation=(0, 0, 0), axis=(0, 0, 1), angle=0.0, pivot=None):
        """Move one occurrence; its siblings and definition stay as they are."""
        occ = self.occurrences[name]
        if pivot is None:
            pivot = self.points(name).mean(axis=0)
        occ["pose"] = pose_from(translation, axis, angle, pivot) @ occ["pose"]

    def edit_definition(
        self, definition, translation=(0, 0, 0), axis=(0, 0, 1), angle=0.0
    ):
        """Change the part itself, and with it every occurrence."""
        d = self.definitions[definition]
        d["points"] = transform(d["points"], pose_from(translation, axis, angle))
        d["shape"] = None

    def set_flags(self, name, **flags):
        unknown = set(flags) - {"visible", "suppressed", "grounded"}
        if unknown:
            raise KeyError(sorted(unknown))
        self.occurrences[name].update(flags)

    def browser(self):
        """Definitions with their occurrences, poses and states."""
        return {
            d: [
                dict(
                    name=n,
                    translation=o["pose"][:3, 3].tolist(),
                    visible=o["visible"],
                    suppressed=o["suppressed"],
                    grounded=o["grounded"],
                )
                for n, o in self.occurrences.items()
                if o["definition"] == d
            ]
            for d in self.definitions
        }

    def points(self, name):
        occ = self.occurrences[name]
        return transform(self.definitions[occ["definition"]]["points"], occ["pose"])

    def active(self):
        return [n for n, o in self.occurrences.items() if not o["suppressed"]]

    # -- mates -------------------------------------------------------------------
    def mate(self, kind, first, second, value: float = 0.0):
        """``first``/``second`` are ``(occurrence, point, direction)`` in the
        definition's coordinates: a plane (point, normal) or an axis (point,
        direction). ``value`` is the offset distance or the angle in degrees."""
        if kind not in MATE_KINDS:
            raise ValueError(f"mate kind must be one of {MATE_KINDS}")
        sides = []
        for occ, point, direction in (first, second):
            if occ not in self.occurrences:
                raise KeyError(occ)
            d = np.asarray(direction, float)
            sides.append((occ, np.asarray(point, float), d / np.linalg.norm(d)))
        self.mates.append(dict(kind=kind, sides=sides, value=float(value)))
        return len(self.mates) - 1

    def _residual(self, poses):
        out = []
        for m in self.mates:
            (a, pa, da), (b, pb, db) = m["sides"]
            p = transform(pa, poses[a])
            q = transform(pb, poses[b])
            u = poses[a][:3, :3] @ da
            v = poses[b][:3, :3] @ db
            if m["kind"] in ("coincident", "offset"):  # planes face to face
                out += list(np.cross(u, v))
                out.append(float((q - p) @ u) - m["value"])
            elif m["kind"] == "concentric":
                out += list(np.cross(u, v))
                out += list(np.cross(q - p, u))
            else:
                out.append(float(u @ v) - np.cos(np.radians(m["value"])))
        return np.array(out, float)

    def _free(self):
        return [
            n for n in self.active() if not self.occurrences[n]["grounded"]
        ]

    def _apply(self, free, x, base):
        poses = dict(base)
        for k, name in enumerate(free):
            t, w = x[6 * k : 6 * k + 3], x[6 * k + 3 : 6 * k + 6]
            angle = np.linalg.norm(w)
            turn = np.eye(4)
            if angle > 1e-12:
                centre = transform(
                    self.definitions[self.occurrences[name]["definition"]][
                        "points"
                    ].mean(axis=0),
                    base[name],
                )
                turn = pose_from((0, 0, 0), w / angle, np.degrees(angle), centre)
            turn[:3, 3] += t
            poses[name] = turn @ base[name]
        return poses

    def _jacobian(self, free, base, h=1e-6):
        n = 6 * len(free)
        r0 = self._residual(base)
        J = np.zeros((len(r0), n))
        for k in range(n):
            x = np.zeros(n)
            x[k] = h
            J[:, k] = (self._residual(self._apply(free, x, base)) - r0) / h
        return J

    def solve(self, max_iter: int = 50) -> dict:
        """Move the free occurrences to satisfy the mates; report the freedom
        left and redundant mate equations."""
        free = self._free()
        poses = {n: o["pose"] for n, o in self.occurrences.items()}
        for _ in range(max_iter):
            r = self._residual(poses)
            if not len(r) or np.linalg.norm(r) < 1e-9 or not free:
                break
            step = np.linalg.lstsq(self._jacobian(free, poses), -r, rcond=1e-6)[0]
            poses = self._apply(free, step, poses)
        r = self._residual(poses)
        converged = bool(not len(r) or np.linalg.norm(r) < 1e-6)
        if converged:
            for name in free:
                self.occurrences[name]["pose"] = poses[name]
        n = 6 * len(free)
        J = self._jacobian(free, poses) if len(r) and free else np.zeros((len(r), n))
        sing, vt = (
            np.linalg.svd(J)[1:] if J.size else (np.zeros(0), np.eye(n))
        )
        rank = int(np.sum(sing > 1e-5))
        # Each plane or axis mate writes a cross product (2 independent rows).
        wanted = sum(
            {"coincident": 3, "offset": 3, "concentric": 4, "angle": 1}[m["kind"]]
            for m in self.mates
        )
        motion = []
        for row in vt[rank:]:
            for k, name in enumerate(free):
                t, w = row[6 * k : 6 * k + 3], row[6 * k + 3 : 6 * k + 6]
                if np.linalg.norm(w) > 1e-3:
                    motion.append((name, "turns about", (w / np.linalg.norm(w)).tolist()))
                elif np.linalg.norm(t) > 1e-3:
                    motion.append(
                        (name, "slides along", (t / np.linalg.norm(t)).tolist())
                    )
        return dict(
            converged=converged,
            residual=float(np.linalg.norm(r)) if len(r) else 0.0,
            dof=n - rank,
            redundant=max(wanted - rank, 0),
            free_motion=motion,
        )

    # -- clearance -----------------------------------------------------------------
    def _surface(self, name):
        d = self.definitions[self.occurrences[name]["definition"]]
        return mio.Mesh(self.points(name), [("triangle", d["triangles"])])

    def candidates(self, gap: float = 0.0) -> list:
        """Pairs whose bounding boxes come within ``gap`` (broad phase)."""
        boxes = {n: (p.min(0), p.max(0)) for n in self.active() for p in [self.points(n)]}
        names = sorted(boxes)
        return [
            (a, b)
            for i, a in enumerate(names)
            for b in names[i + 1 :]
            if np.all(boxes[a][0] <= boxes[b][1] + gap)
            and np.all(boxes[b][0] <= boxes[a][1] + gap)
        ]

    def clearance(self, a, b, tolerance: float = 1e-3, spacing=None) -> dict:
        """Signed gap between two occurrences: negative is penetration.

        CAD shapes are measured exactly; meshes by sampling both surfaces at
        ``spacing`` (the labelled tolerance).
        """
        shapes = [
            self.definitions[self.occurrences[n]["definition"]]["shape"]
            for n in (a, b)
        ]
        if all(s is not None for s in shapes):
            value, method = self._exact(a, b, shapes), "exact CAD"
        else:
            pa, pb = self.points(a), self.points(b)
            size = float(
                max(np.ptp(pa, axis=0).max(), np.ptp(pb, axis=0).max()) or 1.0
            )
            spacing = spacing or size / 20
            value = np.inf
            for one, other in ((a, b), (b, a)):
                d = self.definitions[self.occurrences[one]["definition"]]
                pts = _sample(self.points(one), d["triangles"], spacing)
                probe = mio.Mesh(pts, [("vertex", np.arange(len(pts))[:, None])])
                out = mio.distance_to_surface(
                    probe, self._surface(other), watertight_check="off"
                )
                key = next(k for k in out.point_data if "distance" in k)
                value = min(value, float(np.min(out.point_data[key])))
            method = f"mesh sampling, tolerance {spacing:.3g}"
        kind = (
            "penetration"
            if value < -tolerance
            else "touching" if value <= tolerance else "clearance"
        )
        return dict(pair=(a, b), value=value, kind=kind, method=method)

    def _exact(self, a, b, shapes):
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape

        import cadquery as cq
        from OCP.gp import gp_Trsf

        moved = []
        for name, shape in zip((a, b), shapes):
            pose = self.occurrences[name]["pose"]
            u, _, vt = np.linalg.svd(pose[:3, :3])  # exactly orthonormal
            trsf = gp_Trsf()
            trsf.SetValues(*np.column_stack([u @ vt, pose[:3, 3]]).ravel().tolist())
            moved.append(shape.moved(cq.Location(trsf)))
        common = moved[0].intersect(moved[1])
        volume = sum(s.Volume() for s in common.Solids())
        if volume > 1e-9:
            # How deep: the smallest side of the overlap's box.
            box = common.BoundingBox()
            return -float(min(box.xlen, box.ylen, box.zlen))
        return float(
            BRepExtrema_DistShapeShape(moved[0].wrapped, moved[1].wrapped).Value()
        )

    def interference(self, tolerance: float = 1e-3, gap: float = 0.0) -> list:
        return [
            self.clearance(a, b, tolerance)
            for a, b in self.candidates(max(gap, tolerance))
        ]

    # -- motion ------------------------------------------------------------------
    def sweep(
        self,
        name,
        axis_point,
        axis_direction,
        start: float,
        end: float,
        against=None,
        *,
        steps: int = 24,
        tolerance: float = 0.1,
    ) -> dict:
        """Turn one occurrence about an axis (degrees) and find the first angle
        where it penetrates, refined to ``tolerance`` degrees.  The report's
        interval can be passed back as ``start``/``end`` to refine further."""
        occ = self.occurrences[name]
        rest = occ["pose"].copy()
        others = [n for n in (against or self.active()) if n != name]

        def evaluate(angle):
            occ["pose"] = pose_from((0, 0, 0), axis_direction, angle, axis_point) @ rest
            values = [
                self.clearance(name, other, 1e-6)["value"]
                for other in others
                if (tuple(sorted((name, other))) in self.candidates())
            ]
            worst = min(values, default=1.0)
            return -1.0 if worst < -1e-4 else 1.0

        try:
            return sweep_collision(
                evaluate, start, end, steps=steps, refine_tol=tolerance
            )
        finally:
            occ["pose"] = rest

    def merged(self):
        """The visible occurrences as one mesh with an ``occurrence`` id."""
        names = [n for n in self.active() if self.occurrences[n]["visible"]]
        meshes = []
        for k, name in enumerate(names):
            mesh = self._surface(name)
            mesh.cell_data = {"occurrence": [np.full(len(mesh.cells[0]), k)]}
            meshes.append(mesh)
        if not meshes:
            raise ValueError("no visible occurrence")
        return meshes[0] if len(meshes) == 1 else mio.merge(meshes)


__all__ = ["Assembly", "MATE_KINDS", "pose_from", "transform"]
