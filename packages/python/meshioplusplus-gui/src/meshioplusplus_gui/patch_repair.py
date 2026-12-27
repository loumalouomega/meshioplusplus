"""Local repair of a triangle patch with locks, alternatives and one commit
(roadmap 20.22).  No Qt.

Edits work on a disposable copy.  Every cell and point of the copy remembers
where it came from, so fields and named sets follow by their parent, and what
cannot follow is reported before anything is committed.
"""

from __future__ import annotations

import numpy as np

import meshioplusplus as mio

from .idealisation import closest_on_triangles


def min_angles(points, triangles) -> np.ndarray:
    """The smallest angle of every triangle, in degrees."""
    p = np.asarray(points, float)[np.asarray(triangles, int)]
    out = np.full(len(p), 180.0)
    for k in range(3):
        a = p[:, (k + 1) % 3] - p[:, k]
        b = p[:, (k + 2) % 3] - p[:, k]
        cos = np.einsum("ij,ij->i", a, b) / np.maximum(
            np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1), 1e-30
        )
        out = np.minimum(out, np.degrees(np.arccos(np.clip(cos, -1, 1))))
    return out


class Patch:
    """A repair region of one triangle block."""

    def __init__(self, mesh, cells, *, locked=(), lock_perimeter=True, lock_sets=True):
        blocks = [b for b in mesh.cells if b.type == "triangle"]
        if len(mesh.cells) != 1 or not blocks:
            raise ValueError("patch repair works on a single triangle block")
        self.original = mesh
        self.points = np.array(mesh.points, float, copy=True)
        if self.points.shape[1] < 3:
            self.points = np.pad(self.points, ((0, 0), (0, 3 - self.points.shape[1])))
        self.tris = np.array(blocks[0].data, int, copy=True)
        self.parent = np.arange(len(self.tris))
        #: node -> (node, node, t) it was interpolated from
        self.source = [(i, i, 0.0) for i in range(len(self.points))]
        self.cells = sorted({int(c) for c in cells})
        if not self.cells:
            raise ValueError("the patch needs at least one cell")
        self.locked = {int(n) for n in locked}
        if lock_perimeter:
            self.locked |= self.perimeter()
        if lock_sets:
            for members in (mesh.point_sets or {}).values():
                self.locked |= {int(n) for n in np.ravel(members)}
        self.log: list = []

    # -- the patch ------------------------------------------------------------------
    def _edges(self, rows):
        out: dict = {}
        for i in rows:
            t = self.tris[i]
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                out.setdefault((min(a, b), max(a, b)), []).append(i)
        return out

    def perimeter(self) -> set:
        edges = self._edges(self.cells)
        return {int(n) for e, o in edges.items() if len(o) == 1 for n in e}

    def nodes(self) -> set:
        return {int(n) for n in self.tris[self.cells].ravel()}

    def quality(self) -> float:
        """The smallest angle in the patch."""
        return float(min_angles(self.points, self.tris[self.cells]).min())

    def deviation(self) -> float:
        """How far patch nodes and centroids have left the original surface."""
        probes = np.vstack(
            [
                self.points[sorted(self.nodes())],
                self.points[self.tris[self.cells]].mean(axis=1),
            ]
        )
        original = np.asarray(self.original.points, float)
        original = np.pad(original, ((0, 0), (0, 3 - original.shape[1])))
        surface = original[np.asarray(self.original.cells[0].data)]
        return float(closest_on_triangles(probes, surface)[1].max())

    def summary(self) -> dict:
        return dict(
            min_quality=self.quality(),
            max_deviation=self.deviation(),
            element_count=len(self.cells),
        )

    def copy(self) -> "Patch":
        other = object.__new__(Patch)
        other.__dict__.update(
            original=self.original,
            points=self.points.copy(),
            tris=self.tris.copy(),
            parent=self.parent.copy(),
            source=list(self.source),
            cells=list(self.cells),
            locked=set(self.locked),
            log=list(self.log),
        )
        return other

    # -- moves --------------------------------------------------------------------------
    def drag(self, node: int, target, *, along: str = "surface", axis=None):
        """Move a free node along the original surface, an axis, or freely."""
        if node in self.locked:
            raise ValueError(f"node {node} is locked")
        if node not in self.nodes():
            raise ValueError(f"node {node} is outside the patch")
        p = self.points[node]
        target = np.pad(np.asarray(target, float), (0, 3))[:3]
        if along == "axis":
            a = np.asarray(axis, float)
            a = a / np.linalg.norm(a)
            new = p + ((target - p) @ a) * a
        elif along == "surface":
            original = np.asarray(self.original.points, float)
            original = np.pad(original, ((0, 0), (0, 3 - original.shape[1])))
            tri = original[np.asarray(self.original.cells[0].data)]
            new = closest_on_triangles(target[None], tri)[0][0]
        elif along == "free":
            new = target
        else:
            raise ValueError("along is surface, axis or free")
        before = self.points[node].copy()
        self.points[node] = new
        rows = np.flatnonzero((self.tris == node).any(axis=1))
        old_normals = _normals(
            np.where(np.arange(len(self.points))[:, None] == node, before, self.points),
            self.tris[rows],
        )
        if np.any(
            np.einsum("ij,ij->i", old_normals, _normals(self.points, self.tris[rows]))
            <= 0
        ):
            self.points[node] = before
            raise ValueError("that move inverts a triangle")
        self.log.append(
            (
                "drag",
                int(node),
                target.tolist(),
                along,
                None if axis is None else list(axis),
            )
        )
        return self.summary()

    def smooth(self, iterations: int = 10):
        """Tangent-plane Laplacian smoothing of the free patch nodes."""
        free = sorted(self.nodes() - self.locked)
        near: dict = {n: set() for n in free}
        for t in self.tris:
            for k in range(3):
                if int(t[k]) in near:
                    near[int(t[k])].update(int(x) for x in t if x != t[k])
        for _ in range(iterations):
            for n in free:
                rows = np.flatnonzero((self.tris == n).any(axis=1))
                normal = _normals(self.points, self.tris[rows]).sum(axis=0)
                normal /= max(np.linalg.norm(normal), 1e-30)
                move = self.points[sorted(near[n])].mean(axis=0) - self.points[n]
                self.points[n] = self.points[n] + move - (move @ normal) * normal
        self.log.append(("smooth", iterations))
        return self.summary()

    def swap(self, a: int, b: int):
        rows = [i for i in self.cells if a in self.tris[i] and b in self.tris[i]]
        if len(rows) != 2:
            raise ValueError("swap needs an edge inside the patch")
        one, two = rows
        c = next(int(v) for v in self.tris[one] if v not in (a, b))
        d = next(int(v) for v in self.tris[two] if v not in (a, b))
        # keep the winding: walk the first triangle from a to b
        t = list(self.tris[one])
        if t[(t.index(a) + 1) % 3] != b:
            a, b = b, a
        new = np.array([[c, a, d], [d, b, c]])
        if np.any(
            np.einsum(
                "ij,ij->i",
                _normals(self.points, new),
                _normals(self.points, self.tris[rows]),
            )
            <= 0
        ):
            raise ValueError("that swap inverts a triangle")
        self.tris[one], self.tris[two] = new
        self.log.append(("swap", int(a), int(b)))
        return self.summary()

    def split(self, a: int, b: int):
        rows = [i for i in self.cells if a in self.tris[i] and b in self.tris[i]]
        if not rows:
            raise ValueError("no such edge in the patch")
        node = len(self.points)
        self.points = np.vstack([self.points, (self.points[a] + self.points[b]) / 2])
        self.source.append((int(a), int(b), 0.5))
        for i in rows:
            first, second = self.tris[i].copy(), self.tris[i].copy()
            first[first == b] = node
            second[second == a] = node
            self.tris[i] = first
            self.tris = np.vstack([self.tris, second])
            self.parent = np.append(self.parent, self.parent[i])
            self.cells.append(len(self.tris) - 1)
        self.log.append(("split", int(a), int(b)))
        return self.summary()

    def collapse(self, a: int, b: int):
        """Merge node ``b`` into ``a``; a locked ``b`` refuses."""
        if b in self.locked:
            raise ValueError(f"node {b} is locked")
        rows = [i for i in self.cells if a in self.tris[i] and b in self.tris[i]]
        if not rows:
            raise ValueError("no such edge in the patch")
        keep = np.ones(len(self.tris), bool)
        keep[rows] = False
        tris = self.tris.copy()
        tris[tris == b] = a
        moved = np.flatnonzero((self.tris == b).any(axis=1) & keep)
        if np.any(
            np.einsum(
                "ij,ij->i",
                _normals(self.points, tris[moved]),
                _normals(self.points, self.tris[moved]),
            )
            <= 0
        ):
            raise ValueError("that collapse inverts a triangle")
        new_index = np.cumsum(keep) - 1
        self.cells = [int(new_index[i]) for i in self.cells if keep[i]]
        self.tris, self.parent = tris[keep], self.parent[keep]
        self.log.append(("collapse", int(a), int(b)))
        return self.summary()

    def replay(self, log, node_map=None):
        """Apply a recorded sequence, renaming nodes through ``node_map``."""
        m = node_map or {}

        def at(n):
            return m.get(n, n)

        for step in log:
            op, *args = step
            if op == "drag":
                node, target, along, axis = args
                self.drag(at(node), target, along=along, axis=axis)
            elif op == "smooth":
                self.smooth(args[0])
            else:
                getattr(self, op)(at(args[0]), at(args[1]))
        return self.summary()

    # -- alternatives and commit -----------------------------------------------------------
    def alternatives(self) -> list:
        """Trial repairs of the worst triangle, ranked by worst angle, then
        deviation, then count; refused ones are listed with the reason."""
        angles = min_angles(self.points, self.tris[self.cells])
        worst = self.cells[int(np.argmin(angles))]
        t = [int(v) for v in self.tris[worst]]
        edges = sorted(
            [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])],
            key=lambda e: np.linalg.norm(self.points[e[0]] - self.points[e[1]]),
        )
        short, long = edges[0], edges[-1]
        trials = [
            ("smooth", lambda p: p.smooth()),
            (f"swap {long[0]}-{long[1]}", lambda p: p.swap(*long)),
            (f"split {long[0]}-{long[1]}", lambda p: p.split(*long)),
            (f"collapse {short[0]}-{short[1]}", lambda p: p.collapse(*short)),
            (f"collapse {short[1]}-{short[0]}", lambda p: p.collapse(*short[::-1])),
        ]
        good, refused = [], []
        for name, run in trials:
            trial = self.copy()
            try:
                stats = run(trial)
            except (ValueError, StopIteration) as exc:
                refused.append(dict(name=name, reason=str(exc)))
                continue
            good.append(dict(name=name, patch=trial, **stats))
        good.sort(
            key=lambda c: (-c["min_quality"], c["max_deviation"], c["element_count"])
        )
        return good + refused

    def transfers(self) -> dict:
        """What happens to fields and named sets, per affected entity."""
        mesh = self.original
        before = set(range(len(mesh.cells[0])))
        lost = sorted(before - set(self.parent.tolist()))
        new = [
            i for i in range(len(self.tris)) if i >= len(before) or i != self.parent[i]
        ]
        gone_nodes = sorted(
            {int(n) for n in np.asarray(mesh.cells[0].data).ravel()}
            - {int(n) for n in self.tris.ravel()}
        )
        unsupported = []
        for name, blocks in (mesh.cell_sets or {}).items():
            members = {int(i) for i in np.ravel(blocks[0])}
            if members and members <= set(lost):
                unsupported.append(f"cell set {name!r} would become empty")
        for name, members in (mesh.point_sets or {}).items():
            if set(np.ravel(members).tolist()) & set(gone_nodes):
                unsupported.append(f"point set {name!r} loses nodes")
        return dict(
            removed_cells=lost,
            new_cells=new,
            removed_nodes=gone_nodes,
            interpolated_nodes=list(range(len(mesh.points), len(self.points))),
            fields=sorted([*mesh.point_data, *mesh.cell_data]),
            unsupported=unsupported,
        )

    def result(self, decisions=()):
        """The repaired mesh; every unsupported transfer needs a decision
        naming it in ``decisions``."""
        report = self.transfers()
        open_ = [u for u in report["unsupported"] if u not in decisions]
        if open_:
            raise ValueError("decide first: " + "; ".join(open_))
        mesh = self.original
        used = np.unique(self.tris)
        index = np.full(len(self.points), -1)
        index[used] = np.arange(len(used))
        a, b, t = (np.array(x) for x in zip(*[self.source[i] for i in used]))
        point_data = {}
        for name, values in mesh.point_data.items():
            v = np.asarray(values)
            w = t.reshape((-1,) + (1,) * (v.ndim - 1))
            out = (1 - w) * v[a] + w * v[b]
            point_data[name] = out.astype(v.dtype)
        cell_data = {
            k: [np.asarray(v[0])[self.parent]] for k, v in mesh.cell_data.items()
        }
        sets = {
            name: [np.flatnonzero(np.isin(self.parent, np.ravel(blocks[0])))]
            for name, blocks in (mesh.cell_sets or {}).items()
        }
        point_sets = {
            name: index[np.ravel(members)][index[np.ravel(members)] >= 0]
            for name, members in (mesh.point_sets or {}).items()
        }
        points = self.points[used]
        if np.asarray(mesh.points).shape[1] < 3:
            points = points[:, : np.asarray(mesh.points).shape[1]]
        return mio.Mesh(
            points,
            [("triangle", index[self.tris])],
            point_data=point_data,
            cell_data=cell_data,
            cell_sets=sets,
            point_sets=point_sets,
        )


def _normals(points, triangles):
    p = np.asarray(points)[np.asarray(triangles)]
    return np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])


def seed_patch(mesh, seeds=None, *, below: float = 20.0, rings: int = 1) -> list:
    """Cells around the seeds, or around every triangle with an angle under
    ``below`` degrees, grown by ``rings`` of neighbours."""
    tris = np.asarray(mesh.cells[0].data)
    if seeds is None:
        seeds = np.flatnonzero(min_angles(mesh.points, tris) < below).tolist()
    cells = {int(c) for c in seeds}
    for _ in range(rings):
        nodes = set(tris[sorted(cells)].ravel().tolist())
        cells |= {
            int(i) for i in np.flatnonzero(np.isin(tris, list(nodes)).any(axis=1))
        }
    return sorted(cells)


__all__ = ["Patch", "min_angles", "seed_patch"]
