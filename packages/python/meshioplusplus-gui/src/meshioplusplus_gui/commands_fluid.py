"""Fluid passage extraction with named ports and interface imprinting
(roadmap 20.17)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import meshioplusplus as mio

from . import shared_topology as st

ROLES = ("inlet", "outlet", "wall", "coupled")


class FluidCommands:
    def _shell_rows(self, documents, tolerance):
        """Merged points, triangles (shared walls removed) and each triangle's
        ``(document, cell)`` source."""
        names = sorted(documents or self.documents)
        parts = {n: np.asarray(self.documents[n].mesh.points, float) for n in names}
        points, maps = st.merge_nodes(parts, tolerance)
        faces = {}
        for n in names:
            rows, offset = [], 0
            for block in self.documents[n].mesh.cells:
                if block.dim == 2:
                    rows.extend(
                        (offset + k, tuple(int(i) for i in r))
                        for k, r in enumerate(np.asarray(block.data))
                    )
                offset += len(block.data)
            faces[n] = rows
        rows_only = {n: [f for _, f in v] for n, v in faces.items()}
        shared = st.shared_faces(rows_only, maps)
        tris, source = [], []
        for n in names:
            for cell, f in faces[n]:
                if st.face_key(maps[n][list(f)]) in shared:
                    continue
                for t in st.triangulate([tuple(int(i) for i in maps[n][list(f)])]):
                    tris.append(t)
                    source.append((n, cell))
        pts3 = np.zeros((len(points), 3))
        pts3[:, : np.asarray(points).shape[1]] = points
        return pts3, np.array(tris, int).reshape(-1, 3), source

    def port_candidates(self, documents=None, tolerance: float = 1e-9) -> list:
        """The openings of the shell, in the order ``extract_passage`` numbers
        them, with their centres and sizes."""
        pts, groups = self._leak_groups(documents, tolerance)
        return [
            dict(
                leak=k,
                centre=pts[g["nodes"]].mean(axis=0).tolist(),
                edges=len(g["edges"]),
                size=float(np.ptp(pts[g["nodes"]], axis=0).max()),
            )
            for k, g in enumerate(groups)
        ]

    def extract_passage(
        self,
        seed,
        ports: dict,
        documents=None,
        tolerance: float = 1e-9,
        name: str = "passage",
    ) -> dict:
        """Cap the named ports and keep the cavity around ``seed``.

        ``ports`` is ``{name: (role, leak)}`` with ``leak`` from
        :meth:`port_candidates`. Any opening that is not a port stops the
        extraction and the error carries the path from the seed to it. The new
        document has one ``cell_sets`` entry per patch and the inventory gives
        role, area, outward normal and source cells.
        """
        unknown = [r for r, _ in ports.values() if r not in ROLES]
        if unknown:
            raise ValueError(f"port roles are {ROLES}, not {unknown}")
        pts, tris, source = self._shell_rows(documents, tolerance)
        _, groups = self._leak_groups(documents, tolerance)
        used = {int(k) for _, k in ports.values()}
        if len(used) != len(ports):
            raise ValueError("two ports name the same opening")
        if any(not 0 <= k < len(groups) for k in used):
            raise ValueError("a port names an opening that does not exist")
        stray = [k for k in range(len(groups)) if k not in used]
        if stray:
            centre = pts[groups[stray[0]]["nodes"]].mean(axis=0)
            path = st.leak_path(pts, seed, centre)
            raise LeakError(
                f"{len(stray)} opening(s) are not ports; the first leaks near "
                f"{np.round(centre, 4).tolist()}",
                path.tolist(),
            )
        labels_of = [None] * len(tris)
        all_tris, all_pts = [tuple(map(int, t)) for t in tris], list(pts)
        for port, (_, leak) in ports.items():
            cap_pts, cap_tris = st.cap_triangles(pts, groups[int(leak)]["edges"])
            nodes = sorted({n for e in groups[int(leak)]["edges"] for n in e})
            hub = len(all_pts)
            all_pts.append(cap_pts[-1])
            for t in cap_tris:
                all_tris.append(tuple(hub if i == len(nodes) else nodes[i] for i in t))
                labels_of.append(port)
                source.append(("cap", port))
        all_pts, all_tris = np.asarray(all_pts), np.asarray(all_tris, int)
        kept = st.cavity_shells(all_pts, all_tris, [seed])[0]
        if not kept:
            raise ValueError("the seed lies outside every closed shell")
        shell = st.shell_components(all_tris)
        rows = np.flatnonzero(shell == kept[-1][0])
        tri = _oriented(all_pts, all_tris[rows], seed)
        patch = [labels_of[r] or "wall" for r in rows]
        nodes = np.unique(tri)
        remap = {n: k for k, n in enumerate(nodes)}
        mesh = mio.Mesh(
            all_pts[nodes],
            [("triangle", np.vectorize(remap.get)(tri))],
        )
        names = ["wall", *ports]
        mesh.cell_data["patch"] = [np.array([names.index(p) for p in patch])]
        mesh.cell_sets = {
            n: [np.array([i for i, p in enumerate(patch) if p == n], int)]
            for n in names
        }
        corners = all_pts[tri]
        normals = np.cross(
            corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        )
        inventory = []
        for n in names:
            mask = np.array([p == n for p in patch])
            if not mask.any():
                continue
            total = normals[mask].sum(axis=0)
            length = np.linalg.norm(total)
            inventory.append(
                dict(
                    name=n,
                    role="wall" if n == "wall" else ports[n][0],
                    area=float(np.linalg.norm(normals[mask], axis=1).sum() / 2),
                    normal=(total / length if length > 1e-12 else total).tolist(),
                    source_faces=sorted(
                        {f"{source[r][0]}:{source[r][1]}" for r in rows[mask]}
                    ),
                )
            )
        doc = self.add(mesh, self._unique(name))
        self.__dict__.setdefault("_patch_inventories", {})[doc.name] = (
            st.build_patch_inventory(inventory)
        )
        voids = self.preview_cavities([seed], documents, tolerance).get("voids", [])
        return dict(
            document=doc.name,
            patches=self._patch_inventories[doc.name],
            trapped_voids=len(voids),
        )

    def export_patch_inventory(self, path, document=None) -> Path:
        doc = self._require(document)
        inventory = self.__dict__.get("_patch_inventories", {}).get(doc.name)
        if inventory is None:
            raise ValueError("this document has no patch inventory")
        path = Path(path)
        path.write_text(json.dumps(inventory, indent=2), encoding="utf-8")
        return path

    def imprint_interfaces(
        self, documents, *, separate: bool = False, sliver: float = 0.0
    ) -> dict:
        """Split the faces of two or more CAD solids where they touch so the
        interfaces match.

        ``separate`` keeps each solid's own copy of the interface instead of
        sharing it. Returns the shared and duplicate walls and the slivers
        (faces narrower than ``sliver``) a mesher would meet.
        """
        import cadquery as cq
        from OCP.BOPAlgo import BOPAlgo_Builder

        from . import simplification, solid

        parts = [self._cad_part(n) for n in documents]
        if len(parts) < 2:
            raise ValueError("choose two or more CAD documents")
        builder = BOPAlgo_Builder()
        for _, part in parts:
            builder.AddArgument(part.shape.wrapped)
        builder.SetNonDestructive(True)
        builder.Perform()
        if builder.HasErrors():
            raise ValueError("the kernel could not imprint these solids")
        images = []
        for _, part in parts:
            found = [cq.Shape.cast(s) for s in builder.Modified(part.shape.wrapped)]
            images.append(found or [part.shape])
        owners = {}
        for k, solids in enumerate(images):
            for s in solids:
                for f in s.Faces():
                    owners.setdefault(f.hashCode(), (f, set()))[1].add(k)
        shared = [f for f, k in owners.values() if len(k) > 1]
        duplicates = _coincident(owners)
        narrow = [
            f
            for f, _ in owners.values()
            if sliver
            and 2 * f.Area() / sum(e.Length() for e in f.Edges()) < sliver
        ]
        names = []
        for (doc, part), solids in zip(parts, images):
            shape = solids[0] if len(solids) == 1 else cq.Compound.makeCompound(solids)
            if separate:
                shape = shape.copy()
            mesh = solid.build([], solid.snapshot(shape))
            self._replace(doc, mesh, label="imprint interfaces")
            names.append(doc.name)
        return dict(
            shared_faces=len(shared),
            shared_area=float(sum(f.Area() for f in shared)),
            duplicate_walls=duplicates,
            slivers=len(narrow),
            separate=separate,
            documents=names,
        )


class LeakError(ValueError):
    """An opening that is not a named port; ``path`` leads from the seed."""

    def __init__(self, message, path):
        super().__init__(message)
        self.path = path


def _oriented(points, triangles, seed):
    """Triangles wound so their normals point out of the cavity."""
    tri = triangles.copy()
    # Make neighbours agree, then fix the global sign with the signed volume.
    edges: dict = {}
    for i, t in enumerate(tri):
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            edges.setdefault((min(a, b), max(a, b)), []).append(i)
    done, stack = {0}, [0]
    while stack:
        i = stack.pop()
        t = tri[i]
        directed = {(t[0], t[1]), (t[1], t[2]), (t[2], t[0])}
        for a, b in list(directed):
            for j in edges[(min(a, b), max(a, b))]:
                if j in done:
                    continue
                u = tri[j]
                if (a, b) in {(u[0], u[1]), (u[1], u[2]), (u[2], u[0])}:
                    tri[j] = u[::-1]
                done.add(j)
                stack.append(j)
    c = points[tri] - np.asarray(seed, float)
    volume = np.einsum("ij,ij->i", c[:, 0], np.cross(c[:, 1], c[:, 2])).sum()
    return tri if volume > 0 else tri[:, ::-1]


def _coincident(owners) -> int:
    """Pairs of different faces that occupy the same place."""
    seen = {}
    for f, _ in owners.values():
        key = tuple(np.round([*f.Center().toTuple(), f.Area()], 6))
        seen[key] = seen.get(key, 0) + 1
    return sum(n - 1 for n in seen.values() if n > 1)
