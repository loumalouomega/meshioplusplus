"""Find the cell facet a file names by its nodes.

The Python twin of ``detail/facet_index.hpp``: LS-DYNA segments, FEBio
surfaces and Elmer boundary elements name a facet by its node list, and a
``side`` region names it by (global cell, local facet) -- faces for a 3-D cell,
edges for a 2-D one (``doc/regions.md``).
"""

from __future__ import annotations

from ._skin import _CELL_FACES
from ._surface import _CELL_EDGES


class FacetHit:
    """The owners of one facet: the first two in block-major order, and how many."""

    __slots__ = ("first", "second", "count")

    def __init__(self, owner):
        self.first = owner
        self.second = None
        self.count = 1


class FacetIndex:
    """Sorted-corner lookup of every facet of a mesh.

    ``solid_faces``: the faces of every 3-D cell. ``surface_edges``: the edges
    of every 2-D cell. ``surface_self``: a ``triangle``/``quad`` cell's own face
    as facet 0 (not a side-region facet; LS-DYNA shells and FEBio shell
    surfaces use it).
    """

    def __init__(self, mesh, solid_faces=True, surface_edges=True, surface_self=False):
        self._map = {}
        base = 0
        for block in mesh.cells:
            data = block.data
            faces = _CELL_FACES.get(block.type) if solid_faces else None
            edges = _CELL_EDGES.get(block.type) if surface_edges else None
            is_self = surface_self and block.type in ("triangle", "quad")
            if isinstance(data, list) or not (faces or edges or is_self):
                base += len(data)
                continue
            for r, row in enumerate(data.tolist()):
                g = base + r
                if faces:
                    for k, (_, ncorner, local) in enumerate(faces):
                        self._add(
                            tuple(sorted(row[i] for i in local[:ncorner])), (g, k)
                        )
                    continue
                if is_self:
                    self._add(tuple(sorted(row)), (g, 0))
                if edges:
                    for k, (_, _, local) in enumerate(edges):
                        self._add(tuple(sorted((row[local[0]], row[local[1]]))), (g, k))
            base += len(data)

    def _add(self, key, owner):
        hit = self._map.get(key)
        if hit is None:
            self._map[key] = FacetHit(owner)
            return
        if hit.count == 1:
            hit.second = owner
        hit.count += 1

    def find(self, corners):
        """The :class:`FacetHit` of the facet with these corner nodes, or ``None``."""
        return self._map.get(tuple(sorted(int(c) for c in corners)))

    def __len__(self):
        return len(self._map)


def facet_nodes(mesh, cell, facet):
    """``(facet_type, nodes)`` of one side facet, or ``None`` when it does not exist."""
    base = 0
    for block in mesh.cells:
        n = len(block.data)
        if cell < base + n:
            if facet < 0:
                return None
            if isinstance(block.data, list):
                # A polyhedron's facet k is its face k; a polygon's its edge k,
                # from node k to node k + 1 (the core's facet_nodes rule).
                row = block.data[cell - base]
                if facet >= len(row):
                    return None
                if block.type.startswith("polyhedron"):
                    nodes = [int(v) for v in row[facet]]
                    ftype = {3: "triangle", 4: "quad"}.get(len(nodes), "polygon")
                    return ftype, nodes
                return "line", [int(row[facet]), int(row[(facet + 1) % len(row)])]
            row = block.data[cell - base]
            table = _CELL_FACES.get(block.type) or _CELL_EDGES.get(block.type)
            if not table or facet >= len(table):
                return None
            ftype, _, local = table[facet]
            return ftype, [int(row[i]) for i in local]
        base += n
    return None


def attach_side_of(mesh, facet_blocks):
    """Give the facet blocks ``facet_blocks`` (indices into ``mesh.cells``)
    ``cell_data["meshio:side_of"]``: each facet's ``(global_cell, local_facet)``
    owner found by its corners, ``(-1, -1)`` on every other row and block
    (``doc/mesh_data_model.md``). Does nothing when ``facet_blocks`` is empty or
    the array already exists. Returns how many facets matched no cell.

    The Python twin of ``detail/side_of_tagging.hpp``; readers of formats that
    store data on facets (CGNS ``FaceCenter``, UGRID ``location="face"``) call it.
    """
    import numpy as np

    from ._gradient import _corner_count

    if not facet_blocks or "meshio:side_of" in mesh.cell_data:
        return 0
    index = FacetIndex(mesh)
    blocks, missing = [], 0
    for b, block in enumerate(mesh.cells):
        so = np.full((len(block.data), 2), -1, dtype=np.int64)
        corners = _corner_count(block.type)
        if b in facet_blocks and not isinstance(block.data, list) and 2 <= corners <= 4:
            for c, row in enumerate(np.asarray(block.data)[:, :corners].tolist()):
                hit = index.find(row)
                if hit is None:
                    missing += 1
                else:
                    so[c] = hit.first
        blocks.append(so)
    mesh.cell_data["meshio:side_of"] = blocks
    return missing
