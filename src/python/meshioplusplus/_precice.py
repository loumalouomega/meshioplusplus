"""preCICE bridge (roadmap 4.16): a mesh, or one region of it, as a coupling mesh.

preCICE couples solvers through meshes each of them registers: vertices, and the
edges, triangles, quadrilaterals and tetrahedra a projection or cell interpolation
needs. The payload (:func:`_to_precice_payload`) imports nothing of preCICE and is
tested without it.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, NamedTuple

import numpy as np

from ._interop import InteropError, _emit, _importable
from ._regions import block_bases

#: What each cell gives preCICE, over its own nodes: one more node than corners is one
#: more vertex, so a quadratic facet is split at its mid-nodes and none goes unused.
_PIECES: dict = {
    "vertex": {},
    "line": {"edges": [(0, 1)]},
    "line3": {"edges": [(0, 2), (2, 1)]},
    "triangle": {"triangles": [(0, 1, 2)]},
    "triangle6": {"triangles": [(0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)]},
    "quad": {"quads": [(0, 1, 2, 3)]},
    "quad8": {
        "triangles": [(0, 4, 7), (4, 1, 5), (5, 2, 6), (6, 3, 7)],
        "quads": [(4, 5, 6, 7)],
    },
    "quad9": {"quads": [(0, 4, 8, 7), (4, 1, 5, 8), (8, 5, 2, 6), (7, 8, 6, 3)]},
    "tetra": {"tetrahedra": [(0, 1, 2, 3)]},
}
_KINDS = {"edges": 2, "triangles": 3, "quads": 4, "tetrahedra": 4}


def has_precice() -> bool:
    """Whether preCICE's Python bindings are installed (conda-forge's ``pyprecice``)."""
    return _importable("precice")


class PreciceMesh(NamedTuple):
    """What :func:`to_precice_mesh` registered."""

    #: preCICE's ids of the vertices, for ``write_data`` and ``read_data``.
    vertex_ids: Any
    #: The mesh point of each of them: ``point_data[name][points]`` are the values.
    points: np.ndarray


@dataclass
class PrecicePayload:
    """Vertices, and connectivity between them, as preCICE takes them."""

    #: The mesh point of each vertex.
    points: np.ndarray
    coordinates: np.ndarray
    connectivity: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)


def _cells_of(mesh, region, notes):
    """``(type, rows)`` of the cells or facets to register, or a point region's points."""
    from ._facets import facet_nodes

    op = "to_precice_mesh"
    if region is None:
        top = max((cell.dim for cell in mesh.cells), default=0)
        return [(c.type, c.data) for c in mesh.cells if c.dim == top], None
    found = [r for r in mesh.regions if r.name == region]
    if not found:
        raise InteropError(
            f"meshio++: {op}: the mesh has no region '{region}' "
            f"(it has {', '.join(repr(r.name) for r in mesh.regions) or 'none'})"
        )
    # One name can be a group of nodes and of facets: the facets say more.
    chosen = min(found, key=lambda r: ("side", "cell", "point").index(r.kind))
    entries = np.asarray(chosen.entries, dtype=np.int64)
    if chosen.kind == "point":
        return [], entries.reshape(-1)
    if chosen.kind == "cell":
        bases = block_bases(mesh.cells)
        entries = entries.reshape(-1)
        blocks = []
        for b, cell in enumerate(mesh.cells):
            here = entries[(entries >= bases[b]) & (entries < bases[b + 1])]
            if len(here):
                rows = here - bases[b]
                data = cell.data
                blocks.append(
                    (cell.type, [data[r] for r in rows])
                    if isinstance(data, list)
                    else (cell.type, np.asarray(data)[rows])
                )
        return blocks, None
    faces: dict = {}
    for cell, facet in entries.reshape(-1, 2).tolist():
        hit = facet_nodes(mesh, cell, facet)
        if hit is None:
            notes.append(f"facet {facet} of cell {cell} does not exist")
        else:
            faces.setdefault(hit[0], []).append(hit[1])
    return [(kind, np.array(rows)) for kind, rows in faces.items()], None


def _simple(mesh, blocks, notes):
    """``blocks`` with every cell preCICE has no connectivity for made of simplices."""
    from ._convert_cells import convert_cells
    from ._mesh import Mesh

    keep = [(kind, rows) for kind, rows in blocks if kind in _PIECES]
    rest = [(kind, rows) for kind, rows in blocks if kind not in _PIECES]
    if not rest:
        return keep
    # Number the points, so the ones the conversion keeps can be told apart.
    part = Mesh(
        mesh.points,
        rest,
        point_data={"point": np.arange(len(mesh.points), dtype=float)},
    )
    part = convert_cells(part, "simplexify")
    if len(part.points) and np.isnan(part.point_data["point"]).any():
        raise InteropError("meshio++: to_precice_mesh: a cell needs a point of its own")
    place = np.asarray(part.point_data["point"]).round().astype(np.int64)
    if any(not kind.startswith(("polygon", "polyhedron")) for kind, _ in rest):
        notes.append(
            f"{', '.join(sorted({kind for kind, _ in rest}))} cells are registered as "
            "tetrahedra or triangles between their corners"
        )
    return keep + [(c.type, place[np.asarray(c.data)]) for c in part.cells]


def _to_precice_payload(mesh, dim, region=None, connectivity=True):
    """The vertices and connectivity of a mesh or region (pure: numpy only)."""
    op = "to_precice_mesh"
    notes: list = []
    xyz = np.asarray(mesh.points, dtype=np.float64)
    blocks, only = _cells_of(mesh, region, notes)
    if only is None:
        blocks = _simple(mesh, blocks, notes)
        used = np.zeros(len(xyz), dtype=bool)
        for _, rows in blocks:
            used[np.asarray(rows, dtype=np.int64).reshape(-1)] = True
        only = np.flatnonzero(used)
    if not len(only):
        raise InteropError(f"meshio++: {op}: there is no vertex to register")
    coordinates = np.zeros((len(only), dim))
    width = min(dim, xyz.shape[1])
    coordinates[:, :width] = xyz[only, :width]
    if xyz.shape[1] > dim and xyz[only, dim:].any():
        raise InteropError(
            f"meshio++: {op}: the coupling mesh is {dim}-D and the points are not in "
            "the plane z = 0"
        )
    out = PrecicePayload(only, coordinates, notes=notes)
    if not connectivity:
        return out

    place = np.full(len(xyz), -1, dtype=np.int64)
    place[only] = np.arange(len(only))
    pieces: dict = {kind: [] for kind in _KINDS}
    for cell_type, rows in blocks:
        rows = place[np.asarray(rows, dtype=np.int64)]
        for kind, local in _PIECES[cell_type].items():
            for piece in local:
                pieces[kind].append(rows[:, list(piece)])
    if dim == 2:
        # preCICE has quadrilaterals in 3-D and tetrahedra nowhere else.
        for rows in pieces.pop("quads"):
            pieces["triangles"] += [rows[:, [0, 1, 2]], rows[:, [0, 2, 3]]]
        if pieces.pop("tetrahedra"):
            raise InteropError(f"meshio++: {op}: volume cells in a 2-D coupling mesh")
    out.connectivity = {k: np.concatenate(v) for k, v in pieces.items() if v}
    return out


def to_precice_mesh(mesh, participant, mesh_name, *, region=None, connectivity=None):
    """Register a mesh, or one region of it, as a preCICE coupling mesh.

    Call it between creating the participant and ``participant.initialize()``. In
    parallel every rank registers its own part.

    Parameters
    ----------
    mesh :
        the mesh (unmodified). Without ``region`` its cells of the highest dimension
        are registered.
    participant :
        the ``precice.Participant``.
    mesh_name :
        the name of the mesh in preCICE's configuration, which says whether it is 2-D
        or 3-D.
    region :
        the name of the region that is the interface: the facets of a side region, the
        cells of a cell region or the points of a point region, in that order when
        several share the name.
    connectivity :
        whether to register edges, triangles, quadrilaterals and tetrahedra beside the
        vertices. When not given preCICE is asked whether a mapping needs them.

    Returns
    -------
    PreciceMesh
        ``(vertex_ids, points)``: write ``values[points]`` with ``vertex_ids``.

    Raises
    ------
    InteropError
        for an unknown or empty region, or a mesh that does not fit the dimension.
    """
    dim = participant.get_mesh_dimensions(mesh_name)
    if connectivity is None:
        connectivity = participant.requires_mesh_connectivity_for(mesh_name)
    payload = _to_precice_payload(mesh, dim, region, connectivity)
    _emit("to_precice_mesh", payload.notes)
    ids = np.asarray(participant.set_mesh_vertices(mesh_name, payload.coordinates))
    for kind, rows in payload.connectivity.items():
        getattr(participant, f"set_mesh_{kind}")(mesh_name, ids[rows])
    return PreciceMesh(ids, payload.points)
