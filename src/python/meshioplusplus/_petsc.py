"""PETSc DMPlex bridge (roadmap 4.16.1): a mesh with its regions as labels.

A DMPlex numbers a mesh's cells first and its vertices after them, knows no node
beyond the corners and marks points with integers in labels. ``Cell Sets``, ``Face
Sets`` and ``Vertex Sets`` are the names PETSc's own Gmsh and Exodus readers use.

The payload (:func:`_to_dmplex_payload`) imports nothing and is tested without
petsc4py, which is on conda-forge and in Debian; on PyPI it is a source package that
builds PETSc, so there is no extra to install it.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, NamedTuple

import numpy as np

from ._interop import InteropError, _emit, _flatten_cell_data, _importable

#: meshio++ cell type: PETSc's polytope and where each of its vertices is among our
#: corners. PETSc's volume cells see their first face from inside the cell, ours from
#: outside, so the two are mirror images; every order is its own inverse.
_POLYTOPES = {
    "line": ("SEGMENT", (0, 1)),
    "triangle": ("TRIANGLE", (0, 1, 2)),
    "quad": ("QUADRILATERAL", (0, 1, 2, 3)),
    "tetra": ("TETRAHEDRON", (1, 0, 2, 3)),
    "hexahedron": ("HEXAHEDRON", (0, 3, 2, 1, 4, 5, 6, 7)),
    "wedge": ("TRI_PRISM", (0, 2, 1, 3, 4, 5)),
    "pyramid": ("PYRAMID", (0, 3, 2, 1, 4)),
}
#: The polytopes PETSc makes by extruding, which number the far end like the near one.
_TENSOR = {
    "SEG_PRISM_TENSOR": ("quad", (0, 1, 3, 2)),
    "TRI_PRISM_TENSOR": ("wedge", (0, 1, 2, 3, 4, 5)),
    "QUAD_PRISM_TENSOR": ("hexahedron", (0, 1, 2, 3, 4, 5, 6, 7)),
}
_CELL_SETS, _FACE_SETS, _VERTEX_SETS = "Cell Sets", "Face Sets", "Vertex Sets"


def has_petsc() -> bool:
    """Whether petsc4py is installed (conda-forge's ``petsc4py``)."""
    return _importable("petsc4py")


def _require_petsc(op):
    try:
        from petsc4py import PETSc
    except ImportError as e:
        raise ImportError(
            f"meshio++: {op}: petsc4py is not installed; PyPI has only its source, so "
            "install it with `conda install -c conda-forge petsc4py` or "
            "`apt install python3-petsc4py`"
        ) from e
    return PETSc


class PetscMesh(NamedTuple):
    """What :func:`to_petsc_dmplex` gives: the DMPlex, and what it carried."""

    #: ``petsc4py.PETSc.DMPlex``.
    dm: Any
    #: Region name to ``(label, value)``.
    names: dict = {}
    #: Array name to ``petsc4py.PETSc.Vec``, each with a DM of its own.
    vectors: dict = {}


@dataclass
class DmplexPayload:
    """A mesh as a DMPlex numbers it, in plain numpy."""

    dim: int
    #: ``(V, gdim)`` float64, the points some cell uses.
    points: np.ndarray
    #: Which point of the mesh each of them is.
    vertices: np.ndarray
    #: ``(type, (N, corners))`` per block, in PETSc's vertex order.
    cells: list
    #: Value to cell numbers, to lists of facet corners, and to vertex numbers.
    cell_sets: dict = field(default_factory=dict)
    face_sets: dict = field(default_factory=dict)
    vertex_sets: dict = field(default_factory=dict)
    #: Region name to ``(label, value)``.
    names: dict = field(default_factory=dict)
    point_data: dict = field(default_factory=dict)
    cell_data: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)


def _corners(cell, op):
    """The linear type of a block and its corners."""
    from ._gradient import _corner_count

    linear = cell.type.rstrip("0123456789")
    if linear not in _POLYTOPES or isinstance(cell.data, list):
        raise InteropError(
            f"meshio++: {op}: a DMPlex has no cell for '{cell.type}'; "
            "convert_cells(mesh, 'simplexify') makes triangles and tetrahedra"
        )
    return linear, np.asarray(cell.data, np.int64)[:, : _corner_count(cell.type)]


def _to_dmplex_payload(mesh):
    """Map a mesh onto cells, vertices and labels (pure: numpy only)."""
    from ._dolfinx import _float_arrays
    from ._regions import block_bases

    op = "to_petsc_dmplex"
    notes: list = []
    tdim = max((cell.dim for cell in mesh.cells), default=0)
    if tdim == 0:
        raise InteropError(f"meshio++: {op}: the mesh has no cells")
    top = [b for b, cell in enumerate(mesh.cells) if cell.dim == tdim]
    bases = block_bases(mesh.cells)
    total = sum(len(cell.data) for cell in mesh.cells)

    number = np.full(total, -1, dtype=np.int64)
    linear, start = [], 0
    for b in top:
        cell = mesh.cells[b]
        linear.append(_corners(cell, op))
        n = len(cell.data)
        number[bases[b] : bases[b] + n] = np.arange(start, start + n)
        start += n
        if linear[-1][1].shape[1] < np.asarray(cell.data).shape[1]:
            notes.append(
                f"the '{cell.type}' cells kept their corners only: a DMPlex has no "
                "nodes between vertices"
            )

    used = np.zeros(len(mesh.points), dtype=bool)
    for _, corners in linear:
        used[corners.reshape(-1)] = True
    vertices = np.flatnonzero(used)
    place = np.full(len(used), -1, dtype=np.int64)
    place[vertices] = np.arange(len(vertices))
    if len(vertices) < len(used):
        notes.append(
            f"{len(used) - len(vertices)} point(s) that are no cell's corner were dropped"
        )

    names: dict = {}
    sets: dict = {_CELL_SETS: {}, _FACE_SETS: {}, _VERTEX_SETS: {}}

    def add(region, label, members):
        value = region.tag
        if value <= 0 or value in sets[label]:
            value = max(sets[label], default=0) + 1
        sets[label][value] = members
        names[region.name] = (label, value)

    # Regions with a tag of their own first, so a made-up one cannot take it.
    for region in sorted(mesh.regions, key=lambda r: r.tag <= 0):
        entries = np.asarray(region.entries, dtype=np.int64)
        if region.kind == "point":
            entries = entries.reshape(-1)
            entries = place[entries[(entries >= 0) & (entries < len(place))]]
            if (entries < 0).any():
                notes.append(
                    f"region '{region.name}' lost the points that are no cell's corner"
                )
            add(region, _VERTEX_SETS, entries[entries >= 0])
            continue
        if region.kind == "cell":
            entries = entries.reshape(-1)
            entries = entries[(entries >= 0) & (entries < total)]
            inside = number[entries]
            if (inside >= 0).any() or not len(entries):
                add(region, _CELL_SETS, inside[inside >= 0])
                continue
            facets = _facet_blocks(mesh, bases, entries, tdim - 1, op)
        else:
            facets = _side_corners(mesh, bases, entries.reshape(-1, 2))
        if facets is None:
            notes.append(
                f"region '{region.name}' was dropped: it is not made of facets"
            )
            continue
        add(region, _FACE_SETS, [place[rows] for rows in facets])

    point_data = {
        name: values[vertices]
        for name, values in _float_arrays(mesh.point_data, "point_data", notes).items()
    }
    cell_data = _float_arrays(
        {name: _flatten_cell_data(mesh, name, top, notes) for name in mesh.cell_data},
        "cell_data",
        notes,
    )
    return DmplexPayload(
        dim=tdim,
        points=np.array(np.asarray(mesh.points)[vertices], dtype=np.float64),
        vertices=vertices,
        cells=[
            (kind, place[corners][:, list(_POLYTOPES[kind][1])])
            for kind, corners in linear
        ],
        cell_sets=sets[_CELL_SETS],
        face_sets=sets[_FACE_SETS],
        vertex_sets=sets[_VERTEX_SETS],
        names=names,
        point_data=point_data,
        cell_data=cell_data,
        notes=notes,
    )


def _facet_blocks(mesh, bases, entries, dim, op):
    """The corners of cells of dimension ``dim``, by block; ``None`` for any other."""
    rows = []
    for b, cell in enumerate(mesh.cells):
        here = entries[(entries >= bases[b]) & (entries < bases[b] + len(cell.data))]
        if not len(here):
            continue
        if cell.dim != dim:
            return None
        if dim == 0:
            rows.append(np.asarray(cell.data, np.int64)[here - bases[b], :1])
        else:
            rows.append(_corners(cell, op)[1][here - bases[b]])
    return rows


def _facets(cell_type):
    """The corners of each facet of a cell; a line's are its ends."""
    from ._dolfinx import _local_facets

    return [(0,), (1,)] if cell_type.startswith("line") else _local_facets(cell_type)


def _side_corners(mesh, bases, entries):
    """The corners of ``(cell, facet)`` sides, by cell type and facet."""
    rows = []
    for b, cell in enumerate(mesh.cells):
        inside = (entries[:, 0] >= bases[b]) & (
            entries[:, 0] < bases[b] + len(cell.data)
        )
        here = entries[inside]
        if not len(here):
            continue
        local = _facets(cell.type)
        if here[:, 1].min() < 0 or here[:, 1].max() >= len(local):
            return None
        data = np.asarray(cell.data, dtype=np.int64)
        for f in np.unique(here[:, 1]):
            cells = here[here[:, 1] == f, 0] - bases[b]
            rows.append(data[cells][:, list(local[f])])
    return rows


def to_petsc_dmplex(mesh, comm=None, *, data: bool = True):
    """Convert a mesh to a PETSc DMPlex, with its regions as labels.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified). Its cells of the highest dimension become
        the DMPlex's, of any mix of lines, triangles, quads, tetrahedra, pyramids,
        wedges and hexahedra; a higher-order cell keeps its corners. In parallel it is
        read on rank 0; pass ``None`` on the others and call ``dm.distribute()``.
    comm :
        a ``petsc4py`` or ``mpi4py`` communicator; ``PETSc.COMM_SELF`` when not given.
    data :
        make a ``Vec`` of every floating-point array: one value per vertex for
        ``point_data``, per cell for ``cell_data``.

    Returns
    -------
    PetscMesh
        ``(dm, names, vectors)``. ``names`` maps a region's name to its label (``Cell
        Sets``, ``Face Sets`` or ``Vertex Sets``) and value, which is the region's own
        tag when it has one no other region of that label took.

    Raises
    ------
    ImportError
        when petsc4py is not installed.
    InteropError
        for a mesh without cells, or with polygons or polyhedra.
    """
    PETSc = _require_petsc("to_petsc_dmplex")

    comm = PETSc.COMM_SELF if comm is None else comm
    if not isinstance(comm, PETSc.Comm):
        comm = PETSc.Comm(comm)
    rank = comm.getRank()
    payload, failure = None, None
    if rank == 0:
        try:
            payload = _to_dmplex_payload(mesh)
        except InteropError as e:
            failure = str(e)
    head = None
    if comm.getSize() > 1:
        if payload:
            head = (
                payload.dim,
                payload.points.shape[1],
                {kind for kind, _ in payload.cells},
                [payload.cell_sets, payload.face_sets, payload.vertex_sets],
                payload.names,
                payload.point_data if data else {},
                payload.cell_data if data else {},
            )
            head = (
                *head[:3],
                [list(values) for values in head[3]],
                head[4],
                *({k: v[:0] for k, v in arrays.items()} for arrays in head[5:]),
            )
        failure, head = comm.tompi4py().bcast((failure, head))
    if failure is not None:
        raise InteropError(failure)
    if rank != 0:
        payload = DmplexPayload(
            dim=head[0],
            points=np.empty((0, head[1])),
            vertices=np.empty(0, dtype=np.int64),
            cells=[
                (kind, np.empty((0, len(_POLYTOPES[kind][1])), dtype=np.int64))
                for kind in sorted(head[2])
            ],
            names=head[4],
            point_data=head[5],
            cell_data=head[6],
        )
        none = np.empty(0, dtype=np.int64)
        payload.cell_sets = dict.fromkeys(head[3][0], none)
        payload.face_sets = {value: [] for value in head[3][1]}
        payload.vertex_sets = dict.fromkeys(head[3][2], none)
    _emit("to_petsc_dmplex", payload.notes)

    dm = _make_plex(PETSc, comm, payload)
    count = sum(len(rows) for _, rows in payload.cells)
    faces = {
        value: np.array(
            [
                dm.getFullJoin(row)[0]
                for rows in blocks
                for row in (rows + count).astype(PETSc.IntType)
            ]
        )
        for value, blocks in payload.face_sets.items()
    }
    shifted = {value: rows + count for value, rows in payload.vertex_sets.items()}
    for label, sets in (
        (_CELL_SETS, payload.cell_sets),
        (_FACE_SETS, faces),
        (_VERTEX_SETS, shifted),
    ):
        if not sets:
            continue
        dm.createLabel(label)
        for value, points in sets.items():
            members = np.unique(points).astype(PETSc.IntType)
            dm.getLabel(label).setStratumIS(
                value, PETSc.IS().createGeneral(members, comm=PETSc.COMM_SELF)
            )

    vectors = {}
    if data:
        for name, values in payload.point_data.items():
            vectors[name] = _vector(dm, name, values, 0)
        for name, values in payload.cell_data.items():
            key = name if name not in vectors else f"{name}_cell"
            vectors[key] = _vector(dm, key, values, payload.dim)
    return PetscMesh(dm, dict(payload.names), vectors)


def _make_plex(PETSc, comm, payload):
    """The interpolated DMPlex: cells ``0 .. C-1``, vertices ``C .. C+V-1``."""
    kinds = {kind for kind, _ in payload.cells}
    if len(kinds) == 1 and kinds != {"wedge"}:
        rows = np.concatenate([rows for _, rows in payload.cells])
        return PETSc.DMPlex().createFromCellList(
            payload.dim,
            np.ascontiguousarray(rows, dtype=PETSc.IntType),
            payload.points,
            interpolate=True,
            comm=comm,
        )
    # createFromCellList takes one cell type, and six corners for an extruded prism.
    count = sum(len(rows) for _, rows in payload.cells)
    chart = count + len(payload.points)
    dm = PETSc.DMPlex().create(comm)
    dm.setDimension(payload.dim)
    dm.setChart(0, chart)
    c = 0
    for _, rows in payload.cells:
        for _ in range(len(rows)):
            dm.setConeSize(c, rows.shape[1])
            c += 1
    dm.setUp()
    c = 0
    for _, rows in payload.cells:
        for row in (rows + count).astype(PETSc.IntType):
            dm.setCone(c, row)
            c += 1
    dm.symmetrize()
    dm.stratify()
    c = 0
    for kind, rows in payload.cells:
        polytope = getattr(PETSc.DM.PolytopeType, _POLYTOPES[kind][0])
        for _ in range(len(rows)):
            dm.setCellType(c, polytope)
            c += 1
    for v in range(count, chart):
        dm.setCellType(v, PETSc.DM.PolytopeType.POINT)
    dm.interpolate()

    gdim = payload.points.shape[1]
    dm.setCoordinateDim(gdim)
    section = dm.getCoordinateSection()
    section.setNumFields(1)
    section.setFieldComponents(0, gdim)
    section.setChart(count, chart)
    for v in range(count, chart):
        section.setDof(v, gdim)
        section.setFieldDof(v, 0, gdim)
    section.setUp()
    coordinates = PETSc.Vec().createSeq(
        payload.points.size, bsize=gdim, comm=PETSc.COMM_SELF
    )
    coordinates.array[:] = payload.points.reshape(-1)
    dm.setCoordinatesLocal(coordinates)
    return dm


def _vector(dm, name, values, depth):
    """``values`` as a global ``Vec`` on the points of dimension ``depth``."""
    width = values.shape[1] if values.ndim == 2 else 1
    own = dm.clone()
    own.setNumFields(1)
    dofs = [0] * (dm.getDimension() + 1)
    dofs[depth] = width
    own.setLocalSection(own.createSection([width], dofs))
    out = own.createGlobalVec()
    out.setName(name)
    out.array[:] = values.reshape(-1)
    return out


def from_petsc_dmplex(obj, vectors=(), names=None):
    """Convert a PETSc DMPlex back to a mesh.

    Cells and points come back in the DMPlex's order, which is the original one for a
    DMPlex of :func:`to_petsc_dmplex` that was not distributed. In parallel each rank
    gets the cells it owns.

    Parameters
    ----------
    obj :
        a ``petsc4py.PETSc.DMPlex``, or what :func:`to_petsc_dmplex` returned, whose
        names and vectors are then the defaults of the rest.
    vectors :
        ``Vec`` objects made by a DM on the same mesh, or a dictionary of them by
        name. Values on vertices become ``point_data``, values on cells ``cell_data``.
    names :
        region name to ``(label, value)``. Without a name the strata of ``Cell Sets``,
        ``Face Sets`` and ``Vertex Sets`` become ``cell_<value>``, ``face_<value>``
        and ``vertex_<value>``, and those of any other label ``<label>_<value>``.

    Raises
    ------
    ImportError
        when petsc4py is not installed.
    InteropError
        for a DMPlex with cells meshio++ has no type for.
    """
    PETSc = _require_petsc("from_petsc_dmplex")

    from ._mesh import Mesh

    if isinstance(obj, PetscMesh):
        vectors = vectors or obj.vectors
        names = obj.names if names is None else names
        obj = obj.dm
    notes: list = []
    first, last = obj.getHeightStratum(0)
    v0, v1 = obj.getDepthStratum(0)
    types = {
        getattr(PETSc.DM.PolytopeType, polytope): (kind, order)
        for kind, (polytope, order) in _POLYTOPES.items()
    }
    for polytope, entry in _TENSOR.items():
        types[getattr(PETSc.DM.PolytopeType, polytope)] = entry

    def corners(point):
        closure = obj.getTransitiveClosure(point)[0]
        return closure[(closure >= v0) & (closure < v1)]

    ghost = np.zeros(last - first, dtype=bool)
    leaves = obj.getPointSF().getGraph()[1] if obj.isDistributed() else None
    if leaves is not None:
        leaves = np.asarray(leaves)
        ghost[leaves[(leaves >= first) & (leaves < last)] - first] = True
    owned = np.flatnonzero(~ghost) + first
    blocks: list = []  # (type, the DMPlex's cells, their corners)
    for c in owned.tolist():
        polytope = obj.getCellType(c)
        if polytope not in types:
            raise InteropError(
                f"meshio++: from_petsc_dmplex: no cell type for PETSc's polytope "
                f"{polytope}"
            )
        kind, order = types[polytope]
        if not blocks or blocks[-1][0] != kind:
            blocks.append((kind, [], []))
        blocks[-1][1].append(c)
        blocks[-1][2].append(corners(c)[list(order)])
    place = np.full(last - first, -1, dtype=np.int64)
    place[owned - first] = np.arange(len(owned))
    kept = np.unique(np.concatenate([np.concatenate(b[2]) for b in blocks] or [[]]))
    kept = kept.astype(np.int64)
    new = np.full(v1 - v0, -1, dtype=np.int64)
    new[kept - v0] = np.arange(len(kept))

    gdim = obj.getCoordinateDim()
    section = obj.getCoordinateSection()
    coordinates = obj.getCoordinatesLocal().array.real
    at = np.array([section.getOffset(v) for v in kept.tolist()], dtype=np.int64)
    points = coordinates[at[:, None] + np.arange(gdim)] if len(at) else np.empty((0, 3))

    cells_of = [(kind, row) for kind, _, rows in blocks for row in rows]
    regions = _regions(obj, names or {}, corners, new, place, cells_of, v0, v1)
    point_data, cell_data = {}, {}
    if not isinstance(vectors, dict):
        vectors = {v.getName(): v for v in vectors}
    ends = np.cumsum([len(cells) for _, cells, _ in blocks])[:-1]
    for name, vector in vectors.items():
        for where, stratum in ((point_data, kept), (cell_data, owned)):
            values = _values(vector, stratum)
            if values is None:
                continue
            where[name] = values if where is point_data else np.split(values, ends)
            break
        else:
            notes.append(f"vector '{name}' was dropped: it is not on vertices or cells")
    _emit("from_petsc_dmplex", notes)
    return Mesh(
        points,
        [(kind, new[np.array(rows) - v0]) for kind, _, rows in blocks],
        point_data=point_data,
        cell_data=cell_data,
        regions=regions,
    )


def _values(vector, stratum):
    """The rows of ``vector`` on ``stratum``, or ``None`` when it is elsewhere."""
    dm = vector.getDM()
    section = dm.getLocalSection()
    dofs = {section.getDof(int(p)) for p in stratum}
    if len(dofs) != 1 or dofs == {0}:
        return None
    local = dm.getLocalVec()
    dm.globalToLocal(vector, local)
    at = np.array([section.getOffset(int(p)) for p in stratum], dtype=np.int64)
    out = local.array[at[:, None] + np.arange(dofs.pop())].copy()
    dm.restoreLocalVec(local)
    return out[:, 0] if out.shape[1] == 1 else out


def _regions(dm, names, corners, new, place, cells_of, v0, v1):
    """The labels' strata: cells, else facets, else vertices of each value."""
    from ._regions import Region

    dim = dm.getDimension()
    f0, f1 = dm.getHeightStratum(1)
    known = {tuple(where): name for name, where in names.items()}
    generic = {_CELL_SETS: "cell", _FACE_SETS: "face", _VERTEX_SETS: "vertex"}
    facets: dict = {}

    def side(facet):
        """The first owned cell beside a facet, as our readers choose it."""
        cells = [place[c] for c in dm.getSupport(facet) if place[c] >= 0]
        if not cells:
            return None
        cell = min(cells)
        ring = set(corners(facet).tolist())
        kind, at = cells_of[cell]
        if kind not in facets:
            facets[kind] = _facets(kind)
        for f, local in enumerate(facets[kind]):
            if {at[i] for i in local} == ring:
                return cell, f
        return None

    out = []
    labels = [dm.getLabelName(i) for i in range(dm.getNumLabels())]
    for label in labels:
        if label in ("depth", "celltype"):
            continue
        values = dm.getLabelIdIS(label).getIndices().tolist()
        for value in values:
            members = dm.getStratumIS(label, value).getIndices()
            cells = members[(members >= 0) & (members < len(place))]
            sides = members[(members >= f0) & (members < f1)]
            points = members[(members >= v0) & (members < v1)]
            name = known.get((label, value))
            if name is None:
                name = f"{generic.get(label, label)}_{value}"
            if len(cells):
                kind, entries = "cell", place[cells][place[cells] >= 0]
            elif len(sides):
                found = [side(int(f)) for f in sides]
                kind = "side"
                entries = np.array(
                    [pair for pair in found if pair is not None], dtype=np.int64
                ).reshape(-1, 2)
            else:
                kind, entries = "point", new[points - v0][new[points - v0] >= 0]
            out.append(
                Region(
                    name,
                    kind,
                    entries,
                    dim={"cell": dim, "side": dim - 1, "point": 0}[kind],
                    tag=int(value),
                )
            )
    return out
