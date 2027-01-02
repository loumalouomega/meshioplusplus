"""DOLFINx bridge (roadmap 4.3): a mesh with its tags and functions.

DOLFINx holds one cell type per mesh here, numbers a cell's nodes as basix does
and marks cells and facets with one integer each (``MeshTags``), so this module is
mostly the three translations: :data:`_CELLS` for the nodes, the facet tables of
:mod:`._facets` for the facets, and a name-to-integer table for the regions.

The payload (:func:`_to_dolfinx_payload`) imports nothing and is tested without
DOLFINx, which is on conda-forge, in Debian and in Docker images but not on PyPI:
there is no extra to install it.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, NamedTuple

import numpy as np

from ._interop import InteropError, _emit, _flatten_cell_data, _importable

#: meshio++ cell type: basix cell, degree, and where each basix node is among
#: ours (the values of ``dolfinx.io.utils.cell_perm_vtk``).
_CELLS = {
    "line": ("interval", 1, (0, 1)),
    "line3": ("interval", 2, (0, 1, 2)),
    "triangle": ("triangle", 1, (0, 1, 2)),
    "triangle6": ("triangle", 2, (0, 1, 2, 4, 5, 3)),
    "quad": ("quadrilateral", 1, (0, 1, 3, 2)),
    "quad9": ("quadrilateral", 2, (0, 1, 3, 2, 4, 7, 5, 6, 8)),
    "tetra": ("tetrahedron", 1, (0, 1, 2, 3)),
    "tetra10": ("tetrahedron", 2, (0, 1, 2, 3, 9, 8, 5, 7, 6, 4)),
    "hexahedron": ("hexahedron", 1, (0, 1, 3, 2, 4, 5, 7, 6)),
    "hexahedron27": (
        "hexahedron",
        2,
        (0, 1, 3, 2, 4, 5, 7, 6, 8, 11, 16, 9, 17, 10, 19, 18, 12, 15, 13, 14)
        + (24, 22, 20, 21, 23, 25, 26),
    ),
    "wedge": ("prism", 1, (0, 1, 2, 3, 4, 5)),
    "wedge18": (
        "prism",
        2,
        (0, 1, 2, 3, 4, 5, 6, 8, 12, 7, 13, 14, 9, 11, 10, 15, 17, 16),
    ),
    "pyramid": ("pyramid", 1, (0, 1, 3, 2, 4)),
    "pyramid14": ("pyramid", 2, (0, 1, 3, 2, 4, 5, 8, 9, 6, 10, 7, 12, 11, 13)),
}
_SERENDIPITY = ("quad8", "hexahedron20", "wedge15", "pyramid13")


def has_dolfinx() -> bool:
    """Whether DOLFINx is installed (conda-forge's ``fenics-dolfinx``)."""
    return _importable("dolfinx")


def _require_dolfinx(op):
    try:
        import dolfinx
    except ImportError as e:
        raise ImportError(
            f"meshio++: {op}: dolfinx is not installed; it is not on PyPI, so install "
            "it with `conda install -c conda-forge fenics-dolfinx` or "
            "`apt install python3-dolfinx`"
        ) from e
    return dolfinx


def _nodes(geometry):
    """Each cell's nodes: ``dofmap`` up to 0.10, ``dofmaps[0]`` after."""
    several = getattr(geometry, "dofmaps", None)
    return geometry.dofmap if several is None else several[0]


class DolfinxMesh(NamedTuple):
    """What :func:`to_dolfinx` gives: the mesh, and what it carried."""

    #: ``dolfinx.mesh.Mesh``.
    mesh: Any
    #: ``dolfinx.mesh.MeshTags`` of the cell regions, or ``None``.
    cell_tags: Any = None
    #: The same for the facets of the side regions.
    facet_tags: Any = None
    #: Region name to ``(dimension, tag)``.
    names: dict = {}
    #: Array name to ``dolfinx.fem.Function``.
    functions: dict = {}


@dataclass
class DolfinxPayload:
    """A mesh as DOLFINx numbers it, in plain numpy."""

    cell_type: str
    #: ``(P, gdim)`` floats.
    points: np.ndarray
    #: ``(C, nodes)`` int64, the columns in basix order.
    cells: np.ndarray
    #: One tag per cell, 0 for none.
    cell_tags: np.ndarray
    #: ``(F, corners)`` int64 and their tags.
    facets: np.ndarray
    facet_tags: np.ndarray
    #: Region name to ``(dimension, tag)``.
    names: dict = field(default_factory=dict)
    point_data: dict = field(default_factory=dict)
    cell_data: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)


def _local_facets(cell_type):
    """The corners of each facet of a cell, by meshio++'s numbering."""
    from ._skin import _CELL_FACES
    from ._surface import _CELL_EDGES

    if cell_type in _CELL_FACES:
        return [local[:n] for _, n, local in _CELL_FACES[cell_type]]
    return [local[:2] for _, _, local in _CELL_EDGES.get(cell_type, ())]


def _to_dolfinx_payload(mesh, gdim=None):
    """Map a mesh onto one cell type, tags and names (pure: numpy only)."""
    from ._gradient import _corner_count
    from ._regions import block_bases

    notes: list = []
    tdim = max((cell.dim for cell in mesh.cells), default=0)
    top = [(b, cell) for b, cell in enumerate(mesh.cells) if cell.dim == tdim]
    types = sorted({cell.type for _, cell in top})
    if tdim == 0:
        raise InteropError("meshio++: to_dolfinx: the mesh has no cells")
    if len(types) > 1:
        raise InteropError(
            "meshio++: to_dolfinx: a DOLFINx mesh has one cell type, and this one has "
            f"{', '.join(types)}; convert_cells(mesh, 'simplexify') makes them one"
        )
    cell_type = types[0]
    if cell_type not in _CELLS:
        hint = (
            "; convert_cells(convert_cells(mesh, 'linearize'), 'elevate', full=True) "
            "adds the nodes it needs"
            if cell_type in _SERENDIPITY
            else ""
        )
        raise InteropError(
            f"meshio++: to_dolfinx: no DOLFINx cell for '{cell_type}'{hint}"
        )

    points = np.asarray(mesh.points)
    if points.dtype not in (np.float32, np.float64):
        points = points.astype(np.float64)
    if gdim is None:
        gdim = points.shape[1]
        while gdim > max(tdim, 1) and not points[:, gdim - 1].any():
            gdim -= 1
    if not tdim <= gdim <= points.shape[1]:
        raise InteropError(
            f"meshio++: to_dolfinx: gdim is {gdim}, not between the cells' dimension "
            f"{tdim} and the points' {points.shape[1]}"
        )

    bases = block_bases(mesh.cells)
    ours = np.concatenate([np.asarray(cell.data, dtype=np.int64) for _, cell in top])
    number = np.full(sum(len(cell.data) for cell in mesh.cells), -1, dtype=np.int64)
    start = 0
    for b, cell in top:
        number[bases[b] : bases[b] + len(cell.data)] = np.arange(
            start, start + len(cell.data)
        )
        start += len(cell.data)

    tags = np.zeros(len(ours), dtype=np.int32)
    facets, facet_tags, names = [], [], {}
    used: dict = {tdim: set(), tdim - 1: set()}
    local = _local_facets(cell_type)
    even = len({len(corners) for corners in local}) == 1

    def new_tag(region, dim):
        tag = region.tag
        if tag <= 0 or tag in used[dim]:
            tag = max(used[dim], default=0) + 1
        used[dim].add(tag)
        names[region.name] = (dim, tag)
        return tag

    # Regions with a tag of their own first, so a made-up one cannot take it.
    for region in sorted(mesh.regions, key=lambda r: r.tag <= 0):
        entries = np.asarray(region.entries, dtype=np.int64)
        if region.kind == "point":
            notes.append(f"point region '{region.name}' was dropped")
            continue
        if region.kind == "cell":
            entries = entries.reshape(-1)
            entries = entries[(entries >= 0) & (entries < len(number))]
            inside = number[entries]
            if (inside >= 0).any() or not len(entries):
                tag = new_tag(region, tdim)
                inside = inside[inside >= 0]
                taken = tags[inside] != 0
                if taken.any():
                    notes.append(
                        f"{int(taken.sum())} cell(s) of region '{region.name}' keep the "
                        "tag of an earlier region: DOLFINx has one tag per cell"
                    )
                tags[inside[~taken]] = tag
                continue
            rows = _facet_cells(mesh, bases, entries, tdim - 1, _corner_count)
        else:
            entries = entries.reshape(-1, 2)
            inside = number[entries[:, 0]]
            ok = (inside >= 0) & (entries[:, 1] >= 0) & (entries[:, 1] < len(local))
            rows = None
            if even and ok.all():
                corners = np.asarray(local, dtype=np.int64)[entries[:, 1]]
                rows = ours[inside[:, None], corners]
        if rows is None or not even:
            notes.append(
                f"region '{region.name}' was dropped: DOLFINx has no tags for the "
                f"facets of a {_CELLS[cell_type][0]}"
                if not even
                else f"region '{region.name}' was dropped: it is not made of facets"
            )
            continue
        facets.append(rows)
        facet_tags.append(np.full(len(rows), new_tag(region, tdim - 1), np.int32))

    width = len(local[0]) if local and even else 1
    rows = np.concatenate(facets) if facets else np.empty((0, width), dtype=np.int64)
    values = np.concatenate(facet_tags) if facets else np.empty(0, dtype=np.int32)
    if len(rows):
        _, first = np.unique(np.sort(rows, axis=1), axis=0, return_index=True)
        if len(first) < len(rows):
            notes.append(
                f"{len(rows) - len(first)} facet(s) of more than one region keep the "
                "first one's tag: DOLFINx has one tag per facet"
            )
            first.sort()
            rows, values = rows[first], values[first]

    point_data = _float_arrays(mesh.point_data, "point_data", notes)
    blocks = [b for b, _ in top]
    cell_data = _float_arrays(
        {
            name: _flatten_cell_data(mesh, name, blocks, notes)
            for name in mesh.cell_data
        },
        "cell_data",
        notes,
    )
    return DolfinxPayload(
        cell_type=cell_type,
        points=np.ascontiguousarray(points[:, :gdim]),
        cells=np.ascontiguousarray(ours[:, _CELLS[cell_type][2]]),
        cell_tags=tags,
        facets=rows,
        facet_tags=values,
        names=names,
        point_data=point_data,
        cell_data=cell_data,
        notes=notes,
    )


def _facet_cells(mesh, bases, entries, dim, corner_count):
    """The corners of cells of dimension ``dim``, or ``None`` for any other."""
    rows = []
    for b, cell in enumerate(mesh.cells):
        here = entries[(entries >= bases[b]) & (entries < bases[b] + len(cell.data))]
        if not len(here):
            continue
        if cell.dim != dim or isinstance(cell.data, list):
            return None
        corners = np.asarray(cell.data, dtype=np.int64)[
            here - bases[b], : corner_count(cell.type)
        ]
        rows.append(corners)
    if not rows or len({r.shape[1] for r in rows}) != 1:
        return None
    return np.concatenate(rows)


def _float_arrays(data, where, notes):
    out = {}
    for name in sorted(data):
        if data[name] is None:
            continue
        values = np.asarray(data[name])
        if values.dtype.kind != "f" or values.ndim > 2:
            notes.append(
                f"{where}:{name} was dropped: it is not a floating-point array"
            )
            continue
        out[name] = values
    return out


def to_dolfinx(mesh, comm=None, *, gdim: int | None = None, data: bool = True):
    """Convert a mesh to a DOLFINx mesh, with its regions as tags.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified), of one cell type of degree 1 or 2 in its
        highest dimension. In parallel it is read on rank 0 and distributed; pass
        ``None`` on the others.
    comm :
        an ``mpi4py`` communicator; ``MPI.COMM_SELF`` when not given.
    gdim :
        how many coordinates a point keeps. By default trailing columns that are
        all zero are dropped, down to the cells' dimension.
    data :
        make a ``dolfinx.fem.Function`` of every floating-point array: in the
        mesh's own Lagrange space for ``point_data``, in DG0 for ``cell_data``.

    Returns
    -------
    DolfinxMesh
        ``(mesh, cell_tags, facet_tags, names, functions)``, in the pattern of
        ``dolfinx.io.gmsh``. ``names`` maps a region's name to its dimension and
        tag, which is the region's own when it has one no other region took.

    Raises
    ------
    ImportError
        when DOLFINx is not installed.
    InteropError
        for a mesh with more than one cell type, or one DOLFINx has no cell for.
    """
    dolfinx = _require_dolfinx("to_dolfinx")
    import basix
    import basix.ufl
    import dolfinx.fem
    import dolfinx.graph
    import dolfinx.io
    import dolfinx.mesh
    import ufl
    from mpi4py import MPI

    comm = MPI.COMM_SELF if comm is None else comm
    payload, failure = None, None
    if comm.rank == 0:
        try:
            payload = _to_dolfinx_payload(mesh, gdim)
        except InteropError as e:
            failure = str(e)
        version = tuple(int(n) for n in dolfinx.__version__.split(".")[:2])
        if payload and payload.cell_type == "wedge18" and version < (0, 11):
            failure = (
                f"meshio++: to_dolfinx: DOLFINx {dolfinx.__version__} crashes on a "
                "second-order prism ('wedge18'); 0.11 does not"
            )
    failure = comm.bcast(failure)
    if failure is not None:
        raise InteropError(failure)
    if comm.size > 1:
        head = None
        if comm.rank == 0:
            head = (
                payload.cell_type,
                payload.points.shape[1],
                payload.points.dtype.str,
                payload.facets.shape[1],
                payload.names,
                payload.point_data if data else {},
                payload.cell_data if data else {},
                bool(payload.cell_tags.any()),
                bool(len(payload.facets)),
            )
        head = comm.bcast(head)
        if comm.rank != 0:
            nodes = len(_CELLS[head[0]][2])
            payload = DolfinxPayload(
                cell_type=head[0],
                points=np.empty((0, head[1]), dtype=head[2]),
                cells=np.empty((0, nodes), dtype=np.int64),
                cell_tags=np.empty(0, dtype=np.int32),
                facets=np.empty((0, head[3]), dtype=np.int64),
                facet_tags=np.empty(0, dtype=np.int32),
                names=head[4],
                point_data=head[5],
                cell_data=head[6],
            )
        has_cell_tags, has_facet_tags = head[7:]
    else:
        has_cell_tags = bool(payload.cell_tags.any())
        has_facet_tags = bool(len(payload.facets))
    _emit("to_dolfinx", payload.notes)

    cell, degree, _ = _CELLS[payload.cell_type]
    gdim = payload.points.shape[1]
    equispaced = basix.LagrangeVariant.equispaced

    def lagrange(shape):
        return basix.ufl.element(
            "Lagrange",
            cell,
            degree,
            lagrange_variant=equispaced,
            shape=shape,
            dtype=payload.points.dtype.type,
        )

    # by keyword: the last two changed places between releases
    out = dolfinx.mesh.create_mesh(
        comm, payload.cells, e=ufl.Mesh(lagrange((gdim,))), x=payload.points
    )
    tdim = out.topology.dim

    def tag(dim, entities, values, name):
        entities, values = dolfinx.io.distribute_entity_data(
            out, dim, np.ascontiguousarray(entities), values
        )
        out.topology.create_connectivity(dim, 0)
        out.topology.create_connectivity(dim, tdim)
        tags = dolfinx.mesh.meshtags_from_entities(
            out,
            dim,
            dolfinx.graph.adjacencylist(entities),
            values.astype(np.int32, copy=False),
        )
        tags.name = name
        return tags

    cell_tags = facet_tags = None
    if has_cell_tags:
        marked = payload.cell_tags != 0
        corners = len(basix.topology(basix.CellType[cell])[0])
        cell_tags = tag(
            tdim,
            payload.cells[marked][:, :corners],
            payload.cell_tags[marked],
            "cell_tags",
        )
    if has_facet_tags:
        facet_tags = tag(tdim - 1, payload.facets, payload.facet_tags, "facet_tags")

    functions = {}
    if data:
        nodes = out.geometry.input_global_indices[_nodes(out.geometry)]
        original = out.topology.original_cell_index
        for name, values in payload.point_data.items():
            space = dolfinx.fem.functionspace(out, lagrange(values.shape[1:]))
            functions[name] = _function(
                dolfinx, space, name, values, space.dofmap.list, nodes
            )
        for name, values in payload.cell_data.items():
            element = basix.ufl.element(
                "DG", cell, 0, shape=values.shape[1:], dtype=payload.points.dtype.type
            )
            space = dolfinx.fem.functionspace(out, element)
            key = name if name not in functions else f"{name}_cell"
            functions[key] = _function(
                dolfinx, space, key, values, space.dofmap.list[:, 0], original
            )
    return DolfinxMesh(out, cell_tags, facet_tags, dict(payload.names), functions)


def _function(dolfinx, space, name, values, dofs, rows):
    out = dolfinx.fem.Function(space, name=name)
    width = values.shape[1] if values.ndim == 2 else 1
    out.x.array.reshape(-1, width)[dofs] = values.reshape(-1, width)[rows]
    return out


def from_dolfinx(obj, functions=(), cell_tags=None, facet_tags=None, names=None):
    """Convert a DOLFINx mesh back to a mesh.

    Points and cells come back in the order they had when the DOLFINx mesh was
    made, whatever order it keeps them in. In parallel each rank gets the cells it
    owns.

    Parameters
    ----------
    obj :
        a ``dolfinx.mesh.Mesh``, or what :func:`to_dolfinx` returned, whose tags,
        names and functions are then the defaults of the rest.
    functions :
        ``dolfinx.fem.Function`` objects, or a dictionary of them by name. One in
        DG0 becomes ``cell_data``; any other is interpolated onto the mesh's nodes
        and becomes ``point_data``.
    cell_tags, facet_tags :
        ``MeshTags`` to make cell and side regions of.
    names :
        region name to ``(dimension, tag)``. A tag with no name gets
        ``cell_<tag>`` or ``facet_<tag>``.

    Raises
    ------
    ImportError
        when DOLFINx is not installed.
    InteropError
        for a mesh of degree 3 or more, or with more than one cell type.
    """
    dolfinx = _require_dolfinx("from_dolfinx")
    import basix
    import basix.ufl
    import dolfinx.fem

    from ._mesh import Mesh
    from ._regions import Region

    if isinstance(obj, DolfinxMesh):
        functions = functions or obj.functions
        cell_tags = obj.cell_tags if cell_tags is None else cell_tags
        facet_tags = obj.facet_tags if facet_tags is None else facet_tags
        names = obj.names if names is None else names
        obj = obj.mesh
    notes: list = []
    geometry, topology = obj.geometry, obj.topology
    tdim = topology.dim
    dofmap = np.asarray(_nodes(geometry))
    cell = topology.cell_name()
    cell_type = next(
        (
            t
            for t, (name, _, perm) in _CELLS.items()
            if name == cell and len(perm) == dofmap.shape[1]
        ),
        None,
    )
    if cell_type is None:
        raise InteropError(
            f"meshio++: from_dolfinx: no cell type for a {cell} of {dofmap.shape[1]} nodes"
        )
    _, degree, perm = _CELLS[cell_type]
    perm = np.asarray(perm)

    owned = topology.index_map(tdim).size_local
    cells = np.argsort(topology.original_cell_index[:owned], kind="stable")
    place = np.full(owned, -1, dtype=np.int64)
    place[cells] = np.arange(owned)
    kept = np.unique(dofmap[cells])
    kept = kept[np.argsort(geometry.input_global_indices[kept], kind="stable")]
    new = np.full(len(geometry.x), -1, dtype=np.int64)
    new[kept] = np.arange(len(kept))
    connectivity = np.empty((owned, len(perm)), dtype=np.int64)
    connectivity[:, perm] = new[dofmap[cells]]

    label = {tuple(v): k for k, v in (names or {}).items()}
    regions = []
    if cell_tags is not None:
        for value in np.unique(cell_tags.values):
            found = cell_tags.find(value)
            regions.append(
                Region(
                    label.get((tdim, int(value)), f"cell_{value}"),
                    "cell",
                    place[found[found < owned]],
                    dim=tdim,
                    tag=int(value),
                )
            )
    if facet_tags is not None:
        ours = {
            frozenset(corners): f for f, corners in enumerate(_local_facets(cell_type))
        }
        theirs = basix.topology(basix.CellType[cell])[tdim - 1]
        table = np.array([ours[frozenset(perm[list(f)].tolist())] for f in theirs])
        topology.create_connectivity(tdim - 1, tdim)
        topology.create_connectivity(tdim, tdim - 1)
        to_cell = topology.connectivity(tdim - 1, tdim)
        to_facet = topology.connectivity(tdim, tdim - 1)
        for value in np.unique(facet_tags.values):
            sides = []
            for facet in facet_tags.find(value):
                owner = [c for c in to_cell.links(facet) if c < owned]
                if owner:
                    # the first cell in the order of the result, as our readers do
                    c = min(owner, key=lambda c: place[c])
                    at = int(np.flatnonzero(to_facet.links(c) == facet)[0])
                    sides.append((place[c], table[at]))
            regions.append(
                Region(
                    label.get((tdim - 1, int(value)), f"facet_{value}"),
                    "side",
                    np.asarray(sides, dtype=np.int64).reshape(-1, 2),
                    dim=tdim - 1,
                    tag=int(value),
                )
            )

    if not isinstance(functions, dict):
        functions = {f.name: f for f in functions}
    point_data, cell_data = {}, {}
    for name, function in functions.items():
        space = function.function_space
        shape = tuple(function.ufl_shape)
        constant = space.ufl_element().embedded_superdegree == 0
        element = basix.ufl.element(
            "DG" if constant else "Lagrange",
            cell,
            0 if constant else degree,
            shape=shape,
            dtype=geometry.x.dtype.type,
            **(
                {}
                if constant
                else {"lagrange_variant": basix.LagrangeVariant.equispaced}
            ),
        )
        target = dolfinx.fem.Function(
            dolfinx.fem.functionspace(obj, element), dtype=function.x.array.dtype
        )
        target.interpolate(function)
        width = int(np.prod(shape, dtype=int))
        values = target.x.array.reshape(-1, width)
        dofs = target.function_space.dofmap.list
        if constant:
            out = values[dofs[cells, 0]]
        else:
            if space.ufl_element().embedded_superdegree != degree:
                notes.append(
                    f"function '{name}' was interpolated onto the mesh's nodes"
                )
            out = np.empty((len(kept), width), dtype=values.dtype)
            out[new[dofmap[cells]]] = values[dofs[cells]]
        out = out.reshape(-1) if not shape else out
        if constant:
            cell_data[name] = [out]
        else:
            point_data[name] = out

    _emit("from_dolfinx", notes)
    return Mesh(
        np.array(geometry.x[kept][:, : geometry.dim]),
        [(cell_type, connectivity)],
        point_data=point_data,
        cell_data=cell_data,
        regions=regions,
    )
