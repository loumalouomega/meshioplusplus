"""Kratos Multiphysics bridge (roadmap 4.16): a mesh as a ModelPart and back.

A ModelPart holds nodes, elements, conditions and named SubModelParts, which is what
our MDPA reader maps onto a mesh, so this follows the same rules without a file: the
cells of the highest dimension are the elements, the others and the facets of side
regions are the conditions, regions are SubModelParts (``Parts/Left`` is ``Left``
inside ``Parts``) and arrays named after a Kratos variable are its values.

The payload (:func:`_to_kratos_payload`) imports nothing of Kratos and is tested
without it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import _node_order
from ._interop import InteropError, _emit, _flatten_cell_data, _importable
from ._mesh import CellBlock, Mesh
from ._regions import Region, block_bases

_ID = "mdpa:id"
_PROPERTIES = "gmsh:physical"
_FIXED = "_fixed_status"

#: The cells a Kratos element or condition can have, and their dimension.
_CELL_DIM = {
    **dict.fromkeys(("vertex",), 0),
    **dict.fromkeys(("line", "line3"), 1),
    **dict.fromkeys(("triangle", "triangle6", "quad", "quad8", "quad9"), 2),
    **dict.fromkeys(("tetra", "tetra10", "pyramid", "pyramid13", "wedge"), 3),
    **dict.fromkeys(("wedge15", "hexahedron", "hexahedron20", "hexahedron27"), 3),
}


def has_kratos() -> bool:
    """Whether Kratos Multiphysics is installed (``pip install KratosMultiphysics``)."""
    return _importable("KratosMultiphysics")


def _require_kratos(op):
    try:
        import KratosMultiphysics
    except ImportError as e:
        raise ImportError(
            f"meshio++: {op}: KratosMultiphysics is not installed; install it with "
            "`pip install KratosMultiphysics`"
        ) from e
    return KratosMultiphysics


@dataclass
class KratosEntities:
    """Elements or conditions of one type, with Kratos' node numbering."""

    name: str
    type: str
    ids: np.ndarray
    nodes: np.ndarray
    properties: np.ndarray


@dataclass
class KratosPayload:
    """What :func:`to_kratos_model_part` hands Kratos."""

    dim: int
    node_ids: np.ndarray
    points: np.ndarray
    elements: list = field(default_factory=list)
    conditions: list = field(default_factory=list)
    #: SubModelPart path to ``(nodes, elements, conditions)`` ids, parents first.
    parts: dict = field(default_factory=dict)
    #: Variable name to values, one row per node; ``fixed`` is a mask per node.
    nodal: dict = field(default_factory=dict)
    fixed: dict = field(default_factory=dict)
    #: The same per element, then per condition the mesh has a cell for.
    elemental: dict = field(default_factory=dict)
    conditional: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)


def _entity_name(cell_type, dim, nodes, condition):
    """The generic entity of Kratos' core for a cell: a geometry without physics."""
    kind = _CELL_DIM[cell_type]
    if condition:
        return f"{('Point', 'Line', 'Surface')[kind]}Condition{dim}D{nodes}N"
    if kind == dim:
        return f"Element{dim}D{nodes}N"
    return f"{('Point', 'Line', 'Surface')[kind]}Element{dim}D{nodes}N"


def _ids(values, count):
    """The ids a mesh read from Kratos carries, when they are still usable."""
    if values is not None:
        values = np.asarray(values).reshape(-1)
        if (
            len(values) == count
            and np.issubdtype(values.dtype, np.integer)
            and (values > 0).all()
            and len(np.unique(values)) == count
        ):
            return values.astype(np.int64)
    return np.arange(1, count + 1, dtype=np.int64)


def _to_kratos_payload(mesh, elements=None, conditions=None, dim=None):
    """Map a mesh onto nodes, entities and SubModelParts (pure: numpy only)."""
    op = "to_kratos_model_part"
    points = np.asarray(mesh.points, dtype=np.float64)
    tdim = max((cell.dim for cell in mesh.cells), default=0)
    if dim is None:
        planar = points.shape[1] < 3 or not points[:, 2].any()
        dim = 2 if planar and tdim < 3 else 3
    if dim not in (2, 3) or tdim > dim:
        raise InteropError(
            f"meshio++: {op}: dim must be 2 or 3 and no less than the cells'"
        )
    xyz = np.zeros((len(points), 3))
    xyz[:, : points.shape[1]] = points
    node_ids = _ids(mesh.point_data.get(_ID), len(points))
    out = KratosPayload(dim=dim, node_ids=node_ids, points=xyz)

    bases = block_bases(mesh.cells)
    total = sum(len(cell.data) for cell in mesh.cells)
    is_element = np.zeros(total, dtype=bool)
    for b, cell in enumerate(mesh.cells):
        if cell.type not in _CELL_DIM:
            raise InteropError(
                f"meshio++: {op}: Kratos has no element for '{cell.type}'; "
                "convert_cells() makes the types it has"
            )
        is_element[bases[b] : bases[b] + len(cell.data)] = cell.dim == tdim

    def flat(name):
        if name not in mesh.cell_data:
            return None
        return _flatten_cell_data(mesh, name, range(len(mesh.cells)), out.notes)

    carried, tags = flat(_ID), flat(_PROPERTIES)
    tags = (
        np.zeros(total, dtype=np.int64)
        if tags is None
        else tags.reshape(-1).astype(np.int64)
    )
    ids = np.zeros(total, dtype=np.int64)
    for kind in (is_element, ~is_element):
        ids[kind] = _ids(None if carried is None else carried[kind], kind.sum())

    known: dict = {}  # a condition's sorted nodes to its id
    for b, cell in enumerate(mesh.cells):
        rows = slice(bases[b], bases[b] + len(cell.data))
        data = np.asarray(cell.data, dtype=np.int64)
        condition = cell.dim < tdim
        names = (conditions if condition else elements) or {}
        entities = KratosEntities(
            names.get(cell.type)
            or _entity_name(cell.type, dim, data.shape[1], condition),
            cell.type,
            ids[rows],
            node_ids[_node_order.from_meshio("mdpa", cell.type, data)],
            tags[rows],
        )
        (out.conditions if condition else out.elements).append(entities)
        if condition:
            known.update(
                zip(map(tuple, np.sort(data, axis=1).tolist()), ids[rows].tolist())
            )

    _add_parts(mesh, out, ids, is_element, known, conditions or {}, tags)

    for name, values in mesh.point_data.items():
        if name.startswith("mdpa:") or name.endswith(_FIXED):
            continue
        out.nodal[name] = np.asarray(values)
        fixed = mesh.point_data.get(name + _FIXED)
        if fixed is not None:
            out.fixed[name] = np.asarray(fixed).reshape(-1) > 0
    for name in mesh.cell_data:
        values = None if name in (_ID, _PROPERTIES) else flat(name)
        if values is None:
            continue
        out.elemental[name] = values[is_element]
        out.conditional[name] = values[~is_element]
    return out


def _add_parts(mesh, out, ids, is_element, known, names, tags):
    """The regions as SubModelParts; facets no cell of the mesh is become conditions."""
    from ._facets import facet_nodes

    bases = block_bases(mesh.cells)
    total = len(ids)
    next_id = max((int(c.ids.max()) for c in out.conditions if len(c.ids)), default=0)
    made: dict = {}

    def nodes_of(cells):
        found = [np.empty(0, dtype=np.int64)]
        for b, cell in enumerate(mesh.cells):
            here = cells[(cells >= bases[b]) & (cells < bases[b] + len(cell.data))]
            found.append(np.asarray(cell.data, np.int64)[here - bases[b]].reshape(-1))
        return np.unique(np.concatenate(found))

    for region in mesh.regions:
        entries = np.asarray(region.entries, dtype=np.int64)
        part: list = [np.empty(0, dtype=np.int64)] * 3
        if region.kind == "point":
            entries = entries.reshape(-1)
            inside = entries[(entries >= 0) & (entries < len(out.node_ids))]
            part[0] = out.node_ids[inside]
        elif region.kind == "cell":
            entries = entries.reshape(-1)
            inside = entries[(entries >= 0) & (entries < total)]
            part[0] = out.node_ids[nodes_of(inside)]
            part[1] = ids[inside[is_element[inside]]]
            part[2] = ids[inside[~is_element[inside]]]
        else:
            nodes, faces = set(), []
            for cell, facet in entries.reshape(-1, 2).tolist():
                found = facet_nodes(mesh, cell, facet) if 0 <= cell < total else None
                if found is None:
                    out.notes.append(
                        f"region '{region.name}' names facet {facet} of cell {cell}, "
                        "which does not exist"
                    )
                    continue
                kind, row = found
                key = tuple(sorted(row))
                if key not in known:
                    next_id += 1
                    known[key] = next_id
                    made.setdefault(kind, []).append((next_id, row, int(tags[cell])))
                faces.append(known[key])
                nodes.update(row)
            part[0] = out.node_ids[np.array(sorted(nodes), dtype=np.int64)]
            part[2] = np.array(faces, dtype=np.int64)
        path = "/".join(
            piece.replace(".", "_") for piece in region.name.split("/") if piece
        )
        if path != region.name:
            out.notes.append(f"region '{region.name}' is the SubModelPart '{path}'")
        if not path:
            continue
        # A SubModelPart's members are its parent's too, which Kratos sees to.
        before = out.parts.get(path, part)
        out.parts[path] = tuple(
            np.unique(np.concatenate([a, b])) for a, b in zip(before, part)
        )

    for kind, rows in made.items():
        data = np.array([row for _, row, _ in rows], dtype=np.int64)
        out.conditions.append(
            KratosEntities(
                names.get(kind) or _entity_name(kind, out.dim, data.shape[1], True),
                kind,
                np.array([i for i, _, _ in rows], dtype=np.int64),
                out.node_ids[_node_order.from_meshio("mdpa", kind, data)],
                np.array([tag for _, _, tag in rows], dtype=np.int64),
            )
        )


#: Values per entity of the variable types a mesh array can hold.
_SCALARS = {"Double": float, "Integer": int, "Bool": bool}


def _shaped(name, values, kind, notes):
    """``values`` as rows of a variable of type ``kind``; ``None`` when they are not."""
    values = np.asarray(values)
    flat = values.reshape(len(values), -1)
    if not np.issubdtype(flat.dtype, np.number) and flat.dtype != bool:
        width = -1
    elif kind in _SCALARS:
        width = 1
    else:
        width = {"Array": 3, "Vector": flat.shape[1]}.get(kind, -1)
    if kind == "Matrix" and values.ndim == 3:
        return values.astype(np.float64)
    if flat.shape[1] == 2 and width == 3:
        flat = np.column_stack([flat, np.zeros(len(flat))])
    if flat.shape[1] != width:
        notes.append(
            f"'{name}' was dropped: Kratos' {name} is of type {kind}, and the mesh has "
            f"{flat.shape[1]} {flat.dtype} value(s) each"
        )
        return None
    return flat[:, 0] if width == 1 and kind != "Vector" else flat.astype(np.float64)


def to_kratos_model_part(
    mesh, model_part, *, elements=None, conditions=None, dim=None, data: bool = True
):
    """Fill an empty Kratos ModelPart with a mesh.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified). Its cells of the highest dimension become
        elements, the others conditions. Every region becomes a SubModelPart, nested
        where its name has a ``/``; the facets of a side region become conditions.
    model_part :
        the root ``ModelPart`` to fill, without nodes yet. Add the historical variables
        your solver needs before calling this: Kratos takes none once there are nodes.
    elements, conditions :
        entity names by cell type, such as ``{"tetra": "LaplacianElement3D4N"}``. The
        others get the generic entity of Kratos' core, which has a shape and no
        physics.
    dim :
        2 or 3, which picks the generic entities and sets ``DOMAIN_SIZE``. A mesh
        without volumes in the plane ``z = 0`` is 2-D when not given.
    data :
        set the arrays named after a Kratos variable: ``point_data`` as historical
        values (adding the variable where it is missing), with ``<VAR>_fixed_status``
        fixing them, and ``cell_data`` as the entities' values.

    Returns
    -------
    ModelPart
        ``model_part`` itself. ``cell_data["gmsh:physical"]`` gives the Properties ids
        (0 without it), ``"mdpa:id"`` the ids of a mesh that came from Kratos.

    Raises
    ------
    ImportError
        when Kratos is not installed.
    InteropError
        for a cell type Kratos has no element for, or a ModelPart that has nodes.
    """
    KM = _require_kratos("to_kratos_model_part")

    if model_part.IsSubModelPart() or model_part.NumberOfNodes():
        raise InteropError(
            "meshio++: to_kratos_model_part: the ModelPart must be a root one without "
            "nodes"
        )
    payload = _to_kratos_payload(mesh, elements, conditions, dim)
    unknown, nodal = [], []
    kinds: dict = {}
    if data:
        names = {**payload.nodal, **payload.elemental}
        for name in names:
            if KM.KratosGlobals.HasVariable(name):
                kinds[name] = KM.KratosGlobals.GetVariableType(name)
            else:
                unknown.append(name)
        for name in payload.nodal:
            if name not in kinds:
                continue
            if kinds[name] == "Vector" or kinds[name] == "Matrix":
                payload.notes.append(f"'{name}' was dropped: a node takes no matrix")
                continue
            values = _shaped(name, payload.nodal[name], kinds[name], payload.notes)
            if values is not None:
                nodal.append((name, values))
                variable = KM.KratosGlobals.GetVariable(name)
                if not model_part.HasNodalSolutionStepVariable(variable):
                    model_part.AddNodalSolutionStepVariable(variable)
    if unknown:
        payload.notes.append(
            f"{', '.join(repr(n) for n in unknown)} was dropped: no Kratos variable "
            "has that name (import the application that defines it first)"
        )
    _emit("to_kratos_model_part", payload.notes)

    model_part.ProcessInfo[KM.DOMAIN_SIZE] = payload.dim
    for i, xyz in zip(payload.node_ids.tolist(), payload.points.tolist()):
        model_part.CreateNewNode(i, *xyz)
    properties: dict = {}
    for create, blocks in (
        (model_part.CreateNewElement, payload.elements),
        (model_part.CreateNewCondition, payload.conditions),
    ):
        for block in blocks:
            for tag in np.unique(block.properties).tolist():
                if tag not in properties:
                    properties[tag] = (
                        model_part.GetProperties(tag, 0)
                        if model_part.HasProperties(tag)
                        else model_part.CreateNewProperties(tag)
                    )
            for i, nodes, tag in zip(
                block.ids.tolist(), block.nodes.tolist(), block.properties.tolist()
            ):
                create(block.name, i, nodes, properties[tag])

    for path, (nodes, element_ids, condition_ids) in payload.parts.items():
        part = model_part
        for piece in path.split("/"):
            part = (
                part.GetSubModelPart(piece)
                if part.HasSubModelPart(piece)
                else part.CreateSubModelPart(piece)
            )
        part.AddNodes(nodes.tolist())
        part.AddElements(element_ids.tolist())
        part.AddConditions(condition_ids.tolist())

    for name, values in nodal:
        _set_nodal(KM, model_part, payload, name, values, kinds[name])
    if data:
        for arrays, blocks, get in (
            (payload.elemental, payload.elements, model_part.GetElement),
            (payload.conditional, payload.conditions, model_part.GetCondition),
        ):
            ids = [i for block in blocks for i in block.ids.tolist()]
            for name, values in arrays.items():
                if name in kinds and len(values):
                    _set_values(KM, name, values, kinds[name], map(get, ids), payload)
    return model_part


def _dofs(KM, name, kind):
    """The variables whose values can be fixed: a number, or a vector's components."""
    names = {"Double": [name], "Array": [f"{name}_{c}" for c in "XYZ"]}.get(kind, [])
    return [KM.KratosGlobals.GetVariable(n) for n in names]


def _set_nodal(KM, model_part, payload, name, values, kind):
    variable = KM.KratosGlobals.GetVariable(name)
    present = ~np.isnan(values.reshape(len(values), -1)).all(axis=1)
    fixed = payload.fixed.get(name)
    cast = _SCALARS.get(kind, list)
    for row, i in enumerate(payload.node_ids.tolist()):
        node = model_part.GetNode(i)
        if present[row]:
            node.SetSolutionStepValue(variable, cast(values[row]))
        if fixed is not None and fixed[row]:
            for one in _dofs(KM, name, kind):
                node.Fix(one)


def _set_values(KM, name, values, kind, entities, payload):
    values = _shaped(name, values, kind, payload.notes)
    if values is None:
        return
    variable = KM.KratosGlobals.GetVariable(name)
    present = ~np.isnan(values.reshape(len(values), -1)).all(axis=1)
    cast = {"Vector": KM.Vector, "Matrix": KM.Matrix, "Array": KM.Array3}.get(kind)
    for entity, value, here in zip(entities, values, present):
        if here:
            entity.SetValue(
                variable, _SCALARS[kind](value) if cast is None else cast(value)
            )


def from_kratos_model_part(model_part, variables=None) -> Mesh:
    """Read a Kratos ModelPart, or a SubModelPart, as a mesh.

    Parameters
    ----------
    model_part :
        the ``ModelPart``. Elements and conditions become cell blocks, elements first.
    variables :
        names of the variables to read. Everything the ModelPart holds when not given:
        the historical variables of its nodes, and the values set on its elements and
        conditions.

    Returns
    -------
    Mesh
        with the *current* coordinates of the nodes, a cell region for every
        SubModelPart with elements or conditions (``Parts/Left`` for ``Left`` inside
        ``Parts``) and a point region for one with other nodes than theirs.
        ``cell_data["gmsh:physical"]`` holds the Properties ids, and ``"mdpa:id"`` the
        ids where they are not 1, 2, 3 and so on.

    Raises
    ------
    ImportError
        when Kratos is not installed.
    InteropError
        for a geometry no cell type matches, such as a NURBS surface.
    """
    KM = _require_kratos("from_kratos_model_part")
    notes: list = []

    nodes = list(model_part.Nodes)
    node_ids = np.array([node.Id for node in nodes], dtype=np.int64)
    points = np.array([[n.X, n.Y, n.Z] for n in nodes]).reshape(-1, 3)
    order = np.argsort(node_ids)

    def rows(ids):
        ids = np.asarray(ids, dtype=np.int64)
        return order[np.searchsorted(node_ids, ids, sorter=order)]

    cells, entities, properties, carried = [], [], [], []
    where: list = [{}, {}]  # element id, condition id to cell
    start = 0
    types: dict = {}
    for kind, container in enumerate((model_part.Elements, model_part.Conditions)):
        blocks: list = []
        for entity in container:
            kratos_type = entity.GetGeometry().GetGeometryType()
            cell_type = types.get(kratos_type)
            if cell_type is None:
                cell_type = types[kratos_type] = _cell_type(kratos_type)
            if not blocks or blocks[-1][0] != cell_type:
                blocks.append((cell_type, []))
            blocks[-1][1].append(entity)
        for cell_type, members in blocks:
            data = rows(_connectivity(KM, container, members, len(blocks) == 1))
            cells.append(
                CellBlock(cell_type, _node_order.to_meshio("mdpa", cell_type, data))
            )
            ids = np.array([e.Id for e in members], dtype=np.int64)
            where[kind].update(zip(ids.tolist(), range(start, start + len(ids))))
            start += len(ids)
            carried.append(ids)
            entities.append(members)
            properties.append(
                np.array([e.Properties.Id for e in members], dtype=np.int64)
            )

    point_data = {}
    for name in _names(KM, variables, model_part.GetHistoricalVariablesNames()):
        variable = KM.KratosGlobals.GetVariable(name)
        if not model_part.HasNodalSolutionStepVariable(variable):
            continue
        point_data[name] = np.array([n.GetSolutionStepValue(variable) for n in nodes])
        parts = _dofs(KM, name, KM.KratosGlobals.GetVariableType(name))
        fixed = [bool(parts) and all(n.IsFixed(p) for p in parts) for n in nodes]
        if any(fixed):
            point_data[name + _FIXED] = np.array(fixed, dtype=np.int64)

    cell_data = _entity_values(KM, model_part, variables, entities, notes)
    if any(p.any() for p in properties):
        cell_data[_PROPERTIES] = properties
    split = [len(where[0]), len(where[1])]
    all_ids = np.concatenate([np.empty(0, dtype=np.int64), *carried])
    if not np.array_equal(
        all_ids, np.concatenate([np.arange(1, n + 1) for n in split])
    ):
        cell_data[_ID] = carried
    if not np.array_equal(node_ids, np.arange(1, len(node_ids) + 1)):
        point_data[_ID] = node_ids

    regions = _regions(model_part, rows, where, cells)
    _emit("from_kratos_model_part", notes)
    return Mesh(
        points, cells, point_data=point_data, cell_data=cell_data, regions=regions
    )


def _connectivity(KM, container, members, whole):
    """The node ids of ``members``: all at once where Kratos (10.4) can, which it does
    for a container of one geometry only."""
    if whole and hasattr(KM, "TensorAdaptors"):
        adaptor = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(container)
        adaptor.CollectData()
        return np.array(adaptor.data, dtype=np.int64)
    return [[node.Id for node in entity.GetGeometry()] for entity in members]


def _cell_type(kratos_type):
    from .mdpa._mdpa import _kratos_geometries_to_meshio_type

    kind = str(kratos_type).rpartition("Kratos_")[2]
    cell_type = _kratos_geometries_to_meshio_type.get(kind)
    if cell_type is None:
        raise InteropError(
            f"meshio++: from_kratos_model_part: no cell type matches Kratos' "
            f"geometry '{kind}'"
        )
    return cell_type


def _names(KM, wanted, present):
    """The variables to read: whole ones, of a type a mesh array can hold."""
    out = []
    for name in sorted(present) if wanted is None else wanted:
        if not KM.KratosGlobals.HasVariable(name):
            raise InteropError(
                f"meshio++: from_kratos_model_part: Kratos has no variable '{name}'"
            )
        if wanted is None and name[-2:] in ("_X", "_Y", "_Z") and name[:-2] in present:
            continue
        if KM.KratosGlobals.GetVariableType(name) in (
            *_SCALARS,
            "Array",
            "Vector",
            "Matrix",
        ):
            out.append(name)
    return out


def _entity_values(KM, model_part, variables, entities, notes):
    """The values set on elements and conditions, NaN on those without."""
    present: set = set()
    if variables is None:
        for container in (model_part.Elements, model_part.Conditions):
            if len(container):
                present.update(
                    model_part.GetNonHistoricalVariablesNames(container, True)
                )
    out = {}
    for name in _names(KM, variables, present):
        variable = KM.KratosGlobals.GetVariable(name)
        found = [
            [np.asarray(e.GetValue(variable)) if e.Has(variable) else None for e in es]
            for es in entities
        ]
        shapes = {v.shape for block in found for v in block if v is not None}
        if not shapes:
            continue
        if len(shapes) > 1:
            notes.append(f"'{name}' was dropped: its size differs between entities")
            continue
        shape = shapes.pop()
        out[name] = [
            np.array(
                [np.full(shape, np.nan) if v is None else v for v in block]
            ).reshape(len(block), *shape)
            for block in found
        ]
    return out


def _regions(model_part, rows, where, cells):
    """A cell region, a point region or both for every SubModelPart."""
    bases = block_bases(cells)
    out = []

    def visit(part, prefix):
        for child in part.SubModelParts:
            name = prefix + child.Name
            members = [where[0][e.Id] for e in child.Elements]
            members += [where[1][c.Id] for c in child.Conditions]
            entries = np.array(sorted(members), dtype=np.int64)
            own = np.sort(rows([n.Id for n in child.Nodes]))
            if len(entries):
                block = np.searchsorted(bases, entries, side="right") - 1
                dims = {cells[b].dim for b in np.unique(block)}
                out.append(
                    Region(
                        name, "cell", entries, dim=dims.pop() if len(dims) == 1 else -1
                    )
                )
                theirs = np.unique(
                    np.concatenate(
                        [
                            np.asarray(cells[b].data)[
                                entries[block == b] - bases[b]
                            ].reshape(-1)
                            for b in np.unique(block)
                        ]
                    )
                )
            else:
                theirs = np.empty(0, dtype=np.int64)
            if not len(entries) or not np.array_equal(own, theirs):
                out.append(Region(name, "point", own, dim=0))
            visit(child, name + "/")

    visit(model_part, "")
    return out
