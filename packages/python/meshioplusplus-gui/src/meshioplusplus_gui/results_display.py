"""Display-side results helpers: field components, deformed shape, extrema
and entity IDs (no Qt, no VTK).

Everything here is display-only: functions return new arrays or a shallow
copy of the mesh and never modify the document's mesh.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

import meshioplusplus as mio

from .calculator import (
    _as_3x3_tensors,
    field_array,
    principal_values,
    von_mises_stress,
)

#: Point-data keys readers use for original node IDs, in order of preference.
NODE_ID_KEYS = (
    "nastran:nid",
    "abaqus:id",
    "mdpa:id",
    "lsdyna:nid",
    "radioss:node_id",
    "med:num",
    "libmesh:id",
    "global:node_id",
)
#: Cell-data keys readers use for original element IDs.
CELL_ID_KEYS = (
    "nastran:eid",
    "abaqus:id",
    "mdpa:id",
    "lsdyna:eid",
    "radioss:element_id",
    "med:num",
    "global:cell_id",
)

_TENSOR_COMPONENTS = (
    "von_mises",
    "principal_max",
    "principal_mid",
    "principal_min",
    "xx",
    "yy",
    "zz",
    "xy",
    "yz",
    "xz",
)
_TENSOR_INDEX = {
    "xx": (0, 0),
    "yy": (1, 1),
    "zz": (2, 2),
    "xy": (0, 1),
    "yz": (1, 2),
    "xz": (0, 2),
}
_LABELS = {
    "magnitude": "magnitude",
    "von_mises": "von Mises",
    "principal_max": "max principal",
    "principal_mid": "mid principal",
    "principal_min": "min principal",
}
_DISPLACEMENT_NAMES = ("displacement", "displacements", "disp", "u", "displ")


# -- components ---------------------------------------------------------------
def n_components(values) -> int:
    a = np.asarray(values)
    if a.ndim <= 1:
        return 1
    return int(np.prod(a.shape[1:]))


def component_options(n_comp: int) -> list[str]:
    """Components offered for an array of ``n_comp`` components: none for a
    scalar, ``magnitude`` and ``x``/``y``/``z`` for a vector, the tensor
    derived values and entries for 6 (Voigt) or 9 components."""
    if n_comp <= 1:
        return []
    if n_comp in (2, 3):
        return ["magnitude", *"xyz"[:n_comp]]
    if n_comp in (6, 9):
        return list(_TENSOR_COMPONENTS)
    return ["magnitude", *(f"c{i}" for i in range(n_comp))]


def default_component(n_comp: int) -> Optional[str]:
    """What a field is coloured by when first picked: von Mises for a tensor,
    the magnitude (``None``) otherwise."""
    return "von_mises" if n_comp in (6, 9) else None


def component_label(component: Optional[str]) -> str:
    if component is None:
        return ""
    return _LABELS.get(component, component)


def component_values(values, component: Optional[str]) -> np.ndarray:
    """One value per entity: ``values`` itself for a scalar, else the chosen
    component (``None`` or ``"magnitude"``: the Euclidean norm)."""
    a = np.asarray(values, dtype=float)
    if a.ndim == 1:
        return a
    a = a.reshape(len(a), -1)
    k = a.shape[1]
    if component in (None, "magnitude"):
        return np.linalg.norm(a, axis=1)
    if k in (2, 3) and component in ("x", "y", "z"):
        i = "xyz".index(component)
        if i >= k:
            raise ValueError(f"a {k}-component field has no {component!r}")
        return a[:, i]
    if k in (6, 9):
        if component == "von_mises":
            return von_mises_stress(a)
        if component.startswith("principal_"):
            col = {"principal_min": 0, "principal_mid": 1, "principal_max": 2}.get(
                component
            )
            if col is None:
                raise ValueError(f"unknown component {component!r}")
            return principal_values(a)[:, col]
        if component in _TENSOR_INDEX:
            i, j = _TENSOR_INDEX[component]
            return _as_3x3_tensors(a)[:, i, j]
    if component.startswith("c") and component[1:].isdigit():
        i = int(component[1:])
        if i < k:
            return a[:, i]
    raise ValueError(
        f"{component!r} is not a component of a {k}-component field "
        f"(have {component_options(k)})"
    )


def field_values(mesh, color_by: str, component: Optional[str] = None):
    """``(association, values)``: one value per point or cell (cells in
    block order) of ``color_by`` (``"point:<name>"``/``"cell:<name>"``)."""
    assoc, arr = field_array(mesh, color_by)
    return assoc, component_values(arr, component)


def field_components(mesh, color_by: str) -> int:
    return n_components(field_array(mesh, color_by)[1])


def field_range(mesh, color_by: str, component: Optional[str] = None) -> tuple:
    _, values = field_values(mesh, color_by, component)
    finite = values[np.isfinite(values)]
    if not len(finite):
        raise ValueError(f"{color_by!r} has no finite value")
    return float(finite.min()), float(finite.max())


def display_array_name(color_by: str, component: Optional[str]) -> str:
    """Name of the derived array a component is drawn from (shown as the
    colour bar title)."""
    base = color_by.split(":", 1)[-1]
    return f"{base} · {component_label(component)}" if component else base


# -- deformed shape -----------------------------------------------------------
def displacement_fields(mesh) -> list[str]:
    """Point vector fields (2 or 3 components) a mesh can be warped by."""
    out = []
    for name in sorted(mesh.point_data):
        a = np.asarray(mesh.point_data[name])
        if a.ndim == 2 and a.shape[1] in (2, 3) and a.dtype.kind in "iuf":
            out.append(name)
    return out


def default_displacement(mesh) -> Optional[str]:
    """The point vector field that looks like a displacement, if any."""
    fields = displacement_fields(mesh)
    for name in fields:
        low = name.lower().split(":")[-1]
        if low in _DISPLACEMENT_NAMES or low.startswith("displacement"):
            return name
    return None


def bbox_diagonal(mesh) -> float:
    pts = np.asarray(mesh.points, dtype=float)
    if not len(pts):
        return 0.0
    return float(np.linalg.norm(pts.max(axis=0) - pts.min(axis=0)))


def auto_warp_scale(mesh, field: str, fraction: float = 0.1) -> float:
    """Scale that makes the largest displacement ``fraction`` of the
    bounding-box diagonal (1.0 when nothing moves)."""
    disp = np.asarray(mesh.point_data[field], dtype=float)
    largest = float(np.linalg.norm(disp, axis=1).max()) if len(disp) else 0.0
    diag = bbox_diagonal(mesh)
    if largest <= 0.0 or diag <= 0.0:
        return 1.0
    scale = fraction * diag / largest
    # two significant figures: a scale an engineer can quote
    exponent = np.floor(np.log10(scale))
    return float(np.round(scale / 10**exponent, 1) * 10**exponent)


def warped_points(mesh, field: str, scale: float) -> np.ndarray:
    pts = np.asarray(mesh.points, dtype=float).copy()
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    disp = np.asarray(mesh.point_data[field], dtype=float)
    pts[:, : disp.shape[1]] += float(scale) * disp
    return pts


def display_mesh(mesh, view):
    """The mesh a view draws: warped by ``view.warp_field`` and carrying the
    chosen component as its own array. Returns ``(mesh, array_name)``;
    ``array_name`` is ``None`` when the field itself is drawn."""
    warp = getattr(view, "warp_field", None)
    component = getattr(view, "component", None)
    derived = bool(view.color_by) and component not in (None, "magnitude")
    if not warp and not derived:
        return mesh, None
    points = mesh.points
    if warp and warp in mesh.point_data:
        points = warped_points(mesh, warp, view.warp_scale)
    out = mio.Mesh(
        points,
        mesh.cells,
        point_data=dict(mesh.point_data),
        cell_data=dict(mesh.cell_data),
    )
    if not derived:
        return out, None
    name = display_array_name(view.color_by, component)
    assoc, values = field_values(mesh, view.color_by, component)
    if assoc == "point":
        out.point_data[name] = values
    else:
        sizes = [len(b) for b in mesh.cells]
        out.cell_data[name] = list(np.split(values, np.cumsum(sizes)[:-1]))
    return out, name


# -- entity IDs ---------------------------------------------------------------
def id_source(mesh, entity: str) -> Optional[str]:
    """The data key holding original IDs of ``entity`` (``"node"``/``"cell"``),
    or ``None`` when IDs are 1-based indices."""
    if entity == "node":
        for key in NODE_ID_KEYS:
            a = mesh.point_data.get(key)
            if a is not None:
                a = np.asarray(a)
                if a.ndim == 1 and len(a) == len(mesh.points) and a.dtype.kind in "iu":
                    return key
        return None
    if entity == "cell":
        sizes = [len(b) for b in mesh.cells]
        for key in CELL_ID_KEYS:
            blocks = mesh.cell_data.get(key)
            if blocks is None or len(blocks) != len(sizes):
                continue
            if all(
                np.asarray(b).ndim == 1
                and len(b) == n
                and np.asarray(b).dtype.kind in "iu"
                for b, n in zip(blocks, sizes)
            ):
                return key
        return None
    raise ValueError("entity must be 'node' or 'cell'")


def entity_ids(mesh, entity: str) -> np.ndarray:
    """IDs shown for every node or cell (cells in block order): the reader's
    original IDs when the mesh carries them, else 1-based indices."""
    key = id_source(mesh, entity)
    if entity == "node":
        if key is not None:
            return np.asarray(mesh.point_data[key], dtype=np.int64)
        return np.arange(1, len(mesh.points) + 1, dtype=np.int64)
    if key is not None:
        return np.concatenate(
            [np.asarray(b, dtype=np.int64) for b in mesh.cell_data[key]]
        )
    return np.arange(1, sum(len(b) for b in mesh.cells) + 1, dtype=np.int64)


def index_of_id(mesh, entity: str, entity_id: int) -> int:
    """0-based index of the node or cell shown as ``entity_id``."""
    ids = entity_ids(mesh, entity)
    hits = np.flatnonzero(ids == int(entity_id))
    if not len(hits):
        raise KeyError(f"no {entity} with ID {entity_id}")
    return int(hits[0])


def cell_nodes(mesh, cell: int) -> np.ndarray:
    """Node indices of global cell ``cell`` (block order)."""
    offset = 0
    for block in mesh.cells:
        n = len(block)
        if cell < offset + n:
            row = block.data[cell - offset]
            return np.asarray(row, dtype=np.int64).ravel()
        offset += n
    raise IndexError(f"cell {cell} outside 0..{offset - 1}")


def entity_location(mesh, entity: str, index: int, points=None) -> np.ndarray:
    """A node's coordinates or a cell's centroid (of ``points`` when given,
    e.g. warped ones)."""
    pts = np.asarray(mesh.points if points is None else points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    if entity == "node":
        return pts[index]
    return pts[cell_nodes(mesh, index)].mean(axis=0)


# -- extrema ------------------------------------------------------------------
def extrema(mesh, color_by: str, component: Optional[str] = None, points=None):
    """Where ``color_by`` (its ``component``) is smallest and largest:
    ``{"min": {...}, "max": {...}}``, each with ``value``, ``entity``
    (``"node"``/``"cell"``), ``index``, ``id`` and ``location``."""
    assoc, values = field_values(mesh, color_by, component)
    entity = "node" if assoc == "point" else "cell"
    finite = np.isfinite(values)
    if not finite.any():
        raise ValueError(f"{color_by!r} has no finite value")
    masked = np.where(finite, values, np.nan)
    ids = entity_ids(mesh, entity)
    out = {}
    for key, pos in (("min", np.nanargmin(masked)), ("max", np.nanargmax(masked))):
        pos = int(pos)
        out[key] = {
            "value": float(values[pos]),
            "entity": entity,
            "index": pos,
            "id": int(ids[pos]),
            "location": entity_location(mesh, entity, pos, points).tolist(),
        }
    return out


def format_value(value: float) -> str:
    return f"{value:.4g}"


def extremum_label(kind: str, ext: dict) -> str:
    return f"{kind} {format_value(ext['value'])} @ {ext['entity']} {ext['id']}"
