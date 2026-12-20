"""Display-side results helpers: field components, deformed shape, extrema
and entity IDs (no Qt, no VTK).

Everything here is display-only: functions return new arrays or a shallow
copy of the mesh and never modify the document's mesh.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

import meshioplusplus as mio

from .calculator import _as_3x3_tensors, field_array, principal_values, von_mises_stress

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
    if k == 1 and component is None:
        return a[:, 0]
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


#: Cell array holding the part codes of a ``part:*`` colouring.
PART_ARRAY = "part"


def display_mesh(mesh, view, part=None, *, conversion=None):
    """The mesh a view draws: warped by ``view.warp_field`` and carrying the
    chosen component (or, with ``part=(codes, names)``, the part codes) as an
    array of its own. Returns ``(mesh, array_name)``; ``array_name`` is
    ``None`` when the field itself is drawn."""
    warp = getattr(view, "warp_field", None)
    component = getattr(view, "component", None)
    if is_part(view.color_by):
        derived = part is not None
    else:
        derived = bool(view.color_by) and component not in (None, "magnitude")
    if conversion and conversion[0] != (view.color_by, component):
        conversion = None
    derived = derived or conversion is not None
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
    if is_part(view.color_by):
        sizes = [len(b) for b in mesh.cells]
        codes = np.asarray(part[0], dtype=float)
        out.cell_data[PART_ARRAY] = list(np.split(codes, np.cumsum(sizes)[:-1]))
        return out, PART_ARRAY
    name = display_array_name(view.color_by, component)
    if conversion:
        from .field_units import convert

        assoc, raw = field_array(mesh, view.color_by)
        values = component_values(convert(raw, *conversion[1:]), component)
    else:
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
    return int(indices_of_ids(mesh, entity, [entity_id])[0])


def indices_of_ids(mesh, entity: str, requested) -> np.ndarray:
    """Resolve displayed IDs in request order, taking the first occurrence of ties."""
    ids = entity_ids(mesh, entity)
    wanted = np.asarray(requested, dtype=np.int64)
    if np.array_equal(ids, wanted) and id_source(mesh, entity) is None:
        return np.arange(len(ids))
    if len(wanted) == 1:
        hits = np.flatnonzero(ids == wanted[0])
        if not len(hits):
            raise KeyError(f"no {entity} with ID {wanted[0]}")
        return hits[:1]
    order = None if id_source(mesh, entity) is None else np.argsort(ids, kind="stable")
    positions = np.searchsorted(ids, wanted, sorter=order)
    valid = positions < len(ids)
    if order is not None:
        positions[valid] = order[positions[valid]]
    valid[valid] = ids[positions[valid]] == wanted[valid]
    if not valid.all():
        raise KeyError(f"no {entity} with ID {wanted[~valid][0]}")
    return positions


def cell_nodes(mesh, cell: int) -> np.ndarray:
    """Node indices of global cell ``cell`` (block order)."""
    from .readout import _cell_points, _locate

    block, local = _locate(mesh, int(cell))
    return _cell_points(mesh.cells[block].data[local])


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
def extrema(
    mesh,
    color_by: str,
    component: Optional[str] = None,
    points=None,
    *,
    conversion=None,
):
    """Where ``color_by`` (its ``component``) is smallest and largest:
    ``{"min": {...}, "max": {...}}``, each with ``value``, ``entity``
    (``"node"``/``"cell"``), ``index``, ``id`` and ``location``."""
    if conversion:
        from .field_units import convert

        assoc, raw = field_array(mesh, color_by)
        values = component_values(convert(raw, *conversion[1:]), component)
    else:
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


# -- colour by part -----------------------------------------------------------
#: What ``color_by="part:<mode>"`` colours cells by.
PART_MODES = ("block", "cell_type", "region", "material")
#: A qualitative palette for parts (distinct in hue and lightness).
PART_PALETTE = (
    (0.122, 0.467, 0.706),
    (1.000, 0.498, 0.055),
    (0.173, 0.627, 0.173),
    (0.839, 0.153, 0.157),
    (0.580, 0.404, 0.741),
    (0.549, 0.337, 0.294),
    (0.890, 0.467, 0.761),
    (0.498, 0.498, 0.498),
    (0.737, 0.741, 0.133),
    (0.090, 0.745, 0.812),
    (0.682, 0.780, 0.910),
    (1.000, 0.733, 0.471),
)
#: Colour of cells outside every region or material.
UNASSIGNED_COLOR = (0.82, 0.82, 0.82)
UNASSIGNED = "(none)"


def part_label(mode: str) -> str:
    return mode.replace("_", " ").capitalize()


def is_part(color_by: Optional[str]) -> bool:
    return bool(color_by) and color_by.startswith("part:")


def part_modes(mesh, sections=()) -> list[str]:
    """The part colourings a mesh offers: blocks and cell types always,
    regions when it has any, materials when ``sections`` assign some."""
    from .history import _region_names

    modes = ["block", "cell_type"]
    if _region_names(mesh):
        modes.append("region")
    if sections:
        modes.append("material")
    return modes


def part_values(mesh, mode: str, sections=()) -> tuple[np.ndarray, list[str]]:
    """``(codes, names)``: one code per cell (block order) indexing ``names``.
    ``sections`` are ``(region, material)`` pairs for ``mode="material"``;
    a cell in several regions takes the first (sorted by name, or the first
    section)."""
    from .history import _region_names
    from .layers import _region_cell_indices

    sizes = [len(b) for b in mesh.cells]
    n = sum(sizes)
    if mode == "block":
        codes = np.repeat(np.arange(len(sizes)), sizes)
        return codes, [f"{i}: {b.type}" for i, b in enumerate(mesh.cells)]
    if mode == "cell_type":
        names = list(dict.fromkeys(b.type for b in mesh.cells))
        codes = np.repeat([names.index(b.type) for b in mesh.cells], sizes)
        return codes.astype(np.int64), names
    if mode == "region":
        groups = [(name, name) for name in sorted(_region_names(mesh))]
    elif mode == "material":
        groups = [(region, material) for region, material in sections]
    else:
        raise ValueError(f"mode must be one of {PART_MODES}")
    names: list[str] = []
    codes = np.full(n, -1, dtype=np.int64)
    for region, label in groups:
        cells = _region_cell_indices(mesh, region)
        if label not in names:
            names.append(label)
        free = cells[codes[cells] < 0]
        codes[free] = names.index(label)
    if (codes < 0).any():
        codes[codes < 0] = len(names)
        names.append(UNASSIGNED)
    return codes, names


def part_colors(names: list[str]) -> list[tuple]:
    colours = []
    for i, name in enumerate(names):
        if name == UNASSIGNED:
            colours.append(UNASSIGNED_COLOR)
        else:
            colours.append(PART_PALETTE[i % len(PART_PALETTE)])
    return colours


#: More nodes or cells than this are only labelled where cells are highlighted.
LABEL_LIMIT = 5000


# -- results table ------------------------------------------------------------
TABLE_COLUMNS = ("group", "count", "min", "min_id", "max", "max_id", "mean", "sum")


def sample_summary(values, ids):
    """Finite scalar reductions and first responsible IDs in request order."""
    finite = np.isfinite(values)
    if not finite.any():
        return None
    masked = np.where(finite, values, np.nan)
    lo, hi = int(np.nanargmin(masked)), int(np.nanargmax(masked))
    return {
        "min": float(values[lo]),
        "min_id": int(ids[lo]),
        "max": float(values[hi]),
        "max_id": int(ids[hi]),
        "mean": float(np.nanmean(masked)),
        "sum": float(np.nansum(masked)),
    }


def group_stats(mesh, color_by, component, codes, names) -> list[dict]:
    """Per-group statistics of a field: one row per name (cells by ``codes``;
    a point field takes the nodes of those cells) and a last ``(all)`` row.
    Groups without entities are left out."""
    assoc, values = field_values(mesh, color_by, component)
    entity = "node" if assoc == "point" else "cell"
    ids = entity_ids(mesh, entity)
    codes = np.asarray(codes)
    groups = []
    for code, name in enumerate(names):
        cells = np.flatnonzero(codes == code)
        if not len(cells):
            continue
        if entity == "node":
            index = np.unique(np.concatenate([cell_nodes(mesh, c) for c in cells]))
        else:
            index = cells
        groups.append((name, index))
    groups.append(("(all)", np.arange(len(values))))
    rows = []
    for name, index in groups:
        sub = values[index]
        stats = sample_summary(sub, ids[index])
        if stats is not None:
            rows.append(
                {"group": name, "entity": entity, "count": int(len(index)), **stats}
            )
    return rows


def write_rows_csv(path, rows: list[dict]) -> None:
    import csv

    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(("entity", *TABLE_COLUMNS))
        for row in rows:
            writer.writerow((row["entity"], *(row[c] for c in TABLE_COLUMNS)))


def field_filter_spec(field, spec):
    """Normalise the serialisable filter on a displayed scalar component."""
    if spec is None:
        return None
    if not field or is_part(field):
        raise ValueError("Choose a point or cell field first")
    mode, *args = spec
    values = tuple(float(v) for v in args)
    if not all(np.isfinite(values)):
        raise ValueError("Filter values must be finite")
    if mode == "iso":
        if not field.startswith("point:"):
            raise ValueError("Contours require point data")
        if not 1 <= len(values) <= 32:
            raise ValueError("Enter 1 to 32 contour levels")
        return (mode, *sorted(set(values)))
    if mode not in ("any", "all") or len(values) != 2 or values[0] > values[1]:
        raise ValueError("Expected an inclusive interval with minimum ≤ maximum")
    return (mode, *values)


def extract_contours(mesh, field, component, levels):
    """Cut the unwarped mesh at the selected display values, retaining parent IDs."""
    _, *levels = field_filter_spec(field, ("iso", *levels))
    _, values = field_values(mesh, field, component)
    if not np.isfinite(values).all():
        raise ValueError("Contours require finite point values")
    name = field.split(":", 1)[1]
    source = mesh
    if n_components(mesh.point_data[name]) > 1:
        name = display_array_name(field, component or "magnitude")
        while name in mesh.point_data:
            name += "_"
        source = mio.Mesh(
            mesh.points,
            mesh.cells,
            point_data={**mesh.point_data, name: values},
            cell_data=dict(mesh.cell_data),
        )
    result = mio.isosurface(source, name, levels, record_parent_ids=True)
    if not any(len(block) for block in result.cells):
        raise ValueError("No contour crosses this mesh at the requested levels")
    return result
