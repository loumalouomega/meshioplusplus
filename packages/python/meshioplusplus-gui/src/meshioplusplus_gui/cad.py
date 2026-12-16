"""CAD entities on meshes: which B-rep face or edge each cell belongs to. No Qt.

Two kinds of mesh carry B-rep entity ids, and the GUI picks on both:

* a CAD read (STEP/IGES through OpenCASCADE, Kratos CAD JSON without a
  kernel): ``cad:kind`` (0 face, 1 edge) and ``cad:index`` (into
  ``info["brep"]["faces"]`` or ``["edges"]``) per cell, the B-rep in
  ``mesh.info["brep"]``;
* the output of :func:`meshioplusplus.mesh_cad_surface`: ``cad:face`` on its
  triangles and ``cad:edge`` on its ``line`` cells.

A STEP read carries only its face triangulation; :func:`edge_overlay` samples
the B-rep's edges with :func:`meshioplusplus.cad_json.sample` so they can be
drawn and picked too.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

import meshioplusplus as mio

FACE, EDGE = 0, 1
KIND_NAMES = {FACE: "face", EDGE: "edge"}

#: Temporary cell data used to hand a face selection to ``crop``.
_SELECTED = "gui:selected"


def is_cad(mesh) -> bool:
    """Whether ``mesh`` carries a B-rep (``mesh.info["brep"]``)."""
    info = getattr(mesh, "info", None)
    return isinstance(info, dict) and isinstance(info.get("brep"), dict)


def _flat(mesh, name) -> Optional[np.ndarray]:
    blocks = mesh.cell_data.get(name)
    if blocks is None or len(blocks) != len(mesh.cells):
        return None
    return np.concatenate([np.asarray(b).reshape(len(b), -1)[:, 0] for b in blocks])


def entity_ids(mesh):
    """``(kind, index)`` per cell, block-major, or ``None`` without CAD ids.

    ``kind`` is :data:`FACE`, :data:`EDGE` or -1 (neither); ``index`` is the
    B-rep face or edge index (-1 where there is none).
    """
    kind = _flat(mesh, "cad:kind")
    index = _flat(mesh, "cad:index")
    if kind is not None and index is not None:
        return kind.astype(np.int64), index.astype(np.int64)
    face = _flat(mesh, "cad:face")
    edge = _flat(mesh, "cad:edge")
    if face is None and edge is None:
        return None
    dims = np.concatenate([np.full(len(b), b.dim) for b in mesh.cells])
    n = len(dims)
    kind = np.full(n, -1, dtype=np.int64)
    index = np.full(n, -1, dtype=np.int64)
    if face is not None:
        on_face = (dims == 2) & (face >= 0)
        kind[on_face], index[on_face] = FACE, face[on_face]
    if edge is not None:
        on_edge = (dims == 1) & (edge >= 0)
        kind[on_edge], index[on_edge] = EDGE, edge[on_edge]
    return kind, index


def entity_of(mesh, cell: int):
    """``("face"|"edge", index)`` of global cell ``cell``, or ``None``."""
    ids = entity_ids(mesh)
    if ids is None or not 0 <= cell < len(ids[0]):
        return None
    kind, index = int(ids[0][cell]), int(ids[1][cell])
    if kind not in KIND_NAMES or index < 0:
        return None
    return KIND_NAMES[kind], index


def cells_of(mesh, faces=(), edges=()) -> np.ndarray:
    """Global indices of the cells on the given B-rep faces and edges."""
    ids = entity_ids(mesh)
    if ids is None:
        return np.zeros(0, dtype=np.int64)
    kind, index = ids
    mask = np.zeros(len(kind), dtype=bool)
    if len(faces):
        mask |= (kind == FACE) & np.isin(index, list(faces))
    if len(edges):
        mask |= (kind == EDGE) & np.isin(index, list(edges))
    return np.flatnonzero(mask)


def parse_entities(text: str):
    """Faces and edges named in ``text`` such as ``"face 3, edge 1, face 5"``
    (also ``f3`` and ``e1``). Returns ``(faces, edges)`` as sorted lists and
    raises ``ValueError`` for a word that is neither."""
    import re

    faces, edges = set(), set()
    for part in re.split(r"[;,]", text or ""):
        part = part.strip().lower()
        if not part:
            continue
        m = re.fullmatch(r"(face|f|edge|e)\s*(\d+)", part)
        if m is None:
            raise ValueError(f"expected 'face N' or 'edge N', got {part!r}")
        (faces if m.group(1).startswith("f") else edges).add(int(m.group(2)))
    return sorted(faces), sorted(edges)


_OVERLAYS: dict = {}


def edge_overlay(mesh):
    """The B-rep edges of a CAD read that has no edge cells of its own, as a
    ``line`` mesh with ``cad:kind``/``cad:index``; ``None`` otherwise.
    Cached per mesh object."""
    if hasattr(mesh, "_solid_model"):
        return mesh._solid_model.edges
    if not is_cad(mesh):
        return None
    ids = entity_ids(mesh)
    if ids is not None and np.any(ids[0] == EDGE):
        return None
    key = id(mesh)
    cached = _OVERLAYS.get(key)
    if cached is not None and cached[0] is mesh:
        return cached[1]
    sampled = mio.cad_json.sample(mesh.info["brep"], edges=True)
    keep = [i for i, b in enumerate(sampled.cells) if b.dim == 1]
    if not keep:
        overlay = None
    else:
        overlay = mio.Mesh(
            sampled.points,
            [sampled.cells[i] for i in keep],
            cell_data={
                k: [v[i] for i in keep]
                for k, v in sampled.cell_data.items()
                if k in ("cad:kind", "cad:index")
            },
        )
    if len(_OVERLAYS) > 16:
        _OVERLAYS.clear()
    _OVERLAYS[key] = (mesh, overlay)
    return overlay


def faces_submesh(mesh, faces):
    """The cells of ``mesh`` on the given B-rep faces, as a new mesh (through
    :func:`meshioplusplus.crop`, so regions and data follow its rules)."""
    ids = entity_ids(mesh)
    if ids is None:
        raise ValueError("this mesh carries no CAD face ids")
    kind, index = ids
    mask = ((kind == FACE) & np.isin(index, list(faces))).astype(np.int32)
    if not mask.any():
        raise ValueError(f"no cell lies on faces {sorted(faces)}")
    work = mio.Mesh(
        mesh.points,
        mesh.cells,
        point_data=dict(mesh.point_data),
        cell_data=dict(mesh.cell_data),
    )
    work.cell_data[_SELECTED] = np.split(
        mask, np.cumsum([len(b) for b in mesh.cells])[:-1]
    )
    sub = mio.crop(work, where=(_SELECTED, "==", 1))
    sub.cell_data.pop(_SELECTED, None)
    return sub
