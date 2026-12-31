"""A mesh's graph and its coarsenings, as a multiscale graph network reads them.

:func:`multiscale_graph` builds in one call what a data loader otherwise
assembles from :func:`~meshioplusplus.edge_index`,
:func:`~meshioplusplus.bistride_hierarchy`, :func:`~meshioplusplus.edge_vectors`,
:func:`~meshioplusplus.proximity_graph` and
:func:`~meshioplusplus.transfer_operator`: per level the positions, the edges in
both directions and their features, and between two levels the interpolation.
The C++ core does the work; the numpy twin of ``"bistride"`` below states the same
rules and is what the core is tested against. See ``doc/proximity_graphs.md``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from ._fallback import core_op_declined

__all__ = [
    "MultiscaleGraph",
    "MultiscaleLevel",
    "multiscale_graph",
    "to_multiscale_pyg",
]

#: Bumped when the recorded schema changes meaning.
MULTISCALE_GRAPH_VERSION = 1

_COARSENINGS = ("bistride", "decimate", "agglomerate")
_PREFIX = "meshio++: multiscale_graph: "


@dataclass(frozen=True)
class MultiscaleLevel:
    """One level of a :class:`MultiscaleGraph`, all in its own numbering.

    ``ids`` and ``prolongation`` point at the next, coarser level and are ``None``
    on the last one. ``ids`` names the rows that survive into it, for
    ``"bistride"`` alone. ``prolongation`` is the ``(indptr, indices, weights)`` of
    the CSR matrix that interpolates its values to this level.
    """

    points: np.ndarray
    edge_index: np.ndarray
    edge_features: Optional[np.ndarray] = None
    ids: Optional[np.ndarray] = None
    prolongation: Optional[tuple] = None


@dataclass(frozen=True)
class MultiscaleGraph:
    """The levels, the finest first, and the finest level's world edges."""

    levels: tuple
    world_edge_index: Optional[np.ndarray] = None
    world_edge_features: Optional[np.ndarray] = None
    schema: dict = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.levels)

    @property
    def num_levels(self) -> int:
        """How many coarsenings; ``len(self.levels) - 1``."""
        return len(self.levels) - 1

    def prolongation_matrix(self, level: int):
        """The interpolation from ``level + 1`` to ``level``, a scipy CSR matrix."""
        from scipy.sparse import csr_matrix

        indptr, indices, weights = self.levels[level].prolongation
        shape = (len(self.levels[level].points), len(self.levels[level + 1].points))
        return csr_matrix((weights, indices, indptr), shape=shape)

    def restriction_matrix(self, level: int):
        """From ``level`` to ``level + 1``: the transpose, its rows scaled to sum to 1."""
        from scipy.sparse import diags

        transpose = self.prolongation_matrix(level).T.tocsr()
        total = np.asarray(transpose.sum(axis=1)).reshape(-1)
        scale = np.divide(1.0, total, out=np.zeros_like(total), where=total > 0.0)
        return (diags(scale) @ transpose).tocsr()


def _interpolation(edge_index, kept, n):
    """A survivor's own value, or the mean of a node's surviving neighbours."""
    renumber = np.full(n, -1, dtype=np.int64)
    renumber[kept] = np.arange(kept.size, dtype=np.int64)
    src, dst = edge_index
    take = (renumber[src] < 0) & (renumber[dst] >= 0)
    rows = np.concatenate((kept, src[take]))
    cols = np.concatenate((renumber[kept], renumber[dst[take]]))
    order = np.lexsort((cols, rows))
    counts = np.bincount(rows, minlength=n)
    indptr = np.concatenate(([0], np.cumsum(counts))).astype(np.int64)
    return indptr, cols[order], 1.0 / np.repeat(counts, counts)


def _bistride_twin(mesh, num_levels, kind, edge_features, world_radius):
    """The core's ``"bistride"`` in numpy."""
    from ._ml import edge_index as mesh_edges
    from ._proximity import _bistride_twin as hierarchy
    from ._proximity import _graph_positions, edge_vectors, proximity_graph

    points = _graph_positions(mesh, kind)
    finest = mesh_edges(mesh, kind)
    edges, kept = hierarchy(finest, points, num_levels, _PREFIX)
    levels = []
    for i, graph in enumerate(edges):
        features = edge_vectors(points, graph) if edge_features else None
        if i == len(kept):
            levels.append(MultiscaleLevel(points, graph, features))
            break
        weights = _interpolation(graph, kept[i], len(points))
        levels.append(MultiscaleLevel(points, graph, features, kept[i], weights))
        points = points[kept[i]]
    world = world_features = None
    if world_radius > 0.0:
        near = proximity_graph(levels[0].points, radius=world_radius)
        n = len(levels[0].points)
        world = np.ascontiguousarray(
            near[:, ~np.isin(near[0] * n + near[1], finest[0] * n + finest[1])]
        )
        if edge_features:
            world_features = edge_vectors(levels[0].points, world)
    return levels, world, world_features


def multiscale_graph(
    mesh,
    *,
    num_levels: int = 3,
    coarsening: str = "bistride",
    kind: Optional[str] = None,
    ratio: float = 0.25,
    edge_features: bool = True,
    world_radius: float = 0.0,
):
    """The graph of ``mesh`` and ``num_levels`` coarsenings of it.

    Parameters
    ----------
    coarsening :
        ``"bistride"`` keeps every other breadth-first level of each connected
        component (:func:`~meshioplusplus.bistride_hierarchy`), so no node moves
        and any mesh will do. ``"decimate"`` makes each level the finer surface
        after :func:`~meshioplusplus.decimate`, for triangle meshes.
        ``"agglomerate"`` groups the cells of a volume mesh
        (:func:`~meshioplusplus.agglomerate`).
    kind :
        ``"node"`` or ``"cell"``, as for :func:`~meshioplusplus.edge_index`. By
        default ``"cell"`` for ``"agglomerate"``, which needs it, and ``"node"``
        otherwise.
    ratio :
        the size of a level as a share of the finer one: of its triangles for
        ``"decimate"``, of its cells for ``"agglomerate"``. ``"bistride"`` does
        not read it.
    edge_features :
        compute each level's ``(E, d + 1)`` displacements and lengths.
    world_radius :
        also join the finest level's nodes closer than this that share no edge.

    Returns
    -------
    MultiscaleGraph
    """
    if coarsening not in _COARSENINGS:
        raise ValueError(
            f"{_PREFIX}unknown coarsening {coarsening!r} (expected one of "
            f"{', '.join(_COARSENINGS)})"
        )
    if kind is None:
        kind = "cell" if coarsening == "agglomerate" else "node"
    if kind not in ("node", "cell"):
        raise ValueError(f"{_PREFIX}kind must be 'node' or 'cell', not {kind!r}")
    num_levels = int(num_levels)
    if num_levels < 1:
        raise ValueError(f"{_PREFIX}num_levels must be at least 1, got {num_levels}")
    world_radius = float(world_radius)
    if not (np.isfinite(world_radius) and world_radius >= 0.0):
        raise ValueError(f"{_PREFIX}world_radius must not be negative")
    try:
        from . import _core

        levels, world, world_features = _core.multiscale_graph(
            mesh,
            num_levels,
            coarsening,
            kind,
            float(ratio),
            bool(edge_features),
            world_radius,
        )
        levels = [
            MultiscaleLevel(
                points,
                edges,
                features,
                ids,
                None if indptr is None else (indptr, indices, weights),
            )
            for points, edges, features, ids, indptr, indices, weights in levels
        ]
    except Exception as exc:
        if not core_op_declined(exc, "multiscale_graph"):
            raise
        if coarsening != "bistride":
            raise NotImplementedError(
                f"{_PREFIX}coarsening {coarsening!r} needs the compiled core"
            ) from exc
        levels, world, world_features = _bistride_twin(
            mesh, num_levels, kind, edge_features, world_radius
        )
    schema = {
        "version": MULTISCALE_GRAPH_VERSION,
        "coarsening": coarsening,
        "kind": kind,
        "num_levels": num_levels,
        "num_nodes": [len(level.points) for level in levels],
        "num_edges": [int(level.edge_index.shape[1]) for level in levels],
        "world_radius": world_radius,
    }
    if coarsening != "bistride":
        schema["ratio"] = float(ratio)
    return MultiscaleGraph(tuple(levels), world, world_features, schema)


def _multiscale_data_type():
    """The ``Data`` subclass that batches; made on first use, as PyTorch is optional."""
    global MultiscaleData
    if "MultiscaleData" in globals():
        return MultiscaleData
    from torch_geometric.data import Data

    class MultiscaleData(Data):
        """A ``Data`` whose level ``i`` arrays count the nodes of level ``i``."""

        def __inc__(self, key, value, *args, **kwargs):
            # A batch joins the samples' nodes per level, so an edge of level i moves
            # by the nodes of level i, not by those of the finest one.
            name, _, level = key.rpartition("_")
            if name == "edge_index" and level.isdigit():
                return self[f"pos_{level}"].size(0)
            if name == "up_index" and level.isdigit():
                finer = "pos" if level == "1" else f"pos_{int(level) - 1}"
                return value.new_tensor(
                    [[self[f"pos_{level}"].size(0)], [self[finer].size(0)]]
                )
            return super().__inc__(key, value, *args, **kwargs)

    # A DataLoader's workers pickle the samples by this name.
    MultiscaleData.__qualname__ = "MultiscaleData"
    globals()["MultiscaleData"] = MultiscaleData
    return MultiscaleData


def __getattr__(name):
    if name == "MultiscaleData":
        return _multiscale_data_type()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def to_multiscale_pyg(mesh, *, device=None, **options):
    """:func:`multiscale_graph` as a PyTorch Geometric ``Data``.

    ``pos``, ``edge_index`` and ``edge_attr`` are the finest level's. Level ``i``
    adds ``pos_i``, ``edge_index_i`` and ``edge_attr_i``, and the interpolation from
    it to the finer level as the bipartite edges ``up_index_i`` (its node, then the
    finer node) with ``up_weight_i``. ``world_edge_index`` and ``world_edge_attr``
    are there with a ``world_radius``. A ``torch_geometric`` loader batches the
    samples level by level. On the CPU every tensor shares the memory of the array it
    comes from, so nothing is copied; ``device`` moves them.
    """
    try:
        import torch

        data_type = _multiscale_data_type()
    except ImportError as exc:
        raise ImportError(
            "meshio++: to_multiscale_pyg needs PyTorch Geometric; "
            "install it with: pip install torch_geometric"
        ) from exc

    graph = multiscale_graph(mesh, **options)
    arrays = {}
    for i, level in enumerate(graph.levels):
        tail = f"_{i}" if i else ""
        arrays["pos" + tail] = level.points
        arrays["edge_index" + tail] = level.edge_index
        if level.edge_features is not None:
            arrays["edge_attr" + tail] = level.edge_features
        if level.prolongation is not None:
            indptr, indices, weights = level.prolongation
            fine = np.repeat(np.arange(indptr.size - 1), np.diff(indptr))
            arrays[f"up_index_{i + 1}"] = np.vstack((indices, fine))
            arrays[f"up_weight_{i + 1}"] = weights
    if graph.world_edge_index is not None:
        arrays["world_edge_index"] = graph.world_edge_index
        if graph.world_edge_features is not None:
            arrays["world_edge_attr"] = graph.world_edge_features
    tensors = {name: torch.from_dlpack(array) for name, array in arrays.items()}
    if device is not None:
        tensors = {name: tensor.to(device) for name, tensor in tensors.items()}
    return data_type(num_nodes=len(graph.levels[0].points), **tensors)
