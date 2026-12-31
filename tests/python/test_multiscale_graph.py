"""Tests for ``multiscale_graph`` (doc/proximity_graphs.md).

The core is checked against the numpy twin, which states the rules in other terms,
and both against counts worked out by hand on a cube.
"""

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _multiscale as ms
from meshioplusplus import _proximity as px


def _meshes():
    rng = np.random.default_rng(5)
    box = mio.grid((7, 6, 5))
    box.points = box.points + rng.uniform(-0.2, 0.2, box.points.shape)
    apart = mio.box()
    apart.points = apart.points + np.array([40.0, 0.0, 0.0])
    two = mio.merge([box, apart])
    flat = mio.Mesh(
        rng.uniform(0.0, 1.0, (60, 2)),
        [("triangle", rng.integers(0, 60, (50, 3)))],
    )
    line = mio.Mesh(
        np.arange(40.0).reshape(-1, 1),
        [("line", np.c_[np.arange(39), np.arange(1, 40)])],
    )
    return {"volume": box, "two parts": two, "loose 2-D": flat, "1-D": line}


def _assert_equal(a, b):
    if a is None or b is None:
        assert a is None and b is None
        return
    assert a.shape == b.shape and a.dtype == b.dtype
    assert np.array_equal(a, b)


@pytest.mark.parametrize("name", ["volume", "two parts", "loose 2-D", "1-D"])
@pytest.mark.parametrize("kind", ["node", "cell"])
def test_the_core_is_the_twin(name, kind):
    pytest.importorskip("meshioplusplus._core")
    mesh = _meshes()[name]
    got = mio.multiscale_graph(mesh, num_levels=2, kind=kind, world_radius=0.8)
    levels, world, features = ms._bistride_twin(mesh, 2, kind, True, 0.8)
    assert len(got) == len(levels) == 3 and got.num_levels == 2
    for level, expected in zip(got.levels, levels):
        for field in ("points", "edge_index", "edge_features", "ids"):
            _assert_equal(getattr(level, field), getattr(expected, field))
        assert (level.prolongation is None) == (expected.prolongation is None)
        for a, b in zip(level.prolongation or (), expected.prolongation or ()):
            _assert_equal(a, b)
    _assert_equal(got.world_edge_index, world)
    _assert_equal(got.world_edge_features, features)


@pytest.mark.parametrize("name", ["volume", "two parts", "loose 2-D", "1-D"])
def test_bistride_hierarchy_in_the_core_is_the_twin(name):
    mesh = _meshes()[name]
    edges = mio.edge_index(mesh)
    got = mio.bistride_hierarchy(edges, mesh.points, num_levels=3)
    expected, ids = px._bistride_twin(edges, np.asarray(mesh.points), 3, "")
    for a, b in zip(got.edges, expected):
        assert np.array_equal(a, b)
    for a, b in zip(got.ids, ids):
        assert np.array_equal(a, b)


def test_a_one_way_graph_still_works():
    # The core wants both directions of every edge, and says so.
    edges = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    points = np.arange(5.0).reshape(-1, 1)
    hierarchy = mio.bistride_hierarchy(edges, points, num_levels=1)
    assert np.array_equal(hierarchy.edges[0], edges)
    core = pytest.importorskip("meshioplusplus._core")
    with pytest.raises(RuntimeError, match="other direction"):
        core.bistride_hierarchy(edges, points, 1)


def test_a_cube_by_hand():
    # Every corner is as near the centroid, so the first is node 0. One, three, three
    # and one nodes lie at depths 0 to 3: a tie, which the even class wins.
    cube = mio.grid((1, 1, 1))
    graph = mio.multiscale_graph(cube, num_levels=1)
    fine, coarse = graph.levels
    assert fine.edge_index.shape == (2, 24)
    kept = fine.ids
    assert len(kept) == 4 and 0 in kept
    assert np.all((cube.points[kept].sum(axis=1) % 2) == 0)
    # Each two of them are two edges apart.
    assert coarse.edge_index.shape == (2, 12)
    assert np.allclose(coarse.edge_features[:, 3], np.sqrt(2.0))
    assert np.array_equal(coarse.points, cube.points[kept])
    indptr, indices, weights = fine.prolongation
    assert np.array_equal(np.diff(indptr), np.where(np.isin(np.arange(8), kept), 1, 3))
    assert np.array_equal(kept[indices[indptr[kept]]], kept)
    assert coarse.ids is None and coarse.prolongation is None
    assert graph.schema["num_nodes"] == [8, 4]
    with pytest.raises(ValueError, match="multiscale_graph: .*ask for fewer levels"):
        mio.multiscale_graph(cube, num_levels=2)


def test_edge_features_are_source_minus_target():
    mesh = _meshes()["volume"]
    for level in mio.multiscale_graph(mesh, num_levels=2).levels:
        assert np.array_equal(
            level.edge_features, mio.edge_vectors(level.points, level.edge_index)
        )
    bare = mio.multiscale_graph(mesh, num_levels=2, edge_features=False)
    assert all(level.edge_features is None for level in bare.levels)


def test_world_edges_are_the_near_pairs_without_an_edge():
    mesh = _meshes()["volume"]
    graph = mio.multiscale_graph(mesh, num_levels=1, world_radius=1.2)
    near = {tuple(e) for e in mio.proximity_graph(mesh, radius=1.2).T.tolist()}
    linked = {tuple(e) for e in graph.levels[0].edge_index.T.tolist()}
    world = [tuple(e) for e in graph.world_edge_index.T.tolist()]
    assert world == sorted(near - linked) and world
    assert mio.multiscale_graph(mesh, num_levels=1).world_edge_index is None


def _check_matrices(graph):
    pytest.importorskip("scipy")
    for i in range(graph.num_levels):
        up, down = graph.prolongation_matrix(i), graph.restriction_matrix(i)
        shape = (graph.schema["num_nodes"][i], graph.schema["num_nodes"][i + 1])
        assert up.shape == shape and down.shape == shape[::-1]
        assert np.allclose(up.sum(axis=1), 1.0)
        reached = np.asarray(up.sum(axis=0)).reshape(-1) > 0.0
        assert np.allclose(np.asarray(down.sum(axis=1)).reshape(-1)[reached], 1.0)


def test_bistride_matrices():
    graph = mio.multiscale_graph(_meshes()["two parts"], num_levels=2)
    _check_matrices(graph)
    # A survivor's value comes back unchanged.
    values = np.arange(float(len(graph.levels[1].points)))
    assert np.array_equal(
        (graph.prolongation_matrix(0) @ values)[graph.levels[0].ids], values
    )


def test_decimated_surfaces():
    pytest.importorskip("meshioplusplus._core")
    sphere = mio.icosa_sphere(subdivisions=4)
    graph = mio.multiscale_graph(sphere, num_levels=2, coarsening="decimate", ratio=0.3)
    sizes = graph.schema["num_nodes"]
    assert sizes[0] == len(sphere.points) > 2 * sizes[1] > 4 * sizes[2]
    assert all(level.ids is None for level in graph.levels)
    _check_matrices(graph)
    # A linear field is reproduced as well as the coarse surface follows the sphere.
    back = graph.prolongation_matrix(0) @ graph.levels[1].points
    assert np.abs(back - sphere.points).max() < 0.2
    with pytest.raises(ValueError, match="triangles only"):
        mio.multiscale_graph(mio.box(), coarsening="decimate")
    with pytest.raises(ValueError, match="node graph"):
        mio.multiscale_graph(sphere, coarsening="decimate", kind="cell")
    with pytest.raises(ValueError, match="ratio"):
        mio.multiscale_graph(sphere, coarsening="decimate", ratio=1.0)


def test_agglomerated_volumes():
    pytest.importorskip("meshioplusplus._core")
    box = mio.grid((8, 8, 8))
    graph = mio.multiscale_graph(
        box, num_levels=2, coarsening="agglomerate", ratio=0.125
    )
    assert graph.schema["kind"] == "cell"
    assert graph.schema["num_nodes"][0] == 512
    assert graph.schema["num_nodes"][1] < 200
    assert np.array_equal(graph.levels[0].edge_index, mio.edge_index(box, "cell"))
    _check_matrices(graph)
    with pytest.raises(ValueError, match="cell graph"):
        mio.multiscale_graph(box, coarsening="agglomerate", kind="node")


@pytest.mark.parametrize(
    "options, match",
    [
        ({"coarsening": "random"}, "unknown coarsening"),
        ({"kind": "clique"}, "kind must be"),
        ({"num_levels": 0}, "at least 1"),
        ({"world_radius": -1.0}, "world_radius"),
        ({"world_radius": np.nan}, "world_radius"),
    ],
)
def test_refusals(options, match):
    with pytest.raises(ValueError, match=match):
        mio.multiscale_graph(mio.grid((2, 2, 2)), **options)


def test_without_the_core(monkeypatch):
    monkeypatch.setattr(ms, "core_op_declined", lambda exc, op: True)
    core = pytest.importorskip("meshioplusplus._core")

    def missing(*args):
        raise AttributeError("no such operation")

    monkeypatch.setattr(core, "multiscale_graph", missing)
    graph = mio.multiscale_graph(mio.grid((3, 3, 3)), num_levels=1)
    assert graph.schema["num_nodes"][0] == 64
    with pytest.raises(NotImplementedError, match="compiled core"):
        mio.multiscale_graph(mio.icosa_sphere(), coarsening="decimate")


def _torch_dtypes():
    return pytest.importorskip("torch"), pytest.importorskip("torch_geometric")


def test_to_multiscale_pyg_shares_the_arrays():
    torch, _ = _torch_dtypes()
    mesh = _meshes()["volume"]
    data = mio.to_multiscale_pyg(mesh, num_levels=2, world_radius=1.2)
    graph = mio.multiscale_graph(mesh, num_levels=2, world_radius=1.2)
    assert data.num_nodes == len(mesh.points)
    assert np.array_equal(data.edge_index_2.numpy(), graph.levels[2].edge_index)
    assert np.array_equal(data.world_edge_index.numpy(), graph.world_edge_index)

    # One message-passing step down the levels and up again, with its gradient.
    def pool(values, i):
        source, target = data[f"up_index_{i}"]
        out = torch.zeros(len(data[f"pos_{i}"]), values.shape[1], dtype=values.dtype)
        return out.index_add(0, source, values[target])

    def spread(values, i):
        source, target = data[f"up_index_{i}"]
        fine = data["pos" if i == 1 else f"pos_{i - 1}"]
        weighted = values[source] * data[f"up_weight_{i}"][:, None]
        return torch.zeros(len(fine), values.shape[1], dtype=values.dtype).index_add(
            0, target, weighted
        )

    layer = torch.nn.Linear(4, 3, dtype=torch.float64)
    messages = torch.zeros(len(data.pos), 3, dtype=torch.float64).index_add(
        0, data.edge_index[1], layer(data.edge_attr)
    )
    out = spread(spread(pool(pool(messages, 1), 2), 2), 1)
    out.square().mean().backward()
    assert layer.weight.grad is not None and layer.weight.grad.abs().sum() > 0


def test_batches_join_level_by_level():
    torch, _ = _torch_dtypes()
    import pickle

    from torch_geometric.data import Batch

    parts = [
        pickle.loads(pickle.dumps(mio.to_multiscale_pyg(mio.grid(shape), num_levels=2)))
        for shape in ((3, 3, 3), (4, 3, 2))
    ]
    batch = Batch.from_data_list(parts)
    for i in (1, 2):
        pos, edges = batch[f"pos_{i}"], batch[f"edge_index_{i}"]
        assert torch.equal(
            pos[edges[0]] - pos[edges[1]], batch[f"edge_attr_{i}"][:, :3]
        )
        up = batch[f"up_index_{i}"]
        finer = batch["pos" if i == 1 else f"pos_{i - 1}"]
        assert int(up[0].max()) == len(pos) - 1
        assert torch.equal(up[1].unique(), torch.arange(len(finer)))


def test_to_multiscale_pyg_names_what_is_missing(monkeypatch):
    import sys

    monkeypatch.setitem(sys.modules, "torch", None)
    monkeypatch.setitem(sys.modules, "torch_geometric", None)
    with pytest.raises(ImportError, match="pip install torch_geometric"):
        mio.to_multiscale_pyg(mio.grid((2, 2, 2)))
