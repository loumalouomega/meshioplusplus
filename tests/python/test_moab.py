import numpy as np
import pytest

import meshioplusplus

from . import helpers

h5py = pytest.importorskip("h5py")

# One block per type: an H5M file has one element group per type.
_TRI_QUAD = meshioplusplus.Mesh(
    helpers.tri_quad_mesh.points,
    [("triangle", [[0, 1, 5], [0, 5, 6]]), ("quad", [[1, 2, 4, 5]])],
)


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh,
        helpers.tri_mesh_2d,
        helpers.tet_mesh,
        helpers.quad_mesh,
        _TRI_QUAD,
        helpers.hex_mesh,
        helpers.wedge_mesh,
        helpers.pyramid_mesh,
        helpers.triangle6_mesh,
        helpers.quad8_mesh,
        helpers.tet10_mesh,
        helpers.hex20_mesh,
        helpers.wedge15_mesh,
        helpers.pyramid13_mesh,
        helpers.add_cell_data(_TRI_QUAD, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tet_mesh, [("b", (3,), np.int32)]),
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.h5m.write, meshioplusplus.h5m.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.h5m")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.h5m")


def _engines():
    from meshioplusplus import _core
    from meshioplusplus.h5m import _h5m

    out = [("python", _h5m.read, _h5m.write)]
    if getattr(_core, "__has_hdf5__", False):
        out.append(
            (
                "core",
                lambda p: _core.h5m_read(str(p)),
                lambda p, m: _core.h5m_write(str(p), m, True, 4),
            )
        )
    return out


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_cell_data_is_written_per_block(tmp_path, capfd, name, read, write):
    mesh = meshioplusplus.Mesh(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [
            ("triangle", [[0, 1, 2]]),
            ("vertex", [[0]]),
            ("tetra", [[0, 1, 2, 3]]),
        ],
        cell_data={"c": [np.array([1.0]), np.array([2.0]), np.array([3.0])]},
    )
    path = tmp_path / "m.h5m"
    write(path, mesh)
    assert "'vertex'" in capfd.readouterr().err  # named, not a literal '%s'
    with h5py.File(path) as f:
        elements = f["tstt"]["elements"]
        assert elements["Tri3"]["tags"]["c"][()].tolist() == [1.0]
        assert elements["Tet4"]["tags"]["c"][()].tolist() == [3.0]
        assert f["tstt"]["tags"]["c"].attrs["class"] == 2
    back = read(path)
    assert [c.type for c in back.cells] == ["triangle", "tetra"]
    assert [a.tolist() for a in back.cell_data["c"]] == [[1.0], [3.0]]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_a_tag_one_group_lacks_reads_as_zero(tmp_path, name, read, write):
    path = tmp_path / "m.h5m"
    meshioplusplus.h5m.write(path, _TRI_QUAD)
    with h5py.File(path, "a") as f:
        f["tstt/elements/Quad4"].create_group("tags")["mat"] = np.array([7], np.int32)
    mesh = read(path)
    types = [c.type for c in _TRI_QUAD.cells]
    assert [c.type for c in mesh.cells] == types
    assert [a.tolist() for a in mesh.cell_data["mat"]] == [
        [7] if t == "quad" else [0] * len(c) for t, c in zip(types, mesh.cells)
    ]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_hex20_is_written_in_moab_order(tmp_path, name, read, write):
    # MOAB's canonical numbering puts the vertical mid-edges (corners 0-4, 1-5,
    # 2-6, 3-7) before the top ring; VTK has them last.
    path = tmp_path / "h.h5m"
    write(path, helpers.hex20_mesh)
    with h5py.File(path) as f:
        row = f["tstt/elements/Hex20/connectivity"][0] - 1
    assert row.tolist() == list(range(12)) + [16, 17, 18, 19, 12, 13, 14, 15]
    back = read(path)
    assert back.cells[0].data.tolist() == helpers.hex20_mesh.cells[0].data.tolist()


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_two_blocks_of_one_type_are_refused(tmp_path, name, read, write):
    mesh = meshioplusplus.Mesh(
        helpers.tri_mesh.points, helpers.tri_mesh.cells + helpers.tri_mesh.cells
    )
    with pytest.raises(meshioplusplus.WriteError, match="merge them"):
        write(tmp_path / "t.h5m", mesh)


def test_engines_agree(tmp_path):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("the core has no HDF5")
    mesh = helpers.add_cell_data(_TRI_QUAD, [("a", (2,), np.float64)])
    for name, _, write in engines:
        write(tmp_path / f"{name}.h5m", mesh)
    reads = [
        [read(tmp_path / f"{n}.h5m") for n, _, _ in engines] for _, read, _ in engines
    ]
    for a in [m for row in reads for m in row]:
        b = reads[0][0]
        assert [c.type for c in a.cells] == [c.type for c in b.cells]
        for ca, cb in zip(a.cells, b.cells):
            assert ca.data.tolist() == cb.data.tolist()
        assert sorted(a.cell_data) == sorted(b.cell_data)
        for k in a.cell_data:
            for x, y in zip(a.cell_data[k], b.cell_data[k]):
                np.testing.assert_array_equal(x, y)
