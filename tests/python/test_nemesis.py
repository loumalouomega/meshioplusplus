"""Nemesis families: ``mesh.e.<N>.<p>`` pieces read whole, merged by their number
maps (roadmap 2.3.8.2), in both engines."""

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._grid import _lattice_py
from meshioplusplus._regions import Region

netCDF4 = pytest.importorskip("netCDF4")


def _engines():
    from meshioplusplus import _core
    from meshioplusplus.exodus import _exodus

    out = [pytest.param(_exodus.read, _exodus.write, id="python")]
    if getattr(_core, "__has_netcdf__", False):
        out.append(
            pytest.param(
                lambda p, **kw: _core.exodus_read(str(p), **kw),
                lambda p, m: _core.exodus_write(str(p), m),
                id="core",
            )
        )
    return out


def _family(tmp_path, write, pieces=3):
    """A 6 x 2 hexahedron slab in two element blocks with a node set, cut along x
    into ``pieces`` members carrying ``node_num_map``/``elem_num_map``."""
    points, conn = _lattice_py((6, 2, 1), (0, 0, 0), (1, 1, 1))
    serial_blocks = [conn[:6], conn[6:]]
    q = np.arange(12.0)
    cells = np.vstack(serial_blocks)
    block = np.repeat([0, 1], 6)
    inlet = np.where(points[:, 0] == 0)[0]
    piece_of = np.digitize(
        points[cells].mean(1)[:, 0], np.linspace(0, 6, pieces + 1)[1:-1]
    )
    for p in range(pieces):
        keep = np.where(piece_of == p)[0]
        used = np.unique(cells[keep])
        remap = -np.ones(len(points), dtype=np.int64)
        remap[used] = np.arange(len(used))
        blocks, cell_data, regions, off = [], {"q": [], "global:cell_id": []}, [], 0
        for b in (0, 1):
            k = keep[block[keep] == b]
            blocks.append(("hexahedron", remap[cells[k]]))
            cell_data["q"].append(q[k])
            cell_data["global:cell_id"].append(k + 1)
            regions.append(
                Region(f"block_{b + 1}", "cell", np.arange(off, off + len(k)), dim=3)
            )
            off += len(k)
        local_inlet = remap[np.intersect1d(inlet, used)]
        if len(local_inlet):
            regions.append(Region("inlet", "point", local_inlet))
        mesh = meshioplusplus.Mesh(
            points[used],
            blocks,
            point_data={"T": points[used, 0], "global:node_id": used + 1},
            cell_data=cell_data,
        )
        mesh.regions = regions
        write(tmp_path / f"mesh.e.{pieces}.{p}", mesh)
    return points, serial_blocks, q, inlet


@pytest.mark.parametrize("read, write", _engines())
def test_a_member_reads_the_family_merged_by_global_id(tmp_path, read, write):
    points, blocks, q, inlet = _family(tmp_path, write)
    for path in (tmp_path / "mesh.e.3.1", tmp_path / "mesh.e"):
        mesh = read(path)
        np.testing.assert_array_equal(mesh.points, points)
        assert [c.type for c in mesh.cells] == ["hexahedron", "hexahedron"]
        for got, want in zip(mesh.cells, blocks):
            np.testing.assert_array_equal(got.data, want)
        np.testing.assert_array_equal(np.concatenate(mesh.cell_data["q"]), q)
        assert (
            np.concatenate(mesh.cell_data["partition:part"]).tolist()
            == [0, 0, 1, 1, 2, 2] * 2
        )
        regions = {r.name: r for r in mesh.regions}
        np.testing.assert_array_equal(np.sort(regions["inlet"].entries), inlet)
        assert len(regions["block_1"].entries) == 6


@pytest.mark.parametrize("read, write", _engines())
def test_one_piece_and_a_missing_member(tmp_path, read, write):
    _family(tmp_path, write)
    one = read(tmp_path / "mesh.e.3.0", piece=-1)
    assert len(one.points) == 18
    (tmp_path / "mesh.e.3.1").unlink()
    with pytest.raises(meshioplusplus.ReadError, match="no member for piece 1"):
        read(tmp_path / "mesh.e.3.0")


def test_the_engines_agree_and_the_name_resolves(tmp_path):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("the core has no netCDF")
    _family(tmp_path, engines[0].values[1])
    a = engines[0].values[0](tmp_path / "mesh.e.3.2")
    b = engines[1].values[0](tmp_path / "mesh.e.3.2")
    np.testing.assert_array_equal(a.points, b.points)
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    assert sorted(a.cell_data) == sorted(b.cell_data)
    assert len(meshioplusplus.read(tmp_path / "mesh.e.3.2").points) == len(a.points)
