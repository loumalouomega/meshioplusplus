"""Nemesis families: ``mesh.e.<N>.<p>`` pieces read whole, merged by their number
maps (roadmap 2.3.8.2), in both engines."""

import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._grid import _lattice_py
from meshioplusplus._regions import Region

netCDF4 = pytest.importorskip("netCDF4")


DECOMP = pathlib.Path(__file__).parent / "meshes" / "nemesis"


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


@pytest.mark.parametrize("read, write", _engines())
def test_a_family_seacas_decomposed_is_the_serial_mesh(read, write):
    """Written by ``decomp``: a part holds cells of one element block only, and the
    first part's is the second block."""
    serial = read(DECOMP / "box.e")
    merged = read(DECOMP / "box.e.4.0")
    np.testing.assert_array_equal(merged.points, serial.points)
    assert [(c.type, len(c.data)) for c in merged.cells] == [("hexahedron", 8)] * 2
    for got, want in zip(merged.cells, serial.cells):
        np.testing.assert_array_equal(got.data, want.data)
    assert sorted(merged.point_data) == ["T", "U"]
    for name, values in serial.point_data.items():
        np.testing.assert_array_equal(merged.point_data[name], values)
    np.testing.assert_array_equal(
        np.concatenate(merged.cell_data["q"]), np.concatenate(serial.cell_data["q"])
    )
    parts = np.concatenate(merged.cell_data["partition:part"])
    assert np.bincount(parts).tolist() == [4, 4, 4, 4]

    def regions(mesh):
        return sorted((r.name, r.kind, r.entries.tolist()) for r in mesh.regions)

    assert regions(merged) == regions(serial)


def _box(parts=None):
    from meshioplusplus.exodus import _exodus

    mesh = _exodus.read(DECOMP / "box.e")
    centres = np.concatenate([mesh.points[c.data].mean(axis=1) for c in mesh.cells])
    if parts is None:
        middle = centres.mean(axis=0)
        parts = 2 * (centres[:, 0] > middle[0]) + (centres[:, 1] > middle[1])
    n = len(mesh.cells[0].data)
    mesh.cell_data["partition:part"] = [parts[:n], parts[n:]]
    mesh.info = ["made by a test"]
    mesh.qa_records = [["meshio++", "24", "2026-12-31", "12:00:00"]]
    return mesh


def _ints(nc, name):
    return np.asarray(nc[name][:]).tolist() if name in nc.variables else []


@pytest.mark.parametrize("read, write", _engines())
def test_a_family_is_written_from_the_parts(tmp_path, read, write):
    mesh = _box()
    write(tmp_path / "box.e.4.2", mesh)
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        f"box.e.4.{p}" for p in range(4)
    ]
    back = read(tmp_path / "box.e.4.0")
    np.testing.assert_array_equal(back.points, mesh.points)
    for name in ("T", "U"):
        np.testing.assert_array_equal(back.point_data[name], mesh.point_data[name])
    for k in range(2):
        np.testing.assert_array_equal(back.cells[k].data, mesh.cells[k].data)
        for name in ("q", "partition:part"):
            np.testing.assert_array_equal(
                back.cell_data[name][k], mesh.cell_data[name][k]
            )
    assert sorted((r.name, r.kind, r.entries.tolist()) for r in back.regions) == sorted(
        (r.name, r.kind, r.entries.tolist()) for r in mesh.regions
    )

    members = [netCDF4.Dataset(tmp_path / f"box.e.4.{p}") for p in range(4)]
    for nc in members:
        nc.set_auto_mask(False)
    nodes = [_ints(nc, "node_num_map") for nc in members]
    cells = [_ints(nc, "elem_num_map") for nc in members]
    assert sorted(c for part in cells for c in part) == list(range(1, 17))
    shared = [n for n in range(1, 46) if sum(n in part for part in nodes) > 1]
    flat = np.concatenate([c.data for c in mesh.cells])
    for p, nc in enumerate(members):
        assert len(nc.dimensions["num_processors"]) == 4
        assert len(nc.dimensions["num_nodes_global"]) == 45
        assert _ints(nc, "el_blk_cnt_global") == [8, 8]
        assert _ints(nc, "ns_node_cnt_global") == [15]
        assert _ints(nc, "ss_side_cnt_global") == [4]
        # Internal and border nodes are the piece's, split by whether another has them.
        inside, border = _ints(nc, "node_mapi"), _ints(nc, "node_mapb")
        assert sorted(inside + border) == list(range(1, len(nodes[p]) + 1))
        assert [nodes[p][i - 1] for i in border] == [n for n in nodes[p] if n in shared]
        assert sorted(_ints(nc, "elem_mapi") + _ints(nc, "elem_mapb")) == [1, 2, 3, 4]
        # Entry by entry, the two pieces mean the same node and the same side.
        starts = [0] + _ints(nc, "n_comm_data_idx")
        for k, q in enumerate(_ints(nc, "n_comm_ids")):
            mine = [
                nodes[p][i - 1]
                for i in _ints(nc, "n_comm_nids")[starts[k] : starts[k + 1]]
            ]
            other = members[q]
            j = _ints(other, "n_comm_ids").index(p)
            theirs = [0] + _ints(other, "n_comm_data_idx")
            assert mine == [
                nodes[q][i - 1]
                for i in _ints(other, "n_comm_nids")[theirs[j] : theirs[j + 1]]
            ]
            assert mine == sorted(set(nodes[p]) & set(nodes[q]))
            assert set(_ints(nc, "n_comm_proc")[starts[k] : starts[k + 1]]) == {q}
        neighbours = _ints(nc, "e_comm_ids")
        assert len(neighbours) == 2  # not the piece across the edge
        starts = [0] + _ints(nc, "e_comm_data_idx")
        for k, q in enumerate(neighbours):
            other = members[q]
            j = _ints(other, "e_comm_ids").index(p)
            theirs = [0] + _ints(other, "e_comm_data_idx")
            sides = []
            for nc_, cells_, lo, hi in (
                (nc, cells[p], starts[k], starts[k + 1]),
                (other, cells[q], theirs[j], theirs[j + 1]),
            ):
                sides.append(
                    [
                        sorted(flat[cells_[e - 1] - 1][list(_HEX_SIDES[s])].tolist())
                        for e, s in zip(
                            _ints(nc_, "e_comm_eids")[lo:hi],
                            _ints(nc_, "e_comm_sids")[lo:hi],
                        )
                    ]
                )
            # 4 cells wide across the blocks, 2 the other way.
            assert sides[0] == sides[1] and len(sides[0]) == (
                2 if abs(p - q) == 2 else 4
            )
    for nc in members:
        nc.close()


# The sides of a HEX8 in the Exodus manual, 0-based.
_HEX_SIDES = {
    1: (0, 1, 5, 4),
    2: (1, 2, 6, 5),
    3: (2, 3, 7, 6),
    4: (3, 0, 4, 7),
    5: (0, 3, 2, 1),
    6: (4, 5, 6, 7),
}


def test_the_engines_write_the_same_family(tmp_path):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("the core has no netCDF")
    mesh = _box()
    for directory, engine in zip(("a", "b"), engines):
        (tmp_path / directory).mkdir()
        engine.values[1](tmp_path / directory / "box.e.4.0", mesh)
    for p in range(4):
        with (
            netCDF4.Dataset(tmp_path / "a" / f"box.e.4.{p}") as a,
            netCDF4.Dataset(tmp_path / "b" / f"box.e.4.{p}") as b,
        ):
            assert set(a.variables) == set(b.variables)
            assert {k: len(d) for k, d in a.dimensions.items()} == {
                k: len(d) for k, d in b.dimensions.items()
            }
            for nc in (a, b):
                nc.set_auto_mask(False)
            for name in a.variables:
                assert a[name].dtype == b[name].dtype, name
                np.testing.assert_array_equal(a[name][...], b[name][...], name)


@pytest.mark.parametrize("read, write", _engines())
def test_the_name_says_how_many_pieces(tmp_path, read, write):
    mesh = _box()
    with pytest.raises(meshioplusplus.WriteError, match="holds 2, and .* 2 pieces"):
        write(tmp_path / "box.e.2.0", mesh)
    with pytest.raises(meshioplusplus.WriteError, match="piece 4 of the 5"):
        write(tmp_path / "box.e.5.0", mesh)
    with pytest.raises(meshioplusplus.WriteError, match="family of 1 to"):
        write(tmp_path / "box.e.0.0", mesh)
    assert not list(tmp_path.iterdir())
    # SEACAS pads the piece to the count's width.
    write(tmp_path / "box.e.16.0", _box(np.arange(16)))
    assert (tmp_path / "box.e.16.07").exists()
    np.testing.assert_array_equal(read(tmp_path / "box.e.16.0").points, mesh.points)
    # A plain name keeps the parts as an element variable, and a member's name
    # without parts is that one file.
    write(tmp_path / "plain.e", mesh)
    assert "partition:part" in read(tmp_path / "plain.e").cell_data
    del mesh.cell_data["partition:part"]
    write(tmp_path / "one.e.4.1", mesh)
    assert len(list(tmp_path.glob("one*"))) == 1


@pytest.mark.parametrize("read, write", _engines())
def test_a_family_keeps_the_meshs_own_ids_and_assemblies(tmp_path, read, write):
    mesh = _box()
    ids = 100 + 3 * np.arange(len(mesh.points))
    mesh.point_data["global:node_id"] = ids
    mesh.regions = mesh.regions + [
        Region("body/left", "cell", np.arange(8)),
        Region("body", "cell", np.arange(16)),
    ]
    write(tmp_path / "box.e.4.0", mesh)
    back = read(tmp_path / "box.e.4.3")
    np.testing.assert_array_equal(back.point_data["global:node_id"], ids)
    cells = {r.name: len(r.entries) for r in back.regions if r.kind == "cell"}
    assert cells["LEFT"] == cells["RIGHT"] == 8
    assert cells["body"] == 16
