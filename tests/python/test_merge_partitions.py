"""``merge_partitions``: a decomposition put back together (roadmap 10.4)."""

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core
from meshioplusplus._merge_partitions import _merge_partitions_py

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "partition"), reason="ghost layers need the C++ core"
)


def _grid(n=6):
    xs, ys = np.meshgrid(np.arange(n + 1.0), np.arange(n + 1.0))
    points = np.c_[xs.ravel(), ys.ravel(), np.zeros((n + 1) ** 2)]
    tris = []
    for j in range(n):
        for i in range(n):
            a = j * (n + 1) + i
            tris += [[a, a + 1, a + n + 2], [a, a + n + 2, a + n + 1]]
    mesh = mio.Mesh(points, [("triangle", np.array(tris, dtype=np.int64))])
    mesh.point_data["T"] = points[:, 0] * 10.0 + points[:, 1]
    mesh.cell_data["rho"] = [np.arange(len(tris), dtype=np.float64)]
    return mesh


@pytest.fixture(params=["core", "python"])
def merge(request):
    if request.param == "core":
        return lambda pieces, **kw: mio.merge_partitions(
            pieces, return_report=True, **kw
        )
    return lambda pieces, **kw: _merge_partitions_py(
        pieces, kw.get("drop_ghosts", True)
    )


@pytest.mark.parametrize("layers", [0, 1, 2])
def test_a_partition_comes_back_as_the_serial_mesh(merge, layers):
    serial = _grid()
    pieces = mio.partition(serial, 4, ghost_layers=layers, record_ids=True)
    mesh, report = merge(pieces)
    assert report["num_pieces"] == 4
    assert (report["num_ghost_cells"] > 0) == (layers > 0)
    np.testing.assert_array_equal(mesh.points, serial.points)
    np.testing.assert_array_equal(mesh.cells[0].data, serial.cells[0].data)
    np.testing.assert_array_equal(mesh.point_data["T"], serial.point_data["T"])
    np.testing.assert_array_equal(mesh.cell_data["rho"][0], serial.cell_data["rho"][0])
    for name in ("partition:ghost", "partition:owner", "partition:original_cell_id"):
        assert name not in mesh.cell_data
    assert "partition:original_point_id" not in mesh.point_data
    labels = mio.partition_labels(serial, 4)[0]
    np.testing.assert_array_equal(mesh.cell_data["partition:part"][0], labels)


def test_keeping_the_halo_keeps_each_shared_cell_once(merge):
    serial = _grid()
    pieces = mio.partition(serial, 3, ghost_layers=1, record_ids=True)
    mesh, report = merge(pieces, drop_ghosts=False)
    assert report["num_ghost_cells"] == 0
    np.testing.assert_array_equal(mesh.cells[0].data, serial.cells[0].data)


def test_a_ghosted_pvtu_read_piece_by_piece_comes_back(tmp_path):
    serial = _grid()
    pieces = mio.partition(serial, 3, ghost_layers=1, record_ids=True)
    mio.pvtu.write_pieces(str(tmp_path / "p.pvtu"), pieces)
    back = [mio.read(str(tmp_path / "p.pvtu"), piece=i) for i in range(3)]
    mesh = mio.merge_partitions(back)
    np.testing.assert_array_equal(mesh.points, serial.points)
    np.testing.assert_array_equal(mesh.cells[0].data, serial.cells[0].data)


def test_bad_input_is_refused():
    with pytest.raises(ValueError, match="at least one"):
        mio.merge_partitions([])
    with pytest.raises(TypeError, match="piece 1"):
        mio.merge_partitions([_grid(), "nope"])


def test_the_cli_verb_writes_the_merged_mesh(tmp_path, capsys):
    serial = _grid()
    paths = []
    for i, piece in enumerate(
        mio.partition(serial, 2, ghost_layers=1, record_ids=True)
    ):
        paths.append(str(tmp_path / f"p{i}.vtu"))
        mio.write(paths[-1], piece)
    out = str(tmp_path / "all.vtu")
    assert (mio._cli.main(["merge-partitions", *paths, out]) or 0) == 0
    assert "merged 2 piece(s)" in capsys.readouterr().out
    mesh = mio.read(out)
    np.testing.assert_array_equal(mesh.points, serial.points)
    with pytest.raises(SystemExit):
        mio._cli.main(["merge-partitions", out])


def test_block_local_original_ids_are_made_global(merge):
    # partition:original_cell_id counts within each block; two blocks of one
    # type must not collide on their ids.
    serial = _grid(4)
    tris = serial.cells[0].data
    serial = mio.Mesh(serial.points, [("triangle", tris[:10]), ("triangle", tris[10:])])
    pieces = mio.partition(serial, 3, ghost_layers=1, record_ids=True)
    mesh, report = merge(pieces)
    np.testing.assert_array_equal(mesh.points, serial.points)
    np.testing.assert_array_equal(mesh.cells[0].data, tris)
    labels = np.concatenate(mio.partition_labels(serial, 3))
    np.testing.assert_array_equal(mesh.cell_data["partition:part"][0], labels)


def test_original_ids_need_one_block_structure(merge):
    serial = _grid(4)
    pieces = mio.partition(serial, 2, record_ids=True)
    tris = pieces[1].cells[0].data
    odd = mio.Mesh(
        pieces[1].points,
        [("triangle", tris[:1]), ("triangle", tris[1:])],
        point_data=dict(pieces[1].point_data),
        cell_data={
            "partition:original_cell_id": [
                pieces[1].cell_data["partition:original_cell_id"][0][:1],
                pieces[1].cell_data["partition:original_cell_id"][0][1:],
            ]
        },
    )
    with pytest.raises(ValueError, match="one block structure"):
        merge([pieces[0], odd])
