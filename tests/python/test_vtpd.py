"""VTK XML PartitionedDataSet (.vtpd) round-trip tests (roadmap 2.4.10.1)."""

import functools

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core, _fallback
from meshioplusplus.vtpd import _vtpd


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    if request.param == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        write = mio.vtpd.write
        if not _core.__has_zlib__:
            # A core without zlib refuses the default codec: write uncompressed.
            write = functools.partial(write, compression=None)
        return mio.vtpd.read, write
    return _vtpd.read, _vtpd.write


def test_vtpd_partitioned_round_trip(tmp_path, engine):
    read, write = engine
    pts = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        dtype=np.float64,
    )
    tris = np.array([[0, 1, 2], [1, 3, 2], [1, 4, 3], [4, 5, 3]], dtype=np.int64)
    mesh = mio.Mesh(
        pts,
        [("triangle", tris)],
        point_data={"u": np.arange(6, dtype=np.float64)},
        cell_data={
            "partition:part": [np.array([0, 0, 1, 1], dtype=np.int64)],
            "val": [np.array([10.0, 20.0, 30.0, 40.0])],
        },
    )
    path = tmp_path / "parts.vtpd"
    write(path, mesh)
    assert path.exists()
    assert (tmp_path / "parts" / "part_0.vtu").exists()
    assert (tmp_path / "parts" / "part_1.vtu").exists()
    text = path.read_text()
    assert 'type="vtkPartitionedDataSet"' in text

    out = read(path)
    assert all(cb.type == "triangle" for cb in out.cells)
    assert sum(len(cb.data) for cb in out.cells) == 4
    parts = np.concatenate([np.asarray(a) for a in out.cell_data["partition:part"]])
    assert sorted(parts.tolist()) == [0, 0, 1, 1]
    vals = np.concatenate([np.asarray(a) for a in out.cell_data["val"]])
    assert sorted(vals.tolist()) == [10.0, 20.0, 30.0, 40.0]


def test_vtpd_single_piece_round_trip(tmp_path, engine):
    read, write = engine
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    tris = np.array([[0, 1, 2]], dtype=np.int64)
    mesh = mio.Mesh(
        pts, [("triangle", tris)], point_data={"p": np.array([1.0, 2.0, 3.0])}
    )
    path = tmp_path / "one.vtpd"
    write(path, mesh)
    out = read(path)
    assert len(out.cells[0].data) == 1
    assert np.allclose(out.points, pts)
    assert np.allclose(out.point_data["p"], [1.0, 2.0, 3.0])
