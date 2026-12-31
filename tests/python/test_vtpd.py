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


def _of_two_kinds(tmp_path):
    """A partitioned dataset as VTK writes one: any serial file is a partition."""
    grid = mio.grid((1, 1, 1))
    grid.cell_data["c"] = [np.array([1.0])]
    mio.write(tmp_path / "a.vti", grid)
    ball = mio.icosa_sphere(1.0, 0)
    ball.cell_data["c"] = [np.full(20, 2.0)]
    ball.regions = [mio.Region("cap", "cell", [0, 1])]
    mio.write(tmp_path / "b.vtp", ball)
    path = tmp_path / "pd.vtpd"
    path.write_text(
        """<?xml version="1.0"?>
<VTKFile type="vtkPartitionedDataSet" version="1.0" byte_order="LittleEndian">
  <vtkPartitionedDataSet>
    <DataSet index="3" file="a.vti"/>
    <DataSet index="5" name="ball" file="b.vtp"/>
  </vtkPartitionedDataSet>
</VTKFile>
"""
    )
    return path


def test_every_serial_file_is_a_partition(tmp_path, engine):
    mesh = engine[0](_of_two_kinds(tmp_path))
    c = np.concatenate(mesh.cell_data["c"])
    part = np.concatenate(mesh.cell_data["partition:part"])
    assert dict(zip(c, part)) == {1.0: 3, 2.0: 5}
    regions = {r.name: set(c[r.entries]) for r in mesh.regions}
    assert regions == {"part_3": {1.0}, "ball": {2.0}, "cap": {2.0}}


def test_one_piece(tmp_path, engine):
    path = _of_two_kinds(tmp_path)
    assert engine[0](path, piece=0).cell_data["c"][0].tolist() == [1.0]
    assert len(engine[0](path, piece=-1).cells[0].data) == 20
    with pytest.raises(mio.ReadError, match="out of range"):
        engine[0](path, piece=2)
    assert len(mio.read(path, piece=1).cells[0].data) == 20


def test_names_with_markup_are_escaped(tmp_path, engine):
    mesh = mio.box((1, 1, 1))
    mesh.cell_data['a<b> & "c"'] = [np.array([4.0])]
    engine[1](tmp_path / "m.vtpd", mesh)
    assert engine[0](tmp_path / "m.vtpd").cell_data['a<b> & "c"'][0].tolist() == [4.0]
