"""``BlockWriter``: a mesh written a slice at a time (roadmap 5.16)."""

import time

import numpy as np
import pytest

import meshioplusplus as mp

_core = pytest.importorskip("meshioplusplus._core")


def _mesh(n=2000, m=5000):
    rng = np.random.default_rng(5)
    return mp.Mesh(
        rng.random((n, 3)),
        [
            ("tetra", rng.integers(0, n, (m, 4))),
            ("triangle", rng.integers(0, n, (m // 7, 3))),
        ],
        point_data={"v": rng.random((n, 3)), "T": rng.random(n).astype("float32")},
        cell_data={"p": [rng.random(m), rng.random(m // 7)]},
        field_data={"when": np.array([1.5])},
        regions=[mp.Region("inlet", "point", [1, 2, 40], tag=7)],
    )


def _writer(path, mesh, **options):
    return mp.BlockWriter(
        path,
        len(mesh.points),
        [(c.type, len(c.data), c.data.dtype) for c in mesh.cells],
        point_data={k: (v.dtype, v.shape[1:]) for k, v in mesh.point_data.items()},
        cell_data={k: (v[0].dtype, v[0].shape[1:]) for k, v in mesh.cell_data.items()},
        regions=mesh.regions,
        field_data=mesh.field_data,
        **options,
    )


def _slices(array, rows):
    return (array[r : r + rows] for r in range(0, len(array), rows))


def _feed(writer, mesh, rows=777):
    for part in _slices(mesh.points, rows):
        writer.write_points(part)
    for b, block in enumerate(mesh.cells):
        for part in _slices(block.data, rows):
            writer.write_cells(b, part)
    for name in sorted(mesh.point_data):
        for part in _slices(mesh.point_data[name], rows):
            writer.write_point_data(name, part)
    for name in sorted(mesh.cell_data):
        for b, values in enumerate(mesh.cell_data[name]):
            for part in _slices(values, rows):
                writer.write_cell_data(name, b, part)


@pytest.mark.parametrize("extension", ["vtu", "vtkhdf"])
def test_file_is_the_whole_mesh_writers(tmp_path, extension):
    if extension == "vtkhdf" and not hasattr(_core, "vtkhdf_write"):
        pytest.skip("built without HDF5")
    mesh = _mesh()
    whole, sliced = tmp_path / f"a.{extension}", tmp_path / f"b.{extension}"
    # HDF5 stamps the second of its write on every dataset: write both files in one.
    for _ in range(20):
        start = int(time.time())
        # What an earlier test noted is not this file's: `write` drops it as well.
        _core.provenance_begin_write()
        if extension == "vtu":
            _core.vtu_write_appended(str(whole), mesh, "none")
        else:
            _core.vtkhdf_write(str(whole), mesh)
        with _writer(sliced, mesh) as writer:
            _feed(writer, mesh)
            assert not writer.finished
        assert writer.finished
        if int(time.time()) == start:
            break
    assert whole.read_bytes() == sliced.read_bytes()
    back = mp.read(sliced)
    assert np.array_equal(back.points, mesh.points)
    if extension == "vtu":  # a vtkhdf file keeps no regions, streamed or not
        assert [r.name for r in back.regions] == ["inlet"]


def test_exodus_and_xdmf_read_back(tmp_path):
    mesh = _mesh()
    for name, needed in (("m.xdmf", "vtkhdf_write"), ("m.e", "exodus_write")):
        if not hasattr(_core, needed):
            continue
        with _writer(tmp_path / name, mesh) as writer:
            _feed(writer, mesh, 4096)
        back = mp.read(tmp_path / name)
        assert np.array_equal(back.points, mesh.points)
        assert np.array_equal(back.cells[0].data, mesh.cells[0].data)
        assert np.array_equal(back.cell_data["p"][1], mesh.cell_data["p"][1])


def test_an_unfinished_file_is_removed(tmp_path):
    mesh = _mesh()
    with pytest.raises(KeyError):
        with _writer(tmp_path / "m.vtu", mesh) as writer:
            writer.write_points(mesh.points)
            raise KeyError("the generator failed")
    assert not list(tmp_path.iterdir())
    # A body that stops early is an error, not a short file.
    with pytest.raises(mp.WriteError, match="stop at row 0"):
        with _writer(tmp_path / "m.vtu", mesh) as writer:
            writer.write_points(mesh.points)
    assert not list(tmp_path.iterdir())


def test_refusals_name_what_comes_next(tmp_path):
    mesh = _mesh()
    with pytest.raises(mp.WriteError, match="cannot be written in slices"):
        _writer(tmp_path / "m.stl", mesh)
    with pytest.raises(mp.WriteError, match="no gzip level"):
        _writer(tmp_path / "m.vtu", mesh, gzip_level=4)
    writer = _writer(tmp_path / "m.vtu", mesh)
    with pytest.raises(mp.WriteError, match="the points come next, from row 0"):
        writer.write_cells(0, mesh.cells[0].data)
    with pytest.raises(mp.WriteError, match="declared dtype"):
        writer.write_points(mesh.points.astype("float32"))
    # Fortran-ordered and big-endian rows are read as numpy means them.
    writer.write_points(np.asfortranarray(mesh.points[:1000]))
    writer.write_points(mesh.points[1000:].astype(">f8"))
    writer.abandon()
    with pytest.raises(mp.WriteError, match="given up"):
        writer.finish()
