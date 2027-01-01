"""The native ``.pmsh`` and ``.zarr`` engines against the Python twins.

``test_pmsh.py`` and ``test_zarr.py`` hold the formats' own behaviour; here the two
engines are held to the same files and the same meshes, and the native Zarr reader to
what zarr-python writes with every codec it takes.
"""

import json
import os

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core, _fallback, pmsh
from meshioplusplus import zarr as zarr_format
from meshioplusplus._physicsnemo_store import retype

from . import helpers


def _meshes():
    tet = helpers.tet_mesh.copy()
    n, m = len(tet.points), len(tet.cells[0].data)
    tet.point_data["T"] = np.arange(n, dtype=np.float64)
    tet.point_data["v"] = np.arange(3 * n, dtype=np.float32).reshape(n, 3)
    tet.point_data["flag"] = np.arange(n) % 2 == 0
    tet.cell_data["mat"] = [np.arange(m, dtype=np.int64)]
    tet.cell_data["stress"] = [np.arange(9.0 * m).reshape(m, 3, 3)]
    tet.field_data["time"] = np.array(1.5)
    tet.field_data["steps"] = np.arange(4, dtype=np.int16)
    cloud = meshioplusplus.Mesh(np.random.default_rng(0).random((5, 3)), [])
    cloud.point_data["q"] = np.arange(5, dtype=np.uint8)
    mixed = helpers.tri_quad_mesh.copy()
    mixed.cell_data["id"] = [
        np.arange(len(b.data), dtype=np.int32) + 10 * i
        for i, b in enumerate(mixed.cells)
    ]
    mixed.point_data["name"] = np.array(["x"] * len(mixed.points), dtype=object)
    named = helpers.tri_mesh.copy()
    for name in ("a/b", "a_b", "../../x", "..", "shape", "zarr.json"):
        named.point_data[name] = np.full(len(named.points), float(len(name)))
    return {
        "tet": tet,
        "cloud": cloud,
        "mixed": mixed,
        "named": named,
        "plane": helpers.tri_mesh_2d,
        "line": helpers.line_mesh,
        "hex": helpers.hex_mesh,
    }


MESHES = _meshes()


@pytest.fixture(autouse=True)
def _lenient(monkeypatch):
    # The twins and the operations under them fall back where they always do; what must
    # not is asked for with `_strict`.
    monkeypatch.setattr(_fallback, "_strict", False)


def _strict(function, *args, **kwargs):
    """Call a format's function with no fallback to its twin."""
    _fallback._strict = True
    try:
        return function(*args, **kwargs)
    finally:
        _fallback._strict = False


def _tree(root):
    """Every file of a store: JSON documents parsed, anything else as bytes."""
    out = {}
    for folder, _, files in os.walk(root):
        for name in files:
            path = os.path.join(folder, name)
            with open(path, "rb") as fh:
                data = fh.read()
            out[os.path.relpath(path, root)] = (
                json.loads(data) if name.endswith(".json") else data
            )
    return out


def _same(a, b):
    np.testing.assert_array_equal(a.points, b.points)
    assert a.points.dtype == b.points.dtype
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    for attribute in ("point_data", "cell_data", "field_data"):
        x, y = getattr(a, attribute), getattr(b, attribute)
        assert sorted(x) == sorted(y)
        for name in x:
            p = x[name][0] if attribute == "cell_data" else x[name]
            q = y[name][0] if attribute == "cell_data" else y[name]
            np.testing.assert_array_equal(p, q)
            assert np.asarray(p).dtype == np.asarray(q).dtype, name
            assert np.shape(p) == np.shape(q), name


def _notes(text):
    return sorted(line.split("warning: ")[-1] for line in text.splitlines() if line)


@pytest.mark.parametrize("name", sorted(MESHES))
@pytest.mark.parametrize("float32", [True, False])
def test_pmsh_writers_agree(tmp_path, capsys, name, float32):
    _strict(pmsh.write, tmp_path / "core.pmsh", MESHES[name], float32=float32)
    core = _notes(capsys.readouterr().err)
    pmsh._py_write(tmp_path / "twin.pmsh", MESHES[name], float32=float32)
    assert core == _notes(capsys.readouterr().err)
    assert _tree(tmp_path / "core.pmsh") == _tree(tmp_path / "twin.pmsh")


@pytest.mark.parametrize("name", sorted(MESHES))
def test_pmsh_readers_agree(tmp_path, name):
    path = tmp_path / "a.pmsh"
    pmsh.write(path, MESHES[name])
    mesh, notes, retyped = _core.pmsh_read(str(path))
    assert notes == []
    _same(retype(mesh, retyped), pmsh.read(path))


def test_half_precision_is_read_by_both(tmp_path):
    path = tmp_path / "a.pmsh"
    mesh = helpers.tri_mesh.copy()
    values = np.array([0.0, -2.0, 1e-7, 65504.0, np.inf, np.nan], dtype=np.float16)
    mesh.point_data["h"] = np.resize(values, len(mesh.points))
    pmsh.write(path, mesh)
    found, _, retyped = _core.pmsh_read(str(path))
    assert retyped == [("point_data", "h", "float16")]
    assert found.point_data["h"].dtype == np.float32
    _same(retype(found, retyped), pmsh.read(path))


@pytest.mark.parametrize("name", sorted(MESHES))
@pytest.mark.parametrize("zstd_level", [0, 3])
def test_zarr_writers_agree(tmp_path, capsys, name, zstd_level):
    pytest.importorskip("zarr", minversion="3")
    if zstd_level and not _core.__has_zstd__:
        pytest.skip("this core has no Zstandard")
    options = {"zstd_level": zstd_level, "chunk_rows": 2}
    _strict(zarr_format.write, tmp_path / "core.zarr", MESHES[name], **options)
    core = _notes(capsys.readouterr().err)
    zarr_format._py_write(tmp_path / "twin.zarr", MESHES[name], **options)
    assert core == _notes(capsys.readouterr().err)
    a, b = _tree(tmp_path / "core.zarr"), _tree(tmp_path / "twin.zarr")
    assert sorted(a) == sorted(b)
    for path in a:
        # Two Zstandard libraries may compress the same bytes differently.
        if path.endswith("zarr.json") or zstd_level == 0:
            assert a[path] == b[path], path


@pytest.mark.parametrize("name", sorted(MESHES))
def test_zarr_readers_agree(tmp_path, name):
    pytest.importorskip("zarr", minversion="3")
    path = tmp_path / "a.zarr"
    zarr_format._py_write(path, MESHES[name], chunk_rows=2, zstd_level=0)
    mesh, notes, retyped = _core.zarr_read(str(path))
    assert notes == []
    _same(retype(mesh, retyped), zarr_format._py_read(path))


def _codec_cases():
    return {
        "zstd": {"compressors": "zstd"},
        "gzip": {"compressors": "gzip"},
        "crc32c": {"compressors": "crc32c"},
        "zstd-crc32c": {"compressors": "zstd+crc32c"},
        "crc32c-gzip": {"compressors": "crc32c+gzip"},
        "big-endian": {"compressors": None, "endian": "big"},
        "sharded": {"compressors": None, "shards": 8},
        "sharded-gzip": {"compressors": "gzip", "shards": 8},
        "sharded-zstd": {"compressors": "zstd", "shards": 8},
        "v2-keys": {"compressors": None, "keys": "v2"},
        "dotted-keys": {"compressors": None, "keys": "default"},
    }


@pytest.mark.parametrize("case", sorted(_codec_cases()))
def test_the_native_reader_takes_zarr_pythons_codecs(tmp_path, case):
    zarr = pytest.importorskip("zarr", minversion="3")
    from zarr import codecs

    spec = _codec_cases()[case]
    if "zstd" in (spec["compressors"] or "") and not _core.__has_zstd__:
        pytest.skip("this core has no Zstandard")
    if "gzip" in (spec["compressors"] or "") and not _core.__has_zlib__:
        pytest.skip("this core has no zlib")
    made = {
        "zstd": codecs.ZstdCodec(level=3),
        "gzip": codecs.GzipCodec(level=5),
        "crc32c": codecs.Crc32cCodec(),
    }
    compressors = spec["compressors"]
    compressors = [made[c] for c in compressors.split("+")] if compressors else None

    root = zarr.open_group(str(tmp_path / "a.zarr"), mode="w", zarr_format=3)
    rng = np.random.default_rng(1)
    arrays = {
        "points": rng.random((21, 3)).astype(np.float32),
        "cells": rng.integers(0, 21, (9, 3)),
        "point_data/t": rng.random(21),
        "point_data/sparse": np.where(np.arange(21) < 2, 3, 0).astype(np.int16),
        "cell_data/m": rng.random((9, 2, 2)),
        "global_data/one": np.array(7, dtype=np.int32),
    }
    for name, values in arrays.items():
        shape = values.shape
        chunks = tuple(
            min(4, n) if i == 0 else max(n - 1, 1) for i, n in enumerate(shape)
        )
        options = {}
        if "shards" in spec and shape:
            options["shards"] = tuple(
                spec["shards"] if i == 0 else c * 2 for i, c in enumerate(chunks)
            )
        if "keys" in spec:
            options["chunk_key_encoding"] = {"name": spec["keys"], "separator": "."}
        if "endian" in spec:
            options["serializer"] = codecs.BytesCodec(endian=spec["endian"])
        array = root.create_array(
            name,
            shape=shape,
            dtype=values.dtype,
            chunks=chunks,
            compressors=compressors,
            **options,
        )
        array[...] = values

    mesh, notes, retyped = _core.zarr_read(str(tmp_path / "a.zarr"))
    assert notes == [] and retyped == []
    np.testing.assert_array_equal(mesh.points, arrays["points"])
    np.testing.assert_array_equal(mesh.cells[0].data, arrays["cells"])
    for name in ("t", "sparse"):
        np.testing.assert_array_equal(
            mesh.point_data[name], arrays[f"point_data/{name}"]
        )
    np.testing.assert_array_equal(mesh.cell_data["m"][0], arrays["cell_data/m"])
    assert np.asarray(mesh.field_data["one"]) == 7


def test_what_the_core_declines_zarr_python_reads(tmp_path):
    zarr = pytest.importorskip("zarr", minversion="3")
    from zarr.codecs import BloscCodec

    root = zarr.open_group(str(tmp_path / "a.zarr"), mode="w")
    for name, values in (
        ("points", np.random.default_rng(0).random((8, 3))),
        ("cells", np.arange(6).reshape(2, 3)),
    ):
        root.create_array(
            name, shape=values.shape, dtype=values.dtype, compressors=[BloscCodec()]
        )[...] = values
    with pytest.raises(meshioplusplus.ReadError, match="blosc"):
        _core.zarr_read(str(tmp_path / "a.zarr"))
    assert len(zarr_format.read(tmp_path / "a.zarr").points) == 8


def test_zarr_needs_no_zarr_python(tmp_path, monkeypatch):
    monkeypatch.setattr(zarr_format, "_has_twin", lambda: False)
    path = tmp_path / "a.zarr"
    zarr_format.write(path, MESHES["tet"], float32=False)
    _same(
        zarr_format.read(path),
        meshioplusplus.Mesh(
            MESHES["tet"].points,
            MESHES["tet"].cells,
            point_data=MESHES["tet"].point_data,
            cell_data=MESHES["tet"].cell_data,
            field_data=MESHES["tet"].field_data,
        ),
    )
    # The core's refusal is then the error.
    (path / "zarr.json").write_text('{"zarr_format": 2}')
    with pytest.raises(meshioplusplus.ReadError, match="version 3"):
        zarr_format.read(path)


def test_a_dataset_store_is_refused_by_both(tmp_path):
    pytest.importorskip("zarr", minversion="3")
    path = tmp_path / "ds.zarr"
    meshioplusplus.write(tmp_path / "a.vtu", helpers.tri_mesh)
    meshioplusplus.write_dataset([str(tmp_path / "a.vtu")], str(path), format="zarr")
    with open(path / "zarr.json") as fh:
        assert json.load(fh)["zarr_format"] == 3
    for read in (_core.zarr_read, zarr_format._py_read):
        with pytest.raises(meshioplusplus.ReadError, match="training dataset"):
            read(str(path))


@pytest.mark.parametrize("fmt", ["pmsh", "zarr"])
def test_sniffed_and_dispatched_without_a_suffix(tmp_path, fmt):
    path = tmp_path / "store"
    meshioplusplus.write(path, helpers.tri_mesh, file_format=fmt)
    assert meshioplusplus.sniff_format(path) == fmt
    assert len(meshioplusplus.read(path).points) == len(helpers.tri_mesh.points)
