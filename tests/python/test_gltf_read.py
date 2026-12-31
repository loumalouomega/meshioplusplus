"""Tests for the glTF 2.0 reader (``.glb`` / ``.gltf``).

Hand-built files exercise what the writer never emits (strips, fans, loops,
strides, sparse and normalized accessors, node hierarchies, ``data:`` URIs); the
writer's own output checks the round trip. The C++ core and the Python twin are
compared on every case.
"""

import base64
import importlib.util
import json
import pathlib
import struct

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import ReadError
from meshioplusplus.gltf import _gltf, _gltf_read

CUBE_POINTS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ],
    dtype=float,
)
CUBE_QUADS = np.array(
    [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [3, 7, 6, 2], [0, 4, 7, 3], [1, 2, 6, 5]]
)


def both(path, **kwargs):
    """Read with the dispatcher (core) and the Python twin; they must agree."""
    core = mio.gltf.read(str(path), **kwargs)
    twin = _gltf_read.read(str(path), **kwargs)
    assert core.points.shape == twin.points.shape
    np.testing.assert_allclose(core.points, twin.points, atol=1e-12)
    assert [b.type for b in core.cells] == [b.type for b in twin.cells]
    for a, b in zip(core.cells, twin.cells):
        np.testing.assert_array_equal(a.data, b.data)
    assert sorted(core.point_data) == sorted(twin.point_data)
    for name in core.point_data:
        np.testing.assert_allclose(core.point_data[name], twin.point_data[name])
    assert sorted(r.name for r in core.regions) == sorted(r.name for r in twin.regions)
    for r in core.regions:
        t = next(x for x in twin.regions if x.name == r.name)
        np.testing.assert_array_equal(r.entries, t.entries)
    return core


def gltf_file(tmp_path, binary, body, name="m.gltf"):
    uri = "data:application/octet-stream;base64," + base64.b64encode(binary).decode()
    doc = {"asset": {"version": "2.0"}}
    doc.update(body)
    doc["buffers"] = [{"byteLength": len(binary), "uri": uri}]
    path = tmp_path / name
    path.write_text(json.dumps(doc))
    return path


def test_round_trip_of_the_writers_output(tmp_path):
    mesh = mio.Mesh(CUBE_POINTS.copy(), [("quad", CUBE_QUADS.copy())])
    for suffix in (".glb", ".gltf"):
        path = tmp_path / ("cube" + suffix)
        mio.write(str(path), mesh)
        back = both(path, weld=True)
        assert len(back.points) == 8
        assert back.cells[0].type == "triangle" and len(back.cells[0].data) == 12
        np.testing.assert_allclose(
            np.sort(back.points, axis=0), np.sort(CUBE_POINTS, axis=0), atol=1e-6
        )
        # unwelded, the creased cube splits into 24 vertices
        assert len(both(path).points) == 24
        assert mio.read(str(path)).cells[0].type == "triangle"


@pytest.mark.parametrize("up", ["z", "y", "x"])
def test_the_writers_root_transform_is_undone(tmp_path, up):
    pts = CUBE_POINTS * [2.0, 3.0, 5.0] + [100.0, -50.0, 7.0]
    mesh = mio.Mesh(pts, [("quad", CUBE_QUADS.copy())])
    path = tmp_path / "t.glb"
    mio.gltf.write(str(path), mesh, up_axis=up, scale=0.5)
    back = both(path, weld=True)
    # scale is a unit change to metres, so the source coordinates come back scaled by 1
    np.testing.assert_allclose(
        np.sort(back.points, axis=0), np.sort(pts, axis=0), rtol=1e-6, atol=1e-4
    )


def test_regions_fields_and_colour(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], dtype=float)
    mesh = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
        point_data={
            "temperature": np.array([1.0, 2.0, 3.0, 4.0]),
            "v": np.arange(8.0).reshape(4, 2),
        },
        regions=[mio.Region("left", "cell", [0]), mio.Region("right", "cell", [1])],
    )
    path = tmp_path / "f.glb"
    mio.gltf.write(str(path), mesh, color_by="temperature")
    back = both(path, weld=True)
    assert {r.name for r in back.regions} == {"left", "right"}
    assert set(back.point_data) >= {"temperature", "v", "gltf:color"}
    assert back.point_data["v"].shape == (4, 2)
    assert back.point_data["gltf:color"].shape == (4, 3)
    only = mio.gltf.read(str(path), arrays=["temperature"])
    assert list(only.point_data) == ["temperature"]
    assert not mio.gltf.read(str(path), points_only=True).point_data


def test_strips_fans_loops_strides_and_sparse(tmp_path):
    binary = b""
    for p in ([0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]):
        binary += struct.pack("<3f", *p) + b"\0\0\0\0"  # stride 16
    idx_off = len(binary)
    binary += struct.pack("<4H", 0, 1, 2, 3)
    sp_idx = len(binary)
    binary += struct.pack("<H", 3) + b"\0\0"
    sp_val = len(binary)
    binary += struct.pack("<f", 7.0)

    def body(mode):
        return {
            "scenes": [{"nodes": [0]}],
            "nodes": [{"name": "body", "mesh": 0}],
            "meshes": [
                {
                    "primitives": [
                        {
                            "attributes": {"POSITION": 0, "_S": 2},
                            "indices": 1,
                            "mode": mode,
                        }
                    ]
                }
            ],
            "accessors": [
                {"bufferView": 0, "componentType": 5126, "count": 4, "type": "VEC3"},
                {"bufferView": 1, "componentType": 5123, "count": 4, "type": "SCALAR"},
                {
                    "componentType": 5126,
                    "count": 4,
                    "type": "SCALAR",
                    "name": "s",
                    "sparse": {
                        "count": 1,
                        "indices": {"bufferView": 2, "componentType": 5123},
                        "values": {"bufferView": 3},
                    },
                },
            ],
            "bufferViews": [
                {"buffer": 0, "byteLength": idx_off, "byteStride": 16},
                {"buffer": 0, "byteOffset": idx_off, "byteLength": 8},
                {"buffer": 0, "byteOffset": sp_idx, "byteLength": 2},
                {"buffer": 0, "byteOffset": sp_val, "byteLength": 4},
            ],
        }

    expected = {
        5: ("triangle", 2),
        6: ("triangle", 2),
        2: ("line", 4),
        3: ("line", 3),
        0: ("vertex", 4),
    }
    for mode, (cell_type, count) in expected.items():
        path = gltf_file(tmp_path, binary, body(mode), f"m{mode}.gltf")
        mesh = both(path)
        assert [b.type for b in mesh.cells] == [cell_type]
        assert len(mesh.cells[0].data) == count
        np.testing.assert_array_equal(mesh.point_data["s"], [0, 0, 0, 7])
        assert [r.name for r in mesh.regions] == ["body"]
    strip = both(gltf_file(tmp_path, binary, body(5), "strip.gltf"))
    np.testing.assert_array_equal(strip.cells[0].data, [[0, 1, 2], [2, 1, 3]])
    fan = both(gltf_file(tmp_path, binary, body(6), "fan.gltf"))
    np.testing.assert_array_equal(fan.cells[0].data, [[0, 1, 2], [0, 2, 3]])


def test_node_hierarchy_and_normalized_quantized_positions(tmp_path):
    binary = bytes([0, 0, 0, 127, 0, 0, 0, 127, 0]) + b"\0\0\0"
    path = gltf_file(
        tmp_path,
        binary,
        {
            "nodes": [
                {"children": [1], "translation": [10, 0, 0]},
                {"mesh": 0, "scale": [2, 2, 2]},
            ],
            "meshes": [{"primitives": [{"attributes": {"POSITION": 0}}]}],
            "accessors": [
                {
                    "bufferView": 0,
                    "componentType": 5120,
                    "normalized": True,
                    "count": 3,
                    "type": "VEC3",
                }
            ],
            "bufferViews": [{"buffer": 0, "byteLength": 9}],
        },
    )
    mesh = both(path)
    np.testing.assert_allclose(
        mesh.points, [[10, 0, 0], [12, 0, 0], [10, 2, 0]], atol=1e-12
    )
    assert not mesh.regions


def test_a_glb_with_external_buffer_alongside(tmp_path):
    mesh = mio.Mesh(CUBE_POINTS.copy(), [("quad", CUBE_QUADS.copy())])
    path = tmp_path / "ext.gltf"
    mio.write(str(path), mesh)
    assert (tmp_path / "ext.bin").exists()
    assert len(both(path).points) == 24


def _bad(tmp_path, doc_extra, name="bad.gltf", binary=b"\0" * 12):
    return gltf_file(tmp_path, binary, doc_extra, name)


BASE = {
    "nodes": [{"mesh": 0}],
    "accessors": [{"bufferView": 0, "componentType": 5126, "count": 1, "type": "VEC3"}],
    "bufferViews": [{"buffer": 0, "byteLength": 12}],
}


def _with_prim(prim):
    doc = dict(BASE)
    doc["meshes"] = [{"primitives": [dict({"attributes": {"POSITION": 0}}, **prim)]}]
    return doc


@pytest.mark.parametrize(
    "prim, needle",
    [
        (
            {"extensions": {"KHR_draco_mesh_compression": {}}},
            "KHR_draco_mesh_compression",
        ),
        ({"indices": 0}, "indices"),
        ({"mode": 9}, "mode"),
    ],
)
def test_unsupported_and_malformed_primitives(tmp_path, prim, needle):
    path = _bad(tmp_path, _with_prim(prim))
    for reader in (lambda p: mio.gltf.read(p), lambda p: _gltf_read.read(p)):
        with pytest.raises(ReadError) as err:
            reader(str(path))
        assert needle in str(err.value)


def test_container_and_file_errors(tmp_path):
    p = tmp_path / "a.gltf"
    p.write_text("not json")
    with pytest.raises(ReadError):
        mio.gltf.read(str(p))
    p.write_text(
        json.dumps(
            {
                "asset": {"version": "2.0"},
                "buffers": [{"byteLength": 4, "uri": "../x.bin"}],
            }
        )
    )
    with pytest.raises(ReadError):
        mio.gltf.read(str(p))
    with pytest.raises(ReadError):
        _gltf_read.read(str(p))
    (tmp_path / "short.glb").write_bytes(b"glTF\x02\x00\x00\x00")
    with pytest.raises(ReadError):
        mio.gltf.read(str(tmp_path / "short.glb"))
    # a short buffer, a node cycle and a missing POSITION accessor
    doc = _with_prim({})
    doc["accessors"][0]["count"] = 2
    with pytest.raises(ReadError):
        mio.gltf.read(str(_bad(tmp_path, doc, "short.gltf")))
    cycle = {"nodes": [{"children": [0]}], "scenes": [{"nodes": [0]}]}
    with pytest.raises(ReadError):
        mio.gltf.read(str(_bad(tmp_path, cycle, "cycle.gltf")))


def _morph_mesh():
    pts = CUBE_POINTS * [2.0, 3.0, 5.0] + [10.0, 0.0, 0.0]
    mesh = mio.Mesh(pts, [("quad", CUBE_QUADS.copy()), ("line", np.array([[0, 6]]))])
    rng = np.random.default_rng(3)
    mesh.point_data["gltf:morph:0"] = rng.random((8, 3)).round(3)
    mesh.point_data["gltf:morph:1"] = rng.random((8, 3)).round(3)
    mesh.field_data["gltf:morph:weights"] = np.array([0.25, 0.5])
    mesh.field_data["gltf:morph:times"] = np.array([0.0, 0.5, 1.5])
    mesh.field_data["gltf:morph:animation"] = np.array([[0, 0], [1, 0.5], [0, 1.0]])
    return mesh


@pytest.mark.parametrize("up", ["z", "y", "x"])
def test_morph_targets_and_their_animation_round_trip(tmp_path, up):
    from meshioplusplus.gltf import _gltf

    mesh = _morph_mesh()
    core, twin = tmp_path / "core.glb", tmp_path / "twin.glb"
    mio.gltf.write(str(core), mesh, up_axis=up, scale=0.5)
    _gltf.write(str(twin), mesh, up_axis=up, scale=0.5)
    assert core.read_bytes() == twin.read_bytes()
    for path in (core, twin):
        back = both(path, weld=True)
        assert "gltf:morph:0" in back.point_data
        # match the welded points back to the source ones
        order = [
            int(np.argmin(np.abs(mesh.points - p).sum(axis=1))) for p in back.points
        ]
        for k in (0, 1):
            np.testing.assert_allclose(
                back.point_data[f"gltf:morph:{k}"],
                mesh.point_data[f"gltf:morph:{k}"][order],
                atol=1e-6,
            )
        twin_back = _gltf_read.read(str(path))
        for name in ("weights", "times", "animation"):
            key = "gltf:morph:" + name
            np.testing.assert_allclose(back.field_data[key], mesh.field_data[key])
            np.testing.assert_array_equal(
                back.field_data[key], twin_back.field_data[key]
            )
    doc = json.loads(
        core.read_bytes()[20 : 20 + struct.unpack("<I", core.read_bytes()[12:16])[0]]
    )
    assert doc["animations"][0]["samplers"][0]["interpolation"] == "LINEAR"
    assert all(p["targets"] for m in doc["meshes"] for p in m["primitives"])
    # morph displacements are not also written as custom attributes
    assert not any(
        a.startswith("_GLTF")
        for m in doc["meshes"]
        for p in m["primitives"]
        for a in p["attributes"]
    )


def test_bad_morph_inputs_are_dropped_with_a_warning(tmp_path, capfd):
    mesh = _morph_mesh()
    mesh.field_data["gltf:morph:times"] = np.array([0.0, 2.0, 1.0])
    path = tmp_path / "m.glb"
    mio.gltf.write(str(path), mesh)
    assert "animation is omitted" in " ".join(capfd.readouterr().err.split())
    back = both(path)
    assert "gltf:morph:times" not in back.field_data
    np.testing.assert_allclose(back.field_data["gltf:morph:weights"], [0.25, 0.5])
    mesh.point_data["gltf:morph:1"] = np.zeros((8, 2))
    mio.gltf.write(str(path), mesh)
    assert "morph targets omitted" in " ".join(capfd.readouterr().err.split())
    assert not any(k.startswith("gltf:morph") for k in both(path).point_data)


def test_morph_targets_under_a_node_transform_and_a_cubic_spline(tmp_path, capfd):
    # one triangle, one target, a node rotated 90 degrees about z and scaled by 2
    pos = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype="<f4")
    delta = np.array([[1, 0, 0], [0, 0, 0], [0, 0, 1]], dtype="<f4")
    times = np.array([0.0, 1.0], dtype="<f4")
    # CUBICSPLINE: in-tangent, value, out-tangent per key
    out = np.array([9, 0.25, 9, 9, 0.75, 9], dtype="<f4")
    binary = pos.tobytes() + delta.tobytes() + times.tobytes() + out.tobytes()
    q = float(np.sqrt(0.5))
    path = gltf_file(
        tmp_path,
        binary,
        {
            "nodes": [{"mesh": 0, "rotation": [0, 0, q, q], "scale": [2, 2, 2]}],
            "meshes": [
                {
                    "primitives": [
                        {"attributes": {"POSITION": 0}, "targets": [{"POSITION": 1}]}
                    ],
                    "weights": [0.5],
                }
            ],
            "animations": [
                {
                    "channels": [
                        {"sampler": 0, "target": {"node": 0, "path": "weights"}},
                        {"sampler": 0, "target": {"node": 0, "path": "scale"}},
                    ],
                    "samplers": [
                        {"input": 2, "output": 3, "interpolation": "CUBICSPLINE"}
                    ],
                }
            ],
            "accessors": [
                {
                    "bufferView": 0,
                    "componentType": 5126,
                    "count": 3,
                    "type": "VEC3",
                    "min": [0, 0, 0],
                    "max": [1, 1, 0],
                },
                {"bufferView": 1, "componentType": 5126, "count": 3, "type": "VEC3"},
                {"bufferView": 2, "componentType": 5126, "count": 2, "type": "SCALAR"},
                {"bufferView": 3, "componentType": 5126, "count": 6, "type": "SCALAR"},
            ],
            "bufferViews": [
                {"buffer": 0, "byteOffset": 0, "byteLength": 36},
                {"buffer": 0, "byteOffset": 36, "byteLength": 36},
                {"buffer": 0, "byteOffset": 72, "byteLength": 8},
                {"buffer": 0, "byteOffset": 80, "byteLength": 24},
            ],
        },
    )
    mesh = both(path)
    err = " ".join(capfd.readouterr().err.split())
    assert "CUBICSPLINE weights animation" in err and "animations are skipped" in err
    np.testing.assert_allclose(
        mesh.point_data["gltf:morph:0"], [[0, 2, 0], [0, 0, 0], [0, 0, 2]], atol=1e-6
    )
    np.testing.assert_allclose(mesh.field_data["gltf:morph:weights"], [0.5])
    np.testing.assert_allclose(mesh.field_data["gltf:morph:times"], [0, 1])
    np.testing.assert_allclose(
        mesh.field_data["gltf:morph:animation"], [[0.25], [0.75]]
    )
    twin = _gltf_read.read(str(path))
    np.testing.assert_allclose(
        twin.field_data["gltf:morph:animation"], [[0.25], [0.75]]
    )


# --------------------------------------------------------------------------- #
# Draco and meshopt (files built at test time with each library's encoder)    #
# --------------------------------------------------------------------------- #
GRID_N = 6


def _grid():
    x, y = np.meshgrid(np.linspace(0, 1, GRID_N), np.linspace(0, 2, GRID_N))
    z = 0.1 * np.sin(6 * x) * np.cos(4 * y)
    pts = np.c_[x.ravel(), y.ravel(), z.ravel()].astype("<f4")
    tris = []
    for j in range(GRID_N - 1):
        for i in range(GRID_N - 1):
            a, b = j * GRID_N + i, j * GRID_N + i + 1
            c, d = (j + 1) * GRID_N + i + 1, (j + 1) * GRID_N + i
            tris += [[a, b, c], [a, c, d]]
    return pts, np.asarray(tris, dtype="<u4")


def _doc_file(tmp_path, doc, blobs, name="m.gltf"):
    doc = {"asset": {"version": "2.0"}, **doc}
    doc.setdefault("buffers", [])
    for blob in blobs:
        uri = "data:application/octet-stream;base64," + base64.b64encode(blob).decode()
        doc["buffers"].append({"byteLength": len(blob), "uri": uri})
    path = tmp_path / name
    path.write_text(json.dumps(doc))
    return path


@pytest.mark.parametrize("index_mode", ["TRIANGLES", "INDICES"])
@pytest.mark.parametrize("index_size", [2, 4])
def test_meshopt_compressed_buffer_views(tmp_path, index_mode, index_size):
    meshoptimizer = pytest.importorskip("meshoptimizer")
    pts, tris = _grid()
    field = np.linspace(-1, 1, len(pts)).astype("<f4")
    encode = (
        meshoptimizer.encode_index_buffer
        if index_mode == "TRIANGLES"
        else meshoptimizer.encode_index_sequence
    )
    vb = meshoptimizer.encode_vertex_buffer(pts, len(pts), 12)
    fb = meshoptimizer.encode_vertex_buffer(field.reshape(-1, 1), len(pts), 4)
    ib = encode(tris.reshape(-1), tris.size, len(pts))
    blob, at = b"", []
    for part in (vb, fb, ib):
        at.append(len(blob))
        blob += part + b"\0" * (-len(part) % 4)
    n, ni = len(pts), tris.size

    def view(offset, length, stride, at_, size, count, mode):
        v = {"buffer": 0, "byteOffset": offset, "byteLength": length}
        if mode == "ATTRIBUTES":
            v["byteStride"] = stride
        v["extensions"] = {
            "EXT_meshopt_compression": {
                "buffer": 1,
                "byteOffset": at_,
                "byteLength": size,
                "byteStride": stride,
                "count": count,
                "mode": mode,
            }
        }
        return v

    doc = {
        "extensionsUsed": ["EXT_meshopt_compression"],
        "extensionsRequired": ["EXT_meshopt_compression"],
        "meshes": [
            {
                "primitives": [
                    {"attributes": {"POSITION": 0, "_TEMP": 1}, "indices": 2, "mode": 4}
                ]
            }
        ],
        "nodes": [{"mesh": 0}],
        "accessors": [
            {"bufferView": 0, "componentType": 5126, "count": n, "type": "VEC3"},
            {"bufferView": 1, "componentType": 5126, "count": n, "type": "SCALAR"},
            {
                "bufferView": 2,
                "componentType": 5123 if index_size == 2 else 5125,
                "count": ni,
                "type": "SCALAR",
            },
        ],
        "bufferViews": [
            view(0, 12 * n, 12, at[0], len(vb), n, "ATTRIBUTES"),
            view(12 * n, 4 * n, 4, at[1], len(fb), n, "ATTRIBUTES"),
            view(16 * n, index_size * ni, index_size, at[2], len(ib), ni, index_mode),
        ],
        "buffers": [
            {
                "byteLength": 16 * n + index_size * ni,
                "extensions": {"EXT_meshopt_compression": {"fallback": True}},
            }
        ],
    }
    path = _doc_file(tmp_path, doc, [blob])
    if not getattr(mio._core, "__has_meshopt__", False):
        twin = _gltf_read.read(str(path))
        np.testing.assert_array_equal(twin.points, pts)
        return
    mesh = both(path)
    np.testing.assert_array_equal(mesh.points, pts)
    got = mesh.cells[0].data
    if index_mode == "TRIANGLES":
        # meshopt's index codec may rotate a triangle, keeping its winding
        got, want = _canonical(got), _canonical(tris)
    else:
        want = tris
    np.testing.assert_array_equal(got, want)
    np.testing.assert_array_equal(mesh.point_data["TEMP"], field)


def _canonical(triangles):
    """Triangles from their lowest corner: meshopt's codec may turn one."""
    triangles = np.asarray(triangles)
    lowest = np.argmin(triangles, axis=1)
    return np.stack([np.roll(row, -k) for row, k in zip(triangles, lowest)])


MESHOPT_DIR = pathlib.Path(__file__).parent / "meshes" / "gltf_meshopt"


@pytest.mark.parametrize("name", ["bumpy_ext.glb", "bumpy_khr.glb"])
@pytest.mark.parametrize("engine", ["core", "python"])
def test_gltfpack_files_read_like_the_uncompressed_one(name, engine):
    """``gltfpack`` wrote one quantized surface three times: plain, ``-c``
    (EXT_meshopt_compression) and ``-cz`` (KHR_meshopt_compression, version 1 of
    the vertex codec, the OCTAHEDRAL and COLOR filters)."""
    if engine == "core":
        if not getattr(mio._core, "__has_meshopt__", False):
            pytest.skip("the core has no meshoptimizer")
        read = mio._core.gltf_read
    else:
        pytest.importorskip("meshoptimizer")
        read = _gltf_read.read
    want = read(str(MESHOPT_DIR / "bumpy.glb"))
    got = read(str(MESHOPT_DIR / name))

    # the order of the vertices and triangles is gltfpack's choice in each file
    def surface(mesh):
        order = np.lexsort(mesh.points.T)
        place = np.argsort(order)
        triangles = _canonical(place[mesh.cells[0].data])
        color = mesh.point_data["gltf:color"][order]
        return mesh.points[order], triangles[np.lexsort(triangles.T)], color

    got, want = surface(got), surface(want)
    np.testing.assert_array_equal(got[0], want[0])
    np.testing.assert_array_equal(got[1], want[1])
    # the COLOR filter keeps 8 bits of YCoCg, which is less than 8 bits of RGB
    assert np.abs(got[2] - want[2]).max() <= (0.0 if "ext" in name else 2.01 / 255)


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize("suffix", [".glb", ".gltf"])
def test_writing_meshopt_loses_nothing(tmp_path, engine, suffix):
    if engine == "core":
        if not getattr(mio._core, "__has_meshopt__", False):
            pytest.skip("the core has no meshoptimizer")
        write = mio.gltf.write
    else:
        pytest.importorskip("meshoptimizer")
        write = _gltf.write
    points, triangles = _grid()
    # four times the grid, or there is little to compress
    points = np.concatenate([points + [3 * k, 0, 0] for k in range(4)])
    triangles = np.concatenate([triangles + k * GRID_N**2 for k in range(4)])
    mesh = mio.Mesh(
        points,
        [("triangle", triangles.astype(np.int64))],
        point_data={"T": np.arange(len(points), dtype=float)},
    )
    plain, packed = tmp_path / f"plain{suffix}", tmp_path / f"packed{suffix}"
    write(str(plain), mesh)
    write(str(packed), mesh, compression="meshopt")
    size = [
        sum(f.stat().st_size for f in tmp_path.glob(f"{n}*"))
        for n in ("plain", "packed")
    ]
    if suffix == ".glb":
        assert size[1] < size[0]
    readers = []
    if getattr(mio._core, "__has_meshopt__", False):
        readers.append(mio._core.gltf_read)
    if importlib.util.find_spec("meshoptimizer"):
        readers.append(_gltf_read.read)
    for read in readers:
        want, got = read(str(plain)), read(str(packed))
        np.testing.assert_array_equal(got.points, want.points)
        np.testing.assert_array_equal(got.point_data["T"], want.point_data["T"])
        np.testing.assert_array_equal(
            _canonical(got.cells[0].data), _canonical(want.cells[0].data)
        )


def test_an_unknown_compression_is_refused(tmp_path):
    points, triangles = _grid()
    mesh = mio.Mesh(points, [("triangle", triangles)])
    for write in (mio.gltf.write, _gltf.write):
        with pytest.raises(ValueError, match="compression"):
            write(str(tmp_path / "x.glb"), mesh, compression="draco")


def test_a_meshopt_fallback_buffer_is_never_read(tmp_path):
    doc = {
        "meshes": [{"primitives": [{"attributes": {"POSITION": 0}}]}],
        "nodes": [{"mesh": 0}],
        "accessors": [
            {"bufferView": 0, "componentType": 5126, "count": 1, "type": "VEC3"}
        ],
        "bufferViews": [{"buffer": 0, "byteLength": 12}],
        "buffers": [
            {
                "byteLength": 12,
                "extensions": {"EXT_meshopt_compression": {"fallback": True}},
            }
        ],
    }
    path = _doc_file(tmp_path, doc, [])
    for reader in (mio.gltf.read, _gltf_read.read):
        with pytest.raises(ReadError, match="fallback"):
            reader(str(path))


@pytest.mark.parametrize("points_only", [False, True])
def test_draco_compressed_primitives(tmp_path, points_only):
    DracoPy = pytest.importorskip("DracoPy")
    pts, tris = _grid()
    colors = (np.linspace(0, 255, len(pts) * 3) % 256).astype("u1").reshape(-1, 3)
    if points_only:
        blob = DracoPy.encode(pts, colors=colors, quantization_bits=14)
    else:
        blob = DracoPy.encode(pts, tris, colors=colors, quantization_bits=14)
    decoded = DracoPy.decode(blob)
    ids = {a["attribute_type"]: a["unique_id"] for a in decoded.attributes}
    npts = len(np.asarray(decoded.points).reshape(-1, 3))
    prim = {
        "attributes": {"POSITION": 0, "COLOR_0": 1},
        "mode": 0 if points_only else 4,
        "extensions": {
            "KHR_draco_mesh_compression": {
                "bufferView": 0,
                "attributes": {"POSITION": ids[0], "COLOR_0": ids[2]},
            }
        },
    }
    if not points_only:
        prim["indices"] = 2
    doc = {
        "extensionsUsed": ["KHR_draco_mesh_compression"],
        "extensionsRequired": ["KHR_draco_mesh_compression"],
        "meshes": [{"primitives": [prim]}],
        "nodes": [{"mesh": 0}],
        "accessors": [
            {"componentType": 5126, "count": npts, "type": "VEC3"},
            {"componentType": 5121, "normalized": True, "count": npts, "type": "VEC3"},
            {"componentType": 5125, "count": tris.size, "type": "SCALAR"},
        ],
        "bufferViews": [{"buffer": 0, "byteLength": len(blob)}],
    }
    path = _doc_file(tmp_path, doc, [blob])
    mesh = both(path) if getattr(mio._core, "__has_draco__", False) else None
    twin = _gltf_read.read(str(path))
    for m in [twin] + ([mesh] if mesh is not None else []):
        if points_only:
            assert m.cells[0].type == "vertex" and len(m.cells[0].data) == npts
        else:
            assert m.cells[0].type == "triangle" and len(m.cells[0].data) == len(tris)
            # the triangles are the source ones, up to Draco's point order
            got = np.sort(
                np.sort(m.points[m.cells[0].data].reshape(-1, 9), axis=1), axis=0
            )
            want = np.sort(np.sort(pts[tris].reshape(-1, 9), axis=1), axis=0)
            np.testing.assert_allclose(got, want, atol=1e-3)
        np.testing.assert_allclose(
            np.sort(m.points, axis=0), np.sort(pts, axis=0), atol=1e-3
        )
        # normalized uint8 colours, each on the point it was encoded with
        src = [int(np.argmin(((pts - p) ** 2).sum(axis=1))) for p in m.points]
        np.testing.assert_allclose(
            m.point_data["gltf:color"] * 255.0, colors[src], atol=1e-9
        )


def test_ext_mesh_features_and_structural_metadata(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype="<f4")
    fids = np.array([0, 1, 0], dtype="<u1")
    heights = np.array([10.5, 25.0], dtype="<f4")
    norm_u8 = np.array([0, 255], dtype="<u1")
    flags = np.array([0b01], dtype="<u1")
    mats = np.array([1, 0], dtype="<u1")
    names = b"alphabeta"
    str_offs = np.array([0, 5, 9], dtype="<u4")
    vecs = np.array([[1, 2], [3, 4]], dtype="<i2")

    parts = [
        pts.tobytes(),
        fids.tobytes(),
        heights.tobytes(),
        norm_u8.tobytes(),
        flags.tobytes(),
        mats.tobytes(),
        names,
        str_offs.tobytes(),
        vecs.tobytes(),
    ]
    blob = bytearray()
    bvs = []
    for p in parts:
        while len(blob) % 4:
            blob.append(0)
        bvs.append({"buffer": 0, "byteOffset": len(blob), "byteLength": len(p)})
        blob.extend(p)

    doc = {
        "extensionsUsed": ["EXT_mesh_features", "EXT_structural_metadata"],
        "meshes": [
            {
                "primitives": [
                    {
                        "attributes": {"POSITION": 0, "_FEATURE_ID_0": 1},
                        "extensions": {
                            "EXT_mesh_features": {
                                "featureIds": [
                                    {
                                        "featureCount": 2,
                                        "label": "building",
                                        "attribute": 0,
                                        "propertyTable": 0,
                                        "nullFeatureId": 255,
                                    },
                                    {"featureCount": 3, "label": "vid"},
                                ]
                            }
                        },
                    }
                ]
            }
        ],
        "nodes": [{"mesh": 0}],
        "accessors": [
            {"bufferView": 0, "componentType": 5126, "count": 3, "type": "VEC3"},
            {"bufferView": 1, "componentType": 5121, "count": 3, "type": "SCALAR"},
        ],
        "bufferViews": bvs,
        "extensions": {
            "EXT_structural_metadata": {
                "schema": {
                    "id": "s",
                    "enums": {
                        "Mat": {
                            "valueType": "UINT8",
                            "values": [
                                {"name": "A", "value": 0},
                                {"name": "B", "value": 1},
                            ],
                        }
                    },
                    "classes": {
                        "bldg": {
                            "properties": {
                                "height": {
                                    "type": "SCALAR",
                                    "componentType": "FLOAT32",
                                },
                                "score": {
                                    "type": "SCALAR",
                                    "componentType": "UINT8",
                                    "normalized": True,
                                    "scale": 10.0,
                                    "offset": 1.0,
                                },
                                "active": {"type": "BOOLEAN"},
                                "mat": {"type": "ENUM", "enumType": "Mat"},
                                "name": {"type": "STRING"},
                                "pair": {
                                    "type": "SCALAR",
                                    "componentType": "INT16",
                                    "array": True,
                                    "count": 2,
                                },
                            }
                        }
                    },
                },
                "propertyTables": [
                    {
                        "name": "buildings",
                        "class": "bldg",
                        "count": 2,
                        "properties": {
                            "height": {"values": 2},
                            "score": {"values": 3},
                            "active": {"values": 4},
                            "mat": {"values": 5},
                            "name": {"values": 6, "stringOffsets": 7},
                            "pair": {"values": 8},
                        },
                    }
                ],
            }
        },
    }
    path = _doc_file(tmp_path, doc, [bytes(blob)])
    m = both(path)
    assert "FEATURE_ID_0" not in m.point_data
    np.testing.assert_array_equal(m.point_data["gltf:feature_id:building"], [0, 1, 0])
    np.testing.assert_array_equal(m.point_data["gltf:feature_id:vid"], [0, 1, 2])
    np.testing.assert_array_equal(
        m.field_data["gltf:feature_id:building:property_table"], [0]
    )
    np.testing.assert_array_equal(m.field_data["gltf:feature_id:building:null"], [255])
    assert m.field_data["gltf:metadata:buildings:height"].dtype == np.float32
    np.testing.assert_allclose(
        m.field_data["gltf:metadata:buildings:height"], [10.5, 25.0]
    )
    np.testing.assert_allclose(
        m.field_data["gltf:metadata:buildings:score"], [1.0, 11.0]
    )
    assert m.field_data["gltf:metadata:buildings:active"].dtype == np.bool_
    np.testing.assert_array_equal(
        m.field_data["gltf:metadata:buildings:active"], [True, False]
    )
    assert m.field_data["gltf:metadata:buildings:mat"].dtype == np.uint8
    np.testing.assert_array_equal(m.field_data["gltf:metadata:buildings:mat"], [1, 0])
    assert m.field_data["gltf:metadata:buildings:name"] == ["alpha", "beta"]
    assert m.field_data["gltf:metadata:buildings:pair"].dtype == np.int16
    np.testing.assert_array_equal(
        m.field_data["gltf:metadata:buildings:pair"], [[1, 2], [3, 4]]
    )


def test_gltf_series_writer_and_sequence_round_trip(tmp_path):
    from meshioplusplus.gltf import _gltf

    base_pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    cells = [("triangle", np.array([[0, 1, 2]], dtype=np.int64))]
    steps = []
    times = [0.0, 0.5, 2.0]
    zs = [0.0, 0.5, 1.5]
    for t, z in zip(times, zs):
        pts = base_pts.copy()
        pts[2, 2] = z
        steps.append((t, mio.Mesh(pts, cells)))

    core_path = tmp_path / "series_core.glb"
    twin_path = tmp_path / "series_twin.glb"
    mio.write_sequence(str(core_path), steps, file_format="gltf")
    with _gltf.SeriesWriter(str(twin_path)) as w:
        for t, m in steps:
            w.write(t, m)
    assert core_path.read_bytes() == twin_path.read_bytes()

    seq = list(mio.read_sequence(str(core_path)))
    assert len(seq) == 3
    for i, (t, m) in enumerate(seq):
        assert np.isclose(t, times[i], atol=1e-6)
        assert np.isclose(m.points[:, 2].max(), zs[i], atol=1e-5)
        twin_m = _gltf_read.read(str(core_path), time_step=i)
        np.testing.assert_allclose(m.points, twin_m.points, atol=1e-6)
        np.testing.assert_allclose(
            m.field_data["meshio:time"], twin_m.field_data["meshio:time"]
        )
