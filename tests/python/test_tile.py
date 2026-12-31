"""3D Tiles output (``meshioplusplus.tile``, roadmap 4.22).

The pyramid itself is tested in ``tests/cpp/test_tile.cpp``; this file reads
what is on disk the way another tool would, and covers the Python and CLI
surfaces. ``3d-tiles-validator`` (npm) judges the output when it is installed:
``MESHIOPLUSPLUS_TILES_VALIDATOR`` names the directory whose ``node_modules``
holds it, and ``MESHIOPLUSPLUS_REQUIRE_TILES_VALIDATOR=1`` makes its absence a
failure (the CI job does).
"""

import importlib.util
import json
import math
import os
import pathlib
import shutil
import struct
import subprocess

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus._cli import main as cli

try:
    from meshioplusplus import _core

    _HAS_TILE = hasattr(_core, "tile")
except ImportError:
    _HAS_TILE = False

pytestmark = pytest.mark.skipif(not _HAS_TILE, reason="needs the compiled core")


def _terrain(n=24, offset=(0.0, 0.0, 0.0)):
    axis = np.linspace(0.0, 1.0, n + 1)
    x, y = (a.ravel() for a in np.meshgrid(axis, axis))
    points = np.column_stack([x, y, 0.1 * np.sin(5 * x) * np.cos(4 * y)]) + offset
    i = (np.arange(n)[:, None] * (n + 1) + np.arange(n)).ravel()
    tri = np.concatenate(
        [
            np.column_stack([i, i + 1, i + n + 2]),
            np.column_stack([i, i + n + 2, i + n + 1]),
        ]
    )
    return mp.Mesh(
        points,
        [("triangle", tri)],
        point_data={"T (K)": points[:, 0] * 2.0, "v": points.astype(np.float32)},
        cell_data={"zone": [(np.arange(len(tri)) % 3).astype(np.int32)]},
    )


def _nodes(tileset):
    todo = [tileset["root"]]
    while todo:
        node = todo.pop()
        yield node
        todo.extend(node.get("children", []))


def _glb(path):
    """The JSON and binary chunks of a ``.glb``."""
    data = pathlib.Path(path).read_bytes()
    magic, version, length = struct.unpack_from("<4sII", data)
    assert (magic, version, length) == (b"glTF", 2, len(data))
    n = struct.unpack_from("<I", data, 12)[0]
    return json.loads(data[20 : 20 + n]), data[28 + n :]


def _accessor(gltf, blob, index):
    acc = gltf["accessors"][index]
    view = gltf["bufferViews"][acc["bufferView"]]
    dtype = {5123: np.uint16, 5125: np.uint32, 5126: np.float32}[acc["componentType"]]
    width = {"SCALAR": 1, "VEC3": 3}[acc["type"]]
    out = np.frombuffer(blob, dtype, acc["count"] * width, view["byteOffset"])
    return out.reshape(-1, width) if width > 1 else out


def test_the_directory_is_a_tileset_whose_files_all_exist(tmp_path):
    report = mp.tile(_terrain(), tmp_path / "t", max_triangles=200)
    tileset = json.loads((tmp_path / "t/tileset.json").read_text())
    assert tileset["asset"]["version"] == "1.1"
    uris = [n["content"]["uri"] for n in _nodes(tileset)]
    on_disk = {
        p.relative_to(tmp_path / "t").as_posix() for p in tmp_path.rglob("*.glb")
    }
    assert len(uris) == len(set(uris)) == report["num_tiles"]
    assert set(uris) == on_disk
    assert report["num_triangles"] == 2 * 24**2
    assert report["num_levels"] >= 2
    assert report["num_oversized"] == 0
    assert report["num_bytes"] == sum(
        p.stat().st_size for p in tmp_path.rglob("*") if p.is_file()
    )
    assert report["warnings"] == []


def test_leaves_hold_the_source_and_errors_grow_towards_the_root(tmp_path):
    mesh = _terrain()
    mp.tile(mesh, tmp_path / "t", max_triangles=200)
    tileset = json.loads((tmp_path / "t/tileset.json").read_text())
    centre = np.array(tileset["root"]["transform"][12:15])
    corners = []
    for node in _nodes(tileset):
        gltf, blob = _glb(tmp_path / "t" / node["content"]["uri"])
        prim = gltf["meshes"][0]["primitives"][0]
        xyz = _accessor(gltf, blob, prim["attributes"]["POSITION"])
        tri = _accessor(gltf, blob, prim["indices"]).reshape(-1, 3)
        # Everything the tile draws is inside its box.
        box = np.array(node["boundingVolume"]["box"])
        centre_of_box, half = box[:3], box[[3, 7, 11]]
        assert np.all(np.abs(xyz - centre_of_box) <= half * (1 + 1e-6) + 1e-7)
        for child in node.get("children", []):
            assert child["geometricError"] <= node["geometricError"]
        if "children" not in node:
            assert node["geometricError"] == 0
            corners.append(xyz[tri] + centre)
    corners = np.concatenate(corners)
    source = mesh.points[mesh.cells[0].data]
    assert len(corners) == len(source)
    # Triangles of a height field, told apart by where they are in the plane.
    order = lambda t: t[np.lexsort(np.round(t.mean(axis=1), 5).T[:2])]  # noqa: E731
    np.testing.assert_allclose(order(corners), order(source), atol=1e-6)


def test_fields_carry_their_names_ranges_and_values(tmp_path):
    mesh = _terrain()
    mp.tile(mesh, tmp_path / "t", max_triangles=10000)
    tileset = json.loads((tmp_path / "t/tileset.json").read_text())
    point = tileset["schema"]["classes"]["point"]["properties"]
    names = {p["name"]: key for key, p in point.items()}
    assert set(names) == {"T (K)", "v"}
    stats = tileset["statistics"]["classes"]["point"]["properties"]
    assert stats[names["T (K)"]]["min"] == 0
    assert stats[names["T (K)"]]["max"] == 2
    speed = np.linalg.norm(mesh.point_data["v"], axis=1).max()
    assert math.isclose(
        stats[names["v"]]["extras"]["magnitude"][1], speed, rel_tol=1e-6
    )

    gltf, blob = _glb(tmp_path / "t/tiles/0/0_0_0.glb")
    prim = gltf["meshes"][0]["primitives"][0]
    meta = gltf["extensions"]["EXT_structural_metadata"]
    attribute = meta["propertyAttributes"][0]["properties"][names["T (K)"]]["attribute"]
    xyz = _accessor(gltf, blob, prim["attributes"]["POSITION"])
    values = _accessor(gltf, blob, prim["attributes"][attribute])
    centre = tileset["root"]["transform"][12]
    np.testing.assert_allclose(values, 2 * (xyz[:, 0] + centre), atol=1e-6)


def test_regions_become_an_enumeration(tmp_path):
    mesh = _terrain()
    n = len(mesh.cells[0].data)
    mesh.cell_sets = {
        "left side": [np.arange(n // 2)],
        "empty": [np.arange(0)],
        "right": [np.arange(n // 2, n)],
    }
    mp.tile(mesh, tmp_path / "t", arrays=[])
    schema = json.loads((tmp_path / "t/tileset.json").read_text())["schema"]
    (values,) = (e["values"] for e in schema["enums"].values())
    assert {"left side", "right"} <= {v["name"] for v in values}


def test_both_gltf_readers_read_a_tile_back(tmp_path):
    from meshioplusplus.gltf import _gltf_read

    mesh = _terrain(offset=(1000.0, 2000.0, 30.0))
    mp.tile(mesh, tmp_path / "t")
    path = tmp_path / "t/tiles/0/0_0_0.glb"
    for back in (mp.read(path), _gltf_read.read(path)):
        assert sum(len(c.data) for c in back.cells) == 2 * 24**2
        size = np.ptp(mesh.points, axis=0)
        np.testing.assert_allclose(np.ptp(back.points, axis=0), size, atol=1e-6)


def test_compressed_tiles_hold_the_same_values(tmp_path):
    from meshioplusplus.gltf import _gltf_read

    mesh = _terrain(48)
    if not getattr(_core, "__has_meshopt__", False):
        with pytest.raises(Exception, match="MESHOPT"):
            mp.tile(mesh, tmp_path / "t", compression="meshopt")
        assert not (tmp_path / "t").exists()
        return
    plain = mp.tile(mesh, tmp_path / "plain", max_triangles=500)
    packed = mp.tile(
        mesh, tmp_path / "packed", max_triangles=500, compression="meshopt"
    )
    assert packed["num_tiles"] == plain["num_tiles"] > 4
    assert packed["num_bytes"] < plain["num_bytes"]
    readers = [mp.read]
    if importlib.util.find_spec("meshoptimizer"):
        readers.append(_gltf_read.read)
    for path in (tmp_path / "packed").rglob("*.glb"):
        want = mp.read(tmp_path / "plain" / path.relative_to(tmp_path / "packed"))
        for read in readers:
            got = read(path)
            np.testing.assert_array_equal(got.points, want.points)
            assert set(got.point_data) == set(want.point_data)
            for name, values in want.point_data.items():
                np.testing.assert_array_equal(got.point_data[name], values)
            np.testing.assert_array_equal(
                np.sort(got.cells[0].data, axis=1), np.sort(want.cells[0].data, axis=1)
            )
    _validate(tmp_path / "packed", tmp_path)


def test_a_volume_is_tiled_by_its_skin(tmp_path):
    cube = mp.box((4, 4, 4))
    report = mp.tile(cube, tmp_path / "t")
    assert report["num_triangles"] == 6 * 4 * 4 * 2


@pytest.mark.parametrize(
    "bad, message",
    [
        ({"max_triangles": 3}, "max_triangles"),
        ({"max_depth": 0}, "max_depth"),
        ({"scale": 0.0}, "scale"),
        ({"up_axis": "w"}, "up"),
        ({"compression": "draco"}, "compression"),
        ({"arrays": ["nope"]}, "nope"),
    ],
)
def test_bad_options_are_refused(tmp_path, bad, message):
    with pytest.raises(ValueError, match=message):
        mp.tile(_terrain(4), tmp_path / "t", **bad)
    assert not (tmp_path / "t").exists() or not any((tmp_path / "t").iterdir())


def test_only_an_earlier_tileset_is_replaced(tmp_path):
    out = tmp_path / "t"
    mp.tile(_terrain(), out, max_triangles=100)
    (out / "notes.txt").write_text("mine")
    (out / "tiles/0/extra.bin").write_bytes(b"mine too")
    with pytest.raises(ValueError, match="overwrite"):
        mp.tile(_terrain(), out)
    report = mp.tile(_terrain(), out, overwrite=True)
    assert report["num_tiles"] == len(list(out.rglob("*.glb"))) == 1
    assert (out / "notes.txt").read_text() == "mine"
    assert (out / "tiles/0/extra.bin").read_bytes() == b"mine too"


def test_the_cli_writes_the_same_tileset(tmp_path):
    mesh = _terrain()
    src = tmp_path / "in.vtu"
    mp.write(src, mesh)
    cli(["tile", str(src), str(tmp_path / "cli"), "--max-triangles", "200"])
    mp.tile(mp.read(src), tmp_path / "api", max_triangles=200)
    files = sorted(
        p.relative_to(tmp_path / "api") for p in (tmp_path / "api").rglob("*.*")
    )
    assert len(files) > 2
    for f in files:
        assert (tmp_path / "cli" / f).read_bytes() == (
            tmp_path / "api" / f
        ).read_bytes()


def _validate(directory, tmp_path):
    root = pathlib.Path(os.environ.get("MESHIOPLUSPLUS_TILES_VALIDATOR", os.getcwd()))
    script = root / "node_modules/3d-tiles-validator/build/main.js"
    if shutil.which("node") is None or not script.is_file():
        if os.environ.get("MESHIOPLUSPLUS_REQUIRE_TILES_VALIDATOR") == "1":
            pytest.fail("node or 3d-tiles-validator is missing, but required")
        pytest.skip("needs node and the 3d-tiles-validator npm package")
    report = tmp_path / "report.json"
    args = ["--tilesetFile", str(directory / "tileset.json")]
    subprocess.run(
        ["node", str(script), *args, "--reportFile", str(report)],
        check=True,
        capture_output=True,
        timeout=300,
    )
    result = json.loads(report.read_text())
    issues = json.dumps(result.get("issues", []), indent=1)[:4000]
    assert result["numErrors"] == result["numWarnings"] == 0, issues


@pytest.mark.parametrize("kind", ["surface", "volume", "bare"])
def test_the_validator_accepts_the_output(tmp_path, kind):
    options = {"max_triangles": 200}
    if kind == "surface":
        mesh = _terrain(offset=(5e5, 4e6, 100.0))
        mesh.cell_sets = {"low": [np.arange(300)], "high ground": [np.arange(700, 900)]}
    elif kind == "volume":
        mesh = mp.box((8, 8, 8))
        mesh.cell_data["layer"] = [np.arange(512) // 64]
        options.update(up_axis="y", scale=0.001)
    else:
        mesh = _terrain()
        options.update(fields=False, normals=False, up_axis="x")
    report = mp.tile(mesh, tmp_path / "t", **options)
    assert report["num_levels"] >= 2
    _validate(tmp_path / "t", tmp_path)


def test_the_validator_accepts_a_million_triangles(tmp_path):
    report = mp.tile(_terrain(708), tmp_path / "t")
    assert report["num_triangles"] > 10**6
    assert report["num_levels"] >= 3 and report["num_oversized"] == 0
    _validate(tmp_path / "t", tmp_path)
