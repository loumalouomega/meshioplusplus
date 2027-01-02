"""``.vdb`` files meshio++ writes, opened by Blender's own OpenVDB loader.

Blender runs in a process of its own, because its ``libopenvdb`` is not the one the
provider links. It is this interpreter when that has ``bpy``, else the one
``MESHIOPLUSPLUS_BLENDER_PYTHON`` names. Blender 5 also bundles OpenVDB's Python
module, and there the voxels are counted too.
"""

import importlib.util
import json
import os
import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus as mp

_N = 24
_H = 0.125
_ORIGIN = np.array([-0.5, 0.5, 1.0])
_CENTRE = _ORIGIN + 0.5 * _N * _H

_IN_BLENDER = r"""
import glob, json, os, sys
import bpy

path, level = sys.argv[1], float(sys.argv[2])
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.object.volume_import(
    filepath=path, files=[{"name": os.path.basename(path)}], directory=os.path.dirname(path)
)
volume = bpy.context.object
volume.data.grids.load()
grid = volume.data.grids[0]
mesh = bpy.data.meshes.new("surface")
surface = bpy.data.objects.new("surface", mesh)
bpy.context.collection.objects.link(surface)
modifier = surface.modifiers.new("surface", "VOLUME_TO_MESH")
modifier.object, modifier.grid_name = volume, grid.name
modifier.threshold, modifier.resolution_mode = level, "GRID"
evaluated = surface.evaluated_get(bpy.context.evaluated_depsgraph_get())
out = {
    "name": grid.name,
    "type": grid.data_type,
    "matrix": [list(row) for row in grid.matrix_object],
    "bounds": [list(corner) for corner in volume.bound_box],
    "surface": [list(v.co) for v in evaluated.to_mesh().vertices],
}
pattern = os.path.join(os.path.dirname(bpy.__file__), "*", "python", "**", "site-packages")
sys.path += glob.glob(pattern, recursive=True)
try:
    import openvdb
except ImportError:
    pass
else:
    vdb = openvdb.readAll(path)[0][0]
    out["active"] = vdb.activeVoxelCount()
    out["class"] = str(vdb.gridClass)
    out["background"] = vdb.background
print("RESULT " + json.dumps(out))
"""


def _blender_python():
    named = os.environ.get("MESHIOPLUSPLUS_BLENDER_PYTHON")
    if named:
        return named
    return sys.executable if importlib.util.find_spec("bpy") else None


@pytest.fixture(scope="module", autouse=True)
def _needs(tmp_path_factory):
    if _blender_python() is None:
        pytest.skip("needs bpy")
    try:
        mp.write(tmp_path_factory.mktemp("vdb") / "one.vdb", mp.Mesh(*_lattice(1)))
    except NotImplementedError:
        if os.environ.get("MESHIOPLUSPLUS_REQUIRE_OPENVDB"):
            raise
        pytest.skip("needs the OpenVDB provider")


def _lattice(n):
    axis = np.arange(n + 1) * _H
    z, y, x = np.meshgrid(axis, axis, axis, indexing="ij")
    points = np.stack([x.ravel(), y.ravel(), z.ravel()], axis=1) + _ORIGIN
    node = np.arange((n + 1) ** 3).reshape(n + 1, n + 1, n + 1)
    lo, hi = slice(0, n), slice(1, n + 1)
    face = [(lo, lo), (lo, hi), (hi, hi), (hi, lo)]
    corners = [node[(layer, *at)].ravel() for layer in (lo, hi) for at in face]
    return points, [("hexahedron", np.stack(corners, axis=1))]


def _open_in_blender(path, level):
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    done = subprocess.run(
        [_blender_python(), "-c", _IN_BLENDER, str(path), str(level)],
        capture_output=True,
        text=True,
        timeout=600,
        env=env,
    )
    assert done.returncode == 0, done.stderr[-2000:]
    line = [x for x in done.stdout.splitlines() if x.startswith("RESULT ")][-1]
    return json.loads(line[len("RESULT ") :])


@pytest.mark.parametrize("kind", ["level set", "fog"])
def test_blender_reads_the_volume(tmp_path, kind):
    points, cells = _lattice(_N)
    centres = points[cells[0][1]].mean(axis=1)
    distance = np.linalg.norm(centres - _CENTRE, axis=1) - 1.0
    if kind == "level set":
        name, values, level, radius = "sdf:distance", distance, 0.0, 1.0
        active = np.abs(distance) < 3 * _H
    else:
        name, values, level, radius = "density", np.maximum(-distance, 0), 0.1, 0.9
        active = values > 0
    data = {
        name: [values.astype(np.float32)],
        "openvdb:active": [active.astype(np.uint8)],
    }
    path = tmp_path / "ball.vdb"
    mp.write(path, mp.Mesh(points, cells, cell_data=data))

    got = _open_in_blender(path, level)
    assert (got["name"], got["type"]) == (name, "FLOAT")
    # Index (0, 0, 0) is the centre of the first voxel.
    want = np.diag([_H, _H, _H, 1.0])
    want[:3, 3] = centres[0]
    np.testing.assert_allclose(got["matrix"], want, atol=1e-6)

    # One surface, and the right one: a band whose outside were 0 would have a second
    # shell at its inner edge. Blender 4 meshes a volume half a voxel off its grid,
    # so the ball is measured about its own middle.
    surface = np.array(got["surface"])
    middle = 0.5 * (surface.min(axis=0) + surface.max(axis=0))
    assert np.abs(middle - _CENTRE).max() < 0.5 * _H + 1e-3
    distances = np.linalg.norm(surface - middle, axis=1)
    assert np.abs(distances - radius).max() < 0.1 * _H

    if "active" in got:
        assert got["active"] == active.sum()
        assert got["class"] == ("level set" if kind == "level set" else "unknown")
        inactive = np.abs(distance[~active]).min()
        background = inactive if kind == "level set" else 0.0
        assert got["background"] == pytest.approx(background, rel=1e-6)
