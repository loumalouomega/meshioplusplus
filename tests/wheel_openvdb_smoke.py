"""Smoke test of the meshioplusplus-openvdb add-on wheel installed beside the
base wheel (wheels.yml's CIBW_TEST_COMMAND; standalone, no pytest): the add-on
registers the ``.vdb`` provider with the base wheel's shared core, and a sampled
signed distance and a vector field come back from a file with their voxels,
positions and values."""

import os
import tempfile
from importlib import metadata

import numpy as np

import meshioplusplus as mp

# _core first, as in the other add-ons' smoke tests: on macOS the add-on leaves the
# core's symbols to a flat-namespace lookup, so the core must already be loaded
# when the add-on is imported (importing meshioplusplus alone loads it lazily).
from meshioplusplus import _core, _plugins  # noqa: F401

assert "openvdb" in _plugins.load_plugins(), _plugins.plugin_errors()

n, h = 24, 0.125
axis = np.arange(n + 1) * h - 1.5
points = np.array([[x, y, z] for z in axis for y in axis for x in axis])
node = np.arange((n + 1) ** 3).reshape(n + 1, n + 1, n + 1)
lo, hi = slice(0, n), slice(1, n + 1)
corners = [node[lo, lo, lo], node[lo, lo, hi], node[lo, hi, hi], node[lo, hi, lo]]
corners += [node[hi, lo, lo], node[hi, lo, hi], node[hi, hi, hi], node[hi, hi, lo]]
cells = np.stack([c.ravel() for c in corners], axis=1)
centres = points[cells].mean(axis=1)
distance = (np.linalg.norm(centres, axis=1) - 1.0).astype(np.float32)
mesh = mp.Mesh(
    points,
    [("hexahedron", cells)],
    cell_data={
        "sdf:distance": [distance],
        "v": [centres.astype(np.float32)],
        # The narrow band a level set stores.
        "openvdb:active": [(np.abs(distance) < 3 * h).astype(np.uint8)],
    },
)

with tempfile.TemporaryDirectory() as directory:
    path = os.path.join(directory, "ball.vdb")
    mp.write(path, mesh)
    back = mp.read(path)

got = back.points[back.cells[0].data].mean(axis=1)
active = back.cell_data["openvdb:active"][0].astype(bool)
band = np.abs(distance) < 3 * h
assert active.sum() == band.sum(), (active.sum(), band.sum())
key = {tuple(np.round(c / h).astype(int)): i for i, c in enumerate(centres - h / 2)}
rows = [key[tuple(np.round(c / h).astype(int))] for c in got[active] - h / 2]
assert sorted(rows) == list(np.flatnonzero(band))
np.testing.assert_allclose(
    back.cell_data["sdf:distance"][0][active], distance[rows], rtol=1e-6
)
np.testing.assert_allclose(back.cell_data["v"][0][active], centres[rows], atol=1e-6)
print("OpenVDB wheel smoke OK:", int(active.sum()), "active voxels")

_files = {str(f) for f in metadata.files("meshioplusplus-openvdb")}
assert any(f.endswith("LICENSE-OPENVDB") for f in _files), sorted(_files)

from wheel_elf_check import check_dist_elfs  # noqa: E402

check_dist_elfs("meshioplusplus-openvdb")
