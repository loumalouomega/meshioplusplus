"""Smoke test of the meshioplusplus-manifold add-on wheel installed beside the
base wheel (wheels.yml's CIBW_TEST_COMMAND; standalone, no pytest): the add-on
registers its boolean provider with the base wheel's shared core, and
``mesh_boolean``'s three operations satisfy the volume identities on two
overlapping spheres."""

from importlib import metadata

import numpy as np

import meshioplusplus as mp

# _core first, as in the other add-ons' smoke tests: on macOS the add-on leaves the
# core's symbols to a flat-namespace lookup, so the core must already be loaded
# when the add-on is imported (importing meshioplusplus alone loads it lazily).
from meshioplusplus import _core, _plugins  # noqa: F401

assert "manifold" in _plugins.load_plugins(), _plugins.plugin_errors()
assert mp.has_boolean_provider(), "the add-on registered no boolean provider"

a = mp.icosa_sphere()
b = mp.Mesh(a.points + np.array([0.5, 0.0, 0.0]), a.cells)
vol = {}
for op in ("union", "difference", "intersection"):
    out, report = mp.mesh_boolean(a, b, op, return_report=True)
    assert report["backend"] == "manifold", report
    vol[op] = mp.mass_properties(out)["total"]["measure"]
va = mp.mass_properties(a)["total"]["measure"]
assert abs(vol["union"] - (2 * va - vol["intersection"])) < 1e-9 * va, vol
assert abs(vol["difference"] - (va - vol["intersection"])) < 1e-9 * va, vol
print("Manifold wheel smoke OK:", vol)

_files = {str(f) for f in metadata.files("meshioplusplus-manifold")}
assert any(f.endswith("LICENSE-MANIFOLD") for f in _files), sorted(_files)

from wheel_elf_check import check_dist_elfs  # noqa: E402

check_dist_elfs("meshioplusplus-manifold")
