"""Smoke test of the meshioplusplus-mmg add-on wheel installed beside the base
wheel (wheels.yml's CIBW_TEST_COMMAND; standalone, no pytest): the add-on
registers its remesher with the base wheel's shared core, ``adapt`` remeshes a
tetrahedral sphere, and ``move`` (which needs ELAS) raises naming it."""

from importlib import metadata

import numpy as np

import meshioplusplus as mp
from meshioplusplus import _core, _plugins

assert "mmg" in _plugins.load_plugins(), _plugins.plugin_errors()
assert _core.__has_mmg__ and mp.has_mmg(), "the add-on registered no remesher"
assert not mp.has_mmg_elas(), "the wheel must be built without ELAS (GPL-3.0)"

sphere = mp.tetra_sphere(radius=1.0, subdivisions=2)
adapted, report = mp.adapt(sphere, hsiz=0.4, return_report=True)
assert len(adapted.points) > 0 and len(adapted.cells) > 0, report
try:
    mp.move(sphere, np.zeros((len(sphere.points), 3)), "boundary")
except RuntimeError as exc:
    # macOS reports the core's Unsupported as RuntimeError: C++ exception types
    # do not always compare equal across two dylibs there. The message is the same.
    assert "ELAS" in str(exc), exc
else:
    raise AssertionError("move must not run without ELAS")
print("MMG wheel smoke OK:", len(adapted.points), "points")

_files = {str(f) for f in metadata.files("meshioplusplus-mmg")}
for _name in ("COPYING.LESSER", "RELINKING.md", "LICENSE"):
    assert any(f.endswith("licenses/" + _name) for f in _files), (_name, sorted(_files))

from wheel_elf_check import check_dist_elfs  # noqa: E402

check_dist_elfs("meshioplusplus-mmg")
