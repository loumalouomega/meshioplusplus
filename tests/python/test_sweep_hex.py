"""sweep_hex (roadmap 16.3) through the Python API and the CLI verb.
tests/cpp/test_sweep_hex.cpp pins the geometry."""

import json

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli._main import main

_core = pytest.importorskip("meshioplusplus._core")


def _skin(layers=4):
    """The skin of a box, its caps named, the upper one moved into a bump."""
    skin = mio.extract_surface(mio.box(dims=(5, 5, layers), size=(1.0, 1.0, 2.0)))
    skin.regions = []
    centre = skin.points[skin.cells[0].data].mean(axis=1)
    skin.cell_sets["source"] = [np.flatnonzero(centre[:, 2] < 1e-9)]
    skin.cell_sets["target"] = [np.flatnonzero(centre[:, 2] > 2 - 1e-9)]
    p = skin.points.copy()
    top = p[:, 2] > 2 - 1e-9
    x, y = p[top, 0], p[top, 1]
    p[top, 2] += 1.6 * x * (1 - x) * y * (1 - y)
    skin.points = p
    return skin


def test_a_bumped_box_fills():
    out, report = mio.sweep_hex(_skin(), record_layers=True, return_report=True)
    assert [c.type for c in out.cells] == ["hexahedron"]
    assert report["num_hexahedra"] == 100 and report["num_layers"] == 4
    assert report["num_loops"] == 1 and report["num_inverted"] == 0
    assert report["target_copied"] is False and report["min_scaled_jacobian"] > 0.5
    assert sorted(np.unique(out.cell_data["sweep_hex:layer"][0])) == [1, 2, 3, 4]
    assert (
        mio.check_conformity(out, return_report=True)[1]["num_non_manifold_facets"] == 0
    )
    copied, report = mio.sweep_hex(_skin(), copy_target=True, return_report=True)
    assert report["target_copied"] is True
    np.testing.assert_allclose(
        np.ptp(copied.points, axis=0), np.ptp(out.points, axis=0), rtol=1e-2
    )


def test_refusals():
    with pytest.raises(ValueError, match="nowhere"):
        mio.sweep_hex(_skin(), source="nowhere")
    with pytest.raises(ValueError, match="sweep_hex"):
        mio.sweep_hex(_skin(), max_cells=10)
    triangles = mio.convert_cells(_skin(), "simplexify")
    with pytest.raises(ValueError, match="sweep_hex"):
        mio.sweep_hex(triangles)


def test_the_verb(tmp_path, capsys):
    src, out = str(tmp_path / "a.xdmf"), str(tmp_path / "b.vtu")
    skin = _skin()
    skin.write(src)
    if "source" not in mio.read(src).cell_sets:
        src = str(tmp_path / "a.inp")
        skin.write(src)
    assert not main(["sweep-hex", src, out, "--json"])
    assert json.loads(capsys.readouterr().out)["num_hexahedra"] == 100
