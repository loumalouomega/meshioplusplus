"""pillow_hex (roadmap 16.4.2) through the Python API and the CLI verb.
tests/cpp/test_pillow_hex.cpp pins the geometry."""

import json

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli._main import main

_core = pytest.importorskip("meshioplusplus._core")


def test_the_whole_skin():
    box = mio.box(dims=(3, 3, 3))
    out, report = mio.pillow_hex(box, record_layer=True, return_report=True)
    assert report["num_pillows"] == 54 and report["num_new_points"] == 56
    assert report["num_multi_face_before"] == 20 and report["num_multi_face_after"] == 0
    assert report["min_scaled_jacobian_after"] > 0
    layer = np.concatenate(out.cell_data["pillow:layer"])
    assert layer.sum() == 54 and len(layer) == 81
    assert (
        mio.check_conformity(out, return_report=True)[1]["num_non_manifold_facets"] == 0
    )
    np.testing.assert_allclose(np.ptp(out.points, axis=0), 1.0)


def test_a_side_region_and_refusals():
    box = mio.box(dims=(3, 3, 3))
    _, report = mio.pillow_hex(box, region="zmin", return_report=True)
    assert report["num_pillows"] == 9
    with pytest.raises(ValueError, match="nowhere"):
        mio.pillow_hex(box, region="nowhere")
    with pytest.raises(ValueError, match="thickness"):
        mio.pillow_hex(box, thickness=0.6)
    with pytest.raises(ValueError, match="pillow_hex"):
        mio.pillow_hex(mio.box(dims=(2, 2, 2), cell_type="tetra"))


def test_the_verb(tmp_path, capsys):
    src, out = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mio.box(dims=(2, 2, 2)).write(src)
    assert not main(["pillow-hex", src, out, "--iterations", "0", "--json"])
    assert json.loads(capsys.readouterr().out)["num_pillows"] == 24
