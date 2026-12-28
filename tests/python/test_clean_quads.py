"""clean_quads (roadmap 16.4.1) through the Python API, the CLI verb and the
pipeline. tests/cpp/test_clean_quads.cpp pins the moves."""

import json

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli._main import main

_core = pytest.importorskip("meshioplusplus._core")


def _doublet():
    """A 3 x 3 grid whose middle quad is split in two at its centre."""
    mesh = mio.rectangle(dims=(3, 3), size=(3.0, 3.0))
    quads = mesh.cells[0].data
    a, b, c, d = quads[4]
    points = np.vstack([mesh.points, mesh.points[[a, b, c, d]].mean(axis=0)])
    e = len(points) - 1
    quads = np.vstack([np.delete(quads, 4, axis=0), [[a, b, c, e], [a, e, c, d]]])
    return mio.Mesh(points, [("quad", quads)])


def test_a_doublet_is_merged():
    out, report = mio.clean_quads(_doublet(), return_report=True)
    assert len(out.cells[0].data) == 9 and len(out.points) == 16
    assert report["num_doublets"] == 1 and report["num_doublets_left"] == 0
    assert report["num_irregular_after"] == 0 and report["min_quality_after"] == 1.0
    kept = mio.clean_quads(_doublet(), doublets=False, valence=False)
    assert len(kept.cells[0].data) == 10


def test_refusals():
    with pytest.raises(ValueError, match="clean_quads"):
        mio.clean_quads(mio.rectangle(dims=(2, 2), cell_type="triangle"))
    with pytest.raises(ValueError, match="clean_quads"):
        mio.clean_quads(_doublet(), min_quality=1.0)


def test_the_verb_and_the_pipeline_step(tmp_path, capsys):
    src, out = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    _doublet().write(src)
    assert not main(["clean-quads", src, out, "--json"])
    assert json.loads(capsys.readouterr().out)["num_doublets"] == 1
    assert not main(["clean-quads", src, out, "--no-doublets", "--no-valence"])
    assert len(mio.read(out).cells[0].data) == 10
    mio.run_pipeline(
        {
            "Input": {"Path": src},
            "Operations": [{"Op": "CleanQuads"}],
            "Output": {"Path": out},
        }
    )
    assert len(mio.read(out).cells[0].data) == 9
