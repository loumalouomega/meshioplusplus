"""sweep_path and loft (roadmap 16.2) through the Python API, the CLIs' verbs and
the pipeline. tests/cpp/test_sweep_path.cpp pins the geometry."""

import json
import math

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli._main import main

_core = pytest.importorskip("meshioplusplus._core")


def _profile(size=0.4):
    half = size / 2
    return mio.rectangle(dims=(2, 2), size=(size, size), origin=(-half, -half, 0.0))


def _ring(n, radius, z):
    t = 2 * math.pi * np.arange(n) / n
    points = np.column_stack([radius * np.cos(t), radius * np.sin(t), np.full(n, z)])
    lines = np.column_stack([np.arange(n), (np.arange(n) + 1) % n])
    return mio.Mesh(points, [("line", lines)])


def _arc(n=16):
    t = np.linspace(0.0, math.pi / 2, n + 1)
    return np.column_stack([2 - 2 * np.cos(t), 0 * t, 2 * np.sin(t)])


def test_a_straight_rail_is_extrude():
    out, report = mio.sweep_path(
        _profile(), [[0, 0, 0], [0, 0, 1], [0, 0, 2]], return_report=True
    )
    want = mio.extrude(_profile(), (0, 0, 2), num_layers=2)
    np.testing.assert_allclose(out.points, want.points, atol=1e-14)
    np.testing.assert_array_equal(out.cells[0].data, want.cells[0].data)
    assert report["num_layers"] == 2 and report["num_hexahedra"] == 8
    assert report["length"] == pytest.approx(2.0)
    assert report["warnings"] == [] and "num_warnings" not in report


def test_a_bend_keeps_its_section_and_a_mesh_rail_is_the_same():
    points = _arc()
    out, report = mio.sweep_path(
        _profile(), points, record_layers=True, return_report=True
    )
    volume = np.sum(mio.compute_quality(out)["cell_arrays"]["quality:volume"][0])
    assert volume == pytest.approx(0.16 * math.pi, rel=5e-3)
    assert report["num_folded"] == 0 and report["min_scaled_jacobian"] > 0.9
    assert out.cell_data["sweep_path:layer"][0].max() == 16
    rail = mio.Mesh(points, [("line", [[i, i + 1] for i in range(16)])])
    np.testing.assert_array_equal(mio.sweep_path(_profile(), rail).points, out.points)


def test_folds_are_refused_or_counted():
    points = 0.05 * _arc(4)
    with pytest.raises(ValueError, match="layer"):
        mio.sweep_path(_profile(), points)
    _, report = mio.sweep_path(
        _profile(), points, allow_folded=True, return_report=True
    )
    assert report["num_folded"] > 0


@pytest.mark.parametrize(
    "rail, options",
    [
        ([[0, 0, 0]], {}),
        ([[0, 0], [1, 1]], {}),
        ([[0, 0, 0], [0, 0, 1]], {"scale_end": 0.0}),
        ([[0, 0, 0], [0, 0, 1]], {"subdivisions": 1.5}),
        ([[0, 0, 0], [0, 0, 1]], {"up": (0, 1)}),
    ],
)
def test_bad_rails_and_options(rail, options):
    with pytest.raises(ValueError, match="sweep_path"):
        mio.sweep_path(_profile(), rail, **options)


def test_loft_through_rings_closes_the_ends():
    rings = [_ring(24, r, z) for r, z in ((1.0, 0.0), (0.7, 1.0), (1.0, 2.0))]
    out, report = mio.loft(
        rings, subdivisions_per_span=3, record_layers=True, return_report=True
    )
    assert report["num_layers"] == 6 and report["num_quads"] == 144
    assert report["num_cap_triangles"] == 44
    assert mio.surface_watertight_check(out)["watertight"]
    open_tube = mio.loft(rings, cap_ends=False, interpolation="linear")
    assert [c.type for c in open_tube.cells] == ["quad"]
    with pytest.raises(ValueError, match="interpolation"):
        mio.loft(rings, interpolation="cubic")
    with pytest.raises(ValueError, match="loft"):
        mio.loft([rings[0], _ring(12, 1.0, 1.0)])


def test_the_verbs(tmp_path, capsys):
    a, b, rail, out = (str(tmp_path / f"{n}.vtu") for n in "abro")
    _profile().write(a)
    top = _profile()
    top.points = top.points + [0, 0, 1.0]
    top.write(b)
    mio.Mesh(_arc(), [("line", [[i, i + 1] for i in range(16)])]).write(rail)
    assert not main(["sweep-path", a, out, "--rail", rail, "--json"])
    assert json.loads(capsys.readouterr().out)["num_hexahedra"] == 64
    assert not main(["sweep-path", a, out, "--points", "0,0,0;0,0,1", "--twist", "90"])
    assert "4 cells in 1 layers" in capsys.readouterr().out
    assert not main(["loft", a, b, out, "--subdivisions-per-span", "2", "--json"])
    assert json.loads(capsys.readouterr().out)["num_layers"] == 2
    assert mio.read(out).cells[0].type == "hexahedron"


def test_the_pipeline_step(tmp_path):
    src, out = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    _profile().write(src, compression=None)
    step = {"Op": "SweepPath", "RailPoints": [0, 0, 0, 0, 0, 1], "Subdivisions": 3}
    spec = {"Input": {"Path": src}, "Operations": [step], "Output": {"Path": out}}
    mio.run_pipeline(spec)
    assert len(mio.read(out).cells[0].data) == 16
    _core.run_pipeline_json(json.dumps(spec))
    assert len(mio.read(out).cells[0].data) == 16
