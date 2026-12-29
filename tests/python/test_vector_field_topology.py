"""Critical points of a vector field and their separatrices (roadmap 15.9)."""

import json

import numpy as np
import pytest

import meshioplusplus as mp
from meshioplusplus import _core
from meshioplusplus._vector_field_topology import VECTOR_FIELD_POINT_TYPES as TYPES

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "vector_field_topology"), reason="needs the C++ core"
)


def _points(skeleton):
    types = skeleton.point_data["vf:type"]
    n = int((types >= 0).sum())
    return skeleton.points[:n], [TYPES[t] for t in types[:n]]


@pytest.mark.parametrize(
    "matrix, kind",
    [
        ([[-1, 0], [0, -2]], "attracting_node"),
        ([[1, 0], [0, 2]], "repelling_node"),
        ([[-0.5, -2], [2, -0.5]], "attracting_focus"),
        ([[0.5, -2], [2, 0.5]], "repelling_focus"),
        ([[1, 0], [0, -1]], "saddle"),
        ([[0, -1], [1, 0]], "center"),
    ],
)
@pytest.mark.parametrize("simplices", [True, False])
@pytest.mark.parametrize("zero", [(0.5, 0.5), (0.43, 0.61)])
def test_linear_fields_classify_once(matrix, kind, simplices, zero):
    mesh = mp.rectangle(dims=(4, 4))  # (0.5, 0.5) is a vertex
    if simplices:
        mesh = mp.convert_cells(mesh, mode="simplexify")
    mesh.point_data["U"] = (mesh.points[:, :2] - zero) @ np.array(matrix, float).T
    out, report = mp.vector_field_topology(mesh, "U", return_report=True)
    points, kinds = _points(out)
    assert kinds == [kind]
    np.testing.assert_allclose(points[0, :2], zero, atol=1e-12)
    plural = kind.replace("focus", "foci") if "focus" in kind else kind + "s"
    assert report["num_" + plural] == 1
    want = np.sort_complex(np.linalg.eigvals(np.array(matrix, float)))
    got = out.point_data["vf:eigenvalues_real"][0] + 1j * (
        out.point_data["vf:eigenvalues_imag"][0]
    )
    np.testing.assert_allclose(np.sort_complex(got.round(9)), want, atol=1e-8)
    assert report["num_separatrices"] == (4 if kind == "saddle" else 0)


def _gyre(n):
    """The double gyre at rest: u = curl of sin(pi x) sin(pi y) on [0, 2] x [0, 1]."""
    mesh = mp.convert_cells(
        mp.rectangle(dims=(2 * n, n), size=(2, 1)), mode="simplexify"
    )
    x, y = np.pi * mesh.points[:, 0], np.pi * mesh.points[:, 1]
    mesh.point_data["U"] = np.column_stack(
        [-np.sin(x) * np.cos(y), np.cos(x) * np.sin(y)]
    )
    return mesh


def test_double_gyre():
    out, report = mp.vector_field_topology(_gyre(33), "U", return_report=True)
    points, kinds = _points(out)
    order = np.lexsort(points[:, :2].round(6).T)
    points, kinds = points[order], [kinds[k] for k in order]
    assert kinds == ["saddle"] * 3 + ["center"] * 2 + ["saddle"] * 3
    want = [(0, 0), (1, 0), (2, 0), (0.5, 0.5), (1.5, 0.5), (0, 1), (1, 1), (2, 1)]
    np.testing.assert_allclose(points[:, :2], want, atol=2e-3)
    # The two saddles of the middle are joined by the line that parts the gyres.
    ends = out.cell_data["vf:end_id"][1]
    starts = out.cell_data["vf:saddle_id"][1]
    middle = {tuple(sorted(map(int, p))) for p in zip(starts, ends) if p[1] >= 0}
    ids = {k for k, p in enumerate(_points(out)[0]) if abs(p[0] - 1) < 1e-2}
    assert tuple(sorted(ids)) in middle
    line = out.points[np.unique(out.cells[1].data[starts == min(ids)])]
    assert report["num_connected"] >= 2 and len(line) > 2


def test_abc_flow():
    """The ABC flow with A = B = C = 1 on one period: eight stagnation points,
    all saddles, Dombre et al., J. Fluid Mech. 167, 1986."""
    n = 26
    mesh = mp.box(dims=(n, n, n), size=(2 * np.pi,) * 3)
    p = mesh.points + 0.17  # so that no zero lies on the box
    x, y, z = p.T
    mesh = mp.Mesh(p, mesh.cells)
    mesh.point_data["U"] = np.column_stack(
        [
            np.sin(z) + np.cos(y),
            np.sin(x) + np.cos(z),
            np.sin(y) + np.cos(x),
        ]
    )
    out, report = mp.vector_field_topology(
        mesh, "U", separatrices=False, return_report=True
    )
    points, kinds = _points(out)
    assert kinds == ["saddle"] * 8 and report["num_saddles"] == 8
    x, y, z = points.T
    residual = np.abs(
        [np.sin(z) + np.cos(y), np.sin(x) + np.cos(z), np.sin(y) + np.cos(x)]
    )
    assert residual.max() < 0.02


def test_refusals():
    mesh = _gyre(4)
    mesh.point_data["s"] = mesh.points[:, 0]
    with pytest.raises(ValueError, match="nope"):
        mp.vector_field_topology(mesh, "nope")
    with pytest.raises(ValueError, match="component"):
        mp.vector_field_topology(mesh, "s")
    with pytest.raises(ValueError):
        mp.vector_field_topology(mesh, "U", offset=-1.0)


def test_command_and_pipeline(tmp_path, capsys):
    src, dst = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mp.write(src, _gyre(9), compression=None)
    args = ["vector-field-topology", src, dst, "--array", "U", "--no-separatrices"]
    assert not mp._cli.main([*args, "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["num_centers"] == 2 and report["num_separatrices"] == 0
    doc = {
        "Version": 1,
        "Input": {"Path": src},
        "Operations": [{"Op": "VectorFieldTopology", "Array": "U"}],
        "Output": {"Path": dst},
    }
    py = mp.run_pipeline(doc)
    assert py["steps"][0]["NumCenters"] == 2 and py["steps"][0]["NumSeparatrices"] > 0
    if getattr(_core, "__has_json__", False):
        assert _core.run_pipeline_json(json.dumps(doc))["steps"][0] == py["steps"][0]
