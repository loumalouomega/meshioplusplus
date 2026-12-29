"""check_curved_jacobian and untangle_curved (roadmap 16.1) through the Python
API, the CLI verbs and the pipeline; tests/cpp/test_untangle_curved.cpp pins the
proof and the solver. The solvers' readers take the result where they are
installed."""

import json

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._cli._main import main

_core = pytest.importorskip("meshioplusplus._core")


def _folded(cell_type="tetra", complete=False, amount=0.35):
    """A quadratic box whose inner mid-edge nodes are thrown about."""
    mesh = mio.box(dims=(2, 2, 2), cell_type=cell_type, order=2, complete=complete)
    corners = {"tetra": 4, "hexahedron": 8, "wedge": 6}[cell_type]
    middle = np.unique(mesh.cells[0].data[:, corners:])
    p = mesh.points.copy()
    inner = middle[np.all((p[middle] > 1e-9) & (p[middle] < 1 - 1e-9), axis=1)]
    rng = np.random.default_rng(3)
    p[inner] += rng.uniform(-amount, amount, (len(inner), 3))
    mesh.points = p
    return mesh


@pytest.mark.parametrize(
    "cell_type, complete",
    [("tetra", False), ("hexahedron", False), ("hexahedron", True), ("wedge", True)],
)
def test_folded_cells_are_proved_and_mended(cell_type, complete):
    mesh = _folded(cell_type, complete)
    checked, before = mio.check_curved_jacobian(mesh, return_report=True)
    assert before["num_invalid"] > 0 and before["min_scaled"] < 0
    status = checked.cell_data["curved:status"][0]
    assert (status == -1).sum() == before["num_invalid"]
    assert status[before["worst_cell"]] == -1
    out, report = mio.untangle_curved(mesh, return_report=True)
    assert report["num_invalid_before"] == before["num_invalid"]
    assert report["num_invalid_after"] == 0 and report["min_scaled_after"] > 0
    _, after = mio.check_curved_jacobian(out, return_report=True)
    assert after["num_valid"] == after["num_checked"] == len(status)
    skin = np.any((mesh.points == 0) | (mesh.points == 1), axis=1)
    np.testing.assert_array_equal(out.points[skin], mesh.points[skin])


def test_the_bound_is_below_every_sample():
    out, report = mio.check_curved_jacobian(_folded(), tighten=True, return_report=True)
    bound = out.cell_data["curved:bound"][0]
    assert np.all(bound <= out.cell_data["curved:sampled"][0])
    assert report["min_bound"] == bound.min()
    bare = mio.check_curved_jacobian(_folded(), attach=False)
    assert "curved:bound" not in bare.cell_data


def test_frozen_points_stay_and_bad_options_raise():
    mesh = _folded()
    frozen = np.zeros(len(mesh.points), dtype=bool)
    frozen[::3] = True
    out = mio.untangle_curved(mesh, frozen=frozen)
    np.testing.assert_array_equal(out.points[frozen], mesh.points[frozen])
    with pytest.raises(ValueError, match="frozen"):
        mio.untangle_curved(mesh, frozen=[True])
    with pytest.raises(ValueError, match="target"):
        mio.untangle_curved(mesh, target=1.0)
    with pytest.raises(ValueError, match="check_curved_jacobian"):
        mio.check_curved_jacobian(mesh, max_parts=0)


def test_the_verbs_and_the_pipeline_steps(tmp_path, capsys):
    src, out = str(tmp_path / "a.vtu"), str(tmp_path / "b.vtu")
    mesh = _folded()
    mesh.point_data["keep"] = np.zeros(len(mesh.points))
    mesh.write(src)
    assert not main(["check-curved-jacobian", src, out, "--json"])
    assert json.loads(capsys.readouterr().out)["num_invalid"] > 0
    assert not main(["untangle-curved", src, out, "--frozen", "keep", "--json"])
    assert json.loads(capsys.readouterr().out)["num_invalid_after"] == 0
    mio.run_pipeline(
        {
            "Input": {"Path": src},
            "Operations": [{"Op": "UntangleCurved"}, {"Op": "CheckCurvedJacobian"}],
            "Output": {"Path": out},
        }
    )
    assert np.all(mio.read(out).cell_data["curved:status"][0] == 1)


@pytest.mark.parametrize("cell_type", ["tetra", "hexahedron"])
def test_mfem_reads_the_result_with_positive_jacobians(tmp_path, cell_type):
    mfem = pytest.importorskip("mfem.ser")
    path = str(tmp_path / "a.mesh")
    mio.untangle_curved(_folded(cell_type, cell_type == "hexahedron")).write(
        path, file_format="mfem"
    )
    mesh = mfem.Mesh(path, 1, 0)
    for e in range(mesh.GetNE()):
        t = mesh.GetElementTransformation(e)
        rule = mfem.IntRules.Get(mesh.GetElementBaseGeometry(e), 8)
        for q in range(rule.GetNPoints()):
            t.SetIntPoint(rule.IntPoint(q))
            assert t.Weight() > 0


@pytest.mark.parametrize("cell_type", ["tetra", "hexahedron"])
def test_pyfr_imports_the_result(tmp_path, cell_type):
    pytest.importorskip("pyfr")
    import subprocess
    import sys

    path, pyfrm = str(tmp_path / "a.msh"), str(tmp_path / "a.pyfrm")
    mesh = mio.untangle_curved(_folded(cell_type, cell_type == "hexahedron"))
    _with_named_boundary(mesh).write(path, file_format="gmsh22", binary=False)
    done = subprocess.run(
        [sys.executable, "-m", "pyfr", "import", path, pyfrm],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr


def _with_named_boundary(mesh):
    """The volume cells and their skin, tagged as Gmsh's physical groups."""
    skin = mio.extract_surface(mesh)
    faces = skin.cells[0]
    lookup = {tuple(p): i for i, p in enumerate(mesh.points)}
    ids = np.array([lookup[tuple(p)] for p in skin.points])
    n, m = len(mesh.cells[0].data), len(faces.data)
    tags = [np.full(n, 1), np.full(m, 2)]
    return mio.Mesh(
        mesh.points,
        [mesh.cells[0], (faces.type, ids[faces.data])],
        cell_data={"gmsh:physical": tags, "gmsh:geometrical": tags},
        field_data={"fluid": np.array([1, 3]), "wall": np.array([2, 2])},
    )
