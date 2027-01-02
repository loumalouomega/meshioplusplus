"""What a write does with a cell type its format cannot hold."""

import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus as mio


@pytest.mark.parametrize(
    "fmt, suffix, cell_type, nodes",
    [
        ("vtu", ".vtu", "pyramid14", 14),
        ("vtk", ".vtk", "pyramid14", 14),
        ("xdmf", ".xdmf", "hexa_prism", 12),
        ("abaqus", ".inp", "hexahedron125", 125),
        ("med", ".med", "hexa_prism", 12),
    ],
)
def test_the_error_names_the_format_and_the_type(
    tmp_path, fmt, suffix, cell_type, nodes
):
    if fmt == "med":
        pytest.importorskip("h5py")
    points = np.random.default_rng(1).random((nodes, 3))
    mesh = mio.Mesh(points, [(cell_type, np.arange(nodes).reshape(1, nodes))])
    with pytest.raises(mio.WriteError, match=f"'{fmt}'.*'{cell_type}'"):
        mio.write(tmp_path / f"a{suffix}", mesh, file_format=fmt)


def test_quadratic_pyramids_reach_mfem_by_their_corners(tmp_path):
    points = np.random.default_rng(1).random((13, 3))
    mesh = mio.Mesh(points, [("pyramid13", np.arange(13).reshape(1, 13))])
    mio.write(tmp_path / "a.mesh", mesh, file_format="mfem")
    back = mio.read(tmp_path / "a.mesh", file_format="mfem")
    assert [c.type for c in back.cells] == ["pyramid"]
    np.testing.assert_allclose(back.points, points[:5])


def test_the_command_line_runs_as_a_module():
    out = subprocess.run(
        [sys.executable, "-m", "meshioplusplus", "--version"],
        capture_output=True,
        text=True,
        errors="replace",  # the copyright line is not ASCII, a C locale is
        check=True,
    ).stdout
    assert "meshio" in out
