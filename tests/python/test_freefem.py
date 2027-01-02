import os
import pathlib
import shutil
import subprocess

import numpy as np
import pytest

import meshioplusplus

from . import helpers


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.tri_mesh_2d,
        helpers.tri_mesh,
        helpers.tet_mesh,
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path,
        meshioplusplus.freefem.write,
        meshioplusplus.freefem.read,
        mesh,
        1.0e-12,
        ".msh",
    )


def test_explicit_file_format(tmp_path):
    p = tmp_path / "test.msh"
    meshioplusplus.freefem.write(p, helpers.tri_mesh_2d)
    mesh = meshioplusplus.read(p, file_format="freefem")
    assert mesh.cells[0].type == "triangle"
    assert len(mesh.cells[0].data) == 2


def _freefem(directory, script):
    """The words FreeFEM prints after ``##`` for a script."""
    program = shutil.which("FreeFem++-nw") or shutil.which("FreeFem++")
    if program is None:
        pytest.skip("needs FreeFem++ (Ubuntu: apt install freefem++ libfreefem++)")
    (directory / "run.edp").write_text(script)
    plugins = pathlib.Path("/usr/lib/freefem++")  # where Ubuntu has them
    env = dict(os.environ)
    if plugins.is_dir():
        env.setdefault("FF_LOADPATH", str(plugins))
    run = subprocess.run(
        [program, "-v", "0", "-ne", "run.edp"],
        cwd=directory,
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert run.returncode == 0, run.stdout[-2000:]
    line = next(r for r in run.stdout.splitlines() if r.startswith("##"))
    return [float(word) for word in line[2:].split()]


def _writers():
    return {
        "core": meshioplusplus._core.freefem_write,
        "python": meshioplusplus.freefem._freefem.write,
    }


@pytest.mark.parametrize("engine", ["core", "python"])
def test_freefem_reads_a_plane_mesh(tmp_path, engine):
    """Areas, labels and boundary lengths as FreeFEM has them, and the mesh it saves."""
    points = np.array([[0, 0], [2, 0], [2, 1], [0, 1], [1 / 3, 1 / 7]])
    mesh = meshioplusplus.Mesh(
        points,
        [
            ("triangle", [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]),
            ("line", [[0, 1], [1, 2], [2, 3], [3, 0]]),
        ],
        point_data={"freefem:ref": np.array([7, 8, 9, 1, 0])},
        cell_data={"freefem:ref": [np.full(4, 3), np.array([10, 20, 30, 40])]},
    )
    _writers()[engine](str(tmp_path / "a.msh"), mesh)
    words = _freefem(
        tmp_path,
        'mesh T = readmesh("a.msh"); cout.precision(17);\n'
        'cout << "## " << T.nv << " " << T.nt << " " << T.area << " " << T(4).x\n'
        '     << " " << T[2].region << " " << int1d(T, 20)(1.) << " "\n'
        '     << int1d(T, 30)(1.) << " " << T(1).label << endl;\n'
        'savemesh(T, "b.msh");\n',
    )
    np.testing.assert_allclose(words, [5, 4, 2, 1 / 3, 3, 1, 2, 8])
    for read in (
        meshioplusplus._core.freefem_read,
        meshioplusplus.freefem._freefem.read,
    ):
        back = read(str(tmp_path / "b.msh"))
        np.testing.assert_allclose(back.points, points, atol=1e-11)
        np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
        labels = back.cell_data["freefem:ref"][1]
        assert sorted(labels) == [10, 20, 30, 40]


@pytest.mark.parametrize("engine", ["core", "python"])
def test_freefem_reads_a_solid_mesh(tmp_path, engine):
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3], [1, 2, 3.1]])
    mesh = meshioplusplus.Mesh(
        points,
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4]]), ("triangle", [[0, 2, 1], [0, 1, 3]])],
        cell_data={"freefem:ref": [np.array([5, 6]), np.array([11, 12])]},
    )
    _writers()[engine](str(tmp_path / "a.msh"), mesh)
    words = _freefem(
        tmp_path,
        'load "msh3"\nmesh3 T = readmesh3("a.msh"); cout.precision(17);\n'
        'cout << "## " << T.nv << " " << T.nt << " " << T.nbe << " " << T.measure\n'
        '     << " " << T[1].region << " " << int2d(T, 11)(1.) << " "\n'
        "     << int2d(T, 12)(1.) << endl;\n",
    )
    tets = points[mesh.cells[0].data]
    volume = np.linalg.det(tets[:, 1:] - tets[:, :1]).sum() / 6
    np.testing.assert_allclose(words, [5, 2, 2, volume, 6, 1, 1.5])
