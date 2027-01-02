"""OpenFOAM's own programs on cases ``openfoam.write`` wrote.

``checkMesh``, ``foamToVTK`` (which reads every field) and, for a decomposed case,
``checkMesh -parallel`` and the reconstruction of the mesh and the fields. Set
``MESHIOPLUSPLUS_OPENFOAM_IMAGE`` to a container image with OpenFOAM in it (the weekly workflow runs
``opencfd/openfoam-default:2412`` and ``openfoam/openfoam11-paraview510:11`` through
``docker``), or to ``local`` to use the programs on the ``PATH``; without it the module
is skipped.
"""

import os
import subprocess

import numpy as np
import pytest

import meshioplusplus

IMAGE = os.environ.get("MESHIOPLUSPLUS_OPENFOAM_IMAGE", "")
pytestmark = pytest.mark.skipif(not IMAGE, reason="MESHIOPLUSPLUS_OPENFOAM_IMAGE")

_SYSTEM = {
    "controlDict": "application none; startFrom startTime; startTime 0; "
    "stopAt endTime; endTime 0; deltaT 1; writeControl timeStep; writeInterval 1;",
    "fvSchemes": "ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} "
    "interpolationSchemes {} snGradSchemes {}",
    "fvSolution": "solvers {}",
    "decomposeParDict": "numberOfSubdomains 2; method simple; "
    "coeffs { n (2 1 1); } simpleCoeffs { n (2 1 1); }",
}

_SCRIPT = r"""
for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc; do
    [ -f "$rc" ] && . "$rc"
done
cp -r . /tmp/cases && cd /tmp/cases
step() { name=$1; shift; "$@" > log.$name 2>&1; echo "$case $name $?"; }
for case in *; do
    cd "$case"
    if [ -d processor0 ]; then
        step parallel mpirun --oversubscribe -np 2 checkMesh -parallel -allTopology
        # one program reconstructs both in the Foundation's, two in OpenCFD's
        step mesh reconstructParMesh -constant
        step fields reconstructPar -withZero
    fi
    step check checkMesh -allTopology
    step vtk foamToVTK
    grep -l "Mesh OK" log.check >/dev/null && echo "$case ok 0"
    grep -h -A6 "FATAL\|\*\*\*" log.* | sed 's/^/# /'
    cd ..
done
"""


def _hexahedra():
    mesh = meshioplusplus.box((3, 2, 2))
    region = meshioplusplus.Region
    mesh.regions = [
        region("core", "cell", [0, 1, 5]),
        region("corner", "point", [0, 4]),
        # the same internal face from both sides: a flipped entry of its zone
        region("sheet", "side", [[1, 1], [2, 0], [0, 2]]),
        region("empty", "cell", np.empty(0, dtype=np.int64)),
        region("set:lower", "cell", list(range(6))),
        region("set:rim", "point", [0, 1, 2]),
        region("set:skin", "side", [[0, 0], [3, 0]]),
    ]
    return mesh


def _patched():
    """A plate one cell thick with an empty, two symmetry and a wall patch."""
    mesh = meshioplusplus.box((3, 2, 1))
    mesh.regions = []
    points, cells = mesh.points, mesh.cells[0].data
    low, high = points.min(axis=0), points.max(axis=0)
    faces, tags = [], []
    corners = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5)]
    corners += [(2, 3, 7, 6), (3, 0, 4, 7)]
    for cell in cells:
        for face in cell[np.array(corners)]:
            centre = points[face].mean(axis=0)
            if np.isclose(centre[2], [low[2], high[2]]).any():
                tag = -1
            elif np.isclose(centre[1], low[1]):
                tag = -2
            elif np.isclose(centre[1], high[1]):
                tag = -3
            elif np.isclose(centre[0], [low[0], high[0]]).any():
                tag = -4
            else:
                continue
            faces.append(face)
            tags.append(tag)
    out = meshioplusplus.Mesh(
        points,
        [("hexahedron", cells), ("quad", np.array(faces))],
        cell_data={"cell_tags": [np.zeros(len(cells), int), np.array(tags)]},
    )
    out.cell_tags = {-1: ["sides"], -2: ["low"], -3: ["high"], -4: ["ends"]}
    out.openfoam_patch_types = {
        -1: "empty",
        -2: "symmetryPlane",
        -3: "symmetryPlane",
        -4: "wall",
    }
    return out


def _polyhedra():
    mesh = meshioplusplus.tet_to_poly(meshioplusplus.box((3, 3, 3), cell_type="tetra"))
    mesh.regions = []
    return mesh


_MESHES = {
    "hexahedra": _hexahedra,
    "patched": _patched,
    "tetrahedra": lambda: meshioplusplus.box((2, 2, 2), cell_type="tetra"),
    "one": lambda: meshioplusplus.box((1, 1, 1)),
    "polyhedra": _polyhedra,
}
_FORMS = {
    "ascii": {},
    "binary": {"binary": True},
    "binary_gzip": {"binary": True, "compression": "gzip"},
}
_CASES = [f"{mesh}-{form}" for mesh in _MESHES for form in _FORMS]
_CASES += [f"parallel_{m}-{f}" for m in ("hexahedra", "patched") for f in _FORMS]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    root = tmp_path_factory.mktemp("openfoam")
    for name in _CASES:
        shape, form = name.split("-")
        parallel = shape.startswith("parallel_")
        mesh = _MESHES[shape.removeprefix("parallel_")]()
        rng = np.random.default_rng(0)
        mesh.cell_data["T"] = [rng.random(len(b.data)) for b in mesh.cells]
        mesh.cell_data["V"] = [rng.random((len(b.data), 3)) for b in mesh.cells]
        mesh.point_data["q"] = rng.random(len(mesh.points))
        mesh.point_data["d"] = rng.random((len(mesh.points), 3))
        if parallel:
            mesh.cell_data["partition:part"] = [
                np.arange(len(b.data)) // 2 % 2 for b in mesh.cells
            ]
        case = root / name
        case.mkdir()
        meshioplusplus.openfoam.write(
            case / "case.foam", mesh, decomposed=parallel, **_FORMS[form]
        )
        (case / "system").mkdir()
        for file, body in _SYSTEM.items():
            (case / "system" / file).write_text(
                "FoamFile { version 2.0; format ascii; class dictionary; "
                f"object {file}; }}\n{body}\n"
            )
    if IMAGE == "local":
        command = ["bash", "-c", _SCRIPT]
    else:
        subprocess.run(["chmod", "-R", "a+rX", str(root)], check=True)
        root.parent.chmod(0o755)
        command = ["docker", "run", "--rm", "--entrypoint", "bash", "-w", "/cases"]
        command += ["-e", "OMPI_ALLOW_RUN_AS_ROOT=1"]
        command += ["-e", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"]
        command += ["-v", f"{root}:/cases:ro", IMAGE, "-c", _SCRIPT]
    done = subprocess.run(command, cwd=root, capture_output=True, text=True)
    print(done.stdout, done.stderr)
    return done.stdout + done.stderr


@pytest.mark.parametrize("name", _CASES)
def test_openfoam_accepts_the_case(results, name):
    codes = {}
    for line in results.splitlines():
        words = line.split()
        if len(words) == 3 and words[0] == name:
            codes[words[1]] = int(words[2])
    steps = ["check", "vtk"]
    if name.startswith("parallel_"):
        steps = ["parallel", "mesh", "fields"] + steps
    assert [s for s in steps if codes.get(s) != 0] == [], results
    # The finer tetrahedra and the lone cell fail checkMesh's cell determinant,
    # and tet_to_poly leaves unused points: quality, not a refused file.
    if name.split("-")[0].endswith(("hexahedra", "patched")):
        assert codes.get("ok") == 0, results
