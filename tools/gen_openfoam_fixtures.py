"""Generate the OpenFOAM fixtures under ``tests/python/meshes/openfoam``.

Usage::

    python tools/gen_openfoam_fixtures.py esi <outdir>
    python tools/gen_openfoam_fixtures.py foundation <outdir>

Each run writes the dictionaries below into a temporary case, has OpenFOAM mesh,
solve and decompose it, and copies the files the tests read into ``<outdir>``. The
OpenFOAM programs come from the ``PATH`` when ``blockMesh`` is on it, else from the
distribution's container (``opencfd/openfoam-default:2412`` or
``openfoam/openfoam11-paraview510:11``) through ``docker``.

``esi`` (OpenCFD's OpenFOAM) writes

- ``esi_ascii``: two blocks of 20 hexahedra with three patches, two cell zones from
  the blocks, a zone and a set of each kind from ``topoSet``, ``p`` and ``U`` at time
  0.02 and a cloud of four particles at time 0.04;
- ``esi_gzip`` and ``esi_binary``: the same run with ``writeCompression on`` and with
  ``writeFormat binary``;
- ``esi_collated``: the ``processors2/`` directory ``decomposePar -fileHandler
  collated`` makes of ``esi_ascii``'s last flow time;
- ``esi_one_cell`` and ``esi_one_cell_binary``: one hexahedron, whose lists are short
  enough for one line (``8((0 0 0) ...)``) or hold one repeated value (``6{0}``).

``foundation`` (the OpenFOAM Foundation's) writes ``foundation_ascii`` and
``foundation_binary``, the first case with a cloud whose ``positions`` are
barycentric.
"""

import gzip
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

IMAGES = {
    "esi": "opencfd/openfoam-default:2412",
    "foundation": "openfoam/openfoam11-paraview510:11",
}
BASHRC = {
    "esi": "/usr/lib/openfoam/openfoam2412/etc/bashrc",
    "foundation": "/opt/openfoam11/etc/bashrc",
}

TWO_BLOCKS = """
vertices
(
    (0 0 0) (1 0 0) (2 0 0) (0 1 0) (1 1 0) (2 1.5 0)
    (0 0 1) (1 0 1) (2 0 1) (0 1 1) (1 1 1) (2 1.5 1)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) left (2 2 2) simpleGrading (1 2 1)
    hex (1 2 5 4 7 8 11 10) right (3 2 2) simpleGrading (2 2 1)
);
edges ();
boundary
(
    inlet { type patch; faces ((0 6 9 3)); }
    outlet { type patch; faces ((2 5 11 8)); }
    walls
    {
        type wall;
        faces
        (
            (0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)
            (0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)
        );
    }
);
"""
ONE_CELL = """
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)
);
blocks ( hex (0 1 2 3 4 5 6 7) left (1 1 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
"""

CLOUD = """
type collidingCloud;
solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off;
    maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        seeds
        {
            type manualInjection; nParticle 1;
            massTotal 0; parcelBasisType fixed;
            SOI 0; positionsFile "cloudPositions"; U0 (0.5 0 0);
            sizeDistribution
            {
                type uniform;
                uniformDistribution { Q 0; min 0.001; max 0.002; minValue 0.001; maxValue 0.002; }
            }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; }
    stochasticCollisionModel none; surfaceFilmModel none; collisionModel none;
    packingModel none; dampingModel none; isotropyModel none;
}
cloudFunctions {}
"""


def _put(root, rel, body, cls="dictionary"):
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n"
        f"    class {cls};\n    object {path.name};\n}}\n{body}"
    )


def _case(root, flavour, blocks, fmt="ascii", compress="off"):
    """The input dictionaries of one case."""
    _put(
        root,
        "system/blockMeshDict",
        ("convertToMeters 1;" if flavour == "foundation" else "scale 1;") + blocks,
    )
    control = f"""
startFrom latestTime; startTime 0; stopAt endTime; deltaT 0.01;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat {fmt}; writePrecision 8; writeCompression {compress};
timeFormat general; timePrecision 6; runTimeModifiable no;
"""
    _put(root, "system/controlDict", "application icoFoam;\nendTime 0.02;" + control)
    clouds = "solver incompressibleFluid;\nendTime 0.04;" + control
    _put(root, "system/controlDict.cloud", clouds)
    _put(
        root,
        "constant/fvModels",
        'clouds { type clouds; libs ("liblagrangianParcel.so"); }\n',
    )
    _put(
        root,
        "system/fvSchemes",
        """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""",
    )
    _put(
        root,
        "system/fvSolution",
        """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }
    UFinal { $U; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0; }
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0; }
""",
    )
    _put(
        root,
        "system/decomposeParDict",
        "numberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n",
    )
    _put(
        root,
        "system/topoSetDict",
        """
actions
(
    {
        name core; type cellSet; action new;
        source boxToCell; box (0.4 0 0) (1.4 0.6 1);
    }
    { name inflow; type faceSet; action new; source patchToFace; patch inlet; }
    {
        name corner; type pointSet; action new;
        source boxToPoint; box (-0.1 -0.1 -0.1) (0.6 0.1 0.6);
    }
    { name coreZone; type cellZoneSet; action new; source setToCellZone; set core; }
    {
        name inflowZone; type faceZoneSet; action new;
        source setToFaceZone; faceSet inflow;
    }
);
""",
    )
    _put(
        root,
        "constant/g",
        "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n",
        "uniformDimensionedVectorField",
    )
    laminar = "simulationType laminar;\n"
    _put(root, "constant/turbulenceProperties", laminar)
    _put(root, "constant/momentumTransport", laminar)
    nu = "[0 2 -1 0 0 0 0]" if flavour == "foundation" else ""
    _put(
        root,
        "constant/transportProperties",
        f"transportModel Newtonian;\nnu {nu} 0.01;\nrhoInf 1;\n",
    )
    _put(
        root,
        "constant/physicalProperties",
        "viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\nrho [1 -3 0 0 0 0 0] 1;\n",
    )
    _put(
        root,
        "constant/cloudPositions",
        "(\n(0.25 0.5 0.5)\n(0.75 0.4 0.25)\n(1.2 0.8 0.75)\n(1.7 0.3 0.6)\n)\n",
        "vectorField",
    )
    _put(root, "constant/kinematicCloudProperties", CLOUD)
    total = "            massTotal 0; parcelBasisType fixed;\n"  # OpenCFD's keywords
    _put(root, "constant/cloudProperties", CLOUD.replace(total, ""))
    _put(
        root,
        "0/U",
        """
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
}
""",
        "volVectorField",
    )
    _put(
        root,
        "0/p",
        """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
}
""",
        "volScalarField",
    )


FLOW = "blockMesh; topoSet; icoFoam; cp -r 0.02 keep; "
CLOUD_RUN = {
    "esi": "sed -i 's/endTime 0.02/endTime 0.04/' system/controlDict; "
    "icoUncoupledKinematicParcelFoam; ",
    "foundation": "cp system/controlDict.cloud system/controlDict; foamRun; ",
}


def _run(work, flavour, script):
    (work / "run.sh").write_text(f"set -e\n{script}\n")
    if shutil.which("blockMesh"):
        subprocess.run(["bash", "run.sh"], cwd=work, check=True)
        return
    work.chmod(0o777)
    command = f". {BASHRC[flavour]}; cd /case && cp -r . /tmp/c && cd /tmp/c && "
    command += "bash run.sh && tar cf - . >&3"
    done = subprocess.run(
        ["docker", "run", "--rm", "--entrypoint", "bash", "-v", f"{work}:/case:ro"]
        + [IMAGES[flavour], "-c", f"exec 3>&1 1>&2; {command}"],
        stdout=subprocess.PIPE,
        check=True,
    )
    subprocess.run(["tar", "xf", "-", "-C", str(work)], input=done.stdout, check=True)


def _keep(src, dst, names):
    """Copy ``names`` (or their ``.gz`` forms) from ``src`` into ``dst``."""
    dst.mkdir(parents=True, exist_ok=True)
    for name in names:
        for path in (src / name, src / f"{name}.gz"):
            if not path.exists():
                continue
            if path.suffix == ".gz":  # without a time stamp, so a rerun is the same
                data = gzip.compress(gzip.decompress(path.read_bytes()), mtime=0)
                (dst / path.name).write_bytes(data)
            else:
                shutil.copyfile(path, dst / path.name)


MESH = "points faces owner neighbour boundary cellZones faceZones".split()
SETS = "core inflow corner".split()
PARTICLES = "positions coordinates U d active origId age".split()
PARTICLES += ["collisionRecordsPairAccessed"]


def _collect(work, out, times, cloud=None):
    shutil.rmtree(out, ignore_errors=True)
    poly = "constant/polyMesh"
    _keep(work / poly, out / poly, MESH)
    _keep(work / poly / "sets", out / poly / "sets", SETS)
    for src, dst in times:
        _keep(work / src, out / dst, ["U", "p"])
    if cloud:
        _keep(work / cloud, out / "0.04/lagrangian/kinematicCloud", PARTICLES)


def _generate(flavour, out):
    lagrangian = "0.04/lagrangian/"
    lagrangian += "kinematicCloud" if flavour == "esi" else "cloud"
    forms = {"ascii": ("ascii", "off"), "binary": ("binary", "off")}
    if flavour == "esi":
        forms["gzip"] = ("ascii", "on")
    for name, (fmt, compress) in forms.items():
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            _case(work, flavour, TWO_BLOCKS, fmt, compress)
            script = FLOW + CLOUD_RUN[flavour]
            if flavour == "esi" and name == "ascii":
                script += (
                    "rm -r 0.0[34]; decomposePar -fileHandler collated -latestTime; "
                )
                script = script.replace("rm -r", "cp -r 0.04 keep4; rm -r")
                script += "mv keep4 0.04; "
            _run(work, flavour, script)
            times = [("keep", "0.02"), ("0.04", "0.04")]
            _collect(work, out / f"{flavour}_{name}", times, lagrangian)
            if (work / "processors2").is_dir():
                target = out / "esi_collated"
                shutil.rmtree(target, ignore_errors=True)
                shutil.copytree(work / "processors2", target / "processors2")
                (target / "processors2/0.02/phi").unlink()
                for extra in ("coreZone", "inflowZone"):
                    (target / f"processors2/constant/polyMesh/sets/{extra}").unlink()
    if flavour == "esi":
        for name, fmt in (("esi_one_cell", "ascii"), ("esi_one_cell_binary", "binary")):
            with tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                _case(work, flavour, ONE_CELL, fmt)
                _run(work, flavour, FLOW)
                _collect(work, out / name, [("keep", "0.02")])


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in IMAGES:
        sys.exit(__doc__)
    _generate(sys.argv[1], Path(sys.argv[2]))
