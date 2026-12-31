<!--pytest-codeblocks:skipfile-->
# OpenFOAM fixtures

Written by `tools/gen_openfoam_fixtures.py` with OpenCFD's OpenFOAM v2412 (`esi_*`, container `opencfd/openfoam-default:2412`) and the OpenFOAM Foundation's OpenFOAM 11 (`foundation_*`, container `openfoam/openfoam11-paraview510:11`), December 2026. The dictionaries are the script's own, not tutorials.

| Directory | What it is |
|---|---|
| `esi_ascii` | two blocks of 20 hexahedra, 54 points and three patches (`blockMesh`); the cell zones `left` and `right`; the sets `core`, `inflow` and `corner` and the zones `coreZone` and `inflowZone` (`topoSet`); `U` and `p` at time 0.02 (`icoFoam`); `U` and a cloud of four particles at time 0.04 (`icoUncoupledKinematicParcelFoam`), with Cartesian `positions` and barycentric `coordinates` |
| `esi_gzip` | the same run with `writeCompression on` |
| `esi_binary` | the same run with `writeFormat binary`: `faces` is a `faceCompactList`, the sets are still text |
| `esi_collated` | `decomposePar -fileHandler collated` of `esi_ascii` at time 0.02: `processors2/` with every file a `decomposedBlockData` |
| `esi_one_cell`, `esi_one_cell_binary` | one hexahedron, whose lists fit on one line (`8((0 0 0) ...)`) or hold one repeated value (`6{0}`) |
| `foundation_ascii`, `foundation_binary` | `esi_ascii`'s case in the Foundation's OpenFOAM: headers without an `arch` entry, `flipMap` as `4{false}`, barycentric `positions` with their cell, face and point |

Each directory holds the files the reader uses (`constant/polyMesh`, `sets`, the `U` and `p` fields, and of the cloud `positions`, `coordinates`, `U`, `d`, `active`, `origId`, `age` and one collision record), not the whole case. The cloud directory is named `kinematicCloud` in both.

The files are ours (MIT); OpenFOAM's licence covers the programs, not the files they write.
