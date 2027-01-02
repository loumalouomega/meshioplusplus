# What comes from meshio

Written by `python tools/measure_inheritance.py`; its docstring says how a line is counted. Edit the script, not this file.

Against meshio 5.3.5, the release this project stays compatible with. Lines are Python lines without blanks and comments.

| | meshio's | still here | of this project's |
| --- | ---: | ---: | ---: |
| Python package | 11,752 | 8,044 (68 %) | 201,603 (4 % inherited) |
| Python tests | 2,909 | 2,832 (97 %) | 150,141 (2 % inherited) |
| Test meshes, files with the same content | 55 | 51 (93 %) | 1,020 |

The C++ core, the bindings of the other languages, the native command line, the browser viewer and the desktop application have no counterpart in meshio, which is pure Python; a C++ reader ported from a Python one that began as meshio's inherits its knowledge of the format and is credited through that row.

## By part

The share is of meshio's lines; the last column is the size of the files here that hold them.

| Part of meshio | its lines | still here | share | our files |
| --- | ---: | ---: | ---: | ---: |
| _cxml | 42 | 42 | 100 % | 42 |
| netgen | 372 | 364 | 98 % | 402 |
| abaqus | 353 | 345 | 98 % | 517 |
| permas | 259 | 252 | 97 % | 282 |
| ply | 409 | 397 | 97 % | 471 |
| ugrid | 200 | 194 | 97 % | 216 |
| wkt | 79 | 76 | 96 % | 88 |
| avsucd | 185 | 175 | 95 % | 200 |
| xdmf | 957 | 901 | 94 % | 1,262 |
| neuroglancer | 59 | 54 | 92 % | 69 |
| dolfin | 186 | 169 | 91 % | 237 |
| gmsh | 1,413 | 1,271 | 90 % | 2,173 |
| tetgen | 135 | 120 | 89 % | 268 |
| hmf | 97 | 83 | 86 % | 119 |
| stl | 161 | 136 | 84 % | 293 |
| mesh model, dispatch and helpers | 851 | 711 | 84 % | 3,184 |
| obj | 106 | 83 | 78 % | 383 |
| off | 65 | 48 | 74 % | 102 |
| flac3d | 454 | 335 | 74 % | 489 |
| exodus | 292 | 206 | 71 % | 1,975 |
| command line | 339 | 237 | 70 % | 2,263 |
| medit | 635 | 417 | 66 % | 1,040 |
| vtu | 636 | 400 | 63 % | 1,150 |
| med | 350 | 220 | 63 % | 1,332 |
| h5m | 148 | 82 | 55 % | 668 |
| svg | 86 | 36 | 42 % | 371 |
| su2 | 256 | 103 | 40 % | 412 |
| nastran | 378 | 123 | 33 % | 668 |
| cgns | 75 | 23 | 31 % | 2,000 |
| vtk | 1,126 | 285 | 25 % | 443 |
| mdpa | 347 | 69 | 20 % | 2,476 |
| tecplot | 388 | 53 | 14 % | 419 |
| ansys | 313 | 34 | 11 % | 1,088 |

## From meshlane

What [meshlane](https://pypi.org/project/meshlane/) 5.6.0, Simvia's fork of meshio, added to meshio's files, and how much of it is here. Parts with fewer than ten such lines are left out. `CITATION.cff` and `CHANGELOG.md` credit each change taken from it.

| Part of meshlane | lines it added | here | our files |
| --- | ---: | ---: | ---: |
| med | 1,525 | 849 | 1,815 |
| openfoam | 1,048 | 476 | 590 |
| cgns | 1,831 | 119 | 2,000 |
| ansys | 1,286 | 56 | 1,050 |
| ansysInp | 430 | 54 | 696 |
| mesh model, dispatch and helpers | 74 | 20 | 2,581 |
| command line | 85 | 19 | 777 |
| **together** | 6,279 | 1,593 | |
