# PLOT3D files from VTK's test data

Four small files of `VTKData-9.3.0` (<https://www.vtk.org/files/release/9.3/>,
`Testing/Data/`), unchanged: two blocks cut from NASA's supersonic flow past a
blunt fin (Hung and Buning; Mach 2.95, Reynolds number 2.1 million), the grid and
the solutions PLOT3D was made for. `tests/python/test_plot3d.py` reads them with
both engines, and compares every value with VTK's own reader when VTK is installed.

| File | What it is |
|---|---|
| `multi-bin.xyz` | Two 8 x 12 x 12 blocks, Fortran unformatted, single precision |
| `multi-bin-oflow.q` | Their solution in OVERFLOW's layout: `nq` and `nqc` after the dimensions, 16 reference values per block, double precision |
| `multi-bin-2D.xyz`, `multi-bin-2D.q` | Two 11 x 17 blocks and their solution, two-dimensional, single precision |

VTK is distributed under the BSD-3-Clause licence of `LICENSE.BSD-3-Clause`
(VTK's own `Copyright.txt`), which must stay beside the files.
