# Nek5000 file from VTK's test data

A field file of `VTKData-9.3.0` (<https://www.vtk.org/files/release/9.3/>,
`Testing/Data/nek5000/eddy_uv/`), as Nek5000 wrote it. `tests/python/test_nek5000.py`
reads it with both engines and compares it with what VTK's `vtkNek5000Reader` gives.

| File | Upstream | What it is there for |
|---|---|---|
| `eddy_uv0.f00002` | the same | The second dump of Nek5000's `eddy_uv` example: 256 quadrilaterals of order 7, velocity and pressure in single precision |
| `eddy_uv.nek5000` | shortened to that one step | The file that lists a run's steps |

VTK is distributed under the BSD-3-Clause licence of `LICENSE.BSD-3-Clause`
(VTK's own `Copyright.txt`), which must stay beside the files.
