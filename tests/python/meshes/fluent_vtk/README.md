# Ansys Fluent files from VTK's test data

Files of `VTKData-9.3.0` (<https://www.vtk.org/files/release/9.3/>,
`Testing/Data/`), as Fluent wrote them. `tests/python/test_ansys.py` and
`tests/python/test_fluent_h5.py` read them with both engines and compare the sum
of every variable on every zone with what VTK's own readers give.

| File | Upstream | What it is there for |
|---|---|---|
| `room.cas.gz`, `room.dat.gz` | `room.cas`, `room.dat`, compressed with `gzip -9n` | A binary Fluent 6.1 case and its data file: 4338 quadrilaterals, 20 variables |
| `room.cas.h5`, `room.dat.h5` | the same | The same case as Fluent 2020 R2 writes it in HDF5 |

VTK is distributed under the BSD-3-Clause licence of `LICENSE.BSD-3-Clause`
(VTK's own `Copyright.txt`), which must stay beside the files.
