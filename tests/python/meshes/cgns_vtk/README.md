# CGNS files from VTK's test data

Five small files of `VTKData-9.3.0` (<https://www.vtk.org/files/release/9.3/>,
`Testing/Data/`), unchanged, and one of them converted from ADF to HDF5. `tests/python/test_cgns_corpus.py` reads them with the
core and, where it can (it has no `NGON_n`), the Python reference, and compares the
counts with VTK's own CGNS reader when VTK is installed.

| File | What it is |
|---|---|
| `bc_struct.cgns` | A structured zone of 5 x 5 x 5 points with a boundary condition on a face, one on part of a face and one on a range of its volume |
| `BCDirichletStructured.cgns` | The same lattice with two `BCDataSet_t` |
| `BCNeumannUnstructured.cgns` | A cube's six quadrilaterals, two boundary conditions over one and three of them |
| `Example_mixed.cgns` | Two bases, a surface and a volume, whose sections are all `MIXED`; an ADF container |
| `Example_mixed_hdf5.cgns` | The same file through cgnslib 4.5.2's `cgnsconvert -h` |
| `Example_ngon_pe.cgns` | A volume given by `NGON_n` faces and their `ParentElements`, without `NFACE_n` |

VTK is distributed under the BSD-3-Clause licence of `LICENSE.BSD-3-Clause`
(VTK's own `Copyright.txt`), which must stay beside the files.
