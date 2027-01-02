# PyFR meshes and solutions

Two small cases made for this repository (the geometry is in `half.msh` and `mixed.msh`),
imported and run by PyFR itself: PyFR's importer wrote the `.pyfrm`, one step of its Euler
solver the `.pyfrs`. `tests/python/test_pyfr.py` and `tests/cpp/test_pyfr.cpp` read them.

| File | Written by | What it is there for |
|---|---|---|
| `half.pyfrm`, `half.pyfrs` | PyFR 3.1 | Half a disc of curved third-order triangles and quadrilaterals, solution of order 2, boundaries `wall`, `far` and `cut` |
| `mixed.pyfrm`, `mixed.pyfrs` | PyFR 3.1 | A second-order tetrahedron, hexahedron, prisms and pyramids, some curved, with the periodic pair `x` |
| `half_v2.pyfrm`, `half_v2.pyfrs` | PyFR 2.1 | `half` in the layout of PyFR 1 and 2 (`spt_*`, `bcon_*`, `soln_*`) |
| `exports.npz` | PyFR 3.1 | What `pyfr export volume -p double` gives for the two PyFR 3 cases: points, connectivity, density, pressure and velocity |

PyFR asks HDF5 for its newest file format, which with HDF5 2 no HDF5 1.x can open; the files
were copied, dataset by dataset and attribute by attribute, into the format HDF5 1.8 reads.
