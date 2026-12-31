# PyFR — flux-reconstruction HDF5 meshes and solutions (`.pyfrm`, `.pyfrs`)

[PyFR](https://www.pyfr.org) solves compressible and incompressible flow on curved high-order meshes. It keeps the mesh in an HDF5 `.pyfrm` file and every solution in a `.pyfrs` file. Both engines read the layout of PyFR 3 and that of PyFR 1 and 2, with a solution when one is named, and write PyFR 3's (`formats/pyfr.cpp` on `detail/hdf5_util.hpp`; `meshioplusplus.pyfr` through `h5py`).

| | |
|---|---|
| **Format name** | `pyfr` |
| **Extensions** | `.pyfrm` |
| **Read / Write** | ✓ / ✓ (`.pyfrs` solutions are read with their mesh) |
| **Extra dependencies** | HDF5 (`MESHIOPLUSPLUS_WITH_HDF5`) in the core; `h5py` for the Python reference |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("cylinder.pyfrm")
mesh = meshioplusplus.pyfr.read("cylinder.pyfrm", solution="cylinder-01.00.pyfrs")
mesh = meshioplusplus.pyfr.read("cylinder.pyfrm", solution="cylinder-01.00.pyfrs", discontinuous=True)
```

- **Elements.** Triangles, quadrilaterals, tetrahedra, pyramids, prisms and hexahedra of any order. The first order gives the linear types, the second `triangle6`, `quad9`, `tetra10`, `pyramid14`, `wedge18` and `hexahedron27`, and higher ones `VTK_LAGRANGE_*`. There is no type for a pyramid beyond the second order: those are read as the straight pyramids of their corners, with a warning.
- **Points.** PyFR 3 numbers its nodes, and the points keep that numbering. PyFR 1 and 2 give each element the coordinates of its nodes: equal coordinates become one point.
- **Boundaries** are regions of kind `"side"` with PyFR's names. The two sides of a periodic condition `x` are the regions `periodic_x_l` and `periodic_x_r`, entry by entry the matching faces. PyFR 1 and 2 keep periodic faces with the interior ones, without a name: they are not read, with a warning.
- **Solutions** (`solution=`, `PyfrReadOptions::mSolution` in C++). PyFR's values are polynomials inside each element, not continuous between them, given at points of its own. By default every variable becomes `cell_data`, the mean of its polynomial over the reference element (for PyFR 1 and 2, whose files do not say where the points are, the plain mean of the values). The variables are the conservative ones PyFR stores (`rho`, `rhou`, `rhov`, `E`, …) and the time is `field_data["meshio:time"]`. Elements outside the region a solution was written for are `NaN`. A solution of another mesh, by the identifier both files carry, is a `ReadError`.
- **The polynomials themselves** (`discontinuous=True`, `PyfrReadOptions::mDiscontinuous`). Every element gets nodes of its own, of the higher of the mesh's and the solution's order, and the values at them are `point_data`: what `pyfr export` draws. Files of PyFR 1 and 2 do not have what this needs.

## Writing

```python
meshioplusplus.write("out.pyfrm", mesh)
```

The file is the one `pyfr import` makes: nodes with their valency, elements with their neighbours and curved flags, boundaries, periodic pairs, one partition and an identifier. PyFR 3 runs on it as on its own.

- **Cells.** The complete types above, `VTK_LAGRANGE_*` and Gmsh's high-order types (`triangle10`, `quad16`, …). PyFR has no incomplete elements, so `quad8`, `hexahedron20`, `wedge15` and `pyramid13` are refused, and all elements of a kind have one order. In a mesh with solid cells the surface ones only name boundaries. A 2-D mesh must lie in the plane z = 0.
- **Boundaries.** Regions of sides, and regions of the lines or faces that lie on the boundary (as Gmsh's physical groups are read), become PyFR's boundaries. PyFR needs a condition for every boundary side: those in no region become the boundary `boundary`, with a warning.
- **Periodic conditions.** A pair of regions `periodic_<name>_l` and `periodic_<name>_r`, one the other moved by a translation, is written as PyFR's periodic condition.
- **Partitions.** The file has one; `pyfr partition add` makes others.

## HDF5 versions

PyFR asks HDF5 for its newest file format, and HDF5 2 writes data types that no HDF5 1.x can open. The core then says so (`cannot open 'nodes': it is damaged, or of a newer HDF5 than 1.14`) and the Python API reads the file through `h5py` when that comes with HDF5 2. For the C++ API and the other bindings, copy the datasets and their attributes with `h5py` into a file opened with `libver=("earliest", "v110")`; `h5repack` does not convert the types.

## Checks

`tests/python/meshes/pyfr/` holds two cases that PyFR 3.1 (one also PyFR 2.1) imported and ran, with what `pyfr export` gives for them. Points and densities agree to 10⁻¹². Files written from the same meshes have, dataset by dataset, the contents of PyFR's own, and PyFR 3.1 gives the same solutions on them to 10⁻¹³.
