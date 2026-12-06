<!--pytest-codeblocks:skipfile-->
# Fides (`.bp`) fixtures

Written and read by ParaView 6.0.1 (the Kitware binary, ADIOS2 2.10) through `tools/gen_fides_reference.py`, small meshes made for the purpose (no third-party data):

| Directory | What it is |
|---|---|
| `unstructured.bp` | a triangle and a tetrahedron on five points, a scalar and a vector point array and an int32 cell array, written by `FidesWriter` (`Fides_Data_Model` `unstructured`) |
| `uniform.bp` | a 3 x 2 x 2 image (origin 1, 2, 3; spacing 0.5, 2, 1.5) with one point array, written by `FidesWriter` (`uniform`) |
| `rectilinear.bp` | a 3 x 2 x 2 rectilinear grid with one point array, written with the `adios2` package, since `FidesWriter` writes no rectilinear grid; `FidesReader` opens it |

`<name>.reference.npz` is `FidesReader`'s output after `MergeBlocks`: `points`, `connectivity`, `types`, and `point/<name>` or `cell/<name>` per array. ParaView shows an image as `VTK_VOXEL` cells, which the tests compare to meshio++'s hexahedra after reordering the four corners that differ.
