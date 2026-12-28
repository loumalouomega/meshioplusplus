# Cage deformation

`deform_cage(mesh, cage, cage_deformed)` carries a mesh along with a **cage**: a coarse closed surface of triangles around it. Move the cage's few vertices and everything inside follows, smoothly and in closed form. The mesh can be of any kind, a surface, a volume, polyhedra or a point cloud, because each point is written in coordinates of the cage and evaluated on its deformed twin; the mesh's cells play no part.

```python
import meshioplusplus as mp

part = mp.read("part.vtu")
cage = mp.read("cage.stl")            # closed, triangles, around the part
moved = mp.Mesh(new_points, cage.cells)  # the same triangles over moved points

out, report = mp.deform_cage(part, cage, moved, return_report=True)
out = mp.deform_cage(part, cage, moved, coordinates="green")
```

## Two kinds of coordinates

| | `mean_value` (default) | `green` |
| --- | --- | --- |
| Method | T. Ju, S. Schaefer and J. Warren, "Mean value coordinates for closed triangular meshes", SIGGRAPH 2005 | Y. Lipman, D. Levin and D. Cohen-Or, "Green coordinates", SIGGRAPH 2008 |
| Defined | everywhere, inside the cage and out, continuous across it | inside the cage; a point outside is refused |
| Exact for | any affine map of the cage | a similarity (a motion and one scale) |
| Follows the cage | exactly: points on the cage stay on it | nearly |
| Shapes | shear with the cage | turn with it, close to conformal |

Mean value coordinates suit a stretch or a shear, and a mesh that sticks out of its cage. Green coordinates also use the normals of the cage's triangles, scaled by how much each triangle stretched, so a bent or twisted cage turns the details inside instead of shearing them.

An affine map of the cage comes back on the mesh to about 1e-14 of its size, on polyhedra as on points. With a cage that does not move, the mesh is returned bit for bit.

![A torus carried by a twisted cage, by mean value and by Green coordinates](/images/deform_cage.png)

## The cage

The cage is every `triangle` block of its mesh. It must be closed, with every edge shared by two triangles that run along it in opposite directions; one wound inward is taken as wound outward. It need not be convex. Its twin must have as many points and the same triangles. An open or badly wound cage, one with other cells, and a non-finite coordinate are refused by name; [`repair`](./repair.md) closes a surface, and [`wrap`](./wrap.md) followed by [`decimate`](./decimate.md) makes a cage from a part.

The cost is the number of points times the number of the cage's triangles, in parallel, with nothing to solve: a few hundred triangles are plenty. The result is the same on every backend and thread count.

The report has `num_nodes_moved`, `max_displacement`, `num_inverted` (volume cells with a negative volume afterwards) and `num_outside` (points outside the cage, which mean value coordinates move too). Points move; connectivity, data and regions pass through. There is no numpy twin, by the [`parameterize`](./parameterize.md) precedent.

[As-rigid-as-possible deformation](./deform_arap.md) is the one to take when a few points of the mesh itself are to be moved.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `deform_cage(mesh, cage, cage_deformed, *, coordinates="mean_value", return_report=False)` |
| C++ | `CageResult deform_cage(const Mesh&, const Mesh& cage, const Mesh& cage_deformed, const CageOptions&)` in `operations/deform_cage.hpp` |
| Pipeline | `{"Op": "DeformCage", "Cage": "cage.vtu", "CageDeformed": "moved.vtu", "Coordinates": "mean_value"}`: the two meshes are files; counters `NumNodesMoved`, `NumInverted`, `NumOutside`, `MaxDisplacement` |
| Both CLIs | `meshioplusplus deform-cage IN CAGE CAGE_DEFORMED OUT [--coordinates mean_value\|green] [--json]` |
| C | `mio_deform_cage_opts_init(&o); mio_mesh* out = mio_deform_cage(mesh, cage, moved, &o, &report);` |
| Fortran | `out = m%deform_cage(cage, moved, coordinates="green", stat=ierr)` |
| Julia | `r = deform_cage(mesh, cage, moved; coordinates=:green)` |
| R | `r <- mio_deform_cage(mesh, cage, moved, coordinates = "green")` |
| Octave / MATLAB | `r = mio.deform_cage(mesh, cage, moved, 'coordinates', 'green')` |
| Rust | `ops::deform_cage(&mesh, &cage, &moved, ops::CageCoordinates::Green)?` |
| WASM | `m.deformCage(mesh, cage, moved, {coordinates})` |
| MCP | tool `deform_cage(input_path, cage_path, cage_deformed_path, output_path, coordinates)` |
