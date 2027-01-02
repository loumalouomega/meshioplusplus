# Vector field topology

`vector_field_topology(mesh, "U")` reduces a vector field to its skeleton: the points where it vanishes, what the flow does around each (a node, a focus, a saddle or a center), and the separatrices that leave the saddles and split the domain into regions of like behaviour. It is the vector counterpart of `critical_points`, whose field is the gradient of a scalar.

```python
import meshioplusplus as mp

mesh = mp.read("flow.vtu")
skeleton, report = mp.vector_field_topology(mesh, "U", return_report=True)
report["num_saddles"], report["num_centers"]
skeleton.point_data["vf:type"]          # indexes meshioplusplus._vector_field_topology.VECTOR_FIELD_POINT_TYPES
mp.write("skeleton.vtp", skeleton)
```

## Finding the zeroes

On a triangle or a tetrahedron the interpolated field is linear, so its zero is found by solving a small linear system. On every other cell (quads, hexahedra, wedges, pyramids, and the quadratic, Lagrange and Bézier families) damped Newton iterations start from a grid of points inside it. A cell where some component keeps one sign at every node, or in every Bernstein coefficient for a higher order, is passed over. A zero on a shared facet, edge or vertex is found by each cell around it and returned once.

A cell on which the field vanishes along a line or everywhere, such as those on a no-slip wall, has no isolated zero and gives none. On a mesh of 2-D cells the field is taken in the plane of each cell. Polygons and polyhedra cannot be searched and are counted in `num_skipped`.

## Classifying them

By the eigenvalues of the Jacobian `J_ij = ∂v_i/∂x_j`, which may be complex, since a general field also turns:

| `vf:type` | Kind | Eigenvalues |
| --- | --- | --- |
| 0 | attracting node | real, all negative |
| 1 | repelling node | real, all positive |
| 2 | attracting focus | a complex pair, every real part negative |
| 3 | repelling focus | a complex pair, every real part positive |
| 4 | saddle | real parts of both signs |
| 5 | center | a complex pair without growth |
| 6 | degenerate | a zero eigenvalue, which the linear part cannot tell |

The gradient of the interpolated field jumps between cells and its trace is not zero even when the field's is, which would turn every center into a focus. The Jacobian is therefore recovered at the nodes by the quadratic patch fit of [`estimate_error`'s `spr` method](./error.md#patch-recovery-spr) and interpolated; a higher-order cell uses its own. A complex pair counts as a center when its growth is at most `center_tolerance` of its rotation.

## Separatrices

From each saddle, along the eigenvector of each real eigenvalue whose sign no other has, the adaptive integrator of [`streamlines`](./streamlines.md) starts a small step away on either side. It runs with the flow where the point repels (`vf:direction` 1) and against it where it attracts (−1). A line that comes within that step of another critical point ends in it and is counted in `num_connected`. In 3-D the other two eigenvalues of a saddle span a surface, which is not traced.

## The result

A mesh of one `vertex` cell per critical point followed by `line` cells. The critical points come first, and a line starts at its saddle's own point.

| Array | Where | Meaning |
| --- | --- | --- |
| `vf:type` | points | the kind, −1 on the lines' points |
| `vf:eigenvalues_real`, `vf:eigenvalues_imag` | points | one column per dimension, NaN on the lines |
| `vf:cell` | points | the global index of the cell the zero is in, −1 on the lines |
| `vf:saddle_id`, `vf:end_id` | cells | the critical point a line leaves, and the one it ends in or −1 |
| `vf:direction` | cells | 1 with the flow, −1 against it, 0 on the vertices |

## Options and report

| Option | Default | Meaning |
| --- | --- | --- |
| `array` | required | The 2- or 3-component point field. |
| `tolerance` | `1e-10` | The relative residual Newton stops at. |
| `max_iterations` | `50` | Newton steps at most. |
| `merge_tolerance` | `1e-06` | Zeroes closer than this share of the diagonal are one. |
| `center_tolerance` | `0.01` | The growth of a center, as a share of its rotation. |
| `offset` | `0.001` | Where lines start off a saddle, as a share of the diagonal. |
| `max_length` | `2.0` | The longest line, in diagonals. |
| `max_steps` | `0` | Steps per line; 0 is 20000. |
| `separatrices` | `True` | Trace the separatrices of the saddles. |

| Report field | Meaning |
| --- | --- |
| `num_attracting_nodes` | Attracting nodes. |
| `num_repelling_nodes` | Repelling nodes. |
| `num_attracting_foci` | Attracting foci. |
| `num_repelling_foci` | Repelling foci. |
| `num_saddles` | Saddles. |
| `num_centers` | Centers. |
| `num_degenerate` | Points with a zero eigenvalue. |
| `num_separatrices` | Lines traced. |
| `num_connected` | Lines that end in another critical point. |
| `num_skipped` | Cells of a type that cannot be searched. |

## Results

The double gyre at rest, `curl(sin πx · sin πy)` on `[0, 2] × [0, 1]`, has two centres and six saddles, all found once at 34 × 17, 66 × 33 and 130 × 65 squares cut into triangles, those on the corners and walls included. Eight separatrices leave the saddles and all end in another critical point, the line between the gyres among them. The ABC flow with `A = B = C = 1` has eight stagnation points in a period ([Dombre et al. 1986](./references.md#dombre-et-al-1986)); all eight come out as saddles on 26³ hexahedra.

![Critical points and separatrices of a double gyre](/images/math_topology.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `vector_field_topology(mesh, array, *, tolerance=1e-10, max_iterations=50, merge_tolerance=1e-06, center_tolerance=0.01, offset=0.001, max_length=2.0, max_steps=0, separatrices=True, return_report=False)` |
| Pipeline | `{"Op": "VectorFieldTopology", "Array": "U"}`; keys `Array`, `Tolerance`, `MaxIterations`, `MergeTolerance`, `CenterTolerance`, `Offset`, `MaxLength`, `MaxSteps`, `Separatrices`; counters `NumAttractingNodes`, `NumRepellingNodes`, `NumAttractingFoci`, `NumRepellingFoci`, `NumSaddles`, `NumCenters`, `NumDegenerate`, `NumSeparatrices`, `NumConnected`, `NumSkipped` |
| Both CLIs | `meshioplusplus vector-field-topology IN OUT --array U [--tolerance X] [--max-iterations N] [--merge-tolerance X] [--center-tolerance X] [--offset X] [--max-length X] [--max-steps N] [--no-separatrices] [--json]` |
| C | `mio_vector_field_topology_opts_init(&o); o.array = "U"; mio_mesh* out = mio_vector_field_topology(mesh, &o, &report);` |
| Fortran | `out = m%vector_field_topology('U', report=rep, stat=ierr)` |
| Julia | `r = vector_field_topology(mesh, "U"; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_vector_field_topology(mesh, "U", ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.vector_field_topology(mesh, 'U', 'name', value, ...)`; `r.mesh`, ... |
| Rust | `vector_field_topology(&mesh, &VectorFieldTopologyOptions { array: "U", ..Default::default() })?` |
| WASM | `m.vectorFieldTopology(mesh, {array: 'U'})` |
| MCP | tool `vector_field_topology(input_path, output_path, array, ...)` |

There is no numpy twin.
