# As-rigid-as-possible deformation

`deform_arap(mesh, handle_points, handle_positions)` moves some points of a surface or a volume and lets the rest follow by turning rather than by shearing or shrinking. A bent bar keeps its cross-section, a limb pulled aside keeps its thickness. It is the tool for editing a scan or a CAD skin by a few points, and for large bends that [`morph`](./morph.md), a linear solve, flattens at the elbow.

```python
import numpy as np
import meshioplusplus as mp

bar = mp.read("bar.vtu")
left = np.flatnonzero(bar.points[:, 0] < 1e-6)
right = np.flatnonzero(bar.points[:, 0] > 8 - 1e-6)

out, report = mp.deform_arap(
    bar, right, targets, fixed_points=left, max_iterations=100, return_report=True
)
report["converged"], report["num_inverted"], report["energy"]

out = mp.deform_arap(bar, handle_array="pull", fixed_region="clamp")  # displacements in point data
```

## Handles and fixed points

A **handle** goes where it is told: `handle_points` are point indices and `handle_positions` where to, a row of coordinates for each. `handle_array` names point data of displacements instead, or as well: every point whose row is finite is a handle moved by it, and a row with a `NaN` leaves its point free. A **fixed** point stays: those of the point or cell region `fixed_region` and those listed in `fixed_points`. A point that is both is a handle. A point given two positions is refused.

A connected piece of the mesh with neither a handle nor a fixed point stands still, and so does a point no cell of the top dimension uses. One handle and nothing fixed carries its piece along whole.

## What it minimises

The energy is how far the deformation gradient of every cell is from a rotation (O. Sorkine and M. Alexa, "As-rigid-as-possible surface modeling", SGP 2007). With a volume cell in the mesh its tetrahedra take part, `Σ V |F − R|²`; otherwise its triangles, by the cotangent-weighted edges of each vertex's triangles (*spokes and rims*: I. Chao, U. Pinkall, P. Sanan and P. Schröder, "A simple geometric model for elastic deformations", ACM TOG 29(4), 2010). That energy is consistent, so it converges under refinement and never goes below zero; `spokes_and_rims=False` takes the 2007 paper's, a vertex's own edges only. Hexahedra, wedges, pyramids, quads and polygons are cut into simplices as `convert_cells(mode="simplexify")` cuts them, for the energy only: the mesh keeps its cells. Higher-order cells and polyhedra are refused, naming the operation that makes them linear.

The solve alternates between the closest rotations, found per point or per tetrahedron in parallel, and the positions, a linear system whose matrix never changes and is factored once by the core's sparse LDLᵀ. The positions start from the harmonic extension of the handles' displacements, which is what `morph` would give. Anderson acceleration makes the steps longer and is taken back whenever it would raise the energy.

`max_iterations` (25) caps the steps, and `tolerance` (1e-5) stops them once no point moves by more than that fraction of the bounding box's diagonal in one. A moderate edit converges in the default; a quarter turn of a slender bar needs about 100. A run that hits the cap returns its last step, a deformation as good as any on the way, with `converged` false.

## What it gives

A bar of tetrahedra, eight times as long as it is thick, bent by 90° with its ends clamped to the arc:

| | Thickness at the elbow | Volume | Inverted cells |
| --- | --- | --- | --- |
| `deform_arap` | within 0.7% | within 0.5% | 0 |
| `morph` (linear) | 71% of the original | | |

![A bar bent by 90 degrees: deform_arap keeps its section, morph does not](/images/deform_bar.png)

The matrix is factored once whatever the number of steps, so the steps are cheap. A volume's factor grows faster than its points do: the surface alone is the cheaper target, and [`deform_cage`](./deform_cage.md) or [`morph`](./morph.md) can carry the inside.

The report has `num_nodes_moved`, `max_displacement`, `num_inverted` (volume cells with a negative volume), `num_handles`, `num_fixed`, `num_free`, `iterations`, `converged` and `energy`, the mean of `|F − R|²` over the area or volume: 0 for a rigid motion.

## Scope

Points move; connectivity, data and regions pass through. The energy does not forbid an inverted cell: handles that fold the mesh onto itself may leave some, counted in `num_inverted`, and [`untangle`](./untangle.md) mends them. Points in the plane stay in the plane. The result is the same on every backend and thread count. There is no numpy twin (the [`parameterize`](./parameterize.md) precedent): the solve is iterative.

Which deformation to take: [`deform_cage`](./deform_cage.md) when a coarse shape around the mesh says where it goes, `deform_ffd` and `deform_rbf` to warp space from a lattice or scattered points, [`morph`](./morph.md) to carry a known boundary displacement into a volume, [`sobolev_deform`](./sobolev_deform.md) to filter a rough one, and this one when a few points must drag the rest rigidly.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `deform_arap(mesh, handle_points=None, handle_positions=None, *, handle_array="", fixed_region="", fixed_points=None, max_iterations=25, tolerance=1e-5, spokes_and_rims=True, return_report=False)` |
| C++ | `ArapResult deform_arap(const Mesh&, const ArapOptions&)` in `operations/deform_arap.hpp` |
| Pipeline | `{"Op": "DeformArap", "HandleArray": "pull", "HandlePoints": [], "HandlePositions": [], "FixedRegion": "clamp", "FixedPoints": [], "MaxIterations": 25, "Tolerance": 1e-5, "SpokesAndRims": true}`; `HandlePositions` is flat, three numbers a point |
| Both CLIs | `meshioplusplus deform-arap IN OUT [--handle-array NAME] [--handles "ID,x,y,z;..."] [--fixed-region NAME] [--fixed-points ID,...] [--max-iterations N] [--tolerance T] [--spokes-only] [--json]` |
| C | `mio_deform_arap_opts_init(&o); mio_mesh* out = mio_deform_arap(mesh, &o, &report);` |
| Fortran | `out = m%deform_arap(handle_points=ids, handle_positions=xyz, fixed_region="clamp", stat=ierr)`; ids are 1-based, `xyz` is `(3, n)` |
| Julia | `r = deform_arap(mesh, ids, positions; fixed_region="clamp")`; ids are 1-based, `positions` is `n x 3` |
| R | `r <- mio_deform_arap(mesh, ids, positions, fixed_region = "clamp")`; ids are 1-based |
| Octave / MATLAB | `r = mio.deform_arap(mesh, 'handle_points', ids, 'handle_positions', positions, 'fixed_region', 'clamp')`; ids are 1-based |
| Rust | `ops::deform_arap(&mesh, &ops::DeformArapOptions { handle_points: &ids, handle_positions: &xyz, ..Default::default() })?` |
| WASM | `m.deformArap(mesh, {handlePoints, handlePositions, handleArray, fixedRegion, fixedPoints, maxIterations, tolerance, spokesAndRims})` |
| MCP | tool `deform_arap(input_path, output_path, handle_points, handle_positions, handle_array, fixed_region, fixed_points, max_iterations, tolerance, spokes_and_rims)` |
