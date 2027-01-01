# Vortex criteria and wall shear

`vortex_criteria(mesh, "U")` computes the quantities a flow post-processor asks of a velocity field, from one gradient per cell: the Q-criterion, λ₂, the discriminant Δ, the enstrophy, the normalised helicity, and the shear stress on the walls. [`gradient`](./gradient.md) gives Q and λ₂ too, one operator and one copy of the mesh per call; this operation computes everything asked for in one pass.

```python
import meshioplusplus as mp

mesh = mp.read("flow.vtu")
out = mp.vortex_criteria(mesh, "U")                      # cell_data["vortex:q"], ...

out, report = mp.vortex_criteria(mesh, "U", criteria=["lambda2", "wall_shear"],
                                 viscosity=1.8e-5, wall_regions=["blade"],
                                 return_report=True)
out.point_data["vortex:tau_w"]                           # |tau| at the wall's points
report["wall_force"]                                     # friction force on the blade
```

## The criteria

With `G_ij = ∂u_i/∂x_j`, `S = (G + Gᵀ)/2` and `Ω = (G − Gᵀ)/2`:

| Criterion | Array | Value | A vortex is where |
| --- | --- | --- | --- |
| `q` | `vortex:q` | `(‖Ω‖² − ‖S‖²)/2` ([Hunt, Wray and Moin 1988](./references.md#hunt-et-al-1988)) | it is positive |
| `lambda2` | `vortex:lambda2` | the middle eigenvalue of `S² + Ω²` ([Jeong and Hussain 1995](./references.md#jeong-and-hussain-1995)) | it is negative |
| `delta` | `vortex:delta` | `(Q/3)³ + (det G/2)²` ([Chong, Perry and Cantwell 1990](./references.md#chong-et-al-1990)) | it is positive |
| `enstrophy` | `vortex:enstrophy` | `‖∇×u‖²/2` | |
| `helicity` | `vortex:helicity` | `u·(∇×u) / (‖u‖ ‖∇×u‖)`, in [−1, 1] | it is near ±1 |
| `wall_shear` | `vortex:wall_shear`, `vortex:tau_w` | the stress vector on the walls, and its length | |

`vortex:q` and `vortex:lambda2` are `gradient`'s own values, bit for bit. Δ is the form for an incompressible flow. The helicity is 0 where the velocity or the vorticity is. The values are as exact as the gradient under them: exact for a velocity that is linear in space, first order otherwise. `location="point"` averages the cells around each point.

## Wall shear

On each wall facet, with `n` the unit normal into the fluid, `τ = 2μ (S n − (n·S n) n)`: the tangential viscous traction the fluid exerts on the wall, which is `μ ∂u_t/∂n` over a no-slip wall. `2μS` is the viscous stress of a Newtonian fluid; the factor 2 cancels the half in `S`.

The gradient of the cell next to a wall is the gradient at its centre, not on the wall, and using it makes the shear wrong by the cell's height. The wall shear therefore takes its gradient from the quadratic fitted over the patch of cells around each wall point, the recovery of [`estimate_error`'s `spr` method](./error.md#patch-recovery-spr). That is exact for a quadratic velocity profile, such as Poiseuille's, on any mesh.

`wall_regions` names [`Side` regions](./regions.md); without it every outer facet is a wall, inlets and outlets included. The point arrays hold the area-weighted mean over the wall facets at each point and NaN away from the walls. With `wall_facets` the wall also comes back as cells tagged [`meshio:side_of`](./mesh_data_model.md#facet-data), in the region `vortex:wall`, with the stress of each facet. In 2-D the facets are edges and the area is a length.

## Options and report

| Option | Default | Meaning |
| --- | --- | --- |
| `velocity` | required | The 2- or 3-component point field. |
| `criteria` | every one but `wall_shear` | Of q, lambda2, delta, enstrophy, helicity, wall_shear, all; none is every one but wall_shear. |
| `method` | `"green-gauss"` | "green-gauss" or "least-squares". |
| `location` | `"cell"` | Where the criteria go: "cell" or "point". |
| `viscosity` | `1.0` | The dynamic viscosity of the wall shear. |
| `wall_regions` | none | The side regions that are walls; none is every outer facet. |
| `wall_facets` | `False` | Also return the walls as cells, with their own stress. |
| `overwrite` | `False` | Replace existing vortex:* arrays. |

| Report field | Meaning |
| --- | --- |
| `num_skipped` | Cells without a gradient (NaN). |
| `num_fallback` | Cells where least squares fell back. |
| `num_wall_facets` | Wall facets with a stress. |
| `num_wall_skipped` | Wall facets without one. |
| `wall_area` | The area of the wall facets. |
| `wall_force` | The integral of the wall shear stress. |

## Results

Every criterion is exact for a linear velocity on any mesh, and the wall shear for a quadratic one: a plane Poiseuille flow gives `4 μ U` on both walls to 1e-9 on an irregular mesh. The largest error of Q for a Burgers vortex, on n × n hexahedra, falls with the square of the size:

| n | Error of Q |
| --- | --- |
| 16 | 0.0885 |
| 32 | 0.0236 |
| 64 | 0.0060 |

![Q isosurface and stagnation points of an ABC flow](/images/math_vortex.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `vortex_criteria(mesh, velocity, *, criteria=None, method="green-gauss", location="cell", viscosity=1.0, wall_regions=None, wall_facets=False, overwrite=False, return_report=False)` |
| Pipeline | `{"Op": "VortexCriteria", "Velocity": "U"}`; keys `Velocity`, `Criteria`, `Method`, `Location`, `Viscosity`, `WallRegions`, `WallFacets`, `Overwrite`; counters `NumSkipped`, `NumFallback`, `NumWallFacets`, `NumWallSkipped`, `WallArea` |
| Both CLIs | `meshioplusplus vortex-criteria IN OUT --velocity U [--criteria A,B] [--method NAME] [--location NAME] [--viscosity X] [--wall-regions A,B] [--wall-facets] [--overwrite] [--json]` |
| C | `mio_vortex_criteria_opts_init(&o); o.velocity = "U"; mio_mesh* out = mio_vortex_criteria(mesh, &o, &report);` |
| Fortran | `out = m%vortex_criteria('U', report=rep, stat=ierr)` |
| Julia | `r = vortex_criteria(mesh, "U"; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_vortex_criteria(mesh, "U", ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.vortex_criteria(mesh, 'U', 'name', value, ...)`; `r.mesh`, ... |
| Rust | `vortex_criteria(&mesh, &VortexCriteriaOptions { velocity: "U", ..Default::default() })?` |
| WASM | `m.vortexCriteria(mesh, {velocity: 'U'})` |
| MCP | tool `vortex_criteria(input_path, output_path, velocity, ...)` |

The numpy twin (`_vortex_criteria.py`) covers the cells `gradient`'s does and agrees to rounding.
