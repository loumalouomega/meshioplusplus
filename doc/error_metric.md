# Metric from a field's error

`error_metric(mesh, "u", target_vertices)` sizes a mesh for one field: it recovers the field's Hessian patch by patch and turns it into the anisotropic metric that spends `target_vertices` where the interpolation error is. The result is the `point_data` array [`adapt`](./mmg.md) reads, so a shock comes out with cells that are thin across it and long along it.

```python
import meshioplusplus as mp

mesh = mp.read("flow.vtu")                                     # point_data["u"]
out, report = mp.error_metric(mesh, "u", 20000, hmin=1e-3, gradation=1.5,
                              return_report=True)
report["complexity"], report["max_anisotropy"]
adapted = mp.adapt(out, metric="metric")                       # needs the MMG backend
```

## What it computes

1. **Recover the Hessian.** Around each point a quadratic is fitted by least squares to the field over the patch of cells, the recovery of [`estimate_error`'s `spr` method](./error.md#patch-recovery-spr). Its second derivatives are the Hessian `H`, exact for a quadratic field on any mesh and up to the boundary.
2. **Take absolute eigenvalues.** `|H| = R |Λ| Rᵀ` measures how fast the error of a linear interpolant grows in each direction, whatever the sign of the curvature.
3. **Normalise.** The optimum of the L^p norm of the interpolation error for `N` vertices (Loseille and Alauzet, "Continuous mesh framework part I", SIAM J. Numer. Anal. 49, 2011) is `M = N^(2/d) (∫ det|H|^(p/(2p+d)))^(−2/d) det|H|^(−1/(2p+d)) |H|`.
4. **Clamp and grade**, exactly as [`prepare_metric`](./metric.md#the-stages) does, which runs these last two stages.

`hmax` defaults to the diagonal of the mesh's box. A field that is linear along some direction asks for no size at all there, so some limit is needed for the metric to stay positive definite. Clamping and gradation move the complexity off the target, and `complexity` reports where it ended.

The metric has six components (`m11 m21 m22 m31 m32 m33`) on a volume mesh or on a surface in space, and three on a planar mesh: the widths `adapt` takes. For several fields, or the components of a vector, write one metric each and intersect them with [`prepare_metric`](./metric.md).

## Options and report

| Option | Default | Meaning |
| --- | --- | --- |
| `array` | required | The one-component point field. |
| `target_vertices` | required | The vertex count to aim at. |
| `norm` | `2.0` | The L^p norm of the error (at least 1); 0 is infinity. |
| `hmin` | `0.0` | The smallest size asked; 0 open. |
| `hmax` | `0.0` | The largest; 0 is the mesh's diagonal. |
| `gradation` | `0.0` | The largest growth per unit length (> 1); 0 skips. |
| `output` | `"metric"` | The metric's point-data name. |
| `overwrite` | `False` | Replace an existing array of that name. |

| Report field | Meaning |
| --- | --- |
| `complexity` | Integral of sqrt(det M), about the vertices a mesher makes. |
| `max_anisotropy` | The greatest ratio of two sizes at one point. |
| `num_graded` | Points the gradation changed. |
| `num_unrecovered` | Points without a recovered Hessian. |

A point whose Hessian could not be recovered takes the coarsest size and is counted. A field without curvature anywhere is an error, since every size would be a guess.

## Results

For `x² − 2xy + 3z²` on an irregular mesh the metric is the exact `|H|`, scaled, at every point to 1e-8. For `tanh((x − ½) / 0.1)` on a cube of 16³ cells the sizes at the layer differ by more than 100 to 1.

With MMG 5.8.0 that metric (`hmin=0.002`, `hmax=0.3`, `gradation=2`) gives tetrahedra 21 times wider than thick (median) in the layer. A layer thinner than a cell of the starting mesh needs a few rounds of adapting and sampling the field again. `tanh((x − ½) / 0.02)` for 5,000 vertices, with `hgrad=5`:

| Round | Points | Median width over thickness in the layer |
| --- | --- | --- |
| 1 | 8,090 | 2.9 |
| 2 | 8,867 | 7.0 |
| 3 | 12,606 | 24.2 |
| 4 | 10,575 | 28.4 |

`complexity` is what the metric asks for after `hmin` and `hmax`, and a mesher makes more points than that: MMG's own gradation, 1.3 by default, spreads the thin sizes over a wide band, and the first round makes 24,456 points without `hgrad` and 8,090 with `hgrad=5`.

MMG is an [optional backend](./mmg.md); without it the metric can still be written to a Medit `.sol` file for another mesher.

![The cell shapes the metric asks for across a curved front](/images/math_metric_ellipses.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `error_metric(mesh, array, target_vertices, *, norm=2.0, hmin=0.0, hmax=0.0, gradation=0.0, output="metric", overwrite=False, return_report=False)` |
| Pipeline | `{"Op": "ErrorMetric", "Array": "u", "TargetVertices": 20000.0}`; keys `Array`, `TargetVertices`, `Norm`, `Hmin`, `Hmax`, `Gradation`, `Output`, `Overwrite`; counters `Complexity`, `MaxAnisotropy`, `NumGraded`, `NumUnrecovered` |
| Both CLIs | `meshioplusplus error-metric IN OUT --array u --target-vertices 20000.0 [--norm X] [--hmin X] [--hmax X] [--gradation X] [--output NAME] [--overwrite] [--json]` |
| C | `mio_error_metric_opts_init(&o); o.array = "u"; o.target_vertices = 20000.0; mio_mesh* out = mio_error_metric(mesh, &o, &report);` |
| Fortran | `out = m%error_metric('u', 20000d0, report=rep, stat=ierr)` |
| Julia | `r = error_metric(mesh, "u", 20000.0; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_error_metric(mesh, "u", 20000.0, ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.error_metric(mesh, 'u', 20000.0, 'name', value, ...)`; `r.mesh`, ... |
| Rust | `error_metric(&mesh, &ErrorMetricOptions { array: "u", target_vertices: 20000.0, ..Default::default() })?` |
| WASM | `m.errorMetric(mesh, {array: 'u', targetVertices: 20000.0})` |
| MCP | tool `error_metric(input_path, output_path, array, target_vertices, ...)` |

There is no numpy twin (the `prepare_metric` precedent).
