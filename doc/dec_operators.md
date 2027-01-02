# Discrete exterior calculus and the Hodge decomposition

`dec_operators(mesh)` returns the gradient, curl and divergence of a triangle or tetrahedral mesh as sparse matrices whose products vanish exactly, with the Hodge stars that carry its metric. `helmholtz_hodge(mesh, "u")` uses them to split a vector field into a gradient, a curl and a harmonic part.

```python
import meshioplusplus as mp

dec = mp.dec_operators(mesh)
circulation = dec["d1"] @ (dec["d0"] @ phi)             # exactly 0
laplacian = dec["d0"].T @ scipy.sparse.diags(dec["star1"]) @ dec["d0"]

out, report = mp.helmholtz_hodge(mesh, "U", return_report=True)
out.cell_data["U:exact"], out.cell_data["U:coexact"]    # compressible, rotational part
report["energy_exact"] / report["energy"]
```

## Forms and derivatives

A 0-form has one value per point, a 1-form one per edge (the integral along it), a 2-form one per face (the flux through it) and a 3-form one per tetrahedron. The exterior derivatives are signed incidence matrices with entries ±1:

- `d0` (edges × points), the gradient: the value at an edge's end minus the one at its start;
- `d1` (faces × edges), the curl: the circulation around each face;
- `d2` (tetrahedra × faces), the divergence: the flux out of each tetrahedron, without rows on triangles.

`d1 d0` and `d2 d1` are zero exactly, not to rounding: the curl of a gradient and the divergence of a curl vanish, which [`gradient`](./gradient.md)'s cell derivatives only approximate.

Edges run from the lower to the higher point index, in lexicographic order. On triangles the faces are the triangles with their own winding. On tetrahedra they are the distinct triangles in lexicographic order of their sorted points, wound in that order.

## Hodge stars

A diagonal star is the measure of the dual cell over that of the simplex. `star0` to `star3` are the diagonals.

| `star` | Points | Edges | Faces of tetrahedra |
| --- | --- | --- | --- |
| `cotan` | barycentric | the cotangent weights | barycentric |
| `circumcentric` | Voronoi | Voronoi | Voronoi |
| `barycentric` | barycentric | barycentric | barycentric |

With `cotan`, `d0ᵀ ⋆₁ d0` is the cotangent Laplacian of [`mesh_operator`](./mesh_operator.md). On triangles its edge star is the circumcentric one. On tetrahedra the two differ, and only `cotan` gives that Laplacian. Both are zero or negative where a simplex is obtuse. `positive=True` raises every entry to at least a thousandth of the barycentric one, which is always positive, at the price of that identity on those edges.

`dec_operators` returns a dictionary: `dim`, `edges`, `faces`, `d0`, `d1`, `d2` (SciPy CSR when SciPy is installed, else `(indptr, indices, values, shape)`), `star0` to `star3`, `num_clamped` (entries `positive` raised) and `num_degenerate` (cells without a measure, which are in the incidences but not in the stars).

## The Hodge decomposition

A 1-form `ω` splits into three parts, orthogonal in `⟨a, b⟩ = aᵀ ⋆₁ b`:

- `exact`: `d0 φ`, the gradient of a potential, which has all of the divergence;
- `coexact`: the part from a stream function or vector potential, which has all of the curl;
- `harmonic`: the rest, with neither. It is zero on a domain without holes when the field does not flow through the boundary, and otherwise carries the circulation around the holes and the flow through.

`location` says what the field is: a vector array at the points or the cells, turned into a 1-form by integrating along each edge, or with `"field"` a `field_data` array that is a 1-form already, one value per edge in the order of `dec_operators`. The star is used with `positive`, so the inner product is a true one on any mesh, and `num_clamped` says how many entries that touched. On a structured grid of right triangles the diagonals have a weight of zero, and raising them moves the energies by about 0.1%. On a mesh with many obtuse angles the total is a coarser estimate of `∫‖u‖²`; the split stays orthogonal.

| Array | Where | Meaning |
| --- | --- | --- |
| `<u>:exact`, `<u>:coexact`, `<u>:harmonic` | cells | the parts as vectors at the centroids |
| `<u>:exact`, `<u>:coexact`, `<u>:harmonic` | `field_data` | the 1-forms, one value per edge |
| `<u>:potential` | points | `φ`, zero at the lowest-numbered point of each connected piece |
| `<u>:divergence` | points | the divergence |
| `<u>:curl` | cells | the curl |
| `<u>:stream` | triangles | the stream function of the coexact part |

| Option | Default | Meaning |
| --- | --- | --- |
| `array` | required | The vector field, or an edge form. |
| `location` | `"point"` | "point", "cell", or "field" for one value per edge. |
| `star` | `"cotan"` | "cotan", "circumcentric" or "barycentric". |
| `tolerance` | `1e-13` | The relative residual iterative solves stop at. |
| `overwrite` | `False` | Replace existing output arrays. |

| Report field | Meaning |
| --- | --- |
| `energy` | The squared norm of the field. |
| `energy_exact` | Of its gradient part. |
| `energy_coexact` | Of its curl part. |
| `energy_harmonic` | Of the rest. |
| `num_edges` | Edges of the mesh. |
| `num_clamped` | Star entries raised to keep the star positive. |

The three energies add up to `energy`.

## Results

`d1 d0` and `d2 d1` are zero, not merely small. `d0ᵀ ⋆1 d0` is the Laplacian of [`mesh_operator`](./mesh_operator.md) to 1e-12.

A sampled gradient field on a triangulated square is exact but for 3e-8 of its energy at 16 × 16 squares, and 1e-10 at 64 × 64; a rotated gradient tangent to the boundary is coexact but for 1e-7. The flow around the axis of a torus is neither: of an energy of 14.69 on 3,600 triangles, 3e-12 is exact, 2e-8 coexact, and the rest harmonic.

![The exact part of a field on a torus](/images/math_hodge_exact.png)

![The harmonic part of a field on a torus](/images/math_hodge_harmonic.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

### `helmholtz_hodge`

| Surface | Call |
| --- | --- |
| Python | `helmholtz_hodge(mesh, array, *, location="point", star="cotan", tolerance=1e-13, overwrite=False, return_report=False)` |
| Pipeline | `{"Op": "HelmholtzHodge", "Array": "U"}`; keys `Array`, `Location`, `Star`, `Tolerance`, `Overwrite`; counters `Energy`, `EnergyExact`, `EnergyCoexact`, `EnergyHarmonic`, `NumEdges`, `NumClamped` |
| Both CLIs | `meshioplusplus helmholtz-hodge IN OUT --array U [--location NAME] [--star NAME] [--tolerance X] [--overwrite] [--json]` |
| C | `mio_helmholtz_hodge_opts_init(&o); o.array = "U"; mio_mesh* out = mio_helmholtz_hodge(mesh, &o, &report);` |
| Fortran | `out = m%helmholtz_hodge('U', report=rep, stat=ierr)` |
| Julia | `r = helmholtz_hodge(mesh, "U"; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_helmholtz_hodge(mesh, "U", ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.helmholtz_hodge(mesh, 'U', 'name', value, ...)`; `r.mesh`, ... |
| Rust | `helmholtz_hodge(&mesh, &HelmholtzHodgeOptions { array: "U", ..Default::default() })?` |
| WASM | `m.helmholtzHodge(mesh, {array: 'U'})` |
| MCP | tool `helmholtz_hodge(input_path, output_path, array, ...)` |

### `dec_operators`

| Surface | Call |
| --- | --- |
| Python | `dec_operators(mesh, *, star="cotan", positive=False, sparse=None)` |
| Python CLI | `meshioplusplus dec-operators IN OUT.npz [--star NAME] [--positive] [--json]` |
| C | `mio_dec* dec = mio_dec_operators(mesh, &o);` then `mio_dec_edges`, `mio_dec_faces`, `mio_dec_derivative`, `mio_dec_star`, and `mio_dec_free` |
| Fortran | `dec = mio_dec_operators(m, star='cotan', stat=ierr)`; `dec%d0`, `dec%star1`, ... |
| Julia | `dec = dec_operators(mesh; star="cotan")`; `dec.d0`, `dec.star1`, ... |
| R | `dec <- mio_dec_operators(mesh, star = "cotan")`; `dec$d0`, `dec$star1`, ... |
| Octave / MATLAB | `dec = mio.dec_operators(mesh, 'star', 'cotan')`; `dec.d0`, `dec.star1`, ... |
| Rust | `dec_operators(&mesh, "cotan", false)?`; `derivatives[0]`, `stars[1]`, ... |
| WASM | `m.decOperators(mesh, {star: 'cotan'})`; `d0`, `star1`, ... |
| MCP | tool `dec_operators(input_path, output_path, star, positive)`; the matrices go to an .npz |

The matrices have no pipeline step, since a step's output is a mesh, and the native command line has no `.npz` writer. There is no numpy twin.
