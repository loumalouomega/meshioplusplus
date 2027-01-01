# Mortar interface

`mortar_interface(slave, master)` couples two surface meshes that do not match: it cuts every facet of one against the facets of the other, integrates over the overlaps, and returns the sparse matrix `p` that carries a point field from the master to the slave without losing any of it. That is what fluid–structure coupling, conjugate heat transfer, sliding meshes and domain decomposition need, where picking the value at the nearest point (`transfer_operator`) does not keep the integral.

```python
import meshioplusplus as mp

fluid, solid = mp.read("fluid.vtu"), mp.read("solid.vtu")
r = mp.mortar_interface(solid, fluid, slave_region="wet", master_region="wall")
solid.point_data["p"] = r["p"] @ fluid.point_data["pressure"]
r["overlap_area"] / r["slave_area"]                     # 1.0: fully covered
```

The matrices are SciPy CSR when SciPy is installed, else `(indptr, indices, values, shape)`. Rows and columns are the points of the whole meshes, so they apply to `point_data` as it is; a point off the interface has an empty row or column.

## What it computes

For a field `u` on the master, the mortar projection finds the slave values `P u` with `∫ ψᵢ (P u) dA = ∫ ψᵢ u dA` for every slave point `i`, the integrals over the overlap. With `Nⱼ` the linear shape functions (bilinear on quads) of either side, that is `M P = D`:

- `d` is `Dᵢⱼ = ∫ ψᵢ Nⱼ`, slave × master points;
- `m` is `Mᵢₖ = ∫ ψᵢ Nₖ`, slave × slave points;
- `p` is `M⁻¹ D`.

`basis="dual"` takes multiplier functions `ψ` biorthogonal to the slave's shape functions (Wohlmuth, "A mortar finite element method using dual spaces for the Lagrange multiplier", SIAM J. Numer. Anal. 38, 2000), built facet by facet over the part of it that is covered. `M` is then diagonal and `P` is sparse. `basis="standard"` takes `ψᵢ = Nᵢ`. `M` is then the consistent mass matrix, and `P` would be dense, so it is left empty: solve with `m` instead.

**The overlaps.** Each slave facet is taken in the plane through its centroid. The master facets that face it within `normal_angle` and lie within `max_gap` are projected onto that plane along its normal and clipped against it. The overlap polygon is split into triangles, each with a Dunavant rule exact to `order`.

**What is exact.** Between flat surfaces, everything: `p` reproduces constant and linear fields, and the integral of `p u` over the slave is the integral of `u` over the master. Between two tessellations of a curved surface the facets do not touch and their areas differ. Constants still come across exactly, but a linear field and the integral carry the error of the tessellations, `O(h²)`.

## The surfaces

`slave_region` and `master_region` name a `Side` region or a `Cell` region of 2-D cells. Without a name a side is the mesh's 2-D cells or, when it has none, the outer facets of its volume cells. Only the corners of a higher-order facet are used.

A slave facet that hangs over the edge of the master is integrated over the part that is covered (`num_partial`), so its rows of `p` still sum to one. A point no overlap reaches has an empty row (`num_uncovered`).

## Options and report

| Option | Default | Meaning |
| --- | --- | --- |
| `slave_region` | `""` | The slave surface's side or cell region; empty is all of it. |
| `master_region` | `""` | The same for the master. |
| `basis` | `"dual"` | "dual" or "standard". |
| `max_gap` | `0.0` | The greatest distance between the surfaces; 0 is a tenth of the mean edge. |
| `normal_angle` | `45.0` | The greatest angle between facets, in degrees. |
| `order` | `0` | The degree of the quadrature; 0 picks it. |
| `return_quadrature` | `False` | Also return the quadrature points. |

| Report field | Meaning |
| --- | --- |
| `num_slave_facets` | Facets of the slave surface. |
| `num_master_facets` | Facets of the master surface. |
| `num_pairs` | Pairs of facets that overlap. |
| `num_quadrature` | Quadrature points on them. |
| `num_partial` | Slave facets covered less than their area. |
| `num_uncovered` | Slave points no overlap reaches. |
| `num_lumped` | Facets that fell back to lumped functions. |
| `slave_area` | The area of the slave surface. |
| `master_area` | The area of the master surface. |
| `overlap_area` | The area of the overlaps. |
| `gap` | The greatest distance found. |
| `max_gap` | The limit it was held to. |

The result also has `p`, `d`, `m` and `quadrature`: `None`, or with `return_quadrature` a mesh of `vertex` cells for an assembly of your own, with the point data `mortar:weight`, `mortar:slave_cell`, `mortar:master_cell`, `mortar:xi_slave`, `mortar:xi_master` (the reference coordinates in each facet) and `mortar:gap`.

## Results

Between two flat rings cut differently, `p` reproduces a linear field to 1e-15 and keeps the integral to 1e-12. A cylinder of quadrilaterals against one of triangles turned by 37 degrees, coordinates carried across:

| Slave / master facets around | Largest row-sum error | Largest coordinate error |
| --- | --- | --- |
| 24 / 60 | 1.1e-15 | 4.8e-3 |
| 48 / 120 | 1.8e-15 | 1.2e-3 |
| 96 / 240 | 2.0e-15 | 3.0e-4 |

![A field carried between two cylinders that do not match](/images/math_mortar.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

| Surface | Call |
| --- | --- |
| Python | `mortar_interface(slave, master, *, slave_region="", master_region="", basis="dual", max_gap=0.0, normal_angle=45.0, order=0, return_quadrature=False, sparse=None)` |
| Python CLI | `meshioplusplus mortar-interface SLAVE MASTER OUT.npz [--slave-region NAME] [--master-region NAME] [--basis NAME] [--max-gap X] [--normal-angle X] [--order N] [--quadrature MESH] [--json]` |
| C | `mio_mortar_interface_opts_init(&o); mio_mortar_interface(slave, master, &o, &d, &m, &p, &quadrature, &report);` |
| Fortran | `call mio_mortar_interface(slave, master, d, m, p, stat=ierr)` |
| Julia | `r = mortar_interface(slave, master; kwargs...)`; `r.p`, `r.d`, `r.m`, ... |
| R | `r <- mio_mortar_interface(slave, master, ...)`; `r$p`, ... |
| Octave / MATLAB | `r = mio.mortar_interface(slave, master, 'name', value, ...)`; `r.p`, ... |
| Rust | `mortar_interface(&slave, &master, &MortarInterfaceOptions { ..Default::default() })?` |
| WASM | `m.mortarInterface(slave, master, {})` |
| MCP | tool `mortar_interface(slave_path, master_path, output_path, ...)`; the matrices go to an .npz |

The command writes an `.npz` with `p_indptr`, `p_indices`, `p_values`, `p_shape` and the same for `d` and `m`. The matrices have no pipeline step, since a step's output is a mesh, and the native command line has no `.npz` writer. There is no numpy twin.
