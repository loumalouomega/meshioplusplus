# Curved untangling: design notes

The design pass of roadmap 16.1. The operations are [`check_curved_jacobian` and `untangle_curved`](./untangle_curved.md).

## The problem

Curving a mesh onto its geometry bends the edges on the boundary and leaves the rest straight, so cells near it fold. Sampling the determinant at quadrature points misses a fold between them, and a solver that then meets it stops. Two things are needed: a proof for the whole cell, and a way to move the nodes until it holds.

## Decisions

**The proof.** The determinant of a cell of order `p` is a polynomial, of degree `3(p - 1)` on a tetrahedron, `3p - 1` along each side of a hexahedron, and `3p - 2` over a wedge's triangle by `3p - 1` along it. Its Bernstein coefficients come from its values on the equispaced lattice of its degree, one factor at a time, and de Casteljau splitting closes the gap between the bounds. The alternative, a sparse product of the coefficients of the three gradients, avoids the inverse of the Bernstein matrix but needs a table per triple of nodes: far larger, and slower for hexahedra.

**Round-off.** The inverse amplifies round-off, up to about 1e-5 of the largest coefficient on hexahedra of order 4. A tolerance of zero called valid cells folded and the reverse, so each table carries an estimate and a sign within it is undecided.

**Order 4 is the limit.** A hexahedron of order 5 would have 3,375 coefficients, and the round-off grows with the degree.

**The objective.** The moving barrier of Toulorge and others on the coefficients themselves, rather than on sampled determinants: what is optimised is what is proved. The coefficients are cubic in the nodes of a cell but affine in the place of any one, so a node's gradient and its step are exact and cheap.

**The solver.** One node at a time, coloured, with a damped Newton step on three unknowns. L-BFGS over patches needs global sums, whose order would tie the result to the number of threads. Nodes that are not corners move first: they touch few cells, and most folds end there.

**The boundary.** Fixed by default. Sliding over CAD faces belongs to `mesh_cad_surface`, which has the face and the parameters of every node; a mesh read from a file does not. The barrier takes a callback for how a node may move, and the CAD mesher passes one that stays on the face.

## Where nodes are not enough

An element that spans too much of a tightly curved face is folded whatever its nodes do, because its corners fix the determinant there. On the CAD corpus the barrier alone still left 2,231 elements straightened, most of them of this kind. `mesh_cad_surface --untangle` therefore meshes the faces that hold such elements again, smaller there, up to three times, and keeps a round that straightens fewer without failing more faces.

## Curved layers

`boundary_layer` grows its layers from the corners of a quadratic surface as it does from a linear one, then places the middle nodes: a copy of a surface edge takes the surface node's offset, moved with the edge's ends, and an edge along the growth stays straight. A stack of thin layers follows the wall that way. What the check then finds folded is mended with the wall's nodes fixed.

## Left out

- Pyramids, whose Jacobian is rational.
- Moving boundary nodes of a mesh without its CAD.
- Optimising beyond validity: `target` asks for a margin, not for the best shape.

## References

- A. Johnen, J.-F. Remacle and C. Geuzaine, "Geometrical validity of curvilinear finite elements", *J. Comput. Phys.* 233 (2013).
- T. Toulorge, C. Geuzaine, J.-F. Remacle and J. Lambrechts, "Robust untangling of curvilinear meshes", *J. Comput. Phys.* 254 (2013).
- T. Toulorge, J. Lambrechts and J.-F. Remacle, "Optimizing the geometrical accuracy of curvilinear meshes", *J. Comput. Phys.* 310 (2016).
