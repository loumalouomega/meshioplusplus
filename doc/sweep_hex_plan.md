# Swept hexahedra: design notes

The design pass of roadmap 16.3. The operation is [`sweep_hex`](./sweep_hex.md).

## The problem

Meshing any CAD solid with hexahedra alone is an open problem and a [non-goal](./roadmap.md#non-goals-and-decisions-taken). A solid with two caps of the same topology, joined by walls, is not: the mesh of one cap can be swept to the other. What is left is where the inner points go.

## Decisions

**The input is a skin.** Two named cell regions and a wall of quads. Where the skin comes from is not the operation's concern: a transfinite wall and a free cap, or a scan remeshed by hand. The number of layers and their spacing are read from the wall, so there is no option for them.

**The wall must be layers.** Each loop of the source's rim is walked quad by quad. A wall that is not a stack of rings of quads has no single number of layers, so it is refused, with the face or point that breaks it. Submapping a wall of several logical sides would lift that; nothing asked for it yet.

**Matching the caps.** The rims correspond through the wall. From there the cells of the two caps are matched outward in, edge by edge. This is a comparison, not a search: it either fits or it does not. When it does not, the source is copied, and its points projected to the target's own surface.

**Inner points.** Mean value coordinates of each inner point in its neighbours, measured on the source, give one sparse matrix for all layers, solved for each layer. Harmonic (cotangent) weights can be negative on obtuse triangles and put a point outside a concave section. Mean value weights are positive on triangles and quads that are star-shaped about the point.

On a curved cap the averages fall short of the point by a residual. It is carried through the layers turned and scaled by the best similarity between the source's rim and the layer's, so a dome stays a dome.

**From both ends.** Placing from the source alone misses the target. Both placements are made and blended by the arc length travelled along the wall.

**Untangling last.** A concave section that turns sharply can still fold a cell. `untangle` moves the inner points alone; the skin never moves.

## Left out

- Several sources or targets (multi-sweeping).
- Choosing the caps: they are named by the caller.
- Curved cells: raise the result with [`convert_cells`](./convert_cells.md), project it to the CAD and [untangle it](./untangle_curved.md).

## References

[Blacker 1996](./references.md#blacker-1996); [Floater 2003](./references.md#floater-2003); [Staten et al. 1999](./references.md#staten-et-al-1999).
