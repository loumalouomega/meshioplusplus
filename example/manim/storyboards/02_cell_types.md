# Cell types and node ordering

A cell is a type name and a list of points, and the order of that list carries the shape. Accompanies [cell types](../../../doc/cell_types.md) and [node ordering](../../../doc/node_ordering.md).

Poster: `Numbering`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Cell types and node ordering |  |
| `Linear` | 10 | Triangle, quadrilateral, tetrahedron, pyramid, wedge, hexahedron, with their names | Six linear cells: their nodes are their corners. | `mio.reference_cells(["triangle", ..., "hexahedron"])` |
| `Orders` | 14 | One hexahedron with 8, 20, 27 and 64 nodes | Higher orders add nodes: {counts} for one hexahedron. | `mio.convert_cells(mesh, "elevate", order=2)` |
| `Numbering` | 14 | The same ten-node tetrahedron numbered by VTK and by Gmsh; the nodes that differ in orange | Formats number them differently: Gmsh swaps nodes {first} and {second}. |  |
| `Folded` | 14 | A quadrilateral read in the right order and in the wrong one | The wrong order folds the cell: its area goes from {good} to {bad}. | `mio.attach_quality(mesh)` |
| `End` | 8 | The code below | meshio++ reorders the nodes for each format. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.box((4, 4, 4))
curved = mio.convert_cells(mesh, "elevate", order=2, full=False)
curved.write("box.msh")
```
