# What is a mesh?

Points, cells and the values on them: the three arrays everything else in meshio++ works on. Accompanies [the mesh data model](../../../doc/mesh_data_model.md).

Poster: `Fields`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | What is a mesh? |  |
| `Points` | 8 | Points appear on an empty plane | A mesh starts as points: here {points} rows of coordinates. | `mesh.points` |
| `Cells` | 14 | Three points are numbered, a triangle joins them, then all the others follow | A cell names its points. {cells} triangles cover the disk. | `mesh.cells[0].data` |
| `Solid` | 12 | A ball of tetrahedra, whole, then its cells apart | The same two arrays describe a solid: {cells} tetrahedra on {points} points. | `mio.ball(cell_type="tetra")` |
| `Fields` | 14 | A field on the points, then one on the cells, with a colour bar | Values live on points or on cells: {point_values} against {cell_values} numbers. | `mesh.point_data["wave"], mesh.cell_data["wave"]` |
| `End` | 8 | The code below | Two arrays and the values on them. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.Mesh(points=[[0, 0], [1, 0], [0, 1]], cells=[("triangle", [[0, 1, 2]])])
mesh.point_data["wave"] = [0.0, 0.5, 1.0]
mesh.write("triangle.vtu")
```
