# What makes a good cell

A solver divides by the shape of its cells, so shape is measured. Accompanies [mesh quality](../../../doc/mesh_quality.md).

Poster: `Whole`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | What makes a good cell |  |
| `Stretched` | 12 | A square grows longer and shorter again, its aspect ratio beside it | Stretching a square raises its aspect ratio. | `mio.attach_quality(mesh).cell_data["quality:aspect_ratio"]` |
| `Sheared` | 14 | A square leans until it folds, with its skewness and scaled Jacobian beside it | Leaning lowers the scaled Jacobian; below zero the cell is folded. | `mio.attach_quality(mesh).cell_data["quality:scaled_jacobian"]` |
| `Whole` | 14 | A distorted disk coloured by the shape of its cells, the worst one pointed at | Coloured by shape, the bad cells of a mesh stand out: the worst has {worst}. | `mio.colorize(mesh, "quality:shape")` |
| `End` | 8 | The code below | Measure before you solve. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.attach_quality(mio.read("part.msh"))
print(mio.compute_quality(mesh)["num_inverted"])
mesh.write("quality.vtu")
```
