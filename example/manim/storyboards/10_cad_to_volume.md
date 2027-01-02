# From CAD to a volume mesh

A CAD model has faces and no cells. Three steps give it cells. Accompanies [meshing a CAD surface](../../../doc/mesh_cad.md), [boundary layers](../../../doc/boundary_layer.md) and [tetrahedralize](../../../doc/tetrahedralize.md).

Poster: `Volume`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | From CAD to a volume mesh |  |
| `Faces` | 12 | The faces of the model appear one after the other, each in its colour | The model has {faces} faces; each one is cut into triangles that meet at its edges. | `mio.mesh_cad_surface(model, 0.35)` |
| `Layers` | 14 | The boundary layer inside the wall, cut open | Thin wedges along the wall resolve what happens near it: {layers} layers. | `mio.boundary_layer(skin, 0.03, reverse=True)` |
| `Volume` | 14 | The tetrahedra, whole, then cut open, then shrunk apart | {cells} tetrahedra fill the inside and keep the triangles of the surface. | `mio.tetrahedralize(skin, backend="native")` |
| `End` | 8 | The code below | From faces to cells. |  |

## Code

```python
import meshioplusplus as mio

model = mio.read("part.cad.json")
skin = mio.mesh_cad_surface(model, 0.35, edges=False)
mio.tetrahedralize(skin).write("part.vtu")
```
