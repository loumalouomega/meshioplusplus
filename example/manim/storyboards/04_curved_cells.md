# Curved cells

Straight edges cut corners; a few more nodes per cell follow the boundary. Accompanies [cell conversion](../../../doc/convert_cells.md) and [tessellation](../../../doc/tessellation.md).

Poster: `Curved`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Curved cells |  |
| `Straight` | 12 | Six straight triangles inside a circle | Six straight triangles miss {error} of a circle's area. | `mio.disk(1.0, 1, cell_type="triangle")` |
| `Curved` | 14 | The same six triangles with order 2, then 3, their nodes shown | With curved edges the same six cells miss {second}, then {third}. | `mio.disk(1.0, 1, cell_type="triangle", order=2)` |
| `Displayed` | 14 | The curved triangles cut into flat ones, finer and finer | A screen draws flat triangles, so a curved cell is cut up for display only. | `mio.tessellate(mesh, levels=3)` |
| `End` | 8 | The code below | Fewer cells, a better boundary. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.disk(1.0, 1, cell_type="triangle", order=2)
shown = mio.tessellate(mesh, levels=3).mesh
shown.write("disk.vtu")
```
