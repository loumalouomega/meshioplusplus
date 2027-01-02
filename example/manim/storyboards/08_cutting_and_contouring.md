# Cutting and contouring

Three ways to see inside a volume. Accompanies [clip](../../../doc/clip.md), [slice](../../../doc/slice.md) and [isosurface](../../../doc/isosurface.md).

Poster: `Contoured`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Cutting and contouring |  |
| `Cropped` | 14 | A box coloured by a field, then without the cells of one corner | Taking whole cells away shows the values inside. | `mio.crop(mesh, plane=((0.5, 0.5, 0.5), (0, -1, 0)))` |
| `Sliced` | 14 | A plane moves through the outline of the box, coloured | A slice is a new surface mesh with the field on it. | `mio.slice(mesh, origin=(0, 0, 0.5), normal=(0, 0, 1))` |
| `Contoured` | 14 | The surface of one value grows from the centre | An isosurface joins the points where the field has one value: now {value}. | `mio.isosurface(mesh, "distance", 0.45)` |
| `End` | 8 | The code below | Whole cells, a plane, or one value. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.read("result.vtu")
mio.slice(mesh, origin=(0, 0, 0.5), normal=(0, 0, 1)).write("slice.vtu")
mio.isosurface(mesh, "p", 0.4).write("contour.vtu")
```
