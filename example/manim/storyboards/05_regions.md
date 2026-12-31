# Regions and sets

Names for parts of a mesh: some of its points, cells or sides. Accompanies [regions](../../../doc/regions.md).

Poster: `Cells`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Regions and sets |  |
| `Sides` | 14 | A box whose sides light up one after the other, with their names | A side region names faces: a box comes with {count} of them. | `mio.box((6, 4, 3)).regions` |
| `Cells` | 12 | Three groups of cells in three colours | A cell region names cells: here one per material. | `mesh.regions.append(mio.Region("steel", "cell", cells))` |
| `Exploded` | 14 | The three groups move apart | A named part can be shown, cut out or solved for on its own. | `mio.crop(mesh, where=("material", "==", 0))` |
| `End` | 8 | The code below | Names travel with the mesh, from file to file. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.box((6, 4, 3))
print([region.name for region in mesh.regions])
mesh.write("box.vtu")
```
