# Partitioning

Cutting a mesh so that several processes can share the work. Accompanies [partition](../../../doc/partition.md) and [ghost layers](../../../doc/ghosts.md).

Poster: `Apart`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Partitioning |  |
| `Parts` | 12 | A disk takes four colours | {parts} parts of {sizes} cells. | `mio.partition_labels(mesh, 4)` |
| `Apart` | 14 | The parts move apart; the edges they were cut along are marked | Only {cut} of {edges} edges are shared by two parts: that is what they exchange. | `mio.partition(mesh, 4)` |
| `Ghosts` | 14 | One part alone, then with the ring of its neighbours' cells, translucent | A ghost layer copies the neighbours' cells: {own} of its own and {ghost} copies. | `mio.partition(mesh, 4, ghost_layers=1)` |
| `End` | 8 | The code below | One piece per process. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.read("part.vtu")
for rank, piece in enumerate(mio.partition(mesh, 4, ghost_layers=1)):
    piece.write(f"part_{rank}.vtu")
```
