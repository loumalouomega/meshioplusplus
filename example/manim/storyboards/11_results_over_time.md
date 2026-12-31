# Results over time

A simulation writes a mesh per step; a vibration needs one shape and a sine. Accompanies [sequences](../../../doc/sequences.md) and [eigenmodes](../../../doc/eigenmodes.md).

Poster: `Modes`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Results over time |  |
| `Played` | 14 | A wave runs over a disk, with a clock and a fixed colour bar | {steps} files, one per step, read as they are needed. | `mio.TimeSeries("ripple_*.vtu")` |
| `Modes` | 18 | A free disk vibrating in three of its modes | Each eigenmode is a shape the disk can ring in, all of it at one pitch. | `mio.laplacian_eigenmodes(mesh, 6)` |
| `End` | 8 | The code below | Steps on disk, or a shape in motion. |  |

## Code

```python
import meshioplusplus as mio

series = mio.TimeSeries("ripple_*.vtu")
print(series.times)
mio.write_sequence("ripple.xdmf", series)
```
