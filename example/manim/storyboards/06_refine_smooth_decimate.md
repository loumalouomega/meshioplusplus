# Refine, smooth, decimate

Three ways to change a mesh without changing what it describes. Accompanies [refine](../../../doc/refine.md), [smooth](../../../doc/smooth.md) and [decimate](../../../doc/decimate.md).

Poster: `Smoothed`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | Refine, smooth, decimate |  |
| `Refined` | 12 | Every triangle splits into four, twice | Refining splits cells: {coarse} triangles, then {middle}, then {fine}. | `mio.refine(mesh)` |
| `Subdivided` | 12 | A coarse torus splits and rounds itself | Subdivision also moves the points, so a coarse shape becomes round. | `mio.subdivide_surface(mesh)` |
| `Smoothed` | 14 | A distorted disk relaxes while its quality histogram moves right | Smoothing moves points only: the worst cell goes from {before} to {after}. | `mio.smooth(mesh, "laplacian")` |
| `Decimated` | 14 | The hook with many triangles, wiped to one with few | Decimating removes cells: {many} triangles become {few}. | `mio.decimate(mesh, target_faces=700)` |
| `End` | 8 | The code below | Finer, better shaped, or lighter. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.read("part.stl")
light = mio.decimate(mesh, target_faces=700)
mio.smooth(light, iterations=5).write("light.stl")
```
