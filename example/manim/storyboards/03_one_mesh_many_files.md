# One mesh, many files

The same mesh written to several formats, and what each file gives back. Accompanies [formats](../../../doc/formats.md) and [conformance](../../../doc/conformance.md).

Poster: `Written`.

## Shots

| Shot | Seconds | On screen | Caption | Code |
| --- | ---: | --- | --- | --- |
| `Title` | 4 | The title | One mesh, many files |  |
| `Written` | 16 | The mesh on the left, one line per file on the right: name, size, and what a reader gets back | Written six times and read back: not every format keeps everything. | `mesh.write("part.vtu")` |
| `TextBinary` | 14 | Bars for the size of one file as text and as binary | Refined to {cells} cells: {text_size} kB as text, {binary_size} kB in binary. | `mesh.write("part.vtk", binary=False)` |
| `Converted` | 10 | One file becomes another through the mesh between them | A conversion is a read, then a write. | `mio.read("part.msh").write("part.vtu")` |
| `End` | 8 | The code below | Read one format, write another. |  |

## Code

```python
import meshioplusplus as mio

mesh = mio.read("part.msh")
mesh.write("part.vtu")
```
