# AMReX — block-structured AMR plotfiles

Codes built on [AMReX](https://amrex-codes.github.io/amrex/) (Castro, Nyx, PeleC, PeleLMeX, WarpX, ERF, AMR-Wind, MFIX-Exa) and on its predecessor BoxLib write their results as *plotfiles*: directories such as `plt00100/`, with a `Header` and per level a `Level_<l>/` of boxes and values. Both engines read and write them (`formats/amrex.cpp`; `meshioplusplus.amrex`).

| | |
|---|---|
| **Format name** | `amrex` |
| **Extensions** | none: a directory, or the `Header` in it, known by its first line (`HyperCLaw-V1.1` and other names before the `-V1.1`) |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | none |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("plt00100")
for time, mesh in meshioplusplus.read_sequence("run/plt*"):
    ...
```

- **Levels.** One cell block per level, the coarsest first: hexahedra, quads or lines by the plotfile's dimension, box after box, x fastest within a box. Every box has nodes of its own; boxes are not welded and no hanging-node closure is made. Points have three coordinates, 0 along the axes the plotfile does not have.
- **`cell_data["vtkhdf:amr:level"]`** is the level, and the `uint8` **`cell_data["vtkhdf:amr:blanked"]`** is 1 where a finer level covers the cell. Leave those cells out of a sum over the domain. They are the arrays of [VTKHDF's `OverlappingAMR`](./vtkhdf.md), so a plotfile converts to that and back.
- **Variables** become `cell_data` under their names, 32- or 64-bit as stored. `amrexvec_<name>_x`, `amrexvec_<name>_y` (and `_z`), as AMR-Wind names the components of a vector, become the vector `<name>`; VTK's reader does the same. A name that is not UTF-8 is taken as Latin-1.
- **Nodal multifabs** (listed after the levels, as AMR-Wind does) become `point_data`.
- **Time** is `field_data["meshio:time"]`, and a sequence over `plt*` takes its times from there rather than from the step numbers in the names.
- **Placement.** Index 0 of a level is where the `Header`'s extent of the first box puts it, which is right for domains whose indices do not start at 0, whether the code counted from the domain's first index (AMReX's own writer) or not.
- **Variants.** Multifab header versions 1 to 4 (with and without headers per FAB), either byte order, FABs that hold ghost cells.

`points_only=True` reads the headers alone, and `arrays=[...]` only the arrays named. `read_metadata` reads no values.

Not read: particles (the subdirectories with a `Particle_H`), data on faces or edges (refused), checkpoints (`chk*`). In cylindrical or spherical coordinates the points are the coordinates as they are, `(r, z)` as x and y, with a warning.

## Writing

```python
meshioplusplus.write("plt00000", mesh, file_format="amrex")
```

The mesh is one of hexahedra or quads, shaped as the reader makes it: one block per level, the coarsest first, each of boxes one after another, each box an axis-aligned lattice in its own nodes. A uniform grid, as `grid` and `voxelize` make, is a plotfile of one level. The boxes are recovered from the points; a level that is no list of boxes, that does not refine the one above by one whole number on every axis, or that reaches out of level 0 is refused by its number. `vtkhdf:amr:level` need not be there but must agree when it is; neither it nor `vtkhdf:amr:blanked` is stored.

Values are written as 64-bit reals. Vectors get the `amrexvec_` names the reader joins again; other arrays of `n` components become `<name>_0` to `<name>_<n-1>`. Point data become one nodal multifab, `Level_<l>/Node`. The level-0 boxes should fill the domain, as AMReX expects of its coarsest level. VTK and ParaView cannot open a plotfile with a blank in a variable's name: writing one warns. Regions and other field data are dropped with a warning.

## Checks

`tests/python/meshes/amrex/` holds plotfiles AMReX 26.12 wrote in one, two and three dimensions, with every header version, whose values both engines give back exactly. VTK's own test plotfiles (a 2-D advection run, AMR-Wind with a nodal field, MFIX-Exa) read as `vtkAMReXGridReader` reads them, points, values and blanked cells alike, and the integrals of a variable over the cells that are not blanked are those of `yt`. What meshio++ writes is read by AMReX's `PlotFileData`, by VTK and by `yt`. VTK 9.7 itself reads neither header versions 2 to 4 nor nodal data beyond level 0, and puts domains whose indices do not start at 0 elsewhere than their `Header` says.
