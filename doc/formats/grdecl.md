# GRDECL — Eclipse corner-point grid decks

The ASCII grid sections of a reservoir model, as Eclipse, [OPM Flow](https://opm-project.org), MRST, ResInsight and Petrel exchange them (roadmap 2.4.11). Both engines read and write them (`formats/grdecl.cpp`, `meshioplusplus.grdecl`). The same grid as a binary file, with the simulator's results, is [`egrid`](./egrid.md).

| | |
|---|---|
| **Format name** | `grdecl` |
| **Extensions** | `.grdecl` |
| **Read / Write** | ✓ / ✓ (`nx * ny * nz` hexahedra on straight pillars) |
| **Extra dependencies** | — |

## The mesh of a corner-point grid {#mesh}

A corner-point grid is `nx * ny * nz` cells between `(nx + 1) * (ny + 1)` pillars. `COORD` gives each pillar as two points of a straight line, and `ZCORN` the depth of each of a cell's eight corners on its pillar, so neighbours need not meet: that is how a fault is stored. A layer that thins out keeps its cells, with no thickness.

- Every cell is one `hexahedron`, in the file's order (`i` fastest, then `j`, then `k`), so cell `c` is `(c % nx, c // nx % ny, c // nx // ny)`.
- Corners at the same depth of a pillar are one point, whichever cells they belong to. Across a fault the depths differ, and the points of its two sides stay apart. A pinched-out cell is a hexahedron with repeated points, and has no volume.
- `z` is the depth of the file, positive down. The points of a cell are ordered so that its volume is positive, whichever way the file's axes turn.
- `cell_data["eclipse:actnum"]` is `ACTNUM` (`int32`). All cells are kept by default, so that the logical numbering holds.
- Every other keyword with one value per cell is cell data under its own name: `PORO`, `PERMX`, `NTG`. Names that end in `NUM` (`SATNUM`, `FIPNUM`) are `int32`, the others `float64`.

| `field_data` | |
|---|---|
| `eclipse:dims` | `nx, ny, nz` |
| `eclipse:coord` | the pillars, `(n, 6)`: a writer gives them back as they were |
| `eclipse:mapaxes` | `MAPAXES`: a point of the y axis, the origin, a point of the x axis |
| `eclipse:nnc` | the non-neighbour connections, `(n, 2)` 0-based cells |
| `eclipse:nnc_trans` | their transmissibilities, unless all are 0 |

![A faulted dome read from a deck as hexahedra coloured by porosity, whole and cut open](/images/corner_point_dome.png)

![A section of the same grid: the pillars lean, the third layer closes to the west, and the fault is a jump of the depths on one row of pillars](/images/corner_point_section.png)

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("MODEL.GRDECL")
active = meshioplusplus.grdecl.read("MODEL.GRDECL", drop_inactive=True, mapaxes=True)
```

- `pinch_tolerance`: corners of one pillar closer in depth than this are one point (default 0, only equal depths).
- `drop_inactive`: leave out the cells whose `ACTNUM` is 0 and the points only they use. `cell_data["eclipse:cell"]` then holds each cell's number in the full grid.
- `mapaxes`: move the points and the pillars to the map coordinates `MAPAXES` defines; `eclipse:mapaxes` is left out then. A deck whose `GRIDUNIT` says `MAP` is in map coordinates already.

`INCLUDE` is followed, relative to the deck, then to the including file. `n*v` repeats a value, `n*` leaves the default: NaN, or 0 for an integer array. `BOX` and `ENDBOX` limit the arrays between them to a part of the grid. `--` comments and what follows a `/` are skipped.

Not applied, with a warning that names them: the keywords that compute arrays from others (`EQUALS`, `COPY`, `ADD`, `MULTIPLY`, `MINVALUE`, `MAXVALUE`, `OPERATE` and their regional forms). Not read: `DX`/`DY`/`DZ`/`TOPS` grids, cylindrical grids and more than one coordinate line set, which are errors; faults (`FAULTS`), aquifers and local refinements (`CARFIN`), which are skipped.

## Writing

```python
meshioplusplus.write("out.grdecl", mesh)
meshioplusplus.grdecl.write("out.grdecl", mesh, dims=(nx, ny, nz))
```

Any mesh of `nx * ny * nz` hexahedra in that order whose points lie on straight pillars. The cells along each axis are `dims`, `field_data["eclipse:dims"]` or `field_data["meshio:structured:0"]`; the pillars are `eclipse:coord` when the points lie on them, otherwise the line through each pillar's highest and deepest point. A mesh whose cells or pillars do not fit is refused, and so is one read with `drop_inactive`, whose cells are no longer a grid.

Cell data with one value per cell goes out when its name is an Eclipse keyword (up to 8 capitals, digits, `_`, `-` and `+`), otherwise it is left out with a warning; [`data_rename`](/data_manage) gives a name that fits. Point data is not written. Numbers have 15 digits, or 17 where a double needs them, and both engines write the same bytes.

## Verification

`tests/python/eclipse_grid.py` builds a tilted, faulted grid with `MAPAXES`, a pinched-out layer, inactive cells and connections across the fault, whose cell volumes are known from its layers; `tests/python/test_eclipse.py` checks them in both engines. [xtgeo](https://github.com/equinor/xtgeo) 4.29 reads the decks written here with the same corners, active cells and bulk volume, and its own decks are read here with the volume it reports.
