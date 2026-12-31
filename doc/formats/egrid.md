# EGRID — Eclipse binary grids and results

The unformatted output of Eclipse and [OPM Flow](https://opm-project.org): the grid (`.EGRID`), its static arrays (`.INIT`) and the report steps (`.UNRST`, or one `.X0000` file per step) (roadmap 2.4.11). Both engines read and write them (`formats/egrid.cpp`, `meshioplusplus.egrid`). The mesh and its field data are those of [`grdecl`](./grdecl.md#mesh).

| | |
|---|---|
| **Format name** | `egrid` |
| **Extensions** | `.egrid` |
| **Read / Write** | ✓ (grid, `.init`, `.unrst` and `.x????`) / ✓ (grid and `.init`) |
| **Extra dependencies** | — |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("CASE.EGRID", time_step=-1)            # the last report step
grid = meshioplusplus.egrid.read("CASE.EGRID", siblings=False)    # the grid alone
some = meshioplusplus.read("CASE.EGRID", arrays=["PRESSURE", "SWAT"])
times = meshioplusplus.egrid.time_values("CASE.EGRID")
for time, step in meshioplusplus.read_sequence("CASE.EGRID"):
    ...
```

- `pinch_tolerance`, `drop_inactive` and `mapaxes` are those of [`grdecl`](./grdecl.md#reading).
- The files beside the grid with its name are read with it. An array with one value per cell, or one per active cell, becomes cell data under its name: `PORO` and `PERMX` from the `.init`, `PRESSURE`, `SWAT`, `SGAS` and `RS` from the step. Inactive cells are NaN, or 0 in an integer array. `REAL` is `float32`, `DOUB` `float64`, `INTE` and `LOGI` `int32`.
- `time_step` picks the report step (0 the first, negatives from the end). Its time, the first value of `DOUBHEAD` (days; hours in lab units), is `field_data["meshio:time"]`. Without a `.unrst` the steps are the `.x0000` files, whichever numbers they have.
- `NNC1` and `NNC2` are `eclipse:nnc`, and `TRANNNC` of the `.init` is `eclipse:nnc_trans`.
- The files are big-endian; little-endian ones are recognised. A last array cut short, as a stopped run leaves it, is left out with a warning.

Local grid refinements are left out with a warning. Formatted files (`.FEGRID`), the older `.GRID` and cylindrical grids are not read.

## Writing

```python
meshioplusplus.write("OUT.EGRID", mesh)      # and OUT.INIT, when there is cell data
```

Takes the meshes [`grdecl` takes](./grdecl.md#writing). The pillars and depths of the format are single precision, so a grid in map coordinates (millions of metres) is rounded to a fraction of a metre: keep it in its own frame, with `eclipse:mapaxes`. Cell data goes to the `.init` beside the grid, an existing one being replaced: the values of active cells only (all of them for `PORV`), `float32` as `REAL`, `float64` as `DOUB`, integers as `INTE`. Report steps are not written.

## Verification

`tests/python/eclipse_grid.py` writes the files from the published record layout, independently of both writers; `tests/python/test_eclipse.py` reads them in both engines, in both byte orders, and checks the cell volumes against the layers' thickness. [xtgeo](https://github.com/equinor/xtgeo) 4.29 reads the `.EGRID` and `.INIT` written here with the same corners, active cells, bulk volume and property values, and its own `.EGRID` is read here. No file of a commercial Eclipse run has been read yet.
