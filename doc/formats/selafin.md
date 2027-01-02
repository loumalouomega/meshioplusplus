# Selafin — TELEMAC results (`.slf`)

The TELEMAC-MASCARET result and geometry format (SERAFIN/Selafin), roadmap 2.4.3.4. Both engines read and write it (`formats/selafin.cpp`, `meshioplusplus.selafin`).

| | |
|---|---|
| **Format name** | `selafin` |
| **Extensions** | `.slf`, `.srf` |
| **Read / Write** | ✓ / ✓ (2-D; a series through `selafin.SeriesWriter`) |
| **Extra dependencies** | — |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("r2d_case.slf")                     # the first step
last = meshioplusplus.selafin.read("r2d_case.slf", time_step=-1)
times = meshioplusplus.selafin.time_values("r2d_case.slf")
```

The file is big-endian Fortran sequential records: an 80-character title (its last eight `SERAFIN ` or `SERAFIND`), `NBV1 NBV2`, a 32-character name and unit per variable, `IPARAM` (a date record follows when its tenth value is 1), `NELEM NPOIN NDP 1`, the 1-based `IKLE`, `IPOBO`, `X` and `Y`, then per step a time record and one record per variable. Single or double precision is read from the size of the `X` record.

- `NDP` 3 is a `triangle` block, 4 a `quad` block (`tetra` when `IPARAM[6]`, the plane count, exceeds 1), 6 a `wedge` block (TELEMAC-3D prisms); other counts are refused by name.
- The mesh origin, `IPARAM(3)` and `IPARAM(4)` in whole metres, is added to X and Y. A write states no origin.
- Each variable is point data under its name (blanks trimmed), its unit `field_data["selafin:unit:<name>"]`; in a 3-D file the `ELEVATION Z` (`COTE Z`) variable of the chosen step is also the points' z (a file without one is read flat, with a warning).
- `IPOBO` is the Int32 point data `selafin:ipobo`, the title `field_data["selafin:title"]` (bytes).
- `time_step` picks the step (0 the first, negatives from the end), its time `field_data["meshio:time"]`. Only complete steps count, so a file a solver left half-written reads up to its last whole step.

## Writing

```python
meshioplusplus.write("out.slf", mesh)
```

A 2-D double-precision (`SERAFIND`) file with one step: one triangle or quad block, every floating-point point data array as a variable (names and units cut to 16 characters), `selafin:ipobo` when present (0 otherwise), and the time from `field_data["meshio:time"]` (0 otherwise). Any other mesh is refused by name. Both engines write the same bytes.

## Units {#units}

A variable's unit, when it names a known unit (`m`, `M/S`, `KG/M3`, `MPa`: case is ignored and a digit after a letter is an exponent), is also read as the shared `field_data["meshio:unit:<name>"]` ([units](/units)), so `convert_units` sees it; `selafin:unit:<name>` keeps the file's own spelling. A write of a variable with no `selafin:unit:<name>` states its declared `meshio:unit:<name>` by name. Both engines.

## Verification

A TELEMAC-3D result of four planes and six steps (the sample of OpenDrift's tests, a GPL project, so not in the tree) was read in both engines: points, prisms, times and both velocities equal the records of the file, which holds no elevations. Single- and double-precision, dated, multi-step, truncated and 3-D prism files are built in `tests/python/test_selafin.py` from the layout above. `tests/python/test_mdal.py` compares 2-D files with [MDAL](https://github.com/lutraconsulting/MDAL), the library QGIS reads them with, through its C API: MDAL reads the points, elements, times and values of a series meshio++ wrote, both read a single- or double-precision file with a date and an origin alike, and meshio++ reads what MDAL writes. MDAL refuses files with more than one plane, so the 3-D prisms are checked only against the layout. No TELEMAC-written `r2d_*.slf` has been read yet (TELEMAC's examples are GPL data, so they are not copied here).
