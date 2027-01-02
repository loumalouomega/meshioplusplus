# Exodus files from VTK's test data

Five small files of `VTKData-9.3.0` (<https://www.vtk.org/files/release/9.3/>,
`Testing/Data/`), as other tools wrote them. Each has a layout meshio++'s own
writer does not produce; `tests/python/test_exodus_layouts.py` reads them with
both engines, the expected values taken from `ncdump`.

| File | Upstream | What it is there for |
|---|---|---|
| `Assembly-Example.g.gz` | `Exodus/Assembly-Example.g`, compressed with `gzip -9n` | Assemblies written by SEACAS's IOSS: six of element blocks, two of assemblies |
| `edgeFaceElem.exii` | `edgeFaceElem.exii` | `edgconn1` / `facconn1` beside `connect1`; an element variable on one block only |
| `face_table.exo` | `Exodus/test-nfaced.exo` | `NFACED` with face blocks of a row per face and no `fbepecnt{k}` |
| `shared_face_polyhedra.exo` | `shared_face_polyhedra.exo` | Two `NFACED` blocks sharing a face block |
| `wedge18.e` | `wedge18.e` | `WEDGE18` in SEACAS's node order |

VTK is distributed under the BSD-3-Clause licence of `LICENSE.BSD-3-Clause`
(VTK's own `Copyright.txt`), which must stay beside the files.
