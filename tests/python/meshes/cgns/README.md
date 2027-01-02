<!--pytest-codeblocks:skipfile-->
# CGNS reference fixtures

## `tri_quad_fields_cgnslib.cgns`

**Written by real cgnslib, not by meshio++.** This is the external-validation
layer `doc/formats/cgns.md` records as a follow-up of the v9.8.0 CGNS rewrite:
without a file some other implementation produced, CI can only ever prove that
meshio++ agrees with itself.

Provenance — reproduce with:

```bash
# cgnslib is on conda-forge (not in apt on a machine without sudo); this repo's
# other micromamba envs (xcpp, r-notebooks) live in the same gitignored root.
micromamba create -y -r .micromamba -n cgns -c conda-forge cgns   # 4.5.2
```

then, from the repo root with the package importable:

```python
import numpy as np, subprocess, tempfile
import meshioplusplus
from meshioplusplus import _core

pts = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0],
                [2, 1, 0], [1, 1, 0], [0, 1, 0]], float)
m = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 4], [0, 4, 5]])),
                              ("quad",     np.array([[1, 2, 3, 4]]))])
m.point_data["Temperature"] = np.arange(6, dtype=float) * 1.5
m.point_data["Velocity"] = np.arange(18, dtype=float).reshape(6, 3)
m.cell_data["Density"] = [np.array([1.0, 2.0]), np.array([3.0])]

ours = tempfile.mktemp(suffix=".cgns")
_core.cgns_write(ours, m, -1)
# cgnsconvert rewrites the file end to end through cgnslib's OWN API, so the
# committed bytes are cgnslib's, not ours -- that is the whole point.
subprocess.run([".micromamba/envs/cgns/bin/cgnsconvert", "-h", "-f", ours,
                "tests/python/meshes/cgns/tri_quad_fields_cgnslib.cgns"], check=True)
```

Produced with **cgnslib 4.5.2** (conda-forge `cgns-4.5.2-haeb83df_0`, linked
against HDF5 2.1.0). It exercises the whole v9.9.0 `FlowSolution_t` surface: two
cell blocks, a scalar and a 3-component vector `Vertex` field (so the
`Velocity_0/_1/_2` split-and-rejoin convention is covered), and a `CellCenter`
field spanning both blocks.

`cgnscheck -w3` reports **zero errors** on it, and on every mesh meshio++'s own
writer produces (see `test_cgnscheck_accepts_our_output`). It does report style
*warnings* — no `Family_t` on the zone, no `DataClass_t`, and "not a CGNS
data-name identifier" for any field whose name is not one of SIDS's standard
names (`Density`, `VelocityX`, ...). Those are recommendations, not
conformance failures, and meshio++ deliberately preserves the caller's own
field names rather than renaming them to fit SIDS's vocabulary.

Kept small (~18 KB) on purpose. Stored via Git LFS (`*.cgns` in
`.gitattributes`).

## `facet_data_cgnslib.cgns`

Written by cgnslib 3.4.0 itself (Ubuntu 24.04's `libcgns-dev`, HDF5 back end) for roadmap 8.4: two `HEXA_8` cells (elements 1 and 2) and a `QUAD_4` boundary section (elements 3 to 6: the two bottom faces, then the two top ones); a `FlowSolution_t` "TopFaces" at `FaceCenter` with a `PointList` of elements 5 and 6 (`HeatFlux` 50, 60), written with `cg_sol_ptset_write`; and a `BCWall` "Floor" over elements 3 and 4 at `FaceCenter` whose `BCDataSet_t` "FloorData" holds `DirichletData/Temperature` 300, 310. `cgnscheck` accepts the BC and its data set; cgnslib 3.4 refuses to *open* an unstructured `FaceCenter` solution ("Location not yet supported") although it writes one, so it reports that on this file. `tests/python/test_cgns_facet_data.py` derives its other cases from this file with h5py. The generator, compiled with `gcc mkface.c -lcgns`:

```c
/* Facet data written by cgnslib itself: FaceCenter FlowSolutions and a BCDataSet. */
#include <stdio.h>
#include <stdlib.h>
#include "cgnslib.h"
#define CK(x) do { if (x) { fprintf(stderr, "%s:%d %s\n", __FILE__, __LINE__, cg_get_error()); exit(1); } } while (0)
int main(int argc, char** argv) {
    int fn, B, Z, S, F, BC, DS, E;
    /* 2 x 1 x 1 hexahedra: points (i, j, k), i = 0..2, j, k = 0..1. */
    double x[12], y[12], z[12];
    int n = 0;
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j) for (int i = 0; i < 3; ++i) {
        x[n] = i; y[n] = j; z[n] = k; ++n;
    }
#define P(i, j, k) ((i) + 3 * (j) + 6 * (k) + 1)
    cgsize_t hex[16] = {P(0,0,0),P(1,0,0),P(1,1,0),P(0,1,0),P(0,0,1),P(1,0,1),P(1,1,1),P(0,1,1),
                        P(1,0,0),P(2,0,0),P(2,1,0),P(1,1,0),P(1,0,1),P(2,0,1),P(2,1,1),P(1,1,1)};
    /* Boundary faces 3..6: the two bottom faces (z = 0), then the two top ones. */
    cgsize_t quad[16] = {P(0,0,0),P(0,1,0),P(1,1,0),P(1,0,0), P(1,0,0),P(1,1,0),P(2,1,0),P(2,0,0),
                         P(0,0,1),P(1,0,1),P(1,1,1),P(0,1,1), P(1,0,1),P(2,0,1),P(2,1,1),P(1,1,1)};
    cgsize_t size[3] = {12, 2, 0};
    CK(cg_open(argv[1], CG_MODE_WRITE, &fn));
    CK(cg_base_write(fn, "Base", 3, 3, &B));
    CK(cg_zone_write(fn, B, "Blocks", size, CGNS_ENUMV(Unstructured), &Z));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &E));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &E));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &E));
    CK(cg_section_write(fn, B, Z, "Hexa", CGNS_ENUMV(HEXA_8), 1, 2, 0, hex, &E));
    CK(cg_section_write(fn, B, Z, "Skin", CGNS_ENUMV(QUAD_4), 3, 6, 4, quad, &E));
    /* A point-set FaceCenter solution over the top faces 5 and 6. */
    cgsize_t top[2] = {5, 6};
    CK(cg_sol_ptset_write(fn, B, Z, "TopFaces", CGNS_ENUMV(FaceCenter), CGNS_ENUMV(PointList), 2, top, &S));
    double heat[2] = {50.0, 60.0};
    CK(cg_field_write(fn, B, Z, S, CGNS_ENUMV(RealDouble), "HeatFlux", heat, &F));
    /* A wall BC over the bottom faces with Dirichlet data. */
    cgsize_t bottom[2] = {3, 4};
    CK(cg_boco_write(fn, B, Z, "Floor", CGNS_ENUMV(BCWall), CGNS_ENUMV(PointList), 2, bottom, &BC));
    CK(cg_boco_gridlocation_write(fn, B, Z, BC, CGNS_ENUMV(FaceCenter)));
    CK(cg_dataset_write(fn, B, Z, BC, "FloorData", CGNS_ENUMV(BCWall), &DS));
    CK(cg_bcdata_write(fn, B, Z, BC, DS, CGNS_ENUMV(Dirichlet)));
    CK(cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "BCDataSet_t", DS, "BCData_t",
               CGNS_ENUMV(Dirichlet), "end"));
    cgsize_t two = 2;
    double temp[2] = {300.0, 310.0};
    CK(cg_array_write("Temperature", CGNS_ENUMV(RealDouble), 1, &two, temp));
    CK(cg_close(fn));
    return 0;
}
```

## `families_cgnslib.cgns`

Written by cgnslib 3.4.0 itself (as above) for roadmap 8.5: the same two `HEXA_8` cells and `QUAD_4` boundary section; base-level families `Fluid`, `Walls` (with a `FamilyBC` `BCWall`), `Inflow` and `Unused`, written with `cg_family_write`; the zone in `Fluid` and the BCs `Floor` (elements 3, 4) and `Ceiling` (element 5) in `Walls`, `Inlet` (element 6, `BCInflow`) in `Inflow`, through `cg_famname_write`. cgnslib 3.4 has no family trees (`Family_t` children of a `Family_t`, CPEX 0043), so `tests/python/test_cgns_families.py` derives the nested cases from this file with h5py. `cgnscheck` reports three warnings (BCs `FamilySpecified` without a data class) and no error. The generator, compiled with `gcc mkfam.c -lcgns`:

```c
/* Families written by cgnslib 3.4: a zone in a family, two wall BCs in one family, an inlet
   BC in another, and a family nothing is in. */
#include <stdio.h>
#include <stdlib.h>
#include "cgnslib.h"
#define CK(x) do { if (x) { fprintf(stderr, "%s:%d %s\n", __FILE__, __LINE__, cg_get_error()); exit(1); } } while (0)
int main(int argc, char** argv) {
    int fn, B, Z, E, BC, Fam;
    double x[12], y[12], z[12];
    int n = 0;
    for (int k = 0; k < 2; ++k) for (int j = 0; j < 2; ++j) for (int i = 0; i < 3; ++i) {
        x[n] = i; y[n] = j; z[n] = k; ++n;
    }
#define P(i, j, k) ((i) + 3 * (j) + 6 * (k) + 1)
    cgsize_t hex[16] = {P(0,0,0),P(1,0,0),P(1,1,0),P(0,1,0),P(0,0,1),P(1,0,1),P(1,1,1),P(0,1,1),
                        P(1,0,0),P(2,0,0),P(2,1,0),P(1,1,0),P(1,0,1),P(2,0,1),P(2,1,1),P(1,1,1)};
    /* Boundary faces 3..6: the two bottom faces (z = 0), then the two top ones. */
    cgsize_t quad[16] = {P(0,0,0),P(0,1,0),P(1,1,0),P(1,0,0), P(1,0,0),P(1,1,0),P(2,1,0),P(2,0,0),
                         P(0,0,1),P(1,0,1),P(1,1,1),P(0,1,1), P(1,0,1),P(2,0,1),P(2,1,1),P(1,1,1)};
    cgsize_t size[3] = {12, 2, 0};
    CK(cg_open(argv[1], CG_MODE_WRITE, &fn));
    CK(cg_base_write(fn, "Base", 3, 3, &B));
    CK(cg_family_write(fn, B, "Fluid", &Fam));
    CK(cg_family_write(fn, B, "Walls", &Fam));
    CK(cg_fambc_write(fn, B, Fam, "WallBC", CGNS_ENUMV(BCWall), &E));
    CK(cg_family_write(fn, B, "Inflow", &Fam));
    CK(cg_family_write(fn, B, "Unused", &Fam));
    CK(cg_zone_write(fn, B, "Blocks", size, CGNS_ENUMV(Unstructured), &Z));
    CK(cg_goto(fn, B, "Zone_t", Z, "end"));
    CK(cg_famname_write("Fluid"));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateX", x, &E));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateY", y, &E));
    CK(cg_coord_write(fn, B, Z, CGNS_ENUMV(RealDouble), "CoordinateZ", z, &E));
    CK(cg_section_write(fn, B, Z, "Hexa", CGNS_ENUMV(HEXA_8), 1, 2, 0, hex, &E));
    CK(cg_section_write(fn, B, Z, "Skin", CGNS_ENUMV(QUAD_4), 3, 6, 4, quad, &E));
    cgsize_t floor_[2] = {3, 4}, ceiling[1] = {5}, inlet[1] = {6};
    CK(cg_boco_write(fn, B, Z, "Floor", CGNS_ENUMV(FamilySpecified), CGNS_ENUMV(PointList), 2, floor_, &BC));
    CK(cg_boco_gridlocation_write(fn, B, Z, BC, CGNS_ENUMV(FaceCenter)));
    CK(cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "end"));
    CK(cg_famname_write("Walls"));
    CK(cg_boco_write(fn, B, Z, "Ceiling", CGNS_ENUMV(FamilySpecified), CGNS_ENUMV(PointList), 1, ceiling, &BC));
    CK(cg_boco_gridlocation_write(fn, B, Z, BC, CGNS_ENUMV(FaceCenter)));
    CK(cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "end"));
    CK(cg_famname_write("Walls"));
    CK(cg_boco_write(fn, B, Z, "Inlet", CGNS_ENUMV(BCInflow), CGNS_ENUMV(PointList), 1, inlet, &BC));
    CK(cg_boco_gridlocation_write(fn, B, Z, BC, CGNS_ENUMV(FaceCenter)));
    CK(cg_goto(fn, B, "Zone_t", Z, "ZoneBC_t", 1, "BC_t", BC, "end"));
    CK(cg_famname_write("Inflow"));
    CK(cg_close(fn));
    return 0;
}
```

## `polyhedra_paraview.cgns`

Written by ParaView 6.2.1's CGNS writer (conda-forge) with `pvpython tools/gen_cgns_polyhedra_fixture.py polyhedra_paraview.cgns`, for roadmap 2.3.1.3: two unit cubes side by side and a hexagonal prism (circumradius 1, height 2) as `NGON_n` and `NFACE_n` sections, the `NFACE_n` elements numbered before the faces, the point field `Height` (z) and the cell field `Label` (10, 20, 30). ParaView stores the face between the cubes twice, once for each, and so has no negative face number. `cgnscheck` reports no error on it. Not in LFS (25 KB).
