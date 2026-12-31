# Ansys Fluent HDF5 case and data (`.cas.h5`, `.dat.h5`)

The files Ansys Fluent has written by default since 2020 R1, which its documentation calls CFF (Common Fluids Format): the faces, zones and solution of a legacy [`.cas`/`.dat`](./ansys.md) pair in HDF5 datasets. Fluent Meshing's `.msh.h5` is a case without the solver's settings.

| | |
|---|---|
| **Format name** | `fluent_h5` |
| **Extensions** | `.cas.h5`, `.msh.h5` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | HDF5 (`MESHIOPLUSPLUS_WITH_HDF5`) in the core; `h5py` for the Python reference |

## Reading

```python
import meshioplusplus

case = meshioplusplus.read("run.cas.h5")                               # run.dat.h5 beside it too
case = meshioplusplus.fluent_h5.read("run.cas.h5", data="run-0200.dat.h5")
mesh = meshioplusplus.fluent_h5.read("run.cas.h5", sibling_data=False)  # the mesh alone
```

The volume cells are rebuilt from the faces by the code that reads a legacy case, so both forms of one case give the same blocks, regions and names:

- `/meshes/1/nodes/coords` gives the points, two- or three-dimensional.
- `/meshes/1/faces` gives each face's nodes and the cells `c0` and `c1` beside it. The faces of a boundary zone become surface cells (`line`, `triangle`, `quad`, `polygon<n>`); interior faces are not kept.
- `cell_data["ansys:zone"]` is the zone id of each cell, and every zone is a cell region with that id as `tag`. The names and types come from the case's `Thread Variables` setting, else the names come from the zone tables; a zone without either is `zone_<id>`. `field_data["fluent:zone_type:<name>"]` is a zone's type (`fluid`, `wall`, `velocity-inlet`, ...) as bytes.

## The solution

A `.cas.h5` reads the `.dat.h5` beside it, and `data=` names another. Every variable of `/results/1/phase-1/cells` and `/results/1/phase-1/faces` is one cell data array, with the cells' values on the volume cells, the faces' values on the boundary cells and NaN where a variable has none; values on interior faces are dropped.

A variable has the name a legacy `.dat` gives it, so scripts read either form: `SV_P` is `pressure`, `SV_U`/`SV_V`/`SV_W` `x_velocity`/`y_velocity`/`z_velocity`, `SV_T` `temperature`, `SV_H` `enthalpy`, `SV_K` `tke`, `SV_D` `ted`, `SV_O` `sdr`, `SV_MU_T` `mu_turb`, `SV_BF_V` `body_forces`, `SV_FLUX` `mass_flux`, `SV_HEAT_FLUX` `boundary_heat_flux`, `SV_RAD_HEAT_FLUX` `boundary_rad_heat_flux`, `SV_WALL_V` `wall_velocity`, `SV_WALL_YPLUS` `yplus` and `SV_WALL_YPLUS_UTAU` `yplus_utau`. Any other is what follows `SV_` in lower case. The endings `_M1`, `_M2` (the previous time steps), `_MEAN` and `_RMS` stay, as in `pressure_m1`.

The first phase group is the mixture, or the only phase. The variables of a further one have its name before theirs: `phase-2:vof`.

## Refined and non-conformal meshes

- **Refined faces.** Where a large cell meets smaller ones, the file has the large face and the small ones. A `tetra`, `hexahedron`, `wedge` or `pyramid` keeps its large face, as Fluent and ParaView show it, so its corners do not meet the small cells' nodes; a cell the file calls a polyhedron takes the small faces.
- **Refined cells.** The cells of `/meshes/1/cells/tree` are those that adaption split. They are left out, and the cells that replace them read. ParaView's reader shows both.
- **Interfaces.** The pieces of a non-conformal interface have no nodes of their own. The two zones that meet there are read as boundary zones, each with its own faces.
- **Overset.** The cells are read with a warning: which of them the overset connectivity cuts away is not.

## Writing

```python
meshioplusplus.write("run.cas.h5", mesh)   # and run.dat.h5 when the mesh has cell data
meshioplusplus.write("run.msh.h5", mesh)   # the mesh alone
```

The cells, faces, zones, names and types are those of a written [legacy case](./ansys.md#writing), in the datasets of Fluent 2020 R2.

- **The data file.** A `.cas.h5` gets its cell data in the `.dat.h5` beside it. An array goes to the dataset the reader finds it in: `pressure` to `SV_P`, `udm_i` to `SV_UDM_I`, `phase-2:vof` to `SV_VOF` of the second phase group. An array Fluent has no such name for, `Temp` say, keeps its own; ParaView shows it, and whether Fluent skips it is not known. A name with a `/` or `;` is not written, with a warning.
- **Zones.** An array is written on the zones where it has a value, `float32` when it is so in the mesh and `float64` otherwise. A zone with some values keeps NaN for the rest.
- A case without cell data has no data file. An older one beside it stays, with a warning, because a reader takes the two together.
- Point data and field data other than the zone types are dropped.
- **Hanging nodes.** Fluent joins a large face to the small ones across it by a tree, which is not written: those faces become walls, so a refined case read and written again has the same cells and new walls between them.

## Limitations

- Residual histories, the solver's settings, partitions and user-defined functions are not read.
- A case meshio++ wrote has not been opened in Fluent itself: [a licensed run](../roadmap.md#awaiting-a-licensed-run) is waited for (2.2.19).

## Test data and compatibility

`tests/python/meshes/fluent_vtk/` holds `room.cas.h5` and `room.dat.h5`, a case of Fluent 2020 R2 from VTK's test data (BSD-3-Clause), beside the same case in legacy form. Both engines give the cell counts of every zone and the sum of every variable that `vtkFLUENTCFFReader` gives. The same comparison was made on VTK's `mesh_3ddp.cas.h5`, which is too large to keep here: 102,926 cells (polyhedra, prisms, tetrahedra, and hexahedra with refined faces), two interfaces and three phases. The refined and interface rules are tested on small files the tests write.

Both engines write the same datasets. `vtkFLUENTCFFReader` read a written case of each of the two with the cell counts, volumes and variable sums of the source: 174 sums on the larger one.
