# Ansys Fluent HDF5 case and data (`.cas.h5`, `.dat.h5`)

The files Ansys Fluent has written by default since 2020 R1, which its documentation calls CFF (Common Fluids Format): the faces, zones and solution of a legacy [`.cas`/`.dat`](./ansys.md) pair in HDF5 datasets. Fluent Meshing's `.msh.h5` is a case without the solver's settings.

| | |
|---|---|
| **Format name** | `fluent_h5` |
| **Extensions** | `.cas.h5`, `.msh.h5` |
| **Read / Write** | ✓ / — ([why](../conformance.md#fluent-h5)) |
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

## Limitations

- Residual histories, the solver's settings, partitions and user-defined functions are not read.
- meshio++ does not write this format yet ([why](../conformance.md#fluent-h5)).

## Test data and compatibility

`tests/python/meshes/fluent_vtk/` holds `room.cas.h5` and `room.dat.h5`, a case of Fluent 2020 R2 from VTK's test data (BSD-3-Clause), beside the same case in legacy form. Both engines give the cell counts of every zone and the sum of every variable that `vtkFLUENTCFFReader` gives. The same comparison was made on VTK's `mesh_3ddp.cas.h5`, which is too large to keep here: 102,926 cells (polyhedra, prisms, tetrahedra, and hexahedra with refined faces), two interfaces and three phases. The refined and interface rules are tested on small files the tests write.
