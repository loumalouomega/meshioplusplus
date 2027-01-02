# Exodus II (`.e`, `.exo`, `.ex2`, `.g`)

The [Exodus II](https://nschloe.github.io/meshio/exodus.pdf) format, stored in netCDF. Files are written as netCDF-4 (HDF5) in the layout SEACAS's tools and ParaView read, one scalar variable per component; every netCDF kind is read.

| | |
|---|---|
| **Format name** | `exodus` |
| **Extensions** | `.e`, `.exo`, `.ex2`, `.exii`, `.gen`; `.g` when the file is netCDF (a PLOT3D grid otherwise, and `.g` is written as PLOT3D unless the format is named) |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | `netCDF4` (or a C++ build with netCDF) |

## Reading & writing

```python
import meshioplusplus

mesh = meshioplusplus.read("mesh.exo")
meshioplusplus.exodus.write("out.exo", mesh)

# A multi-step file: 0 (the default) is the first step, negative counts
# from the end. Out of range raises, naming the available count.
last = meshioplusplus.read("run.exo", time_step=-1)

# How many steps are there, without reading the arrays?
meshioplusplus.read_metadata("run.exo")["time_values"]  # e.g. [0.0, 0.5, 1.0]
```

`write` takes no keyword arguments. `read` takes `time_step` (see [Time steps](#time-steps)).

## File structure

Global attrs: `title`, `version=5.1f`, `api_version=5.1f`, `floating_point_word_size=8`, `file_size=1` (the large model, which tells the Exodus library what the variables are called) and `meshio_exact_points=1` (see [Components](#components)). Dimensions: `num_nodes`, `num_dim`, `num_elem`, `num_el_blk`, `num_node_sets`, `len_string` (33, or more when a name needs it), `len_line=81`, `four=4`, `time_step` (unlimited). Key variables:

- `time_whole(time_step)` — one step. The writer takes its value from `field_data["exodus:time"]` (v9.9.0) and both readers set that key to the time of the step they returned, so one frame of a transient solve keeps its label. Absent, it is `0.0`.
- `coor_names(num_dim, len_string)` — single-character `"X"`, `"Y"`, `"Z"`.
- `coordx`/`coordy`/`coordz(num_nodes)` — the coordinates; `coord(num_dim, num_nodes)`, all of them in one variable, is read too.
- `eb_prop1(num_el_blk)` — arbitrary distinct per-block ids (their exact values don't matter, only that they differ, per a ParaView requirement noted in the source).
- `connect{k}(num_el_in_blk{k}, num_nod_per_el{k})` for `k = 1..num_el_blk`, with a text `elem_type` attribute; 1-based node indices. The attribute is trimmed of trailing NULs and spaces before the type lookup — see [Quirks](#quirks-limitations).
- `attrib{k}(num_el_in_blk{k}, num_att_in_blk{k})` / `attrib_name{k}(num_att_in_blk{k}, len_string)` — per-element attributes, read and written as `cell_data` under the `exodus:attr:` prefix (see [Element attributes](#element-attributes)).
- `name_nod_var`/`vals_nod_var{k}(time_step, num_nodes)` — the nodal variables' names and values, one scalar variable per component (see [Components](#components)), sliced at the requested time step (see [Time steps](#time-steps)); the writer emits one step.
- `name_elem_var`/`elem_var_tab`/`vals_elem_var{j}eb{k}` — ordinary (non-attribute) `cell_data`, one array per scalar variable and block, read and written since v9.9.0 (see [Data mapping](#data-mapping)).
- `vals_nod_var(time_step, num_nod_var, num_nodes)` — the nodal values in one variable, as files older than the large-model layout have them; read only.
- `eb_names(num_el_blk, len_string)` — element-block names, read into `Cell` regions and, since v9.9.0, written back from them (see [Named regions](#named-regions)).
- `ns_names`/`ns_prop1`/`node_ns{k}` — node sets, 1-based; read/written from `Point` regions.
- `ss_names`/`ss_prop1`/`elem_ss{k}`/`side_ss{k}` — side sets; read/written from `Side` regions.
- `info_records` — free-text info strings, read into `mesh.info` and written back from it (80 bytes each), by both engines.
- `qa_records` — one `[code name, version, date, time]` per producing code, read into `mesh.qa_records` (a list of four-string lists) and written back from it (each string cut to 32 bytes), by both engines. No record of meshio++'s own is added, so a file read and written back carries the same records and the list does not grow. Until ABI 47 they were appended to `mesh.info`, four strings each.
- `name_glo_var`/`vals_glo_var(time_step, num_glo_var)` — global variables (MOOSE's postprocessor values), read at the selected step into `field_data["exodus:global:<name>"]` (one `float64`) and written back from those entries, by both engines. The series writer does not write them.
- `name_nset_var`/`vals_nset_var{v}ns{s}` and `name_sset_var`/`vals_sset_var{v}ss{s}` — set variables, a value per node (or side) of a set in the set's own order, read into `field_data["exodus:nset:<set>:<name>"]` (`exodus:sset:` for side sets) under the name the set's region has, and written back.
- `connect{k}` with `elem_type = NSIDED` plus `ebepecnt{k}` — polygon blocks (nodes of every element back to back, and how many each has); `facconn{k}` with `ebepecnt{k}` and the face blocks `fbconn{j}`/`fbepecnt{j}` — `NFACED` polyhedra, grouped by node count into `polyhedron<N>` blocks, the element variables, attributes, side sets and number maps following their elements; `fbconn{j}(faces, nodes per face)` needs no `fbepecnt{j}`. A `facconn{k}` or `edgconn{k}` beside a `connect{k}` lists the faces or edges of ordinary elements and is not read. Both engines read and write them (before, an `NFACED` block was dropped without a word). The writer writes one face block per polyhedron block, one row per face, so a face two cells share is written twice. Attributes, element variables and block names of such a block are not carried.

## Cell types

A large type table; representative entries:

| Exodus | meshio++ | Exodus | meshio++ |
|---|---|---|---|
| `SPHERE`, `CIRCLE` | `vertex` | `TETRA`, `TET4`, `TETRA4` | `tetra` |
| `BEAM`, `BEAM2`, `BAR2`, `TRUSS` | `line` | `WEDGE18` | `wedge18` |
| `BEAM3` | `line3` | `TETRA8` | `tetra8` |
| `SHELL4`, `QUAD4` | `quad` | `TETRA10` | `tetra10` |
| `SHELL8`, `QUAD8` | `quad8` | `TETRA14` | `tetra14` |
| `SHELL9`, `QUAD9` | `quad9` | `PYRAMID` | `pyramid` |
| `HEX8`, `HEXAHEDRON` | `hexahedron` | `WEDGE` | `wedge` |
| `HEX20` | `hexahedron20` | `TRI3`, `TRIANGLE` | `triangle` |
| `HEX27` | `hexahedron27` | `TRI6` | `triangle6` |

The name gives the family and the block's node count the type, as SEACAS's own tools decide: `HEX` with 27 nodes is a `hexahedron27`, `SHELL` with 3 a `triangle`. A count the family has no meshio++ type for (`TETRA15`, `WEDGE21`) or an unknown family (`SUPERELEMENT_TOPOLOGY_8`) is a `ReadError` naming the element type.

`WEDGE6`/`WEDGE15` and `PYRAMID5`/`PYRAMID13` read as `wedge`/`wedge15` and `pyramid`/`pyramid13`, and `wedge15` and `pyramid13` are written (v16.17.0). The quadratic solids list their nodes in SEACAS's order: `HEX20`, `HEX27` and `WEDGE15` put the vertical mid-edges before the top ring, and `HEX27` its body centre first (node 21), then the face centres z−, z+, x−, x+, y−, y+; the permutations are the `"exodus"` entries of the [node-ordering registry](../node_ordering.md), the same tables ParaView's `vtkExodusIIReader` applies. **Fixed in v16.17.0:** until then both engines read and wrote them in VTK's order, so ParaView placed the mid-edge nodes of a `HEX20`/`HEX27` meshio++ had written on the wrong edges, and quadratic Exodus meshes from Cubit or SEACAS read wrongly the same way.

The write-side reverse map picks one canonical Exodus name per meshio++ type (e.g. `hexahedron → HEX8`, `tetra → TETRA`, `tetra4 → TET4` — a distinct entry from plain `tetra`).

`SPHERE` is the one-node element particle codes use — peridynamics solvers such as [PeriLab](https://github.com/PeriHub/PeriLab.jl) write whole meshes of them — and maps to meshio++'s `vertex`. Its radius is not part of the connectivity; it lives in a per-element attribute (below).

## Data mapping

- `point_data` — arbitrary names, with automatic recombination: names ending in `X`/`Y`/`Z` are checked for sibling `Y`/`Z` names and, if found, stacked into a 3-component vector; names ending `_R`/`_Z` are checked for a sibling and stacked into a 2-component vector. An array of any shape is written, one variable per component (see [Components](#components)).
- `cell_data` — arbitrary names, one array per cell block. A variable the file has only for some blocks (a zero of `elem_var_tab`) is NaN on the others, and `float64` there if it was an integer. Written as element variables since v9.9.0 (`vals_elem_var{j}eb{k}`); before that, dropped.
- `cell_data["exodus:attr:<NAME>"]` — per-element attributes (see [Element attributes](#element-attributes)).
- `regions` — element blocks, node sets and side sets (see [Named regions](#named-regions)). `point_sets` is a compat view over the `Point` regions.
- `mesh.info` — free-text strings from `info_records`; `mesh.qa_records` — the `qa_records`.
- `point_data["global:node_id"]` and `cell_data["global:cell_id"]` — the file's `node_num_map` and `elem_num_map` (block-major), read when present and not the identity, and written back as the maps rather than as variables. See [ghosts, owners and global ids](../ghosts.md).

## Element attributes

Exodus stores a fixed number of floating-point **attributes** per element of a block, in `attrib{k}` and named by `attrib_name{k}`. They are the standard home for a value the connectivity cannot express: a `SPHERE`/`CIRCLE` element's **radius**, a beam's cross-section area, a shell's thickness. Since v9.3.0 they read and write as ordinary `cell_data`, under the `exodus:attr:` prefix:

```python
mesh = meshioplusplus.read("particles.exo")
radius = mesh.cell_data["exodus:attr:RADIUS"]   # one array per cell block
```

The prefix is what makes the mapping unambiguous in both directions. On read it keeps an attribute from colliding with a same-named element *variable* (`name_elem_var`), which is a genuinely different concept — attributes are constant in time, element variables are per-time-step. On write it is the only signal telling the writer which `cell_data` arrays belong in `attrib{k}`; everything else in `cell_data` is left alone.

Three rules follow from `cell_data` having exactly one array per cell block while Exodus attributes are per block:

- Values are always **float64** on read, whatever the on-disk type — Exodus attributes are floating point by definition, and the NaN below needs somewhere to live.
- A block the file gives no such attribute is filled with **NaN**. There is no "absent" to report in a `cell_data` array, and the name is still information.
- On write, a block whose values are **all** non-finite is left out again. That is exactly the NaN the reader fills in, so a file where only some blocks carry an attribute round-trips instead of gaining NaN attributes; the only thing lost is a genuinely all-NaN attribute, which carries no information anyway.

An attribute is one value per element, so a multi-component array under this prefix is a `WriteError` naming it rather than a silent flatten. Unnamed attributes (a blank `attrib_name{k}`, which SEACAS writes often enough) are named by their 1-based column, `exodus:attr:attribute1` and so on, so two blocks agree on which one is "the first".

## Named regions

Since v8.6.0 the reader maps all three of Exodus's grouping concepts onto [regions](../regions.md):

| Exodus | Region kind | Name from | `tag` from |
|---|---|---|---|
| `connect{k}` (element block `k`, blocks without elements counted) | `cell` | `eb_names`, else `"Block <id>"` | `eb_prop1` |
| `node_ns{k}` (node set) | `point` | `ns_names`, else `"Nodeset <id>"` | `ns_prop1` |
| `elem_ss{k}`+`side_ss{k}` (side set) | `side` | `ss_names`, else `"Sideset <id>"` | `ss_prop1` |

Cell entries are **global block-major** cell indices; side entries are `(global cell, local facet)` pairs. Two element blocks of the *same* element type stay distinguishable, since the name and tag come from per-block arrays — which is exactly what a materials assignment depends on.

**Exodus side numbering is not meshio++ facet numbering.** Exodus orders an element's sides its own way, so the facet column is remapped through `exo_face_index` (the twin of `abq_face_index`) rather than stored raw; a gtest pins every entry against `detail/cell_faces.hpp` by node set. An unmappable `(cell type, side)` pair is skipped rather than stored pointing at the wrong face.

**Element blocks round-trip since v9.9.0.** The writer recovers `eb_names` by inverting the read path: a `Cell` region whose canonical entries are exactly the contiguous global range `[base_k, base_k+1)` *is* block `k`'s name. Entries are sorted and de-duplicated by `AddRegion`, so "covers exactly this block" is a first/last check rather than a set comparison. `eb_names` is written only when at least one block is actually named; a block with no matching region gets `""`, which is what SEACAS itself writes.

**Node/side output is native and reference-backed.** Point regions (including Python's compatibility `point_sets`) become node sets; Side regions become side sets through the inverse of `exo_face_index`. Names, explicit non-negative `tag` ids and empty groups survive. Missing ids receive the lowest available positive ids in deterministic `(name, dim, tag)` order, separately per set kind. Duplicate explicit ids within a kind, NUL-containing names, out-of-range point/cell indices and unsupported facets are write errors detected before the destination is created or truncated. `len_string` grows to fit set names; empty memberships have status zero. Exodus does not store a region's arbitrary `dim`: readers reconstruct dimensions from the kind/cell topology.

## Time steps

Exodus stores every data array with a leading `time_step` dimension. Before v8.6.0 the reader always took the first step and warned "Skipping some time data"; now `ReadOptions::mTimeStep` selects one:

- `0` (the default) is the first step, so existing behaviour is unchanged.
- Negative values count from the end; `-1` is the last step, which is what "the final state of the simulation" means without knowing the count up front.
- Out of range is an **error naming the available count**, never a silent clamp — quietly returning step 0 for a request of step 7 is the failure this option exists to remove.

`read_metadata(...)["time_values"]` reports the recorded times (from `time_whole`), so a step request is checkable before it is issued. Exodus is registered as an options-aware reader, so `reader_supports_options("exodus")` is true and the option reaches every binding: `time_step=` in Python, `mio_read_opts.time_step` in C, `m%read(..., time_step=)` in Fortran, `ReadOptions(time_step=)` in Julia, `mio_read(time_step=)` in R, `readMeshSelective(path, {timeStep})` in WASM, and `--time-step=N` in both CLIs.

## Stateful series writing

```python
with meshioplusplus.exodus.TimeSeriesWriter("run.e") as writer:
    writer.write_points_cells(mesh)  # fixed geometry, sets and exodus:attr:* arrays
    for time, state in states:
        writer.write_data(time, state)
    writer.flush()
```

The C++ class is `ExodusTimeSeriesWriter`, exposed explicitly as `_core.ExodusTimeSeriesWriter` in netCDF-enabled builds. The public Python class selects it when available and otherwise uses `netCDF4`. `write_points_cells(mesh)` runs exactly once; the first `write_data(time, mesh)` fixes point/cell field names, dtypes and shapes. Subsequent steps must have the same point count and cell block types/sizes and the same field schema. Time must be finite and is stored as float64. Geometry, memberships and `exodus:attr:*` arrays on step meshes are ignored; the grid's attributes remain static. Names use up to 33 non-NUL UTF-8 bytes for step fields. Multi-component fields retain the single-state writer's meshio++ extension layout.

`flush()` publishes completed steps without closing; `finalize()` closes and is idempotent. Writes after finalization fail. Context-manager exit finalizes; native destruction closes the file, but explicit finalization is needed to observe close errors. No history of step meshes is retained. This is a truncate-only writer, not a restart/append reader of an existing file. `write_sequence("run.e", steps)` and sequence pipeline fan-in use it; format-specific Encoding/Codec/FloatFormat options are not supported for a series. Ordinary `write(path, mesh)` still writes one state with `field_data["exodus:time"]` (or zero) as its time.

The flat surfaces expose the same lifecycle: C `mio_exodus_series_create` / `write_points_cells` / `write_data` / `flush` / `finalize` / `num_steps` / `finalized` / `free`; Fortran `mio_exodus_series`; Julia `ExodusSeries` with `write_points_cells!`/`write_data!`/`flush!`/`finalize!`/`close`; R `mio_exodus_series_*`; WASM `createExodusTimeSeriesWriter`. Builds without netCDF fail by name through their usual error channel rather than missing C symbols. Both CLIs reach series writing through their sequence/fan-in commands.

## Assemblies

Exodus 8 assemblies (`assembly_entity<id>` over `num_entity_assembly<id>`, with `_id`, `_type`, `_name` and `_typename` attributes, the layout SEACAS's `ex_put_assemblies` writes) are read and written by both engines as `mesh.exodus_assemblies`, a list of `{"name", "id", "type", "members"}` dictionaries (`ExodusInfo::mAssemblies` in C++), `type` being Exodus's code for the members (1 element block, 2 node set, 3 side set, 16 assembly). Members are held by the names of the regions the reader makes of them, not by the file's ids, because a write renumbers the element blocks: the writer maps each name back to the id it gives that block or set. A member the mesh no longer holds is dropped with a warning, and an assembly left with none is not written, as Exodus refuses an empty one. The layout is taken from SEACAS's source; no file SEACAS wrote was at hand to read. The flat bindings see them as the regions below, and write them from those.

Assemblies are also [regions](../regions.md#nested-groups), named by their `/` path: an assembly listed by an assembly of assemblies sits below the first assembly (by id) that lists it, so `top` holding `core` gives `top` and `top/core`. Each holds the union of its members, the blocks' cells, the node sets' points or the side sets' sides, a nested assembly's members included, and a region of that kind with the same name already there is kept instead. An assembly whose members are of more than one kind, or none, is a `meshio:tree` entry when no region lies below it. `mesh.exodus_assemblies` stays what is written: a region named like an assembly path is not written as a set nor taken as a block name, so a file read and written back keeps its sets, block names and assemblies, and its assembly regions come back the same. A cycle (an assembly below itself) ends the path at the assembly met twice.

A mesh without `exodus_assemblies` gets them from its cell regions, so that the groups of another format survive: a region made of several whole blocks, or of one and named by a `/` path or with regions below it, is written as an assembly. It is an assembly of assemblies where the regions right below it make it up and their last names are unique; otherwise it lists its blocks and has its whole path for a name, which reads back as the same region. A region that is one block under no plainer name stays that block's name, and one that cuts through a block has no counterpart in Exodus and is dropped, as before.

## Components

An Exodus variable is one number per node or element. An array with more is written as one variable per component: `<name>X`, `<name>Y`, `<name>Z` for three, `<name>_1`, `<name>_2`, ... for any other number, the array's trailing dimensions in C order. ParaView and SEACAS show the three as a vector.

So that meshio++ reads back exactly the array it wrote, an integer attribute `meshio_shapes` on `name_nod_var` and `name_elem_var` lists `first variable, number of trailing dimensions, dimensions...` for each such array. It is used only while the variables still have the names above, so a file another tool edited reads as its scalars, joined by the `X`/`Y`/`Z` rule. The global attribute `meshio_exact_points` likewise has the points read back with their own number type and dimension. Files written before v24 kept several components in one variable with extra dimensions; they are still read, but SEACAS's tools find no variables in them.

## Nemesis families

A decomposed run's files, `<base>.<N>.<p>` beside each other (`mesh.e.4.0` ... `mesh.e.4.3`, `p` zero-padded or not, `<base>` ending in `.e`, `.exo`, `.ex2`, `.g` or `.gen`), are read as one mesh by both engines: reading any member, or the missing base `mesh.e` whose members exist, reads every member and merges them by their number maps, `node_num_map` and `elem_num_map`, which are the global ids (`global:node_id`, `global:cell_id`; an absent map means the identity). Points come out in ascending global node id, each once; cells grouped by type and element block, in ascending global cell id; `cell_data["partition:part"]` names the member each cell came from; node sets, side sets and element blocks are unioned across the members; the info and QA records and the field data are the first member's. `piece=` reads one member alone (negative counts from the end). A missing member is a `ReadError` naming it, and the extension rule sends `mesh.e.4.0` to this reader in every binding and both CLIs. Nemesis' own metadata (`elem_mapi`, the communication maps) is not needed for that and not read.

Writing to a member's name a mesh whose integer `cell_data["partition:part"]` says which piece each cell is in writes the whole family:

```python
mesh = meshioplusplus.read("mesh.e")
mesh.cell_data["partition:part"] = parts  # one integer array per block, 0 to 3
meshioplusplus.write("mesh.e.4.0", mesh)  # mesh.e.4.0 ... mesh.e.4.3
```

The name says how many pieces there are; a part outside them, or a piece without a cell, is a `WriteError` before anything is written. The piece number is as wide as the count (`mesh.e.16.07`), as SEACAS's tools want it. Without `partition:part` that name is written as the one file it is. Each member has every element block, node set and side set, empty or not, the number maps (from `global:node_id` and `global:cell_id` when the mesh has them, `1..n` otherwise) and what Nemesis adds: the whole mesh's counts, the internal and border nodes and elements, and per neighbouring piece the shared nodes (`n_comm_*`) and the shared sides (`e_comm_*`), in the same order in both pieces. Points no cell uses belong to no piece and are left out with a warning; variables of node and side sets are not split and are dropped.

Checked both ways against SEACAS (`trilinos` 15.1.1 from conda-forge): a family its `decomp` wrote reads equal to the serial file (one is committed in `tests/python/meshes/nemesis/`), and the family meshio++ writes, joined by its `epu`, is the serial file to `exodiff`.

## Quirks & limitations

- **A NUL-terminated `elem_type` used to fail the read.** netCDF text attributes carry an explicit length, and NetCDF.jl — which is what [PeriLab](https://github.com/PeriHub/PeriLab.jl) and other Julia solvers write Exodus with — counts the C string's terminating NUL as part of it. So a `SPHERE` block arrives as the 7 characters `"SPHERE\0"`, which matched no key in the C++ reader's type table: the read failed with `Exodus: unknown element type SPHERE`, the NUL invisible in the message because `std::runtime_error::what()` is a `const char*` that stops at it. `netCDF4` strips the NUL on the way in, so the Python reference never saw this and the shim's silent fallback hid it everywhere **except WASM**, which has no fallback — which is how it surfaced as [VSCode-MDPA-Preview#63](https://github.com/loumalouomega/VSCode-MDPA-Preview/issues/63) rather than as a Python bug. Fixed in v9.3.0: both readers now trim trailing NULs and spaces before the lookup. The same normalization covers fixed-width writers that pad with spaces.
- The point-data name recombination (`categorize()`) has a **deliberately preserved quirk**: the check for a paired variable uses Python truthiness on the found array index, so an index of exactly `0` is treated the same as "not found". This is a latent edge case in the reference implementation that the C++ port reproduces on purpose, rather than silently fixing — changing it would make the two implementations disagree on some inputs.
- `qa_records`/`info_records` are **provenance strings**, and `NDArray` has no string dtype, so they cannot ride on the mesh. They travel in an `ExodusInfo` side-channel struct (the `MedInfo`/`OpenFoamInfo` pattern: `mInfoRecords` and `mQaRecords`) that the pybind binding attaches as `mesh.info` and `mesh.qa_records`, and takes back from them on write (`write_exodus(path, mesh, info)`). The flat bindings keep them, and the assemblies, in the handle `mio_read_with_info` returns: C `mio_exodus_info_*`, Fortran `info%exodus_*`, Julia `exodus_info`, R `mio_exodus_info`, Octave `mio.exodus_info`, Rust `FormatInfo::exodus`, and WASM `{info: true}` (`infoRecords`, `qaRecords`, `assemblies`).
- Before v8.6.0 the C++ reader **threw** on `qa_records`, `info_records`, `ns_names` and `node_ns*`, routing the whole file to Python. Since every file SEACAS, Cubit or Sierra writes carries `qa_records`, that made Exodus entirely unreadable from **WASM**, which has no Python fallback to defer to. Fixed; see [Time steps](#time-steps) and [Named regions](#named-regions) for what those variables now produce.
- **Ordinary `cell_data` round-trips since v9.9.0** as element variables (`name_elem_var`, an all-ones `elem_var_tab` truth table, and one `vals_elem_var{j}eb{k}` per variable × block). Before that neither writer emitted any of it, so every `cell_data` array except the `exodus:attr:`-prefixed ones was silently dropped while `point_data` round-tripped. The prefix stays explicit for the same reason it always was: an attribute is a *different* Exodus concept (constant in time, one column per element), so "write every cell_data as an attribute" was never the right rule. A field that does not have one shape on every block is skipped with a warning.
- **Fixed in v9.9.0: a heap buffer overflow in the C++ reader.** Assembling a `cell_data` array allocated a scalar `{total}` buffer and then `memcpy`'d each block's full `Nbytes()` into it, so a multi-component element variable wrote `n*k` bytes into `n` bytes of space. Pre-existing, but unreachable until this release's writer started emitting element variables, and not reachable from any real SEACAS file: none carries a multi-component element variable, and since v24 meshio++ writes none either.
- **One step per ordinary write.** A `Mesh` is one state; use [the stateful writer](#stateful-series-writing) for multiple steps in one file.
- A file with `num_dim = 2` (`coordx`/`coordy`, no `coordz`) reads back with **3-component** points whose `z` column is zero, on both paths. That is upstream meshio's behaviour and is kept.

## Notes

- Read/written through the C++ core when built with `MESHIO_WITH_NETCDF`, otherwise through `netCDF4`.
- Read/written through the C++ core when built with netCDF, otherwise through `netCDF4`.
- The regression file itself is committed at `tests/python/meshes/exodus/DCBmodel_PD_solid.e` (Git-LFS): a real PeriLab double-cantilever-beam run — 504 one-node `SPHERE` particles in four blocks, 2-D coordinates, nine nodal fields, ten time steps, and a damage field that goes from 0 to 0.48 across them, so a reader silently pinned to step 0 fails rather than merely differs. It is BSD-3-Clause, redistributed unmodified with its notice and licence text; see that directory's `README.md`. A hand-authored fixture can reproduce the *shape*, but only a file written by that toolchain has the NUL-terminated `elem_type` naturally, which is why both exist.
- `tests/python/meshes/exodus_vtk/` holds five files other tools wrote, from VTK's test data (BSD-3-Clause): the assemblies SEACAS's IOSS writes, `NFACED` blocks, face and edge connectivity, and `WEDGE18`. The values read from its larger files (`can.ex2`, `disk_out_ref.ex2`, `box-noglom.ex2` and others) were compared once with `vtkExodusIIReader`'s.
- Tests round-trip synthetic meshes, **plus** two hand-authored fixtures built at test time by `tests/python/exodus_fixture.py`: a SEACAS/Cubit-shaped one (`qa_records`, two same-type element blocks, two node sets, one side set, three time steps) and a peridynamics-shaped one (2-D `coordx`/`coordy`, NUL-terminated `elem_type`, one-node `SPHERE` blocks, a `RADIUS` attribute on one block only). They are hand-authored because meshio++'s own writer emits none of that, so a round-trip test could not have caught either the `qa_records` defect or the `elem_type` one. The NUL-terminated attribute cannot be written through `netCDF4` at all (it strips the NUL), so the fixture patches the classic-format bytes: an attribute is `[nc_type][nelems][value padded to 4 bytes]`, and since `len("SPHERE")` is not a multiple of 4 the padded size is the same for 6 and 7 characters, so bumping the recorded count rewrites four bytes in place and shifts nothing. The gtest counterpart (`tests/cpp/test_netcdf_formats.cpp`) builds its fixture through the netCDF C API instead, where the length is simply a parameter.
