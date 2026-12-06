# Merging the pieces of a decomposition

`meshioplusplus.merge_partitions(pieces)` puts the pieces of one domain decomposition back together as one mesh. Each piece's halo is dropped, and the owned cells are merged by the [global ids](./ghosts.md). It is the reassembly that [`partition`](./partition.md) with `ghost_layers` and `record_ids=True` undoes, and it works on pieces from any producer that writes the [ghost, owner and global-id names](./ghosts.md): `partition`, a ghosted `.pvtu` read piece by piece, or a solver's per-rank output.

![The six ghosted pieces of a bracket merged back, coloured by partition:part](/images/merge_partitions.png)

```python
import meshioplusplus as mio

serial = mio.read("part.vtu")
pieces = mio.partition(serial, 4, ghost_layers=2, record_ids=True)
mio.pvtu.write_pieces("part.pvtu", pieces)

back = [mio.read("part.pvtu", piece=i) for i in range(4)]
mesh, report = mio.merge_partitions(back, return_report=True)
# mesh has serial's points and cells, in serial's order; report holds
# num_pieces and num_ghost_cells (the halo cells dropped)
```

## What it does, piece by piece

1. **The halo is dropped.** A cell is a ghost when `partition:ghost` > 0, or, on a piece without it, when its `vtkGhostType` has the `DUPLICATECELL` bit (1). A piece with neither keeps every cell. `drop_ghosts=False` keeps the halo; each shared cell then still comes out once, because the merge is by id.
2. **The ids are found.** `global:node_id` / `global:cell_id` are used when the piece has them. Otherwise `partition:original_point_id` / `partition:original_cell_id` (0-based) plus one are used. A piece with neither gets 1-based identity ids, so pieces without any ids overlap rather than concatenate (use [`merge`](./merge.md) for those).
3. **The per-piece arrays go.** `partition:ghost`, `partition:owner`, `partition:part`, `vtkGhostType` and the `partition:original_*` ids describe one piece and mean nothing in the merged mesh, so they are not carried. Every other `point_data` and `cell_data` array is carried.
4. **The pieces are merged by id.** This is the shared `merge_by_global_id` the Nemesis family read uses. Points come out in ascending global-id order, and cells come out grouped by type and named region in ascending global-id order. The result carries `partition:part`, the 0-based index of the piece each cell came from. `global:node_id` / `global:cell_id` are kept unless they are the identity map (1, 2, … in output order), as an Exodus read does not keep one.

`partition:original_cell_id` counts within its cell block, so on this fallback each block's ids are offset by the cells of the blocks before it (block `b` held the largest id any piece holds in it, plus one); the pieces must then share one block structure, which `partition` gives them, and pieces that do not are refused.

So a decomposition made with `record_ids=True` comes back exactly: the same points, connectivity and data, in the serial order, and with `partition:part` equal to `partition_labels`. The blocks of one cell type come back as one block (a Gmsh mesh's blocks per entity are gathered), its cells in their serial order.

## Surfaces

| Surface | Spelling |
| --- | --- |
| Python | `merge_partitions(pieces, *, drop_ghosts=True, return_report=False)` |
| C++ | `merge_partitions(std::vector<const Mesh*>, MergePartitionsOptions{mDropGhosts})` → `MergePartitionsResult{mMesh, mNumPieces, mNumGhostCells, mWarnings}` (`operations/merge_partitions.hpp`) |
| C | `mio_merge_partitions(pieces, count, drop_ghosts, &num_ghost_cells)` |
| Fortran | `mio_merge_partitions(pieces, drop_ghosts, num_ghost_cells, stat, errmsg)` |
| Julia | `merge_partitions(pieces; drop_ghosts=true)` → `(; mesh, num_pieces, num_ghost_cells)` |
| R | `mio_merge_partitions(pieces, drop_ghosts = TRUE)` → `list(mesh, num_pieces, num_ghost_cells)` |
| Octave / MATLAB | `mio.merge_partitions(pieces, 'drop_ghosts', true)` → struct |
| WASM | `mergePartitions(pieces, dropGhosts)` → `{mesh, numPieces, numGhostCells}` |
| CLI (both) | `meshioplusplus merge-partitions PIECE... OUTFILE [--keep-ghosts]` |
| MCP | `merge_partitions(input_paths, output_path, input_format, output_format, drop_ghosts)` |

There is no pipeline step, as for `merge`: a pipeline transforms one mesh, and this operation takes several.

## Limits

- A cell that two pieces both own (no halo flag on either) is kept once, from the first piece that holds it. Which copy is kept matters only when the copies' data differ.
- The Python fallback, used without the C++ core, does not carry named regions through the halo drop. The core does.
- Rectangular cell blocks only in the Python fallback. The core handles ragged blocks too.
