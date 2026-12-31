# VTK XML PartitionedDataSet (`.vtpd`)

VTK's XML `PartitionedDataSet` format (`.vtpd`, roadmap 2.4.10.1) stores an index file listing one or more standalone VTK XML piece files (`.vtu`, `.vtp`, `.vti`, `.vtr`, `.vts`) belonging to a single partitioned dataset. Both engines read and write `.vtpd` (`formats/vtpd.{hpp,cpp}`, `meshioplusplus.vtpd`).

| | |
|---|---|
| **Format name** | `vtpd` |
| **Extensions** | `.vtpd` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — |

## Reading

```python
import meshioplusplus

mesh = meshioplusplus.read("solution.vtpd")
```

Pieces are read in index order and merged with `partition:part` cell data recording each piece's partition index (`index=` attribute, or document order when omitted), unless a piece brings that array. Each piece is a `cell` region too, under its `name=` or `part_<index>`, when there is more than one. `piece=` reads one of them (negative counts from the end).

## Writing

```python
meshioplusplus.write("solution.vtpd", mesh)
```

When `cell_data["partition:part"]` is present, one `.vtu` piece is written per unique partition ID into `<stem>/part_<p>.vtu` alongside the `.vtpd` index file. Otherwise a single piece is written.

Several datasets, or cell regions as a tree over them, need the collection: [`.vtpc`](./vtpc.md).
