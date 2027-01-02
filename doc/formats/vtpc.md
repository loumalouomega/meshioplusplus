# VTK XML PartitionedDataSetCollection (`.vtpc`)

An index of partitioned datasets, each a list of standalone VTK XML files, and a tree of names over them, the data assembly. It is what VTK 9.2 and ParaView 5.10 put in place of [`.vtm`](./vtm.md): a node of the tree lists datasets by number, so one dataset can be in several groups without being stored twice. Both engines read and write it (`formats/vtpc.{hpp,cpp}`, `meshioplusplus.vtpc`).

| | |
|---|---|
| **Format name** | `vtpc` |
| **Extensions** | `.vtpc` |
| **Read / Write** | ✓ / ✓ |
| **Extra dependencies** | — (zlib for compressed pieces, as VTU) |

## Writing

```python
meshioplusplus.write("model.vtpc", mesh)
meshioplusplus.vtpc.write("model.vtpc", mesh, compression="zstd")  # or "zlib", "lz4", None
```

The cells are divided by the set of cell regions they are in: each distinct set makes one dataset, and each region is a node of the assembly that lists the datasets it is made of. Regions that overlap, contain one another or are empty therefore all come back, and no cell is written twice. A region's `/` [path](../regions.md#nested-groups) gives the node's place in the tree, and an entry of `field_data["meshio:tree"]` is a node without datasets. A mesh with no cell region is one dataset and no assembly.

```
model.vtpc
model/model_0_0.vtu      <- <stem>/<stem>_<dataset>_<partition>.vtu, as VTK names them
model/model_1_0.vtu
```

`cell_data["partition:part"]` divides each dataset into its partitions, one file per value. A dataset is called after the smallest region that holds it. Point and side regions, and field data, are in the files.

A node is written with the attributes `label` (the name as given: VTK allows letters, digits, `_`, `-` and `.` only in a node's own name), `kind="cell"`, and `dim` and `tag` where the region has them.

## Reading

```python
mesh = meshioplusplus.read("model.vtpc")
mesh = meshioplusplus.read("model.vtpc", piece=2)   # one file, counted over every dataset
```

The files (`.vtu`, `.vtp`, `.vti`, `.vtr`, `.vts`) are merged without welding, points on the border of two datasets staying double ([`clean`](../clean.md) welds them). Blocks of one cell type stay apart per dataset, so an Exodus element block remains a block.

| In the file | In the mesh |
|---|---|
| an assembly node that lists datasets | a `cell` region of their cells, named by the path of labels below the root |
| a node with nothing below it | an entry of `field_data["meshio:tree"]` |
| the root's own name and datasets | not kept |
| a dataset's name, when no node that lists it has the same | a `cell` region |
| datasets without names, in a file without an assembly | the regions `block_0`, `block_1`, ... |
| a dataset of several files | `cell_data["partition:part"]`, unless the files bring the array |

`read_metadata` sums the headers of the files and lists the same regions. Exodus [assemblies](./exodus.md#assemblies) go through `.vtpc` and back: `exo → vtpc → exo` keeps the blocks and the nested hierarchy.

## Checked against VTK

`tests/python/test_vtpc.py` reads what we write with `vtkXMLPartitionedDataSetCollectionReader`, compares the assembly it finds, and reads back what `vtkXMLPartitionedDataSetCollectionWriter` makes of it. ParaView 6.2 opens the files with the same tree in its Multiblock Inspector.

## See also

- [`.vtpd`](./vtpd.md), one partitioned dataset; [`.vtm`](./vtm.md), the older container; [VTKHDF](./vtkhdf.md), the same model in one HDF5 file.
