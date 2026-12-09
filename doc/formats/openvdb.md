# OpenVDB (`.vdb`)

Sparse volumetric grids (level sets, signed distance fields, density/smoke volumes, and vector fields) exchanged with Blender, Houdini, and ParaView.

## Backend and installation

OpenVDB support is provided through the runtime `openvdb_provider()` (`src/cpp/providers/openvdb/openvdb_provider.cpp`), backed by `libopenvdb` (Apache-2.0 since OpenVDB 12.0.0). Install the Python add-on wheel with `pip install meshioplusplus[openvdb]` (`meshioplusplus-openvdb`), or build from source with `-DMESHIOPLUSPLUS_WITH_OPENVDB=ON` (point `OPENVDB_ROOT` at an install built by `build/build-openvdb.sh`, or use a system `libopenvdb-dev`). Without a registered provider, `read_openvdb` and `write_openvdb` raise `Unsupported` / `NotImplementedError`.

## Reading

`read_openvdb` opens all grids in a `.vdb` file, computes the union active-voxel bounding box across the grids, and materialises it as a uniform 3D `hexahedron` lattice (`detail::lattice_build_mesh`) whose voxel centres lie at `indexToWorld(Coord(i, j, k))`. Supported grid value types are `FloatGrid` (`float32`), `DoubleGrid` (`float64`), `Int32Grid` (`int32`), `Int64Grid` (`int64`), `BoolGrid` (`uint8`), `Vec3SGrid` (`float32 (N, 3)`), and `Vec3DGrid` (`float64 (N, 3)`). Active voxels are marked in cell data `openvdb:active` (`uint8`), and the voxel size is stored in field data `openvdb:voxel_size` (`float64 (3,)`).

## Writing

`write_openvdb` accepts any non-empty uniform 3D hexahedral lattice recognised by `detail::lattice_from_mesh` (such as [`voxelize`](../voxelize.md) or [`sdf`](../sdf.md) output) and refuses non-lattice meshes with `WriteError`. Scalar and 3-component vector cell-data arrays are written as matching OpenVDB grids (`sdf:distance` is written as a `GRID_LEVEL_SET` `FloatGrid`), pruned with `pruneGrid()`; when `openvdb:active` cell data is present, only active voxels are populated. A geometry-only lattice with no cell data writes a constant `1.0` occupancy `FloatGrid` named `density`.
