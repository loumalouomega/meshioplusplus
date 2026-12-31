# OpenVDB (`.vdb`)

Sparse volumetric grids (level sets, signed distance fields, density/smoke volumes, and vector fields) exchanged with Blender, Houdini, and ParaView.

## Backend and installation

OpenVDB support is provided through the runtime `openvdb_provider()` (`src/cpp/providers/openvdb/openvdb_provider.cpp`), backed by `libopenvdb` (Apache-2.0 since OpenVDB 12.0.0). Install the Python add-on wheel with `pip install meshioplusplus[openvdb]` (`meshioplusplus-openvdb`), or build from source with `-DMESHIOPLUSPLUS_WITH_OPENVDB=ON` (point `OPENVDB_ROOT` at an install built by `build/build-openvdb.sh`, which builds OpenVDB 12.0.1 with oneTBB, Blosc and zlib as static libraries, or use a system `libopenvdb-dev`). Without a registered provider, `read_openvdb` and `write_openvdb` raise `Unsupported` / `NotImplementedError`.

## Reading

`read_openvdb` opens all grids in a `.vdb` file, computes the union active-voxel bounding box across the grids, and materialises it as a uniform 3D `hexahedron` lattice (`detail::lattice_build_mesh`) whose voxel centres lie at `indexToWorld(Coord(i, j, k))`. Supported grid value types are `FloatGrid` (`float32`), `DoubleGrid` (`float64`), `Int32Grid` (`int32`), `Int64Grid` (`int64`), `BoolGrid` (`uint8`), `Vec3SGrid` (`float32 (N, 3)`), and `Vec3DGrid` (`float64 (N, 3)`). Active voxels are marked in cell data `openvdb:active` (`uint8`), and the voxel size is stored in field data `openvdb:voxel_size` (`float64 (3,)`).

## Writing

`write_openvdb` accepts any non-empty uniform 3D hexahedral lattice recognised by `detail::lattice_from_mesh` (such as [`voxelize`](../voxelize.md) or [`sdf`](../sdf.md) output) and refuses non-lattice meshes with `WriteError`. Scalar and 3-component vector cell-data arrays are written as matching OpenVDB grids (`sdf:distance` is written as a `GRID_LEVEL_SET` `FloatGrid`; see below), pruned with `pruneGrid()`; when `openvdb:active` cell data is present, only active voxels are populated. A geometry-only lattice with no cell data writes a constant `1.0` occupancy `FloatGrid` named `density`.

A level set stores the distances of a narrow band and one background value for everything else, which readers take as `+background` outside the surface and `-background` inside. The background is the width of the band: the smallest distance among the cells `openvdb:active` leaves out, or the largest one written when every cell is active. Cells left out with a negative distance are stored as `-background`, so a closed surface keeps its inside. (Up to v23.1.1 the background was `0`, which Blender's Volume to Mesh turned into a second shell at the inner edge of the band.)

## Checks

`tests/python/test_openvdb_blender.py` writes a narrow-band ball and a fog ball and opens both in Blender's own OpenVDB loader: the grid's name, type and index-to-world matrix, the bounds, and the surface its Volume to Mesh modifier makes, whose radius must be right to a tenth of a voxel. Checked with Blender 4.2 (the `blender` CI job) and 5.3, whose bundled OpenVDB module also counts the active voxels. `tests/wheel_openvdb_smoke.py` checks the add-on wheel.
