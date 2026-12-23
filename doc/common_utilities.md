# Common utilities

Before writing a helper, look here. Most small pieces an operation, a format or a binding needs (a number parser, a row gather, a facet table, a region remap, a bounding box, a CLI option reader) already exist once, shared, with tests and with the arithmetic the determinism digests pin. This page lists them by role, with the header or module to include and what it holds. The geometry and FEM kernels and the binding helpers have their own page, [shared geometry and FEM kernels](./geometry_kernels.md), linked below rather than repeated.

## Adding or extending a utility

1. **Search first.** Grep for the formula or loop you are about to write, read the tables below, and run `python3 tools/dup_report.py --lang all` on your change ([static analysis](./static_analysis.md#local-duplication-report)): a copy it reports is a helper you should have called.
2. **Extend the closest utility.** A missing variant (another dtype, a flat-buffer overload, an extra out-parameter) belongs beside the existing one, in its header, with its test.
3. **Otherwise add a shared one.** A helper two places need goes in a header both include, never into a second file's anonymous namespace. Start it core-private, in `src/cpp/src/detail/`, where it carries no ABI cost; move it to `include/meshioplusplus/detail/` only when an installed inline function needs it, following the [ABI policy](./abi.md). A group of related helpers is a Kratos-style class of static members (`MathUtils`, `GeometryUtils`, `BoundingBoxUtils`) with a `tests/cpp/test_*_utils.cpp`; a loop body shared by callers is a template taking the caller's part as a functor (`step_boundary_chains`, `occt_welded_triangles`). Anonymous-namespace helpers still take a prefix unique to their `.cpp`, because the [single header](./cpp_api.md) puts every source in one translation unit.
4. **Keep the arithmetic.** A share replaces a copy only when it computes the same operations in the same order; prove it with `tools/bench_ops.sh --hash` against a `BASELINE` and with the [instruction-count gate](./benchmarks.md#instruction-count-gate). When a share moves a caller's code generation, force it inline with `MIO_ALWAYS_INLINE` (`detail/always_inline.hpp`), and check the inlining of the caller's own loops too: an extra out-of-line function in a translation unit can cost its other functions their inlining (`detail/subset_gather.hpp` records a case).
5. **List it here** in the same change, in the table it belongs to.

## C++: installed `detail/` headers

Under `src/cpp/include/meshioplusplus/detail/`. Installed, so an inline body or a layout change there follows the [ABI policy](./abi.md).

### Numbers, text and bytes

| Header | Contents |
| --- | --- |
| `fast_number.hpp` | Locale-independent number parsing and formatting: `parse_double`, `snprintf_c`. Every float read or written goes through it. |
| `classic_stream.hpp` | Streams pinned to the classic locale: `make_classic_ifstream`, never a bare `std::ifstream`. |
| `parse_guard.hpp` | The checks a reader makes before trusting a count, an offset or a token from the file. |
| `read_guard.hpp` | Makes every reader entry point fail with `ReadError`, whatever the parser threw. |
| `binary_stream.hpp`, `byteswap.hpp` | A bounds-checked cursor over a byte buffer in a chosen byte order; the swap primitives. |
| `file_source.hpp`, `compressed_input.hpp`, `zlib_inflate.hpp` | Whole-file read access (memory-mapped where it helps); compressed input (`.gz`, `.bz2`, `.xz`, `.zst`, `.zip`) read as if it were not; one deflate stream of unknown size. |
| `fortran_records.hpp`, `keyword_card.hpp` | Fortran sequential records split and framed; the fixed-width card tokenizer of keyword decks. |
| `format_compat.hpp`, `source_location_compat.hpp` | Stand-ins for `std::format` and `std::source_location` where the toolchain lacks them. |

### Arrays, data and regions

| Header | Contents |
| --- | --- |
| `value_io.hpp` | Scalars read out of an `NDArray` whatever its runtime dtype (`read_int`, `read_double`, …). |
| `data_ops.hpp` | The data operations' shared vocabulary: array location lookup, owned copies (`data_owned_copy`), component checks. |
| `named_arrays.hpp`, `map_order.hpp` | Insertion-ordered `name -> NDArray` containers; the sorted-name order every writer iterates in (`sorted_keys`). |
| `ragged_csr.hpp` | The CSR form of ragged (polygon, polyhedron) blocks, its conversions and checks. |
| `subset.hpp` | `build_cell_subset`, a submesh from kept cells (points pruned, data gathered, regions remapped), and `subset_gather_rows`. |
| `region_remap.hpp` | Carrying regions through an operation: `Direct`, `FirstChild` and `Global` maps, side facets by containment ([regions](./regions.md)). |
| `src/detail/mesh_clone_block.hpp` | Core-private `append_cell_block_copy` (dense, ragged polygon, ragged polyhedron) and `remap_point_region_inverse`. |
| `ghost_names.hpp` | The ghost, owner and global-id array names (`partition:ghost`, `partition:owner`, `partition:part`, `global:node_id`, `global:cell_id`, `vtkGhostType`, ...) every format and operation uses; `_ghosts.py` is its Python twin, kept in step by `tests/python/test_ghost_names.py` ([ghosts](./ghosts.md)). |
| `mesh_carve.hpp` | A mesh split into named cell-index parts, for the multi-part writers. |
| `provenance.hpp`, `length_unit.hpp` | The provenance record every writer renders; the length-unit field-data key and its accessors. |
| `crs.hpp` | The `meshio:crs` field-data key and `mesh_crs`/`set_mesh_crs` ([units and CRS](./units.md)); LAS, UGRID netCDF and `convert_coordinates` read and write it through them. |

### Topology

| Header | Contents |
| --- | --- |
| `cell_faces.hpp`, `cell_edges.hpp`, `cell_subdivision.hpp` | Per-cell-type face, edge, refinement-edge and quad-face tables. |
| `cell_index.hpp` | The global (block-major) cell index and its inverse. |
| `cell_adjacency.hpp`, `node_adjacency.hpp`, `facet_index.hpp` | Cell-to-cell adjacency by shared node; the node graph in CSR; a cell facet found by its nodes. |
| `src/cpp/src/detail/side_of_tagging.hpp` (core-private) | `attach_side_of(mesh, facet_blocks)`: a file's own facet blocks tagged with `cell_data["meshio:side_of"]` through `FacetIndex`, returning how many facets no cell owns ([facet data](./mesh_data_model.md#facet-data)); the CGNS and UGRID netCDF readers call it. The Python twin is `_facets.attach_side_of`. |
| `node_order.hpp`, `vtk_cells.hpp` | Node-ordering permutations between formats and the VTK layout; cell blocks from VTK connectivity, offsets and types. |
| `refine_templates.hpp`, `refine_hierarchy.hpp` | `refine`'s subdivision templates; the `refine:cell_id`/`refine:parent_id` hierarchy reader. |
| `face_mesh.hpp`, `planar_skin.hpp`, `degenerate_solid.hpp` | Volume cells as a deduplicated face list; the 2-D skin of `voxelize` and `octree`; a brick with repeated nodes collapsed to its solid. |

### Geometry and search

| Header | Contents |
| --- | --- |
| `geometry.hpp`, `polyhedron.hpp` | `Vec3` arithmetic, `triple_product`, `det3`, corner readers; polygon and polyhedron measures ([kernels](./geometry_kernels.md)). |
| `spatial_hash.hpp`, `bucket_table.hpp` | The growable bucket grid `SpatialGrid`, its frozen twin `BucketTable`, and the shell and box walks both run (`grid_for_each_in_shell`, `grid_for_each_in_box`). |
| `point_triangle.hpp`, `tri_box.hpp`, `surface_distance.hpp`, `surface_normals.hpp` | Closest point on a triangle and its feature; exact triangle/box overlap; the signed-distance kernel, with `query_surface_projections_filtered` for a nearest-triangle search restricted per query (a `TriangleFilter`: `deviation`'s far-side rule, `thickness`'s sphere method); vertex normals of a soup. |
| `space_filling.hpp`, `projection.hpp`, `sym3_eigen.hpp`, `marching.hpp` | Morton and Hilbert keys; the orthographic camera and painter's order of the drawing writers; symmetric 3×3 invariants; the marching-tetrahedra cutter. |

### Format families and link checks

| Header | Contents |
| --- | --- |
| `vtk_xml.hpp`, `vtu_binary.hpp`, `xdmf_common.hpp`, `hdf5_util.hpp` | VTK XML `<DataArray>` helpers and codecs; XDMF type names and raw cell data; HDF5 helpers. |
| `src/cpp/src/detail/zip_archive.hpp` (core-private) | A ZIP container: `ZipReader` (list members, read one by name, stored or deflated; Zip64 and encryption refused by name) and `ZipWriter` (stored or level-9 deflated members dated 1980-01-01, so the bytes depend on the contents alone). The single-member `.zip` input path and 3MF use it; the Python twin of the writer is `meshioplusplus._zip`. |
| `src/cpp/src/detail/netcdf_util.hpp` (core-private, `detail::nc`) | netCDF helpers shared by the netCDF-backed formats (Exodus, UGRID NetCDF): `check` (with the format's own message prefix), `require_named_dims` (refuse a variable on a netCDF-invented `phony_dim_<n>` dimension before a read the library cannot make safe), `nc_type_of`/`dtype_of`, `read_var` (a variable or hyperslab as an `NDArray`), `var_dims`, `read_names`, `read_att_text` (NUL and blank padding trimmed), `read_ints`. |
| `nastran_model.hpp`, `ansys_model.hpp`, `abaqus_types.hpp`, `colormap.hpp`, `face_color.hpp` | The models the Nastran, Ansys and Abaqus readers share; the drawing writers' colormaps and per-face colours. |
| `link_check.hpp`, `abi_version_check.hpp`, `mesh_backend_check.hpp` | The two link-time sentinels and the paste, stringize and `gnu::used` reference they share. |

Outside `detail/`, two shared helpers for errors: `registry_unknown_format_message(format, for_write)` (`registry.hpp`) words the refusal of an unknown or compiled-out format name, naming the missing library, for both the C API and `try_read_as`; `error_from_exception(std::current_exception(), format)` (`result.hpp`) turns an in-flight exception into an `Error` with the C API's status code, and the C API's guard and the `try_*` functions both use it ([errors as values](./cpp_api.md#errors-as-values)).

Beside them, `formats/time_series_common.hpp` and `formats/drawing_options.hpp` what the format headers share (`SeriesMode`, `SeriesNamedArray`, `MESHIOPLUSPLUS_SERIES_WRITER_SPECIAL_MEMBERS`; `DrawingView`, `DrawingColoring`).

## C++: private `src/cpp/src/detail/` headers

Core-private: no installed header names them, so they change freely. The general-purpose ones:

| Header | Contents |
| --- | --- |
| `math_utils.hpp`, `geometry_utils.hpp`, `bounding_box_utils.hpp` | The Kratos-style utility classes `MathUtils` (including `SolveSymmetric3`, non-symmetric Cramer `Solve3`, `MIO_ALWAYS_INLINE` cofactor inverse `Invert3x3`, `PackTensor3x3`, and the order statistics `MedianUpper`, `QuantileNearest` and `PercentileLinear`), `GeometryUtils` (with `PointInPolygon2D`, `TetDihedralAnglesDeg` and its single-edge `TetDihedralAngleDeg`, `TriangleVertexRings`, `QuadScaledJacobian` and `ClosedSurfaceVolume`), `BoundingBoxUtils` (including `Empty`, infinity-seeded `FromPointsOrEmpty`, and the flat `FlatBox` form with `EmptyFlat`, `ExpandAxis` and `MergeFlat` for chunked reductions) ([kernels](./geometry_kernels.md)). |
| `merge_by_global_id.hpp` | `merge_by_global_id`: the pieces of a decomposed file merged into one mesh by `global:node_id`/`global:cell_id` (identity where a piece has none): points in ascending global id, cells grouped by (type, first cell region) in ascending global id, `partition:part`, regions remapped and unioned. The Nemesis family read uses it; its Python twin is `_merge_by_global_id.py` ([ghosts](./ghosts.md)). |
| `nemesis_name.hpp` | `parse_nemesis_member` and `is_nemesis_member`: parse Nemesis partitioned Exodus filenames (`<base>.<N>.<p>`, case-insensitive `.e`/`.exo`/`.ex2`/`.g`/`.gen` base with digit `N` and `p`) without `<regex>`; shared by `registry.cpp` and `exodus.cpp`. |
| `flat_id_map.hpp` | `FlatIdMap<V, FirstWins>`: contiguous ID lookup with a stable sorted fallback. Nastran, OP2 and ANSYS keep the first duplicate. Abaqus keeps the last. `nastran_model_flat.hpp` and `ansys_model_flat.hpp` hold their CSR element tables. |
| `surface_distance_chunk.hpp` | `query_distances_range`: surface distance queries over a point range, so `compute_sdf` evaluates in 4,096-point chunks instead of materialising every query and hit. |
| `surface_distance_internal.hpp` | Core-private distance-query helpers that leave the installed `surface_distance.hpp` ABI unchanged: `any_triangle_within_filtered` (early-exit existence check with optional triangle hint), `query_surface_projection_patch` (single-point patch-filtered projection without allocating a batch vector), and `query_closest_point_within` / `query_closest_points_within` (scalar and per-point squared-limit bounded nearest-surface queries). |
| `cgns_units.hpp` | The SIDS units of a CGNS `DataArray_t` and `FieldUnit`: `cgns_unit_from_sids` (exponents, additional exponents, conversion scale and named units to a unit), `cgns_sids_exponents`/`cgns_sids_additional` and the SIDS unit factors; shared by the raw HDF5 and cgnslib readers ([CGNS](./formats/cgns.md#field-units)). |
| `append_series.hpp` | `detail::append_series_write_step`: shared first-step write and subsequent-step scratch-extract-append loop for single-mesh series writers (`gmsh`, `unv`). |
| `integer_precision.hpp` | `warn_integer_precision(format, mesh)`: the once-per-array warning that a format with no integer data field (EnSight, FRD, GiD, glTF, Marc T19, the Radioss and XPLT animations, CAE) stores an integer array above 2**24 as floating point; called by the registry's writers and by `registry_write_ex`, with the Python twin `_helpers._warn_integer_precision` ([integer widths](./id_widths.md)). |
| `splitmix.hpp` | `splitmix64_mix` (the finalizer) and `SplitMix64` (`Next`, `NextUnit`): the seeded generators of `box_points` and `refine_patches`, `eigenmodes`' start vectors and the bucket table's slot hash. |
| `hash_utils.hpp` | `HashUtils::Combine`, the boost-style hash combiner, and `ArrayHash<N>` and `SizedVectorHash` built on it: the key hashes of `mfem`, `gltf`, `remesh_volume`, `refine` and `decimate_volume`, with the values of the loops they replaced. |
| `fortran_number.hpp` | `fortran_exponent_to_e`: the `D` or `d` of a Fortran real turned into the exponent letter `parse_double` reads; the readers of `mff`, `adcirc`, `code_aster`, `abaqus_fil`, `dex`, `unv` and `plot3d` call it. The Python twin is `_common.fortran_exponent`. |
| `edge_use_table.hpp` | `EdgeUseTable<Index>`: the uses of each undirected edge of a face list, grouped in `(lo, hi)` order (`Add`, `Build`, `Count`, `At`, `Find`, `CountOf`, `ForEachSharedFace`); the manifold, boundary and shared-edge passes of `boundary_layer`, `feature_fit`, `hole_fill`, `remesh`, `render`, `patch_flatten`, `tetrahedralize`, `fit_cad`, `external_mesher` and `param_disc`. |
| `intrinsic_tri.hpp` | `make_intrinsic_delaunay(SurfaceFem&, max_flips)`: edge flips in the metric of the edge lengths until every interior edge of a triangle surface has a non-negative cotangent weight, with the counts and the lengths (`IntrinsicTriReport`); `intrinsic_layout`, a triangle laid in its own plane. `mesh_operator`, `geodesic`, `eigenmodes`, `spectral_descriptors` and `intrinsic_delaunay` use them. |
| `operator_csr.hpp` | `operator_from_triplets` and `diagonal_triplets`: a `MeshOperatorResult` from triplets, with sorted unique columns; `mesh_operator`, `intrinsic_delaunay` and `transfer_operator` use them. |
| `text_utils.hpp` | `TextUtils`: `TrimView`, `LeftTrimView`, `RightTrimView` and `Trim` with the named whitespace sets the readers used (`kBlanks`, `kSpaceTab`, `kSpaceTabCr`, `kClassicSpace`), the ASCII-only `Lower`, `Upper`, `LowerChar` and `UpperChar` (no `<cctype>`, so no locale), and `EndsWithLowered` (an extension compared without case). The trims, case folders and prefix and suffix tests of some forty readers and operations forward to it or to `std::string_view::starts_with` and `ends_with`. |
| `union_find.hpp` | `UnionFind<Index>`: disjoint sets with path halving whose root is always a set's smallest index (`Find`, `Unite`, `Parent`, and `FindIn` over a caller-owned parent vector); `quad_layout`, `surface_normals`, `mesh_cad`, `step`, `repair`, `geodesic`, the shell and piece builders of a dozen operations and `external_mesher`. |
| `lattice_cells.hpp` | `detail::lattice_cells`, the cells of a structured lattice (hexahedra, quads or lines, `i` fastest); the twin of the Python `_grid.lattice_cells`, used by the EnSight block parts and the CGNS structured zones. |
| `fem_kernels.hpp`, `cell_centroids.hpp`, `predicates.hpp`, `expansion.hpp` | Tet volume, P1 tet shape gradients/stiffness/consistent mass (`tet_p1_gradients`, `tet_p1_stiffness`, `tet_p1_mass_consistent`), the edge-Gram P1 stiffness of a segment, triangle or tetrahedron in any ambient dimension (`simplex_p1_stiffness`, which reports a degenerate simplex rather than throwing), the lexicographic tet-edge table (`kTetEdgesLexicographic`), scaled-Jacobian corner factors and corner tables; per-cell centroids; exact predicates and expansion arithmetic. |
| `quadrature.hpp`, `reference_element.hpp`, `tet_fem.hpp` | Gauss–Legendre, Dunavant triangle, and Keast/Shunn–Ham tetrahedral quadrature rules (`quadrature_rule`); Lagrange and Bernstein–Bézier reference-element basis evaluation, derivatives, Jacobian mapping, and basis-change matrices; `lagrange::nodal_basis_1d`, the allocation-free 1-D nodal Lagrange basis and derivative for closed-form elements evaluated per sample (`curved_quad`, `tessellate`, MFEM's serendipity); the 5-point literals `kGaussLegendre5Nodes`/`Weights`; tetrahedral P1 FEM stiffness and mass assembly (`mesh_is_pure_tetra`, `build_tet_fem`, `tet_fem_assemble`) shared by `mesh_operator` and `smooth_field`. |
| `size_field_utils.hpp` | `SizeFieldUtils`: metric edge length of a geometrically graded isotropic size field, the metric midpoint of an edge, size interpolation and the Dijkstra gradation `h(v) <= h(u) + (hgrad - 1) |uv|` (`adapt_volume`). |
| `tet_flips.hpp` | `optimize_volume`'s worst-cell moves over a flat xyz buffer and a vector of tetrahedra, moved verbatim so `adapt_volume` runs them too: the 2-3 and 3-2 flips, edge removal and multi-face removal, the guarded ODT relocation and the worst-cell smoothing, each touching only faces and edges interior to the vector it is given. |
| `tet_remesh.hpp`, `tet_scope.hpp` | `TetRemeshStore`, the editable tetrahedral store of `adapt_volume`: tombstoned tetrahedra, per-vertex incident tetrahedra, the tagged boundary and interface faces, ridge chains parametrised by arc length, the corner / ridge / surface / interior classification and the invariant checker; `require_tet_only_blocks`, the tet-only scope check `optimize_volume` and `adapt_volume` share. |
| `facet_slots.hpp`, `slot_runs.hpp`, `dtype_table.hpp`, `ndarray_utils.hpp` | `FacetSlotUtils`; the sort-based facet and edge table; `DTypeUtils::Pick`; `NDArrayUtils` owning arrays from vectors. |
| `typed_view.hpp` | An array's elements as `int64_t` or `double`, the dtype switch hoisted (`DoubleView`, `DoubleSink`). |
| `drawing.hpp` | What the `svg` and `tikz` drawings share: the marker comment and `DrawingBuilder` of their readers, and the writers' pipeline: `drawing_write` (a genuinely 3-D mesh projected through `drawing_write_projected`, a flat one through `drawing_flat_surface`; the face colours resolved; the skipped-type warning), `drawing_fmt_num` and `drawing_color_spec`. Each writer keeps only its emitter. The Python twin is `_drawing.py` (`surface`, `warn_skipped`). |
| `complex_pairs.hpp` | The `<base>_real` / `<base>_imag` complex-field convention (`find_complex_pairs`, `ComplexPairIndex`, `find_complex_pair_for_base`); `_complex.py` is its Python twin (`complex_pairs`, `to_complex`, `from_complex`). |
| `structured_grid.hpp` | The `meshio:structured:<block>` structured-grid annotation (`set_structured_dims`, `get_structured_dims`, `strip_structured_annotations`, `rectilinear_from_mesh`, `curvilinear_from_mesh`); `_grid.py` holds the Python twin. |
| `string_field.hpp` | UTF-8 string/string-list (`<name>` + `<name>:offsets`) and boolean-mask (`meshio:bool:<loc>:<name>`) encoding in `field_data`, safe across MESHIO, NATIVE, and KRATOS backends. |
| `region_tree.hpp` | Region hierarchy helpers (`split_region_path`, `parent_region_path`, `leaf_region_name`, `build_region_tree`, `set_region_tree_nodes`/`get_region_tree_nodes` on `field_data["meshio:tree"]`). |
| `integration_points.hpp` | Unified `field_data["meshio:ip:<name>"] = [points, width, rule_id]` layout convention (`set_ip_layout`, `get_ip_layout` with legacy fallbacks, `infer_ip_rule_id`, `resolve_ip_quadrature`, which prefers a type's own `meshio:ip_coords` and resolves NaN-padded blocks of a mixed-type field) shared by Abaqus `.fil`, LS-DYNA d3plot, GiD, MED ELGA, and `operations/ip_ops.hpp`; and a format's reference frame onto meshio++'s: `reference_corner_coords` (a type's `[0, 1]` corners), `fit_reference_affine` (`ReferenceAffine`, the checked affine map between two reference elements' nodes) and `set_ip_rule` (attach `meshio:ip_coords`/`meshio:ip_weights`). Python twin: `_ip_rules.py`. |
| `vtk_write_cell.hpp`, `vtk_hex_order.hpp` | The VTK cell type and node order a VTK writer writes a block as (`vtk_type_for_write`, `vtk_order_for_write`: VTK's own types, and the fixed-order high types as VTK Lagrange cells); VTK 9.1's edge order of higher-order hexahedra across file versions. |
| `data_plumbing.hpp`, `subset_gather.hpp`, `staged_block.hpp` | Row plumbing of the topology operations (`compact_points_by_mask`, `replicate_parent_rows`, `append_rows`; `stack_padded_rows`, a multi-zone reader's points stacked with narrower zones zero-padded); the points-and-point_data gather `build_cell_subset` and `clean` share; an unchanged block staged and emitted. |
| `gzip_deflate.hpp` | `gzip_compress`: one gzip member byte-identical to Python's `gzip.compress(data, mtime=0)`, so a native writer and its twin agree (libMesh `.gz`, OpenFOAM `writeCompression on`); `gzip_compress_available`. The reading side is `compressed_input.hpp`'s `decompress_bytes`. |
| `point_field_check.hpp` | `require_point_field`, the always-inlined validation `gradient` and `hessian` share: the named array must be point data, each rejection with its own prefixed message. |
| `always_inline.hpp` | `MIO_ALWAYS_INLINE` and `MIO_ALWAYS_INLINE_LAMBDA`, for a share the instruction gate shows moved its caller's code generation; `MIO_NOINLINE`, for a cold branch whose inlined body costs its caller the hot path's inlining (`convert_coordinates`' CRS reprojection). |
| `text_cursor.hpp`, `chunked_parse.hpp`, `row_writer.hpp`, `open_source.hpp`, `cow_source.hpp` | Text readers' lines, tokens and numbers (the integer parsers share `text_scan_int`, the always-inlined sign-and-digits scan); numbers parsed in parallel; ASCII rows formatted in parallel and streamed in order; a reader's file through `FileSource`; copy-on-write file bytes. |
| `exact_weld.hpp`, `weld.hpp`, `node_table.hpp`, `utf8.hpp` | First-seen numbering of identical rows (STL, glTF, WKT); keep-first welding (`clean`, `merge`); the TetGen/Triangle `.node` table; UTF-8 encoding. |
| `point_kdtree.hpp`, `point_knn.hpp`, `tri_bvh.hpp`, `tri_pairs.hpp`, `tri_tri.hpp`, `bucket_build.hpp` | a flat median-split KD-tree whose `PointKdTree::Nearest` returns the exact nearest id (lowest id on ties; `interpolate`); k-nearest points over a frozen grid; a triangle BVH; overlapping triangle pairs; exact triangle/triangle intersection; the grid build. `PointKnn::CountWithin` counts the points within a radius of a query, stopping at a limit (the radius outlier filter), and `PointKnn::WithinRadius` returns the sorted indices of all points within a radius (`deform_rbf` Wendland C2 support). |
| `point_locator.hpp` | The simplex search of `interpolate`'s barycentric mode as `PointLocator` (a simplexified mesh, the quantised box grid, the first containing simplex in ascending order), with `point_grid_cell_size`, `tet_contains` and `tri_contains_xy`; shared by `interpolate` and `locate_points`. Header-only, so `interpolate` keeps its instruction count. |
| `primitive_constraints.hpp` | `fit_cad`'s constraint pass (coaxial groups, parallel and perpendicular planes, equal radii) with `PrimitiveConstraintControl`'s tolerances and force/forbid lists and a record of every relation (`fit_cad`, `constrain_primitives`). |
| `point_patterns.hpp` | The rectangular grids, rows and equally spaced circles a set of planar points is made of, with their empty sites and the points beside them (`find_point_patterns`, `recognize_holes`). |
| `hole_fill.hpp` | A faired patch over one boundary loop (Liepa 2003): minimum-area triangulation, refinement to the rim's density with Delaunay flips, membrane or thin-plate fairing through `sparse_solve`; optionally the least dihedral angle before the area (`repair`'s `fill_style`, `fill_holes`). |
| `surface_topology.hpp`, `component_nesting.hpp` | The edges, components, fans of cells per point and boundary loops of a surface whose cells may be non-manifold or wound any way (`build_surface_topology`), and the flips that make each component consistent, fewest first (`orient_surface`); which closed components lie inside an odd number of others, by the fast winding number (`odd_nesting`; `diagnose`, `repair`). |
| `surface_outward.hpp` | Which way each component of a surface faces, closed or open, and the flips that make it face outward, or inward round a cavity (`closed_component_sides`; `repair`'s `orient`, `repair_ladder`). |
| `vertex_fans.hpp` | Gives every fan of cells round a point a point of its own (`repair`, `split_non_manifold`, `resolve_self_intersections`). |
| `implicit_surface.hpp` | A closed surface from the winding number or an offset distance on a graded tetrahedral lattice (`implicit_surface`, over an `ImplicitInput` built once): crossings by bisection, projection, sharp edges and corners, gap closing (`wrap`, `repair_ladder`'s fallback). |
| `wrap_local.hpp` | Puts parts of such a surface into the places of a mesh that have defects and joins their borders (`wrap`'s `local`). |
| `loop_strip.hpp` | The strip of triangles of least area between two closed loops, by dynamic programming over their turns (`loop_strip`; `wrap_local`). |
| `boundary_loops.hpp` | The boundary loops of a surface as edges and points, the broken ones counted (`trace_boundary_loops`), and which lie on a region named in `keep_boundaries` (`kept_boundaries`, `is_kept_boundary`; `fill_holes`, `wrap_local`). |
| `surface_intersections.hpp` | The pairs of 2-D cells that pass through each other (`intersecting_surface_cells`; `resolve_self_intersections`, `wrap_local`). |
| `surface_edit.hpp`, `repair_chain.hpp` | `SurfaceEdit`: the 2-D cells of a mesh as faces that can be renumbered, dropped, cut and added, writing the new mesh with its data, regions and maps. `RepairChain`: such operations one after another, with the maps from the first input (every repair operation). |
| `solid_corners.hpp`, `quadratic_jacobian.hpp` | The range of a linear solid's corner Jacobians, which tells a mirrored cell from a tangled one (`diagnose`, `fix_cell_orientation`); the sign of a quadratic solid's Jacobian at its nodes (`untangle`). |
| `hausdorff_samples.hpp` | Every sample distance `hausdorff_distance` reduces, kept (`hausdorff_sample_distances`, and `HausdorffSampler` with the reference's query built once), and `coverage_quantile` (`decimate`'s `max_deviation`). |
| `offset_normals.hpp` | Each point's offset direction over a triangle and quad surface (Aubry and Löhner's most normal normal, smoothed) and its stretch, one over the least cosine to its faces (`boundary_layer`, `offset_surface`, `thicken`, `hollow`). |
| `cell_flip.hpp` | The node permutation that turns a cell inside out and where it sends its facets; `BlockFlip` and `block_flip(cells, op)` per block, `block_flip_facet` for a `Side` entry (`mirror`, `flip_normals`, `fix_cell_orientation`). |
| `vertex_cell_csr.hpp`, `cell_components.hpp`, `dual_graph.hpp`, `crease_edges.hpp`, `closed_facets.hpp`, `face_skin.hpp`, `cell_region_mask.hpp` | Cells around each vertex; node-connected components and their edge-connected sibling `cell_components_by_edge` (a flood fill over the facet dual graph: `remove_islands`, `deviation_regions`); the facet dual graph; the one crease test; a surface as a closed facet shell; the skin of a selection; a region as a cell mask. |
| `dense_chol.hpp`, `sparse_solve.hpp`, `jacobi_eigen.hpp`, `weighted_matching.hpp` | Dense Cholesky and LDLᵀ; sparse CSR, reusable `CsrPcgWorkspace`, multi-RHS `csr_pcg_block`, deterministic zero-fill `CsrIc0` (`csr_ic0_pcg`, `csr_ic0_pcg_block`) and Nested-Dissection direct `CsrLdlt` (`Factor`, `Solve`, `SolveBlock`); small symmetric eigen-decomposition; maximum-weight matching. |
| `field_recovery.hpp` | Array-level internal entry points (`gradient_array`, `cell_to_point_array`, `point_to_cell_array`) shared by `gradient`, `data_average` and `estimate_error` to fuse recovery passes and reuse per-cell measures without cloning the mesh. |
| `nurbs_eval.hpp`, `bspline_ndu.hpp`, `iga_kernels.hpp` | B-spline and NURBS evaluation; the shared Cox–de Boor triangle; knot insertion and degree elevation. |
| `bspline_lsq.hpp`, `bspline_fit.hpp`, `surface_validate.hpp`, `brep_deviation.hpp` | The freeform fit's building blocks: clamped cubic bases, the thin-plate energy, regularised least squares, Newton projection and a point's principal curvatures (`bspline_principal_curvatures`); the iterative patch fit (parameter correction, tangent- and squared-distance steps, knot insertion and, with the continuation schedule, removal); a fitted surface checked against its patch (`surface_validate`, the noise floor `patch_noise_sigma`, the facet-normal deviation `surface_normal_deviation_deg`); and a trimmed NURBS B-rep against a skin both ways (`brep_deviation`, `fit_cad`'s validation report). |
| `bspline_curve.hpp`, `feature_fit.hpp`, `kinematic_fit.hpp` | Clamped B-spline curves: evaluation with one or two derivatives (`bspline_curve_eval`, `bspline_curve_eval2`), exact knot insertion and segments, a tolerance-driven fit through an ordered polyline (`bspline_curve_fit`) and the closest point (`bspline_curve_project`: the best of a set of samples, then Newton); `fit_cad`'s feature surfaces (fillets, sections, threads), with the screw of a patch's normal lines (`screw_estimate`, Pottmann and Randrup) and area-weighted vertex normals (`feature_vertex_normals`) shared; the kinematic surfaces (`kinematic_fit`: extrusion, revolution, helical; `kinematic_is_band`). |
| `decimate_common.hpp`, `decimate_shared.hpp`, `nastran_write_common.hpp`, `transfer_names.hpp`, `mesh_from_soup.hpp`, `polyhedron_groups.hpp`, `sfc_quantize.hpp` | The two decimators' quadric machinery and emission; the Nastran writers' model; the transfer operations' store and diagnostics; a one-block mesh from a soup; polyhedra grouped by node count; space-filling-curve quantization. |
| `fit_cad_native.hpp`, `step_brep.hpp` | The native `fit_cad` helpers the OpenCASCADE provider builds on (`native_local_triangles`, `native_adaptive_options`, `native_resegment_pieces`, `native_refine_proxy`, …); the kernel-free STEP writer and the chain walks both backends share (`step_boundary_chains`, `StepCurveIndex`, `step_fan_next`). |
| `primitive_grow.hpp` | Regions grown from a seed facet while one primitive explains them: the surface builder (rings, normals, centroids, smooth edges, neighbours), the smooth areas and `primitive_grow_from_seed`, which `segment`'s primitive method and `fit_primitives`' seed mode share; `nearest_centroid_face`. |
| `polyline_chain.hpp` | Segments walked into polylines in a canonical order (open chains from their lowest-id end, then loops from their lowest point, each walk to the lowest-id neighbour): `polyline_chains`, which `slice(chain=True)` and `sections` use; the numpy twin `_slice._polyline_chains` replicates it. |
| `sketch_pieces.hpp` | A `fit_curves` sketch read back from the `sketch:*` field data as pieces in world coordinates (`origin + u e1 + v e2`): `has_sketch`, `sketch_world_pieces`, which the DXF and STEP writers draw from. |
| `dense_lp.hpp` | A small dense linear-programme solver: the two-phase simplex with Bland's rule, `dense_lp_equality` (`min c.y`, `A y = b`, `y >= 0`, with the rows' duals) and `dense_lp_inequality` (`min c.x`, `A x <= b`, `x` free, solved on its dual: one row per variable, a column per constraint). Deterministic. |
| `zone_fit.hpp` | Minimum-zone, minimum-circumscribed and maximum-inscribed fits of a plane, sphere or cylinder by a sequence of `dense_lp` programmes in a trust region: `zone_fit`, which `fit_primitives`' `criterion` calls. |
| `planar_union.hpp` | The region a soup of planar triangles covers minus the region another covers, exactly: candidate boundary edges (on one triangle, or on two on the same side), split where they cross (`cdt2d_find_crossings`), constrained in a `Cdt2d`, coverage decided once per component of triangles joined across unconstrained edges (`orient2d` over a bucket grid), and the boundary walked into loops (region on the left, touching loops kept apart): `planar_region`, `planar_loop_twice_area`. `silhouette` unions a projected surface with it and offsets the outline through it. |
| `lsq_fit.hpp` | Small dense least squares: `lsq_sym3_eigen`, `lsq_solve`, `lsq_frame`, Levenberg–Marquardt, and the circles `lsq_circle_kasa` (Kåsa's algebraic circle, the arithmetic `fit_cad`'s cylinder unroll has always used, lifted bit for bit) and `lsq_circle_geometric` (Gauss–Newton on the geometric distance), which `fit_curves` fits its arcs with. |
| `primitive_geom.hpp`, `hex_color.hpp` | Queries against a fitted primitive's ten `fit:patch_params`: distance, signed distance (`primitive_signed_distance`), projection, normal, and the form error and extremes of points under it (`primitive_form_metrics`); `parse_hex_color`, the `#rrggbb` every `nan_color` option takes. |
| `json_value.hpp`, `subprocess.hpp`, `csg_parser.hpp`, `dynlib.hpp`, `library_lock.hpp`, `thread_annotations.hpp`, `parallel_workers.hpp` | A small JSON model; running an external program (`run_process`, plus `run_process_ex` with timeout and child-only environment overrides); pure C++ OpenSCAD `.csg` parser and stderr diagnostic helpers; dynamic loading; the lock around non-thread-safe libraries; Clang `-Wthread-safety` capability macros and thin `AnnotatedMutex`/`AnnotatedLockGuard`/`AnnotatedUniqueLock` wrappers; the backend's worker count. |

Headers for one algorithm (`cdt2d`, `hex_fit`, `layer_sweep`, `isosurface_stuffing`, `mesh_boolean`, `quad_layout`, `patch_network`, `cross_field` and the like) are modules of their operation rather than utilities; reuse them when you need that algorithm, but do not grow them into general helpers. The OpenCASCADE provider's own shared pieces live in `src/cpp/providers/occt/occt_brep.hpp` (`occt_weld_nodes`, `occt_welded_triangles`, `occt_tessellate`, `OcctQuiet`).

## Bindings and CLIs

The C API's `capi_require_arg`, `capi_result_*`, `capi_take_mesh_maps`, `capi_grid_extent` and `capi_checked_enum`; `_core.cpp`'s `core_def_*`, `core_named_arrays` and `core_distance_options`; the native CLI's `kCliVerbs` and `cli_opt_*`; the R binding's `mio_r_report_list`, `mio_r_wrap_handle` and `mio_r_getbuffer`; the Octave binding's `mio_o_row3` and `mio_o_getbuffer`: see [what the binding pass shared](./geometry_kernels.md#what-the-binding-pass-shared).

## Python

The desktop colour range and contrast preview share `meshioplusplus_gui.ui.appearance.colour_strip` to sample the rendered lookup table. `PlotDock.plotted_lines` supplies both statistics and the keyboard sample table, excluding cursor artists.

In the desktop package, `meshioplusplus_gui.observations.read_table` shares delimited parsing between the preview and import. `compare_histories` interpolates predictions onto reference times and `export_errors` writes the aligned samples and signed residuals.

The desktop results table and group histories share `meshioplusplus_gui.results_display.sample_summary`. It reduces finite scalar samples, retaining the first responsible ID for tied extrema. The plot statistics helper returns sample indices alongside extremum coordinates so repeated timestamps remain distinguishable.

In the desktop package, `meshioplusplus_gui.results_display.indices_of_ids` maps displayed node or cell IDs to indices in request order for a given frame. `meshioplusplus_gui.probe.curve_statistics` summarises finite samples and integrates adjacent pairs without bridging gaps.

Use `meshioplusplus_gui.vtk_adapter.isolated_mesh` to prepare a display subset before boundary extraction. It reuses `layers._extract_cells_submesh` and carries block-major source indices through `PARENT_CELL` for queries, highlights and labels.

For desktop selections, `meshioplusplus_gui.selections._material_values` resolves cell material labels for both queries and growth. `_manifold_adjacency` uses the existing corner facet iterator to connect only pairs with a shared facet owned by exactly two cells. Pass an optional `toggle` to `ui.tool_panels.section` for a collapsible control with a dynamic summary.

For desktop JSON macros, `meshioplusplus_gui.operations.write_pipeline` validates a log through `pipeline_document` and writes it atomically. Session and graph exports share the file dialogs in `ui.macro_files`. Desktop option limits and defaults live in `ui.preferences`, where `read_options` validates stored values.

Desktop tools use `meshioplusplus_gui.ui.announcements.Announcements` for Qt accessibility events, recent messages, progress intervals and playback updates. Use `post(message, alert=False)` for a message that Qt already announces in a modal dialog.

The desktop package keeps optional CadQuery imports in `meshioplusplus_gui.solid.kernel`. Use `solid.build` to validate and tessellate a feature sequence, `solid.model(mesh)` to check for an editable solid and `solid.read_asset` / `write_asset` to preserve exact CAD history in projects and disk-backed revisions. The Qt form and the rebuild share `solid.TOOLS`, `parameters` and `profile_points`.

For desktop comparisons on matching fixed-width blocks, `meshioplusplus_gui.envelope.aligned_values` checks IDs, coordinates and connectivity before returning a scalar component in reference order. Use `envelope.reduce_frames` for streaming extrema with source tracking and missing samples. The simpler `calculator.time_envelope` operates on already aligned arrays.

In the optional desktop package, `meshioplusplus_gui.results_display.field_filter_spec` validates the interval or contour levels shared by view commands, the field explorer and project loading. Its `extract_contours` passes the displayed point component to `meshioplusplus.isosurface`. Use `measurements.validate_dimensions` after geometry changes to check stored reference coordinates and anchor IDs.

Under `src/python/meshioplusplus/`.

| Module | Contents |
| --- | --- |
| `_merge_by_global_id.py` | `merge_by_global_id`, the twin of `detail/merge_by_global_id.hpp`. |
| `_units.py` | `field_unit`/`set_field_unit`, `field_unit_from_text`/`field_unit_name` (the Python twins of `units.hpp`'s `field_unit_from_text` and `field_unit_name`, over `_UNIT_TABLE`, which `test_units_table.py` holds to the core's), the length-unit tables and `mesh_crs`/`set_mesh_crs`; the Selafin, MED and CGNS twins read and write units through them. |
| `_helpers.py` | Format dispatch and registration (`register_format`, `read`, `write`, extension lookup), and `_warn_integer_precision`, the Python twin of `integer_precision.hpp`. |
| `_ip_rules.py` | `reference_corners`, `fit_reference_affine`, `set_ip_rule`, `ip_coords_key`, `ip_weights_key`: the Python twins of `integration_points.hpp`'s reference-frame helpers, for a reader that maps its format's Gauss points into meshio++'s `[0, 1]` frame. |
| `_fallback.py` | Whether a declined C++ fast path may fall back to its Python twin: `core_declined`, `core_op_declined`; `MESHIOPLUSPLUS_STRICT_CORE=1` makes every fallback an error. |
| `_drawing.py` | The `svg` and `tikz` twins' marker, reader builder and writer surface: `surface` (projected skin or flat faces, as `(nodes, is_line, source_cell)`, with their resolved colours) and `warn_skipped`; the twin of `detail/drawing.hpp`. |
| `_shims.py` | `plain_shims`, `write_shim`, `time_values_shim` (guarded by `is_buffer`), `series_read_shim`, `series_writer_class`, `series_shims`, `dispatch_write`, `drawing_read_shim` and `vtk_xml_shims`, the read, time-values, write and series-writer shims shared by format packages. |
| `_common.py`, `_vtk_common.py`, `vtk/_legacy_common.py`, `vti/_vti.py` | Cell-type tables, warnings and XML helpers; the VTK cell conversions (with `FIXED_LAGRANGE`, the fixed-order high types written as VTK Lagrange cells); the legacy VTK sections and writer pieces; the lattice reader and writer. |
| `_lagrange.py` (C++ twin `detail/reference_element.hpp`) | Arbitrary-order Lagrange cells: VTK's node lattice (`vtk_lattice`), Gmsh's (`gmsh_lattice`) and the permutation between them (`gmsh_to_vtk_order`), lattice weights and nodal interpolation. |
| `_grid.py` (C++ twin `detail/lattice_cells.hpp`) | The lattice of structured data: `lattice_cells` gives the hexahedra (quads, lines) of an `ni x nj x nk` lattice of points with `i` fastest; the EnSight blocks, CGNS structured zones and VTKHDF `ImageData` readers share it. |
| `_set_remap.py`, `_side_carry.py`, `_regions.py` | The shim-only `point_sets`/`cell_sets` carried through an operation; side regions by containment (the twin of `region_remap.cpp`); region helpers. |
| `_data_common.py` | The data operations' shared vocabulary. |
| `_ragged.py`, `_files.py`, `_compressed.py` | Ragged blocks that carry their CSR (`CsrRows`, `csr_of`), a polyhedron block's CSR whatever its storage (`polyhedron_csr`) and the gather of segments laid end to end (`ragged_gather`); buffer and path handling; compressed input. |
| `_cli/_common.py` | The CLI's argument groups and value parsers (`add_box_args`, `add_transfer_io_args`, `parse_bounds`, `parse_ints`, `split_csv`, …). |
| `_repair_step.py` | The core call, the report and the region arguments that the Python repair operations share; `cli_repair_verb` in `cli_ops_geo.cpp` is its counterpart for the native CLI's verbs. |
| `mcp/_server.py`, `mcp/_tools.py` | The MCP server's `_forward` decorator and the tools' `_run_op`. |
| `_pipeline_table.py`, `_format_table.py` | Generated by `tools/gen_pipeline_table.py` and `tools/gen_format_table.py`; edit their sources, not them. `_pipeline_table.KEY_DEFAULTS` holds each step's typed keys with their kinds and defaults, which the ParaView plugin's dedicated filters expose. |

The installed `operations/units.hpp` also carries the format-facing helpers `field_unit_from_text` (a file's unit string, case-insensitive, `m3` read as `m^3`) and `field_unit_name` (the reverse lookup), which the Selafin, MED and CGNS readers and writers share; `operations/surface_query.hpp`'s `SurfaceQuery` is the one place a triangle soup with its ray and nearest-point hierarchies is built for reuse, and `cast_rays` runs through it.

Use `meshioplusplus_gui.help_site.HelpSite` for desktop Help links. It serves only entries in the packaged VitePress archive on a loopback port. Reuse the window's instance and close it when the window closes.

Use `Scene.show_overlay_lines(..., handles=True)` in `meshioplusplus_gui.render` to mark vertices on a preview. Check `scene.overlay_handles` before using `viewport_drag.nearest_handle` so a replaced overlay cannot intercept a drag.

For desktop flow traces, use `meshioplusplus_gui.streamlines.flow_frame` to prepare nodal velocity and an optional scalar, `sample_flow` to evaluate both at the same position and time, and `release_window` to validate forward and backward intervals. `interpolate_in_time(..., nodes=...)` reads selected nodes from the two bracketing frames.

Use `meshioplusplus_gui.envelope.aligned_nodes` to validate node IDs and coordinates before comparing nodal data. For modes, `modal.mode_matrix` orders components by node, `mac` accepts optional diagonal weights and `match_matrix` reuses a computed matrix. `modal.mode_catalogue` reads mode properties and `response_channels` unwraps phase separately across reliable intervals. Use `curve_text.numeric_columns` for pasted numeric tables with comments. The shared curve plot supports signed values and breaks lines at non-finite samples. `animation.export_modal_frames` takes a cosine phase offset in radians.

For a mass-normalised modal sweep, `modal.frf` evaluates one sensor over all frequencies and `modal.operating_shape` evaluates all nodes at one frequency. Use `modal.harmonic_cycle` to project the complex response onto a sine or cosine reference with a shared scale for the sensor and snapshot. `Session.add_operating_shape` retains source IDs and stores the snapshot alongside the original phasor components.

Use `meshioplusplus_gui.envelope.restart_order` to resolve duplicate physical times before streaming. `recorded_values` shares ID alignment and explicit mesh transfer between envelope reduction, governing-source navigation and `Session.envelope_trace`.

Use `meshioplusplus_gui.convergence.track` with a plane or cylindrical `Support` to integrate a nodal quantity on each grid. `diagnose` wraps `studies.mesh_convergence_estimate` with solver uncertainty checks and supplies `draw` and `EngineeringReport` with the same diagnostics.

Use `meshioplusplus_gui.review.pin` or `event_pin` to capture a reference sample and `evaluate` to compare a rerun. `workflow.result_digest` fingerprints mesh and field data for reviews and presentation manifests. `review.evidence` renders a separate offscreen scene and `review.save` and `load` exchange the checksummed ZIP.

Use `meshioplusplus_gui.tutorials.sensor_example` to feed an offline series and CSV through the session history tools. `gallery.Sample.build` loads a fresh generated or recorded sample and `gallery.verify` checks its counts and field range.

Use `meshioplusplus_gui.automation.ExtensionRegistry.load` for timed factory registration with safe mode. `extension_check.workspace_preview` describes command and dock ownership without executing the contributions. Project settings live in `Session.plugin_settings` and are shared with the window registry.

Use `meshioplusplus_gui.presentation_render.bind_plan` to resolve solver steps and source fingerprints before checking `presentation_tracks.pending_frames`. The preview and batch exporter both use `render_plan` and `presentation_labels.add_labels` for the same camera and caption layout.

Use `meshioplusplus_gui.plot_composition.Composition.from_histories` for field and unit grouping. `recipe` and `relink` transfer a grid between studies, `draw` shares rendering between Qt and file export, and `interval` returns the finite sample indices and statistics for a time selection.

For signal histories, `meshioplusplus_gui.signal_analysis.spectral_estimate` checks the original clock with `sampling_report` and returns one-sided amplitude, Welch power density or a time-by-frequency spectrogram with the rate, frame centres, window, overlap and unused sample count. Use `spectrum` for the frequency and amplitude arrays alone.

Use `signal_analysis.transform_history` to prepare a separate curve for alignment, filtering or resampling. `calibrate_history` matches predictions at sensor times via `observations.compare_histories` and stores weights and censoring provenance. `spectral_estimate(..., kind="transfer", excitation=(times, drive))` shares Welch frames for H1 transfer and coherence. `cross_correlation` returns the lag axis and energy-normalised coefficients.

Use `meshioplusplus_gui.section_loads.section` for oriented stress integrals with parent IDs and exact first moments of linearly interpolated tractions. `stress_tensor` rotates six- or nine-component stresses into world axes. `sweep` and `balance` reuse this cut for path diagrams and signed free-body histories.

Use `meshioplusplus_gui.field_units.describe` to read core field units or `specification` to include document overrides. Apply `convert` to whole arrays before component selection. It uses SI scale and offset, distinguishes temperature increments and rotates local vectors and stresses into the target frame.
