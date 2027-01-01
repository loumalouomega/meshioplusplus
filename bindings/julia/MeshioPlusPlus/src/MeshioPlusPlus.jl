"""
    MeshioPlusPlus

Julia bindings for [meshio++](https://github.com/loumalouomega/meshioplusplus):
read and write ~40 mesh formats used in scientific computing and FEM, and run
meshio++'s operations layer on the meshes.

This package binds the **installed C API** (`libmeshioplusplus`), exactly as
the Fortran module does. Build and install it first:

```sh
./build/configure.sh --c-api --build
cmake --install build/cpp-release --prefix /your/prefix
```

then either put `/your/prefix/lib` on the loader path or set
`ENV["MESHIOPLUSPLUS_LIB"]` to the shared library before `using`.

# Two conventions

**Column-major.** Julia is column-major and the C core row-major, so points
shaped `(dim, num_points)` and connectivity `(nodes_per_cell, num_cells)` are
the *same memory* as the C API's `(num_points, dim)` and
`(num_cells, nodes_per_cell)`. Nothing is transposed anywhere.

**1-based.** Connectivity is 0-based at the ABI. The ±1 shift happens inside
the **copying** accessors only — [`connectivity`](@ref) is a 1-based copy,
[`connectivity_ptr`](@ref) the un-shifted zero-copy borrow. A borrow cannot be
shifted without copying it, which is the whole point of a borrow.

# Names that would shadow `Base`

`read`, `write`, `convert`, `merge`, `split` and `diff` are **not exported**.
Call them qualified:

```julia
import MeshioPlusPlus as mio
m = mio.read("bracket.msh")
mio.write(m, "bracket.vtu")
```

# Licence

This binding is **not** MIT like the rest of meshio++: it is released under
the GNU General Public License, version 3 (GPL-3.0), a copyleft license.
Anyone may use, modify or sell it commercially with no permission needed;
distributing it or a modified version of it must be under GPL-3.0 too, with
source available. Purely private use carries no obligation. See
`bindings/julia/LICENSE`.
"""
module MeshioPlusPlus

using Libdl

include("libmio.jl")
include("errors.jl")
include("mesh.jl")
include("regions.jl")
include("operations.jl")
include("render.jl")
include("sequence.jl")
include("xdmf_series.jl")
include("exodus_series.jl")
include("surface_query.jl")
include("format_info.jl")
include("provenance.jl")
include("mcp.jl")

function __init__()
    _load_library()
    _check_abi_layout()
    return
end

# Handles, errors, borrows
export Mesh, MeshBorrow, MeshioError, BorrowError, Region
export FormatInfo, read_with_info, write_with_info, format_name, mdpa_info, gmsh_info, nurbs_info,
       brep_info, exodus_info
export iga_refine, iga_sample, iga_evaluate, iga_bezier_extract, iga_remove_knots, iga_closest_point
export mesh_cad_surface, project_to_cad
export write_gltf
export render, render_text, render_png, write_snapshot, detect_color_depth, Frame, rgba
export ReadOptions, MeshMetadata, DiffReport

# Introspection
export version, mesh_backend, last_error, library_path
export provenance, provenance_note, provenance_source, provenance_target
export PROVENANCE_OFF, PROVENANCE_BEST_EFFORT, PROVENANCE_REQUIRED
export format_readable, format_writable, sniff_format, detect, load_plugins
export cell_type_num_nodes, cell_type_dimension, reader_supports_options, read_metadata

# Inspecting
export num_points, point_dim, num_cells, num_cell_blocks
export cell_block_info, cell_block_type, cell_block_types
export points, points_ptr, connectivity, connectivity_ptr
export polygon_block, polyhedron_block
export num_point_data, num_cell_data, num_field_data
export point_data_names, cell_data_names, field_data_names
export point_data, point_data_ptr, cell_data, cell_data_ptr, field_data, field_data_ptr
export cell_data_num_blocks

# Building
export set_points!, add_cell_block!, add_point_data!, append_cell_data!, add_field_data!
export add_polygon_block!, add_polyhedron_block!
export regions, add_region!, remove_region!, edit_regions, region_adjacency, find_interface
export contact_pairs, split_interface, match_periodic_nodes, adjacency, write_graph
export multiscale_graph

# Operations
export extract_surface, extract_skin, attach_quality, quality_counts
export transform, clean, smooth, optimize_volume, adapt_volume, adapt_surface, crop_bbox, crop_plane, crop_predicate, slice, isosurface
export gradient
export hessian
export estimate_error, error_size
export check_conformity
export check_tetrahedra
export diagnose
export split_non_manifold
export fill_holes
export fix_cell_orientation
export stitch
export remove_degenerate_faces
export resolve_self_intersections
export wrap
export repair_ladder
export remesh
export remesh_volume
export grid, voxelize, octree, octree_mesh
export rectangle, box, disk, uv_sphere, icosa_sphere, cylinder, reference_cells
export reference_triangle, ngon, annulus, lshape, plate_with_hole, honeycomb
export line, circle, helix, sphere_points, box_points
export tetra_sphere, octa_sphere, cube_sphere, geo_sphere, torus, moebius, tube, cone
export capsule, box_surface, platonic, ball, spherical_shell, pipe, fichera, solid_torus
export sample_distance, distance_to_surface, surface_watertight_check, compute_sdf
export compute_curvature, compute_normals, feature_edges, hausdorff_distance, check_quality
export segment, select_region, fit_primitives, refine_patches, fit_cad, has_occt
export repair, shrinkwrap, sobolev_deform, geodesic_distance, parameterize, convert_coordinates,
       convex_hull, delaunay_2d, delaunay_3d, estimate_normals, reconstruct_surface, register_rigid, register_landmarks, sections, fit_curves, silhouette, write_step_elements, tile, measure, align_datums, measure_element_primitive,
       remove_islands, flip_normals, clip, offset_surface, thicken, hollow,
       constrain_primitives, face_support, recognize_holes, fit_cad_iterate, profile_solid,
       find_symmetry_plane, auto_align, laplacian_eigenmodes, morph,
       untangle, prepare_metric
export mesh_operator, intrinsic_delaunay, smooth_field, streamlines, transfer_operator, spectral_descriptors,
       attach_fvm_quality, denoise_surface, extract_skeleton, shortest_path, geodesic_voronoi,
       deform_ffd, deform_rbf, deform_arap, deform_cage, change_basis, critical_points
export check_curved_jacobian, untangle_curved, sweep_path, loft, sweep_hex, clean_quads,
       pillow_hex
export error_metric, vortex_criteria, vector_field_topology, helmholtz_hodge,
       sequence_pod, sequence_dmd, mortar_interface, dec_operators
export interpolate, conservative_interpolate, meshes_equal, stats, compute_bandwidth
export reorder, convert_cells, subdivide, agglomerate, tet_to_poly, poly_to_tet, refine, undo_green, merge_partitions, decimate, decimate_volume, partition, partition_labels
export boundary_layer
export extrude, revolve, mirror
export find_intersections, thickness
export deviation, deviation_regions, exaggerate, colorize
export tetrahedralize, has_netgen, tetrahedralize_backends
export remesh_quads, remesh_quads_backends
export cut_level_set, cut_quadrature, has_cutcells
export mass_properties, cast_rays, locate_points, filter_points, subsample_points
export subdivide_surface, set_field_unit!, field_unit, convert_units, mesh_crs, set_mesh_crs!
export convert_coordinates_crs, has_crs_provider, mesh_boolean, has_boolean_provider
export graph_partitioner_names
export SurfaceQuery, num_triangles, closest_points
export has_mmg, has_mmg_elas, adapt, metric_from_hessian, discretize_levelset, mesh_domain, move
export tessellate
export data_drop, data_keep, data_rename, data_point_to_cell, data_cell_to_point
export sets_to_data, data_to_sets
export data_calc, data_condition, data_info, data_integrate, tensor_invariants
export run_pipeline_file, run_pipeline_json, pipeline_has_json
export run_pipeline_file_report, run_pipeline_json_report
export run_sequence_file_report, run_sequence_json_report
export med_mesh_names, read_med_named, write_med_multi, read_openfoam_cloud, bake_texture
# Sequences (multi-file / transient datasets). `read`/`step`/`time`/`path` and
# friends would shadow Base, so only the non-colliding names are exported;
# reach the rest as MeshioPlusPlus.step(seq, i) etc.
export Sequence, read_step, to_timeseries, timeseries_to_sequence, resample, blend_steps
export run_sequence_file, run_sequence_json
export McpServer, handle_message, add_tool!, serve_stdio

# Transient (time-series) XDMF writing
export XdmfSeries, write_points_cells!, write_data!, flush!, finalize!, finalized,
       ExodusSeries,
    num_steps

end # module
