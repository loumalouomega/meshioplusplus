/* Registration of the .Call entry points.
 *
 * R_useDynamicSymbols(FALSE) plus a full CallMethodDef table is what keeps
 * `R CMD check` quiet about symbol registration, and it means R resolves each
 * entry point once at load rather than by name on every call. */

#include "mio_r.h"

#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

/* mesh.c */
extern SEXP R_mio_version(void);
extern SEXP R_mio_mesh_backend(void);
extern SEXP R_mio_last_error(void);
extern SEXP R_mio_format_readable(SEXP);
extern SEXP R_mio_load_plugins(SEXP);
extern SEXP R_mio_format_writable(SEXP);
extern SEXP R_mio_sniff_format(SEXP);
extern SEXP R_mio_detect(SEXP);
extern SEXP R_mio_cell_type_num_nodes(SEXP);
extern SEXP R_mio_cell_type_dimension(SEXP);
extern SEXP R_mio_reader_supports_options(SEXP);
extern SEXP R_mio_mesh_create(void);
extern SEXP R_mio_mesh_release(SEXP);
extern SEXP R_mio_mesh_is_open(SEXP);
extern SEXP R_mio_read(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_to_nanoarrow(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_from_nanoarrow(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_write(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_write_gltf(SEXP, SEXP, SEXP);
extern SEXP R_mio_convert(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_med_mesh_names(SEXP);
extern SEXP R_mio_med_read_named(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_openfoam_read_cloud(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_med_write_multi(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_read_metadata(SEXP, SEXP);
extern SEXP R_mio_num_points(SEXP);
extern SEXP R_mio_point_dim(SEXP);
extern SEXP R_mio_num_cell_blocks(SEXP);
extern SEXP R_mio_cell_block_info(SEXP, SEXP);
extern SEXP R_mio_cell_block_type(SEXP, SEXP);
extern SEXP R_mio_points(SEXP);
extern SEXP R_mio_connectivity(SEXP, SEXP);
extern SEXP R_mio_connectivity_raw(SEXP, SEXP);
extern SEXP R_mio_polygon_block(SEXP, SEXP);
extern SEXP R_mio_polyhedron_block(SEXP, SEXP);
extern SEXP R_mio_add_polygon_block(SEXP, SEXP, SEXP);
extern SEXP R_mio_add_polyhedron_block(SEXP, SEXP, SEXP);
extern SEXP R_mio_point_data_names(SEXP);
extern SEXP R_mio_cell_data_names(SEXP);
extern SEXP R_mio_field_data_names(SEXP);
extern SEXP R_mio_cell_data_num_blocks(SEXP, SEXP);
extern SEXP R_mio_point_data(SEXP, SEXP);
extern SEXP R_mio_cell_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_field_data(SEXP, SEXP);
extern SEXP R_mio_set_points(SEXP, SEXP);
extern SEXP R_mio_add_cell_block(SEXP, SEXP, SEXP);
extern SEXP R_mio_add_point_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_append_cell_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_add_field_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_regions(SEXP);
extern SEXP R_mio_add_region(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_edit_regions(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_remove_region(SEXP, SEXP);
extern SEXP R_mio_match_periodic_nodes(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_adjacency(SEXP, SEXP);
extern SEXP R_mio_multiscale_graph(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_geodesic_distance(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_parameterize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_deform_arap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_deform_cage(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_convert_coordinates(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_convex_hull(SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_delaunay_2d(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_delaunay_3d(SEXP, SEXP);
extern SEXP R_mio_estimate_normals(SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_reconstruct_surface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                      SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_register_rigid(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP, SEXP);
extern SEXP R_mio_register_landmarks(SEXP, SEXP, SEXP);
extern SEXP R_mio_find_symmetry_plane(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_auto_align(SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTBEGIN(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_laplacian_eigenmodes(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mesh_operator(SEXP, SEXP, SEXP);
extern SEXP R_mio_intrinsic_delaunay(SEXP, SEXP);
// NOLINTEND(readability-identifier-naming)
extern SEXP R_mio_smooth_field(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_streamlines(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_transfer_operator(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_attach_fvm_quality(SEXP);
extern SEXP R_mio_morph(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_untangle(SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTBEGIN(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_error_metric(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_check_curved_jacobian(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_untangle_curved(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sweep_path(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                             SEXP, SEXP);
extern SEXP R_mio_loft(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sweep_hex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_clean_quads(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_pillow_hex(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_vortex_criteria(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_vector_field_topology(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_helmholtz_hodge(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_pod(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_dmd(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                               SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mortar_interface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_dec_operators(SEXP, SEXP, SEXP);
// NOLINTEND(readability-identifier-naming)
extern SEXP R_mio_prepare_metric(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_write_graph(SEXP, SEXP, SEXP, SEXP);

/* ops.c */
extern SEXP R_mio_extract_surface(SEXP, SEXP);
extern SEXP R_mio_extract_skin(SEXP, SEXP);
extern SEXP R_mio_attach_quality(SEXP);
extern SEXP R_mio_quality_counts(SEXP);
extern SEXP R_mio_transform(SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_clean(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_smooth(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_optimize_volume(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_adapt_volume(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                               SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_adapt_surface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_crop_bbox(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_crop_plane(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_crop_predicate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_slice(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sections(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_fit_curves(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_silhouette(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_write_step_elements(SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R entry point prefix
extern SEXP R_mio_tile(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_measure(SEXP, SEXP);
extern SEXP R_mio_remove_islands(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_flip_normals(SEXP, SEXP);
extern SEXP R_mio_clip(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_offset_surface(SEXP, SEXP, SEXP);
extern SEXP R_mio_constrain_primitives(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_profile_solid(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_recognize_holes(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_face_support(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_fit_cad_iterate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_thicken(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_hollow(SEXP, SEXP, SEXP);
extern SEXP R_mio_align_datums(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_measure_element_primitive(SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_isosurface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_gradient(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_hessian(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_estimate_error(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_remesh(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_compute_curvature(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_compute_normals(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_feature_edges(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_segment(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_select(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                         SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_fit_primitives(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_refine_patches(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP, SEXP);
extern SEXP R_mio_fit_cad(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                          SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                          SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                          SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                          SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_has_occt(void);
extern SEXP R_mio_render(SEXP, SEXP);
extern SEXP R_mio_render_text(SEXP, SEXP, SEXP);
extern SEXP R_mio_render_png(SEXP, SEXP, SEXP);
extern SEXP R_mio_write_snapshot(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_detect_color_depth(SEXP, SEXP, SEXP);
extern SEXP R_mio_region_adjacency(SEXP, SEXP);
extern SEXP R_mio_find_interface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_contact_pairs(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_split_interface(SEXP, SEXP, SEXP);
extern SEXP R_mio_hausdorff_distance(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mass_properties(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_cast_rays(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_filter_points(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_subsample_points(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_locate_points(SEXP, SEXP, SEXP);
extern SEXP R_mio_check_quality(SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_repair(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_shrinkwrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sobolev_deform(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_remesh_volume(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_grid(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_generate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                           SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_reference_cells(SEXP, SEXP);
extern SEXP R_mio_voxelize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                           SEXP);
extern SEXP R_mio_octree(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                         SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_octree_mesh(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                              SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                              SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                              SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_compute_sdf(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                              SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_surface_watertight_check(SEXP);
extern SEXP R_mio_sample_distance(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_distance_to_surface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_merge(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_merge_partitions(SEXP, SEXP);
extern SEXP R_mio_interpolate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_conservative_interpolate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_undo_green(SEXP, SEXP);
extern SEXP R_mio_undo_green_fine(SEXP);
extern SEXP R_mio_surface_query(SEXP, SEXP);
extern SEXP R_mio_surface_query_num_triangles(SEXP);
extern SEXP R_mio_surface_query_cast_rays(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_surface_query_closest_points(SEXP, SEXP);
extern SEXP R_mio_surface_query_free(SEXP);
extern SEXP R_mio_subdivide_surface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_set_field_unit(SEXP, SEXP, SEXP);
extern SEXP R_mio_field_unit(SEXP, SEXP);
extern SEXP R_mio_convert_units(SEXP, SEXP, SEXP);
extern SEXP R_mio_mesh_crs(SEXP);
extern SEXP R_mio_set_mesh_crs(SEXP, SEXP);
extern SEXP R_mio_convert_coordinates_crs(SEXP, SEXP);
extern SEXP R_mio_has_crs_provider(void);
extern SEXP R_mio_mesh_boolean(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_has_boolean_provider(void);
extern SEXP R_mio_graph_partitioner_names(void);
extern SEXP R_mio_boundary_layer(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): a C source
extern SEXP R_mio_tetrahedralize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                 SEXP);
extern SEXP R_mio_has_netgen(void);
extern SEXP R_mio_tetrahedralize_backends(void);
extern SEXP R_mio_remesh_quads(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_remesh_quads_backends(void);
extern SEXP R_mio_cut_level_set(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_cut_quadrature(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_has_cutcells(void);
extern SEXP R_mio_has_mmg(void);
extern SEXP R_mio_has_mmg_elas(void);
extern SEXP R_mio_adapt(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_discretize_levelset(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                      SEXP, SEXP);
extern SEXP R_mio_mesh_domain(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_move(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_metric_from_hessian(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_error_size(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_check_conformity(SEXP, SEXP, SEXP);
extern SEXP R_mio_check_tetrahedra(SEXP, SEXP);
// NOLINTBEGIN(readability-identifier-naming): R_mio_* table naming
extern SEXP R_mio_split_non_manifold(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_fill_holes(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_fix_cell_orientation(SEXP, SEXP);
extern SEXP R_mio_stitch(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_remove_degenerate_faces(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_resolve_self_intersections(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_wrap(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                       SEXP, SEXP);
extern SEXP R_mio_repair_ladder(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP);
extern SEXP R_mio_diagnose(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTEND(readability-identifier-naming)
extern SEXP R_mio_extrude(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_revolve(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mirror(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_find_intersections(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_thickness(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                            SEXP);
extern SEXP R_mio_deviation(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                            SEXP);
extern SEXP R_mio_deviation_regions(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_exaggerate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_colorize(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_bake_texture(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_project_to_cad(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_meshes_equal(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_diff(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_stats(SEXP);
extern SEXP R_mio_compute_bandwidth(SEXP);
extern SEXP R_mio_reorder(SEXP, SEXP);
extern SEXP R_mio_split(SEXP, SEXP, SEXP);
extern SEXP R_mio_convert_cells(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_subdivide(SEXP, SEXP);
extern SEXP R_mio_agglomerate(SEXP, SEXP, SEXP, SEXP, SEXP);
// NOLINTNEXTLINE(readability-identifier-naming): R's `.Call` name
extern SEXP R_mio_tet_to_poly(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_poly_to_tet(SEXP, SEXP);
extern SEXP R_mio_blend_steps(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_refine(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_tessellate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_decimate(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_decimate_volume(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_partition(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_partition_labels(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_drop(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_keep(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_rename(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sets_to_data(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_to_sets(SEXP, SEXP, SEXP);
extern SEXP R_mio_data_point_to_cell(SEXP, SEXP, SEXP);
extern SEXP R_mio_data_cell_to_point(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_calc(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_condition(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_info(SEXP);
extern SEXP R_mio_tensor_invariants(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_data_integrate(SEXP, SEXP);
extern SEXP R_mio_pipeline_run_file(SEXP);
extern SEXP R_mio_pipeline_run_file_report(SEXP);
extern SEXP R_mio_pipeline_run_json_report(SEXP);
extern SEXP R_mio_sequence_pipeline_run_file_report(SEXP);
extern SEXP R_mio_sequence_pipeline_run_json_report(SEXP);
extern SEXP R_mio_sequence_open(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_open_list(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_count(SEXP);
extern SEXP R_mio_sequence_path(SEXP, SEXP);
extern SEXP R_mio_sequence_step(SEXP, SEXP);
extern SEXP R_mio_sequence_time(SEXP, SEXP);
extern SEXP R_mio_sequence_time_source(SEXP, SEXP);
extern SEXP R_mio_sequence_read(SEXP, SEXP);
extern SEXP R_mio_sequence_free(SEXP);
extern SEXP R_mio_sequence_to_timeseries(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_resample(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_timeseries_to_sequence(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_sequence_pipeline_run_file(SEXP);
extern SEXP R_mio_sequence_pipeline_run_json(SEXP);

/* mcp.c */
extern SEXP R_mio_mcp_server_create(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mcp_server_free(SEXP);
extern SEXP R_mio_mcp_server_handle(SEXP, SEXP);
extern SEXP R_mio_mcp_server_add_tool(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_mcp_server_serve_stdio(SEXP);
extern SEXP R_mio_pipeline_run_json(SEXP);
extern SEXP R_mio_pipeline_has_json(void);

/* format_info.c */
extern SEXP R_mio_read_with_info(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_write_with_info(SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_format_info_release(SEXP);
extern SEXP R_mio_format_info_is_open(SEXP);
extern SEXP R_mio_format_info_format(SEXP);
extern SEXP R_mio_gmsh_info(SEXP);
extern SEXP R_mio_nurbs_info(SEXP);
extern SEXP R_mio_iga_refine(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_iga_sample(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_iga_bezier_extract(SEXP, SEXP);
extern SEXP R_mio_iga_remove_knots(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_iga_closest_point(SEXP, SEXP, SEXP);
extern SEXP R_mio_mesh_cad_surface(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                   SEXP, SEXP, SEXP);
extern SEXP R_mio_iga_evaluate(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_brep_info(SEXP);
extern SEXP R_mio_exodus_info(SEXP);
extern SEXP R_mio_mdpa_info(SEXP);

/* xdmf_series.c */
extern SEXP R_mio_exodus_series_create(SEXP);
extern SEXP R_mio_exodus_series_write_points_cells(SEXP, SEXP);
extern SEXP R_mio_exodus_series_write_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_exodus_series_flush(SEXP);
extern SEXP R_mio_exodus_series_finalize(SEXP);
extern SEXP R_mio_exodus_series_num_steps(SEXP);
extern SEXP R_mio_exodus_series_finalized(SEXP);
extern SEXP R_mio_exodus_series_release(SEXP);
extern SEXP R_mio_exodus_series_is_open(SEXP);
extern SEXP R_mio_xdmf_series_create(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP R_mio_xdmf_series_flush(SEXP);
extern SEXP R_mio_xdmf_series_finalized(SEXP);
extern SEXP R_mio_xdmf_series_write_points_cells(SEXP, SEXP);
extern SEXP R_mio_xdmf_series_write_data(SEXP, SEXP, SEXP);
extern SEXP R_mio_xdmf_series_finalize(SEXP);
extern SEXP R_mio_xdmf_series_num_steps(SEXP);
extern SEXP R_mio_xdmf_series_release(SEXP);
extern SEXP R_mio_xdmf_series_is_open(SEXP);
extern SEXP R_mio_provenance_begin(SEXP);
extern SEXP R_mio_provenance_end(void);
extern SEXP R_mio_provenance_note(SEXP, SEXP);
extern SEXP R_mio_provenance_set_source(SEXP, SEXP);
extern SEXP R_mio_provenance_set_target(SEXP, SEXP, SEXP, SEXP);

#define CALLDEF(name, n) {#name, (DL_FUNC)&name, n}

static const R_CallMethodDef CallEntries[] = {CALLDEF(R_mio_version, 0),
                                              CALLDEF(R_mio_mesh_backend, 0),
                                              CALLDEF(R_mio_last_error, 0),
                                              CALLDEF(R_mio_format_readable, 1),
                                              CALLDEF(R_mio_load_plugins, 1),
                                              CALLDEF(R_mio_format_writable, 1),
                                              CALLDEF(R_mio_sniff_format, 1),
                                              CALLDEF(R_mio_detect, 1),
                                              CALLDEF(R_mio_cell_type_num_nodes, 1),
                                              CALLDEF(R_mio_cell_type_dimension, 1),
                                              CALLDEF(R_mio_reader_supports_options, 1),
                                              CALLDEF(R_mio_mesh_create, 0),
                                              CALLDEF(R_mio_mesh_release, 1),
                                              CALLDEF(R_mio_mesh_is_open, 1),
                                              CALLDEF(R_mio_read, 10),
                                              CALLDEF(R_mio_to_nanoarrow, 6),
                                              CALLDEF(R_mio_from_nanoarrow, 5),
                                              CALLDEF(R_mio_write, 7),
                                              CALLDEF(R_mio_write_gltf, 3),
                                              CALLDEF(R_mio_convert, 4),
                                              CALLDEF(R_mio_med_mesh_names, 1),
                                              CALLDEF(R_mio_med_read_named, 4),
                                              CALLDEF(R_mio_openfoam_read_cloud, 4),
                                              CALLDEF(R_mio_med_write_multi, 4),
                                              CALLDEF(R_mio_read_metadata, 2),
                                              CALLDEF(R_mio_num_points, 1),
                                              CALLDEF(R_mio_point_dim, 1),
                                              CALLDEF(R_mio_num_cell_blocks, 1),
                                              CALLDEF(R_mio_cell_block_info, 2),
                                              CALLDEF(R_mio_cell_block_type, 2),
                                              CALLDEF(R_mio_points, 1),
                                              CALLDEF(R_mio_connectivity, 2),
                                              CALLDEF(R_mio_connectivity_raw, 2),
                                              CALLDEF(R_mio_polygon_block, 2),
                                              CALLDEF(R_mio_polyhedron_block, 2),
                                              CALLDEF(R_mio_add_polygon_block, 3),
                                              CALLDEF(R_mio_add_polyhedron_block, 3),
                                              CALLDEF(R_mio_point_data_names, 1),
                                              CALLDEF(R_mio_cell_data_names, 1),
                                              CALLDEF(R_mio_field_data_names, 1),
                                              CALLDEF(R_mio_cell_data_num_blocks, 2),
                                              CALLDEF(R_mio_point_data, 2),
                                              CALLDEF(R_mio_cell_data, 3),
                                              CALLDEF(R_mio_field_data, 2),
                                              CALLDEF(R_mio_set_points, 2),
                                              CALLDEF(R_mio_add_cell_block, 3),
                                              CALLDEF(R_mio_add_point_data, 3),
                                              CALLDEF(R_mio_append_cell_data, 3),
                                              CALLDEF(R_mio_add_field_data, 3),
                                              CALLDEF(R_mio_regions, 1),
                                              CALLDEF(R_mio_add_region, 6),
                                              CALLDEF(R_mio_edit_regions, 8),
                                              CALLDEF(R_mio_remove_region, 2),
                                              CALLDEF(R_mio_match_periodic_nodes, 6),
                                              CALLDEF(R_mio_adjacency, 2),
                                              CALLDEF(R_mio_multiscale_graph, 7),
                                              CALLDEF(R_mio_geodesic_distance, 7),
                                              CALLDEF(R_mio_parameterize, 7),
                                              CALLDEF(R_mio_deform_arap, 9),
                                              CALLDEF(R_mio_deform_cage, 4),
                                              CALLDEF(R_mio_convert_coordinates, 8),
                                              CALLDEF(R_mio_convex_hull, 2),
                                              CALLDEF(R_mio_delaunay_2d, 6),
                                              CALLDEF(R_mio_delaunay_3d, 2),
                                              CALLDEF(R_mio_estimate_normals, 5),
                                              CALLDEF(R_mio_reconstruct_surface, 14),
                                              CALLDEF(R_mio_register_rigid, 12),
                                              CALLDEF(R_mio_register_landmarks, 3),
                                              CALLDEF(R_mio_find_symmetry_plane, 6),
                                              CALLDEF(R_mio_auto_align, 5),
                                              CALLDEF(R_mio_laplacian_eigenmodes, 5),
                                              CALLDEF(R_mio_mesh_operator, 3),
                                              CALLDEF(R_mio_intrinsic_delaunay, 2),
                                              CALLDEF(R_mio_smooth_field, 6),
                                              CALLDEF(R_mio_streamlines, 9),
                                              CALLDEF(R_mio_transfer_operator, 6),
                                              CALLDEF(R_mio_attach_fvm_quality, 1),
                                              CALLDEF(R_mio_morph, 7),
                                              CALLDEF(R_mio_untangle, 5),
                                              CALLDEF(R_mio_error_metric, 9),
                                              CALLDEF(R_mio_check_curved_jacobian, 4),
                                              CALLDEF(R_mio_untangle_curved, 7),
                                              CALLDEF(R_mio_sweep_path, 14),
                                              CALLDEF(R_mio_loft, 8),
                                              CALLDEF(R_mio_sweep_hex, 8),
                                              CALLDEF(R_mio_clean_quads, 8),
                                              CALLDEF(R_mio_pillow_hex, 7),
                                              CALLDEF(R_mio_vortex_criteria, 9),
                                              CALLDEF(R_mio_vector_field_topology, 10),
                                              CALLDEF(R_mio_helmholtz_hodge, 6),
                                              CALLDEF(R_mio_sequence_pod, 11),
                                              CALLDEF(R_mio_sequence_dmd, 16),
                                              CALLDEF(R_mio_mortar_interface, 9),
                                              CALLDEF(R_mio_dec_operators, 3),
                                              CALLDEF(R_mio_prepare_metric, 8),
                                              CALLDEF(R_mio_write_graph, 4),
                                              CALLDEF(R_mio_extract_surface, 2),
                                              CALLDEF(R_mio_extract_skin, 2),
                                              CALLDEF(R_mio_attach_quality, 1),
                                              CALLDEF(R_mio_quality_counts, 1),
                                              CALLDEF(R_mio_transform, 3),
                                              CALLDEF(R_mio_clean, 9),
                                              CALLDEF(R_mio_smooth, 10),
                                              CALLDEF(R_mio_optimize_volume, 11),
                                              CALLDEF(R_mio_adapt_volume, 20),
                                              CALLDEF(R_mio_adapt_surface, 20),
                                              CALLDEF(R_mio_crop_bbox, 5),
                                              CALLDEF(R_mio_crop_plane, 5),
                                              CALLDEF(R_mio_crop_predicate, 5),
                                              CALLDEF(R_mio_slice, 6),
                                              CALLDEF(R_mio_sections, 5),
                                              CALLDEF(R_mio_fit_curves, 6),
                                              CALLDEF(R_mio_silhouette, 8),
                                              CALLDEF(R_mio_write_step_elements, 4),
                                              CALLDEF(R_mio_tile, 12),
                                              CALLDEF(R_mio_measure, 2),
                                              CALLDEF(R_mio_remove_islands, 7),
                                              CALLDEF(R_mio_flip_normals, 2),
                                              CALLDEF(R_mio_clip, 5),
                                              CALLDEF(R_mio_offset_surface, 3),
                                              CALLDEF(R_mio_constrain_primitives, 7),
                                              CALLDEF(R_mio_profile_solid, 6),
                                              CALLDEF(R_mio_recognize_holes, 4),
                                              CALLDEF(R_mio_face_support, 6),
                                              CALLDEF(R_mio_fit_cad_iterate, 11),
                                              CALLDEF(R_mio_thicken, 4),
                                              CALLDEF(R_mio_hollow, 3),
                                              CALLDEF(R_mio_align_datums, 4),
                                              CALLDEF(R_mio_measure_element_primitive, 2),
                                              CALLDEF(R_mio_isosurface, 7),
                                              CALLDEF(R_mio_gradient, 8),
                                              CALLDEF(R_mio_hessian, 6),
                                              CALLDEF(R_mio_estimate_error, 8),
                                              CALLDEF(R_mio_remesh, 11),
                                              CALLDEF(R_mio_compute_curvature, 8),
                                              CALLDEF(R_mio_compute_normals, 7),
                                              CALLDEF(R_mio_feature_edges, 7),
                                              CALLDEF(R_mio_segment, 9),
                                              CALLDEF(R_mio_select, 19),
                                              CALLDEF(R_mio_fit_primitives, 14),
                                              CALLDEF(R_mio_refine_patches, 13),
                                              CALLDEF(R_mio_fit_cad, 52),
                                              CALLDEF(R_mio_has_occt, 0),
                                              CALLDEF(R_mio_render, 2),
                                              CALLDEF(R_mio_render_text, 3),
                                              CALLDEF(R_mio_render_png, 3),
                                              CALLDEF(R_mio_write_snapshot, 8),
                                              CALLDEF(R_mio_detect_color_depth, 3),
                                              CALLDEF(R_mio_region_adjacency, 2),
                                              CALLDEF(R_mio_find_interface, 9),
                                              CALLDEF(R_mio_contact_pairs, 6),
                                              CALLDEF(R_mio_split_interface, 3),
                                              CALLDEF(R_mio_hausdorff_distance, 5),
                                              CALLDEF(R_mio_mass_properties, 6),
                                              CALLDEF(R_mio_cast_rays, 6),
                                              CALLDEF(R_mio_filter_points, 8),
                                              CALLDEF(R_mio_subsample_points, 8),
                                              CALLDEF(R_mio_locate_points, 3),
                                              CALLDEF(R_mio_check_quality, 4),
                                              CALLDEF(R_mio_repair, 12),
                                              CALLDEF(R_mio_shrinkwrap, 9),
                                              CALLDEF(R_mio_sobolev_deform, 8),
                                              CALLDEF(R_mio_remesh_volume, 15),
                                              CALLDEF(R_mio_grid, 4),
                                              CALLDEF(R_mio_generate, 16),
                                              CALLDEF(R_mio_reference_cells, 2),
                                              CALLDEF(R_mio_voxelize, 12),
                                              CALLDEF(R_mio_octree, 23),
                                              CALLDEF(R_mio_octree_mesh, 43),
                                              CALLDEF(R_mio_compute_sdf, 16),
                                              CALLDEF(R_mio_surface_watertight_check, 1),
                                              CALLDEF(R_mio_sample_distance, 5),
                                              CALLDEF(R_mio_distance_to_surface, 7),
                                              CALLDEF(R_mio_merge, 6),
                                              CALLDEF(R_mio_merge_partitions, 2),
                                              CALLDEF(R_mio_interpolate, 7),
                                              CALLDEF(R_mio_conservative_interpolate, 5),
                                              CALLDEF(R_mio_undo_green, 2),
                                              CALLDEF(R_mio_undo_green_fine, 1),
                                              CALLDEF(R_mio_surface_query, 2),
                                              CALLDEF(R_mio_surface_query_num_triangles, 1),
                                              CALLDEF(R_mio_surface_query_cast_rays, 4),
                                              CALLDEF(R_mio_surface_query_closest_points, 2),
                                              CALLDEF(R_mio_surface_query_free, 1),
                                              CALLDEF(R_mio_subdivide_surface, 7),
                                              CALLDEF(R_mio_set_field_unit, 3),
                                              CALLDEF(R_mio_field_unit, 2),
                                              CALLDEF(R_mio_convert_units, 3),
                                              CALLDEF(R_mio_mesh_crs, 1),
                                              CALLDEF(R_mio_set_mesh_crs, 2),
                                              CALLDEF(R_mio_convert_coordinates_crs, 2),
                                              CALLDEF(R_mio_has_crs_provider, 0),
                                              CALLDEF(R_mio_mesh_boolean, 4),
                                              CALLDEF(R_mio_has_boolean_provider, 0),
                                              CALLDEF(R_mio_graph_partitioner_names, 0),
                                              CALLDEF(R_mio_boundary_layer, 11),
                                              CALLDEF(R_mio_tetrahedralize, 12),
                                              CALLDEF(R_mio_has_netgen, 0),
                                              CALLDEF(R_mio_tetrahedralize_backends, 0),
                                              CALLDEF(R_mio_remesh_quads, 9),
                                              CALLDEF(R_mio_remesh_quads_backends, 0),
                                              CALLDEF(R_mio_cut_level_set, 9),
                                              CALLDEF(R_mio_cut_quadrature, 9),
                                              CALLDEF(R_mio_has_cutcells, 0),
                                              CALLDEF(R_mio_has_mmg, 0),
                                              CALLDEF(R_mio_has_mmg_elas, 0),
                                              CALLDEF(R_mio_adapt, 11),
                                              CALLDEF(R_mio_discretize_levelset, 12),
                                              CALLDEF(R_mio_mesh_domain, 11),
                                              CALLDEF(R_mio_move, 11),
                                              CALLDEF(R_mio_metric_from_hessian, 6),
                                              CALLDEF(R_mio_error_size, 8),
                                              CALLDEF(R_mio_check_conformity, 3),
                                              CALLDEF(R_mio_check_tetrahedra, 2),
                                              CALLDEF(R_mio_split_non_manifold, 4),
                                              CALLDEF(R_mio_fill_holes, 11),
                                              CALLDEF(R_mio_fix_cell_orientation, 2),
                                              CALLDEF(R_mio_stitch, 6),
                                              CALLDEF(R_mio_remove_degenerate_faces, 8),
                                              CALLDEF(R_mio_resolve_self_intersections, 7),
                                              CALLDEF(R_mio_wrap, 15),
                                              CALLDEF(R_mio_repair_ladder, 24),
                                              CALLDEF(R_mio_diagnose, 8),
                                              CALLDEF(R_mio_extrude, 7),
                                              CALLDEF(R_mio_revolve, 8),
                                              CALLDEF(R_mio_mirror, 7),
                                              CALLDEF(R_mio_find_intersections, 6),
                                              CALLDEF(R_mio_thickness, 12),
                                              CALLDEF(R_mio_deviation, 11),
                                              CALLDEF(R_mio_deviation_regions, 5),
                                              CALLDEF(R_mio_exaggerate, 5),
                                              CALLDEF(R_mio_colorize, 9),
                                              CALLDEF(R_mio_bake_texture, 8),
                                              CALLDEF(R_mio_project_to_cad, 6),
                                              CALLDEF(R_mio_meshes_equal, 5),
                                              CALLDEF(R_mio_diff, 5),
                                              CALLDEF(R_mio_stats, 1),
                                              CALLDEF(R_mio_compute_bandwidth, 1),
                                              CALLDEF(R_mio_reorder, 2),
                                              CALLDEF(R_mio_split, 3),
                                              CALLDEF(R_mio_convert_cells, 5),
                                              CALLDEF(R_mio_subdivide, 2),
                                              CALLDEF(R_mio_agglomerate, 5),
                                              CALLDEF(R_mio_tet_to_poly, 6),
                                              CALLDEF(R_mio_poly_to_tet, 2),
                                              CALLDEF(R_mio_blend_steps, 4),
                                              CALLDEF(R_mio_refine, 12),
                                              CALLDEF(R_mio_tessellate, 5),
                                              CALLDEF(R_mio_decimate, 12),
                                              CALLDEF(R_mio_decimate_volume, 9),
                                              CALLDEF(R_mio_partition, 10),
                                              CALLDEF(R_mio_partition_labels, 8),
                                              CALLDEF(R_mio_data_drop, 4),
                                              CALLDEF(R_mio_data_keep, 4),
                                              CALLDEF(R_mio_data_rename, 4),
                                              CALLDEF(R_mio_sets_to_data, 5),
                                              CALLDEF(R_mio_data_to_sets, 3),
                                              CALLDEF(R_mio_data_point_to_cell, 3),
                                              CALLDEF(R_mio_data_cell_to_point, 4),
                                              CALLDEF(R_mio_data_calc, 5),
                                              CALLDEF(R_mio_data_condition, 10),
                                              CALLDEF(R_mio_data_info, 1),
                                              CALLDEF(R_mio_tensor_invariants, 7),
                                              CALLDEF(R_mio_data_integrate, 2),
                                              CALLDEF(R_mio_pipeline_run_file, 1),
                                              CALLDEF(R_mio_pipeline_run_file_report, 1),
                                              CALLDEF(R_mio_pipeline_run_json_report, 1),
                                              CALLDEF(R_mio_sequence_pipeline_run_file_report, 1),
                                              CALLDEF(R_mio_sequence_pipeline_run_json_report, 1),
                                              CALLDEF(R_mio_sequence_open, 5),
                                              CALLDEF(R_mio_sequence_open_list, 5),
                                              CALLDEF(R_mio_sequence_count, 1),
                                              CALLDEF(R_mio_sequence_path, 2),
                                              CALLDEF(R_mio_sequence_step, 2),
                                              CALLDEF(R_mio_sequence_time, 2),
                                              CALLDEF(R_mio_sequence_time_source, 2),
                                              CALLDEF(R_mio_sequence_read, 2),
                                              CALLDEF(R_mio_sequence_free, 1),
                                              CALLDEF(R_mio_sequence_to_timeseries, 4),
                                              CALLDEF(R_mio_sequence_resample, 7),
                                              CALLDEF(R_mio_timeseries_to_sequence, 4),
                                              CALLDEF(R_mio_sequence_pipeline_run_file, 1),
                                              CALLDEF(R_mio_sequence_pipeline_run_json, 1),
                                              CALLDEF(R_mio_mcp_server_create, 6),
                                              CALLDEF(R_mio_mcp_server_free, 1),
                                              CALLDEF(R_mio_mcp_server_handle, 2),
                                              CALLDEF(R_mio_mcp_server_add_tool, 5),
                                              CALLDEF(R_mio_mcp_server_serve_stdio, 1),
                                              CALLDEF(R_mio_pipeline_run_json, 1),
                                              CALLDEF(R_mio_pipeline_has_json, 0),
                                              CALLDEF(R_mio_read_with_info, 8),
                                              CALLDEF(R_mio_write_with_info, 4),
                                              CALLDEF(R_mio_format_info_release, 1),
                                              CALLDEF(R_mio_format_info_is_open, 1),
                                              CALLDEF(R_mio_format_info_format, 1),
                                              CALLDEF(R_mio_gmsh_info, 1),
                                              CALLDEF(R_mio_nurbs_info, 1),
                                              CALLDEF(R_mio_iga_refine, 7),
                                              CALLDEF(R_mio_iga_sample, 5),
                                              CALLDEF(R_mio_iga_bezier_extract, 2),
                                              CALLDEF(R_mio_iga_remove_knots, 6),
                                              CALLDEF(R_mio_iga_closest_point, 3),
                                              CALLDEF(R_mio_mesh_cad_surface, 36),
                                              CALLDEF(R_mio_iga_evaluate, 5),
                                              CALLDEF(R_mio_brep_info, 1),
                                              CALLDEF(R_mio_exodus_info, 1),
                                              CALLDEF(R_mio_mdpa_info, 1),
                                              CALLDEF(R_mio_exodus_series_create, 1),
                                              CALLDEF(R_mio_exodus_series_write_points_cells, 2),
                                              CALLDEF(R_mio_exodus_series_write_data, 3),
                                              CALLDEF(R_mio_exodus_series_flush, 1),
                                              CALLDEF(R_mio_exodus_series_finalize, 1),
                                              CALLDEF(R_mio_exodus_series_num_steps, 1),
                                              CALLDEF(R_mio_exodus_series_finalized, 1),
                                              CALLDEF(R_mio_exodus_series_release, 1),
                                              CALLDEF(R_mio_exodus_series_is_open, 1),
                                              CALLDEF(R_mio_xdmf_series_create, 5),
                                              CALLDEF(R_mio_xdmf_series_flush, 1),
                                              CALLDEF(R_mio_xdmf_series_finalized, 1),
                                              CALLDEF(R_mio_xdmf_series_write_points_cells, 2),
                                              CALLDEF(R_mio_xdmf_series_write_data, 3),
                                              CALLDEF(R_mio_xdmf_series_finalize, 1),
                                              CALLDEF(R_mio_xdmf_series_num_steps, 1),
                                              CALLDEF(R_mio_xdmf_series_release, 1),
                                              CALLDEF(R_mio_xdmf_series_is_open, 1),
                                              CALLDEF(R_mio_provenance_begin, 1),
                                              CALLDEF(R_mio_provenance_end, 0),
                                              CALLDEF(R_mio_provenance_note, 2),
                                              CALLDEF(R_mio_provenance_set_source, 2),
                                              CALLDEF(R_mio_provenance_set_target, 4),
                                              {NULL, NULL, 0}};

void attribute_visible R_init_meshioplusplus(DllInfo *dll) {
    /* Rf_install() interns the symbol permanently, so caching it in a global
     * needs no further protection. It tags our external pointers, which is
     * what makes a foreign pointer an error rather than a crash. */
    mio_r_mesh_tag = Rf_install("mio_mesh_handle");
    mio_r_series_tag = Rf_install("mio_xdmf_series_handle");
    mio_r_sequence_tag = Rf_install("mio_sequence_handle");
    mio_r_mcp_tag = Rf_install("mio_mcp_server_handle");
    mio_r_surface_query_tag = Rf_install("mio_surface_query_handle");
    mio_r_info_tag = Rf_install("mio_format_info_handle");
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
