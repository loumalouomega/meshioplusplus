# The raw interface to `libmeshioplusplus`: library discovery, symbol lookup,
# the C enums and structs mirrored bit-for-bit, and the small helpers that
# implement the C API's calling conventions (the string-getter protocol, name
# lists, dtype mapping). Everything above this file calls
# `ccall(_sym(:mio_...), ...)` directly rather than through a per-symbol
# forwarder -- the C API is flat, so a forwarder layer would only duplicate it.

# --- library discovery -------------------------------------------------------

const _HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _SYMS = Dict{Symbol,Ptr{Cvoid}}()
const _LIBPATH = Ref{String}("")

const _BUILD_HINT = """
meshio++: could not load the C API shared library `libmeshioplusplus`.

This package binds the installed C library; build and install it first:

    ./build/configure.sh --c-api --build
    cmake --install build/cpp-release --prefix /your/prefix

then either put /your/prefix/lib on the loader path, or point this package
straight at the library:

    ENV["MESHIOPLUSPLUS_LIB"] = "/your/prefix/lib/libmeshioplusplus.so"

See the meshio++ docs (doc/julia.md, doc/c_api.md) for details.
"""

"""
    library_path() -> String

Path of the `libmeshioplusplus` shared library this session loaded.
"""
library_path() = _LIBPATH[]

function _load_library()
    explicit = get(ENV, "MESHIOPLUSPLUS_LIB", "")
    if !isempty(explicit)
        handle = try
            Libdl.dlopen(explicit)
        catch err
            error(_BUILD_HINT * "\nMESHIOPLUSPLUS_LIB=\"$explicit\" could not be " *
                  "opened: $(sprint(showerror, err))")
        end
        _HANDLE[] = handle
        _LIBPATH[] = explicit
        return
    end
    found = Libdl.find_library(["libmeshioplusplus", "meshioplusplus"])
    isempty(found) && error(_BUILD_HINT)
    _HANDLE[] = Libdl.dlopen(found)
    _LIBPATH[] = Libdl.dlpath(_HANDLE[])
    return
end

"""Resolve (and memoize) one `mio_*` symbol in the loaded library."""
function _sym(name::Symbol)
    get!(_SYMS, name) do
        _HANDLE[] == C_NULL && error(_BUILD_HINT)
        Libdl.dlsym(_HANDLE[], name)
    end
end

# --- enums (must match bindings/c/include/meshioplusplus/meshioplusplus.h) ---

const MIO_OK = 0
const MIO_ERR_READ = 1
const MIO_ERR_WRITE = 2
const MIO_ERR_INVALID_ARG = 3
const MIO_ERR_NOT_FOUND = 4
const MIO_ERR_UNSUPPORTED = 5
const MIO_ERR_INTERNAL = 6

const MIO_MAX_NDIM = 8

# mio_data_location
const MIO_DATA_POINT = Cint(0)
const MIO_DATA_CELL = Cint(1)
const MIO_DATA_FIELD = Cint(2)

# mio_region_kind
const MIO_REGION_POINT = Cint(0)
const MIO_REGION_CELL = Cint(1)
const MIO_REGION_SIDE = Cint(2)

# mio_diff_verdict
const MIO_DIFF_IDENTICAL = 0
const MIO_DIFF_EQUAL_WITHIN_TOLERANCE = 1
const MIO_DIFF_DIFFERENT = 2

# mio_dtype, in enum order: the Julia element type of each `mio_dtype` value.
const _DTYPES = (Float32, Float64, Int8, Int16, Int32, Int64,
                 UInt8, UInt16, UInt32, UInt64)

"""Julia element type for a `mio_dtype` value."""
function _jltype(dt::Integer)
    0 <= dt < length(_DTYPES) ||
        throw(MeshioError(MIO_ERR_INVALID_ARG, "unknown mio_dtype $dt"))
    _DTYPES[dt+1]
end

"""`mio_dtype` value for a Julia element type."""
function _miodtype(::Type{T}) where {T}
    i = findfirst(==(T), _DTYPES)
    i === nothing && throw(MeshioError(MIO_ERR_INVALID_ARG,
                                       "no meshio++ dtype for Julia type $T"))
    Cint(i - 1)
end

# --- C structs mirrored bit-for-bit -----------------------------------------

"""
Mirror of C `mio_read_opts`. Field order, types and the trailing `reserved`
padding are ABI: they must match `meshioplusplus.h` exactly. Always build one
through [`ReadOptions`](@ref) rather than by hand.
"""
struct _CReadOpts
    points_only::Cint
    metadata_only::Cint
    arrays::Ptr{Cstring}
    num_arrays::Int64
    mmap_mode::Cint
    _pad::Cint
    # `time_step` (which step of a multi-step file to read) and `lenient`
    # (downgrade unrepresentable-construct errors to a warning) each took one of
    # the six former reserved slots, so the struct is still 80 bytes -- see
    # _check_abi_layout, which is what would catch a mismatch.
    time_step::Int64
    lenient::Int64
    # `piece` (which partition / composite block of a partitioned file to keep)
    # and `piece_set` (nonzero when `piece` was chosen; 0 merges every piece) took
    # two more of the former reserved slots -- still 80 bytes.
    piece::Int64
    piece_set::Int64
    # `drop_ghosts` (nonzero removes the ghost cells of a .pvtu/.pvtp/.pvd) took a
    # fifth former reserved slot -- still 80 bytes.
    drop_ghosts::Int64
    reserved::NTuple{1,Int64}
end

"""
    _CCadReadOpts

Mirror of C `mio_cad_read_opts` (64 bytes): how `read_with_info` reads a STEP
or IGES file. Field order and padding are ABI.
"""
struct _CCadReadOpts
    deflection::Float64
    angular_deflection::Float64
    heal::Int32
    # STEP only: 0 automatic, 1 the B-rep, 2 the stored triangles (the former
    # `reserved32`).
    geometry::Int32
    sew_tolerance::Float64
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_refine_opts`. Field order, types and the trailing `reserved`
padding are ABI: they must match `meshioplusplus.h` exactly. Always build one
through [`refine`](@ref) rather than by hand.
"""
struct _CRefineOpts
    cells::Ptr{Int64}
    num_cells::Int64
    region::Cstring
    predicate_array::Cstring
    predicate_value::Cdouble
    levels::Int32
    record_parent_ids::Int32
    record_levels::Int32
    closure::Int32
    predicate_op::Int32
    reserved_pad::Int32
    # Nonzero to attach refine:cell_id/refine:parent_id -- the persistent
    # parent/child hierarchy a multigrid caller resolves across the sequence
    # of meshes it keeps. Took one of the former reserved slots (the
    # time_step/lenient precedent above), so the struct is still 112 bytes --
    # see _check_abi_layout.
    record_hierarchy::Int64
    # Nonzero to undo the input's green closures first (roadmap 9.6.1); took
    # one more former reserved slot.
    undo_green_first::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_tessellate_opts`. ABI; build through [`tessellate`](@ref):
`levels` defaults to 2 and `curved`/`fields` to on."""
struct _CTessellateOpts
    levels::Int64
    curved::Int32
    fields::Int32
    record_stencil::Int32
    reserved0::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_tessellate_report`."""
struct _CTessellateReport
    num_source_points::Int64
    num_source_cells::Int64
    num_curved_source_cells::Int64
    num_pass_through_source_cells::Int64
    num_points::Int64
    num_cells::Int64
    num_boundary_facets::Int64
    num_interior_facets::Int64
    num_facets_with_bad_count::Int64
    reserved::NTuple{5,Int64}
end

"""
Mirror of C `mio_smooth_opts`. Field order, types and the trailing `reserved`
padding are ABI: they must match `meshioplusplus.h` exactly. Always build one
through [`smooth`](@ref) rather than by hand.
"""
struct _CSmoothOpts
    method::Cstring
    iterations::Int32
    reserved_pad0::Int32
    lambda::Cdouble
    mu::Cdouble
    fix_boundary::Int32
    preserve_features::Int32
    feature_angle::Cdouble
    guard_inversion::Int32
    reserved_pad1::Int32
    frozen::Ptr{Int64}
    num_frozen::Int64
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_decimate_opts`. Field order, types and the trailing
`reserved` padding are ABI: they must match `meshioplusplus.h` exactly.
Always build one through [`decimate`](@ref) rather than by hand.
"""
struct _CDecimateOpts
    target_ratio::Cdouble
    target_faces::Int64
    max_error::Cdouble
    placement::Cstring
    preserve_boundary::Int32
    preserve_features::Int32
    feature_angle::Cdouble
    frozen::Ptr{Int64}
    num_frozen::Int64
    max_deviation::Cdouble  # roadmap 7.8.5; 0 = unset
    coverage::Cdouble       # 0 = 0.999
    max_faces::Int64        # 0 = unset
    reserved::NTuple{1,Int64}
end

"""
Mirror of C `mio_decimate_volume_opts`. Field order, types and the trailing
`reserved` padding are ABI: they must match `meshioplusplus.h` exactly.
Always build one through [`decimate_volume`](@ref) rather than by hand.
"""
struct _CDecimateVolumeOpts
    target_ratio::Cdouble
    target_cells::Int64
    max_error::Cdouble
    placement::Cstring
    preserve_boundary::Int32
    preserve_features::Int32
    feature_angle::Cdouble
    frozen::Ptr{Int64}
    num_frozen::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_stats_report`."""
struct _CStatsReport
    num_points::Int64
    num_cells::Int64
    bbox_min::NTuple{3,Cdouble}
    bbox_max::NTuple{3,Cdouble}
    extent::NTuple{3,Cdouble}
    centroid::NTuple{3,Cdouble}
    total_area::Cdouble
    signed_volume::Cdouble
    unsigned_volume::Cdouble
    num_inverted::Int64
end

"""Mirror of C `mio_data_array_info`."""
struct _CDataArrayInfo
    location::Cint
    dtype::Cint
    num_blocks::Int64
    num_entries::Int64
    num_components::Int64
    num_values::Int64
    min::Cdouble
    max::Cdouble
    mean::Cdouble
    num_nan::Int64
    num_inf::Int64
    num_finite::Int64
    inconsistent_blocks::Cint
end

"""Mirror of C `mio_field_integral_info`."""
struct _CFieldIntegralInfo
    num_components::Int64
    num_cells::Int64
    num_skipped::Int64
end

"""Mirror of C `mio_region_info`."""
struct _CRegionInfo
    kind::Cint
    dim::Cint
    tag::Int64
    num_entries::Int64
    stride::Int64
end

"""Mirror of C `mio_cell_block_info`. Grows only into `reserved`."""
struct _CCellBlockInfo
    num_cells::Int64
    nodes_per_cell::Int64
    is_ragged::Int32
    is_polyhedron::Int32
    num_faces::Int64
    num_nodes::Int64
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_poly_conn_shape`."""
struct _CPolyConnShape
    is_polyhedron::Int32
    reserved0::Int32
    num_cells::Int64
    num_faces::Int64
    num_nodes::Int64
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_surface_quality`. Field order, types and the trailing
`reserved` padding are ABI: they must match `meshioplusplus.h` exactly.
"""
struct _CSurfaceQuality
    boundary_edges::Int64
    non_manifold_edges::Int64
    inconsistent_pairs::Int64
    degenerate_triangles::Int64
    watertight::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_sdf_opts`. Same ABI rules as [`_CRefineOpts`](@ref)."""
struct _CSdfOpts
    surface_region::Cstring
    band::Cdouble
    grid_cell_size::Cdouble
    max_winding_work::Cdouble
    sign::Int32
    weight::Int32
    location::Int32
    watertight_check::Int32
    record_closest_cell::Int32
    record_inside::Int32
    reserved::NTuple{6,Int64}
end

"""
Mirror of C `mio_octree_opts`.
"""
struct _COctreeOpts
    root_cells::Ptr{Int64}
    bounds::Ptr{Cdouble}
    padding::Cdouble
    padding_relative::Cdouble
    sample_distance::Cdouble
    min_level::Int64
    max_level::Int64
    dimension::Int64
    max_cells::Int64
    balance::Int32
    fill::Int32
    attach_distance::Int32
    even_odd::Int32
    sign::Int32
    watertight_check::Int32
    size_array::Cstring
    curvature_threshold::Cdouble
    feature_angle::Cdouble
    surface_level::Int64
    transition::Int32
    snap::Int32
    plane::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_octree_report`.
"""
struct _COctreeReport
    dimension::Int64
    num_leaves::Int64
    num_hanging::Int64
    finest_level::Int64
    origin::NTuple{3,Cdouble}
    root_size::Cdouble
    num_snapped::Int64
    num_refused::Int64
    reserved::NTuple{2,Int64}
end

"""
Mirror of C `mio_octree_mesh_opts`. Always filled from
`mio_octree_mesh_opts_init`, so the defaults come from the C side.
"""
struct _COctreeMeshOpts
    bounds::Ptr{Cdouble}
    size_array::Cstring
    surface_region::Cstring
    min_size::Cdouble
    max_size::Cdouble
    padding::Cdouble
    padding_relative::Cdouble
    curvature_angle::Cdouble
    feature_angle::Cdouble
    corner_angle::Cdouble
    feature_size::Cdouble
    gap_cells::Cdouble
    surface_size::Cdouble
    winding_threshold::Cdouble
    winding_beta::Cdouble
    alpha_long::Cdouble
    alpha_short::Cdouble
    max_level::Int64
    grading_layers::Int64
    fit_iterations::Int64
    untangle_iterations::Int64
    max_cells::Int64
    max_tets::Int64
    output::Int32
    conformity::Int32
    skin_grading::Int32
    fill::Int32
    gap_outside::Int32
    preserve_features::Int32
    dihedral_floor_guard::Int32
    keep_outside::Int32
    attach_distance::Int32
    attach_quality::Int32
    pillow::Int32
    hex_grading::Int32
    zero_volume_factor::Cdouble
    cap_flatness::Cdouble
    crossing_margin::Cdouble
    crossing_gap::Cdouble
    volume_fix::Int32
    post_adapt::Int32
    adapt::Ptr{Cvoid}
    hex_retries::Int32
    hex_balance::Int32
    reserved::NTuple{2,Int64}
end

"""
Mirror of C `mio_octree_mesh_report`.
"""
struct _COctreeMeshReport
    output::Int32
    guarantee_applies::Int32
    origin::NTuple{3,Cdouble}
    root_size::Cdouble
    root_cells::NTuple{3,Int64}
    max_level::Int64
    finest_level::Int64
    surface_level::Int64
    min_size::Cdouble
    max_size::Cdouble
    num_leaves::Int64
    num_points::Int64
    num_cells::Int64
    num_hexahedra::Int64
    num_tetrahedra::Int64
    num_inside::Int64
    num_boundary_cells::Int64
    num_surrogate_faces::Int64
    num_hanging::Int64
    num_cut_points::Int64
    num_warped::Int64
    num_warp_refused::Int64
    min_dihedral::Cdouble
    max_dihedral::Cdouble
    min_scaled_jacobian::Cdouble
    hausdorff_to_skin::Cdouble
    num_inverted::Int64
    num_boundary_edges_open::Int64
    num_non_manifold_boundary_edges::Int64
    num_corners::Int64
    num_corners_snapped::Int64
    num_feature_chains::Int64
    num_feature_chains_missed::Int64
    num_feature_moves::Int64
    num_optimized_moves::Int64
    num_flips::Int64
    num_winding_rechecks::Int64
    num_warnings::Int64
    num_winding_skipped::Int64
    num_gaps_filled::Int64
    num_gaps_skipped::Int64
    num_collapsed::Int64
    num_reordered::Int64
    num_overlaps::Int64
    num_caps_removed::Int64
    num_split::Int64
    num_slivers::Int64
    num_untangled::Int64
    num_hex_retries::Int64
    reserved::NTuple{3,Int64}
end

"""
Mirror of C `mio_voxel_opts`.

Note it carries `sign`/`watertight_check` as its own fields rather than
embedding a `_CSdfOpts`: the C++ `VoxelOptions` does embed
`SurfaceDistanceOptions` by value, and growing the inner one is a Tier A break
of the outer. Not repeating that nesting across the ABI keeps them independent.
"""
struct _CVoxelOpts
    resolution::Ptr{Int64}
    bounds::Ptr{Cdouble}
    cell_size::Cdouble
    padding::Cdouble
    padding_relative::Cdouble
    max_cells::Int64
    fill::Int32
    attach_occupancy::Int32
    sign::Int32
    watertight_check::Int32
    plane::Int32
    reserved32::Int32
    reserved::NTuple{5,Int64}
end

"""
Mirror of C `mio_gen_opts`, the options of the parametric generators.
"""
struct _CGenOpts
    counts::NTuple{3,Int64}
    size::NTuple{3,Cdouble}
    origin::NTuple{3,Cdouble}
    radius::Cdouble
    height::Cdouble
    max_cells::Int64
    cell_type::Int32
    split::Int32
    order::Int32
    pad::Int32
    radius2::Cdouble
    angle::Cdouble
    num_twists::Int32
    complete::Int32
    ratio::Cdouble
    seed::UInt64
    reserved::NTuple{1,Int64}
end

"""
Mirror of C `mio_compute_sdf_opts`.

Unlike `_CVoxelOpts` this one DOES embed a `_CSdfOpts` by value, because the C
struct does -- growing the inner one is a Tier A break of the outer, and the
mirror has to reproduce that rather than paper over it.
"""
struct _CComputeSdfOpts
    resolution::Ptr{Int64}
    bounds::Ptr{Cdouble}
    cell_size::Cdouble
    padding::Cdouble
    padding_relative::Cdouble
    band_cells::Cdouble
    max_cells::Int64
    root_resolution::Int64
    max_depth::Int64
    structure::Int32
    record_levels::Int32
    reserved::NTuple{6,Int64}
    distance::_CSdfOpts
end

"""
Mirror of C `mio_remesh_opts`. Field order, types and the trailing `reserved`/
`reserved_d` padding are ABI: they must match `meshioplusplus.h` exactly.
Always build one through [`remesh`](@ref) rather than by hand. `metric` needs
the same NUL-terminated-buffer + GC.@preserve idiom `refine`'s `region`/
`predicate_array` already use.
"""
struct _CRemeshOpts
    num_clusters::Int64
    subdivide::Int32
    max_subdivide::Int32
    subsample_ratio::Cdouble
    max_iterations::Int32
    max_repair_passes::Int32
    metric::Cstring
    gradation::Cdouble
    preserve_boundary::Int32
    reserved_pad::Int32
    max_anisotropy::Cdouble
    reserved_d::NTuple{3,Cdouble}
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_curvature_opts`. Field order, types and the trailing
`reserved` padding are ABI: they must match `meshioplusplus.h` exactly. Always
build one through [`compute_curvature`](@ref) rather than by hand -- `mean` and
`gaussian` default ON, so an all-zero struct is NOT the default.
"""
struct _CCurvatureOpts
    region::Cstring
    mean::Int32
    gaussian::Int32
    dual_area::Int32
    include_boundary::Int32
    record_area::Int32
    record_principal::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_curvature_report`."""
struct _CCurvatureReport
    quality::_CSurfaceQuality
    num_boundary::Int64
    num_isolated::Int64
    num_degenerate::Int64
    total_angle_defect::Cdouble
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_normals_opts`. Field order, types and the trailing
`reserved` padding are ABI: they must match `meshioplusplus.h` exactly. Always
build one through [`compute_normals`](@ref) rather than by hand --
`point_normals` defaults ON and `split_angle` to 30, so an all-zero struct is
NOT the default.
"""
struct _CNormalsOpts
    region::Cstring
    point_normals::Int32
    cell_normals::Int32
    weight::Int32
    split::Int32
    split_angle::Cdouble
    record_parent_ids::Int32
    reserved_pad::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_feature_edges_opts` (v16.23.0). ABI; build through
[`feature_edges`](@ref): every category defaults ON and the angle to 30."""
struct _CFeatureEdgesOpts
    region::Cstring
    feature_angle::Cdouble
    feature::Int32
    boundary::Int32
    non_manifold::Int32
    inconsistent::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_feature_edges_report`."""
struct _CFeatureEdgesReport
    num_feature::Int64
    num_boundary::Int64
    num_non_manifold::Int64
    num_inconsistent::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_segment_opts`. ABI; build through [`segment`](@ref):
the angle defaults to 30 and `min_patch_cells` to 1."""
struct _CSegmentOpts
    region::Cstring
    prefix::Cstring
    feature_angle::Cdouble
    normal_tolerance::Cdouble
    curvature_tolerance::Cdouble
    min_patch_cells::Int64
    method::Int32
    reserved32::Int32
    tolerance::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_segment_report`."""
struct _CSegmentReport
    num_patches::Int64
    num_merged::Int64
    num_feature_edges::Int64
    num_boundary_edges::Int64
    num_non_manifold_edges::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_adapt_volume_opts` (ABI 45, 216 bytes). Build through
[`adapt_volume`](@ref)."""
struct _CAdaptVolumeOpts
    hmin::Cdouble
    hmax::Cdouble
    hgrad::Cdouble
    hausd::Cdouble
    feature_angle::Cdouble
    corner_angle::Cdouble
    max_normal_deviation::Cdouble
    quality_min::Cdouble
    target_min_dihedral::Cdouble
    size_array::Cstring
    frozen::Ptr{Int64}
    num_frozen::Int64
    material_arrays::Ptr{Cstring}
    num_material_arrays::Int64
    hausd_relative::Int32
    curvature_sizing::Int32
    preserve_boundary::Int32
    preserve_features::Int32
    quality_metric::Int32
    max_iterations::Int32
    collapse::Int32
    split::Int32
    swap::Int32
    smooth::Int32
    boundary_sizing::Int32
    reserved32::Int32
    insert_vertices::Int32
    reconnect::Int32
    improve_below::Cdouble
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_adapt_volume_report` (320 bytes)."""
struct _CAdaptVolumeReport
    num_tets_before::Int64
    num_tets_after::Int64
    num_points_before::Int64
    num_points_after::Int64
    num_collapsed::Int64
    num_split::Int64
    num_swapped::Int64
    num_smoothed::Int64
    num_rejected_by_link::Int64
    num_rejected_by_inversion::Int64
    num_rejected_by_quality::Int64
    num_rejected_by_length::Int64
    num_rejected_by_class::Int64
    num_rejected_by_hausdorff::Int64
    num_rejected_by_normal::Int64
    num_corners::Int64
    num_ridge_vertices::Int64
    num_chains::Int64
    num_patches::Int64
    iterations::Int64
    min_dihedral_before::Cdouble
    min_dihedral_after::Cdouble
    max_dihedral_before::Cdouble
    max_dihedral_after::Cdouble
    mean_quality_before::Cdouble
    mean_quality_after::Cdouble
    max_boundary_deviation::Cdouble
    hmin::Cdouble
    hmax::Cdouble
    hausd::Cdouble
    volume_before::Cdouble
    volume_after::Cdouble
    num_inserted::Int64
    num_reconnected::Int64
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_adapt_surface_opts` (ABI 51, 208 bytes). Build through
[`adapt_surface`](@ref)."""
struct _CAdaptSurfaceOpts
    hmin::Cdouble
    hmax::Cdouble
    hgrad::Cdouble
    hausd::Cdouble
    min_angle::Cdouble
    feature_angle::Cdouble
    corner_angle::Cdouble
    max_normal_deviation::Cdouble
    size_array::Cstring
    frozen::Ptr{Int64}
    num_frozen::Int64
    material_arrays::Ptr{Cstring}
    num_material_arrays::Int64
    sizing::Int32
    hausd_relative::Int32
    preserve_boundary::Int32
    preserve_features::Int32
    max_iterations::Int32
    collapse::Int32
    split::Int32
    swap::Int32
    smooth::Int32
    avoid_intersections::Int32
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_adapt_surface_report` (352 bytes)."""
struct _CAdaptSurfaceReport
    num_triangles_before::Int64
    num_triangles_after::Int64
    num_points_before::Int64
    num_points_after::Int64
    num_collapsed::Int64
    num_split::Int64
    num_swapped::Int64
    num_smoothed::Int64
    num_rejected_by_link::Int64
    num_rejected_by_inversion::Int64
    num_rejected_by_quality::Int64
    num_rejected_by_length::Int64
    num_rejected_by_class::Int64
    num_rejected_by_hausdorff::Int64
    num_rejected_by_normal::Int64
    num_below_min_angle::Int64
    num_below_at_sharp_corners::Int64
    num_corners::Int64
    num_ridge_vertices::Int64
    num_chains::Int64
    num_patches::Int64
    iterations::Int64
    num_warnings::Int64
    min_angle_before::Cdouble
    min_angle_after::Cdouble
    max_angle_before::Cdouble
    max_angle_after::Cdouble
    mean_min_angle_before::Cdouble
    mean_min_angle_after::Cdouble
    max_deviation::Cdouble
    hmin::Cdouble
    hmax::Cdouble
    hausd::Cdouble
    area_before::Cdouble
    area_after::Cdouble
    num_rejected_by_intersection::Int64
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_delaunay_2d_opts` (ABI 51, 72 bytes). Build through
[`delaunay_2d`](@ref)."""
struct _CDelaunay2dOpts
    max_size::Cdouble
    min_angle::Cdouble
    alpha::Cdouble
    max_points::Int64
    constraints::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_delaunay_2d_report` (128 bytes)."""
struct _CDelaunay2dReport
    num_triangles::Int64
    num_duplicates::Int64
    num_boundary::Int64
    num_trimmed::Int64
    num_unused::Int64
    num_constraint_edges::Int64
    num_added::Int64
    num_forced::Int64
    num_unresolved::Int64
    least_angle::Cdouble
    longest_edge::Cdouble
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_delaunay_3d_report` (128 bytes)."""
struct _CDelaunay3dReport
    num_tetrahedra::Int64
    num_duplicates::Int64
    num_trimmed::Int64
    num_unused::Int64
    num_hull_facets::Int64
    num_boundary_facets::Int64
    num_open_edges::Int64
    num_non_manifold_edges::Int64
    volume::Cdouble
    reserved::NTuple{7,Int64}
end

"""Mirror of C `mio_optimize_volume_opts` (ABI 37). Build through
[`optimize_volume`](@ref)."""
struct _COptimizeVolumeOpts
    max_iterations::Int32
    relocate::Int32
    flip::Int32
    preserve_boundary::Int32
    min_improvement::Cdouble
    objective::Int32
    max_ring_size::Int32
    insert_vertices::Int32
    reconnect::Int32
    improve_below::Cdouble
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_optimize_volume_report`."""
struct _COptimizeVolumeReport
    num_flips::Int64
    num_23_flips::Int64
    num_32_flips::Int64
    num_edge_removals::Int64
    num_multi_face_removals::Int64
    num_vertices_moved::Int64
    num_worst_smoothed::Int64
    num_tets::Int64
    min_quality_before::Cdouble
    min_quality_after::Cdouble
    min_dihedral_before::Cdouble
    min_dihedral_after::Cdouble
    num_inserted::Int64
    num_reconnected::Int64
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_select_opts`. ABI; build through [`select_region`](@ref):
the kind defaults to a cell region, the tag and component to -1, `boundary_only`
to 1 and the angle to 30."""
struct _CSelectOpts
    name::Cstring
    kind::Int32
    mode::Int32
    tag::Int64
    boundary_only::Int32
    use_box::Int32
    use_plane::Int32
    use_sphere::Int32
    use_seed::Int32
    where_compare::Int32
    quality_compare::Int32
    reserved32::Int32
    box_lo::NTuple{3,Cdouble}
    box_hi::NTuple{3,Cdouble}
    plane_point::NTuple{3,Cdouble}
    plane_normal::NTuple{3,Cdouble}
    sphere_center::NTuple{3,Cdouble}
    sphere_radius::Cdouble
    where_array::Cstring
    where_value::Cdouble
    quality_metric::Cstring
    quality_value::Cdouble
    component::Int64
    seed::NTuple{3,Cdouble}
    feature_angle::Cdouble
    normal_tolerance::Cdouble
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_select_report`."""
struct _CSelectReport
    num_candidates::Int64
    num_selected::Int64
    num_grown::Int64
    num_components::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fit_primitives_opts`. ABI; build through
[`fit_primitives`](@ref). `types` is the bit mask `1 << type`."""
struct _CFitPrimitivesOpts
    patch_data::Cstring
    tolerance::Cdouble
    min_inlier_fraction::Cdouble
    relative::Int32
    types::UInt32
    max_iterations::Int64
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_fit_primitives_report`."""
struct _CFitPrimitivesReport
    num_patches::Int64
    num_plane::Int64
    num_sphere::Int64
    num_cylinder::Int64
    num_cone::Int64
    num_torus::Int64
    num_unfitted::Int64
    num_feature_cells::Int64
    num_warnings::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_fit_primitives_ex_opts` (roadmap 7.1)."""
struct _CFitPrimitivesExOpts
    base::_CFitPrimitivesOpts
    region::Cstring
    seeds::Ptr{Cdouble}
    num_seeds::Int64
    feature_angle::Cdouble
    rim_angle::Cdouble
    output_region::Cstring
    used_points::Int32
    criterion::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_iga_opts`. ABI; build through [`iga_refine`](@ref) and
[`iga_sample`](@ref)."""
struct _CIgaOpts
    subdivisions::NTuple{3,Int32}
    elevate::NTuple{3,Int32}
    sample_subdivisions::Int32
    trim_samples::Int32
    edges::Int32
    trim::Int32
    reserved32::NTuple{2,Int32}
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_iga_remove_opts`. ABI; build through
[`iga_remove_knots`](@ref)."""
struct _CIgaRemoveOpts
    patch::Int64
    direction::Int32
    sample_subdivisions::Int32
    tolerance::Cdouble
    knots::Ptr{Cdouble}
    num_knots::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mesh_cad_surface_opts`. ABI; build through
[`mesh_cad_surface`](@ref)."""
struct _CMeshCadSurfaceOpts
    target_size::Cdouble
    max_chordal_deviation::Cdouble
    tolerance::Cdouble
    min_points_per_edge::Int64
    max_points::Int64
    record_face_ids::Int32
    edges::Int32
    match_unreferenced_trims::Int32
    strict::Int32
    min_angle_deg::Cdouble
    smooth_iterations::Int32
    smooth_method::Int32
    order::Int32
    pole_rings::Int32
    grading::Cdouble
    curvature_deviation::Cdouble
    cells_across_gaps::Cdouble
end

"""Mirror of C `mio_mesh_cad_surface_opts_ex` (v17.19.0; v17.20.0 took 24
bytes of its tail, the metric source 24 more); its pointers are borrowed for
one call, the caller keeping the arrays alive."""
struct _CMeshCadSurfaceOptsEx
    metric::Int32
    virtual_edges::Int32
    face_size_faces::Ptr{Int64}
    face_sizes::Ptr{Cdouble}
    num_face_sizes::Int64
    edge_size_edges::Ptr{Int64}
    edge_sizes::Ptr{Cdouble}
    num_edge_sizes::Int64
    background::Ptr{Cvoid}
    background_array::Ptr{UInt8}
    reparam_condition_number::Cdouble
    model_tolerances::Int32
    virtual_faces::Int32
    lop_corners::Int32
    untangle::Int32
    metric_background::Ptr{Cvoid}
    metric_array::Ptr{UInt8}
    metric_error::Cdouble
    quads::Int32
    quad_pairs::Int32
    reserved::NTuple{1,Int64}
end

"""Mirror of C `mio_project_to_cad_opts` (roadmap 6.10.1); its strings are
borrowed for one call."""
struct _CProjectToCadOpts
    face_array::Ptr{UInt8}
    edge_array::Ptr{UInt8}
    max_distance::Cdouble
    trim_samples::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_project_to_cad_report`."""
struct _CProjectToCadReport
    num_projected::Int64
    num_on_edges::Int64
    num_corners::Int64
    num_ambiguous::Int64
    num_too_far::Int64
    num_failed::Int64
    num_outside_trim::Int64
    max_move::Cdouble
    num_on_curves::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_error_size_opts` (roadmap 6.10.2); its strings are
borrowed for one call."""
struct _CErrorSizeOpts
    error_array::Ptr{UInt8}
    target_error::Cdouble
    order::Cdouble
    min_size::Cdouble
    max_size::Cdouble
    output::Ptr{UInt8}
    overwrite::Int32
    reserved_pad::Int32
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_error_size_report`."""
struct _CErrorSizeReport
    num_cells::Int64
    num_skipped::Int64
    num_clamped::Int64
    min_size::Cdouble
    max_size::Cdouble
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_conformity_opts` (roadmap 3.2.1)."""
struct _CConformityOpts
    tolerance::Cdouble
    attach_flags::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_check_tetrahedra_opts`."""
struct _CCheckTetrahedraOpts
    zero_volume_factor::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_check_tetrahedra_report`."""
struct _CCheckTetrahedraReport
    num_tetrahedra::Int64
    num_inverted::Int64
    num_degenerate::Int64
    num_overlaps::Int64
    min_volume::Cdouble
    max_volume::Cdouble
    valid::Int32
    reserved32::Int32
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_split_non_manifold_opts`."""
struct _CSplitNonManifoldOpts
    vertices::Int32
    edges::Int32
    record_parent_ids::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fill_holes_opts`."""
struct _CFillHolesOpts
    keep_boundaries::Ptr{Cstring}
    num_keep_boundaries::Int64
    region_for_new_cells::Cstring
    max_hole_size::Cdouble
    density::Cdouble
    fill_value::Cdouble
    max_hole_edges::Int64
    relative::Int32
    fill_style::Int32
    refine::Int32
    record_parent_ids::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fix_cell_orientation_opts`."""
struct _CFixCellOrientationOpts
    types::Ptr{Cstring}
    num_types::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_stitch_opts`."""
struct _CStitchOpts
    tolerance::Cdouble
    relative::Int32
    t_junctions::Int32
    only_within_component::Int32
    record_parent_ids::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_remove_degenerate_faces_opts`."""
struct _CRemoveDegenerateFacesOpts
    needle_ratio::Cdouble
    cap_angle::Cdouble
    feature_angle::Cdouble
    max_iterations::Int32
    preserve_boundary::Int32
    preserve_features::Int32
    record_parent_ids::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_resolve_self_intersections_opts`."""
struct _CResolveSelfIntersectionsOpts
    region_for_new_cells::Cstring
    fill_value::Cdouble
    max_hole_edges::Int64
    ring::Int32
    max_iterations::Int32
    record_parent_ids::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_wrap_opts`."""
struct _CWrapOpts
    keep_boundaries::Ptr{Cstring}
    num_keep_boundaries::Int64
    cell_size::Cdouble
    offset::Cdouble
    isovalue::Cdouble
    feature_angle::Cdouble
    close_gaps::Cdouble
    max_hole_size::Cdouble
    max_cells::Int64
    relative::Int32
    project::Int32
    sharp_edges::Int32
    transfer_data::Int32
    local_only::Int32  # `local` is a reserved word
    rings::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_repair_ladder_opts`."""
struct _CRepairLadderOpts
    steps::Ptr{Cstring}
    num_steps::Int64
    keep_boundaries::Ptr{Cstring}
    num_keep_boundaries::Int64
    region_for_new_cells::Cstring
    weld_tolerance::Cdouble
    stitch_tolerance::Cdouble
    max_hole_size::Cdouble
    needle_ratio::Cdouble
    cap_angle::Cdouble
    feature_angle::Cdouble
    min_island_diagonal::Cdouble
    fill_value::Cdouble
    fallback_cell_size::Cdouble
    max_hole_edges::Int64
    max_rounds::Int32
    relative::Int32
    check_intersections::Int32
    resolve_self_intersections::Int32
    remove_islands::Int32
    fill_style::Int32
    ring::Int32
    record_parent_ids::Int32
    fallback::Int32
    fallback_sharp_edges::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_clean_opts`."""
struct _CCleanOpts
    atol::Cdouble
    rtol::Cdouble
    degenerate_area::Cdouble
    weld::Int32
    remove_orphans::Int32
    drop_degenerate::Int32
    drop_duplicate_cells::Int32
    mean_point_data::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_clean_report`."""
struct _CCleanReport
    points_welded::Int64
    points_removed_orphan::Int64
    cells_dropped_degenerate::Int64
    cells_dropped_duplicate::Int64
    weld_tolerance::Cdouble
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_diagnose_opts`."""
struct _CDiagnoseOpts
    tolerance::Cdouble
    needle_ratio::Cdouble
    cap_angle::Cdouble
    max_listed::Int64
    relative::Int32
    check_intersections::Int32
    quality::Int32
    reserved32::Int32
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_conformity_report`."""
struct _CConformityReport
    dimension::Int64
    num_hanging_nodes::Int64
    num_t_junctions::Int64
    num_partial_overlaps::Int64
    num_unwelded_facets::Int64
    num_boundary_facets::Int64
    num_non_manifold_facets::Int64
    conforming::Int32
    interface_mode::Int32
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_boundary_layer_opts` (roadmap 6.9)."""
struct _CBoundaryLayerOpts
    first_height::Cdouble
    growth::Cdouble
    collision_fraction::Cdouble
    num_layers::Int32
    reverse::Int32
    smooth_iterations::Int32
    max_shrink::Int32
    collapse::Int32
    normal_smooth_iterations::Int32
    front_check::Int32
    reserved_pad::Int32
    reserved::NTuple{1,Int64}
end

"""Mirror of C `mio_boundary_layer_report`."""
struct _CBoundaryLayerReport
    num_cells::Int64
    num_wedges::Int64
    num_hexahedra::Int64
    num_pyramids::Int64
    num_tetrahedra::Int64
    num_shrunk::Int64
    num_collapsed::Int64
    num_not_visible::Int64
    min_scaled_jacobian::Cdouble
    min_thickness::Cdouble
    max_thickness::Cdouble
    cap_closed::Int32
    reserved_pad::Int32
    num_fewer_layers::Int64
    num_front_crossings::Int64
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_extrude_opts` (roadmap 3.1.2); `offsets` is borrowed
for one call."""
struct _CExtrudeOpts
    direction::NTuple{3,Cdouble}
    ratio::Cdouble
    offsets::Ptr{Cdouble}
    num_offsets::Int64
    max_cells::Int64
    num_layers::Int32
    record_layers::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_revolve_opts` (roadmap 3.1.3)."""
struct _CRevolveOpts
    axis_point::NTuple{3,Cdouble}
    axis::NTuple{3,Cdouble}
    angle::Cdouble
    tolerance::Cdouble
    max_cells::Int64
    num_layers::Int32
    record_layers::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_sweep_report`."""
struct _CSweepReport
    num_cells::Int64
    num_hexahedra::Int64
    num_wedges::Int64
    num_pyramids::Int64
    num_tetrahedra::Int64
    num_quads::Int64
    num_triangles::Int64
    num_flipped::Int64
    num_on_axis::Int64
    num_warnings::Int64
    min_scaled_jacobian::Cdouble
    full::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_find_intersections_opts` (roadmap 3.1.2)."""
struct _CFindIntersectionsOpts
    region::Cstring
    region_b::Cstring
    max_pairs::Int64
    attach_flags::Int32
    segments::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_find_intersections_report`."""
struct _CFindIntersectionsReport
    num_pairs::Int64
    num_triangle_pairs::Int64
    num_coplanar::Int64
    num_segments::Int64
    num_cells_a::Int64
    num_cells_b::Int64
    truncated::Int32
    clean::Int32
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_thickness_opts` (roadmap 3.1.4)."""
struct _CThicknessOpts
    region::Cstring
    region_target::Cstring
    max_distance::Cdouble
    threshold::Cdouble
    direction::Int32
    attach::Int32
    method::Int32
    two_sided::Int32
    cone_angle::Cdouble
    cone_rays::Int64
    max_normal_deviation::Cdouble
end

"""Mirror of C `mio_thickness_report`."""
struct _CThicknessReport
    direction::Int32
    method::Int32
    num_cells::Int64
    num_hit::Int64
    num_missed::Int64
    num_below::Int64
    min::Cdouble
    max::Cdouble
    mean::Cdouble
    min_cell::Int64
    min_point::NTuple{3,Cdouble}
    max_distance::Cdouble
    num_warnings::Int64
    p2::Cdouble
    p95::Cdouble
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_deviation_opts` (roadmap 7.4)."""
struct _CDeviationOpts
    tolerance::Cdouble
    bins::Int64
    range_min::Cdouble
    range_max::Cdouble
    max_normal_angle::Cdouble
    reference_region::Cstring
    attach::Int32
    register_first::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deviation_report`."""
struct _CDeviationReport
    num_points::Int64
    num_measured::Int64
    num_outside_range::Int64
    num_without_normal::Int64
    min::Cdouble
    max::Cdouble
    mean::Cdouble
    rms::Cdouble
    sigma::Cdouble
    percentiles::NTuple{5,Cdouble}
    share_within::Cdouble
    suggested_range::Cdouble
    num_bins::Int64
    num_warnings::Int64
    registered::Int64
    registration_rms::Cdouble
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_deviation_regions_opts` (roadmap 7.4.3)."""
struct _CDeviationRegionsOpts
    tolerance::Cdouble
    min_area::Cdouble
    field::Cstring
    prefix::Cstring
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deviation_regions_report`."""
struct _CDeviationRegionsReport
    num_regions::Int64
    num_excess::Int64
    num_missing::Int64
    num_dropped::Int64
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deviation_region_info`."""
struct _CDeviationRegionInfo
    sign::Int64
    num_cells::Int64
    area::Cdouble
    extreme::Cdouble
    mean::Cdouble
    volume::Cdouble
    centroid::NTuple{3,Cdouble}
    bounds::NTuple{6,Cdouble}
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_exaggerate_opts` (roadmap 7.4.4)."""
struct _CExaggerateOpts
    field::Cstring
    scale::Cdouble
    clamp::Cdouble
    smooth_fraction::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_exaggerate_report`."""
struct _CExaggerateReport
    clamp::Cdouble
    radius::Cdouble
    num_moved::Int64
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_colorize_opts` (roadmap 7.4.4)."""
struct _CColorizeOpts
    field::Cstring
    cmap::Cstring
    vmin::Cdouble
    vmax::Cdouble
    nan_color::Cstring
    steps::Int64
    component::Int64
    symmetric::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_colorize_report`."""
struct _CColorizeReport
    vmin::Cdouble
    vmax::Cdouble
    location::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_bake_texture_opts` (96 bytes)."""
struct _CBakeTextureOpts
    array::Cstring
    width::Int64
    height::Int64
    cmap::Cstring
    vmin::Cdouble
    vmax::Cdouble
    component::Int64
    has_vmin::Int32
    has_vmax::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_bake_texture_report` (56 bytes)."""
struct _CBakeTextureReport
    vmin::Cdouble
    vmax::Cdouble
    covered_pixels::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mirror_opts` (roadmap 3.2.5)."""
struct _CMirrorOpts
    origin::NTuple{3,Cdouble}
    normal::NTuple{3,Cdouble}
    tolerance::Cdouble
    keep_original::Int32
    weld::Int32
    reflect_vector_data::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mirror_report`."""
struct _CMirrorReport
    num_flipped_cells::Int64
    num_points_on_plane::Int64
    num_dropped_cells::Int64
    num_dropped_sides::Int64
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_tetrahedralize_opts` (roadmap 6.7); its string is
borrowed for one call."""
struct _CTetrahedralizeOpts
    max_size::Cdouble
    max_volume::Cdouble
    grading::Cdouble
    max_cells::Int64
    face_array::Ptr{UInt8}
    backend::Int32
    optimize_steps::Int32
    provider::Ptr{UInt8}  # backend 3 (a named mesher): its name (was reserved)
    post_optimize::Int32  # non-zero: optimize_volume on each region afterwards (was reserved)
    strict_boundary::Int32  # non-zero: refuse divided boundary triangles (was reserved)
    resolve_intersections::Int32  # non-zero: mend a surface that crosses itself (was reserved)
    split_surface::Int32  # non-zero: points on the surface's edges for flat cells (was reserved)
    reserved::NTuple{1,Int64}
end

"""Mirror of C `mio_remesh_quads_opts` (80 bytes; roadmap 7.7.3)."""
struct _CRemeshQuadsOpts
    backend::Ptr{UInt8}
    target_faces::Int64
    max_cells::Int64
    sharp::Int32
    boundary::Int32
    adaptive::Int32
    dominant::Int32
    seed::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_remesh_quads_report` (88 bytes)."""
struct _CRemeshQuadsReport
    num_quads::Int64
    num_triangles::Int64
    num_points::Int64
    min_scaled_jacobian::Cdouble
    mean_scaled_jacobian::Cdouble
    hausdorff_to_surface::Cdouble
    backend_name::Ptr{UInt8}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_cut_opts` (104 bytes; doc/cut.md)."""
struct _CCutOpts
    level_sets::Ptr{Cstring}
    num_level_sets::Int64
    planes::Ptr{Cdouble}
    num_planes::Int64
    selection::Ptr{UInt8}
    backend::Ptr{UInt8}
    include_uncut::Int32
    degree::Int32
    triangulate::Int32
    order::Int32
    record_parent_ids::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_cut_report` (104 bytes)."""
struct _CCutReport
    num_cells::Int64
    num_cut_cells::Int64
    num_uncut_cells::Int64
    num_pieces::Int64
    num_rules::Int64
    num_points::Int64
    measure::Cdouble
    dimension::Int32
    reserved_pad::Int32
    backend_name::Ptr{UInt8}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mmg_local`."""
struct _CMmgLocal
    region::Ptr{UInt8}
    hmin::Cdouble
    hmax::Cdouble
    hausd::Cdouble
end

"""Mirror of C `mio_mmg_params` (168 bytes)."""
struct _CMmgParams
    hmin::Cdouble
    hmax::Cdouble
    hausd::Cdouble
    hgrad::Cdouble
    hgradreq::Cdouble
    angle_detection::Cdouble
    optim::Int32
    noinsert::Int32
    noswap::Int32
    nomove::Int32
    nosurf::Int32
    nreg::Int32
    opnbdy::Int32
    verbose::Int32
    mem::Int64
    frozen::Ptr{Int64}
    num_frozen::Int64
    required::Ptr{Ptr{UInt8}}
    num_required::Int64
    local_params::Ptr{_CMmgLocal}
    num_local::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_adapt_opts` (224 bytes)."""
struct _CAdaptOpts
    params::_CMmgParams
    hsiz::Cdouble
    size::Ptr{UInt8}
    metric::Ptr{UInt8}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mmg_report` (192 bytes)."""
struct _CMmgReport
    status::Int32
    reserved_pad::Int32
    library::NTuple{8,UInt8}
    num_points_in::Int64
    num_points_out::Int64
    num_elements_in::Int64
    num_elements_out::Int64
    quality_min::Cdouble
    quality_mean::Cdouble
    quality_max::Cdouble
    quality_histogram::NTuple{10,Int64}
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mmg_material` (32 bytes)."""
struct _CMmgMaterial
    ref::Int64
    split::Int32
    reserved_pad::Int32
    ref_inside::Int64
    ref_outside::Int64
end

"""Mirror of C `mio_discretize_levelset_opts` (240 bytes)."""
struct _CDiscretizeLevelsetOpts
    params::_CMmgParams
    level_set::Ptr{UInt8}
    isovalue::Cdouble
    remove_small_components::Cdouble
    materials::Ptr{_CMmgMaterial}
    num_materials::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_mesh_domain_opts` (232 bytes)."""
struct _CMeshDomainOpts
    params::_CMmgParams
    hsiz::Cdouble
    size::Ptr{UInt8}
    holes::Ptr{Cdouble}
    num_holes::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_move_opts` (232 bytes)."""
struct _CMoveOpts
    params::_CMmgParams
    displacement::Ptr{UInt8}
    moving::Ptr{Ptr{UInt8}}
    num_moving::Int64
    lagrangian::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_tetrahedralize_report`."""
struct _CTetrahedralizeReport
    num_tetrahedra::Int64
    num_points::Int64
    num_new_points::Int64
    num_regions::Int64
    num_boundary_triangles::Int64
    hausdorff_to_surface::Cdouble
    min_dihedral_deg::Cdouble
    max_dihedral_deg::Cdouble
    volume::Cdouble
    boundary_preserved::Int32
    backend::Int32
    backend_name::Ptr{UInt8}  # the backend that ran, a static C string (was reserved)
    num_boundary_points_added::Int64
    boundary_subdivided::Int32
    num_intersections_resolved::Int32
    surface_deviation::Cdouble
    num_flat_tetrahedra::Int64
    num_forced_flat_tetrahedra::Int64
end

"""Mirror of C `mio_mesh_cad_surface_report`."""
struct _CMeshCadSurfaceReport
    num_points::Int64
    num_triangles::Int64
    num_edge_segments::Int64
    num_faces::Int64
    num_failed::Int64
    num_edges::Int64
    num_open_edges::Int64
    num_non_manifold_edges::Int64
    num_misoriented_edges::Int64
    num_degenerate_dropped::Int64
    tolerance::Cdouble
    min_angle_deg::Cdouble
    max_angle_deg::Cdouble
    min_edge::Cdouble
    max_edge::Cdouble
    max_edge_gap::Cdouble
    num_warnings::Int64
    num_refinement_points::Int64
    num_faces_below_bound::Int64
    num_smoothed::Int64
    min_input_angle_deg::Cdouble
    num_curved_straightened::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_mesh_cad_corner`."""
struct _CMeshCadCorner
    face::Int64
    point::Int64
    u::Cdouble
    v::Cdouble
    x::NTuple{3,Cdouble}
    angle_deg::Cdouble
    min_forced_deg::Cdouble
    reach::Cdouble
    pole::Int32
    reserved0::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fit_cad_opts`. ABI; build through [`fit_cad`](@ref)."""
struct _CFitCadOpts
    tolerance::Cdouble
    mesh_deflection::Cdouble
    max_demotion_rounds::Int64
    exact_edges::Int32
    types::UInt32
    freeform::Int32
    freeform_degree::Int32
    freeform_max_control::Int64
    freeform_split::Int32
    fillets::Int32
    threads::Int32
    merge_faces::Int32
    backend::Int32
    reserved32::Int32
    reserved::NTuple{1,Int64}
end

"""Mirror of C `mio_fit_cad_report`."""
struct _CFitCadReport
    tolerance::Cdouble
    volume::Cdouble
    skin_volume::Cdouble
    volume_ratio::Cdouble
    max_deviation::Cdouble
    num_faces::Int64
    num_plane::Int64
    num_sphere::Int64
    num_cylinder::Int64
    num_cone::Int64
    num_torus::Int64
    num_faceted_faces::Int64
    num_patches::Int64
    num_demoted::Int64
    num_exact_edges::Int64
    num_approx_edges::Int64
    num_solids::Int64
    valid::Int32
    num_rounded_thread::Int32
    num_bspline::Int64
    num_split_patches::Int64
    num_fillet::Int64
    num_helical::Int64
    num_variable_fillet::Int64
    num_blend::Int64
end

"""Mirror of C `mio_fit_cad_report_ex` (v17.2.0)."""
struct _CFitCadReportEx
    num_vertex_blend::Int64
    num_chamfer::Int64
    num_conic_blend::Int64
    num_tapered_thread::Int64
    num_variable_pitch_thread::Int64
    backend::Int64
    reserved::NTuple{10,Int64}
end

"""Mirror of C `mio_refine_patches_opts` (v17.11.0). ABI; build through
[`refine_patches`](@ref). `types` is the bit mask `1 << type`; a NULL
`prefix` means `"patch"`."""
struct _CRefinePatchesOpts
    tolerance::Cdouble
    normal_weight::Cdouble
    epsilon::Cdouble
    feature_angle::Cdouble
    max_iterations::Int64
    min_patch_cells::Int64
    ransac_seed::UInt64
    types::UInt32
    relative::Int32
    allow_split::Int32
    allow_merge::Int32
    prefix::Cstring
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_refine_patches_report` (v17.11.0)."""
struct _CRefinePatchesReport
    num_patches::Int64
    num_iterations::Int64
    num_splits::Int64
    num_merges::Int64
    num_absorbed::Int64
    num_primitive::Int64
    num_freeform::Int64
    num_facets::Int64
    tolerance::Cdouble
    explained_area_fraction::Cdouble
    initial_explained_area_fraction::Cdouble
    hausdorff_max::Cdouble
    hausdorff_rms::Cdouble
    initial_energy::Cdouble
    energy::Cdouble
    stop::Int32
    reserved32::Int32
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_fit_cad_opts_ex` (v17.11.0). ABI; build through [`fit_cad`](@ref)."""
struct _CFitCadOptsEx
    refine_segmentation::Int32
    freeform_general::Int32
    refine::_CRefinePatchesOpts
    freeform_tolerance::Cdouble
    freeform_smoothing::Cdouble
    max_freeform_poles::Int64
    max_freeform_iterations::Int64
    max_freeform_splits::Int64
    sew_tolerance::Cdouble
    extend_surfaces::Int32
    snap_junctions::Int32
    face_deviation::Int32
    reserved32b::Int32
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_fit_cad_report_ex2` (v17.11.0)."""
struct _CFitCadReportEx2
    refined::Int64
    refine_iterations::Int64
    num_refine_splits::Int64
    num_refine_merges::Int64
    initial_explained_area_fraction::Cdouble
    explained_area_fraction::Cdouble
    num_freeform_general::Int64
    num_freeform_refinements::Int64
    avg_freeform_poles::Cdouble
    num_extended_edges::Int64
    num_snapped_junctions::Int64
    hausdorff_max::Cdouble
    hausdorff_rms::Cdouble
    closed::Int64
    refinement_kept::Int64
    reserved::NTuple{7,Int64}
end

"""Mirror of C `mio_fit_cad_opts_ex2` (v17.12.0): the freeform-mode options."""
struct _CFitCadOptsEx2
    freeform_mode::Int32
    freeform_parameterization::Int32
    extraordinary_vertex::Int32
    local_refine::Int32
    freeform_g1_tolerance_deg::Cdouble
    freeform_max_control_points::Int64
    layout_target_patch_size::Cdouble
    layout_max_valence_deviation::Int64
    resegment_rounds::Int64
    layout_snap_to_features::Int32
    validate_by_surface_sampling::Int32
    constrain_primitives::Int32
    validation_report::Int32
    validation_acceptance::Int32
    freeform_fit_schedule::Int32
    freeform_objective::Int32
    kinematic_surfaces::Int32
    freeform_g1_solve::Int32
    reserved32b::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fit_cad_report_ex3` (v17.12.0)."""
struct _CFitCadReportEx3
    brep_checked::Int64
    freeform_mode::Int32
    reserved32::Int32
    num_freeform_adaptive::Int64
    num_network_patches::Int64
    num_network_edges::Int64
    num_extraordinary_vertices::Int64
    num_resegmented::Int64
    num_escalations::Int64
    facet_area_fraction::Cdouble
    max_g1_angle_deg::Cdouble
    max_freeform_distance::Cdouble
    rms_freeform_distance::Cdouble
    num_face_records::Int64
    num_constrained_primitives::Int64
    num_constraint_groups::Int64
    reserved::NTuple{8,Int64}
end

"""Mirror of C `mio_fit_cad_report_ex4` (unreleased): the validation report."""
struct _CFitCadReportEx4
    validation_reported::Int32
    step_round_trip_checked::Int32
    step_round_trip_valid::Int32
    reserved32::Int32
    cad_to_mesh_max::Cdouble
    cad_to_mesh_p95::Cdouble
    cad_to_mesh_p99::Cdouble
    mesh_to_cad_max::Cdouble
    mesh_to_cad_p95::Cdouble
    mesh_to_cad_p99::Cdouble
    normal_deviation_max_deg::Cdouble
    normal_deviation_p95_deg::Cdouble
    step_round_trip_volume_ratio::Cdouble
    total_freeform_control_points::Int64
    num_extrusion::Int64
    num_revolution::Int64
    num_kinematic_helical::Int64
    max_g1_angle_away_deg::Cdouble
    max_g1_angle_at_ev_deg::Cdouble
    num_coupled_regions::Int64
    reserved::NTuple{16,Int64}
end

"""Mirror of C `mio_render_opts` (v16.34.0; cut-aways v16.36.0). ABI; fill it through [`render`](@ref),
which initializes the defaults in C and sets only what the caller names."""
struct _CRenderOpts
    view::Ptr{UInt8}
    color_by::Ptr{UInt8}
    cmap::Ptr{UInt8}
    reduce::Ptr{UInt8}
    expr::Ptr{UInt8}
    vectors::Ptr{UInt8}
    warp::Ptr{UInt8}
    quality_metric::Ptr{UInt8}
    iso_levels::Ptr{Float64}
    num_iso_levels::Int64
    pixel_aspect::Cdouble
    azimuth::Cdouble
    elevation::Cdouble
    roll::Cdouble
    fov_deg::Cdouble
    zoom::Cdouble
    pan_x::Cdouble
    pan_y::Cdouble
    ambient::Cdouble
    light_x::Cdouble
    light_y::Cdouble
    light_z::Cdouble
    split_angle::Cdouble
    feature_angle::Cdouble
    point_radius::Cdouble
    vmin::Cdouble
    vmax::Cdouble
    clip_low::Cdouble
    clip_high::Cdouble
    scale_threshold::Cdouble
    vector_length::Cdouble
    warp_scale::Cdouble
    width::Int32
    height::Int32
    supersample::Int32
    perspective::Int32
    shading::Int32
    two_sided::Int32
    edges::Int32
    component::Int32
    has_vmin::Int32
    has_vmax::Int32
    has_clip_low::Int32
    has_clip_high::Int32
    colorbar::Int32
    axes::Int32
    scale_bar::Int32
    symmetric::Int32
    scale::Int32
    categorical::Int32
    color_regions::Int32
    category_edges::Int32
    isolines::Int32
    vector_count::Int32
    warp_outline::Int32
    diagnostic::Int32
    edge_color::UInt32
    fill_color::UInt32
    line_color::UInt32
    background::UInt32
    nan_color::UInt32
    iso_color::UInt32
    vector_color::UInt32
    outline_color::UInt32
    cutaways::Ptr{Float64}
    num_cutaways::Int32
    cutaway_tint::UInt32
    streamlines::Ptr{UInt8}
    stream_seeds::Int32
    stream_color::UInt32
    stream_length::Cdouble
    reserved::NTuple{1,Int64}
end

"""Mirror of C `mio_text_opts` (v16.34.0)."""
struct _CTextOpts
    cell_aspect::Cdouble
    encoding::Int32
    color_depth::Int32
    format::Int32
    cols::Int32
    rows::Int32
    cell_pixel_width::Int32
    cell_pixel_height::Int32
    tmux::Int32
    notes::Int32
    flags::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_snapshot_opts` (v16.34.0)."""
struct _CSnapshotOpts
    cast_fps::Cdouble
    cast_degrees::Cdouble
    png_compress::Int32
    cast_frames::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_hausdorff_opts` (v16.23.0)."""
struct _CHausdorffOpts
    region_a::Cstring
    region_b::Cstring
    face_samples::Int64
    grid_cell_size::Cdouble
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_hausdorff_report`."""
struct _CHausdorffReport
    distance::Cdouble
    a_to_b::Cdouble
    b_to_a::Cdouble
    mean_a_to_b::Cdouble
    rms_a_to_b::Cdouble
    mean_b_to_a::Cdouble
    rms_b_to_a::Cdouble
    num_samples_a::Int64
    num_samples_b::Int64
    worst_point_a::NTuple{3,Cdouble}
    worst_point_b::NTuple{3,Cdouble}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_filter_points_opts` (roadmap 9.9), 80 bytes."""
struct _CFilterPointsOpts
    statistical_k::Int64
    std_ratio::Cdouble
    radius::Cdouble
    min_neighbors::Int64
    voxel_size::Cdouble
    min_distance::Cdouble
    voxel_mode::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_subsample_points_opts` (roadmap 9.9.2), 120 bytes."""
struct _CSubsamplePointsOpts
    count::Int64
    method::Int32
    has_bounds::Int32
    seed::Int64
    start::Int64
    bounds::NTuple{6,Cdouble}
    max_cells::Int64
    record_ids::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_subdivide_surface_opts` (roadmap 9.2), 64 bytes."""
struct _CSubdivideSurfaceOpts
    scheme::Int32
    levels::Int32
    crease_angle::Cdouble
    preserve_boundary::Int32
    interpolate_point_data::Int32
    record_parent_ids::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_cast_rays_opts` (roadmap 9.3), 64 bytes."""
struct _CCastRaysOpts
    max_distance::Cdouble
    region::Cstring
    all_hits::Int64
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_locate_points_opts`, 64 bytes."""
struct _CLocatePointsOpts
    tolerance::Cdouble
    reserved::NTuple{7,Int64}
end

"""Mirror of C `mio_mass_properties_opts` (roadmap 9.4)."""
struct _CMassPropertiesOpts
    density::Cdouble
    density_array::Cstring
    region::Cstring
    thickness::Cdouble
    about::Int32
    reserved0::Int32
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_mass_entry`."""
struct _CMassEntry
    num_cells::Int64
    measure::Cdouble
    mass::Cdouble
    centre::NTuple{3,Cdouble}
    inertia::NTuple{6,Cdouble}
    principal_moments::NTuple{3,Cdouble}
    principal_axes::NTuple{9,Cdouble}
    gyration_radii::NTuple{3,Cdouble}
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_region_selector` (v16.23.0); `-2` is `MIO_REGION_ANY`."""
struct _CRegionSelector
    name::Cstring
    kind::Int32
    reserved_pad::Int32
    dim::Int64
    tag::Int64
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_find_interface_opts`."""
struct _CFindInterfaceOpts
    mode::Int32
    master::Int32
    gap_tolerance::Cdouble
    angle_tolerance::Cdouble
    overlap_tolerance::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_contact_pairs_opts`."""
struct _CContactPairsOpts
    tolerance::Cdouble
    require_complete::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_split_interface_opts`."""
struct _CSplitInterfaceOpts
    add_cohesive::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_periodic_opts` (v16.23.0): a row-major 4x4 matrix."""
struct _CPeriodicOpts
    matrix::NTuple{16,Cdouble}
    atol::Cdouble
    require_complete::Int32
    reserved_pad::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_agglomerate_opts` (v16.25.0)."""
struct _CAgglomerateOpts
    target_group_size::Int64
    merge_coplanar_faces::Int32
    reserved_pad::Int32
    coplanar_angle::Cdouble
    min_sphericity::Cdouble
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_tet_to_poly_opts`."""
struct _CTetToPolyOpts
    feature_angle::Cdouble
    point_data_to_cell_data::Int32
    record_vertex_ids::Int32
    collapse_edges::Cdouble
    dual::Int32
    reserved_i32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_resample_opts` (v16.25.0)."""
struct _CResampleOpts
    times::Ptr{Cdouble}
    num_times::Int64
    method::Int32
    extrapolate::Int32
    blend_points::Int32
    reserved_pad::Int32
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_quality_gate_report` (v16.24.0)."""
struct _CQualityGateReport
    passed::Int32
    reserved_pad::Int32
    num_checks::Int64
    num_failed::Int64
    num_cells::Int64
    num_inverted::Int64
    num_degenerate::Int64
    summary_length::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_normals_report`."""
struct _CNormalsReport
    quality::_CSurfaceQuality
    num_isolated::Int64
    num_undefined::Int64
    num_degenerate::Int64
    num_split_points::Int64
    num_added_points::Int64
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_repair_opts`. Field order, types and the trailing `reserved`
padding are ABI. Every pass defaults ON, so an all-zero struct is NOT the
default; build one through [`repair`](@ref).
"""
struct _CRepairOpts
    fix_orientation::Int32
    orient_outward::Int32
    fill_holes::Int32
    split_non_manifold::Int32
    record_provenance::Int32
    fill_style::Int32  # roadmap 7.8.6: 0 fan, 1 flat, 2 curved
    max_hole_edges::Int64
    weld_tolerance::Cdouble
    max_hole_size::Cdouble
    orient::Int32  # 0 by the flags, 1 none, 2 consistent, 3 outward
    skip_refine::Int32
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_repair_report`."""
struct _CRepairReport
    quality_before::_CSurfaceQuality
    quality_after::_CSurfaceQuality
    num_flipped::Int64
    num_components::Int64
    largest_component::Int64
    num_oriented_outward::Int64
    num_unorientable::Int64
    num_vertices_split::Int64
    num_holes_detected::Int64
    num_holes_filled::Int64
    num_holes_skipped::Int64
    num_faces_added::Int64
    num_points_added::Int64
    points_welded::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_shrinkwrap_opts`."""
struct _CShrinkwrapOpts
    weights::Cstring
    target_region::Cstring
    offset::Cdouble
    max_distance::Cdouble
    grid_cell_size::Cdouble
    normal_weight::Int32
    record_distance::Int32
    record_closest_cell::Int32
    reserved_pad::Int32
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_shrinkwrap_report`."""
struct _CShrinkwrapReport
    quality::_CSurfaceQuality
    num_projected::Int64
    num_missed::Int64
    num_skipped::Int64
    max_displacement::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_sobolev_opts`."""
struct _CSobolevOpts
    array::Cstring
    fixed_points_array::Cstring
    length_scale::Cdouble
    tolerance::Cdouble
    max_iterations::Int32
    fix_boundary::Int32
    record_filtered::Int32
    reserved_pad::Int32
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_sobolev_report`."""
struct _CSobolevReport
    num_iterations::Int64
    num_fixed::Int64
    num_isolated::Int64
    residual::Cdouble
    max_displacement::Cdouble
    converged::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_metric_opts`."""
struct _CErrorMetricOpts
    array::Ptr{UInt8}
    target_vertices::Cdouble
    norm::Cdouble
    hmin::Cdouble
    hmax::Cdouble
    gradation::Cdouble
    output::Ptr{UInt8}
    overwrite::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CErrorMetricReport
    complexity::Cdouble
    max_anisotropy::Cdouble
    num_graded::Int64
    num_unrecovered::Int64
    reserved::NTuple{6,Int64}
end
"""Mirror of C `mio_check_curved_jacobian_opts`."""
struct _CCheckCurvedJacobianOpts
    max_parts::Int64
    attach::Int32
    tighten::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_check_curved_jacobian_report`."""
struct _CCheckCurvedJacobianReport
    num_checked::Int64
    num_valid::Int64
    num_invalid::Int64
    num_undecided::Int64
    num_skipped::Int64
    worst_cell::Int64
    num_warnings::Int64
    min_bound::Cdouble
    min_sampled::Cdouble
    min_scaled::Cdouble
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_untangle_curved_opts`."""
struct _CUntangleCurvedOpts
    frozen::Ptr{UInt8}
    num_frozen::Int64
    target::Cdouble
    max_iterations::Int64
    rings::Int64
    fix_boundary::Int32
    move_corners::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_untangle_curved_report`."""
struct _CUntangleCurvedReport
    num_checked::Int64
    num_skipped::Int64
    num_invalid_before::Int64
    num_invalid_after::Int64
    num_moved::Int64
    iterations::Int64
    num_warnings::Int64
    min_scaled_before::Cdouble
    min_scaled_after::Cdouble
    max_displacement::Cdouble
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_sweep_path_opts`."""
struct _CSweepPathOpts
    rail_points::Ptr{Cdouble}
    num_rail_points::Int64
    subdivisions::Int64
    scale_start::Cdouble
    scale_end::Cdouble
    twist::Cdouble
    up::NTuple{3,Cdouble}
    max_cells::Int64
    smooth_rail::Int32
    closed::Int32
    cap_ends::Int32
    in_place::Int32
    allow_folded::Int32
    record_layers::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_sweep_path_report`."""
struct _CSweepPathReport
    num_layers::Int64
    num_cells::Int64
    num_hexahedra::Int64
    num_wedges::Int64
    num_quads::Int64
    num_cap_triangles::Int64
    num_flipped::Int64
    num_folded::Int64
    num_warnings::Int64
    length::Cdouble
    holonomy::Cdouble
    min_scaled_jacobian::Cdouble
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_loft_opts`."""
struct _CLoftOpts
    subdivisions_per_span::Int64
    interpolation::Ptr{UInt8}
    max_cells::Int64
    closed::Int32
    cap_ends::Int32
    allow_folded::Int32
    record_layers::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_loft_report`."""
struct _CLoftReport
    num_layers::Int64
    num_cells::Int64
    num_hexahedra::Int64
    num_wedges::Int64
    num_quads::Int64
    num_cap_triangles::Int64
    num_flipped::Int64
    num_folded::Int64
    num_warnings::Int64
    length::Cdouble
    min_scaled_jacobian::Cdouble
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_sweep_hex_opts`."""
struct _CSweepHexOpts
    source::Ptr{UInt8}
    target::Ptr{UInt8}
    wall::Ptr{UInt8}
    max_cells::Int64
    copy_target::Int32
    untangle::Int32
    record_layers::Int32
    pad::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_sweep_hex_report`."""
struct _CSweepHexReport
    num_layers::Int64
    num_loops::Int64
    num_hexahedra::Int64
    num_wedges::Int64
    num_new_points::Int64
    num_inverted_placed::Int64
    num_inverted::Int64
    num_warnings::Int64
    min_scaled_jacobian::Cdouble
    target_copied::Int32
    pad::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_clean_quads_opts`."""
struct _CCleanQuadsOpts
    feature_angle::Cdouble
    flat_corner_angle::Cdouble
    min_quality::Cdouble
    max_iterations::Int64
    doublets::Int32
    flat_corners::Int32
    valence::Int32
    pad::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_clean_quads_report`."""
struct _CCleanQuadsReport
    num_doublets::Int64
    num_flat_corners::Int64
    num_collapsed::Int64
    num_opened::Int64
    num_swapped::Int64
    num_doublets_left::Int64
    num_irregular_before::Int64
    num_irregular_after::Int64
    defect_before::Int64
    defect_after::Int64
    iterations::Int64
    num_warnings::Int64
    min_quality_before::Cdouble
    min_quality_after::Cdouble
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_pillow_hex_opts`."""
struct _CPillowHexOpts
    region::Ptr{UInt8}
    thickness::Cdouble
    iterations::Int64
    rings::Int64
    hold_interfaces::Int32
    record_layer::Int32
    reserved::NTuple{4,Int64}
end
"""Mirror of C `mio_pillow_hex_report`."""
struct _CPillowHexReport
    num_pillows::Int64
    num_new_points::Int64
    num_added::Int64
    num_multi_face_before::Int64
    num_multi_face_after::Int64
    num_warnings::Int64
    min_scaled_jacobian_before::Cdouble
    min_scaled_jacobian_after::Cdouble
    reserved::NTuple{4,Int64}
end
struct _CVortexCriteriaOpts
    velocity::Ptr{UInt8}
    criteria::Ptr{Ptr{UInt8}}
    num_criteria::Int64
    method::Ptr{UInt8}
    location::Ptr{UInt8}
    viscosity::Cdouble
    wall_regions::Ptr{Ptr{UInt8}}
    num_wall_regions::Int64
    wall_facets::Int32
    overwrite::Int32
    reserved::NTuple{6,Int64}
end
struct _CVortexCriteriaReport
    num_skipped::Int64
    num_fallback::Int64
    num_wall_facets::Int64
    num_wall_skipped::Int64
    wall_area::Cdouble
    wall_force::NTuple{3,Cdouble}
    reserved::NTuple{6,Int64}
end
struct _CVectorFieldTopologyOpts
    array::Ptr{UInt8}
    tolerance::Cdouble
    max_iterations::Int64
    merge_tolerance::Cdouble
    center_tolerance::Cdouble
    offset::Cdouble
    max_length::Cdouble
    max_steps::Int64
    separatrices::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CVectorFieldTopologyReport
    num_attracting_nodes::Int64
    num_repelling_nodes::Int64
    num_attracting_foci::Int64
    num_repelling_foci::Int64
    num_saddles::Int64
    num_centers::Int64
    num_degenerate::Int64
    num_separatrices::Int64
    num_connected::Int64
    num_skipped::Int64
    reserved::NTuple{6,Int64}
end
struct _CHelmholtzHodgeOpts
    array::Ptr{UInt8}
    location::Ptr{UInt8}
    star::Ptr{UInt8}
    tolerance::Cdouble
    overwrite::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CHelmholtzHodgeReport
    energy::Cdouble
    energy_exact::Cdouble
    energy_coexact::Cdouble
    energy_harmonic::Cdouble
    num_edges::Int64
    num_clamped::Int64
    reserved::NTuple{6,Int64}
end
struct _CSequencePodOpts
    field::Ptr{UInt8}
    location::Ptr{UInt8}
    num_modes::Int64
    method::Ptr{UInt8}
    oversampling::Int64
    power_iterations::Int64
    seed::Int64
    max_snapshots::Int64
    subtract_mean::Int32
    mass_weighted::Int32
    reserved::NTuple{6,Int64}
end
struct _CSequencePodReport
    num_steps::Int64
    num_modes::Int64
    num_reads::Int64
    total_energy::Cdouble
    captured_energy::Cdouble
    randomized::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CSequenceDmdOpts
    field::Ptr{UInt8}
    location::Ptr{UInt8}
    rank::Int64
    tolerance::Cdouble
    delays::Int64
    sparsity::Cdouble
    time_step::Cdouble
    method::Ptr{UInt8}
    oversampling::Int64
    power_iterations::Int64
    seed::Int64
    max_snapshots::Int64
    max_directions::Int64
    subtract_mean::Int32
    mass_weighted::Int32
    reserved::NTuple{6,Int64}
end
struct _CSequenceDmdReport
    num_steps::Int64
    rank::Int64
    num_modes::Int64
    num_reads::Int64
    time_step::Cdouble
    residual::Cdouble
    reserved::NTuple{6,Int64}
end
struct _CMortarInterfaceOpts
    slave_region::Ptr{UInt8}
    master_region::Ptr{UInt8}
    basis::Ptr{UInt8}
    max_gap::Cdouble
    normal_angle::Cdouble
    order::Int64
    return_quadrature::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CMortarInterfaceReport
    num_slave_facets::Int64
    num_master_facets::Int64
    num_pairs::Int64
    num_quadrature::Int64
    num_partial::Int64
    num_uncovered::Int64
    num_lumped::Int64
    slave_area::Cdouble
    master_area::Cdouble
    overlap_area::Cdouble
    gap::Cdouble
    max_gap::Cdouble
    reserved::NTuple{6,Int64}
end
struct _CDecOperatorsOpts
    star::Ptr{UInt8}
    positive::Int32
    pad::Int32
    reserved::NTuple{6,Int64}
end
struct _CMetricOpts
    arrays::Ptr{Cstring}
    num_arrays::Int64
    output::Cstring
    target_vertices::Cdouble
    norm::Cdouble
    hmin::Cdouble
    hmax::Cdouble
    gradation::Cdouble
    max_sweeps::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_metric_report`."""
struct _CMetricReport
    complexity_before::Cdouble
    complexity_after::Cdouble
    num_graded::Int64
    sweeps::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_untangle_opts`."""
struct _CUntangleOpts
    frozen::Ptr{UInt8}
    num_frozen::Int64
    rings::Int64
    max_sweeps::Int64
    fix_boundary::Int32
    smooth::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_untangle_report`."""
struct _CUntangleReport
    num_inverted_before::Int64
    num_inverted_after::Int64
    min_quality_before::Cdouble
    min_quality_after::Cdouble
    sweeps::Int64
    moves::Int64
    num_quadratic_checked::Int64
    num_quadratic_invalid::Int64
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_morph_opts`."""
struct _CMorphOpts
    array::Cstring
    constrained_array::Cstring
    constrained::Ptr{UInt8}
    num_constrained::Int64
    stiffening::Cdouble
    steps::Int64
    tolerance::Cdouble
    max_iterations::Int64
    fix_boundary::Int32
    allow_inverted::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_morph_report`."""
struct _CMorphReport
    num_constrained::Int64
    num_free::Int64
    num_inverted::Int64
    iterations::Int64
    max_displacement::Cdouble
    converged::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_eigenmode_opts`."""
struct _CEigenmodeOpts
    num_modes::Int64
    tolerance::Cdouble
    max_iterations::Int64
    intrinsic_delaunay::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_eigenmode_report`."""
struct _CEigenmodeReport
    iterations::Int64
    max_residual::Cdouble
    converged::Int32
    reserved_pad::Int32
    num_degenerate::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_registration_opts`."""
struct _CRegistrationOpts
    method::Int32
    reserved_pad::Int32
    max_iterations::Int64
    tolerance::Cdouble
    max_distance::Cdouble
    initial::NTuple{16,Cdouble}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_registration_report`."""
struct _CRegistrationReport
    matrix::NTuple{16,Cdouble}
    initial_rms::Cdouble
    rms::Cdouble
    iterations::Int64
    num_pairs::Int64
    converged::Int32
    reserved_pad::Int32
    num_rejected::Int64
    chosen_candidate::Int64
    num_candidates::Int64
    num_warnings::Int64
end

"""Mirror of C `mio_registration_ex_opts` (roadmap 7.3)."""
struct _CRegistrationExOpts
    base::_CRegistrationOpts
    initial_mode::Int32
    symmetric_check::Int32
    symmetric_tolerance::Cdouble
    adaptive_trim::Cdouble
    source_region::Cstring
    target_region::Cstring
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fit_curves_opts` (roadmap 7.6.2)."""
struct _CFitCurvesOpts
    tolerance::Cdouble
    snap_angle::Cdouble
    normal::NTuple{3,Cdouble}
    min_arc_points::Int64
    min_arc_sweep::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_fit_curves_report`."""
struct _CFitCurvesReport
    num_pieces::Int64
    num_lines::Int64
    num_arcs::Int64
    num_circles::Int64
    num_frames::Int64
    max_residual::Cdouble
    tolerance::Cdouble
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_silhouette_opts` (roadmap 7.6.3)."""
struct _CSilhouetteOpts
    normal::NTuple{3,Cdouble}
    clearance::Cdouble
    round_angle::Cdouble
    arc_segments::Int64
    extrude::Int32
    reserved32::Int32
    merge_tolerance::Cdouble
    region::Cstring
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_silhouette_report`."""
struct _CSilhouetteReport
    num_loops::Int64
    num_outer::Int64
    num_holes::Int64
    num_triangles::Int64
    area::Cdouble
    perimeter::Cdouble
    min_height::Cdouble
    max_height::Cdouble
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_clip_report` (roadmap 7.8.3)."""
struct _CClipReport
    num_kept::Int64
    num_split::Int64
    num_cap_triangles::Int64
    num_loops::Int64
    num_open_chains::Int64
    num_warnings::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_profile_feature` (roadmap 7.7.4)."""
struct _CProfileFeature
    kind::Int32
    symmetric::Int32
    distance::Cdouble
    angle_deg::Cdouble
    radius::Cdouble
    axis_origin::NTuple{3,Cdouble}
    axis_direction::NTuple{3,Cdouble}
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_profile_solid_report`."""
struct _CProfileSolidReport
    volume::Cdouble
    area::Cdouble
    num_faces::Int64
    valid::Int32
    num_warnings::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_constrain_primitives_opts` (roadmap 7.7.3)."""
struct _CConstrainPrimitivesOpts
    face_tolerance::Cdouble
    angle_tolerance_deg::Cdouble
    distance_tolerance::Cdouble
    min_fraction::Cdouble
    force::Ptr{Int64}
    num_force::Int64
    forbid::Ptr{Int64}
    num_forbid::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_constrain_primitives_report`."""
struct _CConstrainPrimitivesReport
    num_constrained::Int64
    num_groups::Int64
    num_relations::Int64
    num_unmet::Int64
    face_tolerance::Cdouble
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_recognize_holes_opts` (roadmap 17.5)."""
struct _CRecognizeHolesOpts
    tolerance::Cdouble
    angle_tolerance_deg::Cdouble
    reserved::NTuple{6,Int64}
end

"""Mirror of C `mio_recognize_holes_report`."""
struct _CRecognizeHolesReport
    num_holes::Int64
    num_classified::Int64
    num_patterns::Int64
    num_bosses::Int64
    tolerance::Cdouble
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_hole`."""
struct _CHole
    kind::Int32
    reason::Int32
    support::Int32
    through::Int32
    axis::NTuple{3,Cdouble}
    centre::NTuple{3,Cdouble}
    diameter::Cdouble
    depth::Cdouble
    residual::Cdouble
    pattern::Int64
    num_steps::Int64
    num_patches::Int64
    num_faces::Int64
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_hole_pattern`."""
struct _CHolePattern
    model::Int32
    reserved0::Int32
    axis::NTuple{3,Cdouble}
    diameter::Cdouble
    depth::Cdouble
    residual::Cdouble
    num_members::Int64
    num_missing::Int64
    num_outliers::Int64
    grid_count::NTuple{2,Int64}
    grid_pitch::NTuple{2,Cdouble}
    grid_origin::NTuple{3,Cdouble}
    grid_direction::NTuple{3,Cdouble}
    circle_count::Int64
    circle_radius::Cdouble
    circle_centre::NTuple{3,Cdouble}
    circle_start::NTuple{3,Cdouble}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_face_support_opts` (roadmap 7.7.1)."""
struct _CFaceSupportOpts
    tolerance::Cdouble
    measured_share::Cdouble
    inferred_share::Cdouble
    hole_data::Cstring
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_face_support_report`."""
struct _CFaceSupportReport
    num_measured::Int64
    num_partial::Int64
    num_inferred::Int64
    num_faces::Int64
    share_within::Cdouble
    tolerance::Cdouble
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_fit_cad_iterate_opts` (roadmap 7.7.2)."""
struct _CFitCadIterateOpts
    segment_tolerance::Cdouble
    fit_tolerance::Cdouble
    target_within::Cdouble
    target_explained::Cdouble
    refine_factor::Cdouble
    part_class::Int32
    backend::Int32
    max_rounds::Int64
    worst_faces::Int64
    min_patch_cells::Int64
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_fit_cad_iterate_report`."""
struct _CFitCadIterateReport
    num_rounds::Int64
    best_round::Int64
    target_met::Int32
    stop_reason::Int32
    target_within::Cdouble
    share_within::Cdouble
    explained::Cdouble
    hausdorff_max::Cdouble
    num_faces::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_offset_report` (roadmap 7.8.4)."""
struct _COffsetReport
    num_not_visible::Int64
    num_clamped::Int64
    num_folded::Int64
    num_rim_quads::Int64
    max_move::Cdouble
    num_warnings::Int64
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_remove_islands_opts` (roadmap 7.8.1)."""
struct _CRemoveIslandsOpts
    connectivity::Int32
    relative::Int32
    min_diagonal::Cdouble
    min_area::Cdouble
    min_cells::Int64
    dry_run::Int32
    reserved32::Int32
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_remove_islands_report`."""
struct _CRemoveIslandsReport
    num_components::Int64
    num_removed::Int64
    num_cells_removed::Int64
    num_points_removed::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_measure_report` (roadmap 7.2)."""
struct _CMeasureReport
    num_elements::Int64
    num_dimensions::Int64
    num_tolerances::Int64
    num_fail::Int64
    num_warnings::Int64
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_tile_opts` (roadmap 4.22)."""
struct _CTileOpts
    max_triangles::Int64
    max_depth::Int64
    feature_angle::Cdouble
    scale::Cdouble
    up_axis::Int32
    fields::Int32
    normals::Int32
    overwrite::Int32
    arrays::Ptr{Cstring}
    num_arrays::Int64
    compression::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_tile_report`."""
struct _CTileReport
    num_tiles::Int64
    num_leaves::Int64
    num_levels::Int64
    num_triangles::Int64
    num_tile_triangles::Int64
    num_root_triangles::Int64
    num_oversized::Int64
    num_bytes::Int64
    root_error::Cdouble
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_step_elements_report` (roadmap 7.6.5)."""
struct _CStepElementsReport
    num_planes::Int64
    num_spheres::Int64
    num_cylinders::Int64
    num_cones::Int64
    num_tori::Int64
    num_skipped::Int64
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_sketch_piece`."""
struct _CSketchPiece
    type::Int32
    reserved32::Int32
    start::NTuple{2,Cdouble}
    stop::NTuple{2,Cdouble}
    centre::NTuple{2,Cdouble}
    radius::Cdouble
    sweep::Cdouble
    residual::Cdouble
    num_points::Int64
    chain::Int64
    frame::Int64
end

"""Mirror of C `mio_symmetry_plane_opts` (roadmap 7.3.6)."""
struct _CSymmetryPlaneOpts
    seed_origin::NTuple{3,Cdouble}
    seed_normal::NTuple{3,Cdouble}
    tolerance::Cdouble
    min_share::Cdouble
    max_samples::Int64
    max_iterations::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_symmetry_plane_report`."""
struct _CSymmetryPlaneReport
    origin::NTuple{3,Cdouble}
    normal::NTuple{3,Cdouble}
    rms::Cdouble
    share::Cdouble
    tolerance::Cdouble
    chosen_candidate::Int64
    num_candidates::Int64
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_auto_align_opts` (roadmap 7.3.5)."""
struct _CAutoAlignOpts
    angle_tolerance::Cdouble
    subdivisions::Int64
    region::Cstring
    rotate_vector_data::Int32
    reserved32::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_auto_align_report`."""
struct _CAutoAlignReport
    matrix::NTuple{16,Cdouble}
    mode::Int32
    reserved32::Int32
    primary::NTuple{3,Cdouble}
    secondary::NTuple{3,Cdouble}
    share::Cdouble
    face_share::Cdouble
    axis_share::Cdouble
    opening_area::Cdouble
    num_warnings::Int64
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_point_normals_opts`."""
struct _CPointNormalsOpts
    k::Int64
    orientation::Int32
    record_variation::Int32
    viewpoint::NTuple{3,Cdouble}
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_reconstruct_surface_opts`."""
struct _CReconstructSurfaceOpts
    normals::Cstring
    k::Int64
    cell_size::Cdouble
    resolution::Int64
    max_distance::Cdouble
    estimate_normals::Int32
    method::Int32
    normals_k::Int64
    max_cells::Int64
    depth::Int32
    num_radii::Int32
    point_weight::Cdouble
    samples_per_node::Cdouble
    radii::Ptr{Cdouble}
end

"""Mirror of C `mio_reconstruct_surface_report`."""
struct _CReconstructSurfaceReport
    num_samples::Int64
    spacing::Cdouble
    cell_size::Cdouble
    max_distance::Cdouble
    num_lattice_points::Int64
    num_undefined::Int64
    num_triangles::Int64
    num_components::Int64
    estimated_normals::Int32
    depth::Int32
    num_leaves::Int64
    num_unused::Int64
    iso_value::Cdouble
    largest_radius::Cdouble
end

"""Mirror of C `mio_hull_report`."""
struct _CHullReport
    dimension::Int32
    reserved_pad::Int32
    num_vertices::Int64
    num_facets::Int64
    area::Cdouble
    volume::Cdouble
    perimeter::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_coordinate_opts`."""
struct _CCoordinateOpts
    system::Int32
    inverse::Int32
    axis::NTuple{3,Cdouble}
    origin::NTuple{3,Cdouble}
    reference::NTuple{3,Cdouble}
    arrays::Ptr{Cstring}
    num_arrays::Int64
    record_coordinates::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_geodesic_opts`."""
struct _CGeodesicOpts
    sources::Ptr{Int64}
    num_sources::Int64
    source_region::Cstring
    time_factor::Cdouble
    tolerance::Cdouble
    max_iterations::Int64
    intrinsic_delaunay::Int64
    reserved::NTuple{5,Int64}
end

"""Mirror of C `mio_geodesic_report`."""
struct _CGeodesicReport
    num_sources::Int64
    num_unreached::Int64
    num_degenerate::Int64
    heat_iterations::Int64
    poisson_iterations::Int64
    max_distance::Cdouble
    time_step::Cdouble
    converged::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_parameterize_opts`."""
struct _CParameterizeOpts
    padding::Cdouble
    max_depth::Int64
    max_stretch::Cdouble
    method::Int32
    pack_method::Int32
    slim_iterations::Int64
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_parameterize_report`."""
struct _CParameterizeReport
    num_charts::Int64
    num_flipped::Int64
    num_seam_points::Int64
    stretch::Cdouble
    packing_efficiency::Cdouble
    distortion::Cdouble
    reserved::NTuple{2,Int64}
end

"""Mirror of C `mio_remesh_report`."""
struct _CRemeshReport
    num_clusters::Int64
    num_iterations::Int64
    subdivide_applied::Int32
    reserved_pad::Int32
    num_isolated_clusters::Int64
    num_non_manifold_vertices::Int64
    reserved::NTuple{4,Int64}
end

"""
Mirror of C `mio_remesh_volume_opts`. Field order, types and the trailing
`reserved` padding are ABI. `distance` is embedded by value, the
`_CComputeSdfOpts` precedent above -- its own `reserved` tail absorbs future
growth without shifting anything here. Always build one through
[`remesh_volume`](@ref) rather than by hand.
"""
struct _CRemeshVolumeOpts
    resolution::Ptr{Int64}
    bounds::Ptr{Cdouble}
    cell_size::Cdouble
    padding::Cdouble
    padding_relative::Cdouble
    max_cells::Int64
    max_tets::Int64
    warp_fraction::Cdouble
    method::Int32
    reserved32::Int32
    reserved::NTuple{5,Int64}
    distance::_CSdfOpts
end

"""Mirror of C `mio_remesh_volume_report`."""
struct _CRemeshVolumeReport
    input_quality::_CSurfaceQuality
    num_tets::Int64
    num_vertices_warped::Int64
    num_tets_rejected::Int64
    num_non_manifold_edges::Int64
    num_warp_refused::Int64
    min_dihedral::Cdouble
    max_dihedral::Cdouble
    reserved::NTuple{1,Int64}
end

# Layout guards: a mismatch here would corrupt every call taking these structs,
# silently. Checked once at load rather than trusted.
struct _CMeshOperatorOpts
    kind::Int32
    intrinsic_delaunay::Int32
    reserved::NTuple{3,Int64}
end

struct _CIntrinsicDelaunayOpts
    max_flips::Int64
    reserved::NTuple{3,Int64}
end

struct _CIntrinsicDelaunayReport
    num_flips::Int64
    num_interior_edges::Int64
    num_boundary_edges::Int64
    num_fixed_edges::Int64
    num_negative_before::Int64
    num_negative_after::Int64
    num_degenerate::Int64
    min_cotan_weight_before::Cdouble
    min_cotan_weight_after::Cdouble
    converged::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

struct _CSmoothFieldOpts
    array::Cstring
    output::Cstring
    length::Cdouble
    tolerance::Cdouble
    max_iterations::Int64
    reserved::NTuple{3,Int64}
end

struct _CSmoothFieldReport
    num_degenerate::Int64
    iterations::Int64
    converged::Int32
    reserved0::Int32
    reserved::NTuple{3,Int64}
end

struct _CStreamlinesOpts
    array::Cstring
    seeds::Int64
    seed_points::Ptr{Cdouble}
    num_seed_points::Int64
    direction::Int32
    integrator::Int32
    step::Cdouble
    max_length::Cdouble
    max_steps::Int64
    terminal_speed::Cdouble
    tolerance::Cdouble
    reserved::NTuple{4,Int64}
end

struct _CTransferOperatorOpts
    mode::Int32
    transpose::Int32
    tolerance::Cdouble
    fallback_nearest::Int32
    reserved0::Int32
    reserved::NTuple{3,Int64}
end

struct _CSpectralDescriptorsOpts
    kind::Int32
    scale_invariant::Int32
    num_modes::Int64
    num_scales::Int64
    reuse_eigenmodes::Int32
    intrinsic_delaunay::Int32
    wks_variance::Cdouble
    tolerance::Cdouble
    max_iterations::Int64
    output::Cstring
    reserved::NTuple{4,Int64}
end

struct _CDenoiseSurfaceOpts
    method::Int32
    fix_boundary::Int32
    normal_iterations::Int64
    vertex_iterations::Int64
    sigma_spatial::Cdouble
    sigma_normal::Cdouble
    guard_foldover::Int32
    reserved0::Int32
    region::Cstring
    reserved::NTuple{4,Int64}
end

struct _CSkeletonOpts
    max_iterations::Int64
    contraction_weight::Cdouble
    attraction_weight::Cdouble
    volume_tolerance::Cdouble
    merge_tolerance::Cdouble
    recenter::Int32
    reserved0::Int32
    reserved::NTuple{4,Int64}
end

struct _CShortestPathOpts
    source::Int64
    target::Int64
    has_source_point::Int32
    has_target_point::Int32
    source_point::NTuple{3,Cdouble}
    target_point::NTuple{3,Cdouble}
    method::Int32
    reserved0::Int32
    time_factor::Cdouble
    reserved::NTuple{3,Int64}
end

struct _CDeformFfdOpts
    grid_dims::NTuple{3,Int64}
    degrees::NTuple{3,Int64}
    displacements::Ptr{Cdouble}
    num_displacements::Int64
    has_bounds::Int32
    reserved0::Int32
    box_min::NTuple{3,Cdouble}
    box_max::NTuple{3,Cdouble}
    region::Cstring
    reserved::NTuple{2,Int64}
end

struct _CDeformRbfOpts
    control_points::Ptr{Cdouble}
    displacements::Ptr{Cdouble}
    num_control_points::Int64
    kernel::Int32
    polynomial::Int32
    radius::Cdouble
    regularization::Cdouble
    region::Cstring
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deform_arap_opts`."""
struct _CDeformArapOpts
    fixed_region::Cstring
    fixed_points::Ptr{Int64}
    num_fixed::Int64
    handle_points::Ptr{Int64}
    handle_positions::Ptr{Cdouble}
    num_handles::Int64
    handle_array::Cstring
    max_iterations::Int64
    tolerance::Cdouble
    spokes_and_rims::Int32
    reserved_pad::Int32
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deform_arap_report`."""
struct _CDeformArapReport
    num_nodes_moved::Int64
    max_displacement::Cdouble
    num_inverted::Int64
    num_handles::Int64
    num_fixed::Int64
    num_free::Int64
    iterations::Int64
    converged::Int32
    reserved_pad::Int32
    energy::Cdouble
    reserved::NTuple{4,Int64}
end

"""Mirror of C `mio_deform_cage_opts`."""
struct _CDeformCageOpts
    coordinates::Int32
    reserved_pad::Int32
    reserved::NTuple{3,Int64}
end

"""Mirror of C `mio_deform_cage_report`."""
struct _CDeformCageReport
    num_nodes_moved::Int64
    max_displacement::Cdouble
    num_inverted::Int64
    num_outside::Int64
    reserved::NTuple{4,Int64}
end

struct _CCriticalPointsOpts
    array::Cstring
    tolerance::Cdouble
    max_iterations::Int64
    merge_tolerance::Cdouble
    seed_subdivisions::Int64
    reserved::NTuple{4,Int64}
end

function _check_abi_layout()
    sizeof(_CReadOpts) == 80 ||
        error("meshio++: mio_read_opts layout mismatch ($(sizeof(_CReadOpts)) bytes)")
    sizeof(_CCadReadOpts) == 64 ||
        error("meshio++: mio_cad_read_opts layout mismatch ($(sizeof(_CCadReadOpts)) bytes)")
    sizeof(_CStatsReport) == 144 ||
        error("meshio++: mio_stats_report layout mismatch ($(sizeof(_CStatsReport)) bytes)")
    sizeof(_CRegionInfo) == 32 ||
        error("meshio++: mio_region_info layout mismatch ($(sizeof(_CRegionInfo)) bytes)")
    sizeof(_CRefineOpts) == 112 ||
        error("meshio++: mio_refine_opts layout mismatch ($(sizeof(_CRefineOpts)) bytes)")
    sizeof(_CTessellateOpts) == 72 ||
        error("meshio++: mio_tessellate_opts layout mismatch ($(sizeof(_CTessellateOpts)) bytes)")
    sizeof(_CTessellateReport) == 112 ||
        error("meshio++: mio_tessellate_report layout mismatch " *
              "($(sizeof(_CTessellateReport)) bytes)")
    sizeof(_CSmoothOpts) == 104 ||
        error("meshio++: mio_smooth_opts layout mismatch ($(sizeof(_CSmoothOpts)) bytes)")
    sizeof(_CDecimateOpts) == 96 ||
        error("meshio++: mio_decimate_opts layout mismatch ($(sizeof(_CDecimateOpts)) bytes)")
    sizeof(_CDecimateVolumeOpts) == 96 ||
        error("meshio++: mio_decimate_volume_opts layout mismatch " *
              "($(sizeof(_CDecimateVolumeOpts)) bytes)")
    sizeof(_CCellBlockInfo) == 88 ||
        error("meshio++: mio_cell_block_info layout mismatch ($(sizeof(_CCellBlockInfo)) bytes)")
    sizeof(_CPolyConnShape) == 64 ||
        error("meshio++: mio_poly_conn_shape layout mismatch ($(sizeof(_CPolyConnShape)) bytes)")
    sizeof(_CSurfaceQuality) == 72 ||
        error("meshio++: mio_surface_quality layout mismatch ($(sizeof(_CSurfaceQuality)) bytes)")
    sizeof(_CSdfOpts) == 104 ||
        error("meshio++: mio_sdf_opts layout mismatch ($(sizeof(_CSdfOpts)) bytes)")
    sizeof(_CVoxelOpts) == 112 ||
        error("meshio++: mio_voxel_opts layout mismatch ($(sizeof(_CVoxelOpts)) bytes)")
    sizeof(_CGenOpts) == 160 ||
        error("meshio++: mio_gen_opts layout mismatch ($(sizeof(_CGenOpts)) bytes)")
    sizeof(_COctreeOpts) == 176 ||
        error("meshio++: mio_octree_opts layout mismatch ($(sizeof(_COctreeOpts)) bytes)")
    sizeof(_COctreeReport) == 96 ||
        error("meshio++: mio_octree_report layout mismatch ($(sizeof(_COctreeReport)) bytes)")
    sizeof(_COctreeMeshOpts) == 304 ||
        error("meshio++: mio_octree_mesh_opts layout mismatch " *
              "($(sizeof(_COctreeMeshOpts)) bytes)")
    sizeof(_CAdaptVolumeOpts) == 216 ||
        error("meshio++: mio_adapt_volume_opts layout mismatch " *
              "($(sizeof(_CAdaptVolumeOpts)) bytes)")
    sizeof(_CAdaptVolumeReport) == 320 ||
        error("meshio++: mio_adapt_volume_report layout mismatch " *
              "($(sizeof(_CAdaptVolumeReport)) bytes)")
    sizeof(_CAdaptSurfaceOpts) == 208 ||
        error("meshio++: mio_adapt_surface_opts layout mismatch ($(sizeof(_CAdaptSurfaceOpts)) bytes)")
    sizeof(_CAdaptSurfaceReport) == 352 ||
        error("meshio++: mio_adapt_surface_report layout mismatch ($(sizeof(_CAdaptSurfaceReport)) bytes)")
    sizeof(_CDelaunay2dOpts) == 72 ||
        error("meshio++: mio_delaunay_2d_opts layout mismatch ($(sizeof(_CDelaunay2dOpts)) bytes)")
    sizeof(_CDelaunay2dReport) == 128 ||
        error("meshio++: mio_delaunay_2d_report layout mismatch ($(sizeof(_CDelaunay2dReport)) bytes)")
    sizeof(_CDelaunay3dReport) == 128 ||
        error("meshio++: mio_delaunay_3d_report layout mismatch ($(sizeof(_CDelaunay3dReport)) bytes)")
    sizeof(_COctreeMeshReport) == 440 ||
        error("meshio++: mio_octree_mesh_report layout mismatch " *
              "($(sizeof(_COctreeMeshReport)) bytes)")
    sizeof(_CComputeSdfOpts) == 232 ||
        error("meshio++: mio_compute_sdf_opts layout mismatch " *
              "($(sizeof(_CComputeSdfOpts)) bytes)")
    sizeof(_CCurvatureOpts) == 80 ||
        error("meshio++: mio_curvature_opts layout mismatch ($(sizeof(_CCurvatureOpts)) bytes)")
    sizeof(_CCurvatureReport) == 136 ||
        error("meshio++: mio_curvature_report layout mismatch ($(sizeof(_CCurvatureReport)) bytes)")
    sizeof(_CNormalsOpts) == 88 ||
        error("meshio++: mio_normals_opts layout mismatch ($(sizeof(_CNormalsOpts)) bytes)")
    sizeof(_CNormalsReport) == 144 ||
        error("meshio++: mio_normals_report layout mismatch ($(sizeof(_CNormalsReport)) bytes)")
    sizeof(_CFeatureEdgesOpts) == 80 ||
        error("meshio++: mio_feature_edges_opts layout mismatch " *
              "($(sizeof(_CFeatureEdgesOpts)) bytes)")
    sizeof(_CFeatureEdgesReport) == 64 ||
        error("meshio++: mio_feature_edges_report layout mismatch " *
              "($(sizeof(_CFeatureEdgesReport)) bytes)")
    sizeof(_CSegmentOpts) == 96 ||
        error("meshio++: mio_segment_opts layout mismatch ($(sizeof(_CSegmentOpts)) bytes)")
    sizeof(_CSegmentReport) == 64 ||
        error("meshio++: mio_segment_report layout mismatch ($(sizeof(_CSegmentReport)) bytes)")
    sizeof(_COptimizeVolumeOpts) == 96 ||
        error("meshio++: mio_optimize_volume_opts layout mismatch " *
              "($(sizeof(_COptimizeVolumeOpts)) bytes)")
    sizeof(_COptimizeVolumeReport) == 128 ||
        error("meshio++: mio_optimize_volume_report layout mismatch " *
              "($(sizeof(_COptimizeVolumeReport)) bytes)")
    sizeof(_CSelectOpts) == 328 ||
        error("meshio++: mio_select_opts layout mismatch ($(sizeof(_CSelectOpts)) bytes)")
    sizeof(_CSelectReport) == 64 ||
        error("meshio++: mio_select_report layout mismatch ($(sizeof(_CSelectReport)) bytes)")
    sizeof(_CFitPrimitivesOpts) == 88 ||
        error("meshio++: mio_fit_primitives_opts layout mismatch " *
              "($(sizeof(_CFitPrimitivesOpts)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CFitPrimitivesExOpts) == 192 &&
                                 fieldoffset(_CFitPrimitivesExOpts, 8) == 136)) ||
        error("meshio++: mio_fit_primitives_ex_opts layout mismatch")
    sizeof(_CFitPrimitivesReport) == 96 ||
        error("meshio++: mio_fit_primitives_report layout mismatch " *
              "($(sizeof(_CFitPrimitivesReport)) bytes)")
    sizeof(_CIgaOpts) == 96 ||
        error("meshio++: mio_iga_opts layout mismatch ($(sizeof(_CIgaOpts)) bytes)")
    sizeof(_CIgaRemoveOpts) == 72 ||
        error("meshio++: mio_iga_remove_opts layout mismatch ($(sizeof(_CIgaRemoveOpts)) bytes)")
    sizeof(_CMeshCadSurfaceOpts) == 104 ||
        error("meshio++: mio_mesh_cad_surface_opts layout mismatch " *
              "($(sizeof(_CMeshCadSurfaceOpts)) bytes)")
    sizeof(_CMeshCadSurfaceReport) == 200 ||
        error("meshio++: mio_mesh_cad_surface_report layout mismatch " *
              "($(sizeof(_CMeshCadSurfaceReport)) bytes)")
    sizeof(_CMeshCadCorner) == 120 ||
        error("meshio++: mio_mesh_cad_corner layout mismatch " *
              "($(sizeof(_CMeshCadCorner)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CMeshCadSurfaceOptsEx) == 136 &&
                                 fieldoffset(_CMeshCadSurfaceOptsEx, 11) == 72 &&
                                 fieldoffset(_CMeshCadSurfaceOptsEx, 16) == 96 &&
                                 fieldoffset(_CMeshCadSurfaceOptsEx, 19) == 120)) ||
        error("meshio++: mio_mesh_cad_surface_opts_ex layout mismatch " *
              "($(sizeof(_CMeshCadSurfaceOptsEx)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CProjectToCadOpts) == 64 &&
                                 fieldoffset(_CProjectToCadOpts, 4) == 24)) ||
        error("meshio++: mio_project_to_cad_opts layout mismatch " *
              "($(sizeof(_CProjectToCadOpts)) bytes)")
    (sizeof(_CProjectToCadReport) == 96 && fieldoffset(_CProjectToCadReport, 8) == 56 &&
     fieldoffset(_CProjectToCadReport, 9) == 64) ||
        error("meshio++: mio_project_to_cad_report layout mismatch " *
              "($(sizeof(_CProjectToCadReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CErrorSizeOpts) == 80 &&
                                 fieldoffset(_CErrorSizeOpts, 6) == 40 &&
                                 fieldoffset(_CErrorSizeOpts, 9) == 56)) ||
        error("meshio++: mio_error_size_opts layout mismatch " *
              "($(sizeof(_CErrorSizeOpts)) bytes)")
    (sizeof(_CErrorSizeReport) == 64 && fieldoffset(_CErrorSizeReport, 5) == 32) ||
        error("meshio++: mio_error_size_report layout mismatch " *
              "($(sizeof(_CErrorSizeReport)) bytes)")
    (sizeof(_CConformityOpts) == 48 && fieldoffset(_CConformityOpts, 4) == 16) ||
        error("meshio++: mio_conformity_opts layout mismatch " *
              "($(sizeof(_CConformityOpts)) bytes)")
    (sizeof(_CConformityReport) == 104 && fieldoffset(_CConformityReport, 8) == 56 &&
     fieldoffset(_CConformityReport, 10) == 64) ||
        error("meshio++: mio_conformity_report layout mismatch " *
              "($(sizeof(_CConformityReport)) bytes)")
    (sizeof(_CCheckTetrahedraOpts) == 40 && fieldoffset(_CCheckTetrahedraOpts, 2) == 8) ||
        error("meshio++: mio_check_tetrahedra_opts layout mismatch " *
              "($(sizeof(_CCheckTetrahedraOpts)) bytes)")
    (sizeof(_CCheckTetrahedraReport) == 96 && fieldoffset(_CCheckTetrahedraReport, 5) == 32 &&
     fieldoffset(_CCheckTetrahedraReport, 7) == 48 &&
     fieldoffset(_CCheckTetrahedraReport, 9) == 56) ||
        error("meshio++: mio_check_tetrahedra_report layout mismatch " *
              "($(sizeof(_CCheckTetrahedraReport)) bytes)")
    (sizeof(_CSplitNonManifoldOpts) == 48 && fieldoffset(_CSplitNonManifoldOpts, 5) == 16) ||
        error("meshio++: mio_split_non_manifold_opts layout mismatch ($(sizeof(_CSplitNonManifoldOpts)) bytes)")
    (sizeof(_CFillHolesOpts) == 104 && fieldoffset(_CFillHolesOpts, 12) == 72) ||
        error("meshio++: mio_fill_holes_opts layout mismatch ($(sizeof(_CFillHolesOpts)) bytes)")
    (sizeof(_CFixCellOrientationOpts) == 48 && fieldoffset(_CFixCellOrientationOpts, 3) == 16) ||
        error("meshio++: mio_fix_cell_orientation_opts layout mismatch ($(sizeof(_CFixCellOrientationOpts)) bytes)")
    (sizeof(_CStitchOpts) == 56 && fieldoffset(_CStitchOpts, 6) == 24) ||
        error("meshio++: mio_stitch_opts layout mismatch ($(sizeof(_CStitchOpts)) bytes)")
    (sizeof(_CRemoveDegenerateFacesOpts) == 72 && fieldoffset(_CRemoveDegenerateFacesOpts, 8) == 40) ||
        error("meshio++: mio_remove_degenerate_faces_opts layout mismatch ($(sizeof(_CRemoveDegenerateFacesOpts)) bytes)")
    (sizeof(_CResolveSelfIntersectionsOpts) == 72 && fieldoffset(_CResolveSelfIntersectionsOpts, 8) == 40) ||
        error("meshio++: mio_resolve_self_intersections_opts layout mismatch ($(sizeof(_CResolveSelfIntersectionsOpts)) bytes)")
    (sizeof(_CWrapOpts) == 128 && fieldoffset(_CWrapOpts, 16) == 96) ||
        error("meshio++: mio_wrap_opts layout mismatch ($(sizeof(_CWrapOpts)) bytes)")
    (sizeof(_CRepairLadderOpts) == 192 && fieldoffset(_CRepairLadderOpts, 26) == 160) ||
        error("meshio++: mio_repair_ladder_opts layout mismatch ($(sizeof(_CRepairLadderOpts)) bytes)")
    (sizeof(_CCleanOpts) == 80 && sizeof(_CCleanReport) == 64) ||
        error("meshio++: mio_clean_ex layout mismatch")
    (sizeof(_CDiagnoseOpts) == 64 && fieldoffset(_CDiagnoseOpts, 4) == 24 &&
     fieldoffset(_CDiagnoseOpts, 5) == 32 && fieldoffset(_CDiagnoseOpts, 9) == 48) ||
        error("meshio++: mio_diagnose_opts layout mismatch ($(sizeof(_CDiagnoseOpts)) bytes)")
    (sizeof(_CBoundaryLayerOpts) == 64 && fieldoffset(_CBoundaryLayerOpts, 4) == 24 &&
     fieldoffset(_CBoundaryLayerOpts, 8) == 40 && fieldoffset(_CBoundaryLayerOpts, 12) == 56) ||
        error("meshio++: mio_boundary_layer_opts layout mismatch " *
              "($(sizeof(_CBoundaryLayerOpts)) bytes)")
    (sizeof(_CBoundaryLayerReport) == 128 && fieldoffset(_CBoundaryLayerReport, 12) == 88 &&
     fieldoffset(_CBoundaryLayerReport, 14) == 96 &&
     fieldoffset(_CBoundaryLayerReport, 16) == 112) ||
        error("meshio++: mio_boundary_layer_report layout mismatch " *
              "($(sizeof(_CBoundaryLayerReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CExtrudeOpts) == 96 &&
                                 fieldoffset(_CExtrudeOpts, 3) == 32 &&
                                 fieldoffset(_CExtrudeOpts, 6) == 56 &&
                                 fieldoffset(_CExtrudeOpts, 8) == 64)) ||
        error("meshio++: mio_extrude_opts layout mismatch ($(sizeof(_CExtrudeOpts)) bytes)")
    (sizeof(_CRevolveOpts) == 112 && fieldoffset(_CRevolveOpts, 3) == 48 &&
     fieldoffset(_CRevolveOpts, 6) == 72 && fieldoffset(_CRevolveOpts, 8) == 80) ||
        error("meshio++: mio_revolve_opts layout mismatch ($(sizeof(_CRevolveOpts)) bytes)")
    (sizeof(_CSweepReport) == 128 && fieldoffset(_CSweepReport, 11) == 80 &&
     fieldoffset(_CSweepReport, 12) == 88 && fieldoffset(_CSweepReport, 14) == 96) ||
        error("meshio++: mio_sweep_report layout mismatch ($(sizeof(_CSweepReport)) bytes)")
    (sizeof(_CMirrorOpts) == 104 && fieldoffset(_CMirrorOpts, 4) == 56 &&
     fieldoffset(_CMirrorOpts, 8) == 72) ||
        error("meshio++: mio_mirror_opts layout mismatch ($(sizeof(_CMirrorOpts)) bytes)")
    (sizeof(_CMirrorReport) == 72 && fieldoffset(_CMirrorReport, 5) == 32) ||
        error("meshio++: mio_mirror_report layout mismatch ($(sizeof(_CMirrorReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CFindIntersectionsOpts) == 64 &&
                                 fieldoffset(_CFindIntersectionsOpts, 6) == 32)) ||
        error("meshio++: mio_find_intersections_opts layout mismatch " *
              "($(sizeof(_CFindIntersectionsOpts)) bytes)")
    (sizeof(_CFindIntersectionsReport) == 96 && fieldoffset(_CFindIntersectionsReport, 9) == 56) ||
        error("meshio++: mio_find_intersections_report layout mismatch " *
              "($(sizeof(_CFindIntersectionsReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CThicknessOpts) == 72 &&
                                 fieldoffset(_CThicknessOpts, 7) == 40 &&
                                 fieldoffset(_CThicknessOpts, 11) == 64)) ||
        error("meshio++: mio_thickness_opts layout mismatch ($(sizeof(_CThicknessOpts)) bytes)")
    (sizeof(_CThicknessReport) == 144 && fieldoffset(_CThicknessReport, 13) == 104 &&
     fieldoffset(_CThicknessReport, 14) == 112) ||
        error("meshio++: mio_thickness_report layout mismatch ($(sizeof(_CThicknessReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CDeviationOpts) == 88 &&
                                 fieldoffset(_CDeviationOpts, 9) == 56)) ||
        error("meshio++: mio_deviation_opts layout mismatch ($(sizeof(_CDeviationOpts)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || sizeof(_CDeviationRegionsOpts) == 64) ||
        error("meshio++: mio_deviation_regions_opts layout mismatch")
    (sizeof(_CDeviationRegionsReport) == 72 && sizeof(_CDeviationRegionInfo) == 136 &&
     fieldoffset(_CDeviationRegionInfo, 8) == 72) ||
        error("meshio++: mio_deviation_regions report layout mismatch")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CExaggerateOpts) == 64 && sizeof(_CColorizeOpts) == 96 &&
                                 fieldoffset(_CColorizeOpts, 8) == 56)) ||
        error("meshio++: mio_exaggerate_opts / mio_colorize_opts layout mismatch")
    (sizeof(_CExaggerateReport) == 64 && sizeof(_CColorizeReport) == 56) ||
        error("meshio++: mio_exaggerate_report / mio_colorize_report layout mismatch")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CBakeTextureOpts) == 96 && sizeof(_CBakeTextureReport) == 56)) ||
        error("meshio++: mio_bake_texture_opts / mio_bake_texture_report layout mismatch")
    (sizeof(_CDeviationReport) == 176 && fieldoffset(_CDeviationReport, 14) == 136) ||
        error("meshio++: mio_deviation_report layout mismatch ($(sizeof(_CDeviationReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CTetrahedralizeOpts) == 80 &&
                                 fieldoffset(_CTetrahedralizeOpts, 5) == 32 &&
                                 fieldoffset(_CTetrahedralizeOpts, 8) == 48 &&
                                 fieldoffset(_CTetrahedralizeOpts, 9) == 56 &&
                                 fieldoffset(_CTetrahedralizeOpts, 11) == 64)) ||
        error("meshio++: mio_tetrahedralize_opts layout mismatch " *
              "($(sizeof(_CTetrahedralizeOpts)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CRemeshQuadsOpts) == 80 &&
                                 fieldoffset(_CRemeshQuadsOpts, 8) == 40 &&
                                 sizeof(_CRemeshQuadsReport) == 88 &&
                                 fieldoffset(_CRemeshQuadsReport, 7) == 48)) ||
        error("meshio++: mio_remesh_quads layout mismatch ($(sizeof(_CRemeshQuadsOpts)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CCutOpts) == 104 && fieldoffset(_CCutOpts, 7) == 48 &&
                                 sizeof(_CCutReport) == 104 &&
                                 fieldoffset(_CCutReport, 10) == 64)) ||
        error("meshio++: mio_cut_opts layout mismatch ($(sizeof(_CCutOpts)) bytes)")
    (sizeof(_CTetrahedralizeReport) == 128 && fieldoffset(_CTetrahedralizeReport, 10) == 72 &&
     fieldoffset(_CTetrahedralizeReport, 12) == 80 &&
     fieldoffset(_CTetrahedralizeReport, 13) == 88 &&
     fieldoffset(_CTetrahedralizeReport, 16) == 104) ||
        error("meshio++: mio_tetrahedralize_report layout mismatch " *
              "($(sizeof(_CTetrahedralizeReport)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CMmgLocal) == 32 && sizeof(_CMmgParams) == 168 &&
                                 fieldoffset(_CMmgParams, 15) == 80 &&
                                 sizeof(_CAdaptOpts) == 224 &&
                                 fieldoffset(_CAdaptOpts, 2) == 168)) ||
        error("meshio++: mio_adapt_opts layout mismatch ($(sizeof(_CAdaptOpts)) bytes)")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CMmgMaterial) == 32 &&
                                 sizeof(_CDiscretizeLevelsetOpts) == 240 &&
                                 fieldoffset(_CDiscretizeLevelsetOpts, 5) == 192 &&
                                 sizeof(_CMeshDomainOpts) == 232 &&
                                 fieldoffset(_CMeshDomainOpts, 4) == 184)) ||
        error("meshio++: mio_discretize_levelset_opts/mio_mesh_domain_opts layout mismatch")
    (sizeof(Ptr{Cvoid}) != 8 || (sizeof(_CMoveOpts) == 232 && fieldoffset(_CMoveOpts, 5) == 192)) ||
        error("meshio++: mio_move_opts layout mismatch ($(sizeof(_CMoveOpts)) bytes)")
    (sizeof(_CMmgReport) == 192 && fieldoffset(_CMmgReport, 4) == 16) ||
        error("meshio++: mio_mmg_report layout mismatch ($(sizeof(_CMmgReport)) bytes)")
    sizeof(_CFitCadOpts) == 80 ||
        error("meshio++: mio_fit_cad_opts layout mismatch ($(sizeof(_CFitCadOpts)) bytes)")
    sizeof(_CFitCadReport) == 192 ||
        error("meshio++: mio_fit_cad_report layout mismatch ($(sizeof(_CFitCadReport)) bytes)")
    sizeof(_CFitCadReportEx) == 128 ||
        error("meshio++: mio_fit_cad_report_ex layout mismatch ($(sizeof(_CFitCadReportEx)) bytes)")
    sizeof(_CRefinePatchesOpts) == 144 ||
        error("meshio++: mio_refine_patches_opts layout mismatch " *
              "($(sizeof(_CRefinePatchesOpts)) bytes)")
    sizeof(_CRefinePatchesReport) == 192 ||
        error("meshio++: mio_refine_patches_report layout mismatch " *
              "($(sizeof(_CRefinePatchesReport)) bytes)")
    sizeof(_CFitCadOptsEx) == 280 ||
        error("meshio++: mio_fit_cad_opts_ex layout mismatch ($(sizeof(_CFitCadOptsEx)) bytes)")
    (fieldoffset(_CFitCadOptsEx, 4) == 152 && fieldoffset(_CFitCadOptsEx, 9) == 192 &&
     fieldoffset(_CFitCadOptsEx, 14) == 216) ||
        error("meshio++: mio_fit_cad_opts_ex field offsets mismatch")
    sizeof(_CFitCadReportEx2) == 176 ||
        error("meshio++: mio_fit_cad_report_ex2 layout mismatch " *
              "($(sizeof(_CFitCadReportEx2)) bytes)")
    (fieldoffset(_CFitCadReportEx2, 7) == 48 && fieldoffset(_CFitCadReportEx2, 14) == 104 &&
     fieldoffset(_CFitCadReportEx2, 15) == 112) ||
        error("meshio++: mio_fit_cad_report_ex2 field offsets mismatch")
    sizeof(_CFitCadOptsEx2) == 128 ||
        error("meshio++: mio_fit_cad_opts_ex2 layout mismatch ($(sizeof(_CFitCadOptsEx2)) bytes)")
    (fieldoffset(_CFitCadOptsEx2, 5) == 16 && fieldoffset(_CFitCadOptsEx2, 12) == 64) ||
        error("meshio++: mio_fit_cad_opts_ex2 field offsets mismatch")
    sizeof(_CFitCadReportEx3) == 184 ||
        error("meshio++: mio_fit_cad_report_ex3 layout mismatch " *
              "($(sizeof(_CFitCadReportEx3)) bytes)")
    (fieldoffset(_CFitCadReportEx3, 10) == 64 && fieldoffset(_CFitCadReportEx3, 15) == 104) ||
        error("meshio++: mio_fit_cad_report_ex3 field offsets mismatch")
    (fieldoffset(_CFitCadOptsEx2, 13) == 68 && fieldoffset(_CFitCadOptsEx2, 14) == 72 &&
     fieldoffset(_CFitCadOptsEx2, 15) == 76 && fieldoffset(_CFitCadOptsEx2, 16) == 80 &&
     fieldoffset(_CFitCadOptsEx2, 18) == 88) ||
        error("meshio++: mio_fit_cad_opts_ex2 validation field offsets mismatch")
    sizeof(_CFitCadReportEx4) == 272 ||
        error("meshio++: mio_fit_cad_report_ex4 layout mismatch " *
              "($(sizeof(_CFitCadReportEx4)) bytes)")
    fieldoffset(_CFitCadReportEx4, 15) == 96 ||
        error("meshio++: mio_fit_cad_report_ex4 field offsets mismatch")
    sizeof(_CRenderOpts) == 432 ||
        error("meshio++: mio_render_opts layout mismatch ($(sizeof(_CRenderOpts)) bytes)")
    sizeof(_CTextOpts) == 96 ||
        error("meshio++: mio_text_opts layout mismatch ($(sizeof(_CTextOpts)) bytes)")
    sizeof(_CSnapshotOpts) == 72 ||
        error("meshio++: mio_snapshot_opts layout mismatch ($(sizeof(_CSnapshotOpts)) bytes)")
    sizeof(_CHausdorffOpts) == 80 ||
        error("meshio++: mio_hausdorff_opts layout mismatch ($(sizeof(_CHausdorffOpts)) bytes)")
    sizeof(_CFilterPointsOpts) == 80 ||
        error("meshio++: mio_filter_points_opts layout mismatch " *
              "($(sizeof(_CFilterPointsOpts)) bytes)")
    sizeof(_CSubsamplePointsOpts) == 120 ||
        error("meshio++: mio_subsample_points_opts layout mismatch " *
              "($(sizeof(_CSubsamplePointsOpts)) bytes)")
    sizeof(_CSubdivideSurfaceOpts) == 64 ||
        error("meshio++: mio_subdivide_surface_opts layout mismatch " *
              "($(sizeof(_CSubdivideSurfaceOpts)) bytes)")
    sizeof(_CCastRaysOpts) == 64 ||
        error("meshio++: mio_cast_rays_opts layout mismatch ($(sizeof(_CCastRaysOpts)) bytes)")
    sizeof(_CLocatePointsOpts) == 64 ||
        error("meshio++: mio_locate_points_opts layout mismatch " *
              "($(sizeof(_CLocatePointsOpts)) bytes)")
    sizeof(_CMassPropertiesOpts) == 56 ||
        error("meshio++: mio_mass_properties_opts layout mismatch " *
              "($(sizeof(_CMassPropertiesOpts)) bytes)")
    sizeof(_CMassEntry) == 232 ||
        error("meshio++: mio_mass_entry layout mismatch ($(sizeof(_CMassEntry)) bytes)")
    sizeof(_CHausdorffReport) == 152 ||
        error("meshio++: mio_hausdorff_report layout mismatch " *
              "($(sizeof(_CHausdorffReport)) bytes)")
    sizeof(_CRegionSelector) == 48 ||
        error("meshio++: mio_region_selector layout mismatch " *
              "($(sizeof(_CRegionSelector)) bytes)")
    sizeof(_CFindInterfaceOpts) == 64 ||
        error("meshio++: mio_find_interface_opts layout mismatch " *
              "($(sizeof(_CFindInterfaceOpts)) bytes)")
    sizeof(_CContactPairsOpts) == 48 ||
        error("meshio++: mio_contact_pairs_opts layout mismatch " *
              "($(sizeof(_CContactPairsOpts)) bytes)")
    sizeof(_CSplitInterfaceOpts) == 40 ||
        error("meshio++: mio_split_interface_opts layout mismatch " *
              "($(sizeof(_CSplitInterfaceOpts)) bytes)")
    sizeof(_CPeriodicOpts) == 192 ||
        error("meshio++: mio_periodic_opts layout mismatch ($(sizeof(_CPeriodicOpts)) bytes)")
    sizeof(_CAgglomerateOpts) == 80 ||
        error("meshio++: mio_agglomerate_opts layout mismatch ($(sizeof(_CAgglomerateOpts)) bytes)")
    sizeof(_CTetToPolyOpts) == 64 ||
        error("meshio++: mio_tet_to_poly_opts layout mismatch ($(sizeof(_CTetToPolyOpts)) bytes)")
    sizeof(_CResampleOpts) == 80 ||
        error("meshio++: mio_resample_opts layout mismatch ($(sizeof(_CResampleOpts)) bytes)")
    sizeof(_CQualityGateReport) == 88 ||
        error("meshio++: mio_quality_gate_report layout mismatch " *
              "($(sizeof(_CQualityGateReport)) bytes)")
    sizeof(_CRepairOpts) == 80 ||
        error("meshio++: mio_repair_opts layout mismatch ($(sizeof(_CRepairOpts)) bytes)")
    sizeof(_CRepairReport) == 272 ||
        error("meshio++: mio_repair_report layout mismatch ($(sizeof(_CRepairReport)) bytes)")
    sizeof(_CShrinkwrapOpts) == 96 ||
        error("meshio++: mio_shrinkwrap_opts layout mismatch ($(sizeof(_CShrinkwrapOpts)) bytes)")
    sizeof(_CShrinkwrapReport) == 136 ||
        error("meshio++: mio_shrinkwrap_report layout mismatch ($(sizeof(_CShrinkwrapReport)) bytes)")
    sizeof(_CErrorMetricOpts) == 112 ||
        error("meshio++: mio_error_metric_opts layout mismatch ($(sizeof(_CErrorMetricOpts)) bytes)")
    sizeof(_CErrorMetricReport) == 80 ||
        error("meshio++: mio_error_metric_report layout mismatch ($(sizeof(_CErrorMetricReport)) bytes)")
    sizeof(_CCheckCurvedJacobianOpts) == 48 ||
        error("meshio++: mio_check_curved_jacobian_opts layout mismatch ($(sizeof(_CCheckCurvedJacobianOpts)) bytes)")
    sizeof(_CCheckCurvedJacobianReport) == 112 ||
        error("meshio++: mio_check_curved_jacobian_report layout mismatch ($(sizeof(_CCheckCurvedJacobianReport)) bytes)")
    sizeof(Ptr{Cvoid}) != 8 || sizeof(_CUntangleCurvedOpts) == 80 ||
        error("meshio++: mio_untangle_curved_opts layout mismatch ($(sizeof(_CUntangleCurvedOpts)) bytes)")
    sizeof(_CUntangleCurvedReport) == 112 ||
        error("meshio++: mio_untangle_curved_report layout mismatch ($(sizeof(_CUntangleCurvedReport)) bytes)")
    sizeof(Ptr{Cvoid}) != 8 || sizeof(_CSweepPathOpts) == 136 ||
        error("meshio++: mio_sweep_path_opts layout mismatch ($(sizeof(_CSweepPathOpts)) bytes)")
    sizeof(_CSweepPathReport) == 128 ||
        error("meshio++: mio_sweep_path_report layout mismatch ($(sizeof(_CSweepPathReport)) bytes)")
    sizeof(Ptr{Cvoid}) != 8 || sizeof(_CLoftOpts) == 72 ||
        error("meshio++: mio_loft_opts layout mismatch ($(sizeof(_CLoftOpts)) bytes)")
    sizeof(_CLoftReport) == 120 ||
        error("meshio++: mio_loft_report layout mismatch ($(sizeof(_CLoftReport)) bytes)")
    sizeof(Ptr{Cvoid}) != 8 || sizeof(_CSweepHexOpts) == 80 ||
        error("meshio++: mio_sweep_hex_opts layout mismatch ($(sizeof(_CSweepHexOpts)) bytes)")
    sizeof(_CSweepHexReport) == 112 ||
        error("meshio++: mio_sweep_hex_report layout mismatch ($(sizeof(_CSweepHexReport)) bytes)")
    sizeof(_CCleanQuadsOpts) == 80 ||
        error("meshio++: mio_clean_quads_opts layout mismatch ($(sizeof(_CCleanQuadsOpts)) bytes)")
    sizeof(_CCleanQuadsReport) == 144 ||
        error("meshio++: mio_clean_quads_report layout mismatch ($(sizeof(_CCleanQuadsReport)) bytes)")
    sizeof(Ptr{Cvoid}) != 8 || sizeof(_CPillowHexOpts) == 72 ||
        error("meshio++: mio_pillow_hex_opts layout mismatch ($(sizeof(_CPillowHexOpts)) bytes)")
    sizeof(_CPillowHexReport) == 96 ||
        error("meshio++: mio_pillow_hex_report layout mismatch ($(sizeof(_CPillowHexReport)) bytes)")
    sizeof(_CVortexCriteriaOpts) == 120 ||
        error("meshio++: mio_vortex_criteria_opts layout mismatch ($(sizeof(_CVortexCriteriaOpts)) bytes)")
    sizeof(_CVortexCriteriaReport) == 112 ||
        error("meshio++: mio_vortex_criteria_report layout mismatch ($(sizeof(_CVortexCriteriaReport)) bytes)")
    sizeof(_CVectorFieldTopologyOpts) == 120 ||
        error("meshio++: mio_vector_field_topology_opts layout mismatch ($(sizeof(_CVectorFieldTopologyOpts)) bytes)")
    sizeof(_CVectorFieldTopologyReport) == 128 ||
        error("meshio++: mio_vector_field_topology_report layout mismatch ($(sizeof(_CVectorFieldTopologyReport)) bytes)")
    sizeof(_CHelmholtzHodgeOpts) == 88 ||
        error("meshio++: mio_helmholtz_hodge_opts layout mismatch ($(sizeof(_CHelmholtzHodgeOpts)) bytes)")
    sizeof(_CHelmholtzHodgeReport) == 96 ||
        error("meshio++: mio_helmholtz_hodge_report layout mismatch ($(sizeof(_CHelmholtzHodgeReport)) bytes)")
    sizeof(_CSequencePodOpts) == 120 ||
        error("meshio++: mio_sequence_pod_opts layout mismatch ($(sizeof(_CSequencePodOpts)) bytes)")
    sizeof(_CSequencePodReport) == 96 ||
        error("meshio++: mio_sequence_pod_report layout mismatch ($(sizeof(_CSequencePodReport)) bytes)")
    sizeof(_CSequenceDmdOpts) == 160 ||
        error("meshio++: mio_sequence_dmd_opts layout mismatch ($(sizeof(_CSequenceDmdOpts)) bytes)")
    sizeof(_CSequenceDmdReport) == 96 ||
        error("meshio++: mio_sequence_dmd_report layout mismatch ($(sizeof(_CSequenceDmdReport)) bytes)")
    sizeof(_CMortarInterfaceOpts) == 104 ||
        error("meshio++: mio_mortar_interface_opts layout mismatch ($(sizeof(_CMortarInterfaceOpts)) bytes)")
    sizeof(_CMortarInterfaceReport) == 144 ||
        error("meshio++: mio_mortar_interface_report layout mismatch ($(sizeof(_CMortarInterfaceReport)) bytes)")
    sizeof(_CDecOperatorsOpts) == 64 ||
        error("meshio++: mio_dec_operators_opts layout mismatch ($(sizeof(_CDecOperatorsOpts)) bytes)")
    sizeof(_CMetricOpts) == 104 ||
        error("meshio++: mio_metric_opts layout mismatch ($(sizeof(_CMetricOpts)) bytes)")
    sizeof(_CMetricReport) == 64 ||
        error("meshio++: mio_metric_report layout mismatch ($(sizeof(_CMetricReport)) bytes)")
    sizeof(_CUntangleOpts) == 72 ||
        error("meshio++: mio_untangle_opts layout mismatch ($(sizeof(_CUntangleOpts)) bytes)")
    sizeof(_CUntangleReport) == 80 ||
        error("meshio++: mio_untangle_report layout mismatch ($(sizeof(_CUntangleReport)) bytes)")
    sizeof(_CMorphOpts) == 104 ||
        error("meshio++: mio_morph_opts layout mismatch ($(sizeof(_CMorphOpts)) bytes)")
    sizeof(_CMorphReport) == 80 ||
        error("meshio++: mio_morph_report layout mismatch ($(sizeof(_CMorphReport)) bytes)")
    sizeof(_CEigenmodeOpts) == 56 ||
        error("meshio++: mio_eigenmode_opts layout mismatch ($(sizeof(_CEigenmodeOpts)) bytes)")
    sizeof(_CEigenmodeReport) == 64 ||
        error("meshio++: mio_eigenmode_report layout mismatch ($(sizeof(_CEigenmodeReport)) bytes)")
    sizeof(_CRegistrationOpts) == 192 ||
        error("meshio++: mio_registration_opts layout mismatch ($(sizeof(_CRegistrationOpts)) bytes)")
    sizeof(_CRegistrationReport) == 200 ||
        error("meshio++: mio_registration_report layout mismatch ($(sizeof(_CRegistrationReport)) bytes)")
    (sizeof(_CRegistrationExOpts) == 264 && fieldoffset(_CRegistrationExOpts, 6) == 216) ||
        error("meshio++: mio_registration_ex_opts layout mismatch ($(sizeof(_CRegistrationExOpts)) bytes)")
    (sizeof(_CFitCurvesOpts) == 88 && sizeof(_CFitCurvesReport) == 96 &&
     sizeof(_CSketchPiece) == 104 && fieldoffset(_CSketchPiece, 9) == 80) ||
        error("meshio++: mio_fit_curves layout mismatch")
    (sizeof(_CSilhouetteOpts) == 104 && fieldoffset(_CSilhouetteOpts, 8) == 64 &&
     sizeof(_CSilhouetteReport) == 104) ||
        error("meshio++: mio_silhouette layout mismatch")
    sizeof(_CStepElementsReport) == 88 || error("meshio++: mio_step_elements_report layout mismatch")
    (sizeof(_CTileOpts) == 96 && fieldoffset(_CTileOpts, 11) == 64 &&
     sizeof(_CTileReport) == 112) || error("meshio++: mio_tile layout mismatch")
    sizeof(_CMeasureReport) == 80 || error("meshio++: mio_measure_report layout mismatch")
    (sizeof(_CRemoveIslandsOpts) == 64 && sizeof(_CRemoveIslandsReport) == 64) ||
        error("meshio++: mio_remove_islands layout mismatch")
    sizeof(_CClipReport) == 72 || error("meshio++: mio_clip_report layout mismatch")
    sizeof(_COffsetReport) == 64 || error("meshio++: mio_offset_report layout mismatch")
    sizeof(_CConstrainPrimitivesOpts) == 96 || error("meshio++: mio_constrain_primitives_opts layout mismatch")
    sizeof(_CProfileFeature) == 96 || error("meshio++: mio_profile_feature layout mismatch")
    sizeof(_CProfileSolidReport) == 64 || error("meshio++: mio_profile_solid_report layout mismatch")
    sizeof(_CConstrainPrimitivesReport) == 64 || error("meshio++: mio_constrain_primitives_report layout mismatch")
    sizeof(_CRecognizeHolesOpts) == 64 || error("meshio++: mio_recognize_holes_opts layout mismatch")
    sizeof(_CRecognizeHolesReport) == 64 || error("meshio++: mio_recognize_holes_report layout mismatch")
    sizeof(_CHole) == 160 || error("meshio++: mio_hole layout mismatch")
    sizeof(_CHolePattern) == 256 || error("meshio++: mio_hole_pattern layout mismatch")
    sizeof(_CFaceSupportOpts) == 64 || error("meshio++: mio_face_support_opts layout mismatch")
    sizeof(_CFaceSupportReport) == 64 || error("meshio++: mio_face_support_report layout mismatch")
    sizeof(_CFitCadIterateOpts) == 112 || error("meshio++: mio_fit_cad_iterate_opts layout mismatch")
    sizeof(_CFitCadIterateReport) == 96 || error("meshio++: mio_fit_cad_iterate_report layout mismatch")
    sizeof(_CSymmetryPlaneOpts) == 112 ||
        error("meshio++: mio_symmetry_plane_opts layout mismatch ($(sizeof(_CSymmetryPlaneOpts)) bytes)")
    sizeof(_CSymmetryPlaneReport) == 128 ||
        error("meshio++: mio_symmetry_plane_report layout mismatch ($(sizeof(_CSymmetryPlaneReport)) bytes)")
    sizeof(_CAutoAlignOpts) == 64 ||
        error("meshio++: mio_auto_align_opts layout mismatch ($(sizeof(_CAutoAlignOpts)) bytes)")
    (sizeof(_CAutoAlignReport) == 256 && fieldoffset(_CAutoAlignReport, 4) == 136) ||
        error("meshio++: mio_auto_align_report layout mismatch ($(sizeof(_CAutoAlignReport)) bytes)")
    sizeof(_CPointNormalsOpts) == 72 ||
        error("meshio++: mio_point_normals_opts layout mismatch ($(sizeof(_CPointNormalsOpts)) bytes)")
    sizeof(_CReconstructSurfaceOpts) == 96 ||
        error("meshio++: mio_reconstruct_surface_opts layout mismatch ($(sizeof(_CReconstructSurfaceOpts)) bytes)")
    sizeof(_CReconstructSurfaceReport) == 104 ||
        error("meshio++: mio_reconstruct_surface_report layout mismatch ($(sizeof(_CReconstructSurfaceReport)) bytes)")
    sizeof(_CHullReport) == 80 ||
        error("meshio++: mio_hull_report layout mismatch ($(sizeof(_CHullReport)) bytes)")
    sizeof(_CCoordinateOpts) == 136 ||
        error("meshio++: mio_coordinate_opts layout mismatch ($(sizeof(_CCoordinateOpts)) bytes)")
    sizeof(_CGeodesicOpts) == 96 ||
        error("meshio++: mio_geodesic_opts layout mismatch ($(sizeof(_CGeodesicOpts)) bytes)")
    sizeof(_CGeodesicReport) == 96 ||
        error("meshio++: mio_geodesic_report layout mismatch ($(sizeof(_CGeodesicReport)) bytes)")
    sizeof(_CParameterizeOpts) == 64 ||
        error("meshio++: mio_parameterize_opts layout mismatch ($(sizeof(_CParameterizeOpts)) bytes)")
    sizeof(_CParameterizeReport) == 64 ||
        error("meshio++: mio_parameterize_report layout mismatch ($(sizeof(_CParameterizeReport)) bytes)")
    sizeof(_CSobolevOpts) == 88 ||
        error("meshio++: mio_sobolev_opts layout mismatch ($(sizeof(_CSobolevOpts)) bytes)")
    sizeof(_CSobolevReport) == 80 ||
        error("meshio++: mio_sobolev_report layout mismatch ($(sizeof(_CSobolevReport)) bytes)")
    sizeof(_CRemeshOpts) == 120 ||
        error("meshio++: mio_remesh_opts layout mismatch ($(sizeof(_CRemeshOpts)) bytes)")
    sizeof(_CRemeshReport) == 72 ||
        error("meshio++: mio_remesh_report layout mismatch ($(sizeof(_CRemeshReport)) bytes)")
    sizeof(_CRemeshVolumeOpts) == 216 ||
        error("meshio++: mio_remesh_volume_opts layout mismatch " *
              "($(sizeof(_CRemeshVolumeOpts)) bytes)")
    sizeof(_CRemeshVolumeReport) == 136 ||
        error("meshio++: mio_remesh_volume_report layout mismatch " *
              "($(sizeof(_CRemeshVolumeReport)) bytes)")
    sizeof(_CMeshOperatorOpts) == 32 || error("meshio++: mio_mesh_operator_opts layout mismatch")
    sizeof(_CIntrinsicDelaunayOpts) == 32 || error("meshio++: mio_intrinsic_delaunay_opts layout mismatch")
    sizeof(_CIntrinsicDelaunayReport) == 112 || error("meshio++: mio_intrinsic_delaunay_report layout mismatch")
    sizeof(_CSmoothFieldOpts) == 64 || error("meshio++: mio_smooth_field_opts layout mismatch")
    sizeof(_CSmoothFieldReport) == 48 || error("meshio++: mio_smooth_field_report layout mismatch")
    sizeof(_CStreamlinesOpts) == 112 || error("meshio++: mio_streamlines_opts layout mismatch")
    sizeof(_CTransferOperatorOpts) == 48 || error("meshio++: mio_transfer_operator_opts layout mismatch")
    sizeof(_CSpectralDescriptorsOpts) == 96 || error("meshio++: mio_spectral_descriptors_opts layout mismatch")
    sizeof(_CDenoiseSurfaceOpts) == 88 || error("meshio++: mio_denoise_surface_opts layout mismatch")
    sizeof(_CSkeletonOpts) == 80 || error("meshio++: mio_skeleton_opts layout mismatch")
    sizeof(_CShortestPathOpts) == 112 || error("meshio++: mio_shortest_path_opts layout mismatch")
    sizeof(_CDeformFfdOpts) == 144 || error("meshio++: mio_deform_ffd_opts layout mismatch")
    sizeof(_CDeformRbfOpts) == 88 || error("meshio++: mio_deform_rbf_opts layout mismatch")
    sizeof(_CDeformArapOpts) == 112 || error("meshio++: mio_deform_arap_opts layout mismatch")
    sizeof(_CDeformArapReport) == 104 || error("meshio++: mio_deform_arap_report layout mismatch")
    sizeof(_CDeformCageOpts) == 32 || error("meshio++: mio_deform_cage_opts layout mismatch")
    sizeof(_CDeformCageReport) == 64 || error("meshio++: mio_deform_cage_report layout mismatch")
    sizeof(_CCriticalPointsOpts) == 72 || error("meshio++: mio_critical_points_opts layout mismatch")
    nothing
end

# --- calling-convention helpers ---------------------------------------------

"""
    _getstring(f) -> String

Run the C API's string-getter protocol (rule 5 of the header): call `f(buf,
buflen)` once with a NULL buffer to learn the required length, then again with
a buffer of that size. `f` must return the length excluding the NUL, or -1.
"""
function _getstring(f)
    n = f(Ptr{UInt8}(C_NULL), Int64(0))
    n < 0 && _throw_status(MIO_ERR_INVALID_ARG)
    n == 0 && return ""
    buf = Vector{UInt8}(undef, n + 1)
    m = GC.@preserve buf f(pointer(buf), Int64(n + 1))
    m < 0 && _throw_status(MIO_ERR_INVALID_ARG)
    String(buf[1:min(n, m)])
end

"""
    _with_names(f, names) -> Any

Marshal a `Vector{<:AbstractString}` into the C API's `(const char* const*,
int64_t count)` name-list convention and call `f(ptr, count)`. The Julia
strings stay rooted for the duration of the call.
"""
function _with_names(f, names)
    isempty(names) && return f(Ptr{Cstring}(C_NULL), Int64(0))
    roots = [Base.cconvert(Cstring, String(n)) for n in names]
    ptrs = Cstring[Base.unsafe_convert(Cstring, r) for r in roots]
    GC.@preserve roots ptrs begin
        f(pointer(ptrs), Int64(length(ptrs)))
    end
end
