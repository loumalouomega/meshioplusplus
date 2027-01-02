/* The operations layer, first part: computations *on* a mesh, not file
 * formats -- surface extraction, transforms, cleaning and smoothing,
 * subsetting, differential operators, segmentation and CAD fitting, interface
 * search, repair and the geometry kernels through mio_parameterize.
 *
 * A port of lines 1-1596 of the R binding's src/ops.c; see mio_oct.h for the
 * layout rules. Ownership rule for the opaque C results (find_interface,
 * contact_pairs): read the maps and counters first, then TAKE the mesh out of
 * the result, then free it. Every mesh handed to Octave therefore owns its
 * handle and cannot dangle when the result goes away. This mirrors the Julia
 * and R bindings exactly.
 *
 * R has no native int64 (nor does this binding expose one for counters), so
 * every counter comes back as a double -- exact well past any plausible cell
 * count.
 */

#include "mio_oct.h"

#include <math.h>
#include <string.h>

/* --- local helpers ------------------------------------------------------- */

/* Exactly `n` numbers into `out`, raising `msg` (R's own wording) otherwise. */
static void oc_vec_exact(const mxArray *a, double *out, size_t n, const char *what,
                         const char *msg) {
    if (a == NULL || !(mxIsNumeric(a) || mxIsLogical(a)) || mxGetNumberOfElements(a) != n) {
        mio_o_error(what, "%s", msg);
    }
    mio_o_vecn(a, out, n, what);
}

/* --- surface / skin / quality -------------------------------------------- */

static mxArray *O_mio_extract_surface(const mxArray **a) {
    mio_mesh *out =
        mio_extract_surface(mio_o_mesh(a[0]), mio_o_bool(a[1], "record_parent_ids"));
    if (out == NULL) mio_o_fail("extract_surface");
    return mio_o_wrap_mesh(out);
}

static mxArray *O_mio_extract_skin(const mxArray **a) {
    mio_mesh *out = mio_extract_skin(mio_o_mesh(a[0]), mio_o_bool(a[1], "linearize"));
    if (out == NULL) mio_o_fail("extract_skin");
    return mio_o_wrap_mesh(out);
}

static mxArray *O_mio_attach_quality(const mxArray **a) {
    mio_mesh *out = mio_attach_quality(mio_o_mesh(a[0]));
    if (out == NULL) mio_o_fail("attach_quality");
    return mio_o_wrap_mesh(out);
}

static mxArray *O_mio_quality_counts(const mxArray **a) {
    int64_t nc = 0, ni = 0, nd = 0;
    mio_o_check(mio_quality_counts(mio_o_mesh(a[0]), &nc, &ni, &nd), "quality_counts");
    const char *names[] = {"num_cells", "num_inverted", "num_degenerate"};
    mxArray *values[] = {mio_o_scalar((double)nc), mio_o_scalar((double)ni),
                         mio_o_scalar((double)nd)};
    return mio_o_struct(3, names, values);
}

/* --- geometry-preserving transforms -------------------------------------- */

/* transform(mesh, matrix, rotate_vector_data) */
static mxArray *O_mio_transform(const mxArray **a) {
    double m[16];
    oc_vec_exact(a[1], m, 16, "transform", "`matrix` must be a 4x4 affine matrix (16 values)");
    /* The C API takes the matrix ROW-major, while an Octave matrix is
     * column-major, so this one is transposed on the way out. That is correct
     * here and only here: a 4x4 affine matrix is a mathematical object, not a
     * mesh array. */
    double rowmajor[16];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            rowmajor[i * 4 + j] = m[j * 4 + i];
        }
    }
    mio_mesh *out =
        mio_transform(mio_o_mesh(a[0]), rowmajor, mio_o_bool(a[2], "rotate_vector_data"));
    if (out == NULL) mio_o_fail("transform");
    return mio_o_wrap_mesh(out);
}

/* clean(mesh, weld, atol, remove_orphans, drop_degenerate, drop_duplicate_cells, rtol,
 *       degenerate_area, mean_point_data) */
static mxArray *O_mio_clean(const mxArray **a) {
    mio_clean_opts opts;
    mio_clean_opts_init(&opts);
    opts.weld = mio_o_bool(a[1], "weld");
    opts.atol = mio_o_double(a[2], "atol");
    opts.remove_orphans = mio_o_bool(a[3], "remove_orphans");
    opts.drop_degenerate = mio_o_bool(a[4], "drop_degenerate");
    opts.drop_duplicate_cells = mio_o_bool(a[5], "drop_duplicate_cells");
    opts.rtol = mio_o_double(a[6], "rtol");
    opts.degenerate_area = mio_o_double(a[7], "degenerate_area");
    opts.mean_point_data = mio_o_bool(a[8], "mean_point_data");
    mio_clean_report rep;
    mio_mesh* out = mio_clean_ex(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("clean");
    const char* names[] = {"mesh",
                           "points_welded",
                           "points_removed_orphan",
                           "cells_dropped_degenerate",
                           "cells_dropped_duplicate",
                           "weld_tolerance"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.points_welded),
                         mio_o_scalar((double)rep.points_removed_orphan),
                         mio_o_scalar((double)rep.cells_dropped_degenerate),
                         mio_o_scalar((double)rep.cells_dropped_duplicate),
                         mio_o_scalar(rep.weld_tolerance)};
    return mio_o_struct(6, names, values);
}

/* smooth(mesh, method, iterations, lambda, mu, fix_boundary, preserve_features,
 *        feature_angle, guard_inversion, frozen) */
static mxArray *O_mio_smooth(const mxArray **a) {
    mio_smooth_opts opts;
    int64_t moved = 0, skipped = 0, n_frozen = 0;
    double disp = 0.0;

    mio_smooth_opts_init(&opts);
    opts.method = mio_o_opt_string(a[1]);
    opts.iterations = (int32_t)mio_o_int(a[2], "iterations");
    opts.lambda = mio_o_double(a[3], "lambda");
    opts.mu = mio_o_double(a[4], "mu");
    opts.fix_boundary = mio_o_bool(a[5], "fix_boundary");
    opts.preserve_features = mio_o_bool(a[6], "preserve_features");
    opts.feature_angle = mio_o_double(a[7], "feature_angle");
    opts.guard_inversion = mio_o_bool(a[8], "guard_inversion");
    /* 1-based point ids, [] for none; shifted to 0-based across the C ABI, as
     * every index array in this binding. An out-of-range id raises by name in
     * the core. */
    opts.frozen = mio_o_ids_0based(a[9], &n_frozen, "frozen");
    opts.num_frozen = n_frozen;

    mio_mesh *out = mio_smooth_ex(mio_o_mesh(a[0]), &opts, &moved, &disp, &skipped);
    if (out == NULL) mio_o_fail("smooth");
    const char *names[] = {"mesh", "num_nodes_moved", "max_displacement",
                           "num_skipped_inversion"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)moved), mio_o_scalar(disp),
                         mio_o_scalar((double)skipped)};
    return mio_o_struct(4, names, values);
}

/* optimize_volume(mesh, max_iterations, relocate, flip, preserve_boundary,
 *                 min_improvement, objective, max_ring_size) */
static mxArray *O_mio_optimize_volume(const mxArray **a) {
    mio_optimize_volume_opts opts;
    mio_optimize_volume_report rep;
    mio_optimize_volume_opts_init(&opts);
    opts.max_iterations = mio_o_int(a[1], "max_iterations");
    opts.relocate = mio_o_bool(a[2], "relocate");
    opts.flip = mio_o_bool(a[3], "flip");
    opts.preserve_boundary = mio_o_bool(a[4], "preserve_boundary");
    opts.min_improvement = mio_o_double(a[5], "min_improvement");
    const char *obj = mio_o_string(a[6], "objective");
    if (strcmp(obj, "worst") == 0)
        opts.objective = MIO_OPTIMIZE_VOLUME_WORST;
    else if (strcmp(obj, "energy") == 0)
        opts.objective = MIO_OPTIMIZE_VOLUME_ENERGY;
    else
        mio_o_error("optimize_volume",
                    "meshio++: optimize_volume: objective must be \"worst\" or \"energy\"");
    opts.max_ring_size = mio_o_int(a[7], "max_ring_size");
    opts.insert_vertices = mio_o_bool(a[8], "insert_vertices");
    opts.reconnect = mio_o_bool(a[9], "reconnect");
    opts.improve_below = mio_o_double(a[10], "improve_below");
    mio_mesh *out = mio_optimize_volume_ex(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("optimize_volume");
    const char* names[] = {"mesh",
                           "num_flips",
                           "num_23_flips",
                           "num_32_flips",
                           "num_vertices_moved",
                           "num_tets",
                           "min_quality_before",
                           "min_quality_after",
                           "num_edge_removals",
                           "num_multi_face_removals",
                           "num_worst_smoothed",
                           "min_dihedral_before",
                           "min_dihedral_after",
                           "num_inserted",
                           "num_reconnected"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_flips),
                         mio_o_scalar((double)rep.num_23_flips),
                         mio_o_scalar((double)rep.num_32_flips),
                         mio_o_scalar((double)rep.num_vertices_moved),
                         mio_o_scalar((double)rep.num_tets),
                         mio_o_scalar(rep.min_quality_before),
                         mio_o_scalar(rep.min_quality_after),
                         mio_o_scalar((double)rep.num_edge_removals),
                         mio_o_scalar((double)rep.num_multi_face_removals),
                         mio_o_scalar((double)rep.num_worst_smoothed),
                         mio_o_scalar(rep.min_dihedral_before),
                         mio_o_scalar(rep.min_dihedral_after),
                         mio_o_scalar((double)rep.num_inserted),
                         mio_o_scalar((double)rep.num_reconnected)};
    return mio_o_struct(15, names, values);
}

/* adapt_volume(mesh, hmin, hmax, hgrad, hausd, hausd_relative, size_array,
 * preserve_boundary, preserve_features, quality_metric, quality_min,
 * max_iterations, collapse, split, swap, smooth, boundary_sizing) */
static mxArray *O_mio_adapt_volume(const mxArray **a) {
    mio_adapt_volume_opts opts;
    mio_adapt_volume_report rep;
    mio_adapt_volume_opts_init(&opts);
    opts.hmin = mio_o_double(a[1], "hmin");
    opts.hmax = mio_o_double(a[2], "hmax");
    opts.hgrad = mio_o_double(a[3], "hgrad");
    opts.hausd = mio_o_double(a[4], "hausd");
    opts.hausd_relative = mio_o_bool(a[5], "hausd_relative");
    const char *size_name = mio_o_string(a[6], "size_array");
    if (size_name[0] != '\0') opts.size_array = size_name;
    opts.preserve_boundary = mio_o_bool(a[7], "preserve_boundary");
    opts.preserve_features = mio_o_bool(a[8], "preserve_features");
    const char *metric = mio_o_string(a[9], "quality_metric");
    if (strcmp(metric, "min_dihedral") == 0)
        opts.quality_metric = MIO_ADAPT_VOLUME_MIN_DIHEDRAL;
    else if (strcmp(metric, "mean_ratio") == 0)
        opts.quality_metric = MIO_ADAPT_VOLUME_MEAN_RATIO;
    else if (strcmp(metric, "amips") == 0)
        opts.quality_metric = MIO_ADAPT_VOLUME_AMIPS;
    else
        mio_o_error("adapt_volume", "meshio++: adapt_volume: quality_metric must be "
                                    "\"min_dihedral\", \"mean_ratio\" or \"amips\"");
    opts.quality_min = mio_o_double(a[10], "quality_min");
    opts.max_iterations = mio_o_int(a[11], "max_iterations");
    opts.collapse = mio_o_bool(a[12], "collapse");
    opts.split = mio_o_bool(a[13], "split");
    opts.swap = mio_o_bool(a[14], "swap");
    opts.smooth = mio_o_bool(a[15], "smooth");
    const char *sizing = mio_o_string(a[16], "boundary_sizing");
    if (strcmp(sizing, "input") == 0)
        opts.boundary_sizing = MIO_ADAPT_VOLUME_SIZING_INPUT;
    else if (strcmp(sizing, "geometry") == 0)
        opts.boundary_sizing = MIO_ADAPT_VOLUME_SIZING_GEOMETRY;
    else
        mio_o_error("adapt_volume",
                    "meshio++: adapt_volume: boundary_sizing must be \"input\" or \"geometry\"");
    opts.insert_vertices = mio_o_bool(a[17], "insert_vertices");
    opts.reconnect = mio_o_bool(a[18], "reconnect");
    opts.improve_below = mio_o_double(a[19], "improve_below");
    mio_mesh *out = mio_adapt_volume(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("adapt_volume");
    const char* names[] = {"mesh",
                           "num_tets_before",
                           "num_tets_after",
                           "num_points_before",
                           "num_points_after",
                           "num_collapsed",
                           "num_split",
                           "num_swapped",
                           "num_smoothed",
                           "num_rejected_by_link",
                           "num_rejected_by_inversion",
                           "num_rejected_by_quality",
                           "num_rejected_by_length",
                           "num_rejected_by_class",
                           "num_rejected_by_hausdorff",
                           "num_rejected_by_normal",
                           "num_corners",
                           "num_ridge_vertices",
                           "num_chains",
                           "num_patches",
                           "iterations",
                           "min_dihedral_before",
                           "min_dihedral_after",
                           "max_dihedral_before",
                           "max_dihedral_after",
                           "mean_quality_before",
                           "mean_quality_after",
                           "max_boundary_deviation",
                           "hmin",
                           "hmax",
                           "hausd",
                           "volume_before",
                           "volume_after",
                           "num_inserted",
                           "num_reconnected"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_tets_before),
                         mio_o_scalar((double)rep.num_tets_after),
                         mio_o_scalar((double)rep.num_points_before),
                         mio_o_scalar((double)rep.num_points_after),
                         mio_o_scalar((double)rep.num_collapsed),
                         mio_o_scalar((double)rep.num_split),
                         mio_o_scalar((double)rep.num_swapped),
                         mio_o_scalar((double)rep.num_smoothed),
                         mio_o_scalar((double)rep.num_rejected_by_link),
                         mio_o_scalar((double)rep.num_rejected_by_inversion),
                         mio_o_scalar((double)rep.num_rejected_by_quality),
                         mio_o_scalar((double)rep.num_rejected_by_length),
                         mio_o_scalar((double)rep.num_rejected_by_class),
                         mio_o_scalar((double)rep.num_rejected_by_hausdorff),
                         mio_o_scalar((double)rep.num_rejected_by_normal),
                         mio_o_scalar((double)rep.num_corners),
                         mio_o_scalar((double)rep.num_ridge_vertices),
                         mio_o_scalar((double)rep.num_chains),
                         mio_o_scalar((double)rep.num_patches),
                         mio_o_scalar((double)rep.iterations),
                         mio_o_scalar(rep.min_dihedral_before),
                         mio_o_scalar(rep.min_dihedral_after),
                         mio_o_scalar(rep.max_dihedral_before),
                         mio_o_scalar(rep.max_dihedral_after),
                         mio_o_scalar(rep.mean_quality_before),
                         mio_o_scalar(rep.mean_quality_after),
                         mio_o_scalar(rep.max_boundary_deviation),
                         mio_o_scalar(rep.hmin),
                         mio_o_scalar(rep.hmax),
                         mio_o_scalar(rep.hausd),
                         mio_o_scalar(rep.volume_before),
                         mio_o_scalar(rep.volume_after),
                         mio_o_scalar((double)rep.num_inserted),
                         mio_o_scalar((double)rep.num_reconnected)};
    return mio_o_struct(35, names, values);
}

/* adapt_surface(mesh, hmin, hmax, hgrad, hausd, min_angle, feature_angle, corner_angle,
 * max_normal_deviation, size_array, sizing, max_iterations, hausd_relative,
 * preserve_boundary, preserve_features, collapse, split, swap, smooth,
 * avoid_intersections). */
// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): a C source
static mxArray* O_mio_adapt_surface(const mxArray** a) {
    mio_adapt_surface_opts opts;
    mio_adapt_surface_report rep;
    mio_adapt_surface_opts_init(&opts);
    opts.hmin = mio_o_double(a[1], "hmin");
    opts.hmax = mio_o_double(a[2], "hmax");
    opts.hgrad = mio_o_double(a[3], "hgrad");
    opts.hausd = mio_o_double(a[4], "hausd");
    opts.min_angle = mio_o_double(a[5], "min_angle");
    opts.feature_angle = mio_o_double(a[6], "feature_angle");
    opts.corner_angle = mio_o_double(a[7], "corner_angle");
    opts.max_normal_deviation = mio_o_double(a[8], "max_normal_deviation");
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const char* size_name = mio_o_string(a[9], "size_array");
    if (size_name[0] != '\0')
        opts.size_array = size_name;
    {
        // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
        const char* m = mio_o_string(a[10], "sizing");
        if (strcmp(m, "geometry") == 0)
            // NOLINTNEXTLINE(bugprone-branch-clone): one name per line
            opts.sizing = MIO_ADAPT_SURFACE_SIZING_GEOMETRY;
        else if (strcmp(m, "input") == 0)
            opts.sizing = MIO_ADAPT_SURFACE_SIZING_INPUT;
        else
            mio_o_error("adapt_surface",
                        // NOLINTNEXTLINE(modernize-raw-string-literal): a C source
                        "meshio++: adapt_surface: sizing must be \"geometry\" or \"input\"");
    }
    opts.max_iterations = mio_o_int(a[11], "max_iterations");
    opts.hausd_relative = mio_o_bool(a[12], "hausd_relative");
    opts.preserve_boundary = mio_o_bool(a[13], "preserve_boundary");
    opts.preserve_features = mio_o_bool(a[14], "preserve_features");
    opts.collapse = mio_o_bool(a[15], "collapse");
    opts.split = mio_o_bool(a[16], "split");
    opts.swap = mio_o_bool(a[17], "swap");
    opts.smooth = mio_o_bool(a[18], "smooth");
    opts.avoid_intersections = mio_o_bool(a[19], "avoid_intersections");
    mio_mesh* out = mio_adapt_surface(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("adapt_surface");
    const char* names[] = {"mesh",
                           "num_triangles_before",
                           "num_triangles_after",
                           "num_points_before",
                           "num_points_after",
                           "num_collapsed",
                           "num_split",
                           "num_swapped",
                           "num_smoothed",
                           "num_rejected_by_link",
                           "num_rejected_by_inversion",
                           "num_rejected_by_quality",
                           "num_rejected_by_length",
                           "num_rejected_by_class",
                           "num_rejected_by_hausdorff",
                           "num_rejected_by_normal",
                           "num_below_min_angle",
                           "num_below_at_sharp_corners",
                           "num_corners",
                           "num_ridge_vertices",
                           "num_chains",
                           "num_patches",
                           "iterations",
                           "num_warnings",
                           "min_angle_before",
                           "min_angle_after",
                           "max_angle_before",
                           "max_angle_after",
                           "mean_min_angle_before",
                           "mean_min_angle_after",
                           "max_deviation",
                           "hmin",
                           "hmax",
                           "hausd",
                           "area_before",
                           "area_after",
                           "num_rejected_by_intersection"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_triangles_before),
                         mio_o_scalar((double)rep.num_triangles_after),
                         mio_o_scalar((double)rep.num_points_before),
                         mio_o_scalar((double)rep.num_points_after),
                         mio_o_scalar((double)rep.num_collapsed),
                         mio_o_scalar((double)rep.num_split),
                         mio_o_scalar((double)rep.num_swapped),
                         mio_o_scalar((double)rep.num_smoothed),
                         mio_o_scalar((double)rep.num_rejected_by_link),
                         mio_o_scalar((double)rep.num_rejected_by_inversion),
                         mio_o_scalar((double)rep.num_rejected_by_quality),
                         mio_o_scalar((double)rep.num_rejected_by_length),
                         mio_o_scalar((double)rep.num_rejected_by_class),
                         mio_o_scalar((double)rep.num_rejected_by_hausdorff),
                         mio_o_scalar((double)rep.num_rejected_by_normal),
                         mio_o_scalar((double)rep.num_below_min_angle),
                         mio_o_scalar((double)rep.num_below_at_sharp_corners),
                         mio_o_scalar((double)rep.num_corners),
                         mio_o_scalar((double)rep.num_ridge_vertices),
                         mio_o_scalar((double)rep.num_chains),
                         mio_o_scalar((double)rep.num_patches),
                         mio_o_scalar((double)rep.iterations),
                         mio_o_scalar((double)rep.num_warnings),
                         mio_o_scalar(rep.min_angle_before),
                         mio_o_scalar(rep.min_angle_after),
                         mio_o_scalar(rep.max_angle_before),
                         mio_o_scalar(rep.max_angle_after),
                         mio_o_scalar(rep.mean_min_angle_before),
                         mio_o_scalar(rep.mean_min_angle_after),
                         mio_o_scalar(rep.max_deviation),
                         mio_o_scalar(rep.hmin),
                         mio_o_scalar(rep.hmax),
                         mio_o_scalar(rep.hausd),
                         mio_o_scalar(rep.area_before),
                         mio_o_scalar(rep.area_after),
                         mio_o_scalar((double)rep.num_rejected_by_intersection)};
    return mio_o_struct(36, names, values);
}

/* --- subsetting ---------------------------------------------------------- */

/* crop_bbox(mesh, lo, hi, mode, record_ids) */
static mxArray *O_mio_crop_bbox(const mxArray **a) {
    double l[3], h[3];
    mio_o_vec3(a[1], l, "lo");
    mio_o_vec3(a[2], h, "hi");
    mio_mesh *out = mio_crop_bbox(mio_o_mesh(a[0]), l, h, mio_o_int(a[3], "mode"),
                                  mio_o_bool(a[4], "record_ids"));
    if (out == NULL) mio_o_fail("crop_bbox");
    return mio_o_wrap_mesh(out);
}

/* crop_predicate(mesh, array, compare, value, record_ids) */
static mxArray *O_mio_crop_predicate(const mxArray **a) {
    mio_mesh *out = mio_crop_predicate(mio_o_mesh(a[0]), mio_o_string(a[1], "array"),
                                       mio_o_int(a[2], "compare"), mio_o_double(a[3], "value"),
                                       mio_o_bool(a[4], "record_ids"));
    if (out == NULL) mio_o_fail("crop_predicate");
    return mio_o_wrap_mesh(out);
}

/* crop_plane(mesh, point, normal, mode, record_ids) */
static mxArray *O_mio_crop_plane(const mxArray **a) {
    double p[3], n[3];
    mio_o_vec3(a[1], p, "point");
    mio_o_vec3(a[2], n, "normal");
    mio_mesh *out = mio_crop_plane(mio_o_mesh(a[0]), p, n, mio_o_int(a[3], "mode"),
                                   mio_o_bool(a[4], "record_ids"));
    if (out == NULL) mio_o_fail("crop_plane");
    return mio_o_wrap_mesh(out);
}

/* slice(mesh, origin, normal, record_parent_ids, chain, min_length) */
static mxArray *O_mio_slice(const mxArray **a) {
    double o[3], n[3];
    mio_o_vec3(a[1], o, "origin");
    mio_o_vec3(a[2], n, "normal");
    mio_mesh *out = mio_slice_ex(mio_o_mesh(a[0]), o, n, mio_o_bool(a[3], "record_parent_ids"),
                                 mio_o_bool(a[4], "chain"), mio_o_double(a[5], "min_length"));
    if (out == NULL) mio_o_fail("slice");
    return mio_o_wrap_mesh(out);
}

/* profile_solid(sketch, features, step_path, scan, provider, deflection)
 * (roadmap 7.7.4); features in their text form, scan a mesh or []. */
static mxArray *O_mio_profile_solid(const mxArray **a) {
    const char *text = mio_o_string(a[1], "features");
    const int64_t n = mio_profile_features_from_text(text, NULL, 0);
    if (n < 0) mio_o_fail("profile_solid");
    mio_profile_feature *feats =
        (mio_profile_feature *)mxMalloc((size_t)(n > 0 ? n : 1) * sizeof(mio_profile_feature));
    if (mio_profile_features_from_text(text, feats, n) < 0) mio_o_fail("profile_solid");
    mio_profile_solid_report r;
    mio_mesh *out = mio_profile_solid(mio_o_mesh(a[0]), feats, n, mio_o_opt_string(a[2]),
                                      mio_o_opt_string(a[4]), mio_o_double(a[5], "deflection"),
                                      mio_o_is_null(a[3]) ? NULL : mio_o_mesh(a[3]), &r);
    if (out == NULL) mio_o_fail("profile_solid");
    mxArray *w = mio_o_getbuffer(mio_profile_solid_warnings, "profile_solid");
    const char *keys[] = {"mesh", "volume", "area", "num_faces", "valid", "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),           mio_o_scalar(r.volume),
                         mio_o_scalar(r.area),           mio_o_scalar((double)r.num_faces),
                         mio_o_logical(r.valid != 0),    w};
    return mio_o_struct(6, keys, values);
}

/* A flat double vector of (a, b, kind) triples as int64; NULL when empty. */
static const int64_t *oc_triples(const mxArray *a, int64_t *n) {
    *n = 0;
    if (mio_o_is_null(a)) return NULL;
    size_t len = 0;
    const double *x = mio_o_doubles(a, &len, "relations");
    if (len == 0) return NULL;
    if (len % 3 != 0) mio_o_error("constrain_primitives", "relations are (a, b, kind) triples");
    int64_t *out = (int64_t *)mxMalloc(len * sizeof(int64_t));
    for (size_t i = 0; i < len; ++i) out[i] = (int64_t)x[i];
    *n = (int64_t)(len / 3);
    return out;
}

/* constrain_primitives(mesh, face_tolerance, angle_tolerance, distance_tolerance,
 * min_fraction, force, forbid) (roadmap 7.7.3); force and forbid flat triples. */
static mxArray *O_mio_constrain_primitives(const mxArray **a) {
    mio_constrain_primitives_opts opts;
    mio_constrain_primitives_opts_init(&opts);
    opts.face_tolerance = mio_o_double(a[1], "face_tolerance");
    opts.angle_tolerance_deg = mio_o_double(a[2], "angle_tolerance");
    opts.distance_tolerance = mio_o_double(a[3], "distance_tolerance");
    opts.min_fraction = mio_o_double(a[4], "min_fraction");
    opts.force = oc_triples(a[5], &opts.num_force);
    opts.forbid = oc_triples(a[6], &opts.num_forbid);
    mio_constrain_primitives_report r;
    mio_mesh *out = mio_constrain_primitives(mio_o_mesh(a[0]), &opts, &r);
    if (out == NULL) mio_o_fail("constrain_primitives");
    const int64_t n = r.num_relations;
    mxArray *pa = mio_o_column(n), *pb = mio_o_column(n), *kind = mio_o_column(n);
    mxArray *ang = mio_o_column(n), *dst = mio_o_column(n), *fc = mio_o_column(n);
    for (int64_t k = 0; k < n; ++k) {
        int64_t ia = 0, ib = 0;
        int32_t kd = 0, forced = 0;
        double angle = 0.0, distance = 0.0;
        mio_o_check(mio_constrain_primitives_relation(k, &ia, &ib, &kd, &angle, &distance, &forced),
                    "constrain_primitives relation");
        mxGetPr(pa)[k] = (double)ia;
        mxGetPr(pb)[k] = (double)ib;
        mxGetPr(kind)[k] = (double)kd;
        mxGetPr(ang)[k] = angle;
        mxGetPr(dst)[k] = distance;
        mxGetPr(fc)[k] = (double)forced;
    }
    mxArray *unmet = mio_o_matrix(r.num_unmet, 3);
    for (int64_t k = 0; k < r.num_unmet; ++k) {
        int64_t ia = 0, ib = 0;
        int32_t kd = 0;
        mio_o_check(mio_constrain_primitives_unmet(k, &ia, &ib, &kd), "constrain_primitives unmet");
        mxGetPr(unmet)[k] = (double)ia;
        mxGetPr(unmet)[k + r.num_unmet] = (double)ib;
        mxGetPr(unmet)[k + 2 * r.num_unmet] = (double)kd;
    }
    const char *keys[] = {"mesh",     "num_constrained", "num_groups", "face_tolerance",
                          "patch_a",  "patch_b",         "relation",   "angle_deg",
                          "distance", "forced",          "unmet"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r.num_constrained),
                         mio_o_scalar((double)r.num_groups),
                         mio_o_scalar(r.face_tolerance),
                         pa, pb, kind, ang, dst, fc, unmet};
    return mio_o_struct(11, keys, values);
}

// NOLINTBEGIN(misc-use-anonymous-namespace,readability-identifier-naming): a C source
/* An n x 3 matrix from n rows of 3. */
static mxArray* oc_sites(const double* v, int64_t n) {
    return mio_o_rows_from_c(v, MIO_FLOAT64, n, 3, 0.0);
}

/* The k-th hole of the last mio_recognize_holes: codes as numbers, the pattern
 * 1-based with 0 for none. */
static mxArray* oc_hole(int64_t k) {
    mio_hole h;
    mio_o_check(mio_recognize_holes_hole(k, &h), "recognize_holes hole");
    mxArray *di = mio_o_column(h.num_steps), *de = mio_o_column(h.num_steps);
    int64_t* pa = (int64_t*)mxMalloc((size_t)(h.num_patches + 1) * sizeof(int64_t));
    int64_t* fa = (int64_t*)mxMalloc((size_t)(h.num_faces + 1) * sizeof(int64_t));
    mio_o_check(mio_recognize_holes_hole_lists(k, mxGetPr(di), mxGetPr(de), pa, fa),
                "recognize_holes hole");
    const char* keys[] = {"kind",           "reason",      "support", "through",  "axis",
                          "centre",         "diameter",    "depth",   "residual", "pattern",
                          "step_diameters", "step_depths", "patches", "faces"};
    mxArray* values[] = {mio_o_scalar((double)h.kind),
                         mio_o_scalar((double)h.reason),
                         mio_o_scalar((double)h.support),
                         mio_o_logical(h.through),
                         mio_o_row3(h.axis),
                         mio_o_row3(h.centre),
                         mio_o_scalar(h.diameter),
                         mio_o_scalar(h.depth),
                         mio_o_scalar(h.residual),
                         mio_o_scalar((double)h.pattern + 1.0),
                         di,
                         de,
                         mio_o_int64_column(pa, h.num_patches),
                         mio_o_int64_column(fa, h.num_faces)};
    return mio_o_struct(14, keys, values);
}

/* The k-th pattern: 1-based members, sites as n x 3 matrices. */
static mxArray* oc_hole_pattern(int64_t k) {
    mio_hole_pattern p;
    mio_o_check(mio_recognize_holes_pattern(k, &p), "recognize_holes pattern");
    const size_t no = (size_t)p.num_outliers;
    int64_t* me = (int64_t*)mxMalloc((size_t)(p.num_members + 1) * sizeof(int64_t));
    int64_t* oh = (int64_t*)mxMalloc((no + 1) * sizeof(int64_t));
    double* mi = (double*)mxMalloc((size_t)(3 * p.num_missing + 1) * sizeof(double));
    double* os = (double*)mxMalloc((3 * no + 1) * sizeof(double));
    mxArray* distances = mio_o_column(p.num_outliers);
    mio_o_check(mio_recognize_holes_pattern_lists(k, me, mi, oh, mxGetPr(distances), os),
                "recognize_holes pattern");
    mxArray *count = mio_o_matrix(1, 2), *pitch = mio_o_matrix(1, 2);
    for (int i = 0; i < 2; ++i) {
        mxGetPr(count)[i] = (double)p.grid_count[i];
        mxGetPr(pitch)[i] = p.grid_pitch[i];
    }
    const char* keys[] = {"model",         "axis",           "diameter",
                          "depth",         "residual",       "members",
                          "missing",       "outlier_holes",  "outlier_distances",
                          "outlier_sites", "grid_count",     "grid_pitch",
                          "grid_origin",   "grid_direction", "circle_count",
                          "circle_radius", "circle_centre",  "circle_start"};
    mxArray* values[] = {mio_o_scalar((double)p.model),
                         mio_o_row3(p.axis),
                         mio_o_scalar(p.diameter),
                         mio_o_scalar(p.depth),
                         mio_o_scalar(p.residual),
                         mio_o_shift_map(me, p.num_members),
                         oc_sites(mi, p.num_missing),
                         mio_o_shift_map(oh, p.num_outliers),
                         distances,
                         oc_sites(os, p.num_outliers),
                         count,
                         pitch,
                         mio_o_row3(p.grid_origin),
                         mio_o_row3(p.grid_direction),
                         mio_o_scalar((double)p.circle_count),
                         mio_o_scalar(p.circle_radius),
                         mio_o_row3(p.circle_centre),
                         mio_o_row3(p.circle_start)};
    return mio_o_struct(18, keys, values);
}

/* recognize_holes(skin, solid, tolerance, angle_tolerance) (roadmap 17.5);
 * solid may be []. */
static mxArray* O_mio_recognize_holes(const mxArray** a) {
    mio_recognize_holes_opts opts;
    mio_recognize_holes_opts_init(&opts);
    opts.tolerance = mio_o_double(a[2], "tolerance");
    opts.angle_tolerance_deg = mio_o_double(a[3], "angle_tolerance");
    mio_recognize_holes_report r;
    mio_mesh* out = mio_recognize_holes(mio_o_mesh(a[0]),
                                        mio_o_is_null(a[1]) ? NULL : mio_o_mesh(a[1]), &opts, &r);
    if (out == NULL)
        mio_o_fail("recognize_holes");
    mxArray* mesh = mio_o_wrap_mesh(out);
    mxArray *holes = mio_o_cell(r.num_holes), *patterns = mio_o_cell(r.num_patterns);
    for (int64_t k = 0; k < r.num_holes; ++k)
        mxSetCell(holes, (mwIndex)k, oc_hole(k));
    for (int64_t k = 0; k < r.num_patterns; ++k)
        mxSetCell(patterns, (mwIndex)k, oc_hole_pattern(k));
    const char* keys[] = {"mesh", "holes", "patterns", "num_classified", "num_bosses", "tolerance"};
    mxArray* values[] = {mesh,
                         holes,
                         patterns,
                         mio_o_scalar((double)r.num_classified),
                         mio_o_scalar((double)r.num_bosses),
                         mio_o_scalar(r.tolerance)};
    return mio_o_struct(6, keys, values);
}
// NOLINTEND(misc-use-anonymous-namespace,readability-identifier-naming)

/* face_support(solid, scan, tolerance, measured_share, inferred_share, hole_data)
 * (roadmap 7.7.1). */
static mxArray *O_mio_face_support(const mxArray **a) {
    mio_face_support_opts opts;
    mio_face_support_opts_init(&opts);
    opts.tolerance = mio_o_double(a[2], "tolerance");
    opts.measured_share = mio_o_double(a[3], "measured_share");
    opts.inferred_share = mio_o_double(a[4], "inferred_share");
    opts.hole_data = mio_o_opt_string(a[5]);
    mio_face_support_report r;
    mio_mesh *out = mio_face_support(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts, &r);
    if (out == NULL) mio_o_fail("face_support");
    const char *keys[] = {"mesh",      "num_measured", "num_partial", "num_inferred",
                          "num_faces", "share_within", "tolerance"};
    mxArray *values[] = {mio_o_wrap_mesh(out),           mio_o_scalar((double)r.num_measured),
                         mio_o_scalar((double)r.num_partial), mio_o_scalar((double)r.num_inferred),
                         mio_o_scalar((double)r.num_faces),   mio_o_scalar(r.share_within),
                         mio_o_scalar(r.tolerance)};
    return mio_o_struct(7, keys, values);
}

/* fit_cad_iterate(scan, step_path, part_class, target_within, target_explained,
 * segment_tolerance, fit_tolerance, max_rounds, worst_faces, refine_factor,
 * backend) (roadmap 7.7.2); part_class and backend as their C enum values. */
static mxArray *O_mio_fit_cad_iterate(const mxArray **a) {
    mio_fit_cad_iterate_opts opts;
    mio_fit_cad_iterate_opts_init(&opts);
    opts.part_class = mio_o_int(a[2], "part_class");
    opts.target_within = mio_o_double(a[3], "target_within");
    opts.target_explained = mio_o_double(a[4], "target_explained");
    opts.segment_tolerance = mio_o_double(a[5], "segment_tolerance");
    opts.fit_tolerance = mio_o_double(a[6], "fit_tolerance");
    opts.max_rounds = mio_o_int64(a[7], "max_rounds");
    opts.worst_faces = mio_o_int64(a[8], "worst_faces");
    opts.refine_factor = mio_o_double(a[9], "refine_factor");
    opts.backend = mio_o_int(a[10], "backend");
    mio_fit_cad_iterate_report r;
    mio_mesh *out = mio_fit_cad_iterate(mio_o_mesh(a[0]), mio_o_opt_string(a[1]), &opts, &r);
    if (out == NULL) mio_o_fail("fit_cad_iterate");
    mxArray *share = mio_o_column(r.num_rounds), *expl = mio_o_column(r.num_rounds);
    for (int64_t k = 0; k < r.num_rounds; ++k)
        mio_o_check(mio_fit_cad_iterate_round(k, &mxGetPr(share)[k], &mxGetPr(expl)[k], NULL,
                                              NULL, NULL),
                    "fit_cad_iterate round");
    const char *keys[] = {"mesh",          "num_rounds",    "best_round",   "target_met",
                          "stop_reason",   "target_within", "share_within", "explained",
                          "hausdorff_max", "num_faces",     "round_share_within",
                          "round_explained"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r.num_rounds),
                         mio_o_scalar((double)r.best_round),
                         mio_o_scalar((double)r.target_met),
                         mio_o_scalar((double)r.stop_reason),
                         mio_o_scalar(r.target_within),
                         mio_o_scalar(r.share_within),
                         mio_o_scalar(r.explained),
                         mio_o_scalar(r.hausdorff_max),
                         mio_o_scalar((double)r.num_faces),
                         share,
                         expl};
    return mio_o_struct(12, keys, values);
}

/* The struct offset_surface, thicken and hollow return (roadmap 7.8.4). */
static mxArray *mio_o_offset_struct(mio_mesh *out, const mio_offset_report *r, const char *what) {
    if (out == NULL) mio_o_fail(what);
    mxArray *w = mio_o_getbuffer(mio_offset_warnings, what);
    const char *keys[] = {"mesh",          "num_not_visible", "num_clamped", "num_folded",
                          "num_rim_quads", "max_move",        "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r->num_not_visible),
                         mio_o_scalar((double)r->num_clamped),
                         mio_o_scalar((double)r->num_folded),
                         mio_o_scalar((double)r->num_rim_quads),
                         mio_o_scalar(r->max_move),
                         w};
    return mio_o_struct(7, keys, values);
}

/* offset_surface(mesh, distance, smooth_iterations) (roadmap 7.8.4). */
static mxArray *O_mio_offset_surface(const mxArray **a) {
    mio_offset_report r;
    mio_mesh *out = mio_offset_surface(mio_o_mesh(a[0]), mio_o_double(a[1], "distance"),
                                       mio_o_int(a[2], "smooth_iterations"), &r);
    return mio_o_offset_struct(out, &r, "offset_surface");
}

/* thicken(mesh, thickness, side, smooth_iterations); side 0 inward, 1
 * outward, 2 both (roadmap 7.8.4). */
static mxArray *O_mio_thicken(const mxArray **a) {
    mio_offset_report r;
    mio_mesh *out = mio_thicken(mio_o_mesh(a[0]), mio_o_double(a[1], "thickness"),
                                mio_o_int(a[2], "side"), mio_o_int(a[3], "smooth_iterations"), &r);
    return mio_o_offset_struct(out, &r, "thicken");
}

/* hollow(mesh, wall, smooth_iterations) (roadmap 7.8.4). */
static mxArray *O_mio_hollow(const mxArray **a) {
    mio_offset_report r;
    mio_mesh *out = mio_hollow(mio_o_mesh(a[0]), mio_o_double(a[1], "wall"),
                               mio_o_int(a[2], "smooth_iterations"), &r);
    return mio_o_offset_struct(out, &r, "hollow");
}

/* clip(mesh, origin, normal, keep_below, cap) (roadmap 7.8.3). */
static mxArray *O_mio_clip(const mxArray **a) {
    double o[3], n[3];
    mio_o_vec3(a[1], o, "origin");
    mio_o_vec3(a[2], n, "normal");
    mio_clip_report r;
    mio_mesh *out = mio_clip(mio_o_mesh(a[0]), o, n, mio_o_bool(a[3], "keep_below"),
                             mio_o_bool(a[4], "cap"), &r);
    if (out == NULL) mio_o_fail("clip");
    mxArray *w = mio_o_getbuffer(mio_clip_warnings, "clip");
    const char *keys[] = {"mesh",      "num_kept",        "num_split", "num_cap_triangles",
                          "num_loops", "num_open_chains", "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r.num_kept),
                         mio_o_scalar((double)r.num_split),
                         mio_o_scalar((double)r.num_cap_triangles),
                         mio_o_scalar((double)r.num_loops),
                         mio_o_scalar((double)r.num_open_chains),
                         w};
    return mio_o_struct(7, keys, values);
}

/* flip_normals(mesh, region) (roadmap 7.8.2). */
static mxArray *O_mio_flip_normals(const mxArray **a) {
    int64_t n = 0;
    mio_mesh *out = mio_flip_normals(mio_o_mesh(a[0]), mio_o_opt_string(a[1]), &n);
    if (out == NULL) mio_o_fail("flip_normals");
    const char *keys[] = {"mesh", "num_flipped"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)n)};
    return mio_o_struct(2, keys, values);
}

/* remove_islands(mesh, connectivity, min_diagonal, min_area, min_cells,
 * relative, dry_run) (roadmap 7.8.1). */
static mxArray *O_mio_remove_islands(const mxArray **a) {
    mio_remove_islands_opts opts;
    mio_remove_islands_opts_init(&opts);
    opts.connectivity = mio_o_int(a[1], "connectivity");
    opts.min_diagonal = mio_o_double(a[2], "min_diagonal");
    opts.min_area = mio_o_double(a[3], "min_area");
    opts.min_cells = (int64_t)mio_o_double(a[4], "min_cells");
    opts.relative = mio_o_bool(a[5], "relative");
    opts.dry_run = mio_o_bool(a[6], "dry_run");
    mio_remove_islands_report r;
    mio_mesh *out = mio_remove_islands(mio_o_mesh(a[0]), &opts, &r);
    if (out == NULL) mio_o_fail("remove_islands");
    const char *keys[] = {"mesh", "num_components", "num_removed", "num_cells_removed",
                          "num_points_removed"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)r.num_components),
                         mio_o_scalar((double)r.num_removed),
                         mio_o_scalar((double)r.num_cells_removed),
                         mio_o_scalar((double)r.num_points_removed)};
    return mio_o_struct(5, keys, values);
}

/* measure(mesh, spec) (roadmap 7.2): the report as its JSON text. */
static mxArray *O_mio_measure(const mxArray **a) {
    mio_measure_report r;
    mio_mesh *out = mio_measure(mio_o_mesh(a[0]), mio_o_string(a[1], "spec"), &r);
    if (out == NULL) mio_o_fail("measure");
    mxArray *js = mio_o_getbuffer(mio_measure_report_json, "measure");
    mxArray *w = mio_o_getbuffer(mio_measure_warnings, "measure");
    const char *keys[] = {"mesh",     "num_elements", "num_dimensions", "num_tolerances",
                          "num_fail", "report_json",  "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r.num_elements),
                         mio_o_scalar((double)r.num_dimensions),
                         mio_o_scalar((double)r.num_tolerances),
                         mio_o_scalar((double)r.num_fail),
                         js,
                         w};
    return mio_o_struct(7, keys, values);
}

/* align_datums(mesh, primary, secondary, origin) (roadmap 7.3.4). */
static mxArray *O_mio_align_datums(const mxArray **a) {
    double m[16];
    mio_mesh *out = mio_align_datums(mio_o_mesh(a[0]), mio_o_string(a[1], "primary"),
                                     mio_o_string(a[2], "secondary"), mio_o_opt_string(a[3]), m);
    if (out == NULL) mio_o_fail("align_datums");
    mxArray *mat = mio_o_matrix(4, 4);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) mxGetPr(mat)[i + 4 * j] = m[4 * i + j];
    const char *keys[] = {"mesh", "matrix"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mat};
    return mio_o_struct(2, keys, values);
}

/* measure_element_primitive(mesh, name) (roadmap 7.4.2). */
static mxArray *O_mio_measure_element_primitive(const mxArray **a) {
    int32_t type = 0;
    double p[10];
    mio_o_check(mio_measure_element_primitive(mio_o_mesh(a[0]), mio_o_string(a[1], "name"),
                                              &type, p),
                "measure_element_primitive");
    mxArray *params = mio_o_matrix(1, 10);
    for (int k = 0; k < 10; ++k) mxGetPr(params)[k] = p[k];
    const char *keys[] = {"type", "params"};
    mxArray *values[] = {mio_o_scalar((double)type), params};
    return mio_o_struct(2, keys, values);
}

/* write_step_elements(path, mesh, patches, segments) (roadmap 7.6.5): patches
 * a numeric vector of labels (empty: every fitted patch). */
static mxArray *O_mio_write_step_elements(const mxArray **a) {
    const mwSize n = mxIsEmpty(a[2]) ? 0 : mxGetNumberOfElements(a[2]);
    if (n > 0 && (!mxIsDouble(a[2]) || mxIsComplex(a[2])))
        mexErrMsgIdAndTxt("meshioplusplus:args", "write_step_elements: patches must be real numbers");
    int64_t *ids = (int64_t *)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int64_t));
    for (mwSize i = 0; i < n; ++i) ids[i] = (int64_t)mxGetPr(a[2])[i];
    mio_step_elements_report r;
    mio_o_check(mio_write_step_elements(mio_o_string(a[0], "path"), mio_o_mesh(a[1]),
                                        n > 0 ? ids : NULL, (int64_t)n,
                                        (int64_t)mio_o_double(a[3], "segments"), &r),
                "write_step_elements");
    mxArray *w = mio_o_getbuffer(mio_write_step_elements_warnings, "write_step_elements");
    const char *keys[] = {"num_planes", "num_spheres", "num_cylinders", "num_cones",
                          "num_tori",   "num_skipped", "warnings"};
    mxArray *values[] = {mio_o_scalar((double)r.num_planes),    mio_o_scalar((double)r.num_spheres),
                         mio_o_scalar((double)r.num_cylinders), mio_o_scalar((double)r.num_cones),
                         mio_o_scalar((double)r.num_tori),      mio_o_scalar((double)r.num_skipped),
                         w};
    return mio_o_struct(7, keys, values);
}

/* tile(mesh, directory, max_triangles, max_depth, feature_angle, scale,
 * up_axis, fields, normals, arrays, overwrite, compression) (roadmap 4.22). */
// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): C, as its neighbours
static mxArray* O_mio_tile(const mxArray** a) {
    mio_tile_opts opts;
    mio_tile_opts_init(&opts);
    opts.max_triangles = (int64_t)mio_o_double(a[2], "max_triangles");
    opts.max_depth = (int64_t)mio_o_double(a[3], "max_depth");
    opts.feature_angle = mio_o_double(a[4], "feature_angle");
    opts.scale = mio_o_double(a[5], "scale");
    opts.up_axis = (int32_t)mio_o_double(a[6], "up_axis");
    opts.fields = mio_o_bool(a[7], "fields");
    opts.normals = mio_o_bool(a[8], "normals");
    opts.overwrite = mio_o_bool(a[10], "overwrite");
    opts.compression = (int64_t)mio_o_double(a[11], "compression");
    int64_t n = 0;
    opts.arrays = mio_o_names(a[9], &n, "arrays");
    opts.num_arrays = n;
    mio_tile_report r;
    mio_o_check(mio_tile(mio_o_mesh(a[0]), mio_o_string(a[1], "directory"), &opts, &r), "tile");
    mxArray* w = mio_o_getbuffer(mio_tile_warnings, "tile");
    const char* keys[] = {
        "num_tiles",          "num_leaves",    "num_levels", "num_triangles", "num_tile_triangles",
        "num_root_triangles", "num_oversized", "num_bytes",  "root_error",    "warnings"};
    mxArray* values[] = {mio_o_scalar((double)r.num_tiles),
                         mio_o_scalar((double)r.num_leaves),
                         mio_o_scalar((double)r.num_levels),
                         mio_o_scalar((double)r.num_triangles),
                         mio_o_scalar((double)r.num_tile_triangles),
                         mio_o_scalar((double)r.num_root_triangles),
                         mio_o_scalar((double)r.num_oversized),
                         mio_o_scalar((double)r.num_bytes),
                         mio_o_scalar(r.root_error),
                         w};
    return mio_o_struct(10, keys, values);
}

/* silhouette(mesh, normal, clearance, round_angle, arc_segments, extrude,
 * region, merge_tolerance) (roadmap 7.6.3). */
static mxArray *O_mio_silhouette(const mxArray **a) {
    mio_silhouette_opts opts;
    mio_silhouette_opts_init(&opts);
    mio_o_vec3(a[1], opts.normal, "normal");
    opts.clearance = mio_o_double(a[2], "clearance");
    opts.round_angle = mio_o_double(a[3], "round_angle");
    opts.arc_segments = (int64_t)mio_o_double(a[4], "arc_segments");
    opts.extrude = mio_o_bool(a[5], "extrude");
    opts.region = mio_o_opt_string(a[6]);
    opts.merge_tolerance = mio_o_double(a[7], "merge_tolerance");
    mio_silhouette_report r;
    mio_mesh *out = mio_silhouette(mio_o_mesh(a[0]), &opts, &r);
    if (out == NULL) mio_o_fail("silhouette");
    mxArray *w = mio_o_getbuffer(mio_silhouette_warnings, "silhouette");
    const char *keys[] = {"mesh",      "num_loops", "num_outer",  "num_holes",  "num_triangles",
                          "area",      "perimeter", "min_height", "max_height", "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)r.num_loops),
                         mio_o_scalar((double)r.num_outer),
                         mio_o_scalar((double)r.num_holes),
                         mio_o_scalar((double)r.num_triangles),
                         mio_o_scalar(r.area),
                         mio_o_scalar(r.perimeter),
                         mio_o_scalar(r.min_height),
                         mio_o_scalar(r.max_height),
                         w};
    return mio_o_struct(10, keys, values);
}

/* fit_curves(sections, tolerance, snap_angle, normal, min_arc_points,
 * min_arc_sweep): `pieces` is an n x 1 struct array. */
static mxArray *O_mio_fit_curves(const mxArray **a) {
    mio_fit_curves_opts opts;
    mio_fit_curves_opts_init(&opts);
    opts.tolerance = mio_o_double(a[1], "tolerance");
    opts.snap_angle = mio_o_double(a[2], "snap_angle");
    mio_o_vec3(a[3], opts.normal, "normal");
    opts.min_arc_points = (int64_t)mio_o_double(a[4], "min_arc_points");
    opts.min_arc_sweep = mio_o_double(a[5], "min_arc_sweep");
    mio_fit_curves_report r;
    mio_mesh *out = mio_fit_curves(mio_o_mesh(a[0]), &opts, &r);
    if (out == NULL) mio_o_fail("fit_curves");
    static const char *const kFields[] = {"type",     "start",    "end",        "centre",
                                          "radius",   "sweep",    "residual",   "num_points",
                                          "chain",    "frame"};
    static const char *const kTypes[] = {"line", "arc", "circle"};
    mxArray *pieces = mxCreateStructMatrix((mwSize)r.num_pieces, 1, 10, kFields);
    for (int64_t i = 0; i < r.num_pieces; ++i) {
        mio_sketch_piece p;
        if (mio_fit_curves_piece(i, &p) != MIO_OK) mio_o_fail("fit_curves");
        mxArray *st = mio_o_matrix(1, 2), *en = mio_o_matrix(1, 2), *ce = mio_o_matrix(1, 2);
        for (int k = 0; k < 2; ++k) {
            mxGetPr(st)[k] = p.start[k];
            mxGetPr(en)[k] = p.end[k];
            mxGetPr(ce)[k] = p.centre[k];
        }
        mxSetField(pieces, (mwIndex)i, "type",
                   mio_o_str(kTypes[(p.type >= 1 && p.type <= 3) ? p.type - 1 : 0]));
        mxSetField(pieces, (mwIndex)i, "start", st);
        mxSetField(pieces, (mwIndex)i, "end", en);
        mxSetField(pieces, (mwIndex)i, "centre", ce);
        mxSetField(pieces, (mwIndex)i, "radius", mio_o_scalar(p.radius));
        mxSetField(pieces, (mwIndex)i, "sweep", mio_o_scalar(p.sweep));
        mxSetField(pieces, (mwIndex)i, "residual", mio_o_scalar(p.residual));
        mxSetField(pieces, (mwIndex)i, "num_points", mio_o_scalar((double)p.num_points));
        mxSetField(pieces, (mwIndex)i, "chain", mio_o_scalar((double)p.chain));
        mxSetField(pieces, (mwIndex)i, "frame", mio_o_scalar((double)p.frame));
    }
    mxArray *w = mio_o_getbuffer(mio_fit_curves_warnings, "fit_curves");
    const char *keys[] = {"mesh",        "pieces",       "num_lines", "num_arcs",
                          "num_circles", "max_residual", "tolerance", "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         pieces,
                         mio_o_scalar((double)r.num_lines),
                         mio_o_scalar((double)r.num_arcs),
                         mio_o_scalar((double)r.num_circles),
                         mio_o_scalar(r.max_residual),
                         mio_o_scalar(r.tolerance),
                         w};
    return mio_o_struct(8, keys, values);
}

/* sections(mesh, direction, offsets, min_length, record_parent_ids) */
static mxArray *O_mio_sections(const mxArray **a) {
    double d[3];
    mio_o_vec3(a[1], d, "direction");
    size_t n = 0;
    double *v = mio_o_doubles(a[2], &n, "offsets");
    mio_mesh *out = mio_sections(mio_o_mesh(a[0]), d, v, (int64_t)n,
                                 mio_o_double(a[3], "min_length"),
                                 mio_o_bool(a[4], "record_parent_ids"));
    if (out == NULL) mio_o_fail("sections");
    return mio_o_wrap_mesh(out);
}

/* isosurface(mesh, array, isovalues, component, record_parent_ids) */
static mxArray *O_mio_isosurface(const mxArray **a) {
    size_t n = 0;
    double *v = mio_o_doubles(a[2], &n, "isovalues");
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    int32_t how = MIO_ISOSURFACE_TETRA;
    if (n < 1) mio_o_error("isosurface", "at least one isovalue is required");
    {
        // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
        const char* m = mio_o_string(a[5], "method");
        if (strcmp(m, "tetra") == 0)
            // NOLINTNEXTLINE(bugprone-branch-clone): one name per line
            how = MIO_ISOSURFACE_TETRA;
        else if (strcmp(m, "dual") == 0)
            how = MIO_ISOSURFACE_DUAL;
        else
            // NOLINTNEXTLINE(modernize-raw-string-literal): a C source
            mio_o_error("isosurface", "meshio++: isosurface: method must be \"tetra\" or \"dual\"");
    }
    mio_mesh* out = mio_isosurface_ex(
        mio_o_mesh(a[0]), mio_o_string(a[1], "array"), v, (int)n, mio_o_int(a[3], "component"),
        mio_o_bool(a[4], "record_parent_ids"), how, mio_o_string(a[6], "gradient"));
    if (out == NULL) mio_o_fail("isosurface");
    return mio_o_wrap_mesh(out);
}

/* gradient(mesh, array, op, method, location, output, component, overwrite) */
static mxArray *O_mio_gradient(const mxArray **a) {
    int64_t skipped = 0, fallback = 0;
    mio_mesh *out = mio_gradient(mio_o_mesh(a[0]), mio_o_string(a[1], "array"),
                                 mio_o_opt_string(a[2]), mio_o_opt_string(a[3]),
                                 mio_o_opt_string(a[4]), mio_o_opt_string(a[5]),
                                 mio_o_int(a[6], "component"), mio_o_bool(a[7], "overwrite"),
                                 &skipped, &fallback);
    if (out == NULL) mio_o_fail("gradient");
    const char *names[] = {"mesh", "num_skipped", "num_fallback"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)skipped),
                         mio_o_scalar((double)fallback)};
    return mio_o_struct(3, names, values);
}

/* hessian(mesh, array, method, location, output, overwrite) */
static mxArray *O_mio_hessian(const mxArray **a) {
    int64_t skipped = 0, fallback = 0;
    mio_mesh *out = mio_hessian(mio_o_mesh(a[0]), mio_o_string(a[1], "array"),
                                mio_o_opt_string(a[2]), mio_o_opt_string(a[3]),
                                mio_o_opt_string(a[4]), mio_o_bool(a[5], "overwrite"), &skipped,
                                &fallback);
    if (out == NULL) mio_o_fail("hessian");
    const char *names[] = {"mesh", "num_skipped", "num_fallback"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)skipped),
                         mio_o_scalar((double)fallback)};
    return mio_o_struct(3, names, values);
}

/* estimate_error(mesh, array, method, marking, marking_value, output, marked,
 *                overwrite) */
static mxArray *O_mio_estimate_error(const mxArray **a) {
    double global_error = 0.0;
    int64_t skipped = 0, nmarked = 0;
    mio_mesh *out = mio_estimate_error(
        mio_o_mesh(a[0]), mio_o_string(a[1], "array"), mio_o_opt_string(a[2]),
        mio_o_opt_string(a[3]), mio_o_double(a[4], "marking_value"), mio_o_opt_string(a[5]),
        mio_o_opt_string(a[6]), mio_o_bool(a[7], "overwrite"), &global_error, &skipped,
        &nmarked);
    if (out == NULL) mio_o_fail("estimate_error");
    const char *names[] = {"mesh", "global_error", "num_skipped", "num_marked"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar(global_error),
                         mio_o_scalar((double)skipped), mio_o_scalar((double)nmarked)};
    return mio_o_struct(4, names, values);
}

/* Goes through mio_remesh_ex/mio_remesh_opts rather than the flat mio_remesh
   -- the mio_refine_ex precedent, needed because mio_remesh is a flat C
   function with no room to grow (it already changed once). Like R, this links
   the real C header, so mio_remesh_opts is used directly -- no hand-mirrored
   struct to keep in sync.

   remesh(mesh, num_clusters, subdivide, subsample_ratio, max_subdivide,
          max_iterations, max_repair_passes, metric, gradation,
          preserve_boundary, max_anisotropy) */
static mxArray *O_mio_remesh(const mxArray **a) {
    mio_remesh_opts opts;
    mio_remesh_report report;

    mio_remesh_opts_init(&opts);
    opts.num_clusters = (int64_t)mio_o_int(a[1], "num_clusters");
    opts.subdivide = (int32_t)mio_o_int(a[2], "subdivide");
    opts.max_subdivide = (int32_t)mio_o_int(a[4], "max_subdivide");
    opts.subsample_ratio = mio_o_double(a[3], "subsample_ratio");
    opts.max_iterations = (int32_t)mio_o_int(a[5], "max_iterations");
    opts.max_repair_passes = (int32_t)mio_o_int(a[6], "max_repair_passes");
    opts.metric = mio_o_opt_string(a[7]);
    opts.gradation = mio_o_double(a[8], "gradation");
    opts.preserve_boundary = mio_o_bool(a[9], "preserve_boundary") ? 1 : 0;
    opts.max_anisotropy = mio_o_double(a[10], "max_anisotropy");

    mio_mesh *out = mio_remesh_ex(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("remesh");
    const char *names[] = {"mesh", "num_clusters", "num_iterations", "subdivide_applied",
                           "num_isolated_clusters", "num_non_manifold_vertices"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)report.num_clusters),
                         mio_o_scalar((double)report.num_iterations),
                         mio_o_scalar((double)report.subdivide_applied),
                         mio_o_scalar((double)report.num_isolated_clusters),
                         mio_o_scalar((double)report.num_non_manifold_vertices)};
    return mio_o_struct(6, names, values);
}

/* compute_curvature(mesh, mean, gaussian, dual_area, include_boundary,
 *                   record_area, record_principal, region) */
static mxArray *O_mio_compute_curvature(const mxArray **a) {
    mio_curvature_opts opts;
    mio_curvature_report report;

    mio_curvature_opts_init(&opts);
    opts.mean = mio_o_bool(a[1], "mean") ? 1 : 0;
    opts.gaussian = mio_o_bool(a[2], "gaussian") ? 1 : 0;
    const char *da = mio_o_opt_string(a[3]);
    if (da != NULL && strcmp(da, "barycentric") == 0) {
        opts.dual_area = MIO_CURVATURE_BARYCENTRIC;
    } else if (da != NULL && strcmp(da, "mixed-voronoi") != 0) {
        mio_o_error("curvature",
                    "meshio++: curvature: unknown dual area '%s' "
                    "(expected 'mixed-voronoi' or 'barycentric')",
                    da);
    }
    opts.include_boundary = mio_o_bool(a[4], "include_boundary") ? 1 : 0;
    opts.record_area = mio_o_bool(a[5], "record_area") ? 1 : 0;
    opts.record_principal = mio_o_bool(a[6], "record_principal") ? 1 : 0;
    opts.region = mio_o_opt_string(a[7]);

    mio_mesh *out = mio_compute_curvature(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("curvature");
    const char *names[] = {"mesh", "quality", "num_boundary", "num_isolated",
                           "num_degenerate", "total_angle_defect"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_surface_quality(&report.quality),
                         mio_o_scalar((double)report.num_boundary),
                         mio_o_scalar((double)report.num_isolated),
                         mio_o_scalar((double)report.num_degenerate),
                         mio_o_scalar(report.total_angle_defect)};
    return mio_o_struct(6, names, values);
}

/* compute_normals(mesh, point_normals, cell_normals, weight, split_angle,
 *                 record_parent_ids, region) */
static mxArray *O_mio_compute_normals(const mxArray **a) {
    mio_normals_opts opts;
    mio_normals_report report;

    mio_normals_opts_init(&opts);
    opts.point_normals = mio_o_bool(a[1], "point_normals") ? 1 : 0;
    opts.cell_normals = mio_o_bool(a[2], "cell_normals") ? 1 : 0;
    const char *w = mio_o_opt_string(a[3]);
    if (w != NULL && strcmp(w, "area") == 0) {
        opts.weight = MIO_SDF_WEIGHT_AREA;
    } else if (w != NULL && strcmp(w, "angle") != 0) {
        mio_o_error("normals", "meshio++: normals: unknown weight '%s' (expected 'angle' or 'area')",
                    w);
    }
    /* [] means "no split"; a number is the crease angle in degrees. */
    if (!mio_o_is_null(a[4])) {
        opts.split = 1;
        opts.split_angle = mio_o_double(a[4], "split_angle");
    }
    opts.record_parent_ids = mio_o_bool(a[5], "record_parent_ids") ? 1 : 0;
    opts.region = mio_o_opt_string(a[6]);

    mio_mesh *out = mio_compute_normals(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("normals");
    const char *names[] = {"mesh", "quality", "num_isolated", "num_undefined",
                           "num_degenerate", "num_split_points", "num_added_points"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_surface_quality(&report.quality),
                         mio_o_scalar((double)report.num_isolated),
                         mio_o_scalar((double)report.num_undefined),
                         mio_o_scalar((double)report.num_degenerate),
                         mio_o_scalar((double)report.num_split_points),
                         mio_o_scalar((double)report.num_added_points)};
    return mio_o_struct(7, names, values);
}

/* feature_edges(mesh, feature_angle, feature, boundary, non_manifold,
 *               inconsistent, region) */
static mxArray *O_mio_feature_edges(const mxArray **a) {
    mio_feature_edges_opts opts;
    mio_feature_edges_report report;

    mio_feature_edges_opts_init(&opts);
    opts.feature_angle = mio_o_double(a[1], "feature_angle");
    opts.feature = mio_o_bool(a[2], "feature") ? 1 : 0;
    opts.boundary = mio_o_bool(a[3], "boundary") ? 1 : 0;
    opts.non_manifold = mio_o_bool(a[4], "non_manifold") ? 1 : 0;
    opts.inconsistent = mio_o_bool(a[5], "inconsistent") ? 1 : 0;
    opts.region = mio_o_opt_string(a[6]);

    mio_mesh *out = mio_feature_edges(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("feature_edges");
    const char *names[] = {"mesh", "num_feature", "num_boundary", "num_non_manifold",
                           "num_inconsistent"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)report.num_feature),
                         mio_o_scalar((double)report.num_boundary),
                         mio_o_scalar((double)report.num_non_manifold),
                         mio_o_scalar((double)report.num_inconsistent)};
    return mio_o_struct(5, names, values);
}

/* segment(mesh, feature_angle, normal_tolerance, curvature_tolerance,
 *         min_patch_cells, region, prefix, method, tolerance) */
static mxArray *O_mio_segment(const mxArray **a) {
    mio_segment_opts opts;
    mio_segment_report report;

    mio_segment_opts_init(&opts);
    opts.feature_angle = mio_o_double(a[1], "feature_angle");
    opts.normal_tolerance = mio_o_double(a[2], "normal_tolerance");
    opts.curvature_tolerance = mio_o_double(a[3], "curvature_tolerance");
    opts.min_patch_cells = (int64_t)mio_o_int(a[4], "min_patch_cells");
    opts.region = mio_o_opt_string(a[5]);
    opts.prefix = mio_o_opt_string(a[6]);
    {
        const char *m = mio_o_string(a[7], "method");
        if (strcmp(m, "angle") == 0)
            opts.method = MIO_SEGMENT_ANGLE;
        else if (strcmp(m, "primitive") == 0)
            opts.method = MIO_SEGMENT_PRIMITIVE;
        else
            mio_o_error("segment", "meshio++: segment: method must be \"angle\" or \"primitive\"");
    }
    opts.tolerance = mio_o_double(a[8], "tolerance");

    mio_mesh *out = mio_segment(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("segment");
    const char *names[] = {"mesh", "num_patches", "num_merged", "num_feature_edges",
                           "num_boundary_edges"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)report.num_patches),
                         mio_o_scalar((double)report.num_merged),
                         mio_o_scalar((double)report.num_feature_edges),
                         mio_o_scalar((double)report.num_boundary_edges)};
    return mio_o_struct(5, names, values);
}

/* fit_primitives(mesh, patch_data, tolerance, relative, min_inlier_fraction,
 *                types, max_iterations, region, seeds, feature_angle,
 *                rim_angle, output_region, used_points, criterion) -- `types` the bit
 * mask and `seeds` the flat x, y, z list the .m wrapper builds. */
static mxArray *O_mio_fit_primitives(const mxArray **a) {
    mio_fit_primitives_ex_opts opts;
    mio_fit_primitives_report report;

    mio_fit_primitives_ex_opts_init(&opts);
    opts.base.patch_data = mio_o_string(a[1], "patch_data");
    opts.base.tolerance = mio_o_double(a[2], "tolerance");
    opts.base.relative = mio_o_bool(a[3], "relative") ? 1 : 0;
    opts.base.min_inlier_fraction = mio_o_double(a[4], "min_inlier_fraction");
    opts.base.types = (uint32_t)mio_o_int(a[5], "types");
    opts.base.max_iterations = (int64_t)mio_o_int(a[6], "max_iterations");
    opts.region = mio_o_opt_string(a[7]);
    if (!mio_o_is_null(a[8])) {
        size_t n = 0;
        double *seeds = mio_o_doubles(a[8], &n, "seeds");
        if (n % 3 != 0) mio_o_error("fit_primitives", "`seeds` must hold x, y, z triples");
        opts.seeds = seeds;
        opts.num_seeds = (int64_t)(n / 3);
    }
    opts.feature_angle = mio_o_double(a[9], "feature_angle");
    opts.rim_angle = mio_o_double(a[10], "rim_angle");
    opts.output_region = mio_o_opt_string(a[11]);
    opts.used_points = (int32_t)mio_o_int(a[12], "used_points");
    opts.criterion = (int32_t)mio_o_int(a[13], "criterion");

    mio_mesh *out = mio_fit_primitives_ex(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("fit_primitives");
    mxArray *w = mio_o_getbuffer(mio_fit_primitives_warnings, "fit_primitives");
    const char *names[] = {"mesh",         "num_patches", "num_plane",    "num_sphere",
                           "num_cylinder", "num_cone",    "num_torus",    "num_unfitted",
                           "num_feature_cells", "warnings"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_patches),
                         mio_o_scalar((double)report.num_plane),
                         mio_o_scalar((double)report.num_sphere),
                         mio_o_scalar((double)report.num_cylinder),
                         mio_o_scalar((double)report.num_cone),
                         mio_o_scalar((double)report.num_torus),
                         mio_o_scalar((double)report.num_unfitted),
                         mio_o_scalar((double)report.num_feature_cells),
                         w};
    return mio_o_struct(10, names, values);
}

static mxArray *O_mio_has_occt(const mxArray **a) {
    (void)a;
    return mio_o_logical(mio_has_occt() != 0);
}

/* A RANSAC seed: [] takes the default; a number must be a whole number in
 * [0, 2^64), held exactly below 2^53 (Octave numbers are doubles). */
static uint64_t oc_refine_seed(const mxArray *s) {
    if (mio_o_is_null(s)) return MIO_REFINE_DEFAULT_SEED;
    if (mxGetNumberOfElements(s) != 1 || !(mxIsNumeric(s) || mxIsLogical(s)) || mxIsComplex(s)) {
        mio_o_error("ransac_seed", "`ransac_seed` must be [] or a single number");
    }
    double v = mxGetScalar(s);
    if (isnan(v) || v < 0.0 || v >= 18446744073709551616.0 || v != floor(v)) {
        mio_o_error("ransac_seed", "`ransac_seed` must be a whole number in [0, 2^64)");
    }
    return (uint64_t)v;
}

/* The mio_refine_stop code as a string. */
static const char *oc_refine_stop_name(int32_t stop) {
    switch (stop) {
    case MIO_REFINE_UNCHANGED: return "unchanged";
    case MIO_REFINE_SMALL_GAIN: return "small_gain";
    case MIO_REFINE_ITERATION_CAP: return "iteration_cap";
    case MIO_REFINE_ENERGY_ROSE: return "energy_rose";
    default: return "unknown";
    }
}

/* refine_patches(mesh, tolerance, relative, normal_weight, epsilon,
 *                feature_angle, max_iterations, min_patch_cells, ransac_seed,
 *                types, allow_split, allow_merge, prefix) */
static mxArray *O_mio_refine_patches(const mxArray **a) {
    mio_refine_patches_opts opts;
    mio_refine_patches_report report;

    mio_refine_patches_opts_init(&opts);
    opts.tolerance = mio_o_double(a[1], "tolerance");
    opts.relative = mio_o_bool(a[2], "relative") ? 1 : 0;
    opts.normal_weight = mio_o_double(a[3], "normal_weight");
    opts.epsilon = mio_o_double(a[4], "epsilon");
    opts.feature_angle = mio_o_double(a[5], "feature_angle");
    opts.max_iterations = mio_o_int64(a[6], "max_iterations");
    opts.min_patch_cells = mio_o_int64(a[7], "min_patch_cells");
    opts.ransac_seed = oc_refine_seed(a[8]);
    opts.types = (uint32_t)mio_o_int(a[9], "types");
    opts.allow_split = mio_o_bool(a[10], "allow_split") ? 1 : 0;
    opts.allow_merge = mio_o_bool(a[11], "allow_merge") ? 1 : 0;
    opts.prefix = mio_o_opt_string(a[12]);

    mio_mesh *out = mio_refine_patches(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("refine_patches");
    const char *names[] = {"mesh",
                           "num_patches",
                           "num_iterations",
                           "num_splits",
                           "num_merges",
                           "num_absorbed",
                           "num_primitive",
                           "num_freeform",
                           "num_facets",
                           "tolerance",
                           "explained_area_fraction",
                           "initial_explained_area_fraction",
                           "hausdorff_max",
                           "hausdorff_rms",
                           "initial_energy",
                           "energy",
                           "stop"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_patches),
                         mio_o_scalar((double)report.num_iterations),
                         mio_o_scalar((double)report.num_splits),
                         mio_o_scalar((double)report.num_merges),
                         mio_o_scalar((double)report.num_absorbed),
                         mio_o_scalar((double)report.num_primitive),
                         mio_o_scalar((double)report.num_freeform),
                         mio_o_scalar((double)report.num_facets),
                         mio_o_scalar(report.tolerance),
                         mio_o_scalar(report.explained_area_fraction),
                         mio_o_scalar(report.initial_explained_area_fraction),
                         mio_o_scalar(report.hausdorff_max),
                         mio_o_scalar(report.hausdorff_rms),
                         mio_o_scalar(report.initial_energy),
                         mio_o_scalar(report.energy),
                         mio_o_str(oc_refine_stop_name(report.stop))};
    return mio_o_struct(17, names, values);
}

/* The 0-based position of a keyword option in a NULL-terminated list. */
static int32_t oc_fit_cad_keyword(const mxArray *value, const char *name,
                                  const char *const *words) {
    const char *v = mio_o_string(value, name);
    for (int32_t i = 0; words[i] != NULL; ++i)
        if (strcmp(v, words[i]) == 0) return i;
    mio_o_error("fit_cad", "meshio++: fit_cad: %s: unknown value \"%s\"", name, v);
    return 0;
}

/* fit_cad(mesh, step_path, tolerance, exact_edges, types, mesh_deflection,
 *         max_demotion_rounds, freeform, freeform_degree, freeform_max_control,
 *         freeform_split, fillets, threads, merge_faces, backend,
 *         refine_segmentation, max_refine_iterations, refine_epsilon,
 *         normal_weight, allow_merge, allow_split, ransac_seed,
 *         refine_tolerance, relative_tolerance, freeform_general,
 *         freeform_tolerance, freeform_smoothing, max_freeform_poles,
 *         max_freeform_iterations, max_freeform_splits, sew_tolerance,
 *         extend_surfaces, snap_junctions, face_deviation, freeform_mode,
 *         freeform_parameterization, extraordinary_vertex, local_refine,
 *         freeform_g1_tolerance_deg, freeform_max_control_points,
 *         layout_target_patch_size, layout_max_valence_deviation,
 *         resegment_rounds, layout_snap_to_features,
 *         validate_by_surface_sampling, constrain_primitives, validation_report,
 *         validation_acceptance, freeform_fit_schedule, freeform_objective,
 *         kinematic_surfaces, freeform_g1_solve) -- 52
 *         arguments, R's order exactly. */
static mxArray *O_mio_fit_cad(const mxArray **a) {
    mio_fit_cad_opts opts;
    mio_fit_cad_opts_ex opts_ex;
    mio_fit_cad_opts_ex2 opts_ex2;
    mio_fit_cad_report report;
    mio_fit_cad_report_ex report_ex;
    mio_fit_cad_report_ex2 report_ex2;
    mio_fit_cad_report_ex3 report_ex3;
    mio_fit_cad_report_ex4 report_ex4;
    static const char *const modes[] = {"legacy", "adaptive", "network", "auto", NULL};
    static const char *const params[] = {"auto", "projection", "lscm", "harmonic", NULL};
    static const char *const evs[] = {"g0", "g1", "g1x", "g1xx", NULL};
    static const char *const refines[] = {"knots", "thb", NULL};
    static const char *const schedules[] = {"legacy", "continuation", NULL};
    static const char *const objectives[] = {"default", "pdm", "tdm", "sdm", NULL};
    static const char *const g1_solves[] = {"sweeps", "coupled", NULL};

    mio_fit_cad_opts_init(&opts);
    mio_fit_cad_opts_ex_init(&opts_ex);
    mio_fit_cad_opts_ex2_init(&opts_ex2);
    opts_ex2.freeform_mode = oc_fit_cad_keyword(a[34], "freeform_mode", modes);
    opts_ex2.freeform_parameterization =
        oc_fit_cad_keyword(a[35], "freeform_parameterization", params);
    opts_ex2.extraordinary_vertex = oc_fit_cad_keyword(a[36], "extraordinary_vertex", evs);
    opts_ex2.local_refine = oc_fit_cad_keyword(a[37], "local_refine", refines);
    opts_ex2.freeform_fit_schedule = oc_fit_cad_keyword(a[48], "freeform_fit_schedule", schedules);
    opts_ex2.freeform_objective = oc_fit_cad_keyword(a[49], "freeform_objective", objectives);
    opts_ex2.kinematic_surfaces = mio_o_bool(a[50], "kinematic_surfaces") ? 1 : 0;
    opts_ex2.freeform_g1_solve = oc_fit_cad_keyword(a[51], "freeform_g1_solve", g1_solves);
    opts_ex2.freeform_g1_tolerance_deg = mio_o_double(a[38], "freeform_g1_tolerance_deg");
    opts_ex2.freeform_max_control_points = mio_o_int64(a[39], "freeform_max_control_points");
    opts_ex2.layout_target_patch_size = mio_o_double(a[40], "layout_target_patch_size");
    opts_ex2.layout_max_valence_deviation = mio_o_int64(a[41], "layout_max_valence_deviation");
    opts_ex2.resegment_rounds = mio_o_int64(a[42], "resegment_rounds");
    opts_ex2.layout_snap_to_features = mio_o_bool(a[43], "layout_snap_to_features") ? 1 : 0;
    opts_ex2.validate_by_surface_sampling =
        mio_o_bool(a[44], "validate_by_surface_sampling") ? 1 : 0;
    opts_ex2.constrain_primitives = mio_o_bool(a[45], "constrain_primitives") ? 1 : 0;
    opts_ex2.validation_report = mio_o_bool(a[46], "validation_report") ? 1 : 0;
    opts_ex2.validation_acceptance = mio_o_bool(a[47], "validation_acceptance") ? 1 : 0;
    opts_ex.refine_segmentation = mio_o_bool(a[15], "refine_segmentation") ? 1 : 0;
    opts_ex.refine.max_iterations = mio_o_int64(a[16], "max_refine_iterations");
    opts_ex.refine.epsilon = mio_o_double(a[17], "refine_epsilon");
    opts_ex.refine.normal_weight = mio_o_double(a[18], "normal_weight");
    opts_ex.refine.allow_merge = mio_o_bool(a[19], "allow_merge") ? 1 : 0;
    opts_ex.refine.allow_split = mio_o_bool(a[20], "allow_split") ? 1 : 0;
    opts_ex.refine.ransac_seed = oc_refine_seed(a[21]);
    opts_ex.refine.tolerance = mio_o_double(a[22], "refine_tolerance");
    opts_ex.refine.relative = mio_o_bool(a[23], "relative_tolerance") ? 1 : 0;
    opts_ex.freeform_general = mio_o_bool(a[24], "freeform_general") ? 1 : 0;
    opts_ex.freeform_tolerance = mio_o_double(a[25], "freeform_tolerance");
    opts_ex.freeform_smoothing = mio_o_double(a[26], "freeform_smoothing");
    opts_ex.max_freeform_poles = mio_o_int64(a[27], "max_freeform_poles");
    opts_ex.max_freeform_iterations = mio_o_int64(a[28], "max_freeform_iterations");
    opts_ex.max_freeform_splits = mio_o_int64(a[29], "max_freeform_splits");
    opts_ex.sew_tolerance = mio_o_double(a[30], "sew_tolerance");
    opts_ex.extend_surfaces = mio_o_bool(a[31], "extend_surfaces") ? 1 : 0;
    opts_ex.snap_junctions = mio_o_bool(a[32], "snap_junctions") ? 1 : 0;
    opts_ex.face_deviation = mio_o_bool(a[33], "face_deviation") ? 1 : 0;
    opts.tolerance = mio_o_double(a[2], "tolerance");
    opts.exact_edges = mio_o_bool(a[3], "exact_edges") ? 1 : 0;
    opts.types = (uint32_t)mio_o_int(a[4], "types");
    opts.mesh_deflection = mio_o_double(a[5], "mesh_deflection");
    opts.max_demotion_rounds = (int64_t)mio_o_int(a[6], "max_demotion_rounds");
    opts.freeform = mio_o_bool(a[7], "freeform") ? 1 : 0;
    opts.freeform_degree = (int32_t)mio_o_int(a[8], "freeform_degree");
    opts.freeform_max_control = (int64_t)mio_o_int(a[9], "freeform_max_control");
    opts.freeform_split = mio_o_bool(a[10], "freeform_split") ? 1 : 0;
    opts.fillets = mio_o_bool(a[11], "fillets") ? 1 : 0;
    opts.threads = mio_o_bool(a[12], "threads") ? 1 : 0;
    opts.merge_faces = mio_o_bool(a[13], "merge_faces") ? 1 : 0;
    {
        const char *b = mio_o_string(a[14], "backend");
        if (strcmp(b, "auto") == 0)
            opts.backend = MIO_FIT_CAD_AUTO;
        else if (strcmp(b, "occt") == 0)
            opts.backend = MIO_FIT_CAD_OCCT;
        else if (strcmp(b, "native") == 0)
            opts.backend = MIO_FIT_CAD_NATIVE;
        else
            mio_o_error("fit_cad",
                        "meshio++: fit_cad: backend must be \"auto\", \"occt\" or \"native\"");
    }

    mio_mesh *out = mio_fit_cad4(mio_o_mesh(a[0]), mio_o_string(a[1], "step_path"), &opts,
                                 &opts_ex, &opts_ex2, &report, &report_ex, &report_ex2,
                                 &report_ex3, &report_ex4);
    if (out == NULL) mio_o_fail("fit_cad");
    const char *names[] = {"mesh",
                           "valid",
                           "tolerance",
                           "volume",
                           "skin_volume",
                           "volume_ratio",
                           "max_deviation",
                           "num_faces",
                           "num_plane",
                           "num_sphere",
                           "num_cylinder",
                           "num_cone",
                           "num_torus",
                           "num_faceted_faces",
                           "num_patches",
                           "num_demoted",
                           "num_exact_edges",
                           "num_approx_edges",
                           "num_solids",
                           "num_bspline",
                           "num_split_patches",
                           "num_fillet",
                           "num_helical",
                           "num_variable_fillet",
                           "num_blend",
                           "num_rounded_thread",
                           "num_vertex_blend",
                           "num_chamfer",
                           "num_conic_blend",
                           "num_tapered_thread",
                           "num_variable_pitch_thread",
                           "backend",
                           "refined",
                           "refine_iterations",
                           "num_refine_splits",
                           "num_refine_merges",
                           "initial_explained_area_fraction",
                           "explained_area_fraction",
                           "closed",
                           "num_freeform_general",
                           "num_freeform_refinements",
                           "avg_freeform_poles",
                           "num_extended_edges",
                           "num_snapped_junctions",
                           "hausdorff_max",
                           "hausdorff_rms",
                           "refinement_kept",
                           "brep_checked",
                           "freeform_mode",
                           "facet_area_fraction",
                           "num_freeform_adaptive",
                           "num_network_patches",
                           "num_network_edges",
                           "num_extraordinary_vertices",
                           "num_resegmented",
                           "num_escalations",
                           "max_g1_angle_deg",
                           "max_freeform_distance",
                           "rms_freeform_distance",
                           "num_face_records",
                           "num_constrained_primitives",
                           "num_constraint_groups",
                           "validation_reported",
                           "cad_to_mesh_max",
                           "cad_to_mesh_p95",
                           "cad_to_mesh_p99",
                           "mesh_to_cad_max",
                           "mesh_to_cad_p95",
                           "mesh_to_cad_p99",
                           "normal_deviation_max_deg",
                           "normal_deviation_p95_deg",
                           "step_round_trip_checked",
                           "step_round_trip_valid",
                           "step_round_trip_volume_ratio",
                           "total_freeform_control_points",
                           "num_extrusion",
                           "num_revolution",
                           "num_kinematic_helical",
                           "max_g1_angle_away_deg",
                           "max_g1_angle_at_ev_deg",
                           "num_coupled_regions"};
    mxArray *values[] = {
        mio_o_wrap_mesh(out),
        mio_o_logical(report.valid != 0),
        mio_o_scalar(report.tolerance),
        mio_o_scalar(report.volume),
        mio_o_scalar(report.skin_volume),
        mio_o_scalar(report.volume_ratio),
        mio_o_scalar(report.max_deviation),
        mio_o_scalar((double)report.num_faces),
        mio_o_scalar((double)report.num_plane),
        mio_o_scalar((double)report.num_sphere),
        mio_o_scalar((double)report.num_cylinder),
        mio_o_scalar((double)report.num_cone),
        mio_o_scalar((double)report.num_torus),
        mio_o_scalar((double)report.num_faceted_faces),
        mio_o_scalar((double)report.num_patches),
        mio_o_scalar((double)report.num_demoted),
        mio_o_scalar((double)report.num_exact_edges),
        mio_o_scalar((double)report.num_approx_edges),
        mio_o_scalar((double)report.num_solids),
        mio_o_scalar((double)report.num_bspline),
        mio_o_scalar((double)report.num_split_patches),
        mio_o_scalar((double)report.num_fillet),
        mio_o_scalar((double)report.num_helical),
        mio_o_scalar((double)report.num_variable_fillet),
        mio_o_scalar((double)report.num_blend),
        mio_o_scalar((double)report.num_rounded_thread),
        mio_o_scalar((double)report_ex.num_vertex_blend),
        mio_o_scalar((double)report_ex.num_chamfer),
        mio_o_scalar((double)report_ex.num_conic_blend),
        mio_o_scalar((double)report_ex.num_tapered_thread),
        mio_o_scalar((double)report_ex.num_variable_pitch_thread),
        mio_o_str(report_ex.backend == MIO_FIT_CAD_NATIVE ? "native" : "occt"),
        mio_o_logical(report_ex2.refined != 0),
        mio_o_scalar((double)report_ex2.refine_iterations),
        mio_o_scalar((double)report_ex2.num_refine_splits),
        mio_o_scalar((double)report_ex2.num_refine_merges),
        mio_o_scalar(report_ex2.initial_explained_area_fraction),
        mio_o_scalar(report_ex2.explained_area_fraction),
        mio_o_logical(report_ex2.closed != 0),
        mio_o_scalar((double)report_ex2.num_freeform_general),
        mio_o_scalar((double)report_ex2.num_freeform_refinements),
        mio_o_scalar(report_ex2.avg_freeform_poles),
        mio_o_scalar((double)report_ex2.num_extended_edges),
        mio_o_scalar((double)report_ex2.num_snapped_junctions),
        mio_o_scalar(report_ex2.hausdorff_max),
        mio_o_scalar(report_ex2.hausdorff_rms),
        mio_o_logical(report_ex2.refinement_kept != 0),
        mio_o_logical(report_ex3.brep_checked != 0),
        mio_o_str(report_ex3.freeform_mode >= 0 && report_ex3.freeform_mode <= 3
                      ? modes[report_ex3.freeform_mode]
                      : "legacy"),
        mio_o_scalar(report_ex3.facet_area_fraction),
        mio_o_scalar((double)report_ex3.num_freeform_adaptive),
        mio_o_scalar((double)report_ex3.num_network_patches),
        mio_o_scalar((double)report_ex3.num_network_edges),
        mio_o_scalar((double)report_ex3.num_extraordinary_vertices),
        mio_o_scalar((double)report_ex3.num_resegmented),
        mio_o_scalar((double)report_ex3.num_escalations),
        mio_o_scalar(report_ex3.max_g1_angle_deg),
        mio_o_scalar(report_ex3.max_freeform_distance),
        mio_o_scalar(report_ex3.rms_freeform_distance),
        mio_o_scalar((double)report_ex3.num_face_records),
        mio_o_scalar((double)report_ex3.num_constrained_primitives),
        mio_o_scalar((double)report_ex3.num_constraint_groups),
        mio_o_logical(report_ex4.validation_reported != 0),
        mio_o_scalar(report_ex4.cad_to_mesh_max),
        mio_o_scalar(report_ex4.cad_to_mesh_p95),
        mio_o_scalar(report_ex4.cad_to_mesh_p99),
        mio_o_scalar(report_ex4.mesh_to_cad_max),
        mio_o_scalar(report_ex4.mesh_to_cad_p95),
        mio_o_scalar(report_ex4.mesh_to_cad_p99),
        mio_o_scalar(report_ex4.normal_deviation_max_deg),
        mio_o_scalar(report_ex4.normal_deviation_p95_deg),
        mio_o_logical(report_ex4.step_round_trip_checked != 0),
        mio_o_logical(report_ex4.step_round_trip_valid != 0),
        mio_o_scalar(report_ex4.step_round_trip_volume_ratio),
        mio_o_scalar((double)report_ex4.total_freeform_control_points),
        mio_o_scalar((double)report_ex4.num_extrusion),
        mio_o_scalar((double)report_ex4.num_revolution),
        mio_o_scalar((double)report_ex4.num_kinematic_helical),
        mio_o_scalar(report_ex4.max_g1_angle_away_deg),
        mio_o_scalar(report_ex4.max_g1_angle_at_ev_deg),
        mio_o_scalar((double)report_ex4.num_coupled_regions)};
    return mio_o_struct(81, names, values);
}

/* --- interfaces between regions ------------------------------------------ */

/* region_adjacency(mesh, regions) -- [] or {} for every Cell region. */
static mxArray *O_mio_region_adjacency(const mxArray **a) {
    int64_t n = 0;
    mio_region_selector *selectors = NULL;
    if (!mio_o_is_null(a[1])) {
        if (!mxIsCell(a[1]) && !mxIsChar(a[1])) {
            mio_o_error("region_adjacency", "`regions` must be [] or a cell array of strings");
        }
        const char *const *names = mio_o_names(a[1], &n, "regions");
        if (n > 0) {
            selectors = (mio_region_selector *)mxCalloc((size_t)n, sizeof(*selectors));
        }
        for (int64_t i = 0; i < n; ++i) {
            mio_region_selector_init(&selectors[i], names[i]);
            selectors[i].kind = MIO_REGION_CELL;
        }
    }
    mio_mesh *out = mio_region_adjacency(mio_o_mesh(a[0]), selectors, n);
    if (out == NULL) mio_o_fail("region_adjacency");
    return mio_o_wrap_mesh(out);
}

/* These ids cross the flat C ABI in 0-based `(cell, local_facet)` pairs. The
 * region convention shifts only the cell column; facet ordinals stay 0-based.
 * One pair per ROW: (count x 2). */
static mxArray *oc_side_matrix(const int64_t *entries, int64_t count) {
    if (count < 0) count = 0;
    mxArray *out = mio_o_matrix(count, 2);
    double *dst = mxGetPr(out);
    for (int64_t i = 0; i < count; ++i) {
        dst[i] = (double)(entries[2 * i] + 1);
        dst[count + i] = (double)entries[2 * i + 1];
    }
    return out;
}

/* find_interface(mesh_a, region_a, region_b, mesh_b, mode, master,
 *                gap_tolerance, angle_tolerance, overlap_tolerance) */
static mxArray *O_mio_find_interface(const mxArray **a) {
    mio_find_interface_opts opts;
    mio_find_interface_opts_init(&opts);
    const char *mode_name = mio_o_opt_string(a[4]);
    if (mode_name != NULL && mode_name[0] != '\0') {
        if (strcmp(mode_name, "conforming") == 0)
            opts.mode = MIO_INTERFACE_CONFORMING;
        else if (strcmp(mode_name, "proximity") == 0)
            opts.mode = MIO_INTERFACE_PROXIMITY;
        else
            mio_o_error("find_interface", "`mode` must be 'conforming' or 'proximity'");
    }
    const char *master_name = mio_o_opt_string(a[5]);
    if (master_name != NULL && master_name[0] != '\0') {
        if (strcmp(master_name, "a") == 0)
            opts.master = MIO_INTERFACE_MASTER_A;
        else if (strcmp(master_name, "b") == 0)
            opts.master = MIO_INTERFACE_MASTER_B;
        else
            mio_o_error("find_interface", "`master` must be 'a' or 'b'");
    }
    opts.gap_tolerance = mio_o_double(a[6], "gap_tolerance");
    opts.angle_tolerance = mio_o_double(a[7], "angle_tolerance");
    opts.overlap_tolerance = mio_o_double(a[8], "overlap_tolerance");

    mio_region_selector selector_a, selector_b;
    mio_region_selector_init(&selector_a, mio_o_string(a[1], "region_a"));
    mio_region_selector_init(&selector_b, mio_o_string(a[2], "region_b"));
    selector_a.kind = selector_b.kind = MIO_REGION_CELL;
    const mio_mesh *b = mio_o_is_null(a[3]) ? NULL : mio_o_mesh(a[3]);
    const mio_mesh *ma = mio_o_mesh(a[0]);
    mio_find_interface_result *result =
        mio_find_interface(ma, &selector_a, b, &selector_b, &opts);
    if (result == NULL) mio_o_fail("find_interface");

    int64_t pairs = 0, unmatched_a = 0, unmatched_b = 0, count_a = 0, count_b = 0;
    double area = 0.0, max_gap = 0.0;
    if (mio_find_interface_result_report(result, &pairs, &area, &max_gap, &unmatched_a,
                                         &unmatched_b) != MIO_OK) {
        mio_find_interface_result_free(result);
        mio_o_fail("find_interface");
    }
    const int64_t *side_a = mio_find_interface_result_side_a(result, &count_a);
    const int64_t *side_b = mio_find_interface_result_side_b(result, &count_b);
    mxArray *side_a_value = oc_side_matrix(side_a, count_a);
    mxArray *side_b_value = oc_side_matrix(side_b, count_b);
    mio_mesh *out_mesh = mio_find_interface_result_take_mesh(result);
    mio_find_interface_result_free(result);
    if (out_mesh == NULL) mio_o_fail("find_interface");

    const char *names[] = {"mesh",        "num_pairs",   "area",   "max_gap",
                           "unmatched_a", "unmatched_b", "side_a", "side_b"};
    mxArray *values[] = {mio_o_wrap_mesh(out_mesh),
                         mio_o_scalar((double)pairs),
                         mio_o_scalar(area),
                         mio_o_scalar(max_gap),
                         mio_o_scalar((double)unmatched_a),
                         mio_o_scalar((double)unmatched_b),
                         side_a_value,
                         side_b_value};
    return mio_o_struct(8, names, values);
}

/* contact_pairs(slave_mesh, slave_points, master_mesh, master_cells,
 *               tolerance, require_complete) */
static mxArray *O_mio_contact_pairs(const mxArray **a) {
    mio_contact_pairs_opts opts;
    mio_contact_pairs_opts_init(&opts);
    opts.tolerance = mio_o_double(a[4], "tolerance");
    opts.require_complete = mio_o_bool(a[5], "require_complete") ? 1 : 0;
    mio_region_selector point_selector, cell_selector;
    mio_region_selector_init(&point_selector, mio_o_string(a[1], "slave_points"));
    mio_region_selector_init(&cell_selector, mio_o_string(a[3], "master_cells"));
    point_selector.kind = MIO_REGION_POINT;
    cell_selector.kind = MIO_REGION_CELL;
    const mio_mesh *master = mio_o_is_null(a[2]) ? NULL : mio_o_mesh(a[2]);
    const mio_mesh *slave = mio_o_mesh(a[0]);
    mio_contact_pairs_result *result =
        mio_contact_pairs(slave, &point_selector, master, &cell_selector, &opts);
    if (result == NULL) mio_o_fail("contact_pairs");
    int64_t count = 0, unmatched_count = 0;
    if (mio_contact_pairs_result_info(result, &count, &unmatched_count) != MIO_OK) {
        mio_contact_pairs_result_free(result);
        mio_o_fail("contact_pairs");
    }

    /* Ids 1-based (a 0 sentinel for "none"), facet ordinals 0-based, and the
     * 3-vectors one pair per ROW: (count x 3). */
    mxArray *vs = mio_o_shift_map(mio_contact_pairs_slave_point(result), count);
    mxArray *vmc = mio_o_shift_map(mio_contact_pairs_master_cell(result), count);
    mxArray *vmf = mio_o_copy_as_real(mio_contact_pairs_master_facet(result), MIO_INT64, count);
    mxArray *vms =
        mio_o_copy_as_real(mio_contact_pairs_master_subfacet(result), MIO_INT64, count);
    mxArray *vlc =
        mio_o_rows_from_c(mio_contact_pairs_local_coordinates(result), MIO_FLOAT64, count, 3, 0.0);
    mxArray *vcp =
        mio_o_rows_from_c(mio_contact_pairs_closest_point(result), MIO_FLOAT64, count, 3, 0.0);
    mxArray *vg = mio_o_copy_as_real(mio_contact_pairs_gap(result), MIO_FLOAT64, count);
    mxArray *vn = mio_o_rows_from_c(mio_contact_pairs_normal(result), MIO_FLOAT64, count, 3, 0.0);
    mxArray *vu = mio_o_shift_map(mio_contact_pairs_unmatched(result), unmatched_count);
    mio_contact_pairs_result_free(result);
    const char *names[] = {"slave_point",   "master_cell", "master_facet",
                           "master_subfacet", "local_coordinates", "closest_point",
                           "gap",           "normal",      "unmatched"};
    mxArray *values[] = {vs, vmc, vmf, vms, vlc, vcp, vg, vn, vu};
    return mio_o_struct(9, names, values);
}

/* split_interface(mesh, side, add_cohesive) */
static mxArray *O_mio_split_interface(const mxArray **a) {
    mio_split_interface_opts opts;
    mio_split_interface_opts_init(&opts);
    opts.add_cohesive = mio_o_bool(a[2], "add_cohesive") ? 1 : 0;
    mio_region_selector selector;
    mio_region_selector_init(&selector, mio_o_string(a[1], "side"));
    selector.kind = MIO_REGION_SIDE;
    int64_t duplicated = 0, cohesive = 0;
    mio_mesh *out_mesh =
        mio_split_interface(mio_o_mesh(a[0]), &selector, &opts, &duplicated, &cohesive);
    if (out_mesh == NULL) mio_o_fail("split_interface");
    const char *names[] = {"mesh", "num_duplicated_points", "num_cohesive_cells"};
    mxArray *values[] = {mio_o_wrap_mesh(out_mesh), mio_o_scalar((double)duplicated),
                         mio_o_scalar((double)cohesive)};
    return mio_o_struct(3, names, values);
}

/* --- quality gate, distances and repair ---------------------------------- */

/* check_quality(mesh, require, max_inverted, max_degenerate) */
static mxArray *O_mio_check_quality(const mxArray **a) {
    mio_quality_gate_report r;
    char buf[8192];
    buf[0] = '\0';
    mio_o_check(mio_check_quality(mio_o_mesh(a[0]), mio_o_opt_string(a[1]),
                                  (int64_t)mio_o_double(a[2], "max_inverted"),
                                  (int64_t)mio_o_double(a[3], "max_degenerate"), &r, buf,
                                  (int64_t)sizeof(buf)),
                "check_quality");
    const char *names[] = {"passed",       "num_checks",     "num_failed", "num_cells",
                           "num_inverted", "num_degenerate", "summary"};
    mxArray *values[] = {mio_o_logical(r.passed != 0),     mio_o_scalar((double)r.num_checks),
                         mio_o_scalar((double)r.num_failed), mio_o_scalar((double)r.num_cells),
                         mio_o_scalar((double)r.num_inverted),
                         mio_o_scalar((double)r.num_degenerate), mio_o_str(buf)};
    return mio_o_struct(7, names, values);
}

/* hausdorff_distance(a, b, face_samples, region_a, region_b) */
static mxArray *O_mio_hausdorff_distance(const mxArray **a) {
    mio_hausdorff_opts opts;
    mio_hausdorff_report r;

    mio_hausdorff_opts_init(&opts);
    opts.face_samples = (int64_t)mio_o_double(a[2], "face_samples");
    opts.region_a = mio_o_opt_string(a[3]);
    opts.region_b = mio_o_opt_string(a[4]);
    mio_o_check(mio_hausdorff_distance(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts, &r),
                "hausdorff_distance");
    const char *names[] = {"distance",      "a_to_b",        "b_to_a",       "mean_a_to_b",
                           "rms_a_to_b",    "mean_b_to_a",   "rms_b_to_a",   "num_samples_a",
                           "num_samples_b", "worst_point_a", "worst_point_b"};
    mxArray *values[] = {mio_o_scalar(r.distance),
                         mio_o_scalar(r.a_to_b),
                         mio_o_scalar(r.b_to_a),
                         mio_o_scalar(r.mean_a_to_b),
                         mio_o_scalar(r.rms_a_to_b),
                         mio_o_scalar(r.mean_b_to_a),
                         mio_o_scalar(r.rms_b_to_a),
                         mio_o_scalar((double)r.num_samples_a),
                         mio_o_scalar((double)r.num_samples_b),
                         mio_o_row3(r.worst_point_a),
                         mio_o_row3(r.worst_point_b)};
    return mio_o_struct(11, names, values);
}

/* --- point-cloud conditioning (roadmap 9.9) ------------------------------ */

/* filter_points(mesh, statistical_k, std_ratio, radius, min_neighbors,
 *               voxel_size, min_distance) */
static mxArray* O_mio_filter_points(const mxArray** a) {
    mio_filter_points_opts opts;
    mio_filter_points_opts_init(&opts);
    opts.statistical_k = (int64_t)mio_o_double(a[1], "statistical_k");
    opts.std_ratio = mio_o_double(a[2], "std_ratio");
    opts.radius = mio_o_double(a[3], "radius");
    opts.min_neighbors = (int64_t)mio_o_double(a[4], "min_neighbors");
    opts.voxel_size = mio_o_double(a[5], "voxel_size");
    opts.min_distance = mio_o_double(a[6], "min_distance");
    const char* vm = mio_o_string(a[7], "voxel_mode");
    if (strcmp(vm, "nearest") == 0)
        opts.voxel_mode = MIO_VOXEL_NEAREST;
    else if (strcmp(vm, "average") == 0)
        opts.voxel_mode = MIO_VOXEL_AVERAGE;
    else
        mexErrMsgIdAndTxt("meshioplusplus:invalid_arg",
                          "meshio++: filter_points: voxel_mode must be 'nearest' or 'average'");
    const mio_mesh* in = mio_o_mesh(a[0]);
    int64_t n_in = mio_mesh_num_points(in);
    int64_t* map = (int64_t*)mxCalloc((size_t)(n_in > 0 ? n_in : 1), sizeof(int64_t));
    int64_t removed[4] = {0, 0, 0, 0};
    mio_mesh* res = mio_filter_points(in, &opts, map, removed);
    if (res == NULL) {
        mxFree(map);
        mio_o_fail("filter_points");
    }
    int64_t n_out = mio_mesh_num_points(res);
    const char* names[] = {"mesh", "point_map", "num_removed", "warnings"};
    mxArray* nr = mio_o_matrix(1, 4);
    for (int k = 0; k < 4; ++k)
        mxGetPr(nr)[k] = (double)removed[k];
    mxArray* values[] = {mio_o_wrap_mesh(res), mio_o_shift_map(map, n_out), nr,
                         mio_o_getbuffer(mio_filter_points_warnings, "filter_points")};
    mxFree(map);
    return mio_o_struct(4, names, values);
}

/* subsample_points(mesh, count, method, seed, start, bounds, max_cells, record_ids) */
static mxArray* O_mio_subsample_points(const mxArray** a) {
    mio_subsample_points_opts opts;
    mio_subsample_points_opts_init(&opts);
    opts.count = (int64_t)mio_o_double(a[1], "count");
    const char* m = mio_o_string(a[2], "method");
    if (strcmp(m, "farthest") == 0)
        opts.method = MIO_SUBSAMPLE_FARTHEST;
    else if (strcmp(m, "grid") == 0)
        opts.method = MIO_SUBSAMPLE_GRID;
    else if (strcmp(m, "random") == 0)
        opts.method = MIO_SUBSAMPLE_RANDOM;
    else
        mexErrMsgIdAndTxt(
            "meshioplusplus:invalid_arg",
            "meshio++: subsample_points: method must be 'farthest', 'grid', or 'random'");
    opts.seed = (int64_t)mio_o_double(a[3], "seed");
    if (a[4] != NULL && !mxIsEmpty(a[4])) {
        int64_t s = (int64_t)mio_o_double(a[4], "start");
        opts.start = s > 0 ? s - 1 : -1;
    }
    if (a[5] != NULL && !mxIsEmpty(a[5])) {
        if (mxGetNumberOfElements(a[5]) != 6)
            mexErrMsgIdAndTxt("meshioplusplus:invalid_arg",
                              "meshio++: subsample_points: bounds must have 6 values");
        opts.has_bounds = 1;
        const double* bp = mxGetPr(a[5]);
        for (int k = 0; k < 6; ++k)
            opts.bounds[k] = bp[k];
    }
    opts.max_cells = (int64_t)mio_o_double(a[6], "max_cells");
    opts.record_ids = mio_o_bool(a[7], "record_ids") ? 1 : 0;

    const mio_mesh* in = mio_o_mesh(a[0]);
    int64_t n_in = mio_mesh_num_points(in);
    int64_t* map = (int64_t*)mxCalloc((size_t)(n_in > 0 ? n_in : 1), sizeof(int64_t));
    mio_mesh* res = mio_subsample_points(in, &opts, map);
    if (res == NULL) {
        mxFree(map);
        mio_o_fail("subsample_points");
    }
    int64_t n_out = mio_mesh_num_points(res);
    const char* names[] = {"mesh", "point_map", "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(res), mio_o_shift_map(map, n_out),
                         mio_o_getbuffer(mio_subsample_points_warnings, "subsample_points")};
    mxFree(map);
    return mio_o_struct(3, names, values);
}

/* --- the surface query handle (roadmap 9.3.2) ------------------------------ */

/* An (n x 3) matrix as a row-major (n, 3) buffer; raises when it is not one. */
static double* oc_xyz_rows(const mxArray* a, int64_t* pN, const char* what) {
    if (a == NULL || mxGetNumberOfDimensions(a) != 2 || mxGetN(a) != 3) {
        mio_o_error(what, "the matrix must be (n x 3), one row per entry");
    }
    int64_t k = 0;
    return mio_o_rows_to_c(a, pN, &k, 0.0, what);
}

static const mio_surface_query* oc_surface_query(const mxArray* a) {
    return (const mio_surface_query*)mio_o_unwrap(a, MIO_O_SURFACE_QUERY, "query");
}

static mxArray* O_mio_surface_query(const mxArray** a) {
    mio_surface_query* q = mio_surface_query_create(mio_o_mesh(a[0]), mio_o_opt_string(a[1]));
    if (q == NULL)
        mio_o_fail("surface_query");
    return mio_o_wrap(MIO_O_SURFACE_QUERY, q);
}

static mxArray* O_mio_surface_query_num_triangles(const mxArray** a) {
    const int64_t n = mio_surface_query_num_triangles(oc_surface_query(a[0]));
    if (n < 0)
        mio_o_fail("surface_query_num_triangles");
    return mio_o_scalar((double)n);
}

static mxArray* O_mio_surface_query_cast_rays(const mxArray** a) {
    const mio_surface_query* q = oc_surface_query(a[0]);
    int64_t n = 0, nd = 0;
    double* o = oc_xyz_rows(a[1], &n, "surface_query_cast_rays origins");
    double* d = oc_xyz_rows(a[2], &nd, "surface_query_cast_rays directions");
    int32_t* hit = (int32_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int32_t));
    double* distance = (double*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(double));
    double* point = (double*)mxCalloc((size_t)(3 * (n > 0 ? n : 1)), sizeof(double));
    double* normal = (double*)mxCalloc((size_t)(3 * (n > 0 ? n : 1)), sizeof(double));
    int64_t* cell = (int64_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int64_t));
    int64_t num_hits = 0;
    mio_o_check(mio_surface_query_cast_rays(q, o, n, d, nd, mio_o_double(a[3], "max_distance"), hit,
                                            distance, point, normal, cell, &num_hits),
                "surface_query_cast_rays");
    mxArray* rhit = mio_o_logical_column(n);
    mxLogical* hl = mxGetLogicals(rhit);
    mxArray* rdist = mio_o_column(n);
    for (int64_t i = 0; i < n; ++i) {
        hl[i] = hit[i] != 0;
        mxGetPr(rdist)[i] = distance[i];
    }
    const char* names[] = {"hit", "distance", "point", "normal", "cell", "num_hits"};
    mxArray* values[] = {rhit,
                         rdist,
                         mio_o_rows_from_c(point, MIO_FLOAT64, n, 3, 0.0),
                         mio_o_rows_from_c(normal, MIO_FLOAT64, n, 3, 0.0),
                         mio_o_shift_map(cell, n),
                         mio_o_scalar((double)num_hits)};
    mxFree(o);
    mxFree(d);
    mxFree(hit);
    mxFree(distance);
    mxFree(point);
    mxFree(normal);
    mxFree(cell);
    return mio_o_struct(6, names, values);
}

static mxArray* O_mio_surface_query_closest_points(const mxArray** a) {
    const mio_surface_query* q = oc_surface_query(a[0]);
    int64_t n = 0;
    double* p = oc_xyz_rows(a[1], &n, "surface_query_closest_points points");
    double* point = (double*)mxCalloc((size_t)(3 * (n > 0 ? n : 1)), sizeof(double));
    double* distance = (double*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(double));
    int64_t* cell = (int64_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int64_t));
    mio_o_check(mio_surface_query_closest_points(q, p, n, point, distance, cell),
                "surface_query_closest_points");
    mxArray* rdist = mio_o_column(n);
    for (int64_t i = 0; i < n; ++i)
        mxGetPr(rdist)[i] = distance[i];
    const char* names[] = {"point", "distance", "cell"};
    mxArray* values[] = {mio_o_rows_from_c(point, MIO_FLOAT64, n, 3, 0.0), rdist,
                         mio_o_shift_map(cell, n)};
    mxFree(p);
    mxFree(point);
    mxFree(distance);
    mxFree(cell);
    return mio_o_struct(3, names, values);
}

static mxArray* O_mio_surface_query_free(const mxArray** a) {
    if (mio_o_kind_of(a[0]) == (int)MIO_O_SURFACE_QUERY)
        mio_o_release(a[0], MIO_O_SURFACE_QUERY);
    return NULL;
}

/* --- subdivision, units, CRS and booleans (roadmap 9.1, 9.2, 9.10) ------- */

static mxArray* O_mio_subdivide_surface(const mxArray** a) {
    mio_subdivide_surface_opts opts;
    mio_subdivide_surface_opts_init(&opts);
    const char* sc = mio_o_string(a[1], "scheme");
    if (strcmp(sc, "loop") == 0)
        opts.scheme = MIO_SUBDIVIDE_LOOP;
    else if (strcmp(sc, "catmull_clark") == 0 || strcmp(sc, "catmull-clark") == 0 ||
             strcmp(sc, "catmullclark") == 0)
        opts.scheme = MIO_SUBDIVIDE_CATMULL_CLARK;
    else
        mio_o_error("subdivide_surface",
                    "meshio++: subdivide_surface: scheme must be 'loop' or 'catmull_clark'");
    opts.levels = (int32_t)mio_o_int(a[2], "levels");
    opts.crease_angle = mio_o_double(a[3], "crease_angle");
    opts.preserve_boundary = mio_o_bool(a[4], "preserve_boundary");
    opts.interpolate_point_data = mio_o_bool(a[5], "interpolate_point_data");
    opts.record_parent_ids = mio_o_bool(a[6], "record_parent_ids");
    int64_t ncrease = 0, nbound = 0;
    mio_mesh* out = mio_subdivide_surface(mio_o_mesh(a[0]), &opts, &ncrease, &nbound);
    if (out == NULL)
        mio_o_fail("subdivide_surface");
    const char* names[] = {"mesh", "num_crease_edges", "num_boundary_edges", "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)ncrease),
                         mio_o_scalar((double)nbound),
                         mio_o_getbuffer(mio_subdivide_surface_warnings, "subdivide_surface")};
    return mio_o_struct(4, names, values);
}

static mxArray* O_mio_set_field_unit(const mxArray** a) {
    mio_o_check(mio_set_field_unit(mio_o_mesh(a[0]), mio_o_string(a[1], "array"),
                                   mio_o_string(a[2], "unit")),
                "set_field_unit");
    return NULL;
}

static mxArray* O_mio_field_unit(const mxArray** a) {
    double u[8];
    int rc = mio_field_unit(mio_o_mesh(a[0]), mio_o_string(a[1], "array"), u);
    if (rc < 0)
        mio_o_fail("field_unit");
    if (rc == 0)
        return mxCreateDoubleMatrix(0, 0, mxREAL);
    mxArray* out = mxCreateDoubleMatrix(1, 8, mxREAL);
    double* p = mxGetPr(out);
    for (int k = 0; k < 8; ++k)
        p[k] = u[k];
    return out;
}

static mxArray* O_mio_convert_units(const mxArray** a) {
    int64_t n = 0;
    mio_mesh* out = mio_convert_units(mio_o_mesh(a[0]), mio_o_string(a[1], "system"),
                                      mio_o_bool(a[2], "strict"), &n);
    if (out == NULL)
        mio_o_fail("convert_units");
    const char* names[] = {"mesh", "num_arrays_converted", "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)n),
                         mio_o_getbuffer(mio_convert_units_warnings, "convert_units")};
    return mio_o_struct(3, names, values);
}

static mxArray* O_mio_mesh_crs(const mxArray** a) {
    const mio_mesh* m = mio_o_mesh(a[0]);
    int64_t n = mio_mesh_crs(m, NULL, 0);
    if (n < 0)
        mio_o_fail("mesh_crs");
    char* buf = (char*)mxCalloc((size_t)n + 1, 1);
    if (mio_mesh_crs(m, buf, n + 1) < 0) {
        mxFree(buf);
        mio_o_fail("mesh_crs");
    }
    mxArray* out = mxCreateString(buf);
    mxFree(buf);
    return out;
}

static mxArray* O_mio_set_mesh_crs(const mxArray** a) {
    mio_o_check(mio_set_mesh_crs(mio_o_mesh(a[0]), mio_o_string(a[1], "crs")), "set_mesh_crs");
    return NULL;
}

static mxArray* O_mio_convert_coordinates_crs(const mxArray** a) {
    mio_mesh* out = mio_convert_coordinates_crs(mio_o_mesh(a[0]), mio_o_string(a[1], "target_crs"));
    if (out == NULL)
        mio_o_fail("convert_coordinates_crs");
    return mio_o_wrap_mesh(out);
}

static mxArray* O_mio_has_crs_provider(const mxArray** a) {
    (void)a;
    return mio_o_logical(mio_has_crs_provider() != 0);
}

static mxArray* O_mio_mesh_boolean(const mxArray** a) {
    const char* o = mio_o_string(a[2], "op");
    int code = MIO_BOOLEAN_UNION;
    if (strcmp(o, "union") == 0)
        code = MIO_BOOLEAN_UNION;
    else if (strcmp(o, "difference") == 0)
        code = MIO_BOOLEAN_DIFFERENCE;
    else if (strcmp(o, "intersection") == 0)
        code = MIO_BOOLEAN_INTERSECTION;
    else
        mio_o_error("mesh_boolean",
                    "meshio++: mesh_boolean: op must be 'union', 'difference' or 'intersection'");
    int64_t ntri = 0;
    mio_mesh* out =
        mio_mesh_boolean(mio_o_mesh(a[0]), mio_o_mesh(a[1]), code, mio_o_opt_string(a[3]), &ntri);
    if (out == NULL)
        mio_o_fail("mesh_boolean");
    const char* names[] = {"mesh", "num_triangles"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)ntri)};
    return mio_o_struct(2, names, values);
}

static mxArray* O_mio_has_boolean_provider(const mxArray** a) {
    (void)a;
    return mio_o_logical(mio_has_boolean_provider() != 0);
}

static mxArray* O_mio_graph_partitioner_names(const mxArray** a) {
    (void)a;
    return mio_o_getbuffer(mio_graph_partitioner_names, "graph_partitioner_names");
}

/* --- ray casting and point location (roadmap 9.3) ------------------------ */

/* cast_rays(mesh, origins, directions, max_distance, region) -- `origins` is
 * (n x 3), `directions` (1 x 3) or (n x 3). */
static mxArray* O_mio_cast_rays(const mxArray** a) {
    int64_t n = 0, nd = 0;
    double* o = oc_xyz_rows(a[1], &n, "cast_rays origins");
    double* d = oc_xyz_rows(a[2], &nd, "cast_rays directions");
    mio_cast_rays_opts opts;
    mio_cast_rays_opts_init(&opts);
    opts.max_distance = mio_o_double(a[3], "max_distance");
    opts.region = mio_o_opt_string(a[4]);
    const int do_all = mio_o_bool(a[5], "all_hits");

    if (do_all) {
        opts.all_hits = 1;
        mio_cast_rays_result* res = mio_cast_rays_all(mio_o_mesh(a[0]), o, n, d, nd, &opts);
        mxFree(o);
        mxFree(d);
        if (!res)
            mio_o_fail("cast_rays");
        const int64_t nh = mio_cast_rays_result_num_hits(res);
        const int64_t* ro = mio_cast_rays_result_ray_offset(res);
        const double* dist = mio_cast_rays_result_distance(res);
        const double* pt = mio_cast_rays_result_point(res);
        const double* nm = mio_cast_rays_result_normal(res);
        const int64_t* cl = mio_cast_rays_result_cell(res);

        mxArray* rhit = mio_o_logical_column(n);
        mxLogical* hl = mxGetLogicals(rhit);
        for (int64_t i = 0; i < n; ++i)
            hl[i] = ro[i + 1] > ro[i];
        mxArray* rro = mio_o_column(n + 1);
        for (int64_t i = 0; i <= n; ++i)
            mxGetPr(rro)[i] = (double)ro[i];
        mxArray* rdist = mio_o_column(nh);
        for (int64_t i = 0; i < nh; ++i)
            mxGetPr(rdist)[i] = dist[i];
        const char* names[] = {"hit",  "distance", "point",     "normal",
                               "cell", "num_hits", "ray_offset"};
        mxArray* values[] = {rhit,
                             rdist,
                             mio_o_rows_from_c(pt, MIO_FLOAT64, nh, 3, 0.0),
                             mio_o_rows_from_c(nm, MIO_FLOAT64, nh, 3, 0.0),
                             mio_o_shift_map(cl, nh),
                             mio_o_scalar((double)nh),
                             rro};
        mio_cast_rays_result_free(res);
        return mio_o_struct(7, names, values);
    }

    int32_t* hit = (int32_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int32_t));
    double* distance = (double*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(double));
    double* point = (double*)mxCalloc((size_t)(3 * (n > 0 ? n : 1)), sizeof(double));
    double* normal = (double*)mxCalloc((size_t)(3 * (n > 0 ? n : 1)), sizeof(double));
    int64_t* cell = (int64_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int64_t));
    int64_t num_hits = 0;
    mio_o_check(mio_cast_rays(mio_o_mesh(a[0]), o, n, d, nd, &opts, hit, distance, point, normal,
                              cell, &num_hits),
                "cast_rays");

    mxArray* rhit = mio_o_logical_column(n);
    mxLogical* hl = mxGetLogicals(rhit);
    mxArray* rdist = mio_o_column(n);
    for (int64_t i = 0; i < n; ++i) {
        hl[i] = hit[i] != 0;
        mxGetPr(rdist)[i] = distance[i];
    }
    const char* names[] = {"hit", "distance", "point", "normal", "cell", "num_hits"};
    mxArray* values[] = {rhit,
                         rdist,
                         mio_o_rows_from_c(point, MIO_FLOAT64, n, 3, 0.0),
                         mio_o_rows_from_c(normal, MIO_FLOAT64, n, 3, 0.0),
                         mio_o_shift_map(cell, n),
                         mio_o_scalar((double)num_hits)};
    mxFree(o);
    mxFree(d);
    mxFree(hit);
    mxFree(distance);
    mxFree(point);
    mxFree(normal);
    mxFree(cell);
    return mio_o_struct(6, names, values);
}

/* locate_points(mesh, points, tolerance) -- `points` is (n x 3). */
static mxArray* O_mio_locate_points(const mxArray** a) {
    int64_t n = 0;
    double* p = oc_xyz_rows(a[1], &n, "locate_points points");
    mio_locate_points_opts opts;
    mio_locate_points_opts_init(&opts);
    opts.tolerance = mio_o_double(a[2], "tolerance");

    int64_t* cell = (int64_t*)mxCalloc((size_t)(n > 0 ? n : 1), sizeof(int64_t));
    int64_t* nodes = (int64_t*)mxCalloc((size_t)(4 * (n > 0 ? n : 1)), sizeof(int64_t));
    double* bary = (double*)mxCalloc((size_t)(4 * (n > 0 ? n : 1)), sizeof(double));
    int64_t located = 0;
    mio_o_check(mio_locate_points(mio_o_mesh(a[0]), p, n, &opts, cell, nodes, bary, &located),
                "locate_points");
    const char* names[] = {"cell", "nodes", "barycentric", "num_located"};
    mxArray* values[] = {mio_o_shift_map(cell, n), mio_o_rows_from_c(nodes, MIO_INT64, n, 4, 1.0),
                         mio_o_rows_from_c(bary, MIO_FLOAT64, n, 4, 0.0),
                         mio_o_scalar((double)located)};
    mxFree(p);
    mxFree(cell);
    mxFree(nodes);
    mxFree(bary);
    return mio_o_struct(4, names, values);
}

/* --- mass properties (roadmap 9.4) --------------------------------------- */

typedef struct {
    const mio_mass_report* report;
    int64_t index;
} oc_mass_ctx;

static int64_t oc_mass_kind_getter(void* c, char* buf, int64_t buflen) {
    return mio_mass_report_kind((const mio_mass_report*)c, buf, buflen);
}

static int64_t oc_mass_warnings_getter(void* c, char* buf, int64_t buflen) {
    return mio_mass_report_warnings((const mio_mass_report*)c, buf, buflen);
}

static int64_t oc_mass_name_getter(void* c, char* buf, int64_t buflen) {
    oc_mass_ctx* x = (oc_mass_ctx*)c;
    return mio_mass_report_entry_name(x->report, x->index, buf, buflen);
}

static const char* kMassFields[] = {
    "name",    "num_cells",         "measure",        "mass",          "centre",
    "inertia", "principal_moments", "principal_axes", "gyration_radii"};

static mxArray* oc_mass_row(const double* v, int64_t n) {
    mxArray* m = mio_o_matrix(1, n);
    memcpy(mxGetPr(m), v, (size_t)n * sizeof(double));
    return m;
}

/* Fill element k of a struct array with entry `index` of the report. Frees the
 * report and raises on a C API failure. */
static void oc_mass_fill(mxArray* arr, mwIndex k, mio_mass_report* report, int64_t index) {
    mio_mass_entry e;
    memset(&e, 0, sizeof(e));
    if (mio_mass_report_entry(report, index, &e) != MIO_OK) {
        mio_mass_report_free(report);
        mio_o_fail("mass_properties entry");
    }
    oc_mass_ctx ctx = {report, index};
    mxSetField(arr, k, "name", mio_o_getstring(oc_mass_name_getter, &ctx, "mass_properties name"));
    mxSetField(arr, k, "num_cells", mio_o_scalar((double)e.num_cells));
    mxSetField(arr, k, "measure", mio_o_scalar(e.measure));
    mxSetField(arr, k, "mass", mio_o_scalar(e.mass));
    mxSetField(arr, k, "centre", oc_mass_row(e.centre, 3));
    mxSetField(arr, k, "inertia", oc_mass_row(e.inertia, 6));
    mxSetField(arr, k, "principal_moments", oc_mass_row(e.principal_moments, 3));
    /* The C array is a row-major 3x3 whose column k is the axis of moment k;
     * a MATLAB matrix is column-major, so element (i, j) is axes[3 * i + j]. */
    mxArray* axes = mio_o_matrix(3, 3);
    double* ad = mxGetPr(axes);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            ad[i + 3 * j] = e.principal_axes[3 * i + j];
    mxSetField(arr, k, "principal_axes", axes);
    mxSetField(arr, k, "gyration_radii", oc_mass_row(e.gyration_radii, 3));
}

/* mass_properties(mesh, density, density_array, region, thickness, about) */
static mxArray* O_mio_mass_properties(const mxArray** a) {
    mio_mass_properties_opts opts;
    mio_mass_properties_opts_init(&opts);
    opts.density = mio_o_double(a[1], "density");
    opts.density_array = mio_o_opt_string(a[2]);
    opts.region = mio_o_opt_string(a[3]);
    opts.thickness = mio_o_double(a[4], "thickness");
    opts.about = (int32_t)mio_o_int(a[5], "about");
    mio_mass_report* report = (mio_mass_report*)mio_o_check_ptr(
        mio_mass_properties(mio_o_mesh(a[0]), &opts), "mass_properties");

    int64_t n = mio_mass_report_count(report);
    if (n < 1) {
        mio_mass_report_free(report);
        mio_o_fail("mass_properties count");
    }
    mxArray* total = mio_o_struct_array(1, 9, kMassFields);
    oc_mass_fill(total, 0, report, 0);
    mxArray* regions = mio_o_struct_array(n - 1, 9, kMassFields);
    for (int64_t i = 1; i < n; ++i)
        oc_mass_fill(regions, (mwIndex)(i - 1), report, i);
    const char* names[] = {"kind", "total", "regions", "warnings"};
    mxArray* values[] = {
        mio_o_getstring(oc_mass_kind_getter, report, "mass_properties kind"), total, regions,
        mio_o_getstring(oc_mass_warnings_getter, report, "mass_properties warnings")};
    mio_mass_report_free(report);
    return mio_o_struct(4, names, values);
}

/* repair(mesh, fix_orientation, orient_outward, fill_holes, split_non_manifold,
 *        max_hole_edges, weld_tolerance, record_provenance, fill_style) */
static mxArray *O_mio_repair(const mxArray **a) {
    mio_repair_opts opts;
    mio_repair_report report;

    mio_repair_opts_init(&opts);
    opts.fix_orientation = mio_o_bool(a[1], "fix_orientation") ? 1 : 0;
    opts.orient_outward = mio_o_bool(a[2], "orient_outward") ? 1 : 0;
    opts.fill_holes = mio_o_bool(a[3], "fill_holes") ? 1 : 0;
    opts.split_non_manifold = mio_o_bool(a[4], "split_non_manifold") ? 1 : 0;
    opts.max_hole_edges = (int64_t)mio_o_double(a[5], "max_hole_edges");
    opts.weld_tolerance = mio_o_double(a[6], "weld_tolerance");
    opts.record_provenance = mio_o_bool(a[7], "record_provenance") ? 1 : 0;
    opts.fill_style = mio_o_int(a[8], "fill_style"); /* roadmap 7.8.6 */
    opts.orient = mio_o_int(a[9], "orient");
    opts.max_hole_size = mio_o_double(a[10], "max_hole_size");
    opts.skip_refine = mio_o_bool(a[11], "refine") ? 0 : 1;

    mio_mesh *out = mio_repair(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("repair");
    const int64_t counters[] = {report.num_flipped,        report.num_components,
                                report.largest_component,  report.num_oriented_outward,
                                report.num_unorientable,   report.num_vertices_split,
                                report.num_holes_detected, report.num_holes_filled,
                                report.num_holes_skipped,  report.num_faces_added,
                                report.num_points_added,   report.points_welded};
    const char *names[] = {"mesh",
                           "quality_before",
                           "quality_after",
                           "num_flipped",
                           "num_components",
                           "largest_component",
                           "num_oriented_outward",
                           "num_unorientable",
                           "num_vertices_split",
                           "num_holes_detected",
                           "num_holes_filled",
                           "num_holes_skipped",
                           "num_faces_added",
                           "num_points_added",
                           "points_welded"};
    mxArray *values[15];
    values[0] = mio_o_wrap_mesh(out);
    values[1] = mio_o_surface_quality(&report.quality_before);
    values[2] = mio_o_surface_quality(&report.quality_after);
    for (int k = 0; k < 12; ++k) values[3 + k] = mio_o_scalar((double)counters[k]);
    return mio_o_struct(15, names, values);
}

/* shrinkwrap(mesh, target, offset, max_distance, weights, target_region,
 *            normal_weight, record_distance, record_closest_cell) */
static mxArray *O_mio_shrinkwrap(const mxArray **a) {
    mio_shrinkwrap_opts opts;
    mio_shrinkwrap_report report;

    mio_shrinkwrap_opts_init(&opts);
    opts.offset = mio_o_double(a[2], "offset");
    opts.max_distance = mio_o_double(a[3], "max_distance");
    opts.weights = mio_o_opt_string(a[4]);
    opts.target_region = mio_o_opt_string(a[5]);
    const char *nw = mio_o_opt_string(a[6]);
    if (nw != NULL && strcmp(nw, "area") == 0) {
        opts.normal_weight = MIO_SDF_WEIGHT_AREA;
    } else if (nw != NULL && strcmp(nw, "angle") != 0) {
        mio_o_error("shrinkwrap",
                    "meshio++: shrinkwrap: unknown normal weight '%s' (expected 'angle' or "
                    "'area')",
                    nw);
    }
    opts.record_distance = mio_o_bool(a[7], "record_distance") ? 1 : 0;
    opts.record_closest_cell = mio_o_bool(a[8], "record_closest_cell") ? 1 : 0;

    mio_mesh *out = mio_shrinkwrap(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts, &report);
    if (out == NULL) mio_o_fail("shrinkwrap");
    const char *names[] = {"mesh",       "quality",     "num_projected",
                           "num_missed", "num_skipped", "max_displacement"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_surface_quality(&report.quality),
                         mio_o_scalar((double)report.num_projected),
                         mio_o_scalar((double)report.num_missed),
                         mio_o_scalar((double)report.num_skipped),
                         mio_o_scalar(report.max_displacement)};
    return mio_o_struct(6, names, values);
}

/* sobolev_deform(mesh, array, length_scale, fixed_points_array, fix_boundary,
 *                record_filtered, max_iterations, tolerance) */
static mxArray *O_mio_sobolev_deform(const mxArray **a) {
    mio_sobolev_opts opts;
    mio_sobolev_report report;

    mio_sobolev_opts_init(&opts);
    opts.array = mio_o_opt_string(a[1]);
    opts.length_scale = mio_o_double(a[2], "length_scale");
    opts.fixed_points_array = mio_o_opt_string(a[3]);
    opts.fix_boundary = mio_o_bool(a[4], "fix_boundary") ? 1 : 0;
    opts.record_filtered = mio_o_bool(a[5], "record_filtered") ? 1 : 0;
    opts.max_iterations = mio_o_int(a[6], "max_iterations");
    opts.tolerance = mio_o_double(a[7], "tolerance");

    mio_mesh *out = mio_sobolev_deform(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("sobolev_deform");
    const char *names[] = {"mesh",      "num_iterations", "residual",        "converged",
                           "num_fixed", "num_isolated",   "max_displacement"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_iterations),
                         mio_o_scalar(report.residual),
                         mio_o_logical(report.converged != 0),
                         mio_o_scalar((double)report.num_fixed),
                         mio_o_scalar((double)report.num_isolated),
                         mio_o_scalar(report.max_displacement)};
    return mio_o_struct(7, names, values);
}

/* --- metrics, untangling, morphing, spectra ------------------------------ */

/* prepare_metric(mesh, arrays, output, target_vertices, norm, hmin, hmax,
 *                gradation) */
static mxArray *O_mio_prepare_metric(const mxArray **a) {
    mio_metric_opts opts;
    mio_metric_opts_init(&opts);
    int64_t n = 0;
    const char *const *names = mio_o_names(a[1], &n, "arrays");
    opts.arrays = names;
    opts.num_arrays = n;
    opts.output = mio_o_string(a[2], "output");
    opts.target_vertices = mio_o_double(a[3], "target_vertices");
    opts.norm = mio_o_double(a[4], "norm");
    opts.hmin = mio_o_double(a[5], "hmin");
    opts.hmax = mio_o_double(a[6], "hmax");
    opts.gradation = mio_o_double(a[7], "gradation");
    mio_metric_report rep;
    mio_mesh *out = mio_prepare_metric(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("prepare_metric");
    const char *keys[] = {"mesh", "complexity_before", "complexity_after", "num_graded"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar(rep.complexity_before),
                         mio_o_scalar(rep.complexity_after), mio_o_scalar((double)rep.num_graded)};
    return mio_o_struct(4, keys, values);
}

/* untangle(mesh, fix_boundary, rings, smooth, max_sweeps) */
static mxArray *O_mio_untangle(const mxArray **a) {
    mio_untangle_opts opts;
    mio_untangle_opts_init(&opts);
    opts.fix_boundary = mio_o_bool(a[1], "fix_boundary") ? 1 : 0;
    opts.rings = (int64_t)mio_o_double(a[2], "rings");
    opts.smooth = mio_o_bool(a[3], "smooth") ? 1 : 0;
    opts.max_sweeps = (int64_t)mio_o_double(a[4], "max_sweeps");
    mio_untangle_report rep;
    mio_mesh *out = mio_untangle(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("untangle");
    const char* keys[] = {"mesh",
                          "num_inverted_before",
                          "num_inverted_after",
                          "min_quality_before",
                          "min_quality_after",
                          "sweeps",
                          "num_quadratic_checked",
                          "num_quadratic_invalid"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_inverted_before),
                         mio_o_scalar((double)rep.num_inverted_after),
                         mio_o_scalar(rep.min_quality_before),
                         mio_o_scalar(rep.min_quality_after),
                         mio_o_scalar((double)rep.sweeps),
                         mio_o_scalar((double)rep.num_quadratic_checked),
                         mio_o_scalar((double)rep.num_quadratic_invalid)};
    return mio_o_struct(8, keys, values);
}

/* morph(mesh, array, fix_boundary, constrained_array, stiffening, steps,
 *       allow_inverted) */
static mxArray *O_mio_morph(const mxArray **a) {
    mio_morph_opts opts;
    mio_morph_opts_init(&opts);
    opts.array = mio_o_string(a[1], "array");
    if (!mio_o_is_null(a[3])) opts.constrained_array = mio_o_string(a[3], "constrained_array");
    opts.fix_boundary = mio_o_bool(a[2], "fix_boundary") ? 1 : 0;
    opts.stiffening = mio_o_double(a[4], "stiffening");
    opts.steps = (int64_t)mio_o_double(a[5], "steps");
    opts.allow_inverted = mio_o_bool(a[6], "allow_inverted") ? 1 : 0;
    mio_morph_report rep;
    mio_mesh *out = mio_morph(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("morph");
    const char *keys[] = {"mesh",         "num_constrained",  "num_free",
                          "num_inverted", "max_displacement", "converged"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_constrained),
                         mio_o_scalar((double)rep.num_free),
                         mio_o_scalar((double)rep.num_inverted),
                         mio_o_scalar(rep.max_displacement),
                         mio_o_logical(rep.converged != 0)};
    return mio_o_struct(6, keys, values);
}

/* laplacian_eigenmodes(mesh, num_modes, tolerance, max_iterations,
 *                      intrinsic_delaunay) */
static mxArray *O_mio_laplacian_eigenmodes(const mxArray **a) {
    mio_eigenmode_opts opts;
    mio_eigenmode_opts_init(&opts);
    opts.num_modes = (int64_t)mio_o_double(a[1], "num_modes");
    opts.tolerance = mio_o_double(a[2], "tolerance");
    opts.max_iterations = (int64_t)mio_o_double(a[3], "max_iterations");
    opts.intrinsic_delaunay = mio_o_bool(a[4], "intrinsic_delaunay") ? 1 : 0;
    mio_eigenmode_report rep;
    mio_mesh *out = mio_laplacian_eigenmodes(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("laplacian_eigenmodes");
    const char *keys[] = {"mesh", "iterations", "max_residual", "converged"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)rep.iterations),
                         mio_o_scalar(rep.max_residual), mio_o_logical(rep.converged != 0)};
    return mio_o_struct(4, keys, values);
}

static mxArray* mio_o_unpack_sparse_op(mio_sparse_operator* op, const char* who) {
    if (op == NULL)
        mio_o_fail(who);
    int64_t rows = mio_sparse_operator_rows(op);
    int64_t cols = mio_sparse_operator_cols(op);
    int64_t nnz = mio_sparse_operator_nnz(op);
    int64_t n_ip = 0, n_ix = 0, n_vl = 0;
    const int64_t* ip = mio_sparse_operator_indptr(op, &n_ip);
    const int64_t* ix = mio_sparse_operator_indices(op, &n_ix);
    const double* vl = mio_sparse_operator_values(op, &n_vl);
    mxArray* mip = mxCreateDoubleMatrix(1, (mwSize)n_ip, mxREAL);
    double* pip = mxGetPr(mip);
    for (int64_t i = 0; i < n_ip; ++i)
        pip[i] = (double)ip[i];
    mxArray* mix = mxCreateDoubleMatrix(1, (mwSize)n_ix, mxREAL);
    double* pix = mxGetPr(mix);
    for (int64_t i = 0; i < n_ix; ++i)
        pix[i] = (double)ix[i];
    mxArray* mvl = mxCreateDoubleMatrix(1, (mwSize)n_vl, mxREAL);
    if (n_vl > 0)
        memcpy(mxGetPr(mvl), vl, (size_t)n_vl * sizeof(double));
    mio_sparse_operator_free(op);
    const char* keys[] = {"rows", "cols", "nnz", "indptr", "indices", "values"};
    mxArray* vals[] = {mio_o_scalar((double)rows),
                       mio_o_scalar((double)cols),
                       mio_o_scalar((double)nnz),
                       mip,
                       mix,
                       mvl};
    return mio_o_struct(6, keys, vals);
}

static mxArray* O_mio_mesh_operator(const mxArray** a) {
    mio_mesh_operator_opts opts;
    mio_mesh_operator_opts_init(&opts);
    opts.kind = (int32_t)mio_o_double(a[1], "kind");
    opts.intrinsic_delaunay = mio_o_bool(a[2], "intrinsic_delaunay") ? 1 : 0;
    mio_sparse_operator* op = opts.intrinsic_delaunay
                                  ? mio_mesh_operator_ex(mio_o_mesh(a[0]), &opts)
                                  : mio_mesh_operator(mio_o_mesh(a[0]), opts.kind);
    return mio_o_unpack_sparse_op(op, "mesh_operator");
}

/* intrinsic_delaunay(mesh, max_flips) */
// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): a C source
static mxArray* O_mio_intrinsic_delaunay(const mxArray** a) {
    mio_intrinsic_delaunay_opts opts;
    mio_intrinsic_delaunay_opts_init(&opts);
    opts.max_flips = (int64_t)mio_o_double(a[1], "max_flips");
    mio_intrinsic_delaunay_report rep;
    mio_sparse_operator *k = NULL, *m = NULL;
    if (mio_intrinsic_delaunay(mio_o_mesh(a[0]), &opts, &k, &m, &rep) != MIO_OK)
        mio_o_fail("intrinsic_delaunay");
    const char* keys[] = {"laplacian",
                          "mass",
                          "num_flips",
                          "num_interior_edges",
                          "num_boundary_edges",
                          "num_fixed_edges",
                          "num_negative_before",
                          "num_negative_after",
                          "min_cotan_weight_before",
                          "min_cotan_weight_after",
                          "num_degenerate",
                          "converged"};
    mxArray* values[] = {mio_o_unpack_sparse_op(k, "intrinsic_delaunay"),
                         mio_o_unpack_sparse_op(m, "intrinsic_delaunay"),
                         mio_o_scalar((double)rep.num_flips),
                         mio_o_scalar((double)rep.num_interior_edges),
                         mio_o_scalar((double)rep.num_boundary_edges),
                         mio_o_scalar((double)rep.num_fixed_edges),
                         mio_o_scalar((double)rep.num_negative_before),
                         mio_o_scalar((double)rep.num_negative_after),
                         mio_o_scalar(rep.min_cotan_weight_before),
                         mio_o_scalar(rep.min_cotan_weight_after),
                         mio_o_scalar((double)rep.num_degenerate),
                         mio_o_logical(rep.converged != 0)};
    return mio_o_struct(12, keys, values);
}

// NOLINTBEGIN(misc-use-anonymous-namespace,readability-identifier-naming): a C source, O_mio_*
static mxArray* O_mio_error_metric(const mxArray** a) {
    mio_error_metric_opts opts;
    mio_error_metric_opts_init(&opts);
    opts.array = mio_o_string(a[1], "array");
    opts.target_vertices = mio_o_double(a[2], "target_vertices");
    opts.norm = mio_o_double(a[3], "norm");
    opts.hmin = mio_o_double(a[4], "hmin");
    opts.hmax = mio_o_double(a[5], "hmax");
    opts.gradation = mio_o_double(a[6], "gradation");
    opts.output = mio_o_string(a[7], "output");
    opts.overwrite = mio_o_bool(a[8], "overwrite") ? 1 : 0;
    mio_error_metric_report rep;
    mio_mesh* out = mio_error_metric(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("error_metric");

    const char* keys[] = {"mesh", "complexity", "max_anisotropy", "num_graded", "num_unrecovered"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar(rep.complexity),
                         mio_o_scalar(rep.max_anisotropy), mio_o_scalar((double)rep.num_graded),
                         mio_o_scalar((double)rep.num_unrecovered)};
    return mio_o_struct(5, keys, values);
}

static mxArray* O_mio_check_curved_jacobian(const mxArray** a) {
    mio_check_curved_jacobian_opts opts;
    mio_check_curved_jacobian_opts_init(&opts);
    opts.attach = mio_o_bool(a[1], "attach") ? 1 : 0;
    opts.tighten = mio_o_bool(a[2], "tighten") ? 1 : 0;
    opts.max_parts = (int64_t)mio_o_double(a[3], "max_parts");
    mio_check_curved_jacobian_report rep;
    mio_mesh* out = mio_check_curved_jacobian(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("check_curved_jacobian");
    const char* keys[] = {"mesh",          "num_checked", "num_valid",  "num_invalid",
                          "num_undecided", "num_skipped", "worst_cell", "min_bound",
                          "min_sampled",   "min_scaled",  "warnings"};
    mxArray* values[] = {
        mio_o_wrap_mesh(out),
        mio_o_scalar((double)rep.num_checked),
        mio_o_scalar((double)rep.num_valid),
        mio_o_scalar((double)rep.num_invalid),
        mio_o_scalar((double)rep.num_undecided),
        mio_o_scalar((double)rep.num_skipped),
        mio_o_scalar((double)rep.worst_cell),
        mio_o_scalar(rep.min_bound),
        mio_o_scalar(rep.min_sampled),
        mio_o_scalar(rep.min_scaled),
        mio_o_getbuffer(mio_check_curved_jacobian_warnings, "check_curved_jacobian")};
    return mio_o_struct(11, keys, values);
}

static mxArray* O_mio_untangle_curved(const mxArray** a) {
    mio_untangle_curved_opts opts;
    mio_untangle_curved_opts_init(&opts);
    opts.fix_boundary = mio_o_bool(a[1], "fix_boundary") ? 1 : 0;
    size_t num_mask = 0;
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const double* mask = mio_o_doubles(a[2], &num_mask, "frozen");
    if (num_mask > 0) {
        uint8_t* bytes = (uint8_t*)mxMalloc(num_mask);
        for (size_t i = 0; i < num_mask; ++i)
            bytes[i] = mask[i] != 0.0 ? 1 : 0;
        opts.frozen = bytes;
        opts.num_frozen = (int64_t)num_mask;
    }
    opts.move_corners = mio_o_bool(a[3], "move_corners") ? 1 : 0;
    opts.target = mio_o_double(a[4], "target");
    opts.max_iterations = (int64_t)mio_o_double(a[5], "max_iterations");
    opts.rings = (int64_t)mio_o_double(a[6], "rings");
    mio_untangle_curved_report rep;
    mio_mesh* out = mio_untangle_curved(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("untangle_curved");
    const char* keys[] = {
        "mesh",      "num_checked", "num_skipped",       "num_invalid_before", "num_invalid_after",
        "num_moved", "iterations",  "min_scaled_before", "min_scaled_after",   "max_displacement",
        "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_checked),
                         mio_o_scalar((double)rep.num_skipped),
                         mio_o_scalar((double)rep.num_invalid_before),
                         mio_o_scalar((double)rep.num_invalid_after),
                         mio_o_scalar((double)rep.num_moved),
                         mio_o_scalar((double)rep.iterations),
                         mio_o_scalar(rep.min_scaled_before),
                         mio_o_scalar(rep.min_scaled_after),
                         mio_o_scalar(rep.max_displacement),
                         mio_o_getbuffer(mio_untangle_curved_warnings, "untangle_curved")};
    return mio_o_struct(11, keys, values);
}

static mxArray* O_mio_sweep_path(const mxArray** a) {
    mio_sweep_path_opts opts;
    mio_sweep_path_opts_init(&opts);
    /* A matrix of points, one per row, or a mesh. */
    const mio_mesh* rail_mesh = NULL;
    if (mxIsNumeric(a[1])) {
        const size_t n = mxGetM(a[1]);
        if (mxGetN(a[1]) != 3)
            mio_o_error("sweep_path", "'rail' must be a mesh or a matrix of three columns");
        size_t count = 0;
        // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
        const double* pts = mio_o_doubles(a[1], &count, "rail");
        double* xyz = (double*)mxMalloc((3 * n + 1) * sizeof(double));
        for (size_t i = 0; i < n; ++i)
            for (size_t d = 0; d < 3; ++d)
                xyz[3 * i + d] = pts[i + d * n];
        opts.rail_points = xyz;
        opts.num_rail_points = (int64_t)n;
    } else {
        rail_mesh = mio_o_mesh(a[1]);
    }
    opts.smooth_rail = mio_o_bool(a[2], "smooth_rail") ? 1 : 0;
    opts.subdivisions = (int64_t)mio_o_double(a[3], "subdivisions");
    opts.scale_start = mio_o_double(a[4], "scale_start");
    opts.scale_end = mio_o_double(a[5], "scale_end");
    opts.twist = mio_o_double(a[6], "twist");
    opts.closed = mio_o_bool(a[7], "closed") ? 1 : 0;
    opts.cap_ends = mio_o_bool(a[8], "cap_ends") ? 1 : 0;
    mio_o_vec3(a[9], opts.up, "up");
    opts.in_place = mio_o_bool(a[10], "in_place") ? 1 : 0;
    opts.allow_folded = mio_o_bool(a[11], "allow_folded") ? 1 : 0;
    opts.record_layers = mio_o_bool(a[12], "record_layers") ? 1 : 0;
    opts.max_cells = (int64_t)mio_o_double(a[13], "max_cells");
    mio_sweep_path_report rep;
    mio_mesh* out = mio_sweep_path(mio_o_mesh(a[0]), rail_mesh, &opts, &rep);
    if (out == NULL)
        mio_o_fail("sweep_path");
    const char* keys[] = {"mesh",       "num_layers", "num_cells",         "num_hexahedra",
                          "num_wedges", "num_quads",  "num_cap_triangles", "num_flipped",
                          "num_folded", "length",     "holonomy",          "min_scaled_jacobian",
                          "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_layers),
                         mio_o_scalar((double)rep.num_cells),
                         mio_o_scalar((double)rep.num_hexahedra),
                         mio_o_scalar((double)rep.num_wedges),
                         mio_o_scalar((double)rep.num_quads),
                         mio_o_scalar((double)rep.num_cap_triangles),
                         mio_o_scalar((double)rep.num_flipped),
                         mio_o_scalar((double)rep.num_folded),
                         mio_o_scalar(rep.length),
                         mio_o_scalar(rep.holonomy),
                         mio_o_scalar(rep.min_scaled_jacobian),
                         mio_o_getbuffer(mio_sweep_path_warnings, "sweep_path")};
    return mio_o_struct(13, keys, values);
}

static mxArray* O_mio_loft(const mxArray** a) {
    mio_loft_opts opts;
    mio_loft_opts_init(&opts);
    if (!mxIsCell(a[0]) || mxGetNumberOfElements(a[0]) < 1)
        mio_o_error("loft", "`sections` must be a non-empty cell array of mio.MeshHandle objects");
    const int64_t n = (int64_t)mxGetNumberOfElements(a[0]);
    const mio_mesh** handles = (const mio_mesh**)mxMalloc((size_t)n * sizeof(mio_mesh*));
    for (int64_t i = 0; i < n; ++i)
        handles[i] = mio_o_mesh(mxGetCell(a[0], (mwIndex)i));
    opts.subdivisions_per_span = (int64_t)mio_o_double(a[1], "subdivisions_per_span");
    opts.interpolation = mio_o_string(a[2], "interpolation");
    opts.closed = mio_o_bool(a[3], "closed") ? 1 : 0;
    opts.cap_ends = mio_o_bool(a[4], "cap_ends") ? 1 : 0;
    opts.allow_folded = mio_o_bool(a[5], "allow_folded") ? 1 : 0;
    opts.record_layers = mio_o_bool(a[6], "record_layers") ? 1 : 0;
    opts.max_cells = (int64_t)mio_o_double(a[7], "max_cells");
    mio_loft_report rep;
    mio_mesh* out = mio_loft(handles, n, &opts, &rep);
    if (out == NULL)
        mio_o_fail("loft");
    const char* keys[] = {"mesh",       "num_layers", "num_cells",           "num_hexahedra",
                          "num_wedges", "num_quads",  "num_cap_triangles",   "num_flipped",
                          "num_folded", "length",     "min_scaled_jacobian", "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_layers),
                         mio_o_scalar((double)rep.num_cells),
                         mio_o_scalar((double)rep.num_hexahedra),
                         mio_o_scalar((double)rep.num_wedges),
                         mio_o_scalar((double)rep.num_quads),
                         mio_o_scalar((double)rep.num_cap_triangles),
                         mio_o_scalar((double)rep.num_flipped),
                         mio_o_scalar((double)rep.num_folded),
                         mio_o_scalar(rep.length),
                         mio_o_scalar(rep.min_scaled_jacobian),
                         mio_o_getbuffer(mio_loft_warnings, "loft")};
    return mio_o_struct(12, keys, values);
}

static mxArray* O_mio_sweep_hex(const mxArray** a) {
    mio_sweep_hex_opts opts;
    mio_sweep_hex_opts_init(&opts);
    opts.source = mio_o_string(a[1], "source");
    opts.target = mio_o_string(a[2], "target");
    opts.wall = mio_o_string(a[3], "wall");
    opts.copy_target = mio_o_bool(a[4], "copy_target") ? 1 : 0;
    opts.untangle = mio_o_bool(a[5], "untangle") ? 1 : 0;
    opts.record_layers = mio_o_bool(a[6], "record_layers") ? 1 : 0;
    opts.max_cells = (int64_t)mio_o_double(a[7], "max_cells");
    mio_sweep_hex_report rep;
    mio_mesh* out = mio_sweep_hex(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("sweep_hex");
    const char* keys[] = {"mesh",
                          "num_layers",
                          "num_loops",
                          "num_hexahedra",
                          "num_wedges",
                          "num_new_points",
                          "num_inverted_placed",
                          "num_inverted",
                          "min_scaled_jacobian",
                          "target_copied",
                          "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_layers),
                         mio_o_scalar((double)rep.num_loops),
                         mio_o_scalar((double)rep.num_hexahedra),
                         mio_o_scalar((double)rep.num_wedges),
                         mio_o_scalar((double)rep.num_new_points),
                         mio_o_scalar((double)rep.num_inverted_placed),
                         mio_o_scalar((double)rep.num_inverted),
                         mio_o_scalar(rep.min_scaled_jacobian),
                         mxCreateLogicalScalar(rep.target_copied != 0),
                         mio_o_getbuffer(mio_sweep_hex_warnings, "sweep_hex")};
    return mio_o_struct(11, keys, values);
}

static mxArray* O_mio_clean_quads(const mxArray** a) {
    mio_clean_quads_opts opts;
    mio_clean_quads_opts_init(&opts);
    opts.doublets = mio_o_bool(a[1], "doublets") ? 1 : 0;
    opts.flat_corners = mio_o_bool(a[2], "flat_corners") ? 1 : 0;
    opts.valence = mio_o_bool(a[3], "valence") ? 1 : 0;
    opts.feature_angle = mio_o_double(a[4], "feature_angle");
    opts.flat_corner_angle = mio_o_double(a[5], "flat_corner_angle");
    opts.min_quality = mio_o_double(a[6], "min_quality");
    opts.max_iterations = (int64_t)mio_o_double(a[7], "max_iterations");
    mio_clean_quads_report rep;
    mio_mesh* out = mio_clean_quads(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("clean_quads");
    const char* keys[] = {"mesh",
                          "num_doublets",
                          "num_flat_corners",
                          "num_collapsed",
                          "num_opened",
                          "num_swapped",
                          "num_doublets_left",
                          "num_irregular_before",
                          "num_irregular_after",
                          "defect_before",
                          "defect_after",
                          "iterations",
                          "min_quality_before",
                          "min_quality_after",
                          "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_doublets),
                         mio_o_scalar((double)rep.num_flat_corners),
                         mio_o_scalar((double)rep.num_collapsed),
                         mio_o_scalar((double)rep.num_opened),
                         mio_o_scalar((double)rep.num_swapped),
                         mio_o_scalar((double)rep.num_doublets_left),
                         mio_o_scalar((double)rep.num_irregular_before),
                         mio_o_scalar((double)rep.num_irregular_after),
                         mio_o_scalar((double)rep.defect_before),
                         mio_o_scalar((double)rep.defect_after),
                         mio_o_scalar((double)rep.iterations),
                         mio_o_scalar(rep.min_quality_before),
                         mio_o_scalar(rep.min_quality_after),
                         mio_o_getbuffer(mio_clean_quads_warnings, "clean_quads")};
    return mio_o_struct(15, keys, values);
}

static mxArray* O_mio_pillow_hex(const mxArray** a) {
    mio_pillow_hex_opts opts;
    mio_pillow_hex_opts_init(&opts);
    opts.region = mio_o_string(a[1], "region");
    opts.thickness = mio_o_double(a[2], "thickness");
    opts.iterations = (int64_t)mio_o_double(a[3], "iterations");
    opts.rings = (int64_t)mio_o_double(a[4], "rings");
    opts.hold_interfaces = mio_o_bool(a[5], "hold_interfaces") ? 1 : 0;
    opts.record_layer = mio_o_bool(a[6], "record_layer") ? 1 : 0;
    mio_pillow_hex_report rep;
    mio_mesh* out = mio_pillow_hex(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("pillow_hex");
    const char* keys[] = {"mesh",
                          "num_pillows",
                          "num_new_points",
                          "num_added",
                          "num_multi_face_before",
                          "num_multi_face_after",
                          "min_scaled_jacobian_before",
                          "min_scaled_jacobian_after",
                          "warnings"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_pillows),
                         mio_o_scalar((double)rep.num_new_points),
                         mio_o_scalar((double)rep.num_added),
                         mio_o_scalar((double)rep.num_multi_face_before),
                         mio_o_scalar((double)rep.num_multi_face_after),
                         mio_o_scalar(rep.min_scaled_jacobian_before),
                         mio_o_scalar(rep.min_scaled_jacobian_after),
                         mio_o_getbuffer(mio_pillow_hex_warnings, "pillow_hex")};
    return mio_o_struct(9, keys, values);
}

static mxArray* O_mio_vortex_criteria(const mxArray** a) {
    mio_vortex_criteria_opts opts;
    mio_vortex_criteria_opts_init(&opts);
    opts.velocity = mio_o_string(a[1], "velocity");
    opts.criteria = mio_o_names(a[2], &opts.num_criteria, "criteria");
    opts.method = mio_o_string(a[3], "method");
    opts.location = mio_o_string(a[4], "location");
    opts.viscosity = mio_o_double(a[5], "viscosity");
    opts.wall_regions = mio_o_names(a[6], &opts.num_wall_regions, "wall_regions");
    opts.wall_facets = mio_o_bool(a[7], "wall_facets") ? 1 : 0;
    opts.overwrite = mio_o_bool(a[8], "overwrite") ? 1 : 0;
    mio_vortex_criteria_report rep;
    mio_mesh* out = mio_vortex_criteria(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("vortex_criteria");
    mxArray* s_wall_force = mxCreateDoubleMatrix(1, 3, mxREAL);
    for (int i = 0; i < 3; ++i)
        mxGetPr(s_wall_force)[i] = rep.wall_force[i];
    const char* keys[] = {
        "mesh",      "num_skipped", "num_fallback", "num_wall_facets", "num_wall_skipped",
        "wall_area", "wall_force"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_skipped),
                         mio_o_scalar((double)rep.num_fallback),
                         mio_o_scalar((double)rep.num_wall_facets),
                         mio_o_scalar((double)rep.num_wall_skipped),
                         mio_o_scalar(rep.wall_area),
                         s_wall_force};
    return mio_o_struct(7, keys, values);
}

static mxArray* O_mio_vector_field_topology(const mxArray** a) {
    mio_vector_field_topology_opts opts;
    mio_vector_field_topology_opts_init(&opts);
    opts.array = mio_o_string(a[1], "array");
    opts.tolerance = mio_o_double(a[2], "tolerance");
    opts.max_iterations = (int64_t)mio_o_double(a[3], "max_iterations");
    opts.merge_tolerance = mio_o_double(a[4], "merge_tolerance");
    opts.center_tolerance = mio_o_double(a[5], "center_tolerance");
    opts.offset = mio_o_double(a[6], "offset");
    opts.max_length = mio_o_double(a[7], "max_length");
    opts.max_steps = (int64_t)mio_o_double(a[8], "max_steps");
    opts.separatrices = mio_o_bool(a[9], "separatrices") ? 1 : 0;
    mio_vector_field_topology_report rep;
    mio_mesh* out = mio_vector_field_topology(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("vector_field_topology");

    const char* keys[] = {"mesh",
                          "num_attracting_nodes",
                          "num_repelling_nodes",
                          "num_attracting_foci",
                          "num_repelling_foci",
                          "num_saddles",
                          "num_centers",
                          "num_degenerate",
                          "num_separatrices",
                          "num_connected",
                          "num_skipped"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_attracting_nodes),
                         mio_o_scalar((double)rep.num_repelling_nodes),
                         mio_o_scalar((double)rep.num_attracting_foci),
                         mio_o_scalar((double)rep.num_repelling_foci),
                         mio_o_scalar((double)rep.num_saddles),
                         mio_o_scalar((double)rep.num_centers),
                         mio_o_scalar((double)rep.num_degenerate),
                         mio_o_scalar((double)rep.num_separatrices),
                         mio_o_scalar((double)rep.num_connected),
                         mio_o_scalar((double)rep.num_skipped)};
    return mio_o_struct(11, keys, values);
}

static mxArray* O_mio_helmholtz_hodge(const mxArray** a) {
    mio_helmholtz_hodge_opts opts;
    mio_helmholtz_hodge_opts_init(&opts);
    opts.array = mio_o_string(a[1], "array");
    opts.location = mio_o_string(a[2], "location");
    opts.star = mio_o_string(a[3], "star");
    opts.tolerance = mio_o_double(a[4], "tolerance");
    opts.overwrite = mio_o_bool(a[5], "overwrite") ? 1 : 0;
    mio_helmholtz_hodge_report rep;
    mio_mesh* out = mio_helmholtz_hodge(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL)
        mio_o_fail("helmholtz_hodge");

    const char* keys[] = {"mesh",           "energy",          "energy_exact",
                          "energy_coexact", "energy_harmonic", "num_edges",
                          "num_clamped"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar(rep.energy),
                         mio_o_scalar(rep.energy_exact),
                         mio_o_scalar(rep.energy_coexact),
                         mio_o_scalar(rep.energy_harmonic),
                         mio_o_scalar((double)rep.num_edges),
                         mio_o_scalar((double)rep.num_clamped)};
    return mio_o_struct(7, keys, values);
}

static mxArray* O_mio_mortar_interface(const mxArray** a) {
    mio_mortar_interface_opts opts;
    mio_mortar_interface_opts_init(&opts);
    opts.slave_region = mio_o_string(a[2], "slave_region");
    opts.master_region = mio_o_string(a[3], "master_region");
    opts.basis = mio_o_string(a[4], "basis");
    opts.max_gap = mio_o_double(a[5], "max_gap");
    opts.normal_angle = mio_o_double(a[6], "normal_angle");
    opts.order = (int64_t)mio_o_double(a[7], "order");
    opts.return_quadrature = mio_o_bool(a[8], "return_quadrature") ? 1 : 0;
    mio_mortar_interface_report rep;
    mio_sparse_operator *d = NULL, *m = NULL, *p = NULL;
    mio_mesh* cloud = NULL;
    if (mio_mortar_interface(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts, &d, &m, &p, &cloud, &rep) !=
        MIO_OK)
        mio_o_fail("mortar_interface");

    const char* keys[] = {"d",
                          "m",
                          "p",
                          "quadrature",
                          "num_slave_facets",
                          "num_master_facets",
                          "num_pairs",
                          "num_quadrature",
                          "num_partial",
                          "num_uncovered",
                          "num_lumped",
                          "slave_area",
                          "master_area",
                          "overlap_area",
                          "gap",
                          "max_gap"};
    mxArray* values[] = {
        mio_o_unpack_sparse_op(d, "mortar_interface"),
        mio_o_unpack_sparse_op(m, "mortar_interface"),
        mio_o_unpack_sparse_op(p, "mortar_interface"),
        cloud != NULL ? mio_o_wrap_mesh(cloud) : mxCreateDoubleMatrix(0, 0, mxREAL),
        mio_o_scalar((double)rep.num_slave_facets),
        mio_o_scalar((double)rep.num_master_facets),
        mio_o_scalar((double)rep.num_pairs),
        mio_o_scalar((double)rep.num_quadrature),
        mio_o_scalar((double)rep.num_partial),
        mio_o_scalar((double)rep.num_uncovered),
        mio_o_scalar((double)rep.num_lumped),
        mio_o_scalar(rep.slave_area),
        mio_o_scalar(rep.master_area),
        mio_o_scalar(rep.overlap_area),
        mio_o_scalar(rep.gap),
        mio_o_scalar(rep.max_gap)};
    return mio_o_struct(16, keys, values);
}

/* `count` rows of `width` 0-based ids as a matrix. */
static mxArray* odec_rows(const int64_t* ids, int64_t count, int width) {
    mxArray* out = mxCreateDoubleMatrix((mwSize)count, (mwSize)width, mxREAL);
    double* to = mxGetPr(out);
    for (int64_t i = 0; i < count; ++i)
        for (int k = 0; k < width; ++k)
            to[i + (int64_t)k * count] = (double)ids[i * width + k];
    return out;
}

static mxArray* O_mio_dec_operators(const mxArray** a) {
    mio_dec_operators_opts opts;
    mio_dec_operators_opts_init(&opts);
    opts.star = mio_o_string(a[1], "star");
    opts.positive = mio_o_bool(a[2], "positive") ? 1 : 0;
    mio_dec* dec = mio_dec_operators(mio_o_mesh(a[0]), &opts);
    if (dec == NULL)
        mio_o_fail("dec_operators");
    static const char* keys[] = {"edges", "faces", "d0",    "d1",  "d2",          "star0",
                                 "star1", "star2", "star3", "dim", "num_clamped", "num_degenerate"};
    mxArray* values[12];
    int64_t n = 0;
    const int64_t* ids = mio_dec_edges(dec, &n);
    values[0] = odec_rows(ids, n, 2);
    ids = mio_dec_faces(dec, &n);
    values[1] = odec_rows(ids, n, 3);
    for (int k = 0; k < 3; ++k)
        values[2 + k] = mio_o_unpack_sparse_op(mio_dec_derivative(dec, k), "dec_operators");
    for (int k = 0; k < 4; ++k) {
        const double* diagonal = mio_dec_star(dec, k, &n);
        values[5 + k] = mxCreateDoubleMatrix((mwSize)n, 1, mxREAL);
        if (n > 0)
            memcpy(mxGetPr(values[5 + k]), diagonal, (size_t)n * sizeof(double));
    }
    values[9] = mio_o_scalar((double)mio_dec_dim(dec));
    values[10] = mio_o_scalar((double)mio_dec_num_clamped(dec));
    values[11] = mio_o_scalar((double)mio_dec_num_degenerate(dec));
    mio_dec_free(dec);
    return mio_o_struct(12, keys, values);
}
// NOLINTEND(misc-use-anonymous-namespace,readability-identifier-naming)

static mxArray* O_mio_smooth_field(const mxArray** a) {
    mio_smooth_field_opts opts;
    mio_smooth_field_opts_init(&opts);
    char* arr = mio_o_string(a[1], "array");
    char* out_name = mio_o_string(a[2], "output");
    opts.array = arr;
    opts.output = out_name[0] ? out_name : NULL;
    opts.length = mio_o_double(a[3], "length");
    opts.tolerance = mio_o_double(a[4], "tolerance");
    opts.max_iterations = (int64_t)mio_o_double(a[5], "max_iterations");
    mio_smooth_field_report rep;
    mio_mesh* out = mio_smooth_field(mio_o_mesh(a[0]), &opts, &rep);
    mxFree(arr);
    mxFree(out_name);
    if (out == NULL)
        mio_o_fail("smooth_field");
    const char* keys[] = {"mesh", "num_degenerate", "iterations", "converged"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)rep.num_degenerate),
                         mio_o_scalar((double)rep.iterations), mio_o_logical(rep.converged != 0)};
    return mio_o_struct(4, keys, values);
}

static mxArray* O_mio_streamlines(const mxArray** a) {
    mio_streamlines_opts opts;
    mio_streamlines_opts_init(&opts);
    char* arr = mio_o_string(a[1], "array");
    opts.array = arr;
    opts.seeds = (int64_t)mio_o_double(a[2], "seeds");
    opts.direction = (int32_t)mio_o_double(a[3], "direction");
    opts.integrator = (int32_t)mio_o_double(a[4], "integrator");
    opts.max_length = mio_o_double(a[5], "max_length");
    opts.step = mio_o_double(a[6], "step");
    opts.max_steps = (int64_t)mio_o_double(a[7], "max_steps");
    opts.tolerance = mio_o_double(a[8], "tolerance");
    mio_streamlines_report* rep = NULL;
    mio_mesh* out = mio_streamlines(mio_o_mesh(a[0]), &opts, &rep);
    mxFree(arr);
    if (out == NULL)
        mio_o_fail("streamlines");
    int64_t n_lines = rep ? mio_streamlines_report_num_lines(rep) : 0;
    if (rep)
        mio_streamlines_report_free(rep);
    const char* keys[] = {"mesh", "num_lines"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)n_lines)};
    return mio_o_struct(2, keys, values);
}

static mxArray* O_mio_transfer_operator(const mxArray** a) {
    mio_transfer_operator_opts opts;
    mio_transfer_operator_opts_init(&opts);
    opts.mode = (int32_t)mio_o_double(a[2], "mode");
    opts.transpose = mio_o_bool(a[3], "transpose") ? 1 : 0;
    opts.tolerance = mio_o_double(a[4], "tolerance");
    opts.fallback_nearest = mio_o_bool(a[5], "fallback_nearest") ? 1 : 0;
    mio_sparse_operator* op = mio_transfer_operator(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts);
    return mio_o_unpack_sparse_op(op, "transfer_operator");
}

static mxArray* O_mio_attach_fvm_quality(const mxArray** a) {
    mio_mesh* out = mio_attach_fvm_quality(mio_o_mesh(a[0]));
    if (out == NULL)
        mio_o_fail("attach_fvm_quality");
    return mio_o_wrap_mesh(out);
}

/* --- registration, point clouds, hulls ----------------------------------- */

/* register_rigid(source, target, method, max_iterations, tolerance,
 *                max_distance, initial, initial_mode, symmetric_check,
 *                source_region, target_region, adaptive_trim) */
static mxArray *O_mio_register_rigid(const mxArray **a) {
    mio_registration_ex_opts opts;
    mio_registration_ex_opts_init(&opts);
    const char *m = mio_o_string(a[2], "method");
    if (strcmp(m, "point_to_plane") == 0) {
        opts.base.method = MIO_REGISTER_POINT_TO_PLANE;
    } else if (strcmp(m, "point_to_point") != 0) {
        mio_o_error("register_rigid", "`method` must be \"point_to_point\" or \"point_to_plane\"");
    }
    opts.base.max_iterations = (int64_t)mio_o_double(a[3], "max_iterations");
    opts.base.tolerance = mio_o_double(a[4], "tolerance");
    opts.base.max_distance = mio_o_double(a[5], "max_distance");
    if (!mio_o_is_null(a[6])) {
        double x[16];
        oc_vec_exact(a[6], x, 16, "register_rigid", "`initial` must be a 4 x 4 matrix");
        /* Octave stores column-major: element (i, j) at j * 4 + i */
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) opts.base.initial[4 * i + j] = x[j * 4 + i];
    }
    const char *im = mio_o_string(a[7], "initial");
    if (strcmp(im, "auto") == 0) {
        opts.initial_mode = MIO_REGISTER_INITIAL_AUTO;
    } else if (strcmp(im, "matrix") != 0) {
        mio_o_error("register_rigid", "`initial` must be a 4 x 4 matrix, [] or \"auto\"");
    }
    opts.symmetric_check = mio_o_bool(a[8], "symmetric_check");
    opts.source_region = mio_o_opt_string(a[9]);
    opts.target_region = mio_o_opt_string(a[10]);
    opts.adaptive_trim = mio_o_double(a[11], "adaptive_trim");
    mio_registration_report rep;
    if (mio_register_rigid_ex(mio_o_mesh(a[0]), mio_o_mesh(a[1]), &opts, &rep) != MIO_OK)
        mio_o_fail("register_rigid");
    mxArray *mat = mio_o_matrix(4, 4);
    double *dst = mxGetPr(mat);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) dst[j * 4 + i] = rep.matrix[4 * i + j];
    mxArray *cands = mio_o_column(rep.num_candidates);
    if (rep.num_candidates > 0)
        mio_register_rigid_candidates(mxGetPr(cands), rep.num_candidates);
    mxArray *w = mio_o_getbuffer(mio_register_rigid_warnings, "register_rigid");
    const char *keys[] = {"matrix",       "initial_rms",      "rms",          "iterations",
                          "num_pairs",    "converged",        "num_rejected", "chosen_candidate",
                          "candidate_rms", "warnings"};
    mxArray *values[] = {mat,
                         mio_o_scalar(rep.initial_rms),
                         mio_o_scalar(rep.rms),
                         mio_o_scalar((double)rep.iterations),
                         mio_o_scalar((double)rep.num_pairs),
                         mio_o_logical(rep.converged != 0),
                         mio_o_scalar((double)rep.num_rejected),
                         mio_o_scalar((double)rep.chosen_candidate),
                         cands,
                         w};
    return mio_o_struct(10, keys, values);
}

/* register_landmarks(source, target, weights): n x 3 matrices, weights [] or n. */
static mxArray *O_mio_register_landmarks(const mxArray **a) {
    int64_t ns = 0, cs = 0, nt = 0, ct = 0;
    double *src = mio_o_rows_to_c(a[0], &ns, &cs, 0.0, "source");
    double *dst = mio_o_rows_to_c(a[1], &nt, &ct, 0.0, "target");
    if (cs != 3 || ct != 3 || ns != nt)
        mio_o_error("register_landmarks", "`source` and `target` must be n x 3 matrices");
    const double *w = NULL;
    if (!mio_o_is_null(a[2])) {
        size_t nw = 0;
        w = mio_o_doubles(a[2], &nw, "weights");
        if ((int64_t)nw != ns)
            mio_o_error("register_landmarks", "`weights` must have one entry per pair");
    }
    mxArray *res = mio_o_column(ns);
    double m[16], rms = 0.0;
    if (mio_register_landmarks(src, dst, w, ns, m, ns > 0 ? mxGetPr(res) : NULL, &rms) != MIO_OK)
        mio_o_fail("register_landmarks");
    mxArray *mat = mio_o_matrix(4, 4);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) mxGetPr(mat)[j * 4 + i] = m[4 * i + j];
    const char *keys[] = {"matrix", "residuals", "rms"};
    mxArray *values[] = {mat, res, mio_o_scalar(rms)};
    return mio_o_struct(3, keys, values);
}

/* find_symmetry_plane(mesh, seed_origin, seed_normal, tolerance, min_share,
 *                     max_samples) */
static mxArray *O_mio_find_symmetry_plane(const mxArray **a) {
    mio_symmetry_plane_opts opts;
    mio_symmetry_plane_opts_init(&opts);
    if (!mio_o_is_null(a[1]) || !mio_o_is_null(a[2])) {
        mio_o_vecn(a[1], opts.seed_origin, 3, "seed origin");
        mio_o_vecn(a[2], opts.seed_normal, 3, "seed normal");
    }
    opts.tolerance = mio_o_double(a[3], "tolerance");
    opts.min_share = mio_o_double(a[4], "min_share");
    opts.max_samples = (int64_t)mio_o_double(a[5], "max_samples");
    mio_symmetry_plane_report r;
    if (mio_find_symmetry_plane(mio_o_mesh(a[0]), &opts, &r) != MIO_OK)
        mio_o_fail("find_symmetry_plane");
    mxArray *o = mio_o_matrix(1, 3);
    mxArray *nn = mio_o_matrix(1, 3);
    for (int k = 0; k < 3; ++k) {
        mxGetPr(o)[k] = r.origin[k];
        mxGetPr(nn)[k] = r.normal[k];
    }
    const char *keys[] = {"origin", "normal", "rms", "share", "tolerance", "chosen_candidate"};
    mxArray *values[] = {o,
                         nn,
                         mio_o_scalar(r.rms),
                         mio_o_scalar(r.share),
                         mio_o_scalar(r.tolerance),
                         mio_o_scalar((double)r.chosen_candidate)};
    return mio_o_struct(6, keys, values);
}

/* auto_align(mesh, angle_tolerance, subdivisions, region, rotate_vector_data) */
static mxArray *O_mio_auto_align(const mxArray **a) {
    mio_auto_align_opts opts;
    mio_auto_align_opts_init(&opts);
    opts.angle_tolerance = mio_o_double(a[1], "angle_tolerance");
    opts.subdivisions = (int64_t)mio_o_double(a[2], "subdivisions");
    opts.region = mio_o_opt_string(a[3]);
    opts.rotate_vector_data = mio_o_bool(a[4], "rotate_vector_data");
    mio_auto_align_report r;
    mio_mesh *out = mio_auto_align(mio_o_mesh(a[0]), &opts, &r);
    if (out == NULL) mio_o_fail("auto_align");
    mxArray *mat = mio_o_matrix(4, 4);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) mxGetPr(mat)[j * 4 + i] = r.matrix[4 * i + j];
    mxArray *pr = mio_o_matrix(1, 3);
    mxArray *se = mio_o_matrix(1, 3);
    for (int k = 0; k < 3; ++k) {
        mxGetPr(pr)[k] = r.primary[k];
        mxGetPr(se)[k] = r.secondary[k];
    }
    const char *keys[] = {"mesh",  "matrix",     "mode",       "primary",     "secondary",
                          "share", "face_share", "axis_share", "opening_area"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mat,
                         mio_o_str(r.mode == MIO_AUTO_ALIGN_AXIS ? "axis" : "face"),
                         pr,
                         se,
                         mio_o_scalar(r.share),
                         mio_o_scalar(r.face_share),
                         mio_o_scalar(r.axis_share),
                         mio_o_scalar(r.opening_area)};
    return mio_o_struct(9, keys, values);
}

/* estimate_normals(mesh, k, orientation, viewpoint, record_variation) */
static mxArray *O_mio_estimate_normals(const mxArray **a) {
    mio_point_normals_opts opts;
    mio_point_normals_opts_init(&opts);
    opts.k = (int64_t)mio_o_double(a[1], "k");
    const char *o = mio_o_string(a[2], "orientation");
    if (strcmp(o, "consistent") == 0) {
        opts.orientation = MIO_NORMALS_CONSISTENT;
    } else if (strcmp(o, "viewpoint") == 0) {
        opts.orientation = MIO_NORMALS_VIEWPOINT;
    } else if (strcmp(o, "none") == 0) {
        opts.orientation = MIO_NORMALS_NONE;
    } else {
        mio_o_error("estimate_normals",
                    "`orientation` must be \"consistent\", \"viewpoint\" or \"none\"");
    }
    oc_vec_exact(a[3], opts.viewpoint, 3, "estimate_normals", "`viewpoint` takes three numbers");
    opts.record_variation = mio_o_bool(a[4], "record_variation") ? 1 : 0;
    int64_t nd = 0, nc = 0;
    mio_mesh *out = mio_estimate_normals(mio_o_mesh(a[0]), &opts, &nd, &nc);
    if (out == NULL) mio_o_fail("estimate_normals");
    const char *keys[] = {"mesh", "num_degenerate", "num_components"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)nd), mio_o_scalar((double)nc)};
    return mio_o_struct(3, keys, values);
}

/* reconstruct_surface(mesh, normals, k, cell_size, resolution, max_distance,
 *                     estimate_normals, normals_k, max_cells, method, depth,
 *                     point_weight, samples_per_node, radii) */
static mxArray *O_mio_reconstruct_surface(const mxArray **a) {
    mio_reconstruct_surface_opts opts;
    mio_reconstruct_surface_opts_init(&opts);
    opts.normals = mio_o_string(a[1], "normals");
    opts.k = (int64_t)mio_o_double(a[2], "k");
    opts.cell_size = mio_o_double(a[3], "cell_size");
    opts.resolution = (int64_t)mio_o_double(a[4], "resolution");
    opts.max_distance = mio_o_double(a[5], "max_distance");
    opts.estimate_normals = mio_o_bool(a[6], "estimate_normals") ? 1 : 0;
    opts.normals_k = (int64_t)mio_o_double(a[7], "normals_k");
    opts.max_cells = (int64_t)mio_o_double(a[8], "max_cells");
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const char* how = mio_o_string(a[9], "method");
    if (strcmp(how, "screened_poisson") == 0)
        opts.method = 1;
    else if (strcmp(how, "ball_pivoting") == 0)
        opts.method = 2;
    else if (strcmp(how, "tangent_plane") != 0)
        mio_o_error("reconstruct_surface",
                    "`method` must be 'tangent_plane', 'screened_poisson' or 'ball_pivoting'");
    opts.depth = (int32_t)mio_o_double(a[10], "depth");
    opts.point_weight = mio_o_double(a[11], "point_weight");
    opts.samples_per_node = mio_o_double(a[12], "samples_per_node");
    if (!mio_o_is_null(a[13])) {
        size_t n = 0;
        opts.radii = mio_o_doubles(a[13], &n, "radii");
        opts.num_radii = (int32_t)n;
    }
    mio_reconstruct_surface_report rep;
    mio_mesh *out = mio_reconstruct_surface(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("reconstruct_surface");
    const char* keys[] = {"mesh",           "num_samples",        "spacing",       "cell_size",
                          "max_distance",   "num_lattice_points", "num_undefined", "num_triangles",
                          "num_components", "estimated_normals",  "depth",         "num_leaves",
                          "iso_value",      "num_unused",         "largest_radius"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_samples),
                         mio_o_scalar(rep.spacing),
                         mio_o_scalar(rep.cell_size),
                         mio_o_scalar(rep.max_distance),
                         mio_o_scalar((double)rep.num_lattice_points),
                         mio_o_scalar((double)rep.num_undefined),
                         mio_o_scalar((double)rep.num_triangles),
                         mio_o_scalar((double)rep.num_components),
                         mio_o_logical(rep.estimated_normals != 0),
                         mio_o_scalar((double)rep.depth),
                         mio_o_scalar((double)rep.num_leaves),
                         mio_o_scalar(rep.iso_value),
                         mio_o_scalar((double)rep.num_unused),
                         mio_o_scalar(rep.largest_radius)};
    return mio_o_struct(15, keys, values);
}

/* convex_hull(mesh, dimension) */
static mxArray *O_mio_convex_hull(const mxArray **a) {
    const int d = mio_o_int(a[1], "dimension");
    if (d != 0 && d != 2 && d != 3) mio_o_error("convex_hull", "`dimension` must be 0, 2 or 3");
    mio_hull_report rep;
    mio_mesh *out = mio_convex_hull(mio_o_mesh(a[0]), (int32_t)d, &rep);
    if (out == NULL) mio_o_fail("convex_hull");
    const char *keys[] = {"mesh", "dimension", "num_vertices", "num_facets",
                          "area", "volume",    "perimeter"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.dimension),
                         mio_o_scalar((double)rep.num_vertices),
                         mio_o_scalar((double)rep.num_facets),
                         mio_o_scalar(rep.area),
                         mio_o_scalar(rep.volume),
                         mio_o_scalar(rep.perimeter)};
    return mio_o_struct(7, keys, values);
}

static mxArray *O_mio_delaunay_2d(const mxArray **a) {
    mio_delaunay_2d_opts opts;
    mio_delaunay_2d_report rep;
    mio_delaunay_2d_opts_init(&opts);
    opts.max_size = mio_o_double(a[1], "max_size");
    opts.min_angle = mio_o_double(a[2], "min_angle");
    opts.alpha = mio_o_double(a[3], "alpha");
    opts.constraints = mio_o_bool(a[4], "constraints");
    opts.max_points = mio_o_int64(a[5], "max_points");
    mio_mesh* out = mio_delaunay_2d_ex(mio_o_mesh(a[0]), &opts, &rep);
    if (out == NULL) mio_o_fail("delaunay_2d");
    const char* names[] = {"mesh",        "num_triangles",  "num_duplicates",       "num_boundary",
                           "num_trimmed", "num_unused",     "num_constraint_edges", "num_added",
                           "num_forced",  "num_unresolved", "least_angle",          "longest_edge"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_triangles),
                         mio_o_scalar((double)rep.num_duplicates),
                         mio_o_scalar((double)rep.num_boundary),
                         mio_o_scalar((double)rep.num_trimmed),
                         mio_o_scalar((double)rep.num_unused),
                         mio_o_scalar((double)rep.num_constraint_edges),
                         mio_o_scalar((double)rep.num_added),
                         mio_o_scalar((double)rep.num_forced),
                         mio_o_scalar((double)rep.num_unresolved),
                         mio_o_scalar(rep.least_angle),
                         mio_o_scalar(rep.longest_edge)};
    return mio_o_struct(12, names, values);
}

// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): a C source
static mxArray* O_mio_delaunay_3d(const mxArray** a) {
    mio_delaunay_3d_report rep;
    mio_mesh* out = mio_delaunay_3d(mio_o_mesh(a[0]), mio_o_double(a[1], "alpha"), &rep);
    if (out == NULL)
        mio_o_fail("delaunay_3d");
    const char* names[] = {"mesh",
                           "num_tetrahedra",
                           "num_duplicates",
                           "num_trimmed",
                           "num_unused",
                           "num_hull_facets",
                           "num_boundary_facets",
                           "num_open_edges",
                           "num_non_manifold_edges",
                           "volume"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)rep.num_tetrahedra),
                         mio_o_scalar((double)rep.num_duplicates),
                         mio_o_scalar((double)rep.num_trimmed),
                         mio_o_scalar((double)rep.num_unused),
                         mio_o_scalar((double)rep.num_hull_facets),
                         mio_o_scalar((double)rep.num_boundary_facets),
                         mio_o_scalar((double)rep.num_open_edges),
                         mio_o_scalar((double)rep.num_non_manifold_edges),
                         mio_o_scalar(rep.volume)};
    return mio_o_struct(10, names, values);
}

/* convert_coordinates(mesh, system, axis, origin, reference, arrays, inverse,
 *                     record_coordinates) */
static mxArray *O_mio_convert_coordinates(const mxArray **a) {
    mio_coordinate_opts opts;
    mio_coordinate_opts_init(&opts);
    const char *sys = mio_o_string(a[1], "system");
    if (strcmp(sys, "spherical") == 0) {
        opts.system = MIO_COORDS_SPHERICAL;
    } else if (strcmp(sys, "cylindrical") != 0) {
        mio_o_error("convert_coordinates", "`system` must be \"cylindrical\" or \"spherical\"");
    }
    double *dst[3] = {opts.axis, opts.origin, opts.reference};
    for (int v = 0; v < 3; ++v) {
        oc_vec_exact(a[2 + v], dst[v], 3, "convert_coordinates",
                     "`axis`, `origin` and `reference` take three numbers");
    }
    int64_t n = 0;
    const char *const *names = mio_o_names(a[5], &n, "arrays");
    opts.arrays = names;
    opts.num_arrays = n;
    opts.inverse = mio_o_bool(a[6], "inverse") ? 1 : 0;
    opts.record_coordinates = mio_o_bool(a[7], "record_coordinates") ? 1 : 0;
    int64_t na = 0, ns = 0;
    mio_mesh *out = mio_convert_coordinates(mio_o_mesh(a[0]), &opts, &na, &ns);
    if (out == NULL) mio_o_fail("convert_coordinates");
    const char *keys[] = {"mesh", "num_arrays", "num_singular"};
    mxArray *values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)na), mio_o_scalar((double)ns)};
    return mio_o_struct(3, keys, values);
}

/* geodesic_distance(mesh, sources, source_region, time_factor, tolerance,
 *                   max_iterations, intrinsic_delaunay) */
static mxArray *O_mio_geodesic_distance(const mxArray **a) {
    mio_geodesic_opts opts;
    mio_geodesic_report report;
    mio_geodesic_opts_init(&opts);
    int64_t n = 0;
    opts.sources = mio_o_ids_0based(a[1], &n, "sources"); /* 1-based here */
    opts.num_sources = n;
    opts.source_region = mio_o_opt_string(a[2]);
    opts.time_factor = mio_o_double(a[3], "time_factor");
    opts.tolerance = mio_o_double(a[4], "tolerance");
    opts.max_iterations = (int64_t)mio_o_double(a[5], "max_iterations");
    opts.intrinsic_delaunay = mio_o_bool(a[6], "intrinsic_delaunay") ? 1 : 0;
    mio_mesh *out = mio_geodesic_distance(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("geodesic_distance");
    const char *names[] = {"mesh",         "num_sources", "num_unreached",
                           "max_distance", "time_step",   "converged"};
    mxArray *values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_sources),
                         mio_o_scalar((double)report.num_unreached),
                         mio_o_scalar(report.max_distance),
                         mio_o_scalar(report.time_step),
                         mio_o_logical(report.converged != 0)};
    return mio_o_struct(6, names, values);
}

/* parameterize(mesh, padding, max_depth, max_stretch, method, slim_iterations,
 *              pack_method) */
static mxArray *O_mio_parameterize(const mxArray **a) {
    mio_parameterize_opts opts;
    mio_parameterize_report report;
    mio_parameterize_opts_init(&opts);
    opts.padding = mio_o_double(a[1], "padding");
    opts.max_depth = (int64_t)mio_o_double(a[2], "max_depth");
    opts.max_stretch = mio_o_double(a[3], "max_stretch");
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const char* how = mio_o_string(a[4], "method");
    if (strcmp(how, "slim") == 0)
        opts.method = 1;
    else if (strcmp(how, "lscm") != 0)
        mio_o_error("parameterize", "`method` must be 'lscm' or 'slim'");
    opts.slim_iterations = (int64_t)mio_o_double(a[5], "slim_iterations");
    if (opts.slim_iterations < 1)
        mio_o_error("parameterize", "`slim_iterations` must be at least 1");
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const char* pack = mio_o_string(a[6], "pack_method");
    if (strcmp(pack, "skyline") == 0)
        opts.pack_method = 1;
    else if (strcmp(pack, "shelf") != 0)
        mio_o_error("parameterize", "`pack_method` must be 'shelf' or 'skyline'");
    mio_mesh *out = mio_parameterize(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL) mio_o_fail("parameterize");
    const char* names[] = {"mesh",      "num_charts",         "num_flipped",
                           "stretch",   "packing_efficiency", "num_seam_points",
                           "distortion"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_charts),
                         mio_o_scalar((double)report.num_flipped),
                         mio_o_scalar(report.stretch),
                         mio_o_scalar(report.packing_efficiency),
                         mio_o_scalar((double)report.num_seam_points),
                         mio_o_scalar(report.distortion)};
    return mio_o_struct(7, names, values);
}

/* deform_arap(mesh, handle_points, handle_positions, handle_array, fixed_region,
 *             fixed_points, max_iterations, tolerance, spokes_and_rims) */
// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): a C source
static mxArray* O_mio_deform_arap(const mxArray** a) {
    mio_deform_arap_opts opts;
    mio_deform_arap_report report;
    mio_deform_arap_opts_init(&opts);
    opts.handle_points = mio_o_ids_0based(a[1], &opts.num_handles, "handle_points");
    if (opts.num_handles > 0 || !mxIsEmpty(a[2])) {
        int64_t rows = 0, cols = 0;
        opts.handle_positions = mio_o_rows_to_c(a[2], &rows, &cols, 0.0, "handle_positions");
        if (cols != 3 || rows != opts.num_handles)
            mio_o_error("deform_arap",
                        "`handle_positions` must have three columns and a row per handle point");
    }
    opts.handle_array = mio_o_opt_string(a[3]);
    opts.fixed_region = mio_o_opt_string(a[4]);
    opts.fixed_points = mio_o_ids_0based(a[5], &opts.num_fixed, "fixed_points");
    opts.max_iterations = (int64_t)mio_o_double(a[6], "max_iterations");
    opts.tolerance = mio_o_double(a[7], "tolerance");
    opts.spokes_and_rims = mio_o_bool(a[8], "spokes_and_rims") ? 1 : 0;
    mio_mesh* out = mio_deform_arap(mio_o_mesh(a[0]), &opts, &report);
    if (out == NULL)
        mio_o_fail("deform_arap");
    const char* names[] = {"mesh",        "num_nodes_moved", "max_displacement", "num_inverted",
                           "num_handles", "num_fixed",       "num_free",         "iterations",
                           "energy",      "converged"};
    mxArray* values[] = {mio_o_wrap_mesh(out),
                         mio_o_scalar((double)report.num_nodes_moved),
                         mio_o_scalar(report.max_displacement),
                         mio_o_scalar((double)report.num_inverted),
                         mio_o_scalar((double)report.num_handles),
                         mio_o_scalar((double)report.num_fixed),
                         mio_o_scalar((double)report.num_free),
                         mio_o_scalar((double)report.iterations),
                         mio_o_scalar(report.energy),
                         mio_o_logical(report.converged != 0)};
    return mio_o_struct(10, names, values);
}

/* deform_cage(mesh, cage, cage_deformed, coordinates) */
// NOLINTNEXTLINE(misc-use-anonymous-namespace,readability-identifier-naming): a C source
static mxArray* O_mio_deform_cage(const mxArray** a) {
    mio_deform_cage_opts opts;
    mio_deform_cage_report report;
    mio_deform_cage_opts_init(&opts);
    // NOLINTNEXTLINE(cppcoreguidelines-init-variables): a C source
    const char* kind = mio_o_string(a[3], "coordinates");
    if (strcmp(kind, "green") == 0)
        opts.coordinates = 1;
    else if (strcmp(kind, "mean_value") != 0)
        mio_o_error("deform_cage", "`coordinates` must be 'mean_value' or 'green'");
    mio_mesh* out =
        mio_deform_cage(mio_o_mesh(a[0]), mio_o_mesh(a[1]), mio_o_mesh(a[2]), &opts, &report);
    if (out == NULL)
        mio_o_fail("deform_cage");
    const char* names[] = {"mesh", "num_nodes_moved", "max_displacement", "num_inverted",
                           "num_outside"};
    mxArray* values[] = {mio_o_wrap_mesh(out), mio_o_scalar((double)report.num_nodes_moved),
                         mio_o_scalar(report.max_displacement),
                         mio_o_scalar((double)report.num_inverted),
                         mio_o_scalar((double)report.num_outside)};
    return mio_o_struct(5, names, values);
}

/* --- table --------------------------------------------------------------- */

static const mio_o_entry kEntries[] = {
    MIO_O_ENTRY(mio_extract_surface, 2),
    MIO_O_ENTRY(mio_extract_skin, 2),
    MIO_O_ENTRY(mio_attach_quality, 1),
    MIO_O_ENTRY(mio_quality_counts, 1),
    MIO_O_ENTRY(mio_transform, 3),
    MIO_O_ENTRY(mio_clean, 9),
    MIO_O_ENTRY(mio_smooth, 10),
    MIO_O_ENTRY(mio_optimize_volume, 11),
    MIO_O_ENTRY(mio_adapt_volume, 20),
    MIO_O_ENTRY(mio_adapt_surface, 20),
    MIO_O_ENTRY(mio_crop_bbox, 5),
    MIO_O_ENTRY(mio_crop_predicate, 5),
    MIO_O_ENTRY(mio_crop_plane, 5),
    MIO_O_ENTRY(mio_slice, 6),
    MIO_O_ENTRY(mio_sections, 5),
    MIO_O_ENTRY(mio_fit_curves, 6),
    MIO_O_ENTRY(mio_silhouette, 8),
    MIO_O_ENTRY(mio_write_step_elements, 4),
    MIO_O_ENTRY(mio_tile, 12),
    MIO_O_ENTRY(mio_measure, 2),
    MIO_O_ENTRY(mio_remove_islands, 7),
    MIO_O_ENTRY(mio_flip_normals, 2),
    MIO_O_ENTRY(mio_clip, 5),
    MIO_O_ENTRY(mio_offset_surface, 3),
    MIO_O_ENTRY(mio_constrain_primitives, 7),
    MIO_O_ENTRY(mio_profile_solid, 6),
    MIO_O_ENTRY(mio_recognize_holes, 4),
    MIO_O_ENTRY(mio_face_support, 6),
    MIO_O_ENTRY(mio_fit_cad_iterate, 11),
    MIO_O_ENTRY(mio_thicken, 4),
    MIO_O_ENTRY(mio_hollow, 3),
    MIO_O_ENTRY(mio_align_datums, 4),
    MIO_O_ENTRY(mio_measure_element_primitive, 2),
    MIO_O_ENTRY(mio_isosurface, 7),
    MIO_O_ENTRY(mio_gradient, 8),
    MIO_O_ENTRY(mio_hessian, 6),
    MIO_O_ENTRY(mio_estimate_error, 8),
    MIO_O_ENTRY(mio_remesh, 11),
    MIO_O_ENTRY(mio_compute_curvature, 8),
    MIO_O_ENTRY(mio_compute_normals, 7),
    MIO_O_ENTRY(mio_feature_edges, 7),
    MIO_O_ENTRY(mio_segment, 9),
    MIO_O_ENTRY(mio_fit_primitives, 14),
    MIO_O_ENTRY(mio_has_occt, 0),
    MIO_O_ENTRY(mio_refine_patches, 13),
    MIO_O_ENTRY(mio_fit_cad, 52),
    MIO_O_ENTRY(mio_region_adjacency, 2),
    MIO_O_ENTRY(mio_find_interface, 9),
    MIO_O_ENTRY(mio_contact_pairs, 6),
    MIO_O_ENTRY(mio_split_interface, 3),
    MIO_O_ENTRY(mio_check_quality, 4),
    MIO_O_ENTRY(mio_hausdorff_distance, 5),
    MIO_O_ENTRY(mio_mass_properties, 6),
    MIO_O_ENTRY(mio_cast_rays, 6),
    MIO_O_ENTRY(mio_filter_points, 8),
    MIO_O_ENTRY(mio_subsample_points, 8),
    MIO_O_ENTRY(mio_subdivide_surface, 7),
    MIO_O_ENTRY(mio_surface_query, 2),
    MIO_O_ENTRY(mio_surface_query_num_triangles, 1),
    MIO_O_ENTRY(mio_surface_query_cast_rays, 4),
    MIO_O_ENTRY(mio_surface_query_closest_points, 2),
    MIO_O_ENTRY(mio_surface_query_free, 1),
    MIO_O_ENTRY(mio_set_field_unit, 3),
    MIO_O_ENTRY(mio_field_unit, 2),
    MIO_O_ENTRY(mio_convert_units, 3),
    MIO_O_ENTRY(mio_mesh_crs, 1),
    MIO_O_ENTRY(mio_set_mesh_crs, 2),
    MIO_O_ENTRY(mio_convert_coordinates_crs, 2),
    MIO_O_ENTRY(mio_has_crs_provider, 0),
    MIO_O_ENTRY(mio_mesh_boolean, 4),
    MIO_O_ENTRY(mio_has_boolean_provider, 0),
    MIO_O_ENTRY(mio_graph_partitioner_names, 0),
    MIO_O_ENTRY(mio_locate_points, 3),
    MIO_O_ENTRY(mio_repair, 12),
    MIO_O_ENTRY(mio_shrinkwrap, 9),
    MIO_O_ENTRY(mio_sobolev_deform, 8),
    MIO_O_ENTRY(mio_error_metric, 9),
    MIO_O_ENTRY(mio_check_curved_jacobian, 4),
    MIO_O_ENTRY(mio_untangle_curved, 7),
    MIO_O_ENTRY(mio_sweep_path, 14),
    MIO_O_ENTRY(mio_loft, 8),
    MIO_O_ENTRY(mio_sweep_hex, 8),
    MIO_O_ENTRY(mio_clean_quads, 8),
    MIO_O_ENTRY(mio_pillow_hex, 7),
    MIO_O_ENTRY(mio_vortex_criteria, 9),
    MIO_O_ENTRY(mio_vector_field_topology, 10),
    MIO_O_ENTRY(mio_helmholtz_hodge, 6),
    MIO_O_ENTRY(mio_mortar_interface, 9),
    MIO_O_ENTRY(mio_dec_operators, 3),
    MIO_O_ENTRY(mio_prepare_metric, 8),
    MIO_O_ENTRY(mio_untangle, 5),
    MIO_O_ENTRY(mio_morph, 7),
    MIO_O_ENTRY(mio_laplacian_eigenmodes, 5),
    MIO_O_ENTRY(mio_mesh_operator, 3),
    MIO_O_ENTRY(mio_intrinsic_delaunay, 2),
    MIO_O_ENTRY(mio_smooth_field, 6),
    MIO_O_ENTRY(mio_streamlines, 9),
    MIO_O_ENTRY(mio_transfer_operator, 6),
    MIO_O_ENTRY(mio_attach_fvm_quality, 1),
    MIO_O_ENTRY(mio_register_rigid, 12),
    MIO_O_ENTRY(mio_register_landmarks, 3),
    MIO_O_ENTRY(mio_find_symmetry_plane, 6),
    MIO_O_ENTRY(mio_auto_align, 5),
    MIO_O_ENTRY(mio_estimate_normals, 5),
    MIO_O_ENTRY(mio_reconstruct_surface, 14),
    MIO_O_ENTRY(mio_convex_hull, 2),
    MIO_O_ENTRY(mio_delaunay_2d, 6),
    MIO_O_ENTRY(mio_delaunay_3d, 2),
    MIO_O_ENTRY(mio_convert_coordinates, 8),
    MIO_O_ENTRY(mio_geodesic_distance, 7),
    MIO_O_ENTRY(mio_parameterize, 7),
    MIO_O_ENTRY(mio_deform_arap, 9),
    MIO_O_ENTRY(mio_deform_cage, 4),
};

const mio_o_entry *mio_o_table_ops_core(size_t *n) {
    *n = sizeof(kEntries) / sizeof(kEntries[0]);
    return kEntries;
}
