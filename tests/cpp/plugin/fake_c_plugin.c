/*  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
 * ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
 *  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
 *  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
 *  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
 *  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
 *  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
 * ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
 *
 *
 *  License:         MIT License
 *                   SPDX-License-Identifier: MIT
 *                   meshio++ default license: LICENSE
 *
 *  Main authors:    Vicente Mataix Ferrandiz
 */

/* A plugin of the C contract for the tests: pure C99 that includes one header and
 * links nothing of meshio++. It registers a provider of every kind, each simple
 * enough to check by hand and with one request it refuses. FAKE_C_PLUGIN_REFUSES
 * builds the one whose registration fails. */

#include <stdio.h>
#include <string.h>

#include "meshioplusplus/plugin_api.h"

static const mio_plugin_host* g_host;

static void* copy(const void* from, size_t bytes) {
    void* const to = g_host->alloc(bytes);
    if (to != NULL && bytes > 0)
        memcpy(to, from, bytes);
    return to;
}
static char* text(const char* from) {
    return (char*)copy(from, strlen(from) + 1);
}

#define OUT_OF_MEMORY mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_INTERNAL, "out of memory")

/* A point in the middle, joined to every triangle: right for a star-shaped region. */
static int32_t tet_mesh(void* user, const mio_plugin_tet_request* in, mio_plugin_tet_result* out,
                        char* error, size_t size) {
    double middle[3] = {0.0, 0.0, 0.0};
    if (in->grading > 0.9) {
        char message[80];
        snprintf(message, sizeof(message), "%s: no grading of %.2f", (const char*)user,
                 in->grading);
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_INTERNAL, message);
    }
    const int64_t n = in->num_points;
    out->points = (double*)g_host->alloc((size_t)(n + 1) * 3 * sizeof(double));
    out->tets = (int64_t*)g_host->alloc((size_t)in->num_triangles * 4 * sizeof(int64_t));
    if (out->points == NULL || out->tets == NULL)
        return OUT_OF_MEMORY;
    memcpy(out->points, in->points, (size_t)n * 3 * sizeof(double));
    for (int64_t i = 0; i < 3 * n; ++i)
        middle[i % 3] += in->points[i] / (double)n;
    memcpy(out->points + 3 * n, middle, sizeof(middle));
    for (int64_t t = 0; t < in->num_triangles; ++t) {
        /* outward triangle, reversed, then the middle: a positive volume */
        out->tets[4 * t] = in->triangles[3 * t];
        out->tets[4 * t + 1] = in->triangles[3 * t + 2];
        out->tets[4 * t + 2] = in->triangles[3 * t + 1];
        out->tets[4 * t + 3] = n;
    }
    out->num_points = n + 1;
    out->num_tets = in->num_triangles;
    out->boundary_preserved = 1;
    return MIO_PLUGIN_OK;
}

/* Every triangle becomes a quad whose last two corners are one; seed 13 returns a
 * corner that does not exist. */
static int32_t quad_remesh(void* user, const mio_plugin_quad_request* in,
                           mio_plugin_quad_result* out, char* error, size_t size) {
    (void)user;
    out->points = (double*)copy(in->points, (size_t)in->num_points * 3 * sizeof(double));
    out->quads = (int64_t*)g_host->alloc((size_t)in->num_triangles * 4 * sizeof(int64_t));
    if (out->points == NULL || out->quads == NULL)
        return OUT_OF_MEMORY;
    for (int64_t t = 0; t < in->num_triangles; ++t)
        for (int64_t k = 0; k < 4; ++k)
            out->quads[4 * t + k] =
                in->seed == 13 ? in->num_points : in->triangles[3 * t + (k < 3 ? k : 2)];
    out->num_points = in->num_points;
    out->num_quads = in->num_triangles;
    return MIO_PLUGIN_OK;
}

/* Vertex i goes to part i modulo the number of parts; mode 2 is refused, and mode 1
 * names a part that does not exist when the seed is 13. */
static int32_t partition(void* user, const mio_plugin_graph_request* in, int64_t* parts,
                         char* error, size_t size) {
    (void)user;
    if (in->mode == 2)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_UNSUPPORTED, "c-parts is not strong");
    for (int64_t i = 0; i < in->num_vertices; ++i)
        parts[i] = in->seed == 13 ? in->num_parts : i % in->num_parts;
    return MIO_PLUGIN_OK;
}

/* The union of two surfaces that do not touch. */
static int32_t boolean(void* user, const mio_plugin_boolean_request* in, mio_plugin_surface* out,
                       char* error, size_t size) {
    (void)user;
    if (in->op != 0)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_INVALID_ARG, "c-boolean only joins");
    const int64_t a = in->num_points_a, t = in->num_triangles_a;
    out->points = (double*)g_host->alloc((size_t)(a + in->num_points_b) * 3 * sizeof(double));
    out->triangles =
        (int64_t*)g_host->alloc((size_t)(t + in->num_triangles_b) * 3 * sizeof(int64_t));
    if (out->points == NULL || out->triangles == NULL)
        return OUT_OF_MEMORY;
    memcpy(out->points, in->points_a, (size_t)a * 3 * sizeof(double));
    memcpy(out->points + 3 * a, in->points_b, (size_t)in->num_points_b * 3 * sizeof(double));
    memcpy(out->triangles, in->triangles_a, (size_t)t * 3 * sizeof(int64_t));
    for (int64_t i = 0; i < 3 * in->num_triangles_b; ++i)
        out->triangles[3 * t + i] = in->triangles_b[i] + a;
    out->num_points = a + in->num_points_b;
    out->num_triangles = t + in->num_triangles_b;
    return MIO_PLUGIN_OK;
}

static int32_t transform(void* user, const char* source, const char* target, int64_t num_points,
                         double* points, char* error, size_t size) {
    (void)user;
    if (strcmp(source, target) == 0)
        return MIO_PLUGIN_ERR_INVALID_ARG; /* without a message */
    if (strcmp(target, "EPSG:1") != 0)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_INVALID_ARG, target);
    for (int64_t i = 0; i < num_points; ++i)
        points[3 * i] += 1000.0;
    return MIO_PLUGIN_OK;
}

/* The mesh as it came, every array and region included. */
static int32_t copy_mesh(const mio_plugin_mesh* in, mio_plugin_mesh* out) {
    static const size_t bytes_of[] = {4, 8, 1, 2, 4, 8, 1, 2, 4, 8};
    int ok = 1;
    out->num_points = in->num_points;
    out->dim = in->dim;
    out->points = (double*)copy(in->points, (size_t)(in->num_points * in->dim) * sizeof(double));
    out->blocks = (mio_plugin_cell_block*)g_host->alloc((size_t)in->num_blocks *
                                                        sizeof(mio_plugin_cell_block));
    out->arrays =
        (mio_plugin_array*)g_host->alloc((size_t)in->num_arrays * sizeof(mio_plugin_array));
    out->regions =
        (mio_plugin_region*)g_host->alloc((size_t)in->num_regions * sizeof(mio_plugin_region));
    if (!out->points || !out->blocks || !out->arrays || !out->regions)
        return 0;
    for (int64_t b = 0; b < in->num_blocks; ++b) {
        const mio_plugin_cell_block* const from =
            MIO_PLUGIN_AT(const mio_plugin_cell_block, in->blocks, b);
        mio_plugin_cell_block* const to = &out->blocks[b];
        to->struct_size = sizeof(*to);
        to->type = text(from->type);
        to->num_cells = from->num_cells;
        to->nodes_per_cell = from->nodes_per_cell;
        to->connectivity =
            (int64_t*)copy(from->connectivity,
                           (size_t)(from->num_cells * from->nodes_per_cell) * sizeof(int64_t));
        ok = ok && to->type && to->connectivity;
        out->num_blocks = b + 1;
    }
    for (int64_t a = 0; a < in->num_arrays; ++a) {
        const mio_plugin_array* const from = MIO_PLUGIN_AT(const mio_plugin_array, in->arrays, a);
        mio_plugin_array* const to = &out->arrays[a];
        size_t bytes = bytes_of[from->dtype];
        for (int64_t d = 0; d < from->num_dims; ++d)
            bytes *= (size_t)from->shape[d];
        *to = *from;
        to->struct_size = sizeof(*to);
        to->name = text(from->name);
        to->shape = (int64_t*)copy(from->shape, (size_t)from->num_dims * sizeof(int64_t));
        to->data = copy(from->data, bytes);
        ok = ok && to->name && to->shape && to->data;
        out->num_arrays = a + 1;
    }
    for (int64_t r = 0; r < in->num_regions; ++r) {
        const mio_plugin_region* const from =
            MIO_PLUGIN_AT(const mio_plugin_region, in->regions, r);
        mio_plugin_region* const to = &out->regions[r];
        *to = *from;
        to->struct_size = sizeof(*to);
        to->name = text(from->name);
        to->entries = (int64_t*)copy(
            from->entries, (size_t)from->num_entries *
                               (from->kind == MIO_PLUGIN_REGION_SIDE ? 2 : 1) * sizeof(int64_t));
        ok = ok && to->name && to->entries;
        out->num_regions = r + 1;
    }
    return ok;
}

/* Hands the mesh back with its points scaled by hsiz. A size of 13 fails half-way,
 * and one of 14 returns a region of a cell that does not exist. */
static int32_t adapt(void* user, const mio_plugin_mesh* mesh, const mio_plugin_remesh_params* params,
                     const mio_plugin_adapt_opts* opts, mio_plugin_mesh* result,
                     mio_plugin_remesh_report* report, char* error, size_t size) {
    char line[160];
    (void)user;
    if (!copy_mesh(mesh, result))
        return OUT_OF_MEMORY;
    if (opts->hsiz == 13.0)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_UNSUPPORTED, "13 is unlucky");
    if (opts->hsiz == 14.0 && result->num_regions > 0 && result->regions[0].num_entries > 0)
        result->regions[0].entries[0] = INT64_C(1) << 40;
    for (int64_t i = 0; i < result->num_points * result->dim; ++i)
        result->points[i] *= opts->hsiz;
    snprintf(line, sizeof(line), "size=%s frozen=%d required=%s local=%s:%g\nsecond", opts->size,
             (int)params->num_frozen, params->num_required ? params->required[0] : "",
             params->num_local ? params->local[0].region : "",
             params->num_local ? params->local[0].hmax : 0.0);
    report->warnings = text(line);
    report->library = text("c99");
    report->low_failure = 1;
    report->num_elements_in = 7;
    report->num_elements_out = 8;
    return MIO_PLUGIN_OK;
}

static int32_t vdb_read(void* user, const char* path, mio_plugin_mesh* result, char* error,
                        size_t size) {
    static const double points[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    static const int64_t cell[4] = {0, 1, 2, 3};
    (void)user;
    if (strstr(path, "missing") != NULL)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_READ, "c-vdb: no such file");
    result->num_points = 4;
    result->dim = 3;
    result->points = (double*)copy(points, sizeof(points));
    result->blocks = (mio_plugin_cell_block*)g_host->alloc(sizeof(mio_plugin_cell_block));
    if (result->points == NULL || result->blocks == NULL)
        return OUT_OF_MEMORY;
    result->num_blocks = 1;
    result->blocks->struct_size = sizeof(mio_plugin_cell_block);
    result->blocks->type = text("tetra");
    result->blocks->num_cells = 1;
    result->blocks->nodes_per_cell = 4;
    result->blocks->connectivity = (int64_t*)copy(cell, sizeof(cell));
    return MIO_PLUGIN_OK;
}

static int32_t vdb_write(void* user, const char* path, const mio_plugin_mesh* mesh, char* error,
                         size_t size) {
    (void)user;
    (void)path;
    (void)mesh;
    return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_WRITE, "c-vdb: read-only");
}

/* Writes what it is asked to show as text. */
static int32_t describe(const mio_plugin_mesh* mesh, const mio_plugin_view_opts* opts,
                        const char* path, char* error, size_t size) {
    FILE* const out = path ? fopen(path, "w") : stdout;
    if (strcmp(opts->color_by, "missing") == 0 || out == NULL)
        return mio_plugin_set_error(error, size, MIO_PLUGIN_ERR_INVALID_ARG,
                                    "c-viewer: nothing to show");
    fprintf(out, "%s: %d points, kind %s, by '%s', %dx%d%s\n", opts->name, (int)mesh->num_points,
            opts->kind, opts->color_by, (int)opts->width, (int)opts->height,
            opts->transparent ? ", transparent" : "");
    if (path)
        fclose(out);
    else
        fflush(out);
    return MIO_PLUGIN_OK;
}
static int32_t view(void* user, const mio_plugin_mesh* mesh, const mio_plugin_view_opts* opts,
                    char* error, size_t size) {
    (void)user;
    return describe(mesh, opts, NULL, error, size);
}
static int32_t screenshot(void* user, const mio_plugin_mesh* mesh, const mio_plugin_view_opts* opts,
                          const char* path, char* error, size_t size) {
    (void)user;
    return describe(mesh, opts, path, error, size);
}

MIO_PLUGIN_EXPORT int32_t mio_plugin_init_v1(const mio_plugin_host* host, char* error,
                                             size_t error_size) {
#ifdef FAKE_C_PLUGIN_REFUSES
    (void)host;
    return mio_plugin_set_error(error, error_size, MIO_PLUGIN_ERR_UNSUPPORTED,
                                "no licence for this machine");
#else
    static char name[] = "c-tet"; /* the user data of its callback */
    const mio_plugin_tet_mesher tet = {
        sizeof(tet), "c-tet", "1.0", name, 1, 0, tet_mesh};
    const mio_plugin_quad_remesher quad = {sizeof(quad), "c-quad", "1.0", NULL, quad_remesh};
    const mio_plugin_graph_partitioner parts = {sizeof(parts), "c-parts", "1.0", NULL, partition};
    const mio_plugin_boolean join = {sizeof(join), "c-boolean", "1.0", NULL, boolean};
    const mio_plugin_crs crs = {sizeof(crs), "c-crs", "1.0", NULL, transform};
    const mio_plugin_remesher remesher = {sizeof(remesher), "c-remesher", "1.0", NULL, 64,
                                          0,                adapt,        NULL,  NULL, NULL};
    const mio_plugin_openvdb vdb = {sizeof(vdb), "c-vdb", "1.0", NULL, vdb_read, vdb_write};
    const mio_plugin_viewer viewer = {sizeof(viewer), "c-viewer", "1.0", NULL, view, screenshot};
    mio_plugin_tet_mesher nameless = tet;
    nameless.name = "";
    if (!MIO_PLUGIN_HAS(host, register_viewer) || host->api_version != MIO_PLUGIN_API_VERSION)
        return mio_plugin_set_error(error, error_size, MIO_PLUGIN_ERR_UNSUPPORTED, "an old host");
    g_host = host;
    if (host->register_tet_mesher(&nameless) != MIO_PLUGIN_ERR_INVALID_ARG ||
        host->register_tet_mesher(NULL) != MIO_PLUGIN_ERR_INVALID_ARG)
        return mio_plugin_set_error(error, error_size, MIO_PLUGIN_ERR_INTERNAL,
                                    "the host takes a mesher without a name");
    host->log(MIO_PLUGIN_LOG_DEBUG, "the C99 plugin registers");
    int32_t status = host->register_tet_mesher(&tet);
    if (status == MIO_PLUGIN_OK)
        status = host->register_quad_remesher(&quad);
    if (status == MIO_PLUGIN_OK)
        status = host->register_graph_partitioner(&parts);
    if (status == MIO_PLUGIN_OK)
        status = host->register_boolean(&join);
    if (status == MIO_PLUGIN_OK)
        status = host->register_crs(&crs);
    if (status == MIO_PLUGIN_OK)
        status = host->register_remesher(&remesher);
    if (status == MIO_PLUGIN_OK)
        status = host->register_openvdb(&vdb);
    if (status == MIO_PLUGIN_OK)
        status = host->register_viewer(&viewer);
    return status;
#endif
}
