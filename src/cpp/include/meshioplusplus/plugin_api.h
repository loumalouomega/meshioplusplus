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

#ifndef MESHIOPLUSPLUS_PLUGIN_API_H
#define MESHIOPLUSPLUS_PLUGIN_API_H

/**
 * @file plugin_api.h
 * @brief The C contract between meshio++ and a provider plugin: a shared
 *        library the native CLI, the C API or Python loads at run time
 *        (`MESHIOPLUSPLUS_PLUGIN_PATH`) for a mesher, a remesher, a graph
 *        partitioner, a surface boolean, a coordinate transformation or the
 *        OpenVDB format.
 *
 * Only C types cross the boundary, so a plugin can be written in any language
 * and built with any compiler and runtime, and it keeps working with later
 * releases. It does not link meshio++: everything it needs is in the table the
 * host passes to its one entry point,
 *
 *     MIO_PLUGIN_EXPORT int32_t mio_plugin_init_v1(const mio_plugin_host* host,
 *                                                  char* error, size_t error_size);
 *
 * which registers the providers and returns MIO_PLUGIN_OK, or a status and a
 * message.
 *
 * Rules:
 *  1. No exception, unwinding panic or longjmp may leave a callback. A callback
 *     that fails returns a status and writes a NUL-terminated message of at most
 *     `error_size` bytes into `error` (mio_plugin_set_error does).
 *  2. What a request points to belongs to the host and is valid during the call.
 *  3. What a result points to is allocated with `host->alloc` and freed by the
 *     host, whether the call succeeded or not. The host zeroes a result first,
 *     so a NULL pointer means "nothing"; never store a pointer in a result that
 *     `host->alloc` did not return.
 *  4. The host copies a provider's struct when it is registered. Its functions
 *     and `user_data` must stay valid until the process ends: a plugin is never
 *     unloaded. `host` stays valid too.
 *  5. Callbacks may be called from any thread, and from several at once.
 *  6. Indices are 0-based, arrays row-major and contiguous.
 *  7. Every struct starts with `struct_size`, which whoever fills it sets to
 *     `sizeof`. Later releases only append fields: read a field that a version
 *     after the first added only when MIO_PLUGIN_HAS says that it is there.
 *     A `reserved` field is set to 0.
 *
 * See doc/c_plugins.md for a complete plugin.
 */

/* NOLINTBEGIN(modernize-*,readability-identifier-naming): plain C99, with the C API's names */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32)
#define MIO_PLUGIN_EXPORT __declspec(dllexport)
#elif defined(__GNUC__)
#define MIO_PLUGIN_EXPORT __attribute__((visibility("default")))
#else
#define MIO_PLUGIN_EXPORT
#endif

/** The version of this contract. A version 2 would come with another entry point. */
#define MIO_PLUGIN_API_VERSION 1

/** The name of the entry point. */
#define MIO_PLUGIN_INIT_SYMBOL "mio_plugin_init_v1"

/** Whether the struct `ptr` points to is long enough to hold `field`. */
#define MIO_PLUGIN_HAS(ptr, field)                                                            \
    ((ptr)->struct_size >=                                                                    \
     (size_t)((const char*)(&(ptr)->field) - (const char*)(ptr)) + sizeof((ptr)->field))

/** What a callback returns. The numbers are those of the C API's `mio_status`. */
enum {
    MIO_PLUGIN_OK = 0,
    MIO_PLUGIN_ERR_READ = 1,        /**< a file could not be read */
    MIO_PLUGIN_ERR_WRITE = 2,       /**< a file could not be written */
    MIO_PLUGIN_ERR_INVALID_ARG = 3, /**< the request makes no sense */
    MIO_PLUGIN_ERR_UNSUPPORTED = 5, /**< valid, but not something the provider does */
    MIO_PLUGIN_ERR_INTERNAL = 6     /**< anything else, a library that failed included */
};

/** The levels of `mio_plugin_host::log`. */
enum {
    MIO_PLUGIN_LOG_DEBUG = 0,
    MIO_PLUGIN_LOG_INFO = 1,
    MIO_PLUGIN_LOG_WARN = 2,
    MIO_PLUGIN_LOG_ERROR = 3
};

/* --- meshes -------------------------------------------------------------- */

/** The type of the values of a mio_plugin_array. */
enum {
    MIO_PLUGIN_FLOAT32 = 0,
    MIO_PLUGIN_FLOAT64 = 1,
    MIO_PLUGIN_INT8 = 2,
    MIO_PLUGIN_INT16 = 3,
    MIO_PLUGIN_INT32 = 4,
    MIO_PLUGIN_INT64 = 5,
    MIO_PLUGIN_UINT8 = 6,
    MIO_PLUGIN_UINT16 = 7,
    MIO_PLUGIN_UINT32 = 8,
    MIO_PLUGIN_UINT64 = 9
};

/** Where a mio_plugin_array lives. */
enum {
    MIO_PLUGIN_POINT_DATA = 0, /**< one row per point */
    MIO_PLUGIN_CELL_DATA = 1,  /**< one row per cell of the block `block` */
    MIO_PLUGIN_FIELD_DATA = 2  /**< any shape */
};

/** What a mio_plugin_region groups. */
enum {
    MIO_PLUGIN_REGION_POINT = 0, /**< entries are point indices */
    MIO_PLUGIN_REGION_CELL = 1,  /**< entries are cell indices, counted through all blocks */
    MIO_PLUGIN_REGION_SIDE = 2   /**< entries are (cell index, local facet) pairs */
};

/** The cells of one type, all with the same number of nodes. */
typedef struct mio_plugin_cell_block {
    size_t struct_size;
    const char* type; /**< a meshio cell type: "tetra", "triangle", "line", ... */
    int64_t num_cells;
    int64_t nodes_per_cell;
    int64_t* connectivity; /**< `num_cells * nodes_per_cell` point indices */
} mio_plugin_cell_block;

/** A named data array. A cell array has one of these per cell block. */
typedef struct mio_plugin_array {
    size_t struct_size;
    const char* name;
    int32_t location; /**< MIO_PLUGIN_POINT_DATA, ... */
    int32_t dtype;    /**< MIO_PLUGIN_FLOAT32, ... */
    int64_t block;    /**< the cell block of a cell array, otherwise 0 */
    int64_t num_dims;
    int64_t* shape; /**< `num_dims` extents; the first one counts the rows */
    void* data;
} mio_plugin_array;

/** A named group of points, cells or cell facets. */
typedef struct mio_plugin_region {
    size_t struct_size;
    const char* name;
    int32_t kind;        /**< MIO_PLUGIN_REGION_POINT, ... */
    int32_t dim;         /**< the topological dimension it was declared for, or -1 */
    int64_t tag;         /**< the file format's own number, or -1 */
    int64_t num_entries; /**< for a side region, the number of pairs */
    int64_t* entries;
} mio_plugin_region;

/**
 * A mesh. Every element of its arrays has the size of its own `struct_size`:
 * step through them with MIO_PLUGIN_AT, not with `[]`.
 */
typedef struct mio_plugin_mesh {
    size_t struct_size;
    int64_t num_points;
    int64_t dim;    /**< coordinates per point, 1 to 3 */
    double* points; /**< `num_points * dim` */
    int64_t num_blocks;
    mio_plugin_cell_block* blocks;
    int64_t num_arrays;
    mio_plugin_array* arrays;
    int64_t num_regions;
    mio_plugin_region* regions;
} mio_plugin_mesh;

/** Element `i` of an array of structs, whatever size the other side gives them. */
#define MIO_PLUGIN_AT(type, first, i) \
    ((type*)((char*)(first) + (size_t)(i) * (first)->struct_size))

/* --- tetrahedral meshers: tetrahedralize ---------------------------------- */

/** One closed region: its points and its triangles, outward. */
typedef struct mio_plugin_tet_request {
    size_t struct_size;
    int64_t num_points;
    const double* points; /**< `num_points * 3` */
    int64_t num_triangles;
    const int64_t* triangles; /**< `num_triangles * 3` */
    double max_size;          /**< the target edge length; at most 0: the mesher's choice */
    double grading;
    int32_t optimize_steps;
    int32_t reserved; /**< 0 */
} mio_plugin_tet_request;

typedef struct mio_plugin_tet_result {
    size_t struct_size;
    int64_t num_points;
    double* points; /**< the request's points first, in order, then the added ones */
    int64_t num_tets;
    int64_t* tets;              /**< `num_tets * 4` */
    int32_t boundary_preserved; /**< whether the request's triangles are all there */
    int32_t reserved; /**< 0 */
} mio_plugin_tet_result;

typedef struct mio_plugin_tet_mesher {
    size_t struct_size;
    const char* name; /**< reported as the backend, and chosen by it */
    const char* version;
    void* user_data;
    /** Whether the mesher keeps the triangles. One that fits its own boundary
     *  sets 0, and all points of its result are its own. */
    int32_t keeps_boundary;
    /** Whether to fill the default slot (backend "auto") when it is empty. */
    int32_t is_default;
    int32_t (*mesh_region)(void* user_data, const mio_plugin_tet_request* request,
                           mio_plugin_tet_result* result, char* error, size_t error_size);
} mio_plugin_tet_mesher;

/* --- quad remeshers: remesh_quads ------------------------------------------ */

typedef struct mio_plugin_quad_request {
    size_t struct_size;
    int64_t num_points;
    const double* points; /**< `num_points * 3` */
    int64_t num_triangles;
    const int64_t* triangles; /**< `num_triangles * 3` */
    int64_t target_faces;
    int32_t sharp;    /**< keep and follow the sharp edges */
    int32_t boundary; /**< keep the boundary */
    int32_t adaptive; /**< let the size follow the curvature */
    int32_t dominant; /**< triangles are allowed */
    int32_t seed;
    int32_t reserved; /**< 0 */
} mio_plugin_quad_request;

typedef struct mio_plugin_quad_result {
    size_t struct_size;
    int64_t num_points;
    double* points; /**< `num_points * 3` */
    int64_t num_quads;
    int64_t* quads; /**< `num_quads * 4` */
    int64_t num_triangles;
    int64_t* triangles; /**< `num_triangles * 3` */
} mio_plugin_quad_result;

typedef struct mio_plugin_quad_remesher {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    int32_t (*remesh)(void* user_data, const mio_plugin_quad_request* request,
                      mio_plugin_quad_result* result, char* error, size_t error_size);
} mio_plugin_quad_remesher;

/* --- graph partitioners: partition ------------------------------------------ */

/** A symmetric graph in compressed rows. */
typedef struct mio_plugin_graph_request {
    size_t struct_size;
    int64_t num_vertices;
    const int64_t* row_offsets; /**< `num_vertices + 1` */
    const int64_t* neighbours;  /**< `row_offsets[num_vertices]` */
    const int64_t* weights;     /**< one positive weight per vertex, or NULL */
    int32_t num_parts;
    int32_t mode;     /**< 0 fast, 1 balanced, 2 strong */
    double imbalance; /**< the allowed fraction, in (0, 1) */
    int32_t seed;
    int32_t reserved; /**< 0 */
} mio_plugin_graph_request;

typedef struct mio_plugin_graph_partitioner {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    /** Writes a part in `[0, num_parts)` for each vertex into `parts`, which the
     *  host allocated. */
    int32_t (*partition)(void* user_data, const mio_plugin_graph_request* request, int64_t* parts,
                         char* error, size_t error_size);
} mio_plugin_graph_partitioner;

/* --- surface booleans: boolean ----------------------------------------------- */

typedef struct mio_plugin_boolean_request {
    size_t struct_size;
    int32_t op;       /**< 0 union, 1 difference, 2 intersection */
    int32_t reserved; /**< 0 */
    int64_t num_points_a;
    const double* points_a; /**< `num_points_a * 3` */
    int64_t num_triangles_a;
    const int64_t* triangles_a; /**< `num_triangles_a * 3` */
    int64_t num_points_b;
    const double* points_b;
    int64_t num_triangles_b;
    const int64_t* triangles_b;
} mio_plugin_boolean_request;

typedef struct mio_plugin_surface {
    size_t struct_size;
    int64_t num_points;
    double* points; /**< `num_points * 3` */
    int64_t num_triangles;
    int64_t* triangles; /**< `num_triangles * 3` */
} mio_plugin_surface;

typedef struct mio_plugin_boolean {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    int32_t (*compute)(void* user_data, const mio_plugin_boolean_request* request,
                       mio_plugin_surface* result, char* error, size_t error_size);
} mio_plugin_boolean;

/* --- coordinate reference systems: reproject ----------------------------------- */

typedef struct mio_plugin_crs {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    /** Moves the points in place from `source` to `target`, each `EPSG:<code>`,
     *  WKT2 or a PROJ string; easting or longitude comes first. */
    int32_t (*transform)(void* user_data, const char* source, const char* target,
                         int64_t num_points, double* points, char* error, size_t error_size);
} mio_plugin_crs;

/* --- remeshers: adapt, discretize_levelset, mesh_domain, move -------------------- */

/** Sizes for one named region; a negative value keeps the global one. */
typedef struct mio_plugin_local_size {
    size_t struct_size;
    const char* region;
    double hmin;
    double hmax;
    double hausd;
} mio_plugin_local_size;

/** What the four operations share. A negative size, distance or gradation leaves
 *  the remesher's own default. */
typedef struct mio_plugin_remesh_params {
    size_t struct_size;
    double hmin;
    double hmax;
    double hausd;
    double hgrad;
    double hgradreq;
    double angle_detection; /**< degrees; at most 0 turns the detection off */
    int32_t optim;
    int32_t no_insert;
    int32_t no_swap;
    int32_t no_move;
    int32_t no_surf;
    int32_t nreg;
    int32_t opnbdy;
    int32_t verbose;
    int64_t mem_mb;     /**< -1: no limit asked for */
    int64_t num_frozen; /**< 0, or the number of points */
    const uint8_t* frozen;
    int64_t num_required;
    const char* const* required; /**< the names of the regions to keep */
    int64_t num_local;
    const mio_plugin_local_size* local;
} mio_plugin_remesh_params;

typedef struct mio_plugin_adapt_opts {
    size_t struct_size;
    double hsiz;        /**< a constant size, or negative */
    const char* size;   /**< a point_data array of sizes, or "" */
    const char* metric; /**< a point_data array of symmetric tensors, or "" */
} mio_plugin_adapt_opts;

/** The cells of `medit:ref` `ref` are cut into two references, or kept whole. */
typedef struct mio_plugin_material {
    size_t struct_size;
    int64_t ref;
    int64_t ref_inside;
    int64_t ref_outside;
    int32_t split;
    int32_t reserved; /**< 0 */
} mio_plugin_material;

typedef struct mio_plugin_levelset_opts {
    size_t struct_size;
    const char* level_set; /**< a one-component point_data array */
    double isovalue;
    double remove_small_components; /**< a fraction of the volume; at most 0 keeps them */
    int64_t num_materials;
    const mio_plugin_material* materials;
} mio_plugin_levelset_opts;

typedef struct mio_plugin_domain_opts {
    size_t struct_size;
    double hsiz;
    const char* size;
    int64_t num_holes;
    const double* holes; /**< `num_holes * 2`: a point inside each hole */
} mio_plugin_domain_opts;

typedef struct mio_plugin_move_opts {
    size_t struct_size;
    const char* displacement; /**< a point_data vector */
    int64_t num_moving;
    const char* const* moving; /**< the names of the regions that follow it */
    int32_t lagrangian;        /**< 0 moves, 1 also swaps, 2 also inserts and collapses */
    int32_t reserved; /**< 0 */
} mio_plugin_move_opts;

typedef struct mio_plugin_remesh_report {
    size_t struct_size;
    int32_t low_failure;    /**< a valid mesh the remesher could not finish */
    int32_t reserved;       /**< 0 */
    char* library;          /**< the library that ran */
    char* warnings;         /**< one per line */
    int64_t num_elements_in; /**< the elements it remeshed, and those of the result */
    int64_t num_elements_out;
    int64_t num_subdomains; /**< mesh_domain only */
    int64_t num_holes;
} mio_plugin_remesh_report;

/** A remesher. An operation that it does not have is NULL. */
typedef struct mio_plugin_remesher {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    int32_t index_bits; /**< the width of the library's indices, 32 or 64 */
    int32_t reserved;   /**< 0 */
    int32_t (*adapt)(void* user_data, const mio_plugin_mesh* mesh,
                     const mio_plugin_remesh_params* params, const mio_plugin_adapt_opts* opts,
                     mio_plugin_mesh* result, mio_plugin_remesh_report* report, char* error,
                     size_t error_size);
    int32_t (*discretize_levelset)(void* user_data, const mio_plugin_mesh* mesh,
                                   const mio_plugin_remesh_params* params,
                                   const mio_plugin_levelset_opts* opts, mio_plugin_mesh* result,
                                   mio_plugin_remesh_report* report, char* error,
                                   size_t error_size);
    int32_t (*mesh_domain)(void* user_data, const mio_plugin_mesh* boundary,
                           const mio_plugin_remesh_params* params,
                           const mio_plugin_domain_opts* opts, mio_plugin_mesh* result,
                           mio_plugin_remesh_report* report, char* error, size_t error_size);
    int32_t (*move)(void* user_data, const mio_plugin_mesh* mesh,
                    const mio_plugin_remesh_params* params, const mio_plugin_move_opts* opts,
                    mio_plugin_mesh* result, mio_plugin_remesh_report* report, char* error,
                    size_t error_size);
} mio_plugin_remesher;

/* --- the OpenVDB format ------------------------------------------------------------ */

/** Reads and writes `.vdb` files as lattices of hexahedra. Paths are UTF-8. */
typedef struct mio_plugin_openvdb {
    size_t struct_size;
    const char* name;
    const char* version;
    void* user_data;
    int32_t (*read)(void* user_data, const char* path, mio_plugin_mesh* result, char* error,
                    size_t error_size);
    int32_t (*write)(void* user_data, const char* path, const mio_plugin_mesh* mesh, char* error,
                     size_t error_size);
} mio_plugin_openvdb;

/* --- viewers: the native CLI's view and screenshot --------------------------------- */

typedef struct mio_plugin_view_opts {
    size_t struct_size;
    const char* kind;     /**< "auto", "surface", "volume", "curve" or "points" */
    const char* color_by; /**< the array to colour by, "" for none */
    const char* name;     /**< the name to show for the mesh */
    int32_t width;        /**< of a screenshot, in pixels */
    int32_t height;
    int32_t transparent; /**< whether a screenshot's background is */
    int32_t reserved;    /**< 0 */
} mio_plugin_view_opts;

/** Called on the thread that runs the program's `main`. */
typedef struct mio_plugin_viewer {
    size_t struct_size;
    const char* name; /**< chosen with `view --backend <name>` */
    const char* version;
    void* user_data;
    /** Opens a window and returns when it is closed. */
    int32_t (*view)(void* user_data, const mio_plugin_mesh* mesh, const mio_plugin_view_opts* opts,
                    char* error, size_t error_size);
    /** Draws a PNG file without a window, or NULL. */
    int32_t (*screenshot)(void* user_data, const mio_plugin_mesh* mesh,
                          const mio_plugin_view_opts* opts, const char* path, char* error,
                          size_t error_size);
} mio_plugin_viewer;

/* --- the host ------------------------------------------------------------------------ */

/**
 * What meshio++ offers a plugin. A provider never replaces one that is already
 * there: registering returns MIO_PLUGIN_OK then too, and the provider is not used.
 */
typedef struct mio_plugin_host {
    size_t struct_size;
    int32_t api_version;
    int32_t reserved;         /**< 0 */
    const char* host_version; /**< the release, "24.0.0" */
    /** At least `size` zeroed bytes, aligned as `malloc` does, or NULL. */
    void* (*alloc)(size_t size);
    /** Frees what `alloc` returned (or NULL): for a pointer that no result holds. */
    void (*free)(void* pointer);
    /** One line for the log of the host. */
    void (*log)(int32_t level, const char* message);
    int32_t (*register_tet_mesher)(const mio_plugin_tet_mesher* provider);
    int32_t (*register_quad_remesher)(const mio_plugin_quad_remesher* provider);
    int32_t (*register_graph_partitioner)(const mio_plugin_graph_partitioner* provider);
    int32_t (*register_boolean)(const mio_plugin_boolean* provider);
    int32_t (*register_crs)(const mio_plugin_crs* provider);
    int32_t (*register_remesher)(const mio_plugin_remesher* provider);
    int32_t (*register_openvdb)(const mio_plugin_openvdb* provider);
    int32_t (*register_viewer)(const mio_plugin_viewer* provider);
} mio_plugin_host;

/** The type of the entry point `mio_plugin_init_v1`. */
typedef int32_t (*mio_plugin_init_fn)(const mio_plugin_host* host, char* error, size_t error_size);

/** Writes `message` into the host's error buffer and returns `status`. */
static inline int32_t mio_plugin_set_error(char* error, size_t error_size, int32_t status,
                                           const char* message) {
    if (error != NULL && error_size > 0) {
        size_t i = 0;
        if (message != NULL)
            for (; i + 1 < error_size && message[i] != '\0'; ++i)
                error[i] = message[i];
        error[i] = '\0';
    }
    return status;
}

#ifdef __cplusplus
}
#endif
/* NOLINTEND(modernize-*,readability-identifier-naming) */

#endif /* MESHIOPLUSPLUS_PLUGIN_API_H */
