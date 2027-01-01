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

/**
 * @file meshioplusplus.h
 * @brief The meshio++ C API: a stable, pure-C99 interface to the C++ mesh
 *        I/O core, shipped as the `libmeshioplusplus` shared library. This is
 *        the only installed header -- the C++ headers behind it make no ABI
 *        promise.
 *
 * Conventions (the whole contract in five rules):
 *  1. Every fallible function returns a `mio_status` (`MIO_OK == 0`) or, for
 *     pointer/count returns, `NULL`/`-1`; the failure message is retrievable
 *     via mio_last_error() (thread-local, valid until the next mio_* call on
 *     the same thread). No C++ exception ever crosses this ABI.
 *  2. Setters COPY caller memory; the caller's buffers can be freed as soon
 *     as the call returns.
 *  3. Getters are ZERO-COPY: returned data pointers alias mesh-owned memory
 *     and stay valid until the next mutating `mio_mesh_*` call on that mesh
 *     or mio_mesh_free() -- read-only accessors never invalidate them.
 *  4. Arrays are row-major (C order). Points are `(num_points, dim)`,
 *     connectivity `(num_cells, nodes_per_cell)` with 0-based node indices.
 *  5. String getters use the snprintf convention: they copy at most
 *     `buflen - 1` bytes plus a NUL into `buf` (when `buflen > 0`) and
 *     return the full length excluding the NUL, or -1 on error.
 *
 * File I/O (`mio_read`/`mio_write`/`mio_convert`) infers the format from the
 * path's extension when `format` is NULL or ""; ambiguous extensions default
 * to `.msh` -> gmsh and `.inp` -> abaqus (pass "ansys"/"freefem"/"ansysinp"
 * explicitly instead). Formats backed by optional dependencies (cgns, h5m,
 * hmf, med need HDF5; exodus needs netCDF) exist only in builds configured
 * with them -- probe with mio_format_readable()/mio_format_writable().
 */

#ifndef MESHIOPLUSPLUS_H
#define MESHIOPLUSPLUS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(MIO_SHARED)
#ifdef MIO_BUILDING
#define MIO_API __declspec(dllexport)
#else
#define MIO_API __declspec(dllimport)
#endif
#elif defined(__GNUC__)
#define MIO_API __attribute__((visibility("default")))
#else
#define MIO_API
#endif

/** Opaque mesh handle. Create with mio_mesh_create()/mio_read(); destroy
 *  with mio_mesh_free(). Not thread-safe per handle (distinct handles may be
 *  used from distinct threads freely). */
typedef struct mio_mesh mio_mesh;

/** Opaque result of mio_reorder(): owns the renumbered mesh plus the applied
 *  node/cell permutations. Destroy with mio_reorder_result_free(). */
typedef struct mio_reorder_result mio_reorder_result;

/** Opaque result of mio_diff(): the structured mesh comparison report. Destroy
 *  with mio_diff_result_free(). */
typedef struct mio_diff_result mio_diff_result;

/** Opaque result of mio_split(): the ordered submesh pieces. Destroy with
 *  mio_split_result_free(). */
typedef struct mio_split_result mio_split_result;
typedef struct mio_sequence mio_sequence;

/** Opaque result of mio_convert_cells(): the converted mesh plus the point/cell
 *  index maps. Destroy with mio_convert_cells_result_free(). */
typedef struct mio_convert_cells_result mio_convert_cells_result;

/** Opaque result of mio_subdivide(): the subdivided mesh plus the per-block
 *  cell index maps. Unlike mio_convert_cells_result, there is no point map --
 *  subdivide never prunes or renumbers an original point. Destroy with
 *  mio_subdivide_result_free(). */
typedef struct mio_subdivide_result mio_subdivide_result;

/** Opaque result of mio_agglomerate(): the coarsened mesh plus a single FLAT
 *  cell index map (unlike mio_subdivide_result's per-block one -- an output
 *  cell's index is a function of which group it joined, not which input
 *  block it came from). There is likewise no point map. Destroy with
 *  mio_agglomerate_result_free(). */
typedef struct mio_agglomerate_result mio_agglomerate_result;

/** Opaque result of mio_tet_to_poly(): the polyhedral dual mesh plus a FLAT
 *  vertex map (output global cell -> the input vertex it was built around)
 *  and the counts. Destroy with mio_tet_to_poly_result_free(). */
typedef struct mio_tet_to_poly_result mio_tet_to_poly_result;

/** Opaque result of mio_refine(): the refined mesh plus the point/cell index
 *  maps. Destroy with mio_refine_result_free(). */
typedef struct mio_refine_result mio_refine_result;

/** Opaque result of mio_decimate(): the decimated mesh plus the point/cell
 *  index maps and the collapse summary. Destroy with
 *  mio_decimate_result_free(). */
typedef struct mio_decimate_result mio_decimate_result;

/** Opaque result of mio_decimate_volume(): the decimated TET mesh plus the
 *  point/cell index maps and the collapse summary. A separate result type
 *  from mio_decimate_result -- decimate_volume is a separate operation, not a
 *  mode on decimate. Destroy with mio_decimate_volume_result_free(). */
typedef struct mio_decimate_volume_result mio_decimate_volume_result;

/** Opaque result of mio_find_interface(): owns the master-facet mesh and both
 * source Side-region entry arrays. Destroy with mio_find_interface_result_free(). */
typedef struct mio_find_interface_result mio_find_interface_result;

/** Opaque result of mio_contact_pairs(): owns projection arrays. Destroy with
 * mio_contact_pairs_result_free(). */
typedef struct mio_contact_pairs_result mio_contact_pairs_result;

/** Opaque result of mio_partition(): the pieces plus their point/cell index
 *  maps. Destroy with mio_partition_result_free(). */
typedef struct mio_partition_result mio_partition_result;

typedef enum mio_status {
    MIO_OK = 0,              /**< success */
    MIO_ERR_READ = 1,        /**< file could not be parsed / read-side failure */
    MIO_ERR_WRITE = 2,       /**< mesh could not be serialized / write-side failure */
    MIO_ERR_INVALID_ARG = 3, /**< NULL handle/pointer, bad dtype, bad shape, ... */
    MIO_ERR_NOT_FOUND = 4,   /**< unknown format/data name/block index */
    MIO_ERR_UNSUPPORTED = 5, /**< valid but unsupported (e.g. ragged connectivity) */
    MIO_ERR_INTERNAL = 6,    /**< unexpected failure; see mio_last_error() */
    MIO_ERR_CANCELLED = 7    /**< operation cancelled via cancel token or progress callback */
} mio_status;

/** Overall outcome of comparing two meshes (see mio_diff()), in increasing
 *  order of severity — mirrors meshioplusplus::DiffVerdict. */
typedef enum mio_diff_verdict {
    MIO_DIFF_IDENTICAL = 0,              /**< structurally equal, values bitwise-equal */
    MIO_DIFF_EQUAL_WITHIN_TOLERANCE = 1, /**< values drifted but within tolerance */
    MIO_DIFF_DIFFERENT = 2               /**< a structural or beyond-tolerance difference */
} mio_diff_verdict;

/** Element dtypes, matching numpy's fixed-width scalars. */
typedef enum mio_dtype {
    MIO_FLOAT32 = 0,
    MIO_FLOAT64 = 1,
    MIO_INT8 = 2,
    MIO_INT16 = 3,
    MIO_INT32 = 4,
    MIO_INT64 = 5,
    MIO_UINT8 = 6,
    MIO_UINT16 = 7,
    MIO_UINT32 = 8,
    MIO_UINT64 = 9
} mio_dtype;

/** Maximum rank of any data array crossing this API (out-param shape arrays
 *  must have at least this many elements). */
#define MIO_MAX_NDIM 8

/* X(EnumName) -- one entry per meshio++ cell type, in the exact order of the
 * C++ `meshioplusplus::CellType` enum (src/cpp/include/meshioplusplus/
 * cell_type.hpp). c_api.cpp static_asserts every entry and the terminal
 * MIO_CELL_Custom against the C++ enum, so any drift between the two lists
 * is a compile error, never a runtime mismatch. */
#define MIO_CELL_TYPES(X)                                                                          \
    X(Vertex)                                                                                      \
    X(Line)                                                                                        \
    X(Line3)                                                                                       \
    X(Line4)                                                                                       \
    X(Line5)                                                                                       \
    X(Line6) X(Line7) X(Line8) X(Line9) X(Line10) X(Line11) X(Triangle) X(Triangle6) X(Triangle10) \
        X(Triangle15) X(Triangle21) X(Triangle28) X(Triangle36) X(Triangle45) X(Triangle55) X(     \
            Triangle66) X(Quad) X(Quad8) X(Quad9) X(Quad16) X(Quad25) X(Quad36) X(Quad49)          \
            X(Quad64) X(Quad81) X(Quad100) X(Quad121) X(Tetra) X(Tetra10) X(Tetra20) X(Tetra35) X( \
                Tetra56) X(Tetra84) X(Tetra120) X(Tetra165) X(Tetra220) X(Tetra286) X(Hexahedron)  \
                X(Hexahedron20) X(Hexahedron24) X(Hexahedron27) X(Hexahedron64) X(Hexahedron125)   \
                    X(Hexahedron216) X(Hexahedron343) X(Hexahedron512) X(Hexahedron729)            \
                        X(Hexahedron1000) X(Hexahedron1331) X(Wedge) X(Wedge15) X(Wedge18)         \
                            X(Wedge40) X(Wedge75) X(Wedge126) X(Wedge196) X(Wedge288) X(Wedge405)  \
                                X(Wedge550) X(Pyramid) X(Pyramid13) X(Pyramid14) X(Polygon)        \
                                    X(Polyhedron) X(VtkLagrangeCurve) X(VtkLagrangeTriangle)       \
                                        X(VtkLagrangeQuadrilateral) X(VtkLagrangeTetrahedron)      \
                                            X(VtkLagrangeHexahedron) X(VtkLagrangeWedge)           \
                                                X(VtkLagrangePyramid) X(Triangle7)                 \
                                                X(VtkBezierCurve)                                  \
                                                X(VtkBezierTriangle) X(VtkBezierQuadrilateral)     \
                                                X(VtkBezierTetrahedron) X(VtkBezierHexahedron)     \
                                                X(VtkBezierWedge) X(VtkBezierPyramid)

/** Integer mirror of the meshio++ cell-type table. The string names (e.g.
 *  "tetra10") are the primary representation everywhere in this API; the
 *  enum exists for C-side switching and metadata lookup. `MIO_CELL_Custom`
 *  is the catch-all for names outside the table. */
typedef enum mio_cell_type {
#define MIO_CELL_TYPE_ENUM(Name) MIO_CELL_##Name,
    MIO_CELL_TYPES(MIO_CELL_TYPE_ENUM)
#undef MIO_CELL_TYPE_ENUM
        MIO_CELL_Custom
} mio_cell_type;

/**
 * What kind of entity a region groups. Mirrors meshioplusplus::RegionKind.
 * Declared here (rather than down with the rest of the Named regions section)
 * so mio_read_metadata's region accessors can use it too.
 */
typedef enum mio_region_kind {
    MIO_REGION_POINT = 0,
    MIO_REGION_CELL = 1,
    MIO_REGION_SIDE = 2
} mio_region_kind;

/** Fixed-size description of one region (see mio_regions_info). */
typedef struct mio_region_info {
    int32_t kind;        /**< a mio_region_kind */
    int32_t dim;         /**< topological dimension, or -1 if unspecified */
    int64_t tag;         /**< format-native integer id, or -1 if none */
    int64_t num_entries; /**< number of grouped entities (rows) */
    int64_t stride;      /**< values per entry: 2 for SIDE, else 1 (0 where entries aren't
                          *   carried at all, as in mio_read_metadata_region_info) */
} mio_region_info;

/* ---------------------------------------------------------------------
 * Version / build introspection
 * --------------------------------------------------------------------- */

/*
 * The RELEASE version as compile-time macros, so a consumer can feature-detect
 * with the preprocessor:
 *
 *     #if MIO_VERSION_AT_LEAST(9, 5, 0)
 *         mio_refine_ex(mesh, &opts);      // new in 9.5.0
 *     #else
 *         mio_refine(mesh, 1, 0);
 *     #endif
 *
 * These describe the header you COMPILED against. mio_version() below reports
 * the library you actually LINKED against, and with a shared library the two can
 * genuinely differ -- which is why both exist. (A third question, "are my
 * headers binary-compatible with that library", is answered by the ABI version
 * and its link-time sentinel; see doc/abi.md.)
 *
 * MIO_VERSION is major*10000 + minor*100 + patch, so it orders exactly like the
 * release and can be compared directly when the macro is not expressive enough.
 * These are static_asserted against the C++ MESHIOPLUSPLUS_VERSION_* macros in
 * c_api.cpp, and CMake hard-fails at configure time if either disagrees with
 * project(... VERSION ...), so the copies cannot drift.
 */
#define MIO_VERSION_MAJOR 23
#define MIO_VERSION_MINOR 1
#define MIO_VERSION_PATCH 1
#define MIO_VERSION (MIO_VERSION_MAJOR * 10000 + MIO_VERSION_MINOR * 100 + MIO_VERSION_PATCH)

/** Whether the header being compiled against is at least major.minor.patch. */
#define MIO_VERSION_AT_LEAST(major, minor, patch) \
    (MIO_VERSION >= ((major) * 10000 + (minor) * 100 + (patch)))

/** Whether the header being compiled against is older than major.minor.patch. */
#define MIO_VERSION_BEFORE(major, minor, patch) (!MIO_VERSION_AT_LEAST(major, minor, patch))

/**
 * @return the meshio++ version string of the LINKED library, e.g. "9.6.0"
 *         (static storage). Compare with the MIO_VERSION_* macros above, which
 *         describe the header this call was compiled against.
 */
MIO_API const char* mio_version(void);

/** @return the compile-time mesh backend: "meshio", "native", or "kratos"
 *          (static storage). */
MIO_API const char* mio_mesh_backend(void);

/** @return 1 if `format` (e.g. "gmsh", "vtu", "med") is readable in this
 *          build, 0 otherwise. */
MIO_API int mio_format_readable(const char* format);

/** Loads provider plugins: shared libraries that supply the OpenCASCADE, Netgen
 *  or MMG backend at run time (roadmap 4.7.3; see `doc/c_api.md`).
 *  @param paths libraries and directories (searched for `meshioplusplus_plugin_*`
 *         libraries), separated by `:` (`;` on Windows). NULL reads the
 *         `MESHIOPLUSPLUS_PLUGIN_PATH` environment variable, which this library
 *         also reads itself when it first needs a provider.
 *  @return the number of plugins that registered a provider (0 when none did, or
 *          where loading is unavailable). A plugin built for another release, or
 *          that cannot be opened, is skipped and logged; it never replaces a
 *          provider that is already present. Call before the first operation
 *          that needs the backend, then probe with `mio_has_occt()`,
 *          `mio_has_netgen()` and `mio_has_mmg()`. */
MIO_API int mio_load_plugins(const char* paths);

/** @return 1 if `format` is writable in this build, 0 otherwise (read-only
 *          formats like "openfoam" report 0). */
MIO_API int mio_format_writable(const char* format);

/** @return the failure message of the most recent failed mio_* call on this
 *          thread ("" if none). Valid until the next mio_* call on the same
 *          thread; never NULL. */
MIO_API const char* mio_last_error(void);

/* ---------------------------------------------------------------------
 * Cell-type metadata
 * --------------------------------------------------------------------- */

/** @return the meshio name of `t` (e.g. "tetra10"; "" for MIO_CELL_Custom or
 *          out-of-range values). Static storage. */
MIO_API const char* mio_cell_type_name(mio_cell_type t);

/** @return the enum value for a meshio cell-type name, or MIO_CELL_Custom if
 *          `name` is NULL or not in the table. */
MIO_API mio_cell_type mio_cell_type_from_name(const char* name);

/** @return the fixed nodes-per-cell of `t`, or -1 for variable-size types
 *          (polygon, polyhedron, VTK Lagrange and Bezier) and MIO_CELL_Custom. */
MIO_API int mio_cell_type_num_nodes(mio_cell_type t);

/** @return the topological dimension (0-3) of `t`, or -1 for MIO_CELL_Custom. */
MIO_API int mio_cell_type_dimension(mio_cell_type t);

/* ---------------------------------------------------------------------
 * Lifecycle & file I/O
 * --------------------------------------------------------------------- */

/** @return a new empty mesh, or NULL on allocation failure. */
MIO_API mio_mesh* mio_mesh_create(void);

/** Destroy a mesh and every pointer previously handed out from it. NULL-safe. */
MIO_API void mio_mesh_free(mio_mesh* mesh);

/**
 * Read a mesh file.
 * @param path   filesystem path.
 * @param format explicit format name, or NULL/"" to infer from the extension.
 * @return the mesh, or NULL on failure (see mio_last_error()).
 */
MIO_API mio_mesh* mio_read(const char* path, const char* format);

/**
 * Options narrowing what a read materializes (selective / partial reads).
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI.
 * New fields may only be appended, replacing `reserved` capacity; never
 * reorder, resize or repurpose an existing field. Always zero-initialize
 * through mio_read_opts_init() rather than by hand, so fields added later
 * default sensibly in code compiled against an older header.
 */
typedef struct mio_read_opts {
    int points_only;   /**< read geometry only, skipping every data array */
    int metadata_only; /**< read the header/summary only (see mio_read_metadata) */
    /** NULL = every array; otherwise `num_arrays` names to keep. An array
     *  count of 0 with a non-NULL pointer means "no arrays" -- the distinction
     *  from NULL is deliberate and load-bearing. Names absent from the file
     *  are ignored. The pointed-to strings are copied during the call. */
    const char* const* arrays;
    int64_t num_arrays;
    int mmap_mode; /**< 0 = auto, 1 = on, 2 = off */
    /** Which step of a multi-step file to materialize: 0 (the default) is the
     *  first, preserving the historical behaviour; negative counts from the end.
     *  Out of range fails the call rather than clamping. Honoured by formats
     *  carrying a time series (currently exodus); ignored by the rest.
     *  Takes one of the former `reserved` slots, keeping the struct's size and
     *  every preceding field's offset unchanged. */
    int64_t time_step;
    /** Nonzero downgrades "this reader cannot represent construct X" errors to
     *  a warning plus a skip, where the reader can do that and still return a
     *  correct mesh (currently mdpa's Table/Geometries/Mesh/Constraints blocks,
     *  which mio_read_with_info() keeps instead).
     *  It is NOT "ignore all errors": a malformed file, a truncated block or a
     *  bad node reference still fails the call. 0 (the default) preserves the
     *  historical behaviour. Takes one of the former `reserved` slots, keeping
     *  the struct's size and every preceding field's offset unchanged. */
    int64_t lenient;
    /** Which piece of a partitioned file to keep (CGNS bases, VTKHDF partitions or composite
     *  blocks); meaningful only when `piece_set` is nonzero. 0 is the first,
     *  negative counts from the end (-1 = last); out of range fails the call
     *  naming the piece count. Takes one of the former `reserved` slots, keeping
     *  the struct's size and every preceding field's offset unchanged. */
    int64_t piece;
    /** Nonzero means `piece` was chosen. 0 (the default, and what
     *  mio_read_opts_init() or any zero-initialization gives) merges every piece
     *  into one mesh with one cell region per piece. A separate flag rather than a
     *  `-1` sentinel: a hand-zeroed struct must not silently ask for piece 0 alone.
     *  Takes one of the former `reserved` slots; size unchanged. */
    int64_t piece_set;
    /** Nonzero removes the ghost cells (halo) of a partitioned `.pvtu`/`.pvtp`/`.pvd`:
     *  every cell with a `vtkGhostType` bit set, and the points only they used. 0
     *  (the default) keeps them. Every other reader ignores it. Takes one of the
     *  former `reserved` slots, keeping the struct's size and every preceding
     *  field's offset unchanged. */
    int64_t drop_ghosts;
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_read_opts;

/** Initialize `opts` to the defaults (read everything). Always use this. */
MIO_API void mio_read_opts_init(mio_read_opts* opts);

/**
 * Read a mesh file honouring `opts`. `mio_read` is exactly
 * `mio_read_ex(path, format, <defaults>)` and is unchanged.
 *
 * Formats without a native selective path are read in full; the options are
 * still honoured, just without the saving.
 * @return the mesh, or NULL on failure (see mio_last_error()).
 */
MIO_API mio_mesh* mio_read_ex(const char* path, const char* format, const mio_read_opts* opts);

/** Opaque file summary. Destroy with mio_read_metadata_free(). */
typedef struct mio_read_metadata mio_read_metadata;

/**
 * Summarize a mesh file without loading its heavy arrays.
 * @return a result handle (free with mio_read_metadata_free), or NULL on failure.
 */
MIO_API mio_read_metadata* mio_read_metadata_create(const char* path, const char* format);

/** @return number of points, or -1 on error. */
MIO_API int64_t mio_read_metadata_num_points(const mio_read_metadata* meta);
/** @return coordinate dimension, or -1 on error. */
MIO_API int64_t mio_read_metadata_point_dim(const mio_read_metadata* meta);
/** @return total cells over all blocks, or -1 on error. */
MIO_API int64_t mio_read_metadata_num_cells(const mio_read_metadata* meta);
/** @return number of cell blocks, or -1 on error. */
MIO_API int64_t mio_read_metadata_num_cell_blocks(const mio_read_metadata* meta);

/**
 * The `index`-th cell block's shape. Any out pointer may be NULL.
 * `num_nodes_per_cell` is 0 for a ragged block (`is_ragged` nonzero).
 */
MIO_API mio_status mio_read_metadata_cell_block(const mio_read_metadata* meta, int64_t index,
                                                int64_t* num_cells, int64_t* num_nodes_per_cell,
                                                int* is_ragged);

/**
 * Copy the `index`-th cell block's meshio type name into `buf`.
 * @return the required length excluding the NUL, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_cell_block_type(const mio_read_metadata* meta, int64_t index,
                                                  char* buf, int64_t buflen);

/**
 * @return number of time steps the file records, or -1 on error.
 *
 * 0 for a format with no time concept. This is the count `mio_read_opts.time_step`
 * may name, so it is what makes a step request checkable before issuing it.
 */
MIO_API int64_t mio_read_metadata_num_time_values(const mio_read_metadata* meta);

/**
 * Copy the recorded time values into `out` (at most `count` of them).
 * @return the number written, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_time_values(const mio_read_metadata* meta, double* out,
                                              int64_t count);

/**
 * @return number of named regions the file carries, or -1 on error.
 *
 * Populated whenever the summary came from an already-read mesh (every
 * fallback path, and any format -- like exodus -- that always falls back); 0
 * on a native metadata path that declined a full read, since none of the
 * formats with such a path (VTU/VTP/XDMF/Gmsh 4.1) currently map regions at
 * all, so this is never a wrong answer.
 */
MIO_API int64_t mio_read_metadata_num_regions(const mio_read_metadata* meta);

/**
 * Copy the `index`-th region's name into `buf`.
 * @return the required length excluding the NUL, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_region_name(const mio_read_metadata* meta, int64_t index,
                                              char* buf, int64_t buflen);

/**
 * The `index`-th region's kind/dim/tag/entry count. Reuses `mio_region_info`'s
 * shape (see the Named regions section below); `stride` is meaningless here
 * (no entries are carried) and is always 0.
 */
MIO_API mio_status mio_read_metadata_region_info(const mio_read_metadata* meta, int64_t index,
                                                 mio_region_info* out);

/** @return number of data-array names at `location` (a mio_data_location), or -1. */
MIO_API int64_t mio_read_metadata_num_names(const mio_read_metadata* meta, int location);

/**
 * Copy the `index`-th data-array name at `location` into `buf`.
 * @return the required length excluding the NUL, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_name(const mio_read_metadata* meta, int location, int64_t index,
                                       char* buf, int64_t buflen);

/**
 * The bounding box, when one was computed.
 * @return MIO_OK and fills `min`/`max` (3 doubles each, either may be NULL), or
 *         MIO_ERR_NOT_FOUND when no box is available -- which is the normal
 *         case for a native summary, since computing it would mean decoding the
 *         point coordinates and defeating the purpose.
 */
MIO_API mio_status mio_read_metadata_bbox(const mio_read_metadata* meta, double* min, double* max);

/**
 * Whether the whole file had to be read to produce this summary.
 * @return 1 when the format has no header-only path (the summary is still
 *         correct, just not cheap), 0 when a native path was used, -1 on error.
 */
MIO_API int mio_read_metadata_fell_back(const mio_read_metadata* meta);

/**
 * The provenance block the file carries (v10.17.0), one line per entry, comment
 * punctuation already stripped -- the read half of mio_provenance_*. Lines are
 * returned as found rather than re-parsed into fields: a block can have been
 * hand-edited, truncated by a fixed-width slot, or written by a later release
 * carrying fields this build has never heard of.
 * @return the number of lines, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_num_provenance_lines(const mio_read_metadata* meta);

/**
 * Copy provenance line `index` into `out` (NUL-terminated, truncated to `cap`).
 * @return the required buffer size including the NUL, or -1 on error.
 */
MIO_API int64_t mio_read_metadata_provenance_line(const mio_read_metadata* meta, int64_t index,
                                                  char* out, int64_t cap);

/**
 * Whether the block's first line is meshio++'s own tag format.
 * @return 1 when it is, 0 when the file carries no block or one that does not
 *         start the way this library writes one, -1 on error.
 */
MIO_API int mio_read_metadata_provenance_recognised(const mio_read_metadata* meta);

/** Destroy a summary handle. Safe to call with NULL. */
MIO_API void mio_read_metadata_free(mio_read_metadata* meta);

/** @return 1 if `format` has a native selective-read path, 0 if not, -1 on error. */
MIO_API int mio_reader_supports_options(const char* format);

/** Write a mesh. `format` as in mio_read(). */
MIO_API mio_status mio_write(const char* path, const mio_mesh* mesh, const char* format);

/** ASCII/binary selection for mio_write_opts.encoding. */
typedef enum mio_write_encoding {
    MIO_ENCODING_DEFAULT = 0, /**< the format's own default (unchanged behaviour) */
    MIO_ENCODING_ASCII = 1,
    MIO_ENCODING_BINARY = 2,
    MIO_ENCODING_RAW_APPENDED = 3 /**< vtu only: binary arrays in one raw <AppendedData> section,
                                       no base64 (since v16.21.0) */
} mio_write_encoding;

/** Compression codec for mio_write_opts.codec (VTK block codecs, or PCD LZF). */
typedef enum mio_write_codec {
    MIO_CODEC_DEFAULT = 0, /**< leave the format's default in place */
    MIO_CODEC_NONE = 1,
    MIO_CODEC_ZLIB = 2,
    MIO_CODEC_LZ4 = 3,  /**< vtkLZ4DataCompressor; ParaView-readable */
    MIO_CODEC_ZSTD = 4, /**< a meshio++ extension; ParaView cannot read it */
    MIO_CODEC_LZF = 5   /**< pcd only: binary_compressed; incompatible with ASCII */
} mio_write_codec;

/**
 * Options for how a mesh is written -- the symmetric counterpart of
 * mio_read_opts.
 *
 * ABI NOTE: identical discipline to mio_read_opts. New fields may only be
 * appended, replacing `reserved` capacity; never reorder, resize or repurpose
 * an existing field. Always zero-initialize through mio_write_opts_init().
 *
 * An option the target format cannot honour FAILS the call rather than being
 * ignored -- asking for zstd in a Gmsh file is a mistake worth reporting.
 */
typedef struct mio_write_opts {
    int encoding; /**< a mio_write_encoding value */
    int codec;    /**< a mio_write_codec value; VTK codecs or PCD LZF */
    /** printf-style float format for the ASCII writers that take one (e.g.
     *  ".16e"). NULL or empty keeps the writer's own default. Copied during
     *  the call. Currently honoured by flac3d and xyz. */
    const char* float_format;
    /** Nonzero stores a polyhedron face shared by two cells once (vtu and
     *  vtkhdf; since v24.0.0). Older VTK readers do not know the layout. */
    int64_t share_faces;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_write_opts;

/** Initialize `opts` to the defaults (exactly mio_write's behaviour). */
MIO_API void mio_write_opts_init(mio_write_opts* opts);

/**
 * Write a mesh honouring `opts`. `mio_write(path, mesh, format)` is exactly
 * `mio_write_ex(path, mesh, format, <defaults>)` and is unchanged.
 * @return MIO_OK, or an error code (see mio_last_error()).
 */
MIO_API mio_status mio_write_ex(const char* path, const mio_mesh* mesh, const char* format,
                                const mio_write_opts* opts);

/** glTF/GLB export options. Initialize with mio_gltf_opts_init; strings are
 * borrowed for the call only. Unset component/range selects magnitude/auto.
 * This is a new layout; future fields consume reserved capacity only. */
typedef struct mio_gltf_opts {
    int container;     /**< 0 auto, 1 GLB, 2 glTF + bin */
    int up_axis;       /**< 0 auto, 1 Z, 2 Y, 3 X */
    int normal_weight; /**< 0 angle, 1 area */
    int normals;
    int fields;
    int recenter;
    int by_region;
    int unlit;
    int component; /**< 0-based; only used when component_set is nonzero */
    int component_set;
    int vmin_set;
    int vmax_set;
    double split_angle; /**< degrees, default 30 */
    double scale;       /**< source units to metres, default 1 */
    double vmin;
    double vmax;
    const char* color_by;
    const char* cmap;      /**< NULL keeps viridis */
    const char* nan_color; /**< NULL keeps #808080 */
    int64_t compression;   /**< 0 none, 1 meshopt (EXT_meshopt_compression, lossless) */
    int64_t reserved[7];
} mio_gltf_opts;

MIO_API void mio_gltf_opts_init(mio_gltf_opts* opts);
/** NULL opts selects the existing glTF writer's defaults. */
MIO_API mio_status mio_write_gltf(const char* path, const mio_mesh* mesh,
                                  const mio_gltf_opts* opts);

/* ---------------------------------------------------------------------
 * Format side channels (v16.27.0)
 *
 * Some formats carry content a mesh cannot hold -- MDPA's tables,
 * geometries, Mesh blocks and constraints, for one. mio_read() refuses such
 * a file by name (or, with mio_read_opts.lenient, skips the content);
 * mio_read_with_info() keeps it in an opaque mio_format_info handle that
 * mio_write_with_info() puts back, and the per-format accessors below
 * inspect. Every accessor borrows from the handle: pointers and strings stay
 * valid until mio_format_info_free().
 * --------------------------------------------------------------------- */

/** Opaque side-channel handle. Destroy with mio_format_info_free(). */
typedef struct mio_format_info mio_format_info;

/**
 * Read a mesh, keeping what it cannot hold in `*info`.
 *
 * Formats with a side channel (currently "mdpa", "gmsh", "mfem" and "cad_json", plus
 * "exodus" in a build with netCDF, and "step" and "iges" in one with OpenCASCADE) read through their
 * full reader and set `*info` to a new handle; every other format reads exactly as
 * mio_read_ex() and sets `*info` to NULL. `opts` may be NULL (the defaults).
 * @return the mesh, or NULL on failure (`*info` is then NULL too).
 */
MIO_API mio_mesh* mio_read_with_info(const char* path, const char* format,
                                     const mio_read_opts* opts, mio_format_info** info);

/** Which geometry of a STEP file is read (mio_cad_read_opts.geometry; unreleased,
 *  after v23.1.1). */
typedef enum mio_cad_geometry {
    /** The B-rep through OpenCASCADE; the triangles an AP242 file stores when it
     *  holds no B-rep, or the build has no OpenCASCADE. */
    MIO_CAD_GEOMETRY_AUTO = 0,
    /** The B-rep, which needs OpenCASCADE. */
    MIO_CAD_GEOMETRY_BREP = 1,
    /** The stored triangles, which need none. */
    MIO_CAD_GEOMETRY_TESSELLATED = 2
} mio_cad_geometry;

/**
 * How a STEP or IGES file is read (`CadReadOptions`, brep.hpp; unreleased,
 * after v18.0.0). Fill it with mio_cad_read_opts_init(): the defaults are not
 * all zero (angular_deflection is 0.5).
 */
typedef struct mio_cad_read_opts {
    /** The chordal deflection, as a length; at most 0 takes 1e-3 of the
     *  bounding-box diagonal. */
    double deflection;
    /** The angular deflection, in radians (> 0; default 0.5). */
    double angular_deflection;
    /** Nonzero heals the shape before it is extracted: ShapeFix_Shape, then
     *  sewing at sew_tolerance. What it did is the "heal" member of the
     *  MIO_BREP_FILE string (compact JSON). */
    int32_t heal;
    /** STEP only: a mio_cad_geometry (the former `reserved32`; size unchanged). */
    int32_t geometry;
    /** The sewing tolerance, as a length (>= 0). 0 takes 1e-5 of the
     *  bounding-box diagonal (raised to the shape's own largest tolerance, at
     *  most 1e-3 of the diagonal) when healing; a positive value sews even
     *  without heal. */
    double sew_tolerance;
    int64_t reserved[4];
} mio_cad_read_opts;

/** Set `opts` to the defaults (deflection 0, angular deflection 0.5, no healing). */
MIO_API void mio_cad_read_opts_init(mio_cad_read_opts* opts);

/**
 * mio_read_with_info() with the STEP and IGES read options. `cad_opts` NULL
 * is exactly mio_read_with_info(); it is ignored for every other format.
 * @return the mesh, or NULL on failure (`*info` is then NULL too).
 */
MIO_API mio_mesh* mio_read_with_info2(const char* path, const char* format,
                                      const mio_read_opts* opts, const mio_cad_read_opts* cad_opts,
                                      mio_format_info** info);

/**
 * Write a mesh, restoring the side channel `info` came back with.
 *
 * `info` NULL is exactly mio_write(). A non-NULL `info` must belong to the
 * format being written (MIO_ERR_INVALID_ARG otherwise).
 * @return MIO_OK, or an error code (see mio_last_error()).
 */
MIO_API mio_status mio_write_with_info(const char* path, const mio_mesh* mesh, const char* format,
                                       const mio_format_info* info);

/** Copy the handle's format name ("mdpa") into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_format_info_format(const mio_format_info* info, char* buf, int64_t buflen);

/** Destroy a side-channel handle. NULL is a no-op. */
MIO_API void mio_format_info_free(mio_format_info* info);

/** Gmsh side-channel sections. BOUNDING_ENTITIES: array field 0 is a signed
 * Int32 entity-tag list per cell block. PERIODIC: field 0 is Int32[3]
 * (dimension, slave entity tag, master entity tag), field 1 is Float64[0 or 16]
 * affine coefficients, field 2 is Int64[N,2] slave/master 0-based point rows.
 * Ordering/duplicates are kept. Mesh operations do not remap the side channel.
 */
typedef enum mio_gmsh_section {
    MIO_GMSH_BOUNDING_ENTITIES = 0,
    MIO_GMSH_PERIODIC = 1
} mio_gmsh_section;

/** Number of items, or -1 on an invalid handle/section. */
MIO_API int64_t mio_gmsh_info_count(const mio_format_info* info, int32_t section);
/** Borrow an array until info is freed. Index is 0-based; shape needs space
 * for MIO_MAX_NDIM dimensions. Any output may be NULL. Invalid arguments return
 * an error status. */
MIO_API mio_status mio_gmsh_info_array(const mio_format_info* info, int32_t section, int64_t index,
                                       int32_t field, const void** data, mio_dtype* dtype,
                                       int32_t* ndim, int64_t* shape);

/** Exodus side-channel sections (an "exodus" handle, v24.0.0): what an Exodus II
 * file says beside its mesh (`ExodusInfo`, exodus.hpp).
 *  - INFO_RECORDS: one item per `info_records` line. string field 0 = its text.
 *  - QA_RECORDS: one item per producing code. string field 0 = its name, 1 =
 *    version, 2 = date, 3 = time.
 *  - ASSEMBLIES: one item per assembly (Exodus 8). int field 0 = id, 1 = what
 *    the members are (1 element blocks, 2 node sets, 3 side sets, 16
 *    assemblies), 2 = number of members; string field 0 = name, 1 + k = the
 *    name of member k (0-based).
 * mio_write_with_info() writes all three back. Mesh operations do not remap the
 * side channel: a member the written mesh lacks is dropped with a warning. */
typedef enum mio_exodus_section {
    MIO_EXODUS_INFO_RECORDS = 0,
    MIO_EXODUS_QA_RECORDS = 1,
    MIO_EXODUS_ASSEMBLIES = 2
} mio_exodus_section;

/** Number of items, or -1 on an invalid handle/section. */
MIO_API int64_t mio_exodus_info_count(const mio_format_info* info, int32_t section);
/** Integer field `field` of item `index` into `*value`. */
MIO_API mio_status mio_exodus_info_int(const mio_format_info* info, int32_t section, int64_t index,
                                       int32_t field, int64_t* value);
/** Copy string field `field` of item `index` into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_exodus_info_string(const mio_format_info* info, int32_t section, int64_t index,
                                       int64_t field, char* buf, int64_t buflen);

/** NURBS side-channel sections (an "mfem" handle, v16.40.0): the patches an
 * `MFEM NURBS mesh` was sampled from (`NurbsInfo`, nurbs.hpp). Every index is
 * 0-based; a handle of a mesh that is not NURBS has no patches.
 *  - PATCHES: one item per patch. int field 0 = parametric dimension d, 1 =
 *    space dimension; array field 0 = Int32 degrees [d], 1 = Float64 control
 *    points (n, space dimension), direction 0 fastest, 2 = Float64 weights [n],
 *    3 + j (j < d) = Float64 knot vector of direction j, 6 + k = Float64
 *    (n, components) control values of field k.
 *  - FIELDS: one item per field. string field 0 = its point-data name.
 *  - TOPOLOGY: one item (none if the source states no topology). int field 0 =
 *    dimension, 1 = topological vertices; array field 0 = Int64 patch vertices
 *    (patches, 2^d), 1 = Int64 patch attributes, 2 = Int64 boundary vertices
 *    (boundary patches, 2^(d-1)), 3 = Int64 boundary attributes, 4 = Int64
 *    edges (edges, 3: knot vector, vertex, vertex).
 *  - CELL_MAP: one item. array field 0 = Int64 patch of each element cell
 *    (the first block), 1 = Int64 (cells, 3) knot span per direction, 2 =
 *    Int64 boundary patch of each boundary cell.
 * mio_write_with_info() writes the patches back as an `MFEM NURBS mesh`; it
 * fails if the mesh is no longer their sampling. */
typedef enum mio_nurbs_section {
    MIO_NURBS_PATCHES = 0,
    MIO_NURBS_FIELDS = 1,
    MIO_NURBS_TOPOLOGY = 2,
    MIO_NURBS_CELL_MAP = 3
} mio_nurbs_section;

/** Number of items, or -1 on an invalid handle/section. */
MIO_API int64_t mio_nurbs_info_count(const mio_format_info* info, int32_t section);
/** Integer field `field` of item `index` into `*value`. */
MIO_API mio_status mio_nurbs_info_int(const mio_format_info* info, int32_t section, int64_t index,
                                      int32_t field, int64_t* value);
/** Borrow array field `field` of item `index` until info is freed. Any out
 *  pointer may be NULL; `shape` must hold MIO_MAX_NDIM entries. */
MIO_API mio_status mio_nurbs_info_array(const mio_format_info* info, int32_t section, int64_t index,
                                        int32_t field, const void** data, mio_dtype* dtype,
                                        int32_t* ndim, int64_t* shape);
/** Copy string field `field` of item `index` into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_nurbs_info_string(const mio_format_info* info, int32_t section, int64_t index,
                                      int32_t field, char* buf, int64_t buflen);

/** B-rep side-channel sections (a "cad_json" handle, or "step"/"iges" in a
 * build with OpenCASCADE): the trimmed NURBS faces, loops, edges and
 * vertices a mesh was sampled from (`BrepInfo`, brep.hpp). Every index is
 * 0-based, and nested lists are flattened in file order, each owner naming its
 * first item and how many it has. Ids are -1 where the file names the entity
 * by `brep_name` instead (string field 0); flags are 0/1.
 *  - FILE: one item. string field 0 = the file's members besides `breps`
 *    (compact JSON object text).
 *  - BREPS: int field 0 = id; array field 0/1/2 = Int64 indices of its
 *    faces, edges and vertices; string field 0 = name, 1 = extra members.
 *  - PATCHES: the face surfaces. int field 0/1 = degree in u/v; array field
 *    0 = Float64 control points (n, 3), u fastest, 1 = Float64 weights [n],
 *    2/3 = Float64 full knot vector in u/v.
 *  - FACES: int field 0 = id, 1 = patch, 2 = swapped normal, 3 = trimmed,
 *    4 = rational, 5 = reduced knots, 6/7 = first loop/number of loops,
 *    8/9 = first trim/number of trims (its loops' trims, then its embedded
 *    edges); array field 0 = Int64 control-point ids; string field 0 = name,
 *    1 = extra, 2 = the surface's extra.
 *  - LOOPS: int field 0 = face, 1/2 = first trim/number of trims; string
 *    field 0 = type ("outer", "inner"), 1 = extra.
 *  - TRIMS: int field 0 = face, 1 = loop (-1 for an embedded edge), 2 =
 *    trim index (-1 absent), 3 = curve direction; string field 0 = extra.
 *    Curve fields below describe its parameter curve.
 *  - EDGES: int field 0 = id, 1 = has a 3-D curve, 2/3 = first ref/number of
 *    refs; string field 0 = name, 1 = extra. Curve fields describe the 3-D
 *    curve.
 *  - VERTICES: int field 0 = id, 1/2 = first ref/number of refs; string field
 *    0 = name, 1 = extra.
 *  - REFS: the edges' topology entries, then the vertices'. int field 0 = id,
 *    1 = trim index (-1 absent), 2 = relative direction (-1 absent); array
 *    field 0 = Float64 local coordinates; string field 0 = name, 1 = extra.
 * Curve fields (TRIMS, EDGES): int field 10 = degree, 11 = rational, 12 =
 * reduced knots; array field 10 = Float64 control points (n, 3), 11 = Float64
 * weights, 12 = Float64 full knot vector, 13 = Int64 ids (empty for none),
 * 14 = Float64 active range ([2] or empty); string field 10 = curve extra.
 * mio_write_with_info() writes the B-rep as Kratos CAD JSON ("cad_json");
 * a "step"/"iges" handle may be written that way too. */
typedef enum mio_brep_section {
    MIO_BREP_FILE = 0,
    MIO_BREP_BREPS = 1,
    MIO_BREP_PATCHES = 2,
    MIO_BREP_FACES = 3,
    MIO_BREP_LOOPS = 4,
    MIO_BREP_TRIMS = 5,
    MIO_BREP_EDGES = 6,
    MIO_BREP_VERTICES = 7,
    MIO_BREP_REFS = 8
} mio_brep_section;

/** Number of items, or -1 on an invalid handle/section. */
MIO_API int64_t mio_brep_info_count(const mio_format_info* info, int32_t section);
/** Integer field `field` of item `index` into `*value`. */
MIO_API mio_status mio_brep_info_int(const mio_format_info* info, int32_t section, int64_t index,
                                     int32_t field, int64_t* value);
/** Borrow array field `field` of item `index` until info is freed. Any out
 *  pointer may be NULL; `shape` must hold MIO_MAX_NDIM entries. */
MIO_API mio_status mio_brep_info_array(const mio_format_info* info, int32_t section, int64_t index,
                                       int32_t field, const void** data, mio_dtype* dtype,
                                       int32_t* ndim, int64_t* shape);
/** Copy string field `field` of item `index` into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_brep_info_string(const mio_format_info* info, int32_t section, int64_t index,
                                     int32_t field, char* buf, int64_t buflen);

/**
 * The sections of an MDPA side channel. Each is a list; the accessors below
 * take a section, an item index in [0, mio_mdpa_info_count()) and, where an
 * item has several, a field number (named per section here).
 *
 *  - PROPERTIES: `Begin Properties <id>`. int field 0 = id; data entries.
 *  - ENTITY_NAMES: one per cell block. string field 0 = Kratos name (empty =
 *    derived); int field 0 = 1 for a Conditions block.
 *  - SKIPPED: what mio_read_opts.lenient skipped. string field 0 = text.
 *  - MODEL_PART_DATA: exactly one item, the non-numeric ModelPartData entries
 *    (numeric ones are field_data on the mesh); data entries.
 *  - TABLES: top-level `Begin Table`. string field 0 = header arguments
 *    ("1 TIME VALUE"); array field 0 = Float64 (rows, columns).
 *  - GEOMETRIES: `Begin Geometries` runs. string field 0 = Kratos name,
 *    1 = meshio cell type; array field 0 = Int64 (n, k) 0-based point rows,
 *    1 = Int64 geometry ids.
 *  - MESH_BLOCKS: `Begin Mesh <id>`. int field 0 = id; array field 0 =
 *    Int64 0-based point rows, 1 = element ids, 2 = condition ids (file ids);
 *    data entries (MeshData).
 *  - SUBMODELPARTS: parts with data or table/geometry/constraint membership.
 *    string field 0 = hierarchical name; array field 0 = Int64 table ids,
 *    1 = geometry ids, 2 = constraint ids (raw file ids); data entries.
 *  - RAW_BLOCKS: blocks kept verbatim (Constraints, ...). string field 0 =
 *    header line, 1 = body (lines ending in '\n'), 2 = terminator.
 */
typedef enum mio_mdpa_section {
    MIO_MDPA_PROPERTIES = 0,
    MIO_MDPA_ENTITY_NAMES = 1,
    MIO_MDPA_SKIPPED = 2,
    MIO_MDPA_MODEL_PART_DATA = 3,
    MIO_MDPA_TABLES = 4,
    MIO_MDPA_GEOMETRIES = 5,
    MIO_MDPA_MESH_BLOCKS = 6,
    MIO_MDPA_SUBMODELPARTS = 7,
    MIO_MDPA_RAW_BLOCKS = 8
} mio_mdpa_section;

/** The kind of one key/value data entry (mio_mdpa_info_data_kind). */
typedef enum mio_mdpa_value_kind {
    MIO_MDPA_VALUE_NUMBER = 0, /**< numeric: the array is Float64 */
    MIO_MDPA_VALUE_TEXT = 1,   /**< text only: string field 1 */
    MIO_MDPA_VALUE_TABLE = 2   /**< an inline table: the key is its header arguments */
} mio_mdpa_value_kind;

/** @return the number of items in `section`, or -1 on error (not an MDPA
 *  handle, unknown section). */
MIO_API int64_t mio_mdpa_info_count(const mio_format_info* info, int32_t section);

/** Copy string field `field` of item `index` into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_mdpa_info_string(const mio_format_info* info, int32_t section, int64_t index,
                                     int32_t field, char* buf, int64_t buflen);

/** Integer field `field` of item `index` into `*value`. */
MIO_API mio_status mio_mdpa_info_int(const mio_format_info* info, int32_t section, int64_t index,
                                     int32_t field, int64_t* value);

/** Borrow array field `field` of item `index`. Any out pointer may be NULL;
 *  `shape` must hold MIO_MAX_NDIM entries. */
MIO_API mio_status mio_mdpa_info_array(const mio_format_info* info, int32_t section, int64_t index,
                                       int32_t field, const void** data, mio_dtype* dtype,
                                       int32_t* ndim, int64_t* shape);

/** @return the number of key/value data entries of item `index` (sections
 *  PROPERTIES, MODEL_PART_DATA, MESH_BLOCKS, SUBMODELPARTS), or -1 on error. */
MIO_API int64_t mio_mdpa_info_data_count(const mio_format_info* info, int32_t section,
                                         int64_t index);

/** @return a mio_mdpa_value_kind for data entry `entry` of item `index`, or -1. */
MIO_API int32_t mio_mdpa_info_data_kind(const mio_format_info* info, int32_t section, int64_t index,
                                        int64_t entry);

/** Copy data entry `entry`'s key (`field` 0) or text value (`field` 1, empty
 *  unless the kind is TEXT) into `buf`.
 *  @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_mdpa_info_data_string(const mio_format_info* info, int32_t section,
                                          int64_t index, int64_t entry, int32_t field, char* buf,
                                          int64_t buflen);

/** Borrow data entry `entry`'s numeric value: Float64, shape (1) for a number,
 *  (rows, columns) for a table, 0 elements for text. */
MIO_API mio_status mio_mdpa_info_data_array(const mio_format_info* info, int32_t section,
                                            int64_t index, int64_t entry, const void** data,
                                            mio_dtype* dtype, int32_t* ndim, int64_t* shape);

/**
 * Provenance (v10.16.0, see detail/provenance.hpp for the full design): the
 * opt-in richer block a writer with a free-text header slot can render
 * (source, target, operation chain, conversion assumptions, timestamp)
 * alongside the unconditional one-line tag every writer has emitted since
 * v10.15.0. Mode is one of the mio_provenance_mode values below; Off (0)
 * reproduces that unconditional tag exactly, which is what every mio_write
 * call already does with no scope open.
 */
typedef enum mio_provenance_mode {
    MIO_PROVENANCE_OFF = 0,         /**< the default: just the one-line tag */
    MIO_PROVENANCE_BEST_EFFORT = 1, /**< the full block where the target slot allows it */
    MIO_PROVENANCE_REQUIRED = 2     /**< the full block, or MIO_ERR_UNSUPPORTED naming why not */
} mio_provenance_mode;

/**
 * Opens a provenance scope for the current thread. Nests: a later
 * mio_provenance_scope_end() restores whatever was active before this call
 * (including "nothing", the default). Every mio_write/mio_write_ex call made
 * while a scope is open renders under it.
 * @return MIO_OK, or MIO_ERR_INVALID_ARG if `mode` is not a mio_provenance_mode value.
 */
MIO_API mio_status mio_provenance_scope_begin(int mode);

/** Closes the most recently opened scope. Call exactly once per matching
 *  mio_provenance_scope_begin(); a stray call with none open is a no-op. */
MIO_API void mio_provenance_scope_end(void);

/** Records one conversion assumption against the active scope (a short
 *  stable `category` slug plus a human-readable `detail`). A no-op outside a
 *  scope, so it is safe to call unconditionally from any writer. Duplicate
 *  (category, detail) pairs are collapsed. */
MIO_API void mio_provenance_note(const char* category, const char* detail);

/** Sets the source path/format on the active record. A no-op outside a scope. */
MIO_API void mio_provenance_set_source(const char* path, const char* format);

/** Sets the target format/encoding/codec/float_format on the active record
 *  (pass "" for a field that does not apply). A no-op outside a scope. */
MIO_API void mio_provenance_set_target(const char* format, const char* encoding, const char* codec,
                                       const char* float_format);

/** Read `in_path` and immediately write it to `out_path` (the CLI's
 *  `convert`), without materializing a handle for the caller. */
MIO_API mio_status mio_convert(const char* in_path, const char* in_format, const char* out_path,
                               const char* out_format);

/* ---------------------------------------------------------------------
 * Mesh operations (computations on a mesh, not file formats)
 * --------------------------------------------------------------------- */

/* ---------------------------------------------------------------------
 * Mesh operations (computations on a mesh, not file formats)
 * --------------------------------------------------------------------- */

/**
 * Extract the boundary of a mesh's highest-dimension cells as a new mesh.
 * Volume cells -> boundary faces; a 2D surface mesh -> boundary edges.
 * @param mesh             input mesh.
 * @param record_parent_ids nonzero to attach an int64 cell_data
 *                          "surface:parent_cell" (owning input-cell index).
 * @return the boundary mesh, or NULL on failure (see mio_last_error()).
 */
MIO_API mio_mesh* mio_extract_surface(const mio_mesh* mesh, int record_parent_ids);

/**
 * Extract the boundary skin of a volume mesh as a new surface mesh.
 * @param mesh      input volume mesh.
 * @param linearize nonzero to emit only corner nodes (triangle/quad output).
 * @return the skin mesh, or NULL on failure (see mio_last_error()).
 */
MIO_API mio_mesh* mio_extract_skin(const mio_mesh* mesh, int linearize);

/**
 * Compute per-cell quality metrics and return a copy of the mesh with them
 * attached as cell_data (names "quality:<metric>"; read them back with the
 * cell-data accessors).
 * @param mesh input mesh.
 * @return the annotated mesh, or NULL on failure (see mio_last_error()).
 */
MIO_API mio_mesh* mio_attach_quality(const mio_mesh* mesh);

/**
 * Report aggregate quality counts. Any out-param may be NULL.
 * @param mesh            input mesh.
 * @param num_cells       total cells scored.
 * @param num_inverted    cells with negative signed volume/area.
 * @param num_degenerate  near-zero (degenerate) cells.
 */
MIO_API mio_status mio_quality_counts(const mio_mesh* mesh, int64_t* num_cells,
                                      int64_t* num_inverted, int64_t* num_degenerate);

/** What mio_check_quality found (v16.24.0). */
typedef struct mio_quality_gate_report {
    int32_t passed;         /**< nonzero when every check passed */
    int32_t reserved_pad;   /**< zero */
    int64_t num_checks;     /**< checks evaluated (thresholds, then the two counts) */
    int64_t num_failed;     /**< checks that failed */
    int64_t num_cells;      /**< cells scored */
    int64_t num_inverted;   /**< inverted cells */
    int64_t num_degenerate; /**< degenerate cells */
    int64_t summary_length; /**< untruncated length of the summary text, excluding the NUL */
    int64_t reserved[4];    /**< zero; room for additive growth */
} mio_quality_gate_report;

/**
 * Quality gate: score the mesh and test thresholds (see doc/mesh_quality.md).
 *
 * @param spec           the thresholds as text -- clauses separated by `;`,
 *                       `,` or newlines, each `METRIC >= VALUE` or
 *                       `METRIC <= VALUE`, optionally `@ FRACTION` (e.g.
 *                       "scaled_jacobian >= 0.2; aspect_ratio <= 5 @ 1%");
 *                       NULL or "" checks only the counts.
 * @param max_inverted   the most inverted cells allowed; negative disables.
 * @param max_degenerate the most degenerate cells allowed; negative disables.
 * @param report         required out.
 * @param summary        optional caller buffer for the one-line-per-check
 *                       summary both CLIs print (NUL-terminated, truncated
 *                       to `summary_len`); `report->summary_length` gives the
 *                       size needed.
 * @return MIO_OK whether or not the gate passed (read `report->passed`); an
 *         error only when the check could not run.
 */
MIO_API mio_status mio_check_quality(const mio_mesh* mesh, const char* spec, int64_t max_inverted,
                                     int64_t max_degenerate, mio_quality_gate_report* report,
                                     char* summary, int64_t summary_len);

/**
 * Guess a mesh file's format from its contents (magic-byte sniffing).
 * @param path   filesystem path to an existing, readable file, or a directory
 *               (an Elmer mesh directory or an OpenFOAM case is recognised by
 *               the files it holds).
 * @param buf    caller buffer for the format name (may be NULL to query length).
 * @param buflen size of `buf`.
 * @return the untruncated length of the format name (0 if undetermined), or -1
 *         on error; the name is written to `buf` NUL-terminated when it fits.
 */
MIO_API int64_t mio_sniff_format(const char* path, char* buf, int64_t buflen);

/**
 * A ranked format detection report (roadmap 2.4.9): every format `path` could be,
 * one `format<TAB>confidence<TAB>reason` line each, ranked `certain` (a content
 * signature matched), `likely` (the extension names it and its metadata reads),
 * `guess` (the extension alone names it). Same buffer protocol as
 * `mio_sniff_format`.
 * @return the untruncated length of the report (0 when nothing matches), or -1.
 */
MIO_API int64_t mio_detect(const char* path, char* buf, int64_t buflen);

/**
 * Merge two or more meshes into one (concatenate, with optional welding of
 * coincident nodes). Cell blocks are merged by type; connectivity is offset so
 * indices stay valid; point_data/cell_data are combined per `data_policy`.
 * point_sets/cell_sets are not carried across the C ABI (as elsewhere).
 * @param meshes   array of `count` non-NULL input mesh handles.
 * @param count    number of input meshes (>= 1).
 * @param weld     nonzero to merge coincident nodes within `atol`.
 * @param atol     absolute coincidence tolerance for welding.
 * @param source_tag nonzero to add an int64 "source_mesh_id" cell_data.
 * @param data_policy 0 = intersection (drop partial keys), 1 = fill (NaN).
 * @param drop_duplicate_cells nonzero (with `weld`) to drop cells that become
 *                             identical after welding.
 * @return the merged mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_merge(const mio_mesh* const* meshes, int64_t count, int weld, double atol,
                            int source_tag, int data_policy, int drop_duplicate_cells);

/**
 * Merge the pieces of a decomposition back into one mesh (roadmap 10.4): each
 * piece's halo is dropped (`partition:ghost` > 0, or vtkGhostType's
 * DUPLICATECELL bit), and the owned cells are merged by `global:node_id` /
 * `global:cell_id`, or by `partition:original_point_id` /
 * `partition:original_cell_id` (0-based) on pieces without them. The result
 * carries `partition:part`, the piece each cell came from; the per-piece
 * arrays are not carried.
 * @param pieces   array of `count` non-NULL piece handles, in piece order.
 * @param count    number of pieces (>= 1).
 * @param drop_ghosts nonzero (the usual choice) to drop each piece's halo first.
 * @param num_ghost_cells if non-NULL, receives the halo cells dropped.
 * @return the merged mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_merge_partitions(const mio_mesh* const* pieces, int64_t count,
                                       // C API parameter names are snake_case
                                       // NOLINTNEXTLINE(readability-identifier-naming)
                                       int drop_ghosts, int64_t* num_ghost_cells);

/**
 * Apply an affine transform to a mesh's point coordinates (translate / scale /
 * rotate / general matrix). Connectivity and data are carried through; only the
 * points change (plus optional vector/tensor point_data rotation).
 * @param mesh   input mesh.
 * @param matrix a row-major 4x4 affine matrix (16 doubles); point p maps to
 *               M * [p.x, p.y, p.z, 1].
 * @param rotate_vector_data nonzero to rotate vector (trailing dim 3) and tensor
 *               (trailing dim 9) point_data by the transform's 3x3 linear block.
 * @return the transformed mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_transform(const mio_mesh* mesh, const double* matrix, int rotate_vector_data);

/**
 * Clean a mesh in one pass: weld coincident points, drop degenerate/duplicate
 * cells, remove orphaned points. Each step is toggleable; the removal counts are
 * returned through the (optional) out-params. point_sets/cell_sets are not
 * carried across the C ABI.
 * @param mesh                    input mesh.
 * @param weld                    nonzero to fuse coincident points within `atol`.
 * @param atol                    absolute coincidence tolerance for welding.
 * @param remove_orphans          nonzero to drop points referenced by no cell.
 * @param drop_degenerate         nonzero to drop degenerate cells.
 * @param drop_duplicate_cells    nonzero to drop exact-duplicate cells.
 * @param points_welded           receives the number of points fused by welding.
 * @param points_removed_orphan   receives the number of orphaned points removed.
 * @param cells_dropped_degenerate receives the number of degenerate cells dropped.
 * @param cells_dropped_duplicate receives the number of duplicate cells dropped.
 * @return the cleaned mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_clean(const mio_mesh* mesh, int weld, double atol, int remove_orphans,
                            int drop_degenerate, int drop_duplicate_cells, int64_t* points_welded,
                            int64_t* points_removed_orphan, int64_t* cells_dropped_degenerate,
                            int64_t* cells_dropped_duplicate);

/**
 * Smooth a mesh's point coordinates, leaving topology and data untouched. Only
 * the points move: connectivity, cell_data, field_data and point_data values are
 * carried through unchanged. The run summary is returned through the (optional)
 * out-params. This is `mio_smooth_ex` with `frozen`/`num_frozen` unset (and
 * every other field at the same default); use that to pin specific nodes by id.
 * @param mesh              input mesh.
 * @param method            "laplacian" or "taubin"; NULL means "taubin".
 * @param iterations        number of iterations (for Taubin one iteration is two
 *                          passes); zero or less returns an unchanged copy.
 * @param lambda            relaxation factor in (0, 1). **Negative means "this
 *                          method's own default"**: 0.5 for laplacian, 0.33 for
 *                          taubin.
 * @param mu                taubin only: the un-shrinking factor, which must
 *                          satisfy mu < -lambda < 0. Ignored by laplacian.
 * @param fix_boundary      nonzero to pin every node on a boundary facet.
 * @param preserve_features nonzero to additionally pin boundary nodes whose
 *                          incident boundary facets meet above feature_angle.
 * @param feature_angle     feature angle between boundary facet normals, in
 *                          degrees (0 = coplanar, 90 = the edge of a box).
 * @param guard_inversion   nonzero to reject any move that would flip the signed
 *                          measure of an incident cell, and count the rejection.
 * @param nodes_moved       receives the number of points whose net displacement
 *                          exceeded the relative move tolerance.
 * @param max_displacement  receives the largest net displacement, in mesh units.
 * @param skipped_inversion receives the number of (node, pass) events in which
 *                          the inversion guard rejected a move.
 * @return the smoothed mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_smooth(const mio_mesh* mesh, const char* method, int iterations,
                             double lambda, double mu, int fix_boundary, int preserve_features,
                             double feature_angle, int guard_inversion, int64_t* nodes_moved,
                             double* max_displacement, int64_t* skipped_inversion);

/**
 * Options for mio_smooth_ex.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_smooth_opts_init() rather than by hand, so fields added later default
 * sensibly in code compiled against an older header.
 */
typedef struct mio_smooth_opts {
    /** "laplacian" or "taubin"; NULL means "taubin". */
    const char* method;
    /** Number of iterations; zero or less returns an unchanged copy. */
    int32_t iterations;
    int32_t reserved_pad0; /**< must be zero; keeps the double fields aligned */
    /** Relaxation factor; negative means "this method's own default". */
    double lambda;
    /** Taubin only: the un-shrinking factor (mu < -lambda < 0). */
    double mu;
    /** Nonzero to pin every node on a boundary facet. */
    int32_t fix_boundary;
    /** Nonzero to additionally pin boundary nodes at a feature. */
    int32_t preserve_features;
    /** Feature angle in degrees, read only when preserve_features is set. */
    double feature_angle;
    /** Nonzero to reject any move that would flip an incident cell. */
    int32_t guard_inversion;
    int32_t reserved_pad1; /**< must be zero; keeps the pointer/int64 tail aligned */
    /**
     * 0-based point ids to pin outright, unioned with the boundary/feature
     * pins; NULL for none. Range-checked against the mesh's own point count;
     * an out-of-range id fails the call by name (see mio_last_error()).
     */
    const int64_t* frozen;
    /** Length of `frozen`; ignored when `frozen` is NULL. */
    int64_t num_frozen;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_smooth_opts;

/** Zero-initialize smooth options (every field its mio_smooth default). */
MIO_API void mio_smooth_opts_init(mio_smooth_opts* opts);

/**
 * Smooth a mesh's point coordinates, honouring `opts`. `opts == NULL` is
 * exactly `mio_smooth_opts_init`'s defaults, i.e. `mio_smooth`'s own
 * defaults. See `mio_smooth` for the run-summary out-params (unchanged here)
 * and `mio_smooth_opts` for the added `frozen` pin-by-id list.
 * @return the smoothed mesh (free with mio_mesh_free), or NULL on failure --
 *         including an out-of-range `frozen` id, named in mio_last_error().
 */
MIO_API mio_mesh* mio_smooth_ex(const mio_mesh* mesh, const mio_smooth_opts* opts,
                                int64_t* nodes_moved, double* max_displacement,
                                int64_t* skipped_inversion);

/**
 * Green-element undo: restore `fine`'s transitional (closure-only) cells back
 * to their original parent, read verbatim from `coarse` -- a lookup, not a
 * reconstruction, since `mio_refine` never renumbers or prunes points. Undoes
 * the known quality-degradation issue of repeated selective `mio_refine`
 * passes over the same region ("restore the parent and re-split from
 * scratch").
 *
 * `fine` must carry one int64 scalar cell_data array per block for each of
 * "refine:cell_id", "refine:parent_id" and "refine:level" -- i.e. it must have
 * come from an `mio_refine_ex` call with `record_hierarchy` AND
 * `record_levels` both set; fails naming the missing array otherwise.
 * `coarse` must be the exact mesh that `mio_refine_ex` call was run on (or an
 * equally-shaped mesh sharing its point/id space); a `refine:parent_id` that
 * does not resolve against `coarse` fails by name rather than guessing.
 *
 * The output keeps `fine`'s own block structure (same types, same order);
 * some blocks' row counts shrink where a green sibling group collapsed to
 * one substituted row. The six reserved refine:* arrays (four cell_data:
 * parent_cell/level/cell_id/parent_id, two point_data: entity/hanging) are
 * always dropped from the output -- they describe a hierarchy relationship
 * that is now stale. Points are never pruned or renumbered. Only a
 * single-pass (levels=1) hierarchy is supported; a multi-level `mio_refine_ex`
 * call's deeper branches fail by name.
 *
 * Its per-block cell maps and the `mFrozen`-style extras are not exposed on
 * the flat ABI, a documented gap like `mio_smooth`'s.
 * @param coarse             the mesh a prior `mio_refine_ex` call was run on.
 * @param fine               that call's output.
 * @param num_groups_undone  out: number of green sibling groups substituted
 *                            (nullable).
 * @param num_cells_removed  out: total green child cells removed (nullable).
 * @return the undone mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_undo_green(const mio_mesh* coarse, const mio_mesh* fine,
                                 int64_t* num_groups_undone, int64_t* num_cells_removed);

/**
 * The single-mesh form of mio_undo_green (roadmap 9.6.1): the green closure
 * groups are found from the `refine:cell_id` / `refine:parent_id` hierarchy the
 * fine mesh carries (a `record_hierarchy` refine), so the coarse mesh is not
 * needed. Same outputs as mio_undo_green.
 */
MIO_API mio_mesh* mio_undo_green_fine(const mio_mesh* fine, int64_t* num_groups_undone,
                                      int64_t* num_cells_removed);

/**
 * Sample data arrays from a source mesh onto a target mesh (cross-mesh field
 * transfer). Returns a copy of the target — geometry, connectivity and its own
 * data preserved exactly — with the requested source arrays sampled onto it:
 * source point_data at the target's points, source cell_data at the target's
 * cell centroids (always by nearest source-cell centroid, whatever the method).
 * Under "barycentric" the source is simplexified first, so on a quad/hex source
 * the result is the simplex-linear interpolant (triangles are evaluated in the
 * xy-plane); "nearest" copies the nearest source point's value bit-for-bit.
 * @param source        the mesh whose data is sampled.
 * @param target        the mesh receiving the samples.
 * @param method        "nearest" or "barycentric"; NULL means "nearest".
 * @param arrays        source array names to transfer, as an array of C strings
 *                      with an explicit count (the mio_data_* convention). NULL
 *                      or arrays_count <= 0 means every source point_data array;
 *                      cell_data transfers only when named explicitly.
 * @param arrays_count  number of entries in arrays (see above).
 * @param extrapolate   barycentric only: nonzero to give a target point outside
 *                      the source domain the nearest source point's value
 *                      instead of default_value.
 * @param default_value barycentric only: the fill value (every component) for a
 *                      target point outside the source domain when extrapolate
 *                      is zero.
 * @param on_conflict   what to do when a transferred name already exists on the
 *                      target: "error", "overwrite" or "suffix" (writes to
 *                      name + "_interp"); NULL means "error".
 * @return the target copy with the sampled arrays (free with mio_mesh_free), or
 *         NULL on failure.
 */
MIO_API mio_mesh* mio_interpolate(const mio_mesh* source, const mio_mesh* target,
                                  const char* method, const char* const* arrays,
                                  int64_t arrays_count, int extrapolate, double default_value,
                                  const char* on_conflict);

/**
 * Mass-preserving cross-mesh field transfer: an exact overlap-measure
 * weighted remap, so that over the region the two meshes share,
 * sum(target value * target measure) equals sum(source value * source
 * measure) — the property mio_interpolate's "barycentric" mode does not
 * have. Both meshes are simplexified (accepting ragged/polyhedron blocks for
 * free); every overlapping simplex pair is measured with an exact geometric
 * clip. Unlike mio_interpolate, a NULL/empty arrays list means every source
 * point_data AND cell_data array (one algorithm regardless of location).
 * Output arrays are always Float64.
 * @param source        the mesh whose data is sampled.
 * @param target        the mesh receiving the samples.
 * @param arrays        source array names to transfer, as an array of C
 *                      strings with an explicit count. NULL or
 *                      arrays_count <= 0 means every source point_data and
 *                      cell_data array.
 * @param arrays_count  number of entries in arrays (see above).
 * @param default_value the fill value (every component) for a target cell
 *                      whose covered fraction of source overlap is below the
 *                      coverage tolerance.
 * @param on_conflict   what to do when a transferred name already exists on
 *                      the target: "error", "overwrite" or "suffix" (writes
 *                      to name + "_interp"); NULL means "error".
 * @return the target copy with the remapped arrays (free with
 *         mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_conservative_interpolate(const mio_mesh* source, const mio_mesh* target,
                                               const char* const* arrays, int64_t arrays_count,
                                               double default_value, const char* on_conflict);

/**
 * Planar cross-section of a mesh: the intersection with a plane, one topological
 * dimension below the cut cells (a volume mesh yields a triangle/quad surface, a
 * 2D surface mesh yields a line mesh). The input is simplexified first
 * (marching tetrahedra); crossing points on shared edges are deduped so the
 * section is watertight, and each section cell inherits its parent's cell_data.
 * @param origin            a point on the cutting plane (3 doubles).
 * @param normal            the plane normal (3 doubles, non-zero; need not be
 *                          unit length).
 * @param record_parent_ids nonzero to attach an Int64 "slice:parent_cell"
 *                          cell_data array (per section cell, the global input
 *                          cell it was cut from).
 * @return the cross-section mesh (free with mio_mesh_free), empty when the plane
 *         misses the geometry, or NULL on failure.
 */
MIO_API mio_mesh* mio_slice(const mio_mesh* mesh, const double* origin, const double* normal,
                            int record_parent_ids);

/**
 * mio_slice with chaining (roadmap 7.6.1): with `chain` nonzero a surface's
 * line section comes back walked into polylines, in chain order, with the
 * Int64 cell data "section:chain" and "section:closed"; chains shorter than
 * `min_length` are dropped. A volume's section (a surface) is refused.
 */
MIO_API mio_mesh* mio_slice_ex(const mio_mesh* mesh, const double* origin, const double* normal,
                               int record_parent_ids, int chain, double min_length);

/** mio_sketch_piece.type (roadmap 7.6.2). */
#define MIO_SKETCH_LINE 1
#define MIO_SKETCH_ARC 2
#define MIO_SKETCH_CIRCLE 3

/** Options of mio_fit_curves; initialise with mio_fit_curves_opts_init. 88 bytes. */
typedef struct mio_fit_curves_opts {
    double tolerance;       /**< largest residual; 0 takes 1e-3 of the diagonal (init: 0) */
    double snap_angle;      /**< snap lines within this many degrees, below 22.5 (init: 0) */
    double normal[3];       /**< the sketch normal; zero takes it from the points (init: 0) */
    int64_t min_arc_points; /**< an arc spans at least this many points (init: 4) */
    double min_arc_sweep;   /**< and at least this many degrees (init: 5) */
    int64_t reserved[4];
} mio_fit_curves_opts;

/** What mio_fit_curves found. 96 bytes. */
typedef struct mio_fit_curves_report {
    int64_t num_pieces; /**< see mio_fit_curves_piece() */
    int64_t num_lines;
    int64_t num_arcs;
    int64_t num_circles;
    int64_t num_frames; /**< see mio_fit_curves_frame() */
    double max_residual;
    double tolerance; /**< the tolerance applied */
    int64_t num_warnings;
    int64_t reserved[4];
} mio_fit_curves_report;

/** One sketch piece, in its frame's 2-D coordinates. 104 bytes. */
typedef struct mio_sketch_piece {
    int32_t type; /**< MIO_SKETCH_LINE, _ARC or _CIRCLE */
    int32_t reserved32;
    double start[2];
    double end[2];
    double centre[2]; /**< arcs and circles */
    double radius;    /**< arcs and circles */
    double sweep;     /**< degrees, counter-clockwise positive; a circle 360 */
    double residual;  /**< the largest distance of its chain points */
    int64_t num_points;
    int64_t chain;
    int64_t frame;
} mio_sketch_piece;

MIO_API void mio_fit_curves_opts_init(mio_fit_curves_opts* opts);
/**
 * Lines, arcs and circles from the chains of a chained line mesh (roadmap
 * 7.6.2; doc/fit_curves.md). Returns the input with sketch:piece cell data and
 * the sketch:* field data (free with mio_mesh_free), or NULL.
 */
MIO_API mio_mesh* mio_fit_curves(const mio_mesh* sections, const mio_fit_curves_opts* opts,
                                 mio_fit_curves_report* report);
/** Piece `index` of this thread's last mio_fit_curves call. */
MIO_API mio_status mio_fit_curves_piece(int64_t index, mio_sketch_piece* piece);
/** Frame `index` of that call: row-major 4x4, columns e1, e2, normal, origin. */
MIO_API mio_status mio_fit_curves_frame(int64_t index, double frame[16]);
/** The warnings of that call; string rule 5. */
MIO_API int64_t mio_fit_curves_warnings(char* buf, int64_t buflen);

/** Options of mio_silhouette; initialise with mio_silhouette_opts_init. 104 bytes. */
typedef struct mio_silhouette_opts {
    double normal[3];   /**< the viewing direction (init: 0, 0, 1) */
    double clearance;   /**< > 0 grows the outline, < 0 shrinks it (init: 0) */
    double round_angle; /**< corners turning less than this many degrees are rounded (init: 180) */
    int64_t arc_segments; /**< polygon sides of a full turn of arc, at least 4 (init: 64) */
    int32_t extrude;      /**< nonzero: the prism's closed triangle surface (init: 0) */
    int32_t reserved32;
    double merge_tolerance; /**< relative to the projected box's diagonal (init: 1e-9) */
    /** Restrict to this named cell region of a surface; NULL or "" takes all. */
    const char* region;
    int64_t reserved[4];
} mio_silhouette_opts;

/** What mio_silhouette found. 104 bytes. */
typedef struct mio_silhouette_report {
    int64_t num_loops;
    int64_t num_outer;
    int64_t num_holes;
    int64_t num_triangles; /**< projected triangles of non-zero area */
    double area;           /**< of the outline's region */
    double perimeter;      /**< the loops' total length */
    double min_height;     /**< along the normal */
    double max_height;
    int64_t num_warnings;
    int64_t reserved[4];
} mio_silhouette_report;

MIO_API void mio_silhouette_opts_init(mio_silhouette_opts* opts);
/**
 * The outline of a surface (or a volume mesh's skin) seen along a direction,
 * with its holes, optionally offset by a clearance or made a prism (roadmap
 * 7.6.3; doc/silhouette.md). Returns a chained line mesh (section:chain,
 * section:closed, section:offset, silhouette:hole) or the prism (free with
 * mio_mesh_free), or NULL.
 */
MIO_API mio_mesh* mio_silhouette(const mio_mesh* mesh, const mio_silhouette_opts* opts,
                                 mio_silhouette_report* report);
/** The warnings of this thread's last mio_silhouette call; string rule 5. */
MIO_API int64_t mio_silhouette_warnings(char* buf, int64_t buflen);

/** What mio_clip did (roadmap 7.8.3). 72 bytes. */
typedef struct mio_clip_report {
    int64_t num_kept;  /**< triangles kept whole */
    int64_t num_split; /**< triangles split at the plane */
    int64_t num_cap_triangles;
    int64_t num_loops;       /**< closed loops capped */
    int64_t num_open_chains; /**< open chains of the cut, not capped */
    int64_t num_warnings;
    int64_t reserved[3];
} mio_clip_report;

/**
 * Cut a surface by the plane through `origin` normal to `normal`, keep the
 * side below it (`keep_below` nonzero) or above, and with `cap` triangulate
 * the cut's closed loops so a closed part stays closed (roadmap 7.8.3;
 * doc/clip.md). `report` may be NULL.
 */
MIO_API mio_mesh* mio_clip(const mio_mesh* mesh, const double origin[3], const double normal[3],
                           int32_t keep_below, int32_t cap, mio_clip_report* report);
/** The warnings of this thread's last mio_clip call; string rule 5. */
MIO_API int64_t mio_clip_warnings(char* buf, int64_t buflen);

/** What mio_offset_surface, mio_thicken and mio_hollow did (roadmap 7.8.4). 64 bytes. */
typedef struct mio_offset_report {
    int64_t num_not_visible; /**< points moved by the distance alone */
    int64_t num_clamped;     /**< points whose stretch hit its bound (4) */
    int64_t num_folded;      /**< faces whose normal turned over */
    int64_t num_rim_quads;   /**< mio_thicken: the quads joining the layers */
    double max_move;         /**< the longest point move */
    int64_t num_warnings;
    int64_t reserved[2];
} mio_offset_report;

/** The sides of mio_thicken's wall. */
typedef enum mio_thicken_side {
    MIO_THICKEN_INWARD = 0,  /**< the surface and its offset by -thickness */
    MIO_THICKEN_OUTWARD = 1, /**< the surface and its offset by +thickness */
    MIO_THICKEN_BOTH = 2     /**< its offsets by +-thickness / 2 */
} mio_thicken_side;

/**
 * Move each point of a triangle and quad surface along its offset direction
 * by `distance` over the least cosine to its faces, so each face's plane
 * moves by `distance` (positive along the faces' normals); the connectivity,
 * data and regions are kept (roadmap 7.8.4; doc/offset_surface.md).
 * `smooth_iterations` smooths the directions. `report` may be NULL.
 */
MIO_API mio_mesh* mio_offset_surface(const mio_mesh* mesh, double distance,
                                     int32_t smooth_iterations, mio_offset_report* report);
/**
 * A closed shell `thickness` thick from a surface: its two offsets on the
 * `side` (mio_thicken_side) of the wall, the lower reversed, the boundary
 * edges joined by quads; Int64 cell data thicken:side (roadmap 7.8.4).
 */
MIO_API mio_mesh* mio_thicken(const mio_mesh* mesh, double thickness, int32_t side,
                              int32_t smooth_iterations, mio_offset_report* report);
/** A closed surface with its offset by -wall, reversed, inside it (roadmap 7.8.4). */
MIO_API mio_mesh* mio_hollow(const mio_mesh* mesh, double wall, int32_t smooth_iterations,
                             mio_offset_report* report);
/** The warnings of this thread's last offset, thicken or hollow call; string rule 5. */
MIO_API int64_t mio_offset_warnings(char* buf, int64_t buflen);

/**
 * Reverse the winding of every cell, or of the cell region `region` (NULL or
 * ""), with no point moved; Side entries move with their cells (roadmap
 * 7.8.2; doc/flip_normals.md). `num_flipped` may be NULL.
 */
MIO_API mio_mesh* mio_flip_normals(const mio_mesh* mesh, const char* region, int64_t* num_flipped);

/** Options of mio_remove_islands (roadmap 7.8.1); mio_remove_islands_opts_init. 64 bytes. */
typedef struct mio_remove_islands_opts {
    int32_t connectivity; /**< 0 edge (cells sharing a facet), 1 point (init: 0) */
    int32_t relative;     /**< diagonal and area as fractions of the mesh's (init: 1) */
    double min_diagonal;  /**< a component with a smaller diagonal goes (init: 0.01) */
    double min_area;      /**< likewise for its area, 0 off (init: 0) */
    int64_t min_cells;    /**< likewise for its cell count, 0 off (init: 0) */
    int32_t dry_run;      /**< nonzero: remove nothing, label islands:component/removed */
    int32_t reserved32;
    int64_t reserved[3];
} mio_remove_islands_opts;

/** What mio_remove_islands removed. 64 bytes. */
typedef struct mio_remove_islands_report {
    int64_t num_components;
    int64_t num_removed;
    int64_t num_cells_removed;
    int64_t num_points_removed;
    int64_t reserved[4];
} mio_remove_islands_report;

MIO_API void mio_remove_islands_opts_init(mio_remove_islands_opts* opts);
/** Remove the small connected components of a mesh (roadmap 7.8.1; doc/remove_islands.md). */
MIO_API mio_mesh* mio_remove_islands(const mio_mesh* mesh, const mio_remove_islands_opts* opts,
                                     mio_remove_islands_report* report);

/** What mio_measure found (roadmap 7.2). 80 bytes. */
typedef struct mio_measure_report {
    int64_t num_elements;
    int64_t num_dimensions;
    int64_t num_tolerances;
    int64_t num_fail; /**< dimensions and tolerances outside their limits */
    int64_t num_warnings;
    int64_t reserved[5];
} mio_measure_report;

/**
 * Measure a mesh by a JSON spec: elements (fitted, constructed or literal),
 * dimensions and GD&T tolerances (roadmap 7.2; doc/measure.md). Returns the
 * input with the element table (measure:table field data) and each fitted
 * element's cells as the region measure:<name> (free with mio_mesh_free), or
 * NULL. `report` may be NULL.
 */
MIO_API mio_mesh* mio_measure(const mio_mesh* mesh, const char* spec_json,
                              mio_measure_report* report);
/** The JSON report of this thread's last mio_measure call; string rule 5. */
MIO_API int64_t mio_measure_report_json(char* buf, int64_t buflen);
/** The warnings of that call; string rule 5. */
MIO_API int64_t mio_measure_warnings(char* buf, int64_t buflen);

/* ---- roadmap 7.7: closing the reverse-engineering loop ---------------- */

/** A profile-solid feature's kind (roadmap 7.7.4). */
typedef enum mio_profile_feature_kind {
    MIO_PROFILE_EXTRUDE = 0,
    MIO_PROFILE_REVOLVE = 1,
    MIO_PROFILE_FILLET = 2,
    MIO_PROFILE_CHAMFER = 3,
    MIO_PROFILE_SHELL = 4
} mio_profile_feature_kind;

/** One feature of mio_profile_solid; mio_profile_feature_init. 96 bytes. */
typedef struct mio_profile_feature {
    int32_t kind;             /**< a mio_profile_feature_kind */
    int32_t symmetric;        /**< extrude: half each way */
    double distance;          /**< extrude length (0: to the scan's extent); chamfer; shell wall */
    double angle_deg;         /**< revolve (init 360) */
    double radius;            /**< fillet */
    double axis_origin[3];    /**< revolve axis */
    double axis_direction[3]; /**< (init 0, 0, 1) */
    int64_t reserved[2];
} mio_profile_feature;

/** What mio_profile_solid built. 64 bytes. */
typedef struct mio_profile_solid_report {
    double volume;
    double area;
    int64_t num_faces;
    int32_t valid; /**< the provider's own check of the solid */
    int32_t num_warnings;
    int64_t reserved[4];
} mio_profile_solid_report;

MIO_API void mio_profile_feature_init(mio_profile_feature* feature);
/**
 * Features from their text form (`extrude:D[:symmetric]`,
 * `revolve:OX,OY,OZ:DX,DY,DZ[:ANGLE]`, `fillet:R`, `chamfer:D`, `shell:W`,
 * `;`-separated) into `out`, at most `capacity` of them (`out` may be NULL
 * with capacity 0 to count). Returns how many the text holds, or -1 on a
 * malformed text (see mio_last_error()).
 */
MIO_API int64_t mio_profile_features_from_text(const char* text, mio_profile_feature* out,
                                               int64_t capacity);
/**
 * Build a solid from a fit_curves sketch by features applied in order: an
 * extrusion or a revolution first, then fillets, chamfers or a shell (roadmap
 * 7.7.4; doc/profile_solid.md), through the named profile-solid provider
 * (NULL or "": the first; "occt" with OpenCASCADE). `scan` (may be NULL) sets
 * an extrusion of 0 to its extent; `step_path` (NULL or "": none) receives
 * the solid as STEP. Returns its tessellation, or NULL (MIO_ERR_UNSUPPORTED
 * without a provider). `report` may be NULL.
 */
MIO_API mio_mesh* mio_profile_solid(const mio_mesh* sketch, const mio_profile_feature* features,
                                    int64_t num_features, const char* step_path,
                                    const char* provider, double deflection, const mio_mesh* scan,
                                    mio_profile_solid_report* report);
/** The warnings of this thread's last mio_profile_solid call; string rule 5. */
MIO_API int64_t mio_profile_solid_warnings(char* buf, int64_t buflen);
/** Whether a profile-solid provider is registered (1) or not (0). */
MIO_API int32_t mio_has_profile_solid_provider(void);

/** A relation between two fitted primitives (roadmap 7.7.3). */
typedef enum mio_primitive_relation {
    MIO_RELATION_COAXIAL = 0,
    MIO_RELATION_PARALLEL = 1,
    MIO_RELATION_PERPENDICULAR = 2,
    MIO_RELATION_EQUAL_RADIUS = 3
} mio_primitive_relation;

/** Options of mio_constrain_primitives; mio_constrain_primitives_opts_init. 96 bytes. */
typedef struct mio_constrain_primitives_opts {
    double face_tolerance;      /**< <= 0: three times the largest patch tolerance */
    double angle_tolerance_deg; /**< negative: the pass's own (init -1) */
    double distance_tolerance;  /**< negative: the pass's own (init -1) */
    double min_fraction;        /**< negative: fit_primitives' default (init -1) */
    /** Forced relations, as triples (patch a, patch b, mio_primitive_relation); or NULL. */
    const int64_t* force;
    int64_t num_force;     /**< triples */
    const int64_t* forbid; /**< forbidden relations, as triples; or NULL */
    int64_t num_forbid;
    int64_t reserved[4];
} mio_constrain_primitives_opts;

/** What mio_constrain_primitives did. 64 bytes. */
typedef struct mio_constrain_primitives_report {
    int64_t num_constrained; /**< patches that took a shared value */
    int64_t num_groups;
    int64_t num_relations; /**< read each with mio_constrain_primitives_relation */
    int64_t num_unmet;     /**< forced relations not kept; mio_constrain_primitives_unmet */
    double face_tolerance;
    int64_t reserved[3];
} mio_constrain_primitives_report;

MIO_API void mio_constrain_primitives_opts_init(mio_constrain_primitives_opts* opts);
/**
 * Fit related primitives of a fit_primitives skin together under control:
 * coaxial groups, parallel and perpendicular planes, equal radii, with forced
 * and forbidden relations and tolerances (roadmap 7.7.3;
 * doc/constrain_primitives.md). Returns the skin with its fit:patch_* table
 * rewritten, or NULL. `report` may be NULL.
 */
MIO_API mio_mesh* mio_constrain_primitives(const mio_mesh* mesh,
                                           const mio_constrain_primitives_opts* opts,
                                           mio_constrain_primitives_report* report);
/**
 * The k-th relation this thread's last mio_constrain_primitives applied: the
 * reference and the patch that took it, its mio_primitive_relation, its
 * residual before the change (angle in degrees, distance) and whether it was
 * forced. Any out-param may be NULL.
 */
MIO_API mio_status mio_constrain_primitives_relation(int64_t k, int64_t* patch_a, int64_t* patch_b,
                                                     int32_t* kind, double* angle_deg,
                                                     double* distance, int32_t* forced);
/** The k-th forced relation this thread's last call did not keep. */
MIO_API mio_status mio_constrain_primitives_unmet(int64_t k, int64_t* patch_a, int64_t* patch_b,
                                                  int32_t* kind);

/** Options of mio_face_support; mio_face_support_opts_init. 64 bytes. */
typedef struct mio_face_support_opts {
    double tolerance;      /**< <= 0: 1e-3 of the scan's diagonal */
    double measured_share; /**< at least this share: measured (init 0.9) */
    double inferred_share; /**< below this share: inferred (init 0.1) */
    const char* hole_data; /**< scan cell data marking fills; NULL: "repair:hole" */
    int64_t reserved[4];
} mio_face_support_opts;

/** What mio_face_support found. 64 bytes. */
typedef struct mio_face_support_report {
    int64_t num_measured;
    int64_t num_partial;
    int64_t num_inferred;
    int64_t num_faces;
    double share_within; /**< the scan's points within the tolerance of the solid */
    double tolerance;
    int64_t reserved[2];
} mio_face_support_report;

MIO_API void mio_face_support_opts_init(mio_face_support_opts* opts);
/**
 * Class each face of a fit_cad re-mesh by how much of it the scan supports:
 * measured, partial or inferred (roadmap 7.7.1; doc/fit_cad_loop.md). Returns
 * the solid with fit_cad:face_support, fit_cad:face_measured and
 * fit_cad:support, or NULL. `opts` and `report` may be NULL.
 */
MIO_API mio_mesh* mio_face_support(const mio_mesh* solid, const mio_mesh* scan,
                                   const mio_face_support_opts* opts,
                                   mio_face_support_report* report);

// NOLINTBEGIN(modernize-use-using): a C header
/** What a recognised hole is (roadmap 17.5.1). */
typedef enum mio_hole_kind {
    MIO_HOLE_UNCLASSIFIED = 0,
    MIO_HOLE_THROUGH = 1,
    MIO_HOLE_BLIND = 2,
    MIO_HOLE_COUNTERBORE = 3
} mio_hole_kind;

/** Why a hole is unclassified. */
typedef enum mio_hole_reason {
    MIO_HOLE_REASON_NONE = 0,
    MIO_HOLE_REASON_OPEN_BOUNDARY = 1,
    MIO_HOLE_REASON_AMBIGUOUS_WALL = 2,
    MIO_HOLE_REASON_PARTIAL_WALL = 3,
    MIO_HOLE_REASON_INTERRUPTED_WALL = 4,
    MIO_HOLE_REASON_DEMOTED_WALL = 5,
    MIO_HOLE_REASON_DEMOTED_NEIGHBOUR = 6,
    MIO_HOLE_REASON_NON_PLANAR_RIM = 7,
    MIO_HOLE_REASON_OBLIQUE_RIM = 8,
    MIO_HOLE_REASON_FLOOR_FEATURES = 9,
    MIO_HOLE_REASON_INFERRED_FACE = 10,
    MIO_HOLE_REASON_UNDERCUT = 11,
    MIO_HOLE_REASON_ENCLOSED = 12
} mio_hole_reason;

/** How a hole pattern places its members (roadmap 17.5.2). */
typedef enum mio_hole_pattern_model {
    MIO_HOLE_PATTERN_GRID = 1,
    MIO_HOLE_PATTERN_CIRCLE = 2,
    MIO_HOLE_PATTERN_AMBIGUOUS = 3 /**< a grid and a circle explain the same holes */
} mio_hole_pattern_model;

/** Options of mio_recognize_holes; mio_recognize_holes_opts_init. 64 bytes. */
typedef struct mio_recognize_holes_opts {
    double tolerance;           /**< <= 0: three times the largest patch tolerance */
    double angle_tolerance_deg; /**< directions this close are parallel (init 1) */
    int64_t reserved[6];
} mio_recognize_holes_opts;

/** What mio_recognize_holes found. 64 bytes. */
typedef struct mio_recognize_holes_report {
    int64_t num_holes;      /**< read each with mio_recognize_holes_hole */
    int64_t num_classified; /**< holes that are not MIO_HOLE_UNCLASSIFIED */
    int64_t num_patterns;   /**< read each with mio_recognize_holes_pattern */
    int64_t num_bosses;     /**< cylinders with their material inside */
    double tolerance;       /**< the distance tolerance used */
    int64_t reserved[3];
} mio_recognize_holes_report;

/** One hole of mio_recognize_holes. 160 bytes. */
typedef struct mio_hole {
    int32_t kind;     /**< mio_hole_kind */
    int32_t reason;   /**< mio_hole_reason; 0 when classified */
    int32_t support;  /**< -1 unknown, 0 measured, 1 partial, 2 inferred (mio_face_support) */
    int32_t through;  /**< whether it is open at both ends */
    double axis[3];   /**< from the opening into the material */
    double centre[3]; /**< where the axis meets the opening */
    double diameter;  /**< of the narrowest step */
    double depth;     /**< of all the steps together */
    double residual;  /**< the largest distance of a wall's points from its cylinder */
    int64_t pattern;  /**< the 0-based pattern it belongs to, or -1 */
    int64_t num_steps;
    int64_t num_patches;
    int64_t num_faces;
    int64_t reserved[5];
} mio_hole;

/** One pattern of mio_recognize_holes. 256 bytes. */
typedef struct mio_hole_pattern {
    int32_t model; /**< mio_hole_pattern_model */
    int32_t reserved0;
    double axis[3];
    double diameter; /**< the members' mean */
    double depth;    /**< the members' mean */
    double residual; /**< the largest distance of a member from its site */
    int64_t num_members;
    int64_t num_missing;
    int64_t num_outliers;
    int64_t grid_count[2]; /**< zeros without a grid; the second is 1 for a row */
    double grid_pitch[2];
    double grid_origin[3];
    double grid_direction[3]; /**< of the first pitch */
    int64_t circle_count;     /**< 0 without a circle */
    double circle_radius;
    double circle_centre[3];
    double circle_start[3]; /**< the first site */
    int64_t reserved[4];
} mio_hole_pattern;
// NOLINTEND(modernize-use-using)

MIO_API void mio_recognize_holes_opts_init(mio_recognize_holes_opts* opts);
/**
 * The holes of a fit_primitives skin and the grids and bolt circles they make
 * (roadmap 17.5; doc/recognize_holes.md). `solid` is the fit_cad result of
 * that skin, which says what became a face, or NULL. Returns the skin with
 * hole:id, hole:kind and hole:pattern cell data, or NULL. `opts` and `report`
 * may be NULL.
 */
MIO_API mio_mesh* mio_recognize_holes(const mio_mesh* skin, const mio_mesh* solid,
                                      const mio_recognize_holes_opts* opts,
                                      mio_recognize_holes_report* report);
/** The k-th hole of this thread's last mio_recognize_holes, by position. */
MIO_API mio_status mio_recognize_holes_hole(int64_t k, mio_hole* out);
/**
 * The lists of the k-th hole: `diameters` and `depths` hold num_steps values
 * from the opening inwards, `patches` num_patches segment:patch labels and
 * `faces` num_faces fit_cad:face numbers. Any may be NULL.
 */
MIO_API mio_status mio_recognize_holes_hole_lists(int64_t k, double* diameters, double* depths,
                                                  int64_t* patches, int64_t* faces);
/** The k-th pattern of this thread's last mio_recognize_holes, best first. */
MIO_API mio_status mio_recognize_holes_pattern(int64_t k, mio_hole_pattern* out);
/**
 * The lists of the k-th pattern: `members` holds num_members 0-based holes by
 * site, `missing` 3 * num_missing coordinates of empty sites, and
 * `outlier_holes`, `outlier_distances` and `outlier_sites` (3 each) the
 * num_outliers holes beside an empty site. Any may be NULL.
 */
MIO_API mio_status mio_recognize_holes_pattern_lists(int64_t k, int64_t* members, double* missing,
                                                     int64_t* outlier_holes,
                                                     double* outlier_distances,
                                                     double* outlier_sites);

/** fit_cad_iterate's part classes (roadmap 7.7.2). */
typedef enum mio_fit_cad_part_class {
    MIO_PART_ANY = 0,
    MIO_PART_ANALYTIC = 1,
    MIO_PART_CAST = 2,
    MIO_PART_FREEFORM = 3
} mio_fit_cad_part_class;

/** Options of mio_fit_cad_iterate; mio_fit_cad_iterate_opts_init. 112 bytes. */
typedef struct mio_fit_cad_iterate_opts {
    double segment_tolerance; /**< <= 0: the part class's */
    double fit_tolerance;     /**< <= 0: the segment tolerance */
    double target_within;     /**< <= 0: the part class's */
    double target_explained;  /**< 0: off */
    double refine_factor;     /**< in (0, 1) (init 0.25) */
    int32_t part_class;       /**< a mio_fit_cad_part_class */
    int32_t backend;          /**< each round's fit_cad engine, a mio_fit_cad_backend */
    int64_t max_rounds;       /**< init 4 */
    int64_t worst_faces;      /**< init 3 */
    int64_t min_patch_cells;  /**< init 1 */
    int64_t reserved[5];
} mio_fit_cad_iterate_opts;

/** What mio_fit_cad_iterate did. 96 bytes. */
typedef struct mio_fit_cad_iterate_report {
    int64_t num_rounds;
    int64_t best_round;
    int32_t target_met;
    int32_t stop_reason; /**< 0 target, 1 no improvement, 2 rounds, 3 nothing to refine */
    double target_within;
    double share_within; /**< the best round's */
    double explained;    /**< the best round's explained area share */
    double hausdorff_max;
    int64_t num_faces;
    int64_t reserved[4];
} mio_fit_cad_iterate_report;

MIO_API void mio_fit_cad_iterate_opts_init(mio_fit_cad_iterate_opts* opts);
/**
 * Segment, fit and build a solid in rounds towards a target, re-segmenting the
 * worst faces' patches finer each round (roadmap 7.7.2; doc/fit_cad_loop.md).
 * Returns the best round's solid, with face_support's arrays, or NULL;
 * `step_path` (NULL or "": none) receives it as STEP. `opts` and `report` may
 * be NULL.
 */
MIO_API mio_mesh* mio_fit_cad_iterate(const mio_mesh* scan, const char* step_path,
                                      const mio_fit_cad_iterate_opts* opts,
                                      mio_fit_cad_iterate_report* report);
/** Round k of this thread's last mio_fit_cad_iterate. Any out-param may be NULL. */
MIO_API mio_status mio_fit_cad_iterate_round(int64_t k, double* share_within, double* explained,
                                             double* hausdorff_max, int64_t* num_faces,
                                             int64_t* num_resegmented);
/**
 * The 3-2-1 datum alignment of a measured mesh (roadmap 7.3.4): `primary` sets
 * Z, `secondary` X, and `origin` (NULL or "": the primary's point) a point-like
 * element or a third plane. `matrix` (may be NULL) receives the row-major 4x4.
 */
MIO_API mio_mesh* mio_align_datums(const mio_mesh* mesh, const char* primary, const char* secondary,
                                   const char* origin, double matrix[16]);
/**
 * The element `name` of a measured mesh as a fitted primitive's type (1 plane,
 * 2 sphere, 3 cylinder, 4 cone) and ten parameters, the reference
 * mio_deviation_primitive takes (roadmap 7.4.2).
 */
MIO_API mio_status mio_measure_element_primitive(const mio_mesh* mesh, const char* name,
                                                 int32_t* type, double params[10]);

/** What mio_write_step_elements wrote. 88 bytes. */
typedef struct mio_step_elements_report {
    int64_t num_planes;    /**< bounded faces */
    int64_t num_spheres;   /**< balls */
    int64_t num_cylinders; /**< solids with flat lids */
    int64_t num_cones;     /**< frusta */
    int64_t num_tori;
    int64_t num_skipped; /**< patches with no element */
    int64_t num_warnings;
    int64_t reserved[4];
} mio_step_elements_report;

/**
 * Write the fitted primitives of a mesh carrying segment:patch and the
 * fit:patch_* table (mio_segment, then mio_fit_primitives) to a STEP file as
 * exact geometry: bounded planes, balls, lidded cylinders, frusta and tori
 * (roadmap 7.6.5). `patches` (n of them, NULL or 0 for every fitted patch)
 * selects patch labels; `segments` (64 when 0) is the tessellation the B-rep
 * writer is given. `report` may be NULL.
 */
MIO_API mio_status mio_write_step_elements(const char* path, const mio_mesh* mesh,
                                           const int64_t* patches, int64_t n, int64_t segments,
                                           mio_step_elements_report* report);
/** The warnings of this thread's last mio_write_step_elements call; string rule 5. */
MIO_API int64_t mio_write_step_elements_warnings(char* buf, int64_t buflen);

/**
 * Options for mio_tile (doc/tile.md; unreleased, after v23.1.1). 96 bytes;
 * initialize through mio_tile_opts_init().
 */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_tile_opts {
    int64_t max_triangles;     /**< no tile holds more, where it can be helped; 4 to 2^24 */
    int64_t max_depth;         /**< the octree is not split beyond this level; 1 to 21 */
    double feature_angle;      /**< degrees above which an edge is a crease; 0 to 180 */
    double scale;              /**< source unit -> metres, carried by the root transform */
    int32_t up_axis;           /**< the source axis that points up: 0 z, 1 y, 2 x */
    int32_t fields;            /**< nonzero exports point and cell data and the regions */
    int32_t normals;           /**< nonzero writes vertex normals */
    int32_t overwrite;         /**< nonzero replaces an earlier tileset in the directory */
    const char* const* arrays; /**< the data arrays to export; NULL for all (borrowed) */
    int64_t num_arrays;
    int64_t compression; /**< 0 none, 1 meshopt (EXT_meshopt_compression, lossless) */
    int64_t reserved[3]; /**< must be zero; room for additive growth */
} mio_tile_opts;

/** Initialize tiling options: 65536 triangles, depth 20, 30 degrees, scale 1, z
 *  up, every array, normals, no overwriting. */
MIO_API void mio_tile_opts_init(mio_tile_opts* opts);

/** What mio_tile wrote. 112 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_tile_report {
    int64_t num_tiles;
    int64_t num_leaves;         /**< tiles without children */
    int64_t num_levels;         /**< tiles on the longest path from the root */
    int64_t num_triangles;      /**< of the source surface */
    int64_t num_tile_triangles; /**< of all tiles together */
    int64_t num_root_triangles;
    int64_t num_oversized; /**< tiles above max_triangles */
    int64_t num_bytes;     /**< of all files */
    double root_error;     /**< the root's geometric error, in source units */
    int64_t num_warnings;  /**< see mio_tile_warnings() */
    int64_t reserved[4];
} mio_tile_report;

/**
 * Write the surface of a mesh (a volume's skin) as an OGC 3D Tiles 1.1 tileset:
 * `directory`/tileset.json and a level-of-detail pyramid of .glb tiles, for
 * viewers that stream (roadmap 4.22, doc/tile.md). A directory that is not
 * empty is refused without `overwrite`, which removes the files of an earlier
 * tileset and nothing else. `opts` NULL uses the defaults; `report` may be NULL.
 */
MIO_API mio_status mio_tile(const mio_mesh* mesh, const char* directory, const mio_tile_opts* opts,
                            mio_tile_report* report);
/** The warnings of this thread's last mio_tile call; string rule 5. */
MIO_API int64_t mio_tile_warnings(char* buf, int64_t buflen);

/**
 * Chained sections of a surface at `n_offsets` parallel planes `n . x =
 * offsets[k]` (`n` the unit `direction`), merged into one line mesh with the
 * Float64 cell data "section:offset" and the chains numbered across planes
 * (roadmap 7.6.1). Returns the mesh (free with mio_mesh_free) or NULL.
 */
MIO_API mio_mesh* mio_sections(const mio_mesh* mesh, const double* direction, const double* offsets,
                               int64_t n_offsets, double min_length, int record_parent_ids);

/**
 * Isosurfaces / contours: the level set of a scalar point_data field, one
 * topological dimension below the cut cells (a volume mesh yields a
 * triangle/quad surface, a 2D surface mesh a line mesh). The data-driven
 * sibling of mio_slice, sharing its marching-tetrahedra cutter: crossing points
 * on shared edges are deduped so contours are watertight, faces are wound toward
 * increasing field, and a node exactly at the isovalue counts as being on the
 * positive side (so a plateau emits its boundary once, not twice).
 *
 * The field must be point_data: cell_data is piecewise constant and has no level
 * set, so naming one fails -- convert it with mio_data_cell_to_point first.
 * All contours land in the one returned mesh, tagged per cell with a Float64
 * "iso:value" and an Int64 "iso:index" (the ordinal in the ascending isovalue
 * list, which is the integer tag mio_split's "tag" criterion needs).
 * @param array_name        the point_data array to contour.
 * @param isovalues         the level values (n_isovalues doubles); sorted
 *                          ascending and de-duplicated before cutting.
 * @param n_isovalues       how many, at least one.
 * @param component         component of a multi-component array to contour;
 *                          negative for the row magnitude (in which case the
 *                          contoured value is approximate, not exact).
 * @param record_parent_ids nonzero to attach an Int64 "iso:parent_cell"
 *                          cell_data array (per contour cell, the global input
 *                          cell it was cut from).
 * @return the contour mesh (free with mio_mesh_free), empty when no isovalue
 *         crosses the field, or NULL on failure.
 */
MIO_API mio_mesh* mio_isosurface(const mio_mesh* mesh, const char* array_name,
                                 const double* isovalues, int n_isovalues, int component,
                                 int record_parent_ids);

/** How mio_isosurface_ex extracts a level set. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_isosurface_method {
    MIO_ISOSURFACE_TETRA = 0, /**< mio_isosurface's cutter: vertices on the mesh's edges */
    /** Dual contouring: a vertex inside each crossed cell and a face around each
     *  crossed interior edge. Conforming, linear volume meshes only. */
    MIO_ISOSURFACE_DUAL = 1
} mio_isosurface_method;

/**
 * mio_isosurface by the method of choice (doc/isosurface.md).
 * @param method   a mio_isosurface_method.
 * @param gradient MIO_ISOSURFACE_DUAL only: the 3-component point_data array
 *                 holding the field's gradient; NULL or "" fits it.
 */
MIO_API mio_mesh* mio_isosurface_ex(const mio_mesh* mesh, const char* array_name,
                                    const double* isovalues, int n_isovalues, int component,
                                    int record_parent_ids, int32_t method, const char* gradient);

/**
 * Differentiate a point_data field: its gradient, divergence or curl.
 *
 * The result is a copy of the input carrying one new array; geometry,
 * connectivity, regions and every existing array come through unchanged.
 *
 * Shapes: an nc-component input yields a gradient of 3*nc components, flat and
 * row-major as [component i][derivative j] at index i*3 + j, so a scalar gives
 * 3 and a 3-vector gives 9. Divergence gives 1 component and curl always 3;
 * both need an input of 2 or 3 components (a 2-component field reads as
 * (u, v, 0)). Output is always Float64.
 *
 * Cells that cannot be differentiated -- below the mesh's own topological
 * dimension, ragged, or a 3-D Lagrange type with no face table -- yield NaN and
 * are counted in num_skipped, never approximated. With "least-squares", a cell
 * whose neighbourhood is degenerate falls back to Green-Gauss and is counted in
 * num_fallback.
 *
 * @param mesh         input mesh.
 * @param array_name   name of the point_data array to differentiate. A
 *                     cell_data name is an error naming the fix, since a
 *                     piecewise-constant field has no derivative.
 * @param op           "gradient" (default), "divergence" or "curl"; NULL or ""
 *                     selects the default.
 * @param method       "green-gauss" (default) or "least-squares"; NULL or ""
 *                     selects the default.
 * @param location     "cell" (default) or "point"; NULL or "" selects the
 *                     default.
 * @param output_name  name for the produced array; NULL or "" uses
 *                     "<array_name>:<op>".
 * @param component    differentiate only this component of a multi-component
 *                     input (gradient only); negative means EVERY component.
 *                     Note this is the opposite of mio_isosurface's sentinel,
 *                     where negative means the row magnitude.
 * @param overwrite    nonzero to replace an existing array of the output name
 *                     instead of failing.
 * @param num_skipped  optional out: cells that produced a NaN row.
 * @param num_fallback optional out: least-squares cells that fell back.
 * @return the mesh carrying the produced array (free with mio_mesh_free), or
 *         NULL on failure.
 */
MIO_API mio_mesh* mio_gradient(const mio_mesh* mesh, const char* array_name, const char* op,
                               const char* method, const char* location, const char* output_name,
                               int component, int overwrite, int64_t* num_skipped,
                               int64_t* num_fallback);

/**
 * The Hessian (second derivative) of a scalar point_data field --
 * mio_gradient's companion one order further, for curvature-based adaptive
 * refinement.
 *
 * A composition of TWO mio_gradient calls, not a new numerical kernel: the
 * field is differentiated once (Point location, so the result is a genuine
 * point_data array), then that (n,3) gradient is differentiated again with
 * the default "gradient" operator, which is generic over its input's own
 * component count and so produces (n,9) -- the flattened row-major 3x3
 * Hessian, H[i][j] at index i*3+j. The result is a copy of the input
 * carrying one new array; geometry, connectivity, regions and every
 * existing array come through unchanged.
 *
 * A field that is at most LINEAR has an exactly zero Hessian everywhere
 * (its gradient is a constant, and Green-Gauss of a constant field is
 * trivially exact) -- the one mesh-shape-independent guarantee. For a
 * genuinely QUADRATIC field the composition is exact on a
 * structured/symmetric mesh away from its own boundary (measured, not
 * assumed) and a good, standard, but genuinely approximate curvature
 * estimate on an irregular mesh, because the mandatory intermediate
 * Uniform-weighted point-averaging step between the two passes is only
 * exact for a field that is constant over the averaged neighbourhood.
 *
 * Input must have exactly one component -- a vector field's Hessian is a
 * separate quantity per component; call this once per component instead of
 * passing a multi-component array.
 *
 * Cells that cannot be evaluated (the same reasons mio_gradient's own
 * num_skipped covers, structurally identical between the two internal
 * passes) yield NaN in the Hessian and are counted in num_skipped. With
 * "least-squares", a cell whose neighbourhood is degenerate in either pass
 * falls back to Green-Gauss and is counted in num_fallback (summed over
 * both passes).
 *
 * A curvature-driven refinement indicator needs no new API here: a scalar
 * Frobenius-norm indicator over the 9-component output is
 * `mio_data_calc(mesh, "curv = norm(`<array>:hessian`)", ...)`, ready for
 * `mio_refine_ex`'s predicate selector.
 *
 * @param mesh         input mesh.
 * @param array_name   name of the scalar point_data array to differentiate
 *                     twice. A cell_data name is an error naming the fix; a
 *                     name with more than one component is an error naming
 *                     the per-component workaround.
 * @param method       "green-gauss" (default) or "least-squares"; NULL or ""
 *                     selects the default. Forwarded to BOTH internal
 *                     mio_gradient calls.
 * @param location     "cell" (default) or "point"; NULL or "" selects the
 *                     default.
 * @param output_name  name for the produced array; NULL or "" uses
 *                     "<array_name>:hessian".
 * @param overwrite    nonzero to replace an existing array of the output name
 *                     instead of failing.
 * @param num_skipped  optional out: cells that produced a NaN row.
 * @param num_fallback optional out: least-squares cells that fell back, in
 *                     either internal pass.
 * @return the mesh carrying the produced array (free with mio_mesh_free), or
 *         NULL on failure.
 */
MIO_API mio_mesh* mio_hessian(const mio_mesh* mesh, const char* array_name, const char* method,
                              const char* location, const char* output_name, int overwrite,
                              int64_t* num_skipped, int64_t* num_fallback);

/**
 * Estimate the per-cell recovered-gradient (Zienkiewicz-Zhu) error of a
 * point_data field, and optionally mark cells for refinement.
 *
 * A composition of mio_gradient (Green-Gauss, cell location) with the
 * measure-weighted point<->cell averaging round trip: the indicator is
 * sqrt(|measure| * sum((recovered - raw)^2)) per cell. The result is a copy
 * of the input carrying "<output_name>" (Float64, default "error:zz") and,
 * when marking is not "none", "<marked_name>" (Int64 0/1, default
 * "error:marked") -- so refine's own --where predicate needs no change at
 * all: the intended use is `mio_refine_ex` with a "error:marked > 0.5"
 * selector. Geometry, connectivity, regions and every existing array come
 * through unchanged.
 *
 * A cell that cannot be evaluated (an unsupported/degenerate gradient cell, a
 * recovery neighbourhood with no finite contribution, or an unmeasurable
 * cell) reads NaN in the indicator array and 0 (never NaN) in the marking
 * array, and is excluded from global_error and from every marking policy's
 * cell count.
 *
 * @param mesh          input mesh.
 * @param array_name    name of the point_data array to estimate the error
 *                      of. A cell_data name is an error naming the fix, since
 *                      a piecewise-constant field has no derivative to
 *                      recover.
 * @param method        "zz" (the default; NULL or "" also selects it), the
 *                      cells' gradients averaged onto the points and back, or
 *                      "spr", a quadratic fitted to the field over each
 *                      point's patch of cells.
 * @param marking       "none" (default; NULL or "" also selects it),
 *                      "absolute", "fraction", or "dorfler".
 * @param marking_value meaning depends on marking: ignored for "none"; an
 *                      absolute indicator threshold for "absolute"; a
 *                      fraction in (0, 1] of cells for "fraction"; the
 *                      Doerfler bulk fraction theta in (0, 1] for "dorfler".
 * @param output_name   indicator array name; NULL or "" selects "error:zz" or,
 *                      for "spr", "error:spr".
 * @param marked_name   marking array name; NULL or "" selects
 *                      "error:marked". Ignored when marking is "none".
 * @param overwrite     nonzero to replace an existing array of an output
 *                      name instead of failing.
 * @param global_error  optional out: sqrt(sum of eta_K^2) over evaluable
 *                      cells -- the estimated global error.
 * @param num_skipped   optional out: cells that could not be evaluated.
 * @param num_marked    optional out: cells marked; always 0 for "none".
 * @return the mesh carrying the produced array(s) (free with mio_mesh_free),
 *         or NULL on failure.
 */
MIO_API mio_mesh* mio_estimate_error(const mio_mesh* mesh, const char* array_name,
                                     const char* method, const char* marking, double marking_value,
                                     const char* output_name, const char* marked_name,
                                     int overwrite, double* global_error, int64_t* num_skipped,
                                     int64_t* num_marked);

/**
 * Remesh a surface by approximated centroidal Voronoi diagram (ACVD)
 * clustering: replace its triangulation with a new, near-uniformly-sized,
 * well-shaped one at a caller-chosen vertex count. Unlike every other
 * resolution-changing operation this does not work on the input's own
 * triangulation, so the output has NEW points and NEW connectivity with no
 * correspondence to the input -- point_data/cell_data/named regions are
 * dropped, field_data is carried. See doc/remesh.md.
 * @param mesh                input surface mesh.
 * @param num_clusters        number of clusters, i.e. output vertices aimed
 *                             for; must be >= 4 and <= the subdivided
 *                             input's vertex count.
 * @param subdivide            uniform refine passes applied before
 *                             clustering (each multiplies triangle count by
 *                             4); negative picks the smallest count reaching
 *                             subsample_ratio items/cluster, capped at
 *                             max_subdivide; 0 disables subdivision.
 * @param subsample_ratio      items per cluster targeted by automatic
 *                             subdivision.
 * @param max_subdivide        ceiling on automatic subdivision (ignored when
 *                             subdivide is set explicitly).
 * @param max_iterations       maximum energy-minimisation sweeps per pass.
 * @param max_repair_passes    "split disconnected clusters, minimise again"
 *                             passes; 0 skips repair.
 * @param metric               NULL, "" or "isotropic" (area-weighted
 *                             centroidal distance) selects the default;
 *                             "quadric" selects the Garland-Heckbert
 *                             quadric-error, feature-preserving metric.
 * @param gradation            curvature-gradation exponent gamma in the item
 *                             weight area * kappa^gamma; 0.0 disables
 *                             gradation (curvature is not even computed) and
 *                             reproduces plain area weighting.
 * @param preserve_boundary    nonzero (default behaviour) detects the
 *                             input's open boundary (if any), seeds it
 *                             before the interior, and emits a `line` dual
 *                             cell along every boundary edge whose endpoints
 *                             land in different clusters; a no-op on a
 *                             closed mesh either way.
 * @param num_clusters_out     optional out: clusters actually produced
 *                             (mesh->NumPoints(); may be lower than
 *                             num_clusters, never higher).
 * @param num_iterations       optional out: energy-minimisation sweeps
 *                             performed, summed over every repair pass.
 * @param subdivide_applied    optional out: subdivision passes actually
 *                             applied (the resolved value of subdivide).
 * @param num_isolated_clusters optional out: clusters still disconnected
 *                             after repair; non-zero means the output may be
 *                             non-manifold near them.
 * @param num_non_manifold_vertices optional out: output vertices whose
 *                             incident dual-triangle fan is still not a
 *                             single loop/chain after repair; a distinct
 *                             cause of non-manifold output from
 *                             num_isolated_clusters, reported separately.
 * @return the remeshed mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_remesh(const mio_mesh* mesh, int64_t num_clusters, int subdivide,
                             double subsample_ratio, int max_subdivide, int max_iterations,
                             int max_repair_passes, const char* metric, double gradation,
                             int preserve_boundary, int64_t* num_clusters_out,
                             int64_t* num_iterations, int* subdivide_applied,
                             int64_t* num_isolated_clusters, int64_t* num_non_manifold_vertices);

/**
 * Options for `mio_remesh_ex`; use `mio_remesh_opts_init` to get the same
 * defaults as `mio_remesh`. Append-only: new fields consume `reserved`
 * slots so `sizeof` never changes for an already-compiled consumer -- see
 * `mio_refine_opts`.
 */
typedef struct mio_remesh_opts {
    /** Number of clusters, i.e. output vertices aimed for. */
    int64_t num_clusters;
    /** Uniform refine passes before clustering; negative = automatic. */
    int32_t subdivide;
    /** Ceiling on automatic subdivision. */
    int32_t max_subdivide;
    /** Items per cluster targeted by automatic subdivision. */
    double subsample_ratio;
    /** Maximum energy-minimisation sweeps per pass. */
    int32_t max_iterations;
    /** "Split disconnected clusters, minimise again" passes. */
    int32_t max_repair_passes;
    /** NULL/"" = "isotropic"; "quadric" or "anisotropic" select the others. */
    const char* metric;
    /** Curvature-gradation exponent gamma; 0.0 disables gradation. */
    double gradation;
    /** Nonzero (default) detects/pins the input's open boundary. */
    int32_t preserve_boundary;
    int32_t reserved_pad; /**< must be zero; keeps the double tail aligned */
    /**
     * Under metric="anisotropic", the maximum ratio between the two in-plane
     * target edge lengths a per-vertex curvature tensor may request; `1.0`
     * recovers the isotropic shape exactly. Must be >= 1.0. An error to set
     * away from `mio_remesh_opts_init`'s default under any other metric.
     */
    double max_anisotropy;
    double reserved_d[3]; /**< must be zero; room for additive double growth */
    int64_t reserved[4];  /**< must be zero; room for additive int64 growth */
} mio_remesh_opts;

/** Zero-initialize remesh options to the same defaults as `mio_remesh`. */
MIO_API void mio_remesh_opts_init(mio_remesh_opts* opts);

/** Output counters from `mio_remesh_ex`; every field is always written. */
typedef struct mio_remesh_report {
    /** Clusters actually produced; may be lower than requested, never higher. */
    int64_t num_clusters;
    /** Energy-minimisation sweeps performed, summed over every pass. */
    int64_t num_iterations;
    /** Subdivision passes actually applied (the resolved value of subdivide). */
    int32_t subdivide_applied;
    int32_t reserved_pad; /**< must be zero; keeps the int64 tail aligned */
    /** Clusters still disconnected after repair. */
    int64_t num_isolated_clusters;
    /** Output vertices whose incident dual-triangle fan is still not a
     *  single loop/chain after repair -- distinct from num_isolated_clusters. */
    int64_t num_non_manifold_vertices;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_remesh_report;

/**
 * Remesh a surface, `mio_remesh`'s options-struct growth path -- the
 * `mio_refine_ex`/`mio_refine_opts` shape, needed because `mio_remesh`
 * itself is a flat function with no room to grow (it already changed once).
 * @param mesh   input surface mesh.
 * @param opts   options; NULL means every field at its `mio_remesh_opts_init`
 *               default (which still requires `num_clusters` to be set, so a
 *               NULL `opts` is only useful after `mio_remesh_opts_init` sets
 *               it -- pass a real struct in practice).
 * @param report optional out: the run summary; NULL to ignore it.
 * @return the remeshed mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_remesh_ex(const mio_mesh* mesh, const mio_remesh_opts* opts,
                                mio_remesh_report* report);

/**
 * Crop a mesh to an axis-aligned bounding box (keep cells inside the box).
 * @param mesh       input mesh.
 * @param lo         box lower corner (3 doubles).
 * @param hi         box upper corner (3 doubles).
 * @param mode       0 = keep cells with ALL nodes inside, 1 = ANY node inside.
 * @param record_ids nonzero to attach crop:original_point_id / _cell_id data.
 * @return the cropped mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_crop_bbox(const mio_mesh* mesh, const double* lo, const double* hi, int mode,
                                int record_ids);

/**
 * Crop a mesh to the half-space (p - point) . normal >= 0.
 * @param mesh       input mesh.
 * @param point      a point on the plane (3 doubles).
 * @param normal     the plane normal (3 doubles); the kept side is non-negative.
 * @param mode       0 = keep cells with ALL nodes inside, 1 = ANY node inside.
 * @param record_ids nonzero to attach crop:original_point_id / _cell_id data.
 * @return the cropped mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_crop_plane(const mio_mesh* mesh, const double* point, const double* normal,
                                 int mode, int record_ids);

/**
 * Crop a mesh to the cells whose value in a scalar cell_data array satisfies a
 * comparison.
 *
 * There is deliberately NO `mode` parameter. The bbox and half-space crops test
 * *points* and then need a rule for reducing a cell's several nodes to one
 * verdict; a cell_data predicate is already one value per cell and has nothing
 * to reduce, so a mode here would mean nothing.
 *
 * Inside/outside a surface composes rather than being its own entry point:
 * attach distances with mio_distance_to_surface at MIO_SDF_CENTER, then crop on
 * "sdf:distance" < 0. The same one mode also crops by quality:*, by a material
 * id, or by anything mio_data_calc can produce.
 *
 * @param mesh       the mesh to crop.
 * @param array      the name of a scalar cell_data array covering every block.
 * @param compare    a mio_refine_compare -- the SAME vocabulary refine uses,
 *                   evaluated by the same C++ function, so the two operations
 *                   cannot drift on the boundary cases.
 * @param value      the right-hand side. A NON-FINITE cell value never matches,
 *                   whatever the comparison -- compute_quality reports NaN where
 *                   a metric does not apply, and predicating over quality:* on a
 *                   mixed mesh is the headline use case.
 * @param record_ids nonzero to attach crop:original_point_id / _cell_id.
 * @return the cropped mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_crop_predicate(const mio_mesh* mesh, const char* array, int compare,
                                     double value, int record_ids);

/**
 * Split a mesh into pieces by cell type, connected component, or integer
 * cell_data tag. point_sets/cell_sets are not carried across the C ABI.
 * @param mesh     input mesh.
 * @param by       "type", "component", or "region"/"tag".
 * @param tag_name for "region"/"tag", the integer cell_data name (NULL/"" =
 *                 auto-detect the first integer cell_data); ignored otherwise.
 * @return a result handle (free with mio_split_result_free), or NULL on failure.
 */
MIO_API mio_split_result* mio_split(const mio_mesh* mesh, const char* by, const char* tag_name);

/** Number of pieces in a split result, or -1 on error. */
MIO_API int64_t mio_split_result_count(const mio_split_result* result);

/**
 * Copy piece `index`'s key (type name / component index / tag value) into `buf`.
 * @return the untruncated key length, or -1 on error (string-getter protocol).
 */
MIO_API int64_t mio_split_result_key(const mio_split_result* result, int64_t index, char* buf,
                                     int64_t buflen);

/**
 * Borrow piece `index`'s mesh. Owned by the result: valid until
 * mio_split_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the piece mesh, or NULL if out of range.
 */
MIO_API const mio_mesh* mio_split_result_mesh(const mio_split_result* result, int64_t index);

/**
 * Transfer ownership of piece `index`'s mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_split_result_take_mesh(mio_split_result* result, int64_t index);

/** Free a split result (and any pieces it still owns). */
MIO_API void mio_split_result_free(mio_split_result* result);

/**
 * Convert the element representation of a mesh. point_sets/cell_sets are not
 * carried across the C ABI.
 * @param mode               "linearize" (higher-order cells -> their linear
 *                           base, pruning the orphaned nodes), "simplexify"
 *                           (decompose into same-dimension simplices), or
 *                           "elevate" (linear -> serendipity quadratic, adding
 *                           one node per unique edge).
 * @param record_parent_ids  nonzero to attach a convert:parent_cell cell_data
 *                           array of per-block source cell indices.
 * @return a result handle (free with mio_convert_cells_result_free), or NULL on
 *         failure — a polyhedron block under "simplexify" and the full-Lagrange
 *         targets (quad9/hexahedron27) under "elevate" both fail.
 */
MIO_API mio_convert_cells_result* mio_convert_cells(const mio_mesh* mesh, const char* mode,
                                                    int record_parent_ids);

/**
 * mio_convert_cells with the element order and family (roadmap 9.5):
 * `order` is the target order of "elevate" (>= 2) or "reduce" (>= 1), 0 or
 * less for the mode's default (2 and 1); nonzero `full` elevates to the
 * full-Lagrange family (quad9, hexahedron27, the VTK Lagrange orders) rather
 * than serendipity. mio_convert_cells is this call with order 2, full 0.
 */
MIO_API mio_convert_cells_result* mio_convert_cells_ex(const mio_mesh* mesh, const char* mode,
                                                       int record_parent_ids, int order, int full);

/**
 * Borrow the converted mesh. Owned by the result: valid until
 * mio_convert_cells_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the converted mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_convert_cells_result_mesh(const mio_convert_cells_result* result);

/**
 * Transfer ownership of the converted mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_convert_cells_result_take_mesh(mio_convert_cells_result* result);

/**
 * Zero-copy borrow of the point map (int64, shape (num_points_in,), input point
 * index -> output index, -1 when the point was pruned). The pointer is valid
 * until the result is freed. Any out-param may be NULL.
 * @param result a convert-cells result.
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the input point count.
 */
MIO_API mio_status mio_convert_cells_result_point_map(const mio_convert_cells_result* result,
                                                      const void** data, mio_dtype* dtype,
                                                      int64_t* n);

/** Number of per-block cell maps in a convert-cells result, or -1 on error. */
MIO_API int64_t mio_convert_cells_result_num_cell_maps(const mio_convert_cells_result* result);

/**
 * Zero-copy borrow of cell block `block`'s cell map (int64, shape
 * (num_cells_in_block,), input cell -> the index of its FIRST child in the
 * corresponding output block). Under "linearize"/"elevate" there is one child
 * per parent, so the map is the identity; under "simplexify" a parent's
 * children occupy the contiguous range starting at this index. Any out-param
 * may be NULL.
 * @param result a convert-cells result.
 * @param block  cell-block index in [0, mio_convert_cells_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_convert_cells_result_cell_map(const mio_convert_cells_result* result,
                                                     int64_t block, const void** data,
                                                     mio_dtype* dtype, int64_t* n);

/** Free a convert-cells result (and the mesh it still owns). */
MIO_API void mio_convert_cells_result_free(mio_convert_cells_result* result);

/**
 * Polyhedrally refine a mesh: one polyhedral child per face of every eligible
 * 3D cell, connected to a new interior point. Needs no per-type template
 * table -- tabulated types (reduced to corners for a quadratic variant) and
 * existing polyhedron blocks are handled uniformly. Automatically conforming:
 * a shared face between two input cells is never touched. Non-3D blocks and
 * the full-Lagrange family (no face table) pass through unchanged. Point/Cell
 * regions survive; named Side regions do not (no facet correspondence).
 * point_sets/cell_sets are not carried across the C ABI.
 * @param record_parent_ids  nonzero to attach a subdivide:parent_cell
 *                           cell_data array of per-block source cell indices.
 * @return a result handle (free with mio_subdivide_result_free), or NULL on
 *         failure -- a cell whose faces are not a closed orientable surface.
 */
MIO_API mio_subdivide_result* mio_subdivide(const mio_mesh* mesh, int record_parent_ids);

/**
 * Borrow the subdivided mesh. Owned by the result: valid until
 * mio_subdivide_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the subdivided mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_subdivide_result_mesh(const mio_subdivide_result* result);

/**
 * Transfer ownership of the subdivided mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_subdivide_result_take_mesh(mio_subdivide_result* result);

/** Number of per-block cell maps in a subdivide result, or -1 on error. */
MIO_API int64_t mio_subdivide_result_num_cell_maps(const mio_subdivide_result* result);

/**
 * Zero-copy borrow of cell block `block`'s cell map (int64, shape
 * (num_cells_in_block,), input cell -> the index of its FIRST child (one per
 * face) in the corresponding output block). Any out-param may be NULL.
 * @param result a subdivide result.
 * @param block  cell-block index in [0, mio_subdivide_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_subdivide_result_cell_map(const mio_subdivide_result* result, int64_t block,
                                                 const void** data, mio_dtype* dtype, int64_t* n);

/** Free a subdivide result (and the mesh it still owns). */
MIO_API void mio_subdivide_result_free(mio_subdivide_result* result);

/**
 * Polyhedrally coarsen a mesh: merge groups of cells into single larger
 * polyhedral cells via greedy seed-and-grow over the mesh's shared-face
 * dual, absorbing face-adjacent neighbours into a group until it reaches
 * target_group_size (or no unclaimed neighbour remains -- a short group at a
 * mesh boundary or pocket is expected, not an error). Non-volume blocks
 * (2D/1D, or any 3D block with no face table) pass through unchanged.
 * Points are never pruned or renumbered; mio_clean(..., remove_orphans=1) is
 * the follow-up for a caller wanting a minimal point set. Point/Cell regions
 * survive; named Side regions cannot (a many-to-one collapse has no facet
 * correspondence to preserve). point_sets/cell_sets are not carried across
 * the C ABI.
 * @param target_group_size  approximate member cells per output group; must
 *                           be at least 1 (1 means every cell is its own
 *                           group).
 * @return a result handle (free with mio_agglomerate_result_free), or NULL
 *         on failure -- target_group_size == 0, or a face shared by three or
 *         more cells (non-manifold), which the merge refuses rather than
 *         guessing a boundary classification for.
 */
MIO_API mio_agglomerate_result* mio_agglomerate(const mio_mesh* mesh, int64_t target_group_size);

/**
 * Options for mio_agglomerate_ex (v16.25.0). Same ABI rules as every option
 * struct: fields are only appended, replacing `reserved`. Initialize through
 * mio_agglomerate_opts_init(): the group size defaults to 8 and the coplanar
 * angle to 1 degree, so an all-zero struct is NOT the default.
 */
typedef struct mio_agglomerate_opts {
    int64_t target_group_size;    /**< approximate members per group; >= 1 */
    int32_t merge_coplanar_faces; /**< nonzero fuses coplanar shared faces into one polygon */
    int32_t reserved_pad;         /**< must be zero */
    double coplanar_angle;        /**< degrees in [0, 90); default 1 */
    double min_sphericity;        /**< refuse less-round unions; 0 (default) disables */
    int64_t reserved[6];          /**< must be zero; room for additive growth */
} mio_agglomerate_opts;

/** Initialize agglomerate options: groups of 8, no merging, no gate. */
MIO_API void mio_agglomerate_opts_init(mio_agglomerate_opts* opts);

/**
 * mio_agglomerate with the coplanar-merge and sphericity-gate options (see
 * doc/agglomerate.md). NULL `opts` means every mio_agglomerate_opts_init()
 * default, which is exactly mio_agglomerate(mesh, 8).
 * @param num_faces_merged optional out: faces removed by coplanar merging.
 * @param num_rejected     optional out: absorptions the gate refused.
 */
MIO_API mio_agglomerate_result* mio_agglomerate_ex(const mio_mesh* mesh,
                                                   const mio_agglomerate_opts* opts,
                                                   int64_t* num_faces_merged,
                                                   int64_t* num_rejected);

/**
 * Borrow the coarsened mesh. Owned by the result: valid until
 * mio_agglomerate_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the coarsened mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_agglomerate_result_mesh(const mio_agglomerate_result* result);

/**
 * Transfer ownership of the coarsened mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_agglomerate_result_take_mesh(mio_agglomerate_result* result);

/**
 * Zero-copy borrow of the FLAT cell map (int64, shape (total input cell
 * count,), input global cell -> output global cell). Unlike
 * mio_subdivide_result_cell_map, this takes no block argument -- an output
 * cell's index is a function of which group it joined, not which input
 * block it came from -- and there is correspondingly no
 * mio_agglomerate_result_num_cell_maps (there is exactly one array). Any
 * out-param may be NULL.
 * @param result an agglomerate result.
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the input mesh's total cell count.
 */
MIO_API mio_status mio_agglomerate_result_cell_map(const mio_agglomerate_result* result,
                                                   const void** data, mio_dtype* dtype, int64_t* n);

/** Free an agglomerate result (and the mesh it still owns). */
MIO_API void mio_agglomerate_result_free(mio_agglomerate_result* result);

/** Which dual mio_tet_to_poly() builds. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_tet_to_poly_dual {
    /** Through the centroids of the faces and tetrahedra (the default). */
    MIO_TET_TO_POLY_MEDIAN = 0,
    /** The vertices' Voronoi cells, clipped by the skin and the interfaces. */
    MIO_TET_TO_POLY_VORONOI = 1
} mio_tet_to_poly_dual;

/**
 * Options for mio_tet_to_poly (see doc/tet_poly.md). Same ABI rules as every
 * option struct: fields are only appended, replacing `reserved`. Initialize
 * through mio_tet_to_poly_opts_init(): the feature angle defaults to 1
 * degree, so an all-zero struct is NOT the default.
 */
typedef struct mio_tet_to_poly_opts {
    double feature_angle;            /**< degrees in [0, 180); default 1 */
    int32_t point_data_to_cell_data; /**< nonzero copies point_data onto the dual cells */
    int32_t record_vertex_ids;       /**< nonzero attaches the dual:vertex cell_data array */
    /** MIO_TET_TO_POLY_VORONOI only: collapse the edges shorter than this share
     *  of the tetrahedra's median edge; in [0, 0.5], 0 (the default) for none. */
    double collapse_edges;
    int32_t dual;         /**< a mio_tet_to_poly_dual value; default MIO_TET_TO_POLY_MEDIAN */
    int32_t reserved_i32; /**< must be zero */
    int64_t reserved[4];  /**< must be zero; room for additive growth */
} mio_tet_to_poly_opts;

/** Initialize tet_to_poly options: 1-degree feature angle, no extra data. */
MIO_API void mio_tet_to_poly_opts_init(mio_tet_to_poly_opts* opts);

/**
 * Convert a tetrahedral mesh into its polyhedral (median) dual: one
 * polyhedron per vertex, bounded by the ring of tetrahedron and triangle
 * centroids around each edge leaving it and, on the boundary, by its share
 * of the boundary triangles, fused while their normals differ by at most
 * feature_angle degrees. A vertex on an interface between tetra blocks gets
 * one cell per block. Each tetra block becomes a `polyhedron` block, each
 * triangle block a `polygon` block of its dual boundary faces; any other
 * block is dropped. The input points keep their indices. With
 * `dual = MIO_TET_TO_POLY_VORONOI` the cells are the vertices' Voronoi cells
 * instead, whose shared faces are orthogonal to the line of their vertices.
 * @param opts NULL means every mio_tet_to_poly_opts_init() default.
 * @return a result handle (free with mio_tet_to_poly_result_free), or NULL on
 *         failure -- a volume block that is not linear tetra, no tetrahedra,
 *         2D points, a face shared by three or more tetrahedra, or a feature
 *         angle out of range.
 */
MIO_API mio_tet_to_poly_result* mio_tet_to_poly(const mio_mesh* mesh,
                                                const mio_tet_to_poly_opts* opts);

/**
 * Borrow the dual mesh. Owned by the result: valid until
 * mio_tet_to_poly_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the dual mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_tet_to_poly_result_mesh(const mio_tet_to_poly_result* result);

/**
 * Transfer ownership of the dual mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_tet_to_poly_result_take_mesh(mio_tet_to_poly_result* result);

/**
 * Zero-copy borrow of the FLAT vertex map (int64, shape (total output cell
 * count,), output global cell -> input vertex, 0-based). Any out-param may
 * be NULL.
 */
MIO_API mio_status mio_tet_to_poly_result_vertex_map(const mio_tet_to_poly_result* result,
                                                     const void** data, mio_dtype* dtype,
                                                     int64_t* n);

/**
 * The counts of a tet_to_poly run. Any out-param may be NULL.
 * @param num_new_points     points appended after the input points.
 * @param num_boundary_faces boundary faces of the dual cells (each side of an
 *                           interface counted).
 * @param num_split_vertices vertices that yielded more than one dual cell.
 */
MIO_API mio_status mio_tet_to_poly_result_counts(const mio_tet_to_poly_result* result,
                                                 int64_t* num_new_points,
                                                 int64_t* num_boundary_faces,
                                                 int64_t* num_split_vertices);

/**
 * What mio_tet_to_poly() reports of the Voronoi dual; all zero for the median
 * dual. Any out-param may be NULL.
 * @param num_parts           cells beyond the first of one vertex in one block.
 * @param num_non_convex      cells the skin leaves with a re-entrant corner.
 * @param num_collapsed_edges edges `collapse_edges` collapsed.
 * @param max_tilt_deg        the largest angle, in degrees, between a shared
 *                            face's normal and the line of its two vertices.
 */
MIO_API mio_status mio_tet_to_poly_result_voronoi(const mio_tet_to_poly_result* result,
                                                  int64_t* num_parts, int64_t* num_non_convex,
                                                  int64_t* num_collapsed_edges,
                                                  double* max_tilt_deg);

/** Free a tet_to_poly result (and the mesh it still owns). */
MIO_API void mio_tet_to_poly_result_free(mio_tet_to_poly_result* result);

/**
 * Decompose a polyhedral (or mixed) mesh into tetrahedra:
 * mio_convert_cells(mesh, "simplexify", ...), except that a polyhedron that
 * already is a tetrahedron (four triangles over four distinct nodes) becomes
 * that one positively oriented tetra, with no new points. The result has the
 * convert_cells shape (mesh, point map, per-block first-child cell maps).
 * @param record_parent_ids nonzero attaches convert:parent_cell.
 * @param num_exact_tets    optional out: polyhedra emitted as one tetra.
 * @param num_fanned_cells  optional out: polyhedra decomposed by the fan.
 * @return a result handle (free with mio_convert_cells_result_free), or NULL
 *         on failure (a polyhedron that is not a closed orientable surface).
 */
MIO_API mio_convert_cells_result* mio_poly_to_tet(const mio_mesh* mesh, int record_parent_ids,
                                                  int64_t* num_exact_tets,
                                                  int64_t* num_fanned_cells);

/** How mio_refine_ex resolves the hanging nodes a partial refinement leaves. */
typedef enum mio_refine_closure {
    MIO_REFINE_CLOSURE_REDGREEN = 0,  /**< promote to the smallest admissible mask (local) */
    MIO_REFINE_CLOSURE_PROPAGATE = 1, /**< promote straight to a full split (spreads) */
    /**
     * Do not close at all: KEEP the hanging nodes and only enforce 2:1 balance.
     * The output is 1-irregular and NOT conforming; the constrained nodes are
     * reported in the refine:hanging point_data array.
     */
    MIO_REFINE_CLOSURE_BALANCED = 2,
    /**
     * Mixed-type green closure (roadmap 9.6.2): close a quadrilateral with
     * marked edges locally into conforming triangles, and a hexahedron with
     * marked edges on one face into a conforming pyramid/tetrahedron transition
     * (roadmap 9.6), without propagating refinement.
     */
    MIO_REFINE_CLOSURE_MIXED_GREEN = 3
} mio_refine_closure;

/** The comparison a mio_refine_opts predicate selector applies. */
typedef enum mio_refine_compare {
    MIO_REFINE_LT = 0,
    MIO_REFINE_LE = 1,
    MIO_REFINE_GT = 2,
    MIO_REFINE_GE = 3,
    MIO_REFINE_EQ = 4,
    MIO_REFINE_NE = 5
} mio_refine_compare;

/**
 * Options for mio_refine_ex: which cells to refine and how to close up after.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_refine_opts_init() rather than by hand, so fields added later default
 * sensibly in code compiled against an older header.
 *
 * All zero means "refine every cell once", i.e. exactly mio_refine(mesh, 1, 0).
 * At most ONE of `cells`, `region` and `predicate_array` may be given; two is an
 * error rather than a precedence rule.
 */
typedef struct mio_refine_opts {
    /** Global (block-major) indices of the cells to refine; NULL for none. */
    const int64_t* cells;
    /** Length of `cells`; ignored when `cells` is NULL. */
    int64_t num_cells;
    /**
     * Name of a region to refine, or NULL/"" for none. A cell region selects its
     * own cells; a point region selects every cell with ANY node in it; a side
     * region is an error, since a facet is not a cell.
     */
    const char* region;
    /**
     * Name of a scalar numeric cell_data array to threshold, or NULL/"" for
     * none. A non-finite cell value never matches.
     */
    const char* predicate_array;
    /** The predicate's right-hand side. */
    double predicate_value;
    /** How many times to apply the templates; 0 or less is an unchanged clone. */
    int32_t levels;
    /** Nonzero to attach the refine:parent_cell cell_data array. */
    int32_t record_parent_ids;
    /** Nonzero to attach the refine:level cell_data array. */
    int32_t record_levels;
    /** A mio_refine_closure. */
    int32_t closure;
    /** A mio_refine_compare. */
    int32_t predicate_op;
    int32_t reserved_pad; /**< must be zero; keeps the int64 tail aligned */
    /**
     * Nonzero to attach the refine:cell_id/refine:parent_id cell_data arrays --
     * the persistent parent/child hierarchy a multigrid caller resolves across
     * the sequence of meshes it keeps ("a link between two meshes, not a tree
     * inside one"). An input already carrying refine:cell_id is updated
     * whatever this says. Also forces refine:entity to be attached even when
     * the closure leaves no hanging node, since it already records the coarse
     * corners each new fine node is the mean of -- the multigrid prolongation
     * weights. Takes one of the former `reserved` slots, keeping the struct's
     * size and every other field's offset unchanged -- the mio_read_opts
     * `lenient` precedent.
     */
    int64_t record_hierarchy;
    /**
     * Nonzero to run the single-mesh mio_undo_green_fine() on the input first,
     * so an adaptive loop re-refines from the parents of its green closures
     * (roadmap 9.6.1). Takes one of the former `reserved` slots.
     */
    int64_t undo_green_first;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_refine_opts;

/** Zero-initialize refine options (every field its default). */
MIO_API void mio_refine_opts_init(mio_refine_opts* opts);

/**
 * Refine a mesh, subdividing every cell into same-type children (line -> 2,
 * triangle -> 4, quad -> 4, tetra -> 8, wedge -> 8, hexahedron -> 8). New nodes
 * sit at edge / quad-face / body midpoints and are shared between neighbouring
 * cells, so the refined mesh has no hanging nodes.
 * point_sets/cell_sets are not carried across the C ABI.
 *
 * This is mio_refine_ex with every option at its default; use that to refine a
 * SUBSET of the cells instead.
 * @param levels             how many times to apply the templates; 0 or less
 *                           returns an unchanged clone.
 * @param record_parent_ids  nonzero to attach a refine:parent_cell cell_data
 *                           array naming each output cell's ORIGINAL ancestor
 *                           within its own block.
 * @return a result handle (free with mio_refine_result_free), or NULL on
 *         failure — higher-order cells, pyramids and ragged polygon/polyhedron
 *         blocks have no same-type subdivision and all fail.
 */
MIO_API mio_refine_result* mio_refine(const mio_mesh* mesh, int levels, int record_parent_ids);

/**
 * Refine a mesh with a cell selection and a conforming closure.
 *
 * With no selector set this is mio_refine. With one, only the selected cells get
 * the full template and the hanging nodes that leaves are resolved by the
 * closure, so the output is still a conforming mesh — see doc/refine.md for the
 * per-cell-type support matrix.
 * @param mesh  the mesh to refine (unchanged).
 * @param opts  the options, or NULL for every default.
 * @return a result handle (free with mio_refine_result_free), or NULL on
 *         failure — including more than one selector, an out-of-range cell
 *         index, an unknown region, a side region used as a selector, and a
 *         predicate array that is missing, does not cover every block or is not
 *         scalar.
 */
MIO_API mio_refine_result* mio_refine_ex(const mio_mesh* mesh, const mio_refine_opts* opts);

/**
 * Borrow the refined mesh. Owned by the result: valid until
 * mio_refine_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the refined mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_refine_result_mesh(const mio_refine_result* result);

/**
 * Transfer ownership of the refined mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_refine_result_take_mesh(mio_refine_result* result);

/**
 * Zero-copy borrow of the point map (int64, shape (num_points_in,), input point
 * index -> output index). Refinement never prunes, so this is the identity; it
 * is exposed in full so callers need not depend on that. The pointer is valid
 * until the result is freed. Any out-param may be NULL.
 * @param result a refine result.
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the input point count.
 */
MIO_API mio_status mio_refine_result_point_map(const mio_refine_result* result, const void** data,
                                               mio_dtype* dtype, int64_t* n);

/** Number of per-block cell maps in a refine result, or -1 on error. */
MIO_API int64_t mio_refine_result_num_cell_maps(const mio_refine_result* result);

/**
 * Zero-copy borrow of cell block `block`'s cell map (int64, shape
 * (num_cells_in_block,), input cell -> the index of its FIRST child in the
 * corresponding output block). A cell's children are contiguous, so parent c
 * owns [map[c], map[c+1]) (or the block's end for the last parent). Any
 * out-param may be NULL.
 * @param result a refine result.
 * @param block  cell-block index in [0, mio_refine_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_refine_result_cell_map(const mio_refine_result* result, int64_t block,
                                              const void** data, mio_dtype* dtype, int64_t* n);

/** Free a refine result (and the mesh it still owns). */
MIO_API void mio_refine_result_free(mio_refine_result* result);

/**
 * Options for mio_tessellate. Same ABI rules as mio_refine_opts; always
 * initialize through mio_tessellate_opts_init(): levels defaults to 2 and
 * curved/fields to 1, so an all-zero struct is NOT the default.
 */
typedef struct mio_tessellate_opts {
    /** Divisions per axis (quad8/quad9/hexahedron27) or recursive splits
     *  (triangle6/tetra10, 2^levels divisions per edge); >= 0. */
    int64_t levels;
    /** Nonzero tessellates the curved cells; zero passes every cell through. */
    int32_t curved;
    /** Nonzero interpolates point data and copies cell data onto the output. */
    int32_t fields;
    /** Nonzero also stores "tessellate:stencil" / "tessellate:weights". */
    int32_t record_stencil;
    int32_t reserved0;   /**< must be zero; padding */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_tessellate_opts;

/** Initialize tessellate options: levels 2, curved and fields on, no stencil. */
MIO_API void mio_tessellate_opts_init(mio_tessellate_opts* opts);

/** What mio_tessellate did. */
typedef struct mio_tessellate_report {
    int64_t num_source_points;
    int64_t num_source_cells;
    /** Source cells of a curved type that were tessellated. */
    int64_t num_curved_source_cells;
    /** Source cells passed through unchanged. */
    int64_t num_pass_through_source_cells;
    int64_t num_points;
    int64_t num_cells;
    /** Over every output tetra block: triangular facets used once. */
    int64_t num_boundary_facets;
    /** Facets used twice. */
    int64_t num_interior_facets;
    /** Facets used three or more times: zero for a conforming tessellation. */
    int64_t num_facets_with_bad_count;
    int64_t reserved[5]; /**< must be zero; room for additive growth */
} mio_tessellate_report;

/**
 * Tessellate a mesh's curved (quadratic) cells isoparametrically: every
 * triangle6, quad8, quad9, tetra10 or hexahedron27 cell is sampled on a
 * reference lattice and mapped through its own shape functions; every other
 * cell passes through unchanged. Curved surface cells become one triangle
 * block and curved volume cells one tetra block, after the pass-through blocks
 * in input order. Shared edges and faces share their points, so the output is
 * conforming. The output carries Int64 point data "tessellate:source_point"
 * (the source point, or -1) and Int64 cell data "tessellate:source_cell" (the
 * global block-major source cell) and "tessellate:sub_index" (the child
 * index); with record_stencil it also carries "tessellate:stencil" (Int64) and
 * "tessellate:weights" (Float64), both (num_points, 27) point data. With
 * fields, point data is interpolated (Float64) and cell data copied to the
 * children. See doc/tessellation.md.
 *
 * @param mesh   any mesh.
 * @param opts   options; NULL means every mio_tessellate_opts_init() default.
 * @param report optional out: the counts.
 * @return the tessellated mesh (free with mio_mesh_free), or NULL on failure
 *         (negative levels, or point data with the wrong row count).
 */
MIO_API mio_mesh* mio_tessellate(const mio_mesh* mesh, const mio_tessellate_opts* opts,
                                 mio_tessellate_report* report);

/**
 * Decimate a SURFACE mesh by greedy quadric-error-metric (Garland-Heckbert)
 * edge collapse — the resolution-reducing inverse of mio_refine. The output is
 * all-triangle (quad/polygon blocks are triangulated first) with the block
 * structure kept 1:1. Boundary vertices (once-used-edge test) and feature
 * vertices (incident face normals differing by more than feature_angle
 * degrees) are pinned by default; the link condition and a normal-flip guard
 * reject any collapse that would change topology or fold the surface. This is
 * `mio_decimate_ex` with `frozen`/`num_frozen` unset; use that to pin
 * specific vertices by id.
 * @param target_ratio      fraction of the (triangulated) faces to KEEP, in
 *                          (0, 1]; negative = unset.
 * @param target_faces      absolute face count to stop at (the result lands
 *                          within one collapse of it); negative = unset.
 * @param max_error         collapse only while the cheapest candidate's
 *                          quadric error is at most this; negative = unset.
 *                          Exactly one of the three criteria must be set.
 * @param placement         "optimal" (quadric minimizer, midpoint when
 *                          ill-conditioned), "midpoint" or "endpoint"; NULL =
 *                          "optimal".
 * @param preserve_boundary nonzero to pin boundary vertices (default-on
 *                          behaviour: pass 1).
 * @param preserve_features nonzero to pin feature vertices.
 * @param feature_angle     the feature angle in degrees (30 is the
 *                          vtkFeatureEdges convention).
 * @return a result handle (free with mio_decimate_result_free), or NULL on
 *         failure — a 3D volume mesh (extract the surface first), higher-order
 *         or ragged blocks, line/vertex blocks, and a criterion count != 1 all
 *         fail by name.
 */
MIO_API mio_decimate_result* mio_decimate(const mio_mesh* mesh, double target_ratio,
                                          int64_t target_faces, double max_error,
                                          const char* placement, int preserve_boundary,
                                          int preserve_features, double feature_angle);

/**
 * Options for mio_decimate_ex.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_decimate_opts_init() rather than by hand.
 */
typedef struct mio_decimate_opts {
    /** Fraction of the (triangulated) faces to KEEP, in (0, 1]; negative = unset. */
    double target_ratio;
    /** Absolute face count to stop at; negative = unset. */
    int64_t target_faces;
    /** Collapse only while the cheapest candidate's error is at most this; negative = unset. */
    double max_error;
    /** "optimal", "midpoint" or "endpoint"; NULL = "optimal". */
    const char* placement;
    /** Nonzero to pin boundary vertices (default-on behaviour: pass 1). */
    int32_t preserve_boundary;
    /** Nonzero to pin feature vertices. */
    int32_t preserve_features;
    /** Feature angle in degrees (30 is the vtkFeatureEdges convention). */
    double feature_angle;
    /**
     * 0-based point ids to pin outright, unioned with the boundary/feature
     * pins; NULL for none. Range-checked; an out-of-range id fails the call
     * by name (see mio_last_error()).
     */
    const int64_t* frozen;
    /** Length of `frozen`; ignored when `frozen` is NULL. */
    int64_t num_frozen;
    /**
     * The largest distance the result may lie from the input (roadmap 7.8.5):
     * positive replaces the three criteria above (leave them unset) and keeps
     * the fewest faces whose two-sided sample distance holds on `coverage`;
     * 0 = unset. See mio_decimate_result_deviation.
     */
    double max_deviation;
    /** The share of samples max_deviation holds for, in (0, 1]; 0 = 0.999. */
    double coverage;
    /** At most this many faces, a cap on any criterion (alone, target_faces); 0 = unset. */
    int64_t max_faces;
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_decimate_opts;

/** Zero-initialize decimate options (every field its mio_decimate default). */
MIO_API void mio_decimate_opts_init(mio_decimate_opts* opts);

/**
 * Decimate a SURFACE mesh, honouring `opts`. Exactly one of `target_ratio`,
 * `target_faces` and `max_error` must be set (non-negative) -- there is no
 * "all defaults" fast path here, unlike `mio_refine_ex`/`mio_smooth_ex`, so
 * `opts == NULL` is an error rather than a criterion-less decimate. See
 * `mio_decimate` for the result shape and `mio_decimate_opts` for the added
 * `frozen` pin-by-id list.
 * @return a result handle (free with mio_decimate_result_free), or NULL on
 *         failure, including an out-of-range `frozen` id.
 */
MIO_API mio_decimate_result* mio_decimate_ex(const mio_mesh* mesh, const mio_decimate_opts* opts);

/**
 * Borrow the decimated mesh. Owned by the result: valid until
 * mio_decimate_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the decimated mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_decimate_result_mesh(const mio_decimate_result* result);

/**
 * Transfer ownership of the decimated mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_decimate_result_take_mesh(mio_decimate_result* result);

/**
 * Zero-copy borrow of the point map (int64, shape (num_points_in,), input
 * point index -> output index). A collapsed point maps to its SURVIVOR's
 * output index — which is what makes it usable for remapping external
 * per-point arrays — and is -1 only when the survivor itself ended up
 * unreferenced. The pointer is valid until the result is freed. Any out-param
 * may be NULL.
 * @param result a decimate result.
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the input point count.
 */
MIO_API mio_status mio_decimate_result_point_map(const mio_decimate_result* result,
                                                 const void** data, mio_dtype* dtype, int64_t* n);

/** Number of per-block cell maps in a decimate result, or -1 on error. */
MIO_API int64_t mio_decimate_result_num_cell_maps(const mio_decimate_result* result);

/**
 * Zero-copy borrow of INPUT cell block `block`'s cell map (int64, shape
 * (num_cells_in_block,), input cell -> the output index, within the
 * corresponding output block, of its first surviving triangle; -1 when none
 * survived). Any out-param may be NULL.
 * @param result a decimate result.
 * @param block  cell-block index in [0, mio_decimate_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_decimate_result_cell_map(const mio_decimate_result* result, int64_t block,
                                                const void** data, mio_dtype* dtype, int64_t* n);

/** Triangles removed (counted on the triangulated mesh), or -1 on error. */
MIO_API int64_t mio_decimate_result_faces_removed(const mio_decimate_result* result);

/** Points removed (collapsed plus pruned-unreferenced), or -1 on error. */
MIO_API int64_t mio_decimate_result_points_removed(const mio_decimate_result* result);

/** Guard-rejection events during the run, or -1 on error. */
MIO_API int64_t mio_decimate_result_collapses_rejected(const mio_decimate_result* result);

/** The largest committed collapse error (0.0 when nothing collapsed), or a
 *  negative value on error. */
MIO_API double mio_decimate_result_max_error_applied(const mio_decimate_result* result);

/** Free a decimate result (and the mesh it still owns). */
/**
 * With max_deviation: the coverage quantile of the result's two-sided sample
 * distances, `*met` nonzero when it is within max_deviation (zero when
 * max_faces forbade it); 0 and met otherwise. `*rounds` is the decimation
 * runs max_deviation or max_faces took. Either out-param may be NULL.
 * @return the deviation, or -1 on error.
 */
MIO_API double mio_decimate_result_deviation(const mio_decimate_result* result, int32_t* met,
                                             int64_t* rounds);
MIO_API void mio_decimate_result_free(mio_decimate_result* result);

/**
 * Decimate a TET mesh by greedy quadric-error-metric tet-edge collapse — the
 * volume-mesh sibling of mio_decimate, a SEPARATE operation (mio_decimate
 * keeps failing by name on any 3D volume block, pointing here). Tet-only:
 * hexahedron/wedge/pyramid/polyhedron/ragged/higher-order 3D blocks, or any
 * non-3D block mixed in, fail by name pointing at simplexify
 * (mio_convert_cells). Unlike mio_decimate, boundary vertices PARTICIPATE by
 * default (preserve_boundary defaults to pass 0) with a real quadric-error
 * objective built from the mesh's own outer-skin triangles; purely interior
 * edges (whose combined quadric is exactly zero) are scored by squared
 * length instead and always rank behind boundary-touching ones. The link
 * condition, a duplicate-tet guard and a tet-inversion guard reject any
 * collapse that would change topology or invert a tet; boundary-touching
 * collapses additionally run mio_decimate's own ring/shared-face link
 * condition and normal-flip check over the mesh's own skin. This is
 * `mio_decimate_volume_ex` with `frozen`/`num_frozen` unset; use that to pin
 * specific vertices by id.
 * @param target_ratio      fraction of the tets to KEEP, in (0, 1];
 *                          negative = unset.
 * @param target_cells      absolute tet count to stop at (the result lands
 *                          within one collapse of it); negative = unset.
 * @param max_error         collapse only while the cheapest boundary-touching
 *                          candidate's quadric error is at most this;
 *                          negative = unset. Exactly one of the three
 *                          criteria must be set.
 * @param placement         "optimal" (quadric minimizer, midpoint when
 *                          ill-conditioned or purely interior), "midpoint" or
 *                          "endpoint"; NULL = "optimal".
 * @param preserve_boundary nonzero to pin every boundary vertex outright,
 *                          reproducing mio_decimate's own default instead of
 *                          letting boundary vertices participate.
 * @param preserve_features nonzero to pin boundary feature vertices.
 * @param feature_angle     the feature angle in degrees (30 is the
 *                          vtkFeatureEdges convention).
 * @return a result handle (free with mio_decimate_volume_result_free), or
 *         NULL on failure — a non-tet-only mesh, a non-manifold boundary
 *         face, and a criterion count != 1 all fail by name.
 */
MIO_API mio_decimate_volume_result* mio_decimate_volume(
    const mio_mesh* mesh, double target_ratio, int64_t target_cells, double max_error,
    const char* placement, int preserve_boundary, int preserve_features, double feature_angle);

/**
 * Options for mio_decimate_volume_ex.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_decimate_volume_opts_init() rather than by hand.
 */
typedef struct mio_decimate_volume_opts {
    /** Fraction of the tets to KEEP, in (0, 1]; negative = unset. */
    double target_ratio;
    /** Absolute tet count to stop at; negative = unset. */
    int64_t target_cells;
    /** Collapse only while the cheapest boundary-touching candidate's error is at most this;
     * negative = unset. */
    double max_error;
    /** "optimal", "midpoint" or "endpoint"; NULL = "optimal". */
    const char* placement;
    /** Nonzero to pin every boundary vertex outright (mio_decimate's own default; here defaults
     * off). */
    int32_t preserve_boundary;
    /** Nonzero to pin boundary feature vertices. */
    int32_t preserve_features;
    /** Feature angle in degrees (30 is the vtkFeatureEdges convention). */
    double feature_angle;
    /**
     * 0-based point ids to pin outright, unioned with the boundary/feature
     * pins; NULL for none. Range-checked; an out-of-range id fails the call
     * by name (see mio_last_error()).
     */
    const int64_t* frozen;
    /** Length of `frozen`; ignored when `frozen` is NULL. */
    int64_t num_frozen;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_decimate_volume_opts;

/** Zero-initialize decimate_volume options (every field its mio_decimate_volume default). */
MIO_API void mio_decimate_volume_opts_init(mio_decimate_volume_opts* opts);

/**
 * Decimate a TET mesh, honouring `opts`. Exactly one of `target_ratio`,
 * `target_cells` and `max_error` must be set (non-negative), so `opts ==
 * NULL` is an error, as `mio_decimate_ex`. See `mio_decimate_volume` for the
 * result shape and `mio_decimate_volume_opts` for the added `frozen`
 * pin-by-id list.
 * @return a result handle (free with mio_decimate_volume_result_free), or
 *         NULL on failure, including an out-of-range `frozen` id.
 */
MIO_API mio_decimate_volume_result* mio_decimate_volume_ex(const mio_mesh* mesh,
                                                           const mio_decimate_volume_opts* opts);

/**
 * Borrow the decimated mesh. Owned by the result: valid until
 * mio_decimate_volume_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the decimated mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_decimate_volume_result_mesh(const mio_decimate_volume_result* result);

/**
 * Transfer ownership of the decimated mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_decimate_volume_result_take_mesh(mio_decimate_volume_result* result);

/**
 * Zero-copy borrow of the point map (int64, shape (num_points_in,), input
 * point index -> output index). A collapsed point maps to its SURVIVOR's
 * output index, and is -1 only when the survivor itself ended up
 * unreferenced. The pointer is valid until the result is freed. Any out-param
 * may be NULL.
 */
MIO_API mio_status mio_decimate_volume_result_point_map(const mio_decimate_volume_result* result,
                                                        const void** data, mio_dtype* dtype,
                                                        int64_t* n);

/** Number of per-block cell maps in a decimate_volume result, or -1 on error. */
MIO_API int64_t mio_decimate_volume_result_num_cell_maps(const mio_decimate_volume_result* result);

/**
 * Zero-copy borrow of INPUT tet block `block`'s cell map (int64, shape
 * (num_cells_in_block,), input cell -> its own output index, or -1 when it
 * did not survive). Any out-param may be NULL.
 * @param result a decimate_volume result.
 * @param block  cell-block index in [0, mio_decimate_volume_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_decimate_volume_result_cell_map(const mio_decimate_volume_result* result,
                                                       int64_t block, const void** data,
                                                       mio_dtype* dtype, int64_t* n);

/** Tets removed, or -1 on error. */
MIO_API int64_t mio_decimate_volume_result_tets_removed(const mio_decimate_volume_result* result);

/** Points removed (collapsed plus pruned-unreferenced), or -1 on error. */
MIO_API int64_t mio_decimate_volume_result_points_removed(const mio_decimate_volume_result* result);

/** Guard-rejection events during the run, or -1 on error. */
MIO_API int64_t
mio_decimate_volume_result_collapses_rejected(const mio_decimate_volume_result* result);

/** The largest committed boundary-touching (regime 0) collapse error (0.0
 *  when nothing collapsed, or every collapse was purely interior), or a
 *  negative value on error. */
MIO_API double mio_decimate_volume_result_max_error_applied(
    const mio_decimate_volume_result* result);

/** Free a decimate_volume result (and the mesh it still owns). */
MIO_API void mio_decimate_volume_result_free(mio_decimate_volume_result* result);

/**
 * Decompose a mesh into `nparts` balanced pieces for domain decomposition (the
 * count-driven complement to mio_split). Methods: "sfc" (Hilbert space-filling
 * curve cut of the cell centroids — always available, deterministic), "kahip"
 * (KaHIP kaffpa() on the shared-face dual graph — only in builds with
 * -DMESHIOPLUSPLUS_WITH_KAHIP=ON; requesting it elsewhere fails with an error
 * naming that option), or "auto"/NULL/"" (kahip when built, else sfc). Every
 * piece keeps the input's cell-block structure 1:1 (empty blocks included,
 * unlike mio_split), so the cell maps index by input block and the pieces
 * recombine into the input. point_sets/cell_sets are not carried across the
 * C ABI.
 * @param nparts       number of pieces (>= 1); the result always has exactly
 *                     nparts pieces, possibly with empty meshes.
 * @param method       "sfc", "kahip", "auto" (NULL/"" = "auto").
 * @param imbalance    kahip only: allowed imbalance fraction in (0, 1)
 *                     (0.03 = 3%).
 * @param mode         kahip only: "fast", "eco", "strong" (NULL/"" = "eco").
 * @param seed         kahip only: random seed (deterministic per seed).
 * @param record_ids   nonzero to attach Int64 partition:original_point_id
 *                     point_data and partition:original_cell_id cell_data
 *                     (original input indices) to every piece.
 * @param ghost_layers grow each piece by this many shared-node BFS layers of
 *        other parts' cells (a halo), tagged with an Int64 `partition:ghost`
 *        cell_data (0 = owned, L = reached at layer L). 0 keeps the pieces
 *        disjoint; negative fails the call.
 * @param weights_key  name of a scalar numeric cell_data array of per-cell
 *                     weights, or NULL/"" for the unweighted rule.
 * @return a result handle (free with mio_partition_result_free), or NULL on
 *         failure (see mio_last_error()).
 */
MIO_API mio_partition_result* mio_partition(const mio_mesh* mesh, int nparts, const char* method,
                                            double imbalance, const char* mode, int seed,
                                            int record_ids, int ghost_layers,
                                            const char* weights_key);

/**
 * mio_partition with the method-independent connectivity post-pass (roadmap
 * 9.7.3): nonzero `connected_parts` reassigns every facet-disconnected
 * fragment but the largest of each part to its best-connected neighbour, so
 * each non-empty part is one facet-connected piece. `method` also names any
 * registered graph partitioner ("metis", "scotch" when built in;
 * mio_graph_partitioner_names()).
 */
MIO_API mio_partition_result* mio_partition_ex(const mio_mesh* mesh, int nparts, const char* method,
                                               double imbalance, const char* mode, int seed,
                                               int record_ids, int ghost_layers,
                                               const char* weights_key, int connected_parts);

/**
 * The names of every registered graph partitioner, sorted and separated by
 * '\n', under the string-getter protocol (header rule 5); -1 on error.
 */
MIO_API int64_t mio_graph_partitioner_names(char* buf, int64_t buflen);

/** Number of pieces in a partition result (== nparts), or -1 on error. */
MIO_API int64_t mio_partition_result_num_pieces(const mio_partition_result* result);

/** The part id of piece `index` (== index, in [0, nparts)), or -1 on error. */
MIO_API int mio_partition_result_part_id(const mio_partition_result* result, int64_t index);

/**
 * Borrow piece `index`'s mesh. Owned by the result: valid until
 * mio_partition_result_free(result); do NOT pass it to mio_mesh_free().
 * @return the piece mesh, or NULL on error.
 */
MIO_API const mio_mesh* mio_partition_result_mesh(const mio_partition_result* result,
                                                  int64_t index);

/**
 * Transfer ownership of piece `index`'s mesh out of the result.
 * @return a new owning mesh handle (free with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_partition_result_take_mesh(mio_partition_result* result, int64_t index);

/**
 * Zero-copy borrow of piece `index`'s point map (int64, shape
 * (num_points_in,), input point index -> piece point index, -1 where the point
 * is not in the piece). The pointer is valid until the result is freed. Any
 * out-param may be NULL.
 * @param result a partition result.
 * @param index  piece index in [0, mio_partition_result_num_pieces).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the input point count.
 */
MIO_API mio_status mio_partition_result_point_map(const mio_partition_result* result, int64_t index,
                                                  const void** data, mio_dtype* dtype, int64_t* n);

/** Number of per-block cell maps in each piece (== the input's cell-block
 *  count), or -1 on error. */
MIO_API int64_t mio_partition_result_num_cell_maps(const mio_partition_result* result);

/**
 * Zero-copy borrow of piece `index`'s cell map for input block `block` (int64,
 * shape (num_cells_in_block,), input cell -> piece cell index within that
 * block, -1 where the cell is not in the piece). Any out-param may be NULL.
 * @param result a partition result.
 * @param index  piece index in [0, mio_partition_result_num_pieces).
 * @param block  cell-block index in [0, mio_partition_result_num_cell_maps).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's input cell count.
 */
MIO_API mio_status mio_partition_result_cell_map(const mio_partition_result* result, int64_t index,
                                                 int64_t block, const void** data, mio_dtype* dtype,
                                                 int64_t* n);

/** Free a partition result (and every piece mesh it still owns). */
MIO_API void mio_partition_result_free(mio_partition_result* result);

/**
 * Compute the per-cell part assignment only, without building the pieces.
 * Fills a caller-allocated flat buffer in block-major global cell order (the
 * mesh's blocks concatenated in order — recover the block alignment from the
 * mesh's own per-block cell counts). Parameters as mio_partition (record_ids /
 * ghost_layers do not apply).
 * @param labels      caller buffer of labels_size int64 entries; receives
 *                    values in [0, nparts).
 * @param labels_size must equal the mesh's total cell count.
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_partition_labels(const mio_mesh* mesh, int nparts, const char* method,
                                        double imbalance, const char* mode, int seed,
                                        const char* weights_key, int64_t* labels,
                                        int64_t labels_size);

/** Geometric statistics of a mesh (see mio_stats). Per-cell-type counts are not
 *  carried across the C ABI (use mio_num_cell_blocks / mio_cell_block_type). */
typedef struct mio_stats_report {
    int64_t num_points;     /**< number of points */
    int64_t num_cells;      /**< total number of cells */
    double bbox_min[3];     /**< bounding-box lower corner */
    double bbox_max[3];     /**< bounding-box upper corner */
    double extent[3];       /**< bounding-box extent (max - min) */
    double centroid[3];     /**< mean of the point coordinates */
    double total_area;      /**< area of 2D cells + boundary of 3D cells */
    double signed_volume;   /**< sum of signed volumes of 3D cells */
    double unsigned_volume; /**< sum of |volume| of 3D cells */
    int64_t num_inverted;   /**< 3D cells with negative signed volume */
} mio_stats_report;

/**
 * Compute geometric statistics of a mesh (read-only).
 * @param mesh input mesh.
 * @param out  receives the statistics (must be non-NULL).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_stats(const mio_mesh* mesh, mio_stats_report* out);

/* ------------------------------------------------------------------------- */
/* Regular grids and signed distance                                         */
/*                                                                           */
/* mio_grid builds a regular hexahedron lattice from nothing -- the only      */
/* entry point here that takes no input mesh. mio_voxelize builds one around  */
/* a mesh and optionally keeps only the cells its surface passes through or   */
/* encloses. The rest measure distance to a triangle surface.                 */
/*                                                                           */
/* Everything comes back as an ordinary mio_mesh with one hexahedron block,   */
/* so every writer, every operation and every getter already works on it.     */
/* ------------------------------------------------------------------------- */

/** Which cells mio_voxelize keeps. */
typedef enum mio_voxel_fill {
    MIO_VOXEL_ALL = 0,     /**< every cell of the bounding box */
    MIO_VOXEL_SURFACE = 1, /**< only cells a surface triangle passes through */
    MIO_VOXEL_INSIDE = 2   /**< only cells whose centre is inside the surface */
} mio_voxel_fill;

/** How a signed distance decides which side of the surface a point is on. */
typedef enum mio_sdf_sign {
    MIO_SDF_UNSIGNED = 0,      /**< no sign; the only mode valid on an open sheet */
    MIO_SDF_PSEUDONORMAL = 1,  /**< angle-weighted pseudonormal of the nearest feature */
    MIO_SDF_WINDING_NUMBER = 2 /**< generalized winding number; O(triangles) per query */
} mio_sdf_sign;

/** How incident faces are weighted when building a vertex pseudonormal. */
typedef enum mio_sdf_weight {
    MIO_SDF_WEIGHT_ANGLE = 0, /**< the geometrically correct choice */
    MIO_SDF_WEIGHT_AREA = 1   /**< free of acos, and therefore bit-reproducible */
} mio_sdf_weight;

/** Where a distance is evaluated on a mesh. */
typedef enum mio_sdf_location {
    MIO_SDF_CORNER = 0, /**< at the points, as point_data */
    MIO_SDF_CENTER = 1  /**< at the cell centroids, as cell_data */
} mio_sdf_location;

/** What to do when the surface turns out not to be watertight. */
typedef enum mio_sdf_watertight_check {
    MIO_SDF_WATERTIGHT_OFF = 0,  /**< do not look */
    MIO_SDF_WATERTIGHT_WARN = 1, /**< log the counts and carry on */
    MIO_SDF_WATERTIGHT_ERROR = 2 /**< fail, naming the counts */
} mio_sdf_watertight_check;

/**
 * What is wrong with a surface, in numbers rather than a bare flag.
 *
 * The four counts are reported separately because they need different fixes:
 * "12 boundary edges" is actionable, "not watertight" is not.
 *
 * ABI NOTE: as with every struct here, new fields may only be appended,
 * replacing `reserved` capacity.
 */
typedef struct mio_surface_quality {
    int64_t boundary_edges;       /**< edges used by exactly one triangle */
    int64_t non_manifold_edges;   /**< edges used by three or more */
    int64_t inconsistent_pairs;   /**< two triangles winding an edge the same way */
    int64_t degenerate_triangles; /**< zero-area triangles */
    int32_t watertight;           /**< nonzero when all four counts are zero */
    int32_t reserved_pad;         /**< must be zero; keeps the int64 tail aligned */
    int64_t reserved[4];          /**< must be zero; room for additive growth */
} mio_surface_quality;

/**
 * Options for the distance entry points.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_sdf_opts_init() rather than by hand, so fields added later default
 * sensibly in code compiled against an older header.
 */
typedef struct mio_sdf_opts {
    /** Restrict the surface to a named cell region; NULL/"" is all of it. */
    const char* surface_region;
    /** Clamp distances beyond this and mark them in sdf:band; <= 0 is the full field. */
    double band;
    /**
     * Ignored since ABI 40: the bucket size of the search grid that a
     * bounding-volume hierarchy replaced. Kept for layout and source
     * compatibility; no value changes the answer.
     */
    double grid_cell_size;
    /** Refuse a winding-number query whose n_queries * n_triangles exceeds this. */
    double max_winding_work;
    int32_t sign;                /**< a mio_sdf_sign */
    int32_t weight;              /**< a mio_sdf_weight */
    int32_t location;            /**< a mio_sdf_location */
    int32_t watertight_check;    /**< a mio_sdf_watertight_check */
    int32_t record_closest_cell; /**< nonzero to attach sdf:closest_cell */
    int32_t record_inside;       /**< nonzero to attach sdf:inside */
    int64_t reserved[6];         /**< must be zero; room for additive growth */
} mio_sdf_opts;

/** Zero-initialize distance options (every field its default). */
MIO_API void mio_sdf_opts_init(mio_sdf_opts* opts);

/**
 * Options for mio_voxelize.
 *
 * ABI NOTE: the same append-only discipline as mio_sdf_opts. Always
 * zero-initialize through mio_voxel_opts_init().
 *
 * Exactly ONE of `resolution` and `cell_size` must be given; giving neither or
 * both is an error rather than a precedence rule, because the cost of the
 * choice is cubic in it.
 */
typedef struct mio_voxel_opts {
    /** Cell counts (three entries), or NULL when sizing by cell_size. */
    const int64_t* resolution;
    /** Explicit bounds {xlo, ylo, zlo, xhi, yhi, zhi}, or NULL for the mesh's own. */
    const double* bounds;
    /** Cubic cell size, or <= 0 when sizing by resolution. */
    double cell_size;
    /** Grow the box by this on every side, in world units. */
    double padding;
    /** Grow the box by this fraction of its diagonal on every side. */
    double padding_relative;
    /** Refuse above this many cells; 0 or less lifts the limit. */
    int64_t max_cells;
    int32_t fill;             /**< a mio_voxel_fill */
    int32_t attach_occupancy; /**< nonzero to attach voxel:occupancy */
    int32_t sign;             /**< a mio_sdf_sign, used by MIO_VOXEL_INSIDE */
    int32_t watertight_check; /**< a mio_sdf_watertight_check */
    int32_t plane;            /**< a mio_planar_plane (2-D skins; ignored in 3-D) */
    int32_t reserved32;       /**< must be zero */
    int64_t reserved[5];      /**< must be zero; room for additive growth */
} mio_voxel_opts;

/** Zero-initialize voxelization options (every field its default). */
MIO_API void mio_voxel_opts_init(mio_voxel_opts* opts);

/**
 * Build a regular hexahedron lattice from nothing.
 *
 * Points run x fastest, then y, then z; each cell's eight nodes are in the
 * meshio/VTK hexahedron winding, so every cell of a positively spaced lattice
 * has unit scaled Jacobian.
 *
 * @param dims      cell counts (three entries); a zero on any axis gives an
 *                  empty mesh, which is a legal request rather than an error.
 * @param origin    the lo corner (three entries), or NULL for the origin.
 * @param spacing   cell size per axis (three entries), or NULL for unit cells.
 * @param max_cells refuse above this many cells; 0 or less lifts the limit.
 * @return the lattice (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_grid(const int64_t dims[3], const double origin[3], const double spacing[3],
                           int64_t max_cells);

/* ------------------------------------------------------------------------- */
/* Parametric generators                                                     */
/*                                                                           */
/* mio_rectangle, mio_box, mio_disk, mio_uv_sphere, mio_icosa_sphere and      */
/* mio_cylinder build a shape from parameters, like mio_grid, and the planar  */
/* domains mio_reference_triangle, mio_ngon, mio_annulus, mio_lshape,         */
/* mio_plate_with_hole and mio_honeycomb do the same at z = origin[2];       */
/* mio_reference_cells builds one cell of each type in reference coordinates. */
/* They share one options struct; each shape reads the fields its name        */
/* suggests and ignores the rest. Boundaries come back as named side regions  */
/* (xmin..zmax on a box, rim on a disk, side/top/bottom on a cylinder,        */
/* inner/outer on an annulus, hole on a plate) and order 2 places the         */
/* mid-edge nodes on the exact geometry. See doc/primitives.md for the point  */
/* and cell order of every shape.                                             */
/* ------------------------------------------------------------------------- */

/** Which cell type a generator builds (MIO_GEN_DEFAULT is the shape's own default). */
typedef enum mio_gen_cell {
    MIO_GEN_DEFAULT = 0,    /**< the shape's default */
    MIO_GEN_QUAD = 1,       /**< quad (rectangle, disk) or the quad body of a uv_sphere */
    MIO_GEN_TRIANGLE = 2,   /**< triangle (rectangle, disk, uv_sphere) */
    MIO_GEN_HEXAHEDRON = 3, /**< hexahedron (box, cylinder) */
    MIO_GEN_TETRA = 4,      /**< tetra: six Kuhn tetrahedra per box cell */
    MIO_GEN_WEDGE = 5       /**< wedge (box, cylinder) */
} mio_gen_cell;

/** How mio_rectangle splits a quad into triangles (MIO_GEN_TRIANGLE only). */
typedef enum mio_gen_split {
    MIO_GEN_SPLIT_ZIGZAG = 0, /**< alternating diagonals (the default) */
    MIO_GEN_SPLIT_UP = 1,     /**< the diagonal from the lo corner */
    MIO_GEN_SPLIT_DOWN = 2,   /**< the other diagonal */
    MIO_GEN_SPLIT_CENTER = 3  /**< four triangles around a cell-centre node */
} mio_gen_split;

/**
 * Options for the parametric generators.
 *
 * ABI NOTE: append-only, with a zeroed reserved tail. Always initialize
 * through mio_gen_opts_init().
 *
 * Which fields each shape reads:
 *  - mio_rectangle:   counts[0..1] (nx, ny), size[0..1], origin (lo corner);
 *                     cell_type QUAD or TRIANGLE; split.
 *  - mio_box:         counts[0..2], size[0..2], origin (lo corner); cell_type
 *                     HEXAHEDRON, TETRA or WEDGE.
 *  - mio_disk:        radius, counts[0] (n), origin (centre); cell_type QUAD or
 *                     TRIANGLE.
 *  - mio_uv_sphere:   radius, counts[0..1] (nu, nv), origin (centre); cell_type
 *                     TRIANGLE or QUAD.
 *  - mio_icosa_sphere: radius, counts[0] (subdivisions), origin (centre).
 *  - mio_cylinder:    radius, height, counts[0..1] (nxy, nz), origin (centre);
 *                     cell_type HEXAHEDRON or WEDGE.
 *  - mio_reference_triangle: counts[0] (n), size[0..1] (legs), origin (the
 *                     right-angle corner).
 *  - mio_ngon:        counts[0..1] (sides, rings), radius (circumradius),
 *                     origin (centre).
 *  - mio_annulus:     radius (OUTER radius), radius2 (inner radius), counts[0..1]
 *                     (ntheta, nr), angle, origin (centre); cell_type QUAD or
 *                     TRIANGLE.
 *  - mio_lshape:      counts[0] (n), size[0] (side of the bounding square),
 *                     origin (its centre); cell_type QUAD or TRIANGLE.
 *  - mio_plate_with_hole: radius (hole radius), size[0] (plate side; the hole
 *                     must be smaller than half of it, so the init defaults of 1
 *                     must be changed), counts[0..1] (nt, nr), origin (hole
 *                     centre); cell_type QUAD or TRIANGLE.
 *  - mio_honeycomb:   counts[0..1] (nx, ny), size[0] (edge length), origin (lower-
 *                     left corner of the bounding box); order must be 1.
 *  - mio_line:        counts[0] (n), origin (start), size[0..2] (the END point).
 *  - mio_circle:      radius, counts[0] (n), origin (centre).
 *  - mio_helix:       radius, height (pitch: rise per turn), angle (total sweep
 *                     in radians: turns * 2 pi; 0 means two turns), counts[0]
 *                     (n), origin (axis point level with the first node).
 *  - mio_sphere_points: counts[0] (n), radius, origin (centre); order must be 1.
 *  - mio_box_points:  counts[0] (n), size[0..2], origin (lo corner), seed;
 *                     order must be 1.
 *  - mio_tetra_sphere, mio_octa_sphere: radius, counts[0] (subdivisions),
 *                     origin (centre).
 *  - mio_cube_sphere: radius, counts[0] (n), origin; cell_type QUAD or TRIANGLE.
 *  - mio_geo_sphere:  radius, counts[0] (frequency n), origin.
 *  - mio_torus:       radius (major), radius2 (minor; 0 means 0.25), counts[0..1]
 *                     (nu, nv), origin; cell_type QUAD or TRIANGLE.
 *  - mio_moebius:     radius (centre line), radius2 (WIDTH; 0 means 0.5),
 *                     counts[0..1] (nu, nv), num_twists, origin; cell_type QUAD
 *                     or TRIANGLE.
 *  - mio_tube, mio_cone: radius, height, counts[0..1] (ntheta, nz), origin;
 *                     cell_type QUAD or TRIANGLE.
 *  - mio_capsule:     radius, height (cylinder length), counts[0..2] (ntheta,
 *                     nz, ncap), origin; cell_type QUAD or TRIANGLE.
 *  - mio_box_surface: counts[0..2], size[0..2], origin (lo corner); cell_type
 *                     QUAD or TRIANGLE.
 *  - mio_platonic:    counts[0] (the FACE COUNT: 4 tetrahedron, 6 cube, 8
 *                     octahedron, 12 dodecahedron, 20 icosahedron), radius
 *                     (circumradius), origin; order must be 1.
 *  - mio_ball:        radius, counts[0] (n), origin; cell_type HEXAHEDRON or
 *                     TETRA.
 *  - mio_spherical_shell: radius (OUTER), radius2 (inner; 0 means 0.5),
 *                     counts[0..1] (n, nr), ratio, origin.
 *  - mio_pipe:        radius (OUTER), radius2 (inner; 0 means 0.5), height,
 *                     counts[0..2] (ntheta, nr, nz), ratio, origin.
 *  - mio_fichera:     counts[0] (n), size[0] (side of the bounding cube), origin
 *                     (its centre); cell_type HEXAHEDRON or TETRA.
 *  - mio_solid_torus: radius (major), radius2 (minor; 0 means 0.25), counts[0..1]
 *                     (n, nu), origin.
 * Every shape reads order (1 to 10: 2 quadratic, 3 and up the VTK Lagrange
 * family), complete (with order 2, quad9 / hexahedron27 / wedge18 instead of
 * the serendipity types) and max_cells.
 *
 * radius2 and angle were carved out of the reserved tail, so a struct filled by
 * an older caller (both zero) reads as "use the default": radius2 = 0.5 and
 * angle = 2 pi. num_twists, complete, ratio and seed came the same way: a zero
 * ratio means 1 (a uniform wall); num_twists and seed take zero as given.
 */
typedef struct mio_gen_opts {
    int64_t counts[3];   /**< cell or division counts; see the table above */
    double size[3];      /**< side lengths of a rectangle or box */
    double origin[3];    /**< lo corner of a rectangle or box, centre of the round shapes */
    double radius;       /**< radius of a disk, sphere or cylinder */
    double height;       /**< height of a cylinder */
    int64_t max_cells;   /**< refuse above this many cells; 0 or less lifts the limit */
    int32_t cell_type;   /**< a mio_gen_cell */
    int32_t split;       /**< a mio_gen_split */
    int32_t order;       /**< 1 (or 0) for linear cells, 2 for quadratic ones */
    int32_t pad;         /**< must be zero */
    double radius2;      /**< inner radius of an annulus; 0 means 0.5 */
    double angle;        /**< opening angle of an annulus in radians; 0 means 2 pi */
    int32_t num_twists;  /**< half-twists of a Moebius band */
    int32_t complete;    /**< nonzero: full-Lagrange order 2 */
    double ratio;        /**< wall grading of a shell or pipe; 0 means 1 */
    uint64_t seed;       /**< splitmix64 seed of mio_box_points */
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_gen_opts;

/**
 * Zero-initialize generator options: counts 8, unit size and radius, order 1,
 * annulus inner radius 0.5 and opening angle 2 pi, one half-twist, ratio 1.
 */
MIO_API void mio_gen_opts_init(mio_gen_opts* opts);

/** A regular 2-D grid of quads or triangles at z = origin[2]. @p opts NULL means defaults. */
MIO_API mio_mesh* mio_rectangle(const mio_gen_opts* opts);
/** A regular 3-D grid of hexahedra, tetrahedra or wedges. @p opts NULL means defaults. */
MIO_API mio_mesh* mio_box(const mio_gen_opts* opts);
/** A disk of quads (squircle map) or triangles (hexagonal rings). */
MIO_API mio_mesh* mio_disk(const mio_gen_opts* opts);
/** A latitude / longitude sphere surface, oriented outward. */
MIO_API mio_mesh* mio_uv_sphere(const mio_gen_opts* opts);
/** An icosahedron-based sphere surface, 20 * 4^subdivisions triangles. */
MIO_API mio_mesh* mio_icosa_sphere(const mio_gen_opts* opts);
/** A solid cylinder along z. */
MIO_API mio_mesh* mio_cylinder(const mio_gen_opts* opts);
/** The reference triangle, scaled and refined into n * n triangles. */
MIO_API mio_mesh* mio_reference_triangle(const mio_gen_opts* opts);
/** A regular polygon fanned from its centre, or refined into rings. */
MIO_API mio_mesh* mio_ngon(const mio_gen_opts* opts);
/** An annulus or a sector of one, with the seam pair of a sector kept apart. */
MIO_API mio_mesh* mio_annulus(const mio_gen_opts* opts);
/** The square minus its fourth quadrant, the re-entrant corner at the centre. */
MIO_API mio_mesh* mio_lshape(const mio_gen_opts* opts);
/** A square plate around a circular hole, in four quad blocks. */
MIO_API mio_mesh* mio_plate_with_hole(const mio_gen_opts* opts);
/** A tiling of pointy-top hexagons as one ragged polygon block. */
MIO_API mio_mesh* mio_honeycomb(const mio_gen_opts* opts);
/** A straight segment of counts[0] line cells; point regions start and end. */
MIO_API mio_mesh* mio_line(const mio_gen_opts* opts);
/** A closed polyline on a circle in the z = origin[2] plane. */
MIO_API mio_mesh* mio_circle(const mio_gen_opts* opts);
/** A helix around the z axis; point regions start and end. */
MIO_API mio_mesh* mio_helix(const mio_gen_opts* opts);
/** Points on a sphere on a Fibonacci lattice, as vertex cells. */
MIO_API mio_mesh* mio_sphere_points(const mio_gen_opts* opts);
/** Points drawn uniformly in a box from splitmix64(seed), as vertex cells. */
MIO_API mio_mesh* mio_box_points(const mio_gen_opts* opts);
/** A sphere surface from a subdivided tetrahedron. */
MIO_API mio_mesh* mio_tetra_sphere(const mio_gen_opts* opts);
/** A sphere surface from a subdivided octahedron. */
MIO_API mio_mesh* mio_octa_sphere(const mio_gen_opts* opts);
/** A sphere surface from a cube's six gridded faces. */
MIO_API mio_mesh* mio_cube_sphere(const mio_gen_opts* opts);
/** A geodesic sphere of frequency counts[0]. */
MIO_API mio_mesh* mio_geo_sphere(const mio_gen_opts* opts);
/** A torus around the z axis. */
MIO_API mio_mesh* mio_torus(const mio_gen_opts* opts);
/** A Moebius band; side region boundary. */
MIO_API mio_mesh* mio_moebius(const mio_gen_opts* opts);
/** An open cylinder surface; side regions bottom and top. */
MIO_API mio_mesh* mio_tube(const mio_gen_opts* opts);
/** A closed cone surface; cell regions side and base. */
MIO_API mio_mesh* mio_cone(const mio_gen_opts* opts);
/** A capsule: a cylinder closed by two hemispheres. */
MIO_API mio_mesh* mio_capsule(const mio_gen_opts* opts);
/** The boundary of a box; cell regions xmin ... zmax. */
MIO_API mio_mesh* mio_box_surface(const mio_gen_opts* opts);
/** A platonic solid's surface, one cell per face (counts[0] faces). */
MIO_API mio_mesh* mio_platonic(const mio_gen_opts* opts);
/** A ball by the seven-block butterfly; side region surface. */
MIO_API mio_mesh* mio_ball(const mio_gen_opts* opts);
/** A thick spherical shell of hexahedra; side regions inner and outer. */
MIO_API mio_mesh* mio_spherical_shell(const mio_gen_opts* opts);
/** A thick-walled pipe of hexahedra; side regions inner, outer, bottom, top. */
MIO_API mio_mesh* mio_pipe(const mio_gen_opts* opts);
/** The Fichera corner; side regions xmin ... zmax, notch_x, notch_y, notch_z. */
MIO_API mio_mesh* mio_fichera(const mio_gen_opts* opts);
/** A solid torus of hexahedra; side region surface. */
MIO_API mio_mesh* mio_solid_torus(const mio_gen_opts* opts);
/**
 * One cell of each requested type in reference coordinates, side by side.
 *
 * @param types comma-separated meshio type names (for example
 *              "tetra,hexahedron20,polyhedron"), or NULL or "" for every
 *              supported type.
 * @param pairs nonzero for two cells sharing a facet instead of one (linear
 *              types only).
 */
MIO_API mio_mesh* mio_reference_cells(const char* types, int32_t pairs);

/**
 * Build a regular grid around a mesh and keep the cells its fill rule selects.
 *
 * @param mesh          the mesh to voxelize; used for its bounding box, and for
 *                      its surface when the fill is not MIO_VOXEL_ALL.
 * @param opts          options; NULL is an error, since a resolution or cell
 *                      size must be given.
 * @param dims_out      receives the cell counts (three entries), or NULL.
 * @param origin_out    receives the lattice lo corner (three entries), or NULL.
 * @param spacing_out   receives the cell size per axis (three entries), or NULL.
 * @param num_occupied  receives how many cells the fill kept, or NULL.
 * @return the grid (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_voxelize(const mio_mesh* mesh, const mio_voxel_opts* opts,
                               int64_t dims_out[3], double origin_out[3], double spacing_out[3],
                               int64_t* num_occupied);

/** How strictly neighbouring octree leaves must agree in size. */
typedef enum mio_octree_balance {
    MIO_OCTREE_BALANCE_NONE = 0, /**< no balancing */
    MIO_OCTREE_BALANCE_FACE = 1, /**< 2:1 across faces (edges in 2-D) */
    MIO_OCTREE_BALANCE_FULL = 2  /**< 2:1 across faces, edges and corners */
} mio_octree_balance;

/** What the octree looks like where a fine leaf meets a coarse one. */
typedef enum mio_octree_transition {
    MIO_OCTREE_HANGING = 0,   /**< plain cells with hanging nodes (octree:hanging) */
    MIO_OCTREE_POLYHEDRA = 1, /**< conforming split-hex polyhedra (polygons in 2-D) */
    MIO_OCTREE_TEMPLATES = 2  /**< conforming hexahedra, pyramids and tetrahedra */
} mio_octree_transition;

/** The plane of a 2-D skin. */
typedef enum mio_planar_plane {
    MIO_PLANE_AUTO = 0, /**< the axis with zero extent, else z */
    MIO_PLANE_XY = 1,
    MIO_PLANE_XZ = 2,
    MIO_PLANE_YZ = 3
} mio_planar_plane;

/**
 * Options for mio_octree.
 *
 * ABI NOTE: the same append-only discipline as mio_voxel_opts. Always
 * zero-initialize through mio_octree_opts_init().
 */
typedef struct mio_octree_opts {
    /** Root cells per axis (three entries), or NULL for a single root cell. */
    const int64_t* root_cells;
    /** Explicit bounds {xlo, ylo, zlo, xhi, yhi, zhi}, or NULL for the skin's own. */
    const double* bounds;
    /** Grow the box by this on every side, in world units. */
    double padding;
    /** Grow the box by this fraction of its diagonal on every side. */
    double padding_relative;
    /** Refine further within this distance of the skin; 0 for only where it cuts. */
    double sample_distance;
    /** Every leaf is split down to at least this level. */
    int64_t min_level;
    /** No leaf is split beyond this level (at most 20). */
    int64_t max_level;
    /** 2 for a planar skin (quadtree), 3 for a surface, 0 to decide from the cells. */
    int64_t dimension;
    /** Refuse above this many leaves; 0 or less lifts the limit. */
    int64_t max_cells;
    int32_t balance;          /**< a mio_octree_balance */
    int32_t fill;             /**< a mio_voxel_fill */
    int32_t attach_distance;  /**< nonzero to attach sdf:distance at leaf centres */
    int32_t even_odd;         /**< nonzero: the 2-D even-odd rule instead of winding */
    int32_t sign;             /**< a mio_sdf_sign, used by MIO_VOXEL_INSIDE in 3-D */
    int32_t watertight_check; /**< a mio_sdf_watertight_check */
    /** Name of a point_data array of target edge lengths, or NULL. */
    const char* size_array;
    /** Refine to max_level where |mean curvature| exceeds this (3-D); 0 disables. */
    double curvature_threshold;
    /** Refine to max_level along edges sharper than this many degrees (3-D); 0 disables. */
    double feature_angle;
    /** Cut leaves are split down to this level; negative means max_level. */
    int64_t surface_level;
    int32_t transition;  /**< a mio_octree_transition */
    int32_t snap;        /**< nonzero to move the outer nodes onto the skin */
    int32_t plane;       /**< a mio_planar_plane (2-D skins) */
    int32_t reserved32;  /**< must be zero */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_octree_opts;

/** What mio_octree reports about the tree it built. */
typedef struct mio_octree_report {
    int64_t dimension;    /**< 2 (quadtree) or 3 (octree) */
    int64_t num_leaves;   /**< leaves kept */
    int64_t num_hanging;  /**< hanging nodes in the output */
    int64_t finest_level; /**< deepest level present */
    double origin[3];     /**< lo corner of the root lattice */
    double root_size;     /**< edge length of a root cell */
    int64_t num_snapped;  /**< outer nodes moved onto the skin */
    int64_t num_refused;  /**< outer nodes left in place to keep a leaf valid */
    int64_t reserved[2];  /**< zeroed */
} mio_octree_report;

/** Zero-initialize octree options (every field its default). */
MIO_API void mio_octree_opts_init(mio_octree_opts* opts);

/**
 * Build an octree (quadtree for a planar `line` skin) around a mesh: leaves are
 * fine only where the skin is. The result is an ordinary mesh of hexahedra
 * (quads) in Morton order with `octree:level` and `octree:cut` cell data and
 * `octree:hanging` point data.
 *
 * @param mesh   the skin.
 * @param opts   options, or NULL for the defaults.
 * @param report receives the tree's summary, or NULL.
 * @return the leaves (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_octree(const mio_mesh* mesh, const mio_octree_opts* opts,
                             mio_octree_report* report);

/** What mio_octree_mesh produces. */
typedef enum mio_octree_mesh_output {
    MIO_OCTREE_MESH_CASTELLATED = 0, /**< the inside leaves as hexahedra, surrogate-boundary tags */
    MIO_OCTREE_MESH_TET = 1,         /**< conforming graded tetrahedra fitted to the skin */
    MIO_OCTREE_MESH_HEX = 2          /**< all-hexahedra by the octree dual */
} mio_octree_mesh_output;

/** How a tetrahedral mio_octree_mesh output conforms to the skin. */
typedef enum mio_octree_mesh_conformity {
    MIO_OCTREE_MESH_STUFFING = 0, /**< isosurface stuffing */
    MIO_OCTREE_MESH_CLEAVING = 1  /**< one interface per winding level (nested shells) */
} mio_octree_mesh_conformity;

/** How mio_octree_mesh's size field may vary along the skin. */
typedef enum mio_octree_mesh_skin_grading {
    MIO_OCTREE_MESH_GRADED = 0, /**< graded along the skin; the actual angles are reported */
    MIO_OCTREE_MESH_UNIFORM = 1 /**< one level along the skin: the 10.7-164.8 degree bound */
} mio_octree_mesh_skin_grading;

/** How a hexahedral mio_octree_mesh output grades. */
typedef enum mio_octree_mesh_hex_grading {
    MIO_OCTREE_MESH_HEX_UNIFORM = 0, /**< one grid at the skin's size */
    MIO_OCTREE_MESH_HEX_GRADED = 1   /**< the octree's grading, through dual transition schemes */
} mio_octree_mesh_hex_grading;

/** Which neighbours of a leaf graded hexahedra keep within one level. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_octree_mesh_hex_balance {
    MIO_OCTREE_MESH_BALANCE_STRONG = 0, /**< across faces, edges and corners */
    MIO_OCTREE_MESH_BALANCE_WEAK = 1    /**< across faces alone, which refines a little less */
} mio_octree_mesh_hex_balance;

/** Which leaves a castellated mio_octree_mesh output keeps. */
typedef enum mio_octree_mesh_fill {
    MIO_OCTREE_MESH_FILL_ALL = 0,    /**< every leaf */
    MIO_OCTREE_MESH_FILL_INSIDE = 1, /**< the leaves whose centre is inside */
    MIO_OCTREE_MESH_FILL_COVER = 2   /**< the inside leaves and every leaf the skin cuts */
} mio_octree_mesh_fill;

/**
 * Options for mio_octree_mesh; see doc/octree_mesh.md for every field.
 *
 * ABI NOTE: the same append-only discipline as mio_octree_opts. Always
 * initialize through mio_octree_mesh_opts_init(), which sets the defaults
 * (several are not zero).
 */
struct mio_adapt_volume_opts;

typedef struct mio_octree_mesh_opts {
    /** Explicit bounds {xlo, ylo, zlo, xhi, yhi, zhi}, or NULL for the padded skin box. */
    const double* bounds;
    /** Name of a point_data array of target sizes on the skin, or NULL. */
    const char* size_array;
    /** Mesh only this region of the skin, or NULL for all of it. */
    const char* surface_region;
    double min_size;              /**< smallest leaf edge; 0: max_size / 32 */
    double max_size;              /**< largest leaf edge; 0: an eighth of the skin's diagonal */
    double padding;               /**< grow the box by this on every side */
    double padding_relative;      /**< ... and by this fraction of its diagonal (0.1) */
    double curvature_angle;       /**< degrees a leaf edge may subtend on the skin (15; 0 off) */
    double feature_angle;         /**< sharper edges are features, in degrees (30) */
    double corner_angle;          /**< a feature turning by more is a corner, in degrees (30) */
    double feature_size;          /**< size along features; 0: min_size */
    double gap_cells;             /**< leaves across a thin gap (2; 0 off) */
    double surface_size;          /**< the skin size under uniform grading; 0: the field's */
    double winding_threshold;     /**< inside where the winding number exceeds this (0.5) */
    double winding_beta;          /**< fast winding number accuracy (2); 0 sums every triangle */
    double alpha_long;            /**< stuffing threshold on long lattice edges (0.24799) */
    double alpha_short;           /**< stuffing threshold on short lattice edges (0.40173) */
    int64_t max_level;            /**< cap on the tree depth; -1 from the sizes */
    int64_t grading_layers;       /**< rings kept at a cut leaf's level (1) */
    int64_t fit_iterations;       /**< optimisation rounds (5); 0 disables them */
    int64_t untangle_iterations;  /**< hexahedral output: untangling iterations (50) */
    int64_t max_cells;            /**< refuse an octree with more leaves (20000000) */
    int64_t max_tets;             /**< refuse an output with more cells (100000000) */
    int32_t output;               /**< a mio_octree_mesh_output (MIO_OCTREE_MESH_TET) */
    int32_t conformity;           /**< a mio_octree_mesh_conformity (tet and hex) */
    int32_t skin_grading;         /**< a mio_octree_mesh_skin_grading */
    int32_t fill;                 /**< a mio_octree_mesh_fill (castellated; INSIDE) */
    int32_t gap_outside;          /**< nonzero: the gap term also resolves gaps between parts */
    int32_t preserve_features;    /**< nonzero (default): snap the boundary to features */
    int32_t dihedral_floor_guard; /**< nonzero (default): optimisation never worsens the angles */
    int32_t keep_outside;         /**< nonzero: also mesh the outside (tetrahedral) */
    int32_t attach_distance;      /**< nonzero (default): attach sdf:distance */
    int32_t attach_quality;       /**< nonzero: attach the quality:* cell data */
    int32_t pillow;               /**< nonzero (default): hexahedral output's boundary layer */
    int32_t hex_grading;          /**< a mio_octree_mesh_hex_grading (hexahedral; UNIFORM) */
    /** The volume fix of the tetrahedral output (the struct grew from 264 to 304 bytes with it). */
    double
        zero_volume_factor; /**< degenerate under this fraction of the longest edge cubed (1e-6) */
    double cap_flatness; /**< a flat tetrahedron is a cap under this height over its face (0.01) */
    double crossing_margin; /**< a sliver's edges cross this far inside both, in [0, 0.5) (0.01) */
    double crossing_gap;    /**< ... and come this close, relative to the shorter one (0.05) */
    int32_t volume_fix;     /**< nonzero (default): run the volume fix */
    /** Nonzero: remesh the tetrahedral output with adapt_volume (ABI 45; off by default). */
    int32_t post_adapt;
    /** Its options (borrowed); NULL takes mio_adapt_volume_opts_init()'s defaults. */
    const struct mio_adapt_volume_opts* adapt;
    /** Hexahedral output: other grids to try while a corner's scaled Jacobian is
     *  below 0.2 (init: 4; 0 tries none; was reserved, new in v23.0.0). */
    int32_t hex_retries;
    int32_t hex_balance; /**< graded hexahedra: a mio_octree_mesh_hex_balance (STRONG) */
    int64_t reserved[2]; /**< must be zero; room for additive growth */
} mio_octree_mesh_opts;

/** What mio_octree_mesh reports; see doc/octree_mesh.md for every field. */
typedef struct mio_octree_mesh_report {
    int32_t output;            /**< the mio_octree_mesh_output produced */
    int32_t guarantee_applies; /**< nonzero: the 10.7-164.8 degree bound covers every tet */
    double origin[3];          /**< lo corner of the root lattice */
    double root_size;          /**< edge of a root cell */
    int64_t root_cells[3];     /**< root cells per axis */
    int64_t max_level;         /**< the finest level allowed */
    int64_t finest_level;      /**< the deepest level present */
    int64_t surface_level;     /**< the skin level under uniform grading, else -1 */
    double min_size;           /**< the resolved smallest leaf edge */
    double max_size;           /**< the resolved largest leaf edge */
    int64_t num_leaves;
    int64_t num_points;
    int64_t num_cells;
    int64_t num_hexahedra;
    int64_t num_tetrahedra;
    int64_t num_inside;
    int64_t num_boundary_cells;
    int64_t num_surrogate_faces;
    int64_t num_hanging;
    int64_t num_cut_points;
    int64_t num_warped;
    int64_t num_warp_refused;
    double min_dihedral; /**< degrees (tetrahedra) */
    double max_dihedral; /**< degrees (tetrahedra) */
    double min_scaled_jacobian;
    double hausdorff_to_skin; /**< -1 when not measured (castellated) */
    int64_t num_inverted;
    int64_t num_boundary_edges_open;
    int64_t num_non_manifold_boundary_edges;
    int64_t num_corners;
    int64_t num_corners_snapped;
    int64_t num_feature_chains;
    int64_t num_feature_chains_missed;
    int64_t num_feature_moves;
    int64_t num_optimized_moves;
    int64_t num_flips;
    int64_t num_winding_rechecks;
    int64_t num_warnings; /**< see mio_octree_mesh_warnings() */
    /** Winding numbers flooded in deep inside a closed skin, not evaluated
     *  (from the reserved tail; the struct is still 392 bytes). */
    int64_t num_winding_skipped;
    /** Notches between consecutive feature-chain nodes filled with tetrahedra,
     *  and left open (from the reserved tail; the struct is still 392 bytes). */
    int64_t num_gaps_filled;
    int64_t num_gaps_skipped;
    /** The volume fix of the tetrahedral output (440 bytes in all, 392 before
     *  it): degenerate tetrahedra removed by collapsing their nodes, inverted
     *  ones made positive by swapping two nodes, pairs of tetrahedra left
     *  overlapping, flat caps dropped, tetrahedra split to repair flat caps,
     *  flat slivers removed, and inverted tetrahedra untangled by moving a
     *  free node. */
    int64_t num_collapsed;
    int64_t num_reordered;
    int64_t num_overlaps;
    int64_t num_caps_removed;
    int64_t num_split;
    int64_t num_slivers;
    int64_t num_untangled;
    /** Hexahedral output: the meshes made after the first (hex_retries). */
    int64_t num_hex_retries;
    int64_t reserved[3]; /**< zeroed */
} mio_octree_mesh_report;

/** Initialize octree_mesh options to their defaults. */
MIO_API void mio_octree_mesh_opts_init(mio_octree_mesh_opts* opts);

/**
 * Mesh the inside of a skin on a balanced octree (doc/octree_mesh.md): conforming
 * graded tetrahedra by default, or the castellated leaves with surrogate-boundary
 * regions and sdf:distance / sdf:closest_point.
 *
 * @param mesh   the skin (any surface; the boundary of a volume mesh is taken).
 * @param opts   options, or NULL for the defaults.
 * @param report receives the summary, or NULL.
 * @return the volume mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_octree_mesh(const mio_mesh* mesh, const mio_octree_mesh_opts* opts,
                                  mio_octree_mesh_report* report);

/**
 * The warnings of this thread's last mio_octree_mesh call, one per line.
 * String rule 5: required byte length excluding NUL, -1 on error; the buffer
 * may be NULL/zero to query the length.
 */
MIO_API int64_t mio_octree_mesh_warnings(char* buf, int64_t buflen);

/**
 * The stages of this thread's last mio_octree_mesh call that the report's
 * timings cover, one name per line, in order. String rule 5: required byte
 * length excluding NUL, -1 on error; the buffer may be NULL/zero to query the
 * length.
 */
MIO_API int64_t mio_octree_mesh_stage_names(char* buf, int64_t buflen);

/**
 * The seconds each of those stages took, in the same order. Returns the number
 * of stages (-1 on error); at most @p n values are written to @p out, which may
 * be NULL with n = 0 to query the count.
 */
MIO_API int64_t mio_octree_mesh_stage_seconds(double* out, int64_t n);

/**
 * The octree's leaves at each level, from level 0, of this thread's last
 * mio_octree_mesh call. Returns the number of levels (-1 on error); at most
 * @p n values are written to @p out, which may be NULL with n = 0 to query the
 * count.
 */
MIO_API int64_t mio_octree_mesh_leaves_per_level(int64_t* out, int64_t n);

/**
 * Report what is wrong with a surface, without computing any distances.
 * @param surface a triangle (or triangulatable) surface mesh.
 * @param out     receives the counts (must be non-NULL).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_surface_watertight_check(const mio_mesh* surface, mio_surface_quality* out);

/**
 * Signed distances from arbitrary points to a surface.
 *
 * The output buffer is supplied by the caller -- the mio_partition_labels
 * convention -- so nothing here needs freeing and no opaque handle is involved.
 *
 * @param surface  the surface to measure against.
 * @param points   query coordinates, `n_points` rows of three doubles.
 * @param n_points how many query points.
 * @param opts     options, or NULL for the defaults.
 * @param out      receives `n_points` signed distances (negative inside).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_sample_distance(const mio_mesh* surface, const double* points,
                                       int64_t n_points, const mio_sdf_opts* opts, double* out);

/**
 * Attach distances from a query mesh's points (or cell centres) to a surface.
 *
 * @param query       the mesh to annotate; its geometry is copied unchanged.
 * @param surface     the surface to measure against.
 * @param opts        options, or NULL for the defaults.
 * @param num_banded  receives how many queries were clamped to the band, or NULL.
 * @param quality     receives the surface verdict, or NULL.
 * @return the annotated mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_distance_to_surface(const mio_mesh* query, const mio_mesh* surface,
                                          const mio_sdf_opts* opts, int64_t* num_banded,
                                          mio_surface_quality* quality);

/** Which structure mio_compute_sdf generates. */
typedef enum mio_sdf_structure {
    MIO_SDF_VOXEL = 0, /**< a dense uniform lattice over the padded box */
    MIO_SDF_OCTREE = 1 /**< adaptive, refined near the surface (1-irregular) */
} mio_sdf_structure;

/**
 * Options for mio_compute_sdf.
 *
 * ABI NOTE: the same append-only discipline as mio_sdf_opts. Always
 * zero-initialize through mio_compute_sdf_opts_init().
 *
 * For MIO_SDF_VOXEL exactly ONE of `resolution` and `cell_size` must be given.
 * For MIO_SDF_OCTREE **neither** may be: its finest cell is
 * `root cell / 2^depth` and is therefore already determined by
 * `root_resolution` and `max_depth`, so accepting either would silently ignore
 * one of the two.
 */
typedef struct mio_compute_sdf_opts {
    /** Cell counts (three entries), or NULL when sizing by cell_size. Voxel only. */
    const int64_t* resolution;
    /** Explicit bounds {xlo, ylo, zlo, xhi, yhi, zhi}, or NULL for the surface's own. */
    const double* bounds;
    /** Cubic cell size, or <= 0 when sizing by resolution. Voxel only. */
    double cell_size;
    /** Grow the box by this on every side, in world units. */
    double padding;
    /** Grow the box by this fraction of its diagonal; the default is 0.1. */
    double padding_relative;
    /** Octree: refine while |distance| <= this * the cell's own diagonal. */
    double band_cells;
    /** Refuse above this many cells; re-checked after every octree pass. */
    int64_t max_cells;
    /** Octree: cell count per axis of the root lattice. */
    int64_t root_resolution;
    /** Octree: how many refinement passes. */
    int64_t max_depth;
    int32_t structure;     /**< a mio_sdf_structure */
    int32_t record_levels; /**< octree: nonzero to attach refine:level */
    int64_t reserved[6];   /**< must be zero; room for additive growth */
    /** How the distances themselves are computed. Embedded by value, as in C++. */
    mio_sdf_opts distance;
} mio_compute_sdf_opts;

/** Zero-initialize compute_sdf options (every field its default). */
MIO_API void mio_compute_sdf_opts_init(mio_compute_sdf_opts* opts);

/**
 * Generate a grid over a surface and fill it with signed distances.
 *
 * The field is computed ONCE, on the final mesh: an octree pass interpolates
 * point_data, so a field attached mid-way would come out a smooth, plausible
 * interpolation of the coarse values rather than the distance.
 *
 * The generated mesh also carries the numeric `sdf:*` field_data header
 * describing itself. No file format persists arbitrary field_data, so that
 * header survives in memory only -- write the grid as `.vti`, whose
 * Origin/Spacing/WholeExtent attributes ARE the same information.
 *
 * @param surface      the surface to measure against.
 * @param opts         options; NULL is an error, since a sizing must be given.
 * @param dims_out     receives the ROOT cell counts (three entries), or NULL.
 * @param origin_out   receives the lattice lo corner (three entries), or NULL.
 * @param spacing_out  receives the FINEST cell size (three entries), or NULL.
 * @param max_depth_out receives how many octree passes ran (0 for voxel), or NULL.
 * @param num_banded   receives how many queries were clamped to the band, or NULL.
 * @param quality      receives the surface verdict, or NULL.
 * @return the grid (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_compute_sdf(const mio_mesh* surface, const mio_compute_sdf_opts* opts,
                                  int64_t dims_out[3], double origin_out[3], double spacing_out[3],
                                  int64_t* max_depth_out, int64_t* num_banded,
                                  mio_surface_quality* quality);

/** mio_remesh_volume_opts.method. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_remesh_volume_method {
    /** The warp and cut of v22.0.0 and before, unchanged (the default before v24.0.0). */
    MIO_REMESH_VOLUME_CUT = 0,
    /** Isosurface stuffing: dihedral angles in [10.7, 164.8] degrees, a manifold boundary
     *  (the default that mio_remesh_volume_opts_init() sets). */
    MIO_REMESH_VOLUME_STUFFING = 1
} mio_remesh_volume_method;

/**
 * Options for mio_remesh_volume_ex.
 *
 * ABI NOTE: the same append-only discipline as mio_compute_sdf_opts, which
 * this mirrors: `distance` is embedded BY VALUE (not flattened, unlike
 * mio_voxel_opts's sign/watertight_check-only fields) because
 * RemeshVolumeOptions, like SdfOptions, needs the FULL SurfaceDistanceOptions
 * surface, not just two of its fields -- and mio_sdf_opts carries its own
 * `reserved` tail, so growing it never shifts anything in THIS struct.
 * Always zero-initialize through mio_remesh_volume_opts_init().
 *
 * Unlike mio_remesh (which has both a flat function and this options-struct
 * growth path, because mio_remesh shipped flat first and grew once), this
 * operation ships ONLY the options-struct form: a brand-new entry point has
 * no back-compat flat signature to keep, so there is nothing to repeat.
 *
 * Exactly ONE of `resolution` and `cell_size` must be given, `mio_voxel_opts`'s
 * own rule.
 */
typedef struct mio_remesh_volume_opts {
    /** Cell counts (three entries), or NULL when sizing by cell_size. */
    const int64_t* resolution;
    /** Explicit bounds {xlo, ylo, zlo, xhi, yhi, zhi}, or NULL for the mesh's own. */
    const double* bounds;
    /** Cubic cell size of the root lattice, or <= 0 when sizing by resolution. */
    double cell_size;
    /** Grow the box by this on every side, in world units. */
    double padding;
    /** Grow the box by this fraction of its diagonal; the default is 0.1. */
    double padding_relative;
    /** Refuse to generate a root lattice above this many cells; <= 0 lifts the limit. */
    int64_t max_cells;
    /** Refuse an output with more tets than this. UNLIKE max_cells, this has
     *  no "<= 0 lifts the limit" escape hatch -- the check is unconditional,
     *  so 0 or a negative value refuses any non-empty output. Leave it at
     *  mio_remesh_volume_opts_init()'s default (20000000) unless a smaller
     *  budget is genuinely wanted. */
    int64_t max_tets;
    /** MIO_REMESH_VOLUME_CUT only (another value than the default is refused
     *  under STUFFING): fraction of a cell within which a lattice vertex may be
     *  warped onto the surface; 0 disables warping. */
    double warp_fraction;
    int32_t method; /**< a mio_remesh_volume_method (STUFFING) */
    int32_t reserved32;
    int64_t reserved[5]; /**< must be zero; room for additive growth */
    /** Sign, region restriction and watertight-check policy for every
     *  surface query. Embedded by value, as in C++ -- see the ABI note above. */
    mio_sdf_opts distance;
} mio_remesh_volume_opts;

/** Zero-initialize remesh_volume options to their default values. */
MIO_API void mio_remesh_volume_opts_init(mio_remesh_volume_opts* opts);

/**
 * Output counters and the surface verdict from mio_remesh_volume_ex; every
 * field is always written.
 */
typedef struct mio_remesh_volume_report {
    /** The verdict for the INPUT surface (or the extracted boundary of an
     *  input volume mesh), not the output. */
    mio_surface_quality input_quality;
    /** Tets emitted. */
    int64_t num_tets;
    /** Lattice vertices moved onto the surface. */
    int64_t num_vertices_warped;
    /** Tets left out: cut pieces without volume (CUT), or tets lying along the
     *  surface whose angles miss the bound (STUFFING). */
    int64_t num_tets_rejected;
    /**
     * Non-manifold edges of the OUTPUT tet mesh's own boundary: 0 under
     * MIO_REMESH_VOLUME_STUFFING unless parts of the surface come closer than
     * the cells, some under MIO_REMESH_VOLUME_CUT with a nonzero
     * `warp_fraction`. See doc/remesh_volume.md.
     */
    int64_t num_non_manifold_edges;
    /** Warps refused because they would invert a tet (STUFFING): a part thinner
     *  than the cells. */
    int64_t num_warp_refused;
    double min_dihedral; /**< least dihedral angle of the output, degrees (0 when empty) */
    double max_dihedral; /**< greatest one, degrees */
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_remesh_volume_report;

/**
 * Retetrahedralize a volume (or a closed surface) at a caller-chosen
 * resolution by isosurface stuffing -- the volumetric sibling of mio_remesh,
 * generating an entirely new tet mesh rather than working on the input's own
 * cells. See doc/remesh_volume.md for the algorithm and its measured
 * warp/quality tradeoff.
 *
 * @param mesh   a volume mesh (its boundary is extracted internally) or a
 *               closed surface (triangle, quad, rectangular polygon).
 * @param opts   options; NULL is an error, since a resolution or cell size
 *               must be given -- mio_voxelize's own rule.
 * @param report optional out: the run's counters and input surface verdict;
 *               NULL to ignore it.
 * @return the retetrahedralized mesh, a single tetra block (free with
 *         mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_remesh_volume_ex(const mio_mesh* mesh, const mio_remesh_volume_opts* opts,
                                       mio_remesh_volume_report* report);

/**
 * ODT-remesh a tetrahedral mesh: raise its worst element quality by relocating
 * vertices AND flipping connectivity (2-3/3-2, predicate-free). The genuine
 * "ODT remeshing" sibling of mio_remesh_volume_ex (which generates a fresh
 * lattice mesh) and of mio_smooth method "odt" (which only moves points on
 * fixed connectivity). Tet-only. The point set is invariant, so point_data and
 * named Point regions carry; cell_data and Cell/Side regions are dropped (a
 * flip has no cell correspondence). With preserve_boundary the boundary surface
 * is exactly preserved. See doc/optimize_volume.md.
 *
 * Like mio_smooth this is a plain function with scalar counter out-params
 * rather than an opts/result struct; the pin mask (`mFrozen`) is not exposed on
 * the flat ABI, a documented gap like mio_smooth's own `frozen`.
 *
 * @param mesh              a tetra-only volume mesh.
 * @param max_iterations    optimisation sweeps; stops early at a fixed point.
 * @param relocate          nonzero to run the ODT vertex-relocation half.
 * @param flip              nonzero to run the topological-flip half.
 * @param preserve_boundary nonzero to pin boundary vertices during relocation.
 * Since ABI 37 this runs the default objective, MIO_OPTIMIZE_VOLUME_WORST
 * (the least dihedral angle never drops); mio_optimize_volume_ex chooses the
 * objective and reports the worst-cell counters.
 *
 * @param min_improvement   the strict gain a flip must deliver (degrees of
 *                          dihedral angle under the default objective).
 * @param num_flips         receives the total topological moves accepted.
 * @param num_23_flips      receives the 2-3 flips accepted.
 * @param num_32_flips      receives the 3-2 flips accepted.
 * @param num_vertices_moved receives the vertices the relocation half moved.
 * @param num_tets          receives the output tet count.
 * @param min_quality_before receives the input min scaled Jacobian.
 * @param min_quality_after  receives the output min scaled Jacobian.
 * @return the optimised mesh, a single tetra block (free with mio_mesh_free),
 *         or NULL on failure. Every out-param is optional (pass NULL to skip).
 */
MIO_API mio_mesh* mio_optimize_volume(const mio_mesh* mesh, int max_iterations, int relocate,
                                      int flip, int preserve_boundary, double min_improvement,
                                      int64_t* num_flips, int64_t* num_23_flips,
                                      int64_t* num_32_flips, int64_t* num_vertices_moved,
                                      int64_t* num_tets, double* min_quality_before,
                                      double* min_quality_after);

/** mio_optimize_volume_opts.objective: what mio_optimize_volume_ex improves. */
typedef enum mio_optimize_volume_objective {
    /** The worst cell: the least dihedral angle never drops (the default). */
    MIO_OPTIMIZE_VOLUME_WORST = 0,
    /** The ODT energy with flips by the least scaled Jacobian (before ABI 37). */
    MIO_OPTIMIZE_VOLUME_ENERGY = 1
} mio_optimize_volume_objective;

/**
 * Options for mio_optimize_volume_ex. Same ABI rules as mio_feature_edges_opts;
 * always initialize through mio_optimize_volume_opts_init(): an all-zero struct
 * is NOT the default (it would run no sweep).
 */
typedef struct mio_optimize_volume_opts {
    int32_t max_iterations;    /**< optimisation sweeps (default 10) */
    int32_t relocate;          /**< nonzero runs the relocation half (default 1) */
    int32_t flip;              /**< nonzero runs the topological half (default 1) */
    int32_t preserve_boundary; /**< nonzero pins boundary vertices (default 1) */
    double min_improvement;    /**< the strict gain a move must deliver (default 1e-6) */
    int32_t objective;         /**< a mio_optimize_volume_objective */
    int32_t max_ring_size;     /**< largest ring an edge or multi-face removal takes (7) */
    /** WORST only, nonzero: last, insert vertices in the tets still below improve_below (init: 0).
     */
    int32_t insert_vertices;
    /** Nonzero: last, search small cavities around those tets (init: 0). */
    int32_t reconnect;
    double improve_below; /**< the least dihedral angle those two work below, degrees (20) */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_optimize_volume_opts;

/** Initialize optimize_volume options: 10 sweeps, both halves, the boundary
 *  pinned, 1e-6, the worst objective, rings of up to 7. */
MIO_API void mio_optimize_volume_opts_init(mio_optimize_volume_opts* opts);

/** What mio_optimize_volume_ex did. */
typedef struct mio_optimize_volume_report {
    int64_t num_flips;               /**< every topological move accepted */
    int64_t num_23_flips;            /**< 2-3 flips */
    int64_t num_32_flips;            /**< 3-2 flips (edge removals of three tets) */
    int64_t num_edge_removals;       /**< edge removals of four or more tets */
    int64_t num_multi_face_removals; /**< multi-face removals */
    int64_t num_vertices_moved;      /**< vertices whose final position moved */
    int64_t num_worst_smoothed;      /**< worst-cell smoothing moves, over the sweeps */
    int64_t num_tets;                /**< output tets */
    double min_quality_before;       /**< least scaled Jacobian in */
    double min_quality_after;        /**< least scaled Jacobian out */
    double min_dihedral_before;      /**< least dihedral angle in, degrees */
    double min_dihedral_after;       /**< least dihedral angle out, degrees */
    int64_t num_inserted;            /**< vertices inserted, after the input's */
    int64_t num_reconnected;         /**< cavities reconnected */
    int64_t reserved[2];             /**< must be zero; room for additive growth */
} mio_optimize_volume_report;

/**
 * mio_optimize_volume with an options struct: the objective
 * (MIO_OPTIMIZE_VOLUME_WORST: guarded ODT relocation, 2-3 flips, edge removal,
 * multi-face removal and worst-cell smoothing, the least dihedral angle never
 * dropping; or MIO_OPTIMIZE_VOLUME_ENERGY) and the full report. See
 * doc/optimize_volume.md.
 *
 * @param mesh   a tetra-only volume mesh.
 * @param opts   options; NULL means every mio_optimize_volume_opts_init() default.
 * @param report optional out: the counters.
 * @return the optimised mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_optimize_volume_ex(const mio_mesh* mesh, const mio_optimize_volume_opts* opts,
                                         mio_optimize_volume_report* report);

/** mio_adapt_volume_opts.quality_metric: what adapt_volume guards. */
typedef enum mio_adapt_volume_quality {
    MIO_ADAPT_VOLUME_MIN_DIHEDRAL = 0, /**< the least dihedral angle, degrees (default) */
    MIO_ADAPT_VOLUME_MEAN_RATIO = 1,   /**< the mean ratio, 1 for the regular tetrahedron */
    MIO_ADAPT_VOLUME_AMIPS = 2         /**< AMIPS smoothing, its reciprocal guarded */
} mio_adapt_volume_quality;

/** mio_adapt_volume_opts.boundary_sizing: where the boundary sizes come from. */
typedef enum mio_adapt_volume_boundary_sizing {
    MIO_ADAPT_VOLUME_SIZING_INPUT = 0,   /**< the input boundary's own resolution */
    MIO_ADAPT_VOLUME_SIZING_GEOMETRY = 1 /**< curvature, hmax where flat */
} mio_adapt_volume_boundary_sizing;

/**
 * Options for mio_adapt_volume (and mio_octree_mesh_opts.adapt). Same ABI rules
 * as mio_feature_edges_opts; always initialize through
 * mio_adapt_volume_opts_init(). See doc/adapt_volume.md.
 */
typedef struct mio_adapt_volume_opts {
    double hmin;                 /**< smallest target edge; <= 0 the smallest boundary size */
    double hmax;                 /**< largest target edge; <= 0 a diagonal over 8 */
    double hgrad;                /**< gradation (1.3) */
    double hausd;                /**< boundary bound; <= 0 1e-3 of the diagonal */
    double feature_angle;        /**< ridge angle, degrees (30) */
    double corner_angle;         /**< corner angle along a chain, degrees (30) */
    double max_normal_deviation; /**< the most a boundary face turns per edit (30) */
    double quality_min;          /**< quality floor; < 0 the metric's default */
    double target_min_dihedral;  /**< stop once reached; 0 disables */
    const char* size_array;      /**< point_data of target sizes, or NULL (borrowed) */
    const int64_t* frozen;       /**< point ids that never move (borrowed), or NULL */
    int64_t num_frozen;
    const char* const* material_arrays; /**< integer cell_data kept by parent (borrowed) */
    int64_t num_material_arrays;        /**< 0 takes the known material names */
    int32_t hausd_relative;             /**< nonzero: hausd is a fraction of the diagonal */
    int32_t curvature_sizing;           /**< nonzero: bound boundary sizes by curvature */
    int32_t preserve_boundary;          /**< nonzero: leave the boundary bit for bit */
    int32_t preserve_features;          /**< nonzero (default): keep ridges and corners */
    int32_t quality_metric;             /**< a mio_adapt_volume_quality */
    int32_t max_iterations;             /**< collapse / split / swap / smooth cycles (10) */
    int32_t collapse;                   /**< nonzero (default): run the collapse pass */
    int32_t split;                      /**< nonzero (default): run the split pass */
    int32_t swap;                       /**< nonzero (default): run the swap pass */
    int32_t smooth;                     /**< nonzero (default): run the smoothing pass */
    /** A mio_adapt_volume_boundary_sizing: 0 (default) keeps the input boundary's
     *  resolution, 1 sizes the boundary by curvature (hmax where flat). */
    int32_t boundary_sizing;
    int32_t reserved32; /**< must be zero */
    /** Nonzero: last, insert vertices in the tets still below improve_below (init: 0). */
    int32_t insert_vertices;
    /** Nonzero: last, search small cavities around those tets (init: 0). */
    int32_t reconnect;
    double improve_below; /**< the least dihedral angle those two work below, degrees (20) */
    int64_t reserved[5];  /**< must be zero; room for additive growth */
} mio_adapt_volume_opts;

/** Initialize adapt_volume options to the defaults (every pass on). */
MIO_API void mio_adapt_volume_opts_init(mio_adapt_volume_opts* opts);

/** What mio_adapt_volume did; see doc/adapt_volume.md for every field. */
typedef struct mio_adapt_volume_report {
    int64_t num_tets_before;
    int64_t num_tets_after;
    int64_t num_points_before;
    int64_t num_points_after;
    int64_t num_collapsed;
    int64_t num_split;
    int64_t num_swapped;
    int64_t num_smoothed;
    int64_t num_rejected_by_link;
    int64_t num_rejected_by_inversion;
    int64_t num_rejected_by_quality;
    int64_t num_rejected_by_length;
    int64_t num_rejected_by_class;
    int64_t num_rejected_by_hausdorff;
    int64_t num_rejected_by_normal;
    int64_t num_corners;
    int64_t num_ridge_vertices;
    int64_t num_chains;
    int64_t num_patches;
    int64_t iterations;
    double min_dihedral_before;
    double min_dihedral_after;
    double max_dihedral_before;
    double max_dihedral_after;
    double mean_quality_before;
    double mean_quality_after;
    double max_boundary_deviation; /**< symmetric Hausdorff distance to the input boundary */
    double hmin;                   /**< the sizes and bound the run used */
    double hmax;
    double hausd;
    double volume_before;
    double volume_after;
    int64_t num_inserted;    /**< vertices inserted (insert_vertices) */
    int64_t num_reconnected; /**< cavities reconnected (reconnect) */
    int64_t reserved[6];     /**< zero */
} mio_adapt_volume_report;

/**
 * Remesh a tetrahedral mesh to a graded isotropic size field: collapse, split,
 * swap and smooth under a Hausdorff bound, keeping corners, ridges, materials,
 * regions and boundary tags. The warnings, the per-class volume change and the
 * timings are on the C++ and Python APIs only.
 *
 * @param mesh   a tetra-only volume mesh.
 * @param opts   options; NULL means every mio_adapt_volume_opts_init() default.
 * @param report optional out.
 * @return the adapted mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_adapt_volume(const mio_mesh* mesh, const mio_adapt_volume_opts* opts,
                                   mio_adapt_volume_report* report);

/**
 * The adapt_volume report of this thread's last mio_octree_mesh call.
 * @return 1 when it ran (post_adapt) and @p report was filled, 0 when it did
 *         not, -1 on a NULL @p report.
 */
MIO_API int mio_octree_mesh_adapt_report(mio_adapt_volume_report* report);

/** mio_adapt_surface_opts.sizing: where the sizes come from. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_adapt_surface_sizing {
    MIO_ADAPT_SURFACE_SIZING_GEOMETRY = 0, /**< curvature, hmax where flat (default) */
    MIO_ADAPT_SURFACE_SIZING_INPUT = 1     /**< the input's own resolution */
} mio_adapt_surface_sizing;

/**
 * Options for mio_adapt_surface. Same ABI rules as mio_feature_edges_opts; always
 * initialize through mio_adapt_surface_opts_init(). See doc/adapt_surface.md.
 */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_adapt_surface_opts {
    double hmin;                 /**< smallest target edge; <= 0 hausd */
    double hmax;                 /**< largest target edge; <= 0 a diagonal over 8 */
    double hgrad;                /**< gradation (1.3) */
    double hausd;                /**< distance bound; <= 0 1e-3 of the diagonal */
    double min_angle;            /**< the angle worked towards, degrees (30) */
    double feature_angle;        /**< ridge angle, degrees (30) */
    double corner_angle;         /**< corner angle along a chain, degrees (30) */
    double max_normal_deviation; /**< the most a face turns per edit, degrees (30) */
    const char* size_array;      /**< point_data of target sizes, or NULL (borrowed) */
    const int64_t* frozen;       /**< point ids that never move (borrowed), or NULL */
    int64_t num_frozen;
    const char* const* material_arrays; /**< integer cell_data whose interfaces stay (borrowed) */
    int64_t num_material_arrays;        /**< 0 takes the known material names */
    int32_t sizing;                     /**< a mio_adapt_surface_sizing */
    int32_t hausd_relative;             /**< nonzero: hausd is a fraction of the diagonal */
    int32_t preserve_boundary;          /**< nonzero: leave the open border bit for bit */
    int32_t preserve_features;          /**< nonzero (default): keep ridges and corners */
    int32_t max_iterations;             /**< split / collapse / flip / smooth cycles (10) */
    int32_t collapse;                   /**< nonzero (default): run the collapse pass */
    int32_t split;                      /**< nonzero (default): run the split pass */
    int32_t swap;                       /**< nonzero (default): run the flip pass */
    int32_t smooth;                     /**< nonzero (default): run the smoothing pass */
    int32_t avoid_intersections;        /**< nonzero: refuse edits that make faces meet */
    int64_t reserved[8];                /**< must be zero; room for additive growth */
} mio_adapt_surface_opts;

/** Initialize adapt_surface options to the defaults (every pass on). */
MIO_API void mio_adapt_surface_opts_init(mio_adapt_surface_opts* opts);

/** What mio_adapt_surface did; see doc/adapt_surface.md for every field. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_adapt_surface_report {
    int64_t num_triangles_before;
    int64_t num_triangles_after;
    int64_t num_points_before;
    int64_t num_points_after;
    int64_t num_collapsed;
    int64_t num_split;
    int64_t num_swapped;
    int64_t num_smoothed;
    int64_t num_rejected_by_link;
    int64_t num_rejected_by_inversion;
    int64_t num_rejected_by_quality;
    int64_t num_rejected_by_length;
    int64_t num_rejected_by_class;
    int64_t num_rejected_by_hausdorff;
    int64_t num_rejected_by_normal;
    int64_t num_below_min_angle; /**< triangles still below min_angle */
    int64_t num_below_at_sharp_corners;
    int64_t num_corners;
    int64_t num_ridge_vertices;
    int64_t num_chains;
    int64_t num_patches;
    int64_t iterations;
    int64_t num_warnings; /**< what the C++ and Python reports say in words */
    double min_angle_before;
    double min_angle_after;
    double max_angle_before;
    double max_angle_after;
    double mean_min_angle_before;
    double mean_min_angle_after;
    double max_deviation; /**< symmetric Hausdorff distance to the input */
    double hmin;          /**< the sizes and bound the run used */
    double hmax;
    double hausd;
    double area_before;
    double area_after;
    int64_t num_rejected_by_intersection; /**< edits avoid_intersections refused */
    int64_t reserved[8];                  /**< zero */
} mio_adapt_surface_report;

/**
 * Remesh a surface to a graded isotropic size field within `hausd` of it: split,
 * collapse, flip and smooth, keeping corners, ridges, open borders, materials
 * and regions, then work on the triangles below `min_angle`.
 *
 * @param mesh   triangles, quads and polygons (cut into triangles), with any
 *               line and vertex cells on them.
 * @param opts   options; NULL means every mio_adapt_surface_opts_init() default.
 * @param report optional out.
 * @return the remeshed surface (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_adapt_surface(const mio_mesh* mesh, const mio_adapt_surface_opts* opts,
                                    mio_adapt_surface_report* report);

/** Which dual area a per-vertex curvature is divided by. */
typedef enum mio_curvature_dual_area {
    /** Meyer et al.'s mixed Voronoi area. The default; converges better on an
     *  irregular tessellation. */
    MIO_CURVATURE_MIXED_VORONOI = 0,
    /** A third of each incident triangle's area. Cruder, but branch-free. */
    MIO_CURVATURE_BARYCENTRIC = 1
} mio_curvature_dual_area;

/**
 * Options for mio_compute_curvature.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always zero-initialize through
 * mio_curvature_opts_init() rather than by hand -- `mean` and `gaussian`
 * default to ON, so an all-zero struct is NOT the default here.
 *
 * Ships only this options-struct form: like mio_compute_sdf, a brand-new entry
 * point has no back-compat flat signature to keep, so there is nothing to grow
 * out of later the way mio_remesh had to.
 */
typedef struct mio_curvature_opts {
    /** Restrict to this named cell region; NULL or "" takes every surface cell. */
    const char* region;
    int32_t mean;             /**< nonzero (the default) attaches curvature:mean */
    int32_t gaussian;         /**< nonzero (the default) attaches curvature:gaussian */
    int32_t dual_area;        /**< a mio_curvature_dual_area */
    int32_t include_boundary; /**< nonzero computes a biased value at boundary vertices */
    int32_t record_area;      /**< nonzero attaches curvature:area */
    int32_t record_principal; /**< nonzero attaches curvature:principal, (n, 2) */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_curvature_opts;

/**
 * Zero-initialize curvature options to their defaults: mean and gaussian ON,
 * the mixed-Voronoi dual area, every opt-in off and no region restriction.
 */
MIO_API void mio_curvature_opts_init(mio_curvature_opts* opts);

/** What mio_compute_curvature computed, and what it found on the way. */
typedef struct mio_curvature_report {
    /** The verdict for the INPUT surface. A nonzero `inconsistent_pairs` means
     *  the SIGN of curvature:mean is not trustworthy -- H is
     *  orientation-dependent and K is not. This never repairs its input. */
    mio_surface_quality quality;
    int64_t num_boundary;   /**< vertices left NaN because they sit on a boundary */
    int64_t num_isolated;   /**< vertices left NaN because no triangle references them */
    int64_t num_degenerate; /**< triangles skipped for zero area */
    /** The sum of every vertex's angle defect. For a CLOSED surface this is
     *  2*pi*chi exactly -- 4*pi for a sphere -- whatever the tessellation and
     *  whichever dual area was chosen. The cheapest check that a result is
     *  sane, and the reason it is reported rather than kept internal. */
    double total_angle_defect;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_curvature_report;

/**
 * Per-vertex mean and Gaussian curvature of a surface mesh, by the angle
 * defect (K) and the cotangent Laplace-Beltrami operator (H).
 *
 * Triangles come from the same fan convert_cells(simplexify) uses; a volume or
 * polyhedron block is refused by name pointing at extract_surface, a
 * higher-order one pointing at linearize. See doc/curvature.md.
 *
 * @param mesh   a surface mesh.
 * @param opts   options; NULL means every mio_curvature_opts_init() default.
 * @param report optional out: the counters and the input surface's verdict.
 * @return the mesh with the requested point_data attached (free with
 *         mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_compute_curvature(const mio_mesh* mesh, const mio_curvature_opts* opts,
                                        mio_curvature_report* report);

/**
 * Options for mio_compute_normals.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always initialize through
 * mio_normals_opts_init() rather than by hand -- `point_normals` defaults to ON
 * and `split_angle` to 30, so an all-zero struct is NOT the default here.
 */
typedef struct mio_normals_opts {
    /** Restrict to this named cell region; NULL or "" takes every surface cell. */
    const char* region;
    int32_t point_normals; /**< nonzero (the default) attaches the point normals */
    int32_t cell_normals;  /**< nonzero attaches the cell normals */
    int32_t weight;        /**< a mio_sdf_weight; MIO_SDF_WEIGHT_ANGLE by default */
    int32_t split;         /**< nonzero duplicates points where the surface creases */
    /** With `split`: the largest dihedral angle, in degrees, still treated as
     *  smooth. Must lie in [0, 180]. Default 30. */
    double split_angle;
    int32_t record_parent_ids; /**< nonzero attaches normals:parent_point */
    int32_t reserved_pad;      /**< must be zero; keeps the int64 tail aligned */
    int64_t reserved[6];       /**< must be zero; room for additive growth */
} mio_normals_opts;

/**
 * Initialize normals options to their defaults: point normals ON, cell normals
 * off, angle weighting, no split (the split angle preset to 30 degrees), no
 * parent ids and no region restriction.
 */
MIO_API void mio_normals_opts_init(mio_normals_opts* opts);

/** What mio_compute_normals computed, and what it found on the way. */
typedef struct mio_normals_report {
    /** The verdict for the INPUT surface. A nonzero `inconsistent_pairs` means
     *  some normals average faces that disagree about which side is out. This
     *  never repairs its input. */
    mio_surface_quality quality;
    int64_t num_isolated;     /**< points no surface triangle touches; normal is NaN */
    int64_t num_undefined;    /**< touched points whose faces sum to nothing; normal is NaN */
    int64_t num_degenerate;   /**< triangles with no area */
    int64_t num_split_points; /**< input points that received at least one copy */
    int64_t num_added_points; /**< points appended to the mesh */
    int64_t reserved[4];      /**< must be zero; room for additive growth */
} mio_normals_report;

/**
 * Point and/or cell normals of a surface mesh, optionally splitting vertices
 * at creases so every point carries exactly one normal.
 *
 * The arrays are named "normals" (Float64, (n, 3) and (cells, 3)). With `split`
 * the copies are appended after the original points and the numbering of cells
 * is untouched. Never reorients. A volume or polyhedron block is refused by name
 * pointing at extract_surface, a higher-order one pointing at linearize. See
 * doc/normals.md.
 *
 * @param mesh   a surface mesh.
 * @param opts   options; NULL means every mio_normals_opts_init() default.
 * @param report optional out: the counters and the input surface's verdict.
 * @return the mesh with the normals attached (free with mio_mesh_free), or NULL
 *         on failure.
 */
MIO_API mio_mesh* mio_compute_normals(const mio_mesh* mesh, const mio_normals_opts* opts,
                                      mio_normals_report* report);

/** How mio_repair fills a hole (roadmap 7.8.6; doc/repair.md). */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_repair_fill_style {
    MIO_REPAIR_FILL_FAN = 0,   /**< one centroid point and a fan (the default) */
    MIO_REPAIR_FILL_FLAT = 1,  /**< minimum-area, refined, membrane-faired (Liepa 2003) */
    MIO_REPAIR_FILL_CURVED = 2 /**< the same, thin-plate-faired: continues the curvature */
} mio_repair_fill_style;

/** How mio_repair orients, in place of its two flags. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_repair_orient {
    MIO_REPAIR_ORIENT_FLAGS = 0,      /**< by fix_orientation and orient_outward */
    MIO_REPAIR_ORIENT_NONE = 1,       /**< leave the faces as they are */
    MIO_REPAIR_ORIENT_CONSISTENT = 2, /**< neighbours agree */
    MIO_REPAIR_ORIENT_OUTWARD = 3     /**< and closed components face out, cavities in */
} mio_repair_orient;

/**
 * Options for mio_repair.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always initialize through
 * mio_repair_opts_init() rather than by hand -- the four passes default to ON,
 * so an all-zero struct is NOT the default here.
 */
typedef struct mio_repair_opts {
    int32_t fix_orientation; /**< nonzero (the default) rewinds triangles so neighbours agree */
    int32_t
        orient_outward; /**< nonzero (the default) flips closed components with a negative volume */
    int32_t fill_holes; /**< nonzero (the default) fan-fills boundary loops */
    int32_t split_non_manifold; /**< nonzero (the default) duplicates bowtie vertices */
    int32_t record_provenance;  /**< nonzero attaches repair:parent_point and repair:hole */
    int32_t
        fill_style; /**< a mio_repair_fill_style (roadmap 7.8.6; was a zero pad: 0 is the fan) */
    int64_t max_hole_edges; /**< longest loop still filled (default 10); <= 0 means no limit */
    double weld_tolerance;  /**< weld coincident points within this first; 0 (the default) skips */
    double max_hole_size;   /**< leave holes above this fraction of the bounding-box diagonal open;
                                 0 (the default) means no limit */
    int32_t orient;         /**< a mio_repair_orient: 0 goes by the two flags above */
    int32_t skip_refine;    /**< nonzero keeps flat and curved patches from adding points */
    int64_t reserved[3];    /**< must be zero; room for additive growth */
} mio_repair_opts;

/** Initialize repair options to their defaults (every pass on, limit 10, no weld). */
MIO_API void mio_repair_opts_init(mio_repair_opts* opts);

/** What mio_repair did. */
typedef struct mio_repair_report {
    mio_surface_quality quality_before; /**< the (welded, triangulated) input's defects */
    mio_surface_quality quality_after;  /**< the output's defects */
    int64_t num_flipped;                /**< input triangles rewound */
    int64_t num_components;             /**< edge-connected components */
    int64_t largest_component;          /**< triangles in the largest one */
    int64_t num_oriented_outward;       /**< closed components flipped whole */
    int64_t num_unorientable;           /**< components with a parity conflict */
    int64_t num_vertices_split;         /**< bowtie vertices duplicated */
    int64_t num_holes_detected;         /**< boundary loops found */
    int64_t num_holes_filled;
    int64_t num_holes_skipped; /**< too long, or not traceable */
    int64_t num_faces_added;   /**< fill triangles */
    int64_t num_points_added;  /**< copies plus centroids */
    int64_t points_welded;     /**< from the optional weld */
    int64_t reserved[4];       /**< must be zero; room for additive growth */
} mio_repair_report;

/**
 * Repair a surface mesh's orientation, holes and pinched vertices: weld
 * (opt-in) -> triangulate (blocks 1:1) -> split bowties -> orient by the
 * topological half-edge rule per component -> fan-fill boundary loops ->
 * orient closed components outward. The output is all-triangle at the surface
 * with lower-dimensional blocks carried verbatim, plus one trailing triangle
 * block of fill triangles when there are any. See doc/repair.md.
 *
 * The C++ result's point/cell index maps are not exposed here (a documented
 * flat-ABI gap, like mio_smooth's frozen mask).
 *
 * @param mesh   a surface mesh (a volume or higher-order block is refused by name).
 * @param opts   options; NULL means every mio_repair_opts_init() default.
 * @param report optional out: the counters and both verdicts.
 * @return the repaired mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_repair(const mio_mesh* mesh, const mio_repair_opts* opts,
                             mio_repair_report* report);

/**
 * Options for mio_shrinkwrap.
 *
 * ABI NOTE: part of the permanent ABI; append-only, replacing `reserved`.
 * Initialize through mio_shrinkwrap_opts_init().
 */
typedef struct mio_shrinkwrap_opts {
    /** A `(n,)` point_data array on the SOURCE: float blends (unclamped),
     *  integer/bool selects (nonzero moves). NULL or "" moves every point. */
    const char* weights;
    /** Restrict the TARGET to this named cell region; NULL or "" takes all. */
    const char* target_region;
    double offset;           /**< signed offset along the hit feature's unit pseudonormal */
    double max_distance;     /**< farther points are left alone; <= 0 means unlimited */
    double grid_cell_size;   /**< ignored since ABI 40 (the replaced search grid's bucket size) */
    int32_t normal_weight;   /**< a mio_sdf_weight; MIO_SDF_WEIGHT_ANGLE by default */
    int32_t record_distance; /**< nonzero attaches shrinkwrap:distance */
    int32_t record_closest_cell; /**< nonzero attaches shrinkwrap:closest_cell */
    int32_t reserved_pad;        /**< must be zero */
    int64_t reserved[5];         /**< must be zero; room for additive growth */
} mio_shrinkwrap_opts;

/** Initialize shrinkwrap options to their defaults. */
MIO_API void mio_shrinkwrap_opts_init(mio_shrinkwrap_opts* opts);

/** What mio_shrinkwrap did. */
typedef struct mio_shrinkwrap_report {
    mio_surface_quality quality; /**< the TARGET's defects */
    int64_t num_projected;       /**< points moved onto the target */
    int64_t num_missed;          /**< queried but left alone: beyond max_distance, or no normal */
    int64_t num_skipped;         /**< never queried (weight zero) */
    double max_displacement;     /**< the largest |x' - x| */
    int64_t reserved[4];         /**< must be zero; room for additive growth */
} mio_shrinkwrap_report;

/**
 * Project every (selected) point of `mesh` onto the surface of `target`:
 * x' = x + w (p + offset n - x), one projection, no iteration. Every point of
 * the source moves whatever cells it carries; only the target must be a
 * surface. The offset goes along the hit FEATURE's pseudonormal (the bisector
 * at a crease), not the selected triangle's normal. See doc/shrinkwrap.md.
 *
 * @param mesh   the mesh whose points move.
 * @param target the surface to project onto (quads/polygons are fanned; a
 *               volume or higher-order block is refused by name).
 * @param opts   options; NULL means every mio_shrinkwrap_opts_init() default.
 * @param report optional out: the counters and the target's verdict.
 * @return the moved mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_shrinkwrap(const mio_mesh* mesh, const mio_mesh* target,
                                 const mio_shrinkwrap_opts* opts, mio_shrinkwrap_report* report);

/**
 * Options for mio_sobolev_deform.
 *
 * ABI NOTE: part of the permanent ABI; append-only, replacing `reserved`.
 * Initialize through mio_sobolev_opts_init(); `array` is required.
 */
typedef struct mio_sobolev_opts {
    /** The point_data array holding the raw displacement, (n, dim). Required. */
    const char* array;
    /** An integer/bool (n,) point_data array; nonzero pins the point. NULL or
     *  "" pins nothing this way. (The C++ mask form is a flat-ABI gap, like
     *  mio_smooth's frozen.) */
    const char* fixed_points_array;
    double length_scale;     /**< the smoothing length; 0 applies the raw field at free points */
    double tolerance;        /**< relative residual tolerance (default 1e-10) */
    int32_t max_iterations;  /**< conjugate-gradient cap (default 128) */
    int32_t fix_boundary;    /**< nonzero pins every point on a boundary facet */
    int32_t record_filtered; /**< nonzero attaches sobolev:displacement */
    int32_t reserved_pad;    /**< must be zero */
    int64_t reserved[5];     /**< must be zero; room for additive growth */
} mio_sobolev_opts;

/** Initialize Sobolev options to their defaults (no array, l = 0, 128 iterations, 1e-10). */
MIO_API void mio_sobolev_opts_init(mio_sobolev_opts* opts);

/** What mio_sobolev_deform did. */
typedef struct mio_sobolev_report {
    int64_t num_iterations;  /**< conjugate-gradient iterations run */
    int64_t num_fixed;       /**< points pinned */
    int64_t num_isolated;    /**< points in no top-dimensional cell (they get the raw field) */
    double residual;         /**< the final relative residual */
    double max_displacement; /**< the largest |u| */
    int32_t converged;       /**< zero when the cap was hit; the last iterate is still returned */
    int32_t reserved_pad;    /**< must be zero */
    int64_t reserved[4];     /**< must be zero; room for additive growth */
} mio_sobolev_report;

/**
 * Sobolev (Helmholtz-filtered) deformation: solve (M + l^2 K) u = M d over
 * the mesh's own P1 operators (K from the simplex edge Gram matrix, M the
 * uniform mean lumped mass, matrix-free Jacobi-PCG) and move the points by
 * u. Every top-dimensional block must be a linear simplex (line, triangle or
 * tetra); lower-dimensional blocks ride along. Nothing is pinned by default.
 * Non-convergence is reported, never thrown. See doc/sobolev_deform.md.
 *
 * @param mesh   the mesh.
 * @param opts   options; `array` is required.
 * @param report optional out: the solve's counters.
 * @return the moved mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_sobolev_deform(const mio_mesh* mesh, const mio_sobolev_opts* opts,
                                     mio_sobolev_report* report);

/** mio_coordinate_opts.system: cylindrical (r, theta, z) components. */
#define MIO_COORDS_CYLINDRICAL 0
/** mio_coordinate_opts.system: spherical (r, theta polar, phi) components. */
#define MIO_COORDS_SPHERICAL 1

/**
 * Options for mio_convert_coordinates. Initialize through
 * mio_coordinate_opts_init(): cylindrical about +z through the origin, angle 0
 * along +x, coordinates recorded, no arrays.
 */
typedef struct mio_coordinate_opts {
    int32_t system;             /**< MIO_COORDS_CYLINDRICAL or MIO_COORDS_SPHERICAL */
    int32_t inverse;            /**< nonzero reads the arrays as local components */
    double axis[3];             /**< the axis direction (nonzero) */
    double origin[3];           /**< a point on the axis (the spherical centre) */
    double reference[3];        /**< the direction of angle 0, projected off the axis */
    const char* const* arrays;  /**< vector/tensor point or cell data to rewrite (borrowed) */
    int64_t num_arrays;         /**< entries of `arrays` */
    int32_t record_coordinates; /**< nonzero attaches coords:cylindrical / coords:spherical */
    int32_t reserved_pad;       /**< must be zero */
    int64_t reserved[4];        /**< must be zero; room for additive growth */
} mio_coordinate_opts;

/** Initialize coordinate options (see mio_coordinate_opts). */
MIO_API void mio_coordinate_opts_init(mio_coordinate_opts* opts);

/**
 * Cylindrical or spherical components about an axis: the points stay put, their
 * coordinates are recorded as point data, and each named vector (n,3) or tensor
 * (n,9)/(n,3,3) array (point or cell data) is rewritten in the local basis of
 * its point (a cell's at its centroid), or back to Cartesian with `inverse`.
 * See doc/coordinates.md. Either count may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_convert_coordinates(const mio_mesh* mesh, const mio_coordinate_opts* opts,
                                          int64_t* num_arrays, int64_t* num_singular);

/**
 * Reproject the points from the CRS the mesh records (`field_data["meshio:crs"]`,
 * mio_mesh_crs) to `target_crs` (`"EPSG:<code>"`, WKT2 or a PROJ string),
 * easting/longitude first, and record `target_crs` on the result (roadmap
 * 9.10.2). Needs a CRS provider (PROJ, -DMESHIOPLUSPLUS_WITH_PROJ=ON;
 * mio_has_crs_provider()); fails with MIO_ERR_UNSUPPORTED without one.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_convert_coordinates_crs(const mio_mesh* mesh, const char* target_crs);

/** 1 when a CRS provider (PROJ) is registered, else 0. */
MIO_API int mio_has_crs_provider(void);

/**
 * Options for mio_prepare_metric. Initialize through mio_metric_opts_init():
 * output "metric", norm 2, no normalisation, clamping or gradation.
 */
typedef struct mio_metric_opts {
    const char* const* arrays; /**< the metric fields' point-data names (borrowed) */
    int64_t num_arrays;        /**< entries of `arrays`, at least 1 */
    const char* output;        /**< the result's name, or NULL for "metric" */
    double target_vertices;    /**< the vertex count to normalise to; 0 skips */
    double norm;               /**< the L^p norm, at least 1; 0 is infinity */
    double hmin;               /**< the smallest size asked; 0 open */
    double hmax;               /**< the largest; 0 open */
    double gradation;          /**< the largest growth per unit length (> 1); 0 skips */
    int64_t max_sweeps;        /**< gradation sweeps at most */
    int64_t reserved[4];       /**< must be zero; room for additive growth */
} mio_metric_opts;

/** What mio_prepare_metric did. */
typedef struct mio_metric_report {
    double complexity_before; /**< integral of sqrt(det M), of the intersection */
    double complexity_after;  /**< and of the result */
    int64_t num_graded;       /**< points the gradation changed */
    int64_t sweeps;           /**< gradation sweeps */
    int64_t reserved[4];      /**< zero; room for additive growth */
} mio_metric_report;

/** Initialize metric options (see mio_metric_opts). */
MIO_API void mio_metric_opts_init(mio_metric_opts* opts);

/**
 * The metric toolbox: intersect the metric fields `arrays`, normalise to
 * `target_vertices`, clamp to [hmin, hmax] and grade, writing point data
 * `output`. See doc/metric.md. `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_prepare_metric(const mio_mesh* mesh, const mio_metric_opts* opts,
                                     mio_metric_report* report);

/**
 * Options for mio_untangle. Initialize through mio_untangle_opts_init():
 * boundary fixed, two rings, no smoothing, 100 sweeps.
 */
typedef struct mio_untangle_opts {
    const uint8_t* frozen; /**< a mask, one entry per point (nonzero pins), or NULL */
    int64_t num_frozen;    /**< entries of `frozen`: 0 or the point count */
    int64_t rings;         /**< edge rings around inverted cells that may move */
    int64_t max_sweeps;    /**< sweeps at most, at least 1 */
    int32_t fix_boundary;  /**< nonzero keeps the boundary nodes fixed */
    int32_t smooth;        /**< nonzero moves every free node until it settles */
    int64_t reserved[4];   /**< must be zero; room for additive growth */
} mio_untangle_opts;

/** What mio_untangle did. */
typedef struct mio_untangle_report {
    int64_t num_inverted_before;   /**< cells with a non-positive corner, before */
    int64_t num_inverted_after;    /**< and after */
    double min_quality_before;     /**< least corner scaled Jacobian, before */
    double min_quality_after;      /**< and after */
    int64_t sweeps;                /**< sweeps run */
    int64_t moves;                 /**< node moves kept */
    int64_t num_quadratic_checked; /**< quadratic cells looked at; they are not moved */
    int64_t num_quadratic_invalid; /**< of these, with a non-positive Jacobian at a node */
    int64_t reserved[2];           /**< zero; room for additive growth */
} mio_untangle_report;

/** Initialize untangle options (see mio_untangle_opts). */
MIO_API void mio_untangle_opts_init(mio_untangle_opts* opts);

/**
 * Untangle a mesh's tetrahedra and hexahedra: move nodes until every corner
 * has a positive signed volume (Escobar et al.'s functional). See
 * doc/untangle.md. `opts` NULL uses the defaults; `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_untangle(const mio_mesh* mesh, const mio_untangle_opts* opts,
                               mio_untangle_report* report);

/**
 * Options for mio_morph. Initialize through mio_morph_opts_init(): boundary
 * constrained, stiffening 1, one step, inversions refused.
 */
typedef struct mio_morph_opts {
    const char* array;             /**< point data: the displacement (required, borrowed) */
    const char* constrained_array; /**< point data whose nonzero entries pin, or NULL */
    const uint8_t* constrained;    /**< a mask, one entry per point (nonzero pins), or NULL */
    int64_t num_constrained;       /**< entries of `constrained`: 0 or the point count */
    double stiffening;             /**< stiffness scaled by (mean / measure)^stiffening */
    int64_t steps;                 /**< increments, at least 1 */
    double tolerance;              /**< relative residual of each solve */
    int64_t max_iterations;        /**< each solve's cap; 0 picks one */
    int32_t fix_boundary;          /**< nonzero constrains the boundary points */
    int32_t allow_inverted;        /**< nonzero returns a mesh with inverted cells */
    int64_t reserved[4];           /**< must be zero; room for additive growth */
} mio_morph_opts;

/** What mio_morph did. */
typedef struct mio_morph_report {
    int64_t num_constrained; /**< points that took the prescribed displacement */
    int64_t num_free;        /**< points solved for */
    int64_t num_inverted;    /**< cells turned inside out (0 unless allowed) */
    int64_t iterations;      /**< conjugate-gradient iterations, all solves */
    double max_displacement; /**< the largest point displacement */
    int32_t converged;       /**< zero when a solve hit its cap */
    int32_t reserved_pad;    /**< zero */
    int64_t reserved[4];     /**< zero; room for additive growth */
} mio_morph_report;

/** Initialize morph options (see mio_morph_opts). */
MIO_API void mio_morph_opts_init(mio_morph_opts* opts);

/**
 * Boundary-driven morphing: the constrained points (boundary, masks) move by
 * the `array` displacement, the rest by its harmonic extension with
 * Jacobian-based stiffening; a result with inverted cells fails unless
 * `allow_inverted`. See doc/morph.md. `report` may be NULL.
 *
 * @return the moved mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_morph(const mio_mesh* mesh, const mio_morph_opts* opts,
                            mio_morph_report* report);

/**
 * Options for mio_laplacian_eigenmodes. Initialize through
 * mio_eigenmode_opts_init(): 10 modes, tolerance 1e-8, automatic cap.
 */
typedef struct mio_eigenmode_opts {
    int64_t num_modes;      /**< eigenpairs wanted, the smallest (at least 1) */
    double tolerance;       /**< the relative residual every pair must reach */
    int64_t max_iterations; /**< block iterations at most; 0 takes 300 */
    /** nonzero solves on the intrinsic Delaunay triangulation (see mio_intrinsic_delaunay) */
    int64_t intrinsic_delaunay;
    int64_t reserved[3]; /**< must be zero; room for additive growth */
} mio_eigenmode_opts;

/** What mio_laplacian_eigenmodes found (the eigenvalues are field data). */
typedef struct mio_eigenmode_report {
    int64_t iterations;     /**< block iterations run */
    double max_residual;    /**< the largest relative residual of the pairs */
    int32_t converged;      /**< nonzero unless max_iterations ran out first */
    int32_t reserved_pad;   /**< zero */
    int64_t num_degenerate; /**< triangles left out for zero area */
    int64_t reserved[4];    /**< zero; room for additive growth */
} mio_eigenmode_report;

/** Initialize eigenmode options (see mio_eigenmode_opts). */
MIO_API void mio_eigenmode_opts_init(mio_eigenmode_opts* opts);

/**
 * The lowest eigenpairs of a triangle surface's Laplace-Beltrami operator
 * (cotangent stiffness against lumped mass): the mesh with point data
 * `laplacian:modes` (Float64 (n, num_modes), M-orthonormal) and field data
 * `laplacian:eigenvalues` (ascending). See doc/eigenmodes.md. `opts` NULL uses
 * the defaults; `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_laplacian_eigenmodes(const mio_mesh* mesh, const mio_eigenmode_opts* opts,
                                           mio_eigenmode_report* report);

/** mio_registration_opts.method: summed squared point distances. */
#define MIO_REGISTER_POINT_TO_POINT 0
/** mio_registration_opts.method: summed squared distances to the target's tangent planes. */
#define MIO_REGISTER_POINT_TO_PLANE 1

/**
 * Options for mio_register_rigid. Initialize through
 * mio_registration_opts_init(): point-to-point, 50 iterations, tolerance 1e-10,
 * every pair kept, the identity as the start.
 */
typedef struct mio_registration_opts {
    int32_t method;         /**< MIO_REGISTER_POINT_TO_POINT or _POINT_TO_PLANE */
    int32_t reserved_pad;   /**< must be zero */
    int64_t max_iterations; /**< the iteration cap, at least 1 */
    double tolerance;       /**< stop below this rotation (rad) and relative move */
    double max_distance;    /**< drop pairs farther apart; 0 keeps all */
    double initial[16];     /**< the starting rigid transform, row-major 4x4 */
    int64_t reserved[4];    /**< must be zero; room for additive growth */
} mio_registration_opts;

/** What mio_register_rigid found. */
typedef struct mio_registration_report {
    double matrix[16];        /**< row-major 4x4: source coordinates onto the target's */
    double initial_rms;       /**< RMS pair distance under `initial` */
    double rms;               /**< RMS pair distance at the end */
    int64_t iterations;       /**< iterations run */
    int64_t num_pairs;        /**< pairs kept at the end */
    int32_t converged;        /**< nonzero unless max_iterations ran out first */
    int32_t reserved_pad;     /**< zero */
    int64_t num_rejected;     /**< source points left out of the pairs at the end */
    int64_t chosen_candidate; /**< MIO_REGISTER_INITIAL_AUTO: the candidate refined; else -1 */
    int64_t num_candidates;   /**< see mio_register_rigid_candidates() */
    int64_t num_warnings;     /**< see mio_register_rigid_warnings() */
} mio_registration_report;

/** Initialize registration options (see mio_registration_opts). */
MIO_API void mio_registration_opts_init(mio_registration_opts* opts);

/**
 * Rigid registration by iterative closest points: the rotation and
 * translation laying `source`'s points onto `target` (its surface when it has
 * surface cells, else its points; point-to-plane on a cloud needs its `normals`
 * point data). Apply `report->matrix` with mio_transform. See
 * doc/registration.md. `opts` NULL uses the defaults.
 *
 * @return MIO_OK, or an error status (MIO_ERR_INVALID_ARG for bad input).
 */
MIO_API mio_status mio_register_rigid(const mio_mesh* source, const mio_mesh* target,
                                      const mio_registration_opts* opts,
                                      mio_registration_report* report);

/** mio_registration_ex_opts.initial_mode: start from base.initial. */
#define MIO_REGISTER_INITIAL_MATRIX 0
/** mio_registration_ex_opts.initial_mode: the best of the 24 principal-frame candidates. */
#define MIO_REGISTER_INITIAL_AUTO 1

/**
 * Options for mio_register_rigid_ex (roadmap 7.3.1, 7.3.3): the base options
 * plus the automatic start, regions and adaptive trimming. 264 bytes;
 * initialize through mio_registration_ex_opts_init().
 */
typedef struct mio_registration_ex_opts {
    mio_registration_opts base;
    int32_t initial_mode;       /**< MIO_REGISTER_INITIAL_* (init: _MATRIX) */
    int32_t symmetric_check;    /**< with _AUTO: warn on a symmetric part (init: 0) */
    double symmetric_tolerance; /**< relative trimmed-RMS margin (init: 0.05) */
    double adaptive_trim;       /**< drop pairs beyond this x median distance; 0 off */
    const char* source_region;  /**< cell region of the source; NULL or "" for all */
    const char* target_region;  /**< cell region of the target; NULL or "" for all */
    int64_t reserved[4];        /**< must be zero */
} mio_registration_ex_opts;

MIO_API void mio_registration_ex_opts_init(mio_registration_ex_opts* opts);
/** mio_register_rigid with the options of mio_registration_ex_opts. */
MIO_API mio_status mio_register_rigid_ex(const mio_mesh* source, const mio_mesh* target,
                                         const mio_registration_ex_opts* opts,
                                         mio_registration_report* report);
/**
 * Copy up to `capacity` candidate trimmed RMS values of this thread's last
 * register_rigid call into `out` (nullable). Returns the number of
 * candidates (24 with MIO_REGISTER_INITIAL_AUTO, else 0), or -1 on failure.
 */
MIO_API int64_t mio_register_rigid_candidates(double* out, int64_t capacity);
/** The warnings of this thread's last register_rigid call; string rule 5. */
MIO_API int64_t mio_register_rigid_warnings(char* buf, int64_t buflen);

/**
 * Landmark registration (roadmap 7.3.2): the weighted Horn solve laying `n`
 * source points onto their targets (`3n` doubles each, xyz interleaved).
 * `weights` (n, non-negative) and `residuals` (n, out) are nullable.
 * Fewer than three pairs, or collinear source points, are refused.
 */
MIO_API mio_status mio_register_landmarks(const double* source, const double* target,
                                          const double* weights, int64_t n, double matrix[16],
                                          double* residuals, double* rms);

/** Options of mio_find_symmetry_plane; initialise with mio_symmetry_plane_opts_init. 112 bytes. */
typedef struct mio_symmetry_plane_opts {
    double seed_origin[3];  /**< a seed plane's point (init: 0) */
    double seed_normal[3];  /**< its normal; zero tries no seed (init: 0) */
    double tolerance;       /**< the share's distance; 0 takes 0.005 of the diagonal */
    double min_share;       /**< refuse a plane below this share (init: 0.9) */
    int64_t max_samples;    /**< fine-fit samples (init: 4000) */
    int64_t max_iterations; /**< per ICP run (init: 50) */
    int64_t reserved[4];
} mio_symmetry_plane_opts;

/** What mio_find_symmetry_plane found. 128 bytes. */
typedef struct mio_symmetry_plane_report {
    double origin[3];         /**< the centroid projected onto the plane */
    double normal[3];         /**< unit, its largest-magnitude component positive */
    double rms;               /**< mirrored samples to the surface */
    double share;             /**< share within tolerance */
    double tolerance;         /**< the tolerance applied */
    int64_t chosen_candidate; /**< 0 to 2 the principal planes, 3 the seed */
    int64_t num_candidates;
    int64_t num_warnings; /**< see mio_find_symmetry_plane_warnings() */
    int64_t reserved[4];
} mio_symmetry_plane_report;

MIO_API void mio_symmetry_plane_opts_init(mio_symmetry_plane_opts* opts);
/** The symmetry plane of a mesh or cloud (roadmap 7.3.6; doc/registration.md). */
MIO_API mio_status mio_find_symmetry_plane(const mio_mesh* mesh,
                                           const mio_symmetry_plane_opts* opts,
                                           mio_symmetry_plane_report* report);
/** The warnings of this thread's last find_symmetry_plane call; string rule 5. */
MIO_API int64_t mio_find_symmetry_plane_warnings(char* buf, int64_t buflen);

/** mio_auto_align_report.mode: laid on its largest flat face. */
#define MIO_AUTO_ALIGN_FACE 0
/** mio_auto_align_report.mode: stood on the end of its axis. */
#define MIO_AUTO_ALIGN_AXIS 1

/** Options of mio_auto_align; initialise with mio_auto_align_opts_init. 64 bytes. */
typedef struct mio_auto_align_opts {
    double angle_tolerance;     /**< degrees in (0, 45) (init: 10) */
    int64_t subdivisions;       /**< Gauss-sphere icosahedron splits, 0 to 5 (init: 3) */
    const char* region;         /**< voting cell region; NULL or "" for all */
    int32_t rotate_vector_data; /**< rotate vector and tensor point data (init: 0) */
    int32_t reserved32;
    int64_t reserved[4];
} mio_auto_align_opts;

/** How mio_auto_align posed the mesh. 256 bytes. */
typedef struct mio_auto_align_report {
    double matrix[16]; /**< row-major 4x4: input onto aligned coordinates */
    int32_t mode;      /**< MIO_AUTO_ALIGN_FACE or _AXIS */
    int32_t reserved32;
    double primary[3];   /**< input direction sent to -Z (face) or +Z (axis) */
    double secondary[3]; /**< input direction sent to +X */
    double share;        /**< the chosen pose's agreeing area share */
    double face_share;
    double axis_share;
    double opening_area;  /**< the opening's area added to the histogram */
    int64_t num_warnings; /**< see mio_auto_align_warnings() */
    int64_t reserved[4];
} mio_auto_align_report;

MIO_API void mio_auto_align_opts_init(mio_auto_align_opts* opts);
/**
 * Pose a scan from itself alone (roadmap 7.3.5): on its largest flat face, or a
 * cylinder on its axis. Returns the moved mesh (free with mio_mesh_free), or
 * NULL on failure. See doc/registration.md.
 */
MIO_API mio_mesh* mio_auto_align(const mio_mesh* mesh, const mio_auto_align_opts* opts,
                                 mio_auto_align_report* report);
/** The warnings of this thread's last auto_align call; string rule 5. */
MIO_API int64_t mio_auto_align_warnings(char* buf, int64_t buflen);

/** mio_point_normals_opts.orientation: propagate along a spanning tree, then outward. */
#define MIO_NORMALS_CONSISTENT 0
/** mio_point_normals_opts.orientation: towards `viewpoint`. */
#define MIO_NORMALS_VIEWPOINT 1
/** mio_point_normals_opts.orientation: each normal's largest component positive. */
#define MIO_NORMALS_NONE 2

/**
 * Options for mio_estimate_normals. Initialize through
 * mio_point_normals_opts_init(): k = 16, MIO_NORMALS_CONSISTENT, no variation.
 */
typedef struct mio_point_normals_opts {
    int64_t k;                /**< neighbours per plane fit (at least 2) */
    int32_t orientation;      /**< MIO_NORMALS_CONSISTENT, _VIEWPOINT or _NONE */
    int32_t record_variation; /**< nonzero also attaches normals:variation */
    double viewpoint[3];      /**< the point normals face, for MIO_NORMALS_VIEWPOINT */
    int64_t reserved[4];      /**< must be zero; room for additive growth */
} mio_point_normals_opts;

/** Initialize point-normal options (see mio_point_normals_opts). */
MIO_API void mio_point_normals_opts_init(mio_point_normals_opts* opts);

/**
 * Normals of a point cloud: a plane fitted to each point and its k nearest
 * neighbours, oriented per `opts->orientation`, as `normals` point data (unit
 * Float64 (n, 3); NaN where the neighbourhood spans no plane). Points, cells
 * and other arrays pass through. See doc/point_normals.md. `opts` NULL uses
 * the defaults; either count may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_estimate_normals(const mio_mesh* mesh, const mio_point_normals_opts* opts,
                                       int64_t* num_degenerate, int64_t* num_components);

/**
 * Options for mio_reconstruct_surface. Initialize through
 * mio_reconstruct_surface_opts_init(): normals "normals", k = 8, automatic
 * cell size and trim distance, normals estimated when absent (16 neighbours),
 * at most 20,000,000 band cells, the tangent-plane method.
 */
typedef struct mio_reconstruct_surface_opts {
    const char* normals;      /**< the normals' point data, or NULL for "normals" (borrowed) */
    int64_t k;                /**< tangent planes blended per lattice node (at least 1) */
    double cell_size;         /**< the lattice cell size, or 0 for automatic */
    int64_t resolution;       /**< cells along the longest axis when cell_size is 0; 0: spacing */
    double max_distance;      /**< Hoppe's trim distance, or 0 for automatic */
    int32_t estimate_normals; /**< nonzero estimates the normals when the array is absent */
    int32_t method;           /**< 0 tangent planes, 1 screened Poisson, 2 ball pivoting */
    int64_t normals_k;        /**< neighbours per normal fit, when estimated */
    int64_t max_cells;        /**< the most lattice cells, or octree leaves, to hold */
    int32_t depth;            /**< Poisson: the octree's finest level, 4 to 20 (0: 8) */
    int32_t num_radii;        /**< ball pivoting: entries of `radii` */
    double point_weight;      /**< Poisson: the samples' own weight (0: unscreened) */
    double samples_per_node;  /**< Poisson: samples a leaf holds before it splits (0: 1.5) */
    const double* radii;      /**< ball pivoting: the balls (NULL: 1.5, 3 and 6 spacings) */
} mio_reconstruct_surface_opts;

/** Initialize surface-reconstruction options (see mio_reconstruct_surface_opts). */
MIO_API void mio_reconstruct_surface_opts_init(mio_reconstruct_surface_opts* opts);

/** What mio_reconstruct_surface built. */
typedef struct mio_reconstruct_surface_report {
    int64_t num_samples;        /**< points with a finite, non-zero normal */
    double spacing;             /**< median distance to the 4th-nearest sample */
    double cell_size;           /**< the lattice cell size used */
    double max_distance;        /**< the trim distance used */
    int64_t num_lattice_points; /**< lattice nodes evaluated (the band's) */
    int64_t num_undefined;      /**< of which undefined (trimmed) */
    int64_t num_triangles;      /**< triangles in the surface */
    int64_t num_components;     /**< their edge-connected pieces */
    int32_t estimated_normals;  /**< 1 when the normals were estimated */
    int32_t depth;              /**< Poisson: the finest level of the octree */
    int64_t num_leaves;         /**< Poisson: leaves of the octree */
    int64_t num_unused;         /**< ball pivoting: samples no triangle uses */
    double iso_value;           /**< Poisson: the indicator's value the surface is cut at */
    double largest_radius;      /**< ball pivoting: the largest ball rolled */
} mio_reconstruct_surface_report;

/**
 * A triangle surface through an oriented point cloud, wound the way the normals
 * point. The default is the zero level set of the signed distance to the
 * samples' tangent planes (Hoppe et al. 1992), cut by marching tetrahedra on a
 * band of lattice cells about the samples. Method 1 is screened Poisson
 * reconstruction (Kazhdan and Hoppe 2013): closed, with point data
 * "reconstruct:density". Method 2 is ball pivoting (Bernardini et al. 1999):
 * triangles between the samples, which it keeps with their data. The result
 * holds points and one `triangle` block. See doc/reconstruct_surface.md. `opts`
 * NULL uses the defaults; `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_reconstruct_surface(const mio_mesh* mesh,
                                          const mio_reconstruct_surface_opts* opts,
                                          mio_reconstruct_surface_report* report);

/**
 * Options for mio_remesh_quads (roadmap 7.7.3; unreleased, after v18.0.0).
 * Initialize through mio_remesh_quads_opts_init(): backend "auto", automatic
 * target (half the triangles), the boundary kept, seed 0, at most 50,000,000
 * faces.
 */
typedef struct mio_remesh_quads_opts {
    const char* backend;  /**< "auto" or a quad remesher's name; NULL is "auto" (borrowed) */
    int64_t target_faces; /**< faces asked for; 0 takes half the input's triangles */
    int64_t max_cells;    /**< refuse a target or result of more faces */
    int32_t sharp;        /**< nonzero aligns with and keeps the sharp edges */
    int32_t boundary;     /**< nonzero keeps the boundary of an open surface */
    int32_t adaptive;     /**< nonzero lets the size follow the curvature (QuadriFlow) */
    int32_t dominant;     /**< nonzero allows triangles (Instant Meshes' quad-dominant mode) */
    int32_t seed;         /**< the program's random seed */
    int32_t reserved_pad; /**< must be zero */
    int64_t reserved[4];  /**< must be zero; room for additive growth */
} mio_remesh_quads_opts;

/** Initialize quad-remeshing options (see mio_remesh_quads_opts). */
MIO_API void mio_remesh_quads_opts_init(mio_remesh_quads_opts* opts);

/** What mio_remesh_quads built. */
typedef struct mio_remesh_quads_report {
    int64_t num_quads;
    int64_t num_triangles; /**< left among the quads (quad-dominant) */
    int64_t num_points;
    double min_scaled_jacobian; /**< the least of the quads' (Verdict's) */
    double mean_scaled_jacobian;
    double hausdorff_to_surface; /**< the two-sided distance to the input */
    /** The remesher that ran ("quadriflow", ...); static, valid for the
     *  library's lifetime. */
    const char* backend_name;
    int64_t reserved[4]; /**< zero; room for additive growth */
} mio_remesh_quads_report;

/**
 * Remesh a triangle surface into field-aligned quads through an installed
 * quad remesher, QuadriFlow or Instant Meshes, run as a separate process (never
 * in WebAssembly). The result holds a `quad` block, and a `triangle` block when
 * the remesher left any. No remesher installed, or none of the name asked,
 * fails with MIO_ERR_UNSUPPORTED naming the programs. See doc/remesh_quads.md.
 * `opts` NULL uses the defaults; `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_remesh_quads(const mio_mesh* mesh, const mio_remesh_quads_opts* opts,
                                   mio_remesh_quads_report* report);

/** The number of quad remeshers mio_remesh_quads takes by name (the installed
 *  "quadriflow" and "instant_meshes"), sorted; -1 on failure. */
MIO_API int64_t mio_quad_remesher_count(void);
/** Quad remesher name `index` (0-based); static, valid for the library's
 *  lifetime. NULL when out of range. */
MIO_API const char* mio_quad_remesher_name(int64_t index);

/**
 * Options for mio_cut_level_set and mio_cut_quadrature (doc/cut.md; unreleased,
 * after v18.1.0). Initialize through mio_cut_opts_init(): no level set yet,
 * the selection "<first> < 0", the whole cells inside kept, backend "auto",
 * degree 2, quadrature order 2, the parent ids written.
 */
typedef struct mio_cut_opts {
    const char* const* level_sets; /**< scalar point_data array names (borrowed) */
    int64_t num_level_sets;
    const double* planes; /**< six per plane: origin, then normal (borrowed) */
    int64_t num_planes;   /**< planes named plane0, plane1, ... */
    const char*
        selection;       /**< such as "phi < 0" or "a = 0 and b < 0"; NULL or "" is "<first> < 0" */
    const char* backend; /**< "auto", "lut" or "quadrays"; NULL is "auto" (borrowed) */
    int32_t include_uncut;     /**< nonzero keeps the whole cells inside the part */
    int32_t degree;            /**< quadrays: the pieces' Lagrange degree, 1 to 8 */
    int32_t triangulate;       /**< lut: nonzero splits the pieces into simplices */
    int32_t order;             /**< mio_cut_quadrature: the degree the rules integrate exactly */
    int32_t record_parent_ids; /**< nonzero writes cut:parent_cell / quadrature:parent_cell */
    int32_t reserved_pad;      /**< must be zero */
    int64_t reserved[4];       /**< must be zero; room for additive growth */
} mio_cut_opts;

/** Initialize cutting options (see mio_cut_opts). */
MIO_API void mio_cut_opts_init(mio_cut_opts* opts);

/** What mio_cut_level_set or mio_cut_quadrature did. */
typedef struct mio_cut_report {
    int64_t num_cells;       /**< input cells of the cut dimension */
    int64_t num_cut_cells;   /**< of them, those a level set crosses */
    int64_t num_uncut_cells; /**< of them, those wholly in the part */
    int64_t num_pieces;      /**< mio_cut_level_set: output cells */
    int64_t num_rules;       /**< mio_cut_quadrature: rules (cell pieces covered) */
    int64_t num_points;      /**< mio_cut_quadrature: quadrature points */
    double measure;          /**< the part's volume, area or length (the weights' sum) */
    int32_t dimension;       /**< of the part: the cells' or one less */
    int32_t reserved_pad;    /**< zero */
    /** The backend that ran ("lut" or "quadrays"); static, valid for the
     *  library's lifetime. */
    const char* backend_name;
    int64_t reserved[4]; /**< zero; room for additive growth */
} mio_cut_report;

/**
 * The part of a mesh that level sets select, through CutCells: the pieces of
 * the cells they cross on one side of them or on their zero sets, and with
 * include_uncut the whole cells inside; point data interpolated, cell data and
 * cell regions carried from each piece's parent, `cut:parent_cell` and
 * `cut:cut` cell data. A build without CutCells fails with
 * MIO_ERR_UNSUPPORTED naming MESHIOPLUSPLUS_WITH_CUTCELLS. See doc/cut.md.
 * `opts` NULL uses the defaults (and so fails: it names no level set);
 * `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_cut_level_set(const mio_mesh* mesh, const mio_cut_opts* opts,
                                    mio_cut_report* report);

/**
 * Quadrature rules of degree `order` on that part: a mesh of one `vertex` per
 * point at its physical position, with point data `quadrature:weight`,
 * `quadrature:reference`, `quadrature:rule` and `quadrature:parent_cell`.
 * Fails as mio_cut_level_set does.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_cut_quadrature(const mio_mesh* mesh, const mio_cut_opts* opts,
                                     mio_cut_report* report);

/** 1 when this library carries CutCells (the cut operations work), else 0. */
MIO_API int32_t mio_has_cutcells(void);

/** What mio_convex_hull built. */
typedef struct mio_hull_report {
    int32_t dimension;    /**< the dimension used, 2 or 3 */
    int32_t reserved_pad; /**< zero */
    int64_t num_vertices; /**< hull vertices (extreme points) */
    int64_t num_facets;   /**< triangles (3-D) or edges (2-D) */
    double area;          /**< 2-D: enclosed area; 3-D: surface area */
    double volume;        /**< 3-D: enclosed volume; 2-D: 0 */
    double perimeter;     /**< 2-D: perimeter; 3-D: 0 */
    int64_t reserved[4];  /**< zero; room for additive growth */
} mio_hull_report;

/**
 * The convex hull of a mesh's points (its cells are ignored): a closed
 * outward-wound `triangle` surface in 3-D, a counter-clockwise `line` loop of
 * the x, y coordinates in 2-D. The output holds the extreme points alone with
 * their point data and `hull:point_id` (Int64, the 0-based input point).
 * `dimension` is 2, 3, or 0 to decide from the points. See doc/hull.md.
 * `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure
 *         (MIO_ERR_INVALID_ARG for collinear/coplanar points).
 */
MIO_API mio_mesh* mio_convex_hull(const mio_mesh* mesh, int32_t dimension, mio_hull_report* report);

/**
 * The Delaunay triangulation of a mesh's points in the x, y plane: every input
 * point kept (with its z and point data), one counter-clockwise `triangle`
 * block. A point coinciding in x, y with an earlier one is in no triangle.
 * See doc/hull.md. Any count may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_delaunay_2d(const mio_mesh* mesh, int64_t* num_triangles,
                                  int64_t* num_duplicates, int64_t* num_boundary);

/** Options for mio_delaunay_2d_ex; initialize through mio_delaunay_2d_opts_init(). */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_delaunay_2d_opts {
    double max_size;     /**< refine until no edge is longer; 0 does not (default) */
    double min_angle;    /**< refine until no angle is under this, degrees; 0 does not (default) */
    double alpha;        /**< keep triangles of circumradius at most this; 0 keeps all (default) */
    int64_t max_points;  /**< the most points the refinement may add (1000000) */
    int32_t constraints; /**< nonzero: recover the mesh's `line` cells as edges */
    int32_t reserved32;  /**< must be zero */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_delaunay_2d_opts;

MIO_API void mio_delaunay_2d_opts_init(mio_delaunay_2d_opts* opts);

/** What mio_delaunay_2d_ex built. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_delaunay_2d_report {
    int64_t num_triangles;
    int64_t num_duplicates;
    int64_t num_boundary;         /**< points on the boundary of the triangles kept */
    int64_t num_trimmed;          /**< triangles alpha took away */
    int64_t num_unused;           /**< distinct input points in no triangle */
    int64_t num_constraint_edges; /**< edges of the `line` block */
    int64_t num_added;            /**< points the refinement added, after the input's */
    int64_t num_forced;           /**< triangles off target at a small input angle */
    int64_t num_unresolved;       /**< triangles off target for another reason (max_points) */
    double least_angle;           /**< degrees */
    double longest_edge;
    int64_t reserved[5]; /**< zero */
} mio_delaunay_2d_report;

/**
 * mio_delaunay_2d, then in this order: the `line` cells recovered as edges, the
 * triangles of circumradius beyond `alpha` taken away, and the rest refined to
 * `min_angle` and `max_size`. `opts` and `report` may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_delaunay_2d_ex(const mio_mesh* mesh, const mio_delaunay_2d_opts* opts,
                                     mio_delaunay_2d_report* report);

/** What mio_delaunay_3d built. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_delaunay_3d_report {
    int64_t num_tetrahedra;
    int64_t num_duplicates;
    int64_t num_trimmed;            /**< tetrahedra alpha took away */
    int64_t num_unused;             /**< distinct points in no tetrahedron */
    int64_t num_hull_facets;        /**< triangles of the convex hull */
    int64_t num_boundary_facets;    /**< triangles bounding the tetrahedra kept */
    int64_t num_open_edges;         /**< ... whose edges one of them has, */
    int64_t num_non_manifold_edges; /**< ... or more than two */
    double volume;
    int64_t reserved[7]; /**< zero */
} mio_delaunay_3d_report;

/**
 * The Delaunay tetrahedra of a mesh's points: every input point kept with its
 * data, one positively oriented `tetra` block over their convex hull. With
 * `alpha` > 0 only the tetrahedra of circumradius at most `alpha` stay. The
 * result does not depend on the order of the points. See doc/hull.md. `report`
 * may be NULL.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure
 *         (MIO_ERR_INVALID_ARG for coplanar points).
 */
MIO_API mio_mesh* mio_delaunay_3d(const mio_mesh* mesh, double alpha,
                                  mio_delaunay_3d_report* report);

/**
 * Options for mio_geodesic_distance. Initialize through
 * mio_geodesic_opts_init(); give `sources`, `source_region` or both.
 */
typedef struct mio_geodesic_opts {
    const int64_t* sources;    /**< source point ids, 0-based (borrowed); may be NULL */
    int64_t num_sources;       /**< entries of `sources` */
    const char* source_region; /**< a region whose points are sources too; NULL or "" for none */
    double time_factor;        /**< heat time = time_factor * h^2, h the mean edge (default 1) */
    double tolerance;          /**< relative tolerance of both solves (default 1e-10) */
    int64_t max_iterations;    /**< iteration cap of each solve; 0 picks one (default) */
    /** nonzero solves on the intrinsic Delaunay triangulation (see mio_intrinsic_delaunay) */
    int64_t intrinsic_delaunay;
    int64_t reserved[5]; /**< must be zero; room for additive growth */
} mio_geodesic_opts;

/** Initialize geodesic options: no source, time factor 1, tolerance 1e-10. */
MIO_API void mio_geodesic_opts_init(mio_geodesic_opts* opts);

/** What mio_geodesic_distance did. */
typedef struct mio_geodesic_report {
    int64_t num_sources;        /**< distinct source points */
    int64_t num_unreached;      /**< points given NaN: in no triangle, or a sourceless piece */
    int64_t num_degenerate;     /**< zero-area triangles left out */
    int64_t heat_iterations;    /**< sweeps of the heat solve */
    int64_t poisson_iterations; /**< conjugate-gradient iterations of the Poisson solve */
    double max_distance;        /**< the largest finite distance */
    double time_step;           /**< the heat time used */
    int32_t converged;          /**< zero when a solve hit its cap */
    int32_t reserved_pad;       /**< must be zero */
    int64_t reserved[4];        /**< must be zero; room for additive growth */
} mio_geodesic_report;

/**
 * Geodesic distance on a triangle surface by the heat method: the mesh with
 * point_data "geodesic:distance", the distance along the surface to the
 * nearest source (NaN for a point in no triangle or a piece with no source).
 * The surface is the mesh's triangle blocks; a volume, quad, polygon or
 * higher-order cell is refused. See doc/geodesic.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_geodesic_distance(const mio_mesh* mesh, const mio_geodesic_opts* opts,
                                        mio_geodesic_report* report);

/** Options for mio_parameterize. Initialize through mio_parameterize_opts_init(). */
typedef struct mio_parameterize_opts {
    double padding;          /**< gap between charts, a fraction of sqrt(area) (default 0.02) */
    int64_t max_depth;       /**< how many times a piece that does not flatten may be halved (8) */
    double max_stretch;      /**< a chart stretched more is halved again (default 2; >= 1) */
    int32_t method;          /**< 0 LSCM (default), 1 SLIM: less stretch, never a flip */
    int32_t pack_method;     /**< 0 shelves (default), 1 skyline: tighter, charts turned */
    int64_t slim_iterations; /**< SLIM's steps a chart (0: 20) */
    int64_t reserved[3];     /**< must be zero; room for additive growth */
} mio_parameterize_opts;

/** Initialize parameterize options: padding 0.02, depth 8, stretch 2, LSCM, shelves. */
MIO_API void mio_parameterize_opts_init(mio_parameterize_opts* opts);

/** What mio_parameterize did. */
typedef struct mio_parameterize_report {
    int64_t num_charts;  /**< charts in the atlas */
    int64_t num_flipped; /**< triangles flipped in the plane (0 unless a piece folded at the cap) */
    int64_t num_seam_points;   /**< points added on seams */
    double stretch;            /**< area-weighted L2 stretch (1 keeps lengths) */
    double packing_efficiency; /**< fraction of the unit square the triangles cover */
    double distortion;   /**< area-weighted symmetric Dirichlet energy over its least (1 rigid) */
    int64_t reserved[2]; /**< zero; room for additive growth */
} mio_parameterize_report;

/**
 * A UV atlas of a triangle surface: the mesh with point_data "uv" (two texture
 * coordinates per point in the unit square), split at the seams
 * ("parameterize:parent_point" names each point's input point; the first copy
 * keeps its index), and cell_data "parameterize:chart". The surface is the
 * mesh's triangle blocks; a volume, quad, polygon or higher-order cell is
 * refused. See doc/parameterize.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_parameterize(const mio_mesh* mesh, const mio_parameterize_opts* opts,
                                   mio_parameterize_report* report);

/* ------------------------------------------------------------------------- */
/* Data operations                                                           */
/*                                                                           */
/* These act on a mesh's point_data / cell_data / field_data arrays rather    */
/* than on its geometry, which they never modify. Each returns a NEW mesh     */
/* (free it with mio_mesh_free) or NULL on failure; see mio_last_error().     */
/*                                                                           */
/* Name lists cross as an array of C strings plus an explicit count (the same */
/* convention as mio_merge), not NULL-terminated -- easier for Fortran to     */
/* build. Passing count == 0 means "every array at that location" for the     */
/* averaging and conditioning entry points.                                   */
/*                                                                           */
/* Documented flat-ABI gap: the combined data_manage (keep + drop + rename in */
/* one call) is not exposed, since an array-of-triples-of-enum-and-two-string */
/* parameter is unwieldy and the three primitives below compose to the same   */
/* effect. Likewise point/cell SETS never reach the C++ core at all.           */
/* ------------------------------------------------------------------------- */

/** Which of a mesh's three data maps an array lives in. */
typedef enum mio_data_location {
    MIO_DATA_POINT = 0, /**< point_data -- one row per mesh point */
    MIO_DATA_CELL = 1,  /**< cell_data -- one array per cell block */
    MIO_DATA_FIELD = 2  /**< field_data -- mesh-global */
} mio_data_location;

/** Weighting for mio_data_cell_to_point. */
typedef enum mio_cell_point_weight {
    MIO_WEIGHT_UNIFORM = 0, /**< every incident cell contributes equally */
    MIO_WEIGHT_MEASURE = 1  /**< weight by |cell measure| (length/area/volume) */
} mio_cell_point_weight;

/** Conditioning transform for mio_data_condition. */
typedef enum mio_condition_mode {
    MIO_COND_CLAMP = 0,      /**< x -> min(max(x, lo), hi) */
    MIO_COND_NORMALIZE = 1,  /**< map the array's [min,max] onto [lo,hi] */
    MIO_COND_STANDARDIZE = 2 /**< (x - mean) / stddev */
} mio_condition_mode;

/** Whether conditioning treats components independently or by row magnitude. */
typedef enum mio_condition_scope {
    MIO_SCOPE_COMPONENT = 0, /**< each trailing component independently */
    MIO_SCOPE_MAGNITUDE = 1  /**< by row magnitude; direction preserved */
} mio_condition_scope;

/** What reaches the output for non-finite (NaN/inf) values. They are ALWAYS
 *  excluded from reductions regardless of this setting. */
typedef enum mio_nan_policy {
    MIO_NAN_IGNORE = 0,  /**< pass through unchanged */
    MIO_NAN_REPLACE = 1, /**< substitute the caller's replacement value */
    MIO_NAN_FAIL = 2     /**< fail with MIO_ERR_INVALID_ARG */
} mio_nan_policy;

/**
 * Drop the named data arrays at one location.
 * @param mesh           input mesh (unmodified).
 * @param location       which data map to drop from.
 * @param names          array of `count` names.
 * @param count          number of entries in `names`.
 * @param ignore_missing non-zero to skip names that do not exist.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_drop(const mio_mesh* mesh, mio_data_location location,
                                const char* const* names, int64_t count, int ignore_missing);

/**
 * Keep only the named data arrays at one location, dropping the rest there.
 * The other two locations are left untouched; `count == 0` drops everything at
 * `location`.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_keep(const mio_mesh* mesh, mio_data_location location,
                                const char* const* names, int64_t count, int ignore_missing);

/**
 * Rename one data array, preserving its values, dtype and shape.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_rename(const mio_mesh* mesh, mio_data_location location,
                                  const char* from_name, const char* to_name);

/** Point/cell region-backed sets -> scalar Int64 data on a new mesh. NULL
 * data_name joins set names with join_char (NULL means "-"). order/count may
 * specify every set name exactly once; count=0 uses native region-name order.
 * Later overlapping sets win, uncovered rows are -1; side regions remain.
 * Free the result with mio_mesh_free; NULL indicates failure. */
MIO_API mio_mesh* mio_sets_to_data(const mio_mesh* mesh, mio_data_location location,
                                   const char* data_name, const char* join_char,
                                   const char* const* order, int64_t count);
/** Scalar integer point/cell data -> region-backed sets on a new mesh.
 * Removes key; geometry, unrelated data and property sets survive.
 * Free the result with mio_mesh_free; NULL indicates failure. */
MIO_API mio_mesh* mio_data_to_sets(const mio_mesh* mesh, mio_data_location location,
                                   const char* key);

/**
 * Average point_data onto the cells: each cell's value is the mean over its own
 * nodes. The output is always Float64. `count == 0` converts every point_data
 * array.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_point_to_cell(const mio_mesh* mesh, const char* const* names,
                                         int64_t count, const char* suffix);

/**
 * Average cell_data onto the points: each point's value is the (optionally
 * measure-weighted) mean over the incident cells. A point touched by no cell
 * gets NaN. The output is always Float64.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_cell_to_point(const mio_mesh* mesh, const char* const* names,
                                         int64_t count, mio_cell_point_weight weight,
                                         const char* suffix);

/**
 * Evaluate an elementwise expression over the arrays at `location` and store
 * the result there as `output_name`.
 *
 * The grammar accepts + - * / unary minus, parentheses, numeric literals,
 * array names, and the functions abs, sqrt, min, max and norm. Nothing else is
 * evaluated -- there is no arbitrary-code path.
 * @param mesh        input mesh (unmodified).
 * @param expression  the expression text.
 * @param location    where operands are looked up and the result is stored.
 * @param output_name name of the new array (required).
 * @param overwrite   non-zero to allow replacing an existing array.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_calc(const mio_mesh* mesh, const char* expression,
                                mio_data_location location, const char* output_name, int overwrite);

/**
 * Condition the values of the selected data arrays (clamp / normalize /
 * standardize). For cell_data the statistics are computed jointly across all
 * cell blocks. `count == 0` conditions every array at `location`.
 * @param lo,hi           clamp bounds, or the normalize target range.
 * @param nan_replacement used when `nan_policy` is MIO_NAN_REPLACE.
 * @param suffix          NULL or "" replaces in place; otherwise the result is
 *                        stored as name+suffix.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_data_condition(const mio_mesh* mesh, mio_data_location location,
                                     const char* const* names, int64_t count,
                                     mio_condition_mode mode, double lo, double hi,
                                     mio_condition_scope scope, mio_nan_policy nan_policy,
                                     double nan_replacement, const char* suffix);

/** Which invariant(s) mio_tensor_invariants computes; OR together. */
typedef enum mio_tensor_invariant {
    MIO_TINV_MISES = 1,        /**< von Mises equivalent */
    MIO_TINV_PRINCIPAL = 2,    /**< eigenvalues, ascending */
    MIO_TINV_HYDROSTATIC = 4,  /**< mean of the diagonal */
    MIO_TINV_DEVIATORIC = 8,   /**< input minus hydrostatic on the diagonal */
    MIO_TINV_ALL = 15,         /**< the four flags above (also 0 defaults to this) */
    MIO_TINV_TRACE = 16,       /**< xx + yy + zz of the tensor as given (opt-in) */
    MIO_TINV_DETERMINANT = 32, /**< det of the 3x3 as given (opt-in) */
    MIO_TINV_INVARIANTS = 64,  /**< I1, I2, I3, three components (opt-in) */
    MIO_TINV_INVERSE = 128,    /**< adj(A)/det(A) in the input's width; NaN if det == 0 (opt-in) */
    MIO_TINV_EIGENVECTORS =
        256 /**< unit eigenvectors of the symmetric part, 9 components (opt-in) */
} mio_tensor_invariant;

/**
 * von Mises / principal / hydrostatic / deviatoric fields (and, opt-in, trace,
 * determinant, invariants and inverse) of a symmetric
 * (6-component, `xx yy zz xy yz zx`) or general 3x3 (9-component, row-major)
 * tensor array. `mises`/`principal` use the symmetric part of a 9-component
 * input. `count == 0` processes every 6- or 9-component array at `location`
 * (field_data is rejected: it has no per-row tensor to reduce).
 * @param outputs    a bitwise OR of mio_tensor_invariant flags, or 0 for
 *                   MIO_TINV_ALL.
 * @param prefix     NULL or "" for none; prepended to every output name.
 * @param suffix     NULL or "" for none; appended after the invariant's own
 *                   name segment (`prefix + name + "_mises" + suffix`, etc.).
 * @param overwrite  non-zero to allow replacing an existing array of the
 *                   target name; zero fails instead.
 * @return a new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_tensor_invariants(const mio_mesh* mesh, mio_data_location location,
                                        const char* const* names, int64_t count, int outputs,
                                        const char* prefix, const char* suffix, int overwrite);

/** Opaque per-array data summary. Destroy with mio_data_info_free(). */
typedef struct mio_data_info mio_data_info;

/** Fixed-size summary of one data array (see mio_data_info_entry). Per-component
 *  statistics are retrieved separately with mio_data_info_component(). */
typedef struct mio_data_array_info {
    int location;            /**< a mio_data_location */
    int dtype;               /**< a mio_dtype, as stored */
    int64_t num_blocks;      /**< cell_data: number of cell blocks; else 1 */
    int64_t num_entries;     /**< rows: points / cells over all blocks / length */
    int64_t num_components;  /**< product of the trailing dimensions */
    int64_t num_values;      /**< num_entries * num_components */
    double min;              /**< over finite values; NaN when there are none */
    double max;              /**< over finite values; NaN when there are none */
    double mean;             /**< over finite values; NaN when there are none */
    int64_t num_nan;         /**< count of NaN values */
    int64_t num_inf;         /**< count of +/-inf values */
    int64_t num_finite;      /**< count of finite values */
    int inconsistent_blocks; /**< cell_data blocks disagree in component count */
} mio_data_array_info;

/**
 * Summarize every data array a mesh carries (read-only).
 * @return a result handle (free with mio_data_info_free), or NULL on failure.
 */
MIO_API mio_data_info* mio_data_info_create(const mio_mesh* mesh);

/** @return the number of arrays described, or -1 on error. */
MIO_API int64_t mio_data_info_count(const mio_data_info* info);

/**
 * Copy the `index`-th array's name into `buf`.
 * @return the required length excluding the NUL (so a value >= buflen means the
 *         name was truncated), or -1 on error.
 */
MIO_API int64_t mio_data_info_name(const mio_data_info* info, int64_t index, char* buf,
                                   int64_t buflen);

/** Fill `out` with the `index`-th array's summary. */
MIO_API mio_status mio_data_info_entry(const mio_data_info* info, int64_t index,
                                       mio_data_array_info* out);

/**
 * Per-component statistics of the `index`-th array. Any out pointer may be NULL.
 * @param comp component index, in [0, num_components).
 */
MIO_API mio_status mio_data_info_component(const mio_data_info* info, int64_t index, int64_t comp,
                                           double* min, double* max, double* mean);

/** Destroy a summary handle. Safe to call with NULL. */
MIO_API void mio_data_info_free(mio_data_info* info);

/** Opaque cell-measure-weighted field-integration report. Destroy with
 *  mio_data_integrate_free(). See meshioplusplus::data_integrate. */
typedef struct mio_data_integrate mio_data_integrate;

/** Fixed-size summary of one array's or one region's reduction (see
 *  mio_data_integrate_entry / mio_data_integrate_region_entry). Per-component
 *  totals are retrieved separately with mio_data_integrate_component /
 *  mio_data_integrate_region_component. */
typedef struct mio_field_integral_info {
    int64_t num_components; /**< product of the trailing dimensions */
    int64_t num_cells;      /**< cells with a computable measure */
    int64_t num_skipped;    /**< cells excluded: unmeasurable geometry */
} mio_field_integral_info;

/**
 * Cell-measure-weighted total/mean of one or more cell_data arrays, for the
 * whole mesh and independently for every named Cell region -- gradient's
 * integration counterpart. A point_data-only name fails, naming
 * point_data_to_cell_data (CLI `data to-cell`) as the fix.
 * @param names array names to integrate, or NULL for every cell_data array.
 * @param count length of names; ignored when names is NULL.
 * @return a result handle (free with mio_data_integrate_free), or NULL on
 *         failure.
 */
MIO_API mio_data_integrate* mio_data_integrate_create(const mio_mesh* mesh,
                                                      const char* const* names, int64_t count);

/** @return the number of arrays described, or -1 on error. */
MIO_API int64_t mio_data_integrate_count(const mio_data_integrate* result);

/**
 * Copy the `index`-th array's name into `buf`.
 * @return the required length excluding the NUL (so a value >= buflen means the
 *         name was truncated), or -1 on error.
 */
MIO_API int64_t mio_data_integrate_name(const mio_data_integrate* result, int64_t index, char* buf,
                                        int64_t buflen);

/** Fill `out` with the `index`-th array's whole-mesh summary. */
MIO_API mio_status mio_data_integrate_entry(const mio_data_integrate* result, int64_t index,
                                            mio_field_integral_info* out);

/**
 * Per-component whole-mesh totals of the `index`-th array. Any out pointer
 * may be NULL.
 * @param comp component index, in [0, num_components).
 */
MIO_API mio_status mio_data_integrate_component(const mio_data_integrate* result, int64_t index,
                                                int64_t comp, double* total, double* mean,
                                                double* domain_measure, int64_t* num_nan);

/** @return the number of named Cell regions reported for the `index`-th
 *          array, or -1 on error. */
MIO_API int64_t mio_data_integrate_region_count(const mio_data_integrate* result, int64_t index);

/** Copy the `index`-th array's `region`-th region name into `buf`.
 * @return the required length excluding the NUL, or -1 on error. */
MIO_API int64_t mio_data_integrate_region_name(const mio_data_integrate* result, int64_t index,
                                               int64_t region, char* buf, int64_t buflen);

/** Fill `out` with the `index`-th array's `region`-th region summary. */
MIO_API mio_status mio_data_integrate_region_entry(const mio_data_integrate* result, int64_t index,
                                                   int64_t region, mio_field_integral_info* out);

/** Per-component totals of the `index`-th array's `region`-th region. Any out
 *  pointer may be NULL. */
MIO_API mio_status mio_data_integrate_region_component(const mio_data_integrate* result,
                                                       int64_t index, int64_t region, int64_t comp,
                                                       double* total, double* mean,
                                                       double* domain_measure, int64_t* num_nan);

/** Destroy a result handle. Safe to call with NULL. */
MIO_API void mio_data_integrate_free(mio_data_integrate* result);

/**
 * Renumber a mesh (RCM / Morton / Hilbert) as a pure permutation of node and
 * element indices, to reduce sparse-matrix bandwidth / improve cache locality.
 * @param mesh   input mesh.
 * @param method "rcm", "morton", or "hilbert".
 * @return a result handle (free with mio_reorder_result_free), or NULL on
 *         failure (see mio_last_error()).
 */
MIO_API mio_reorder_result* mio_reorder(const mio_mesh* mesh, const char* method);

/**
 * Borrow the renumbered mesh from a reorder result. The returned handle is
 * owned by the result: valid until mio_reorder_result_free(result); do NOT
 * pass it to mio_mesh_free().
 * @param result a reorder result.
 * @return the renumbered mesh, or NULL if `result` is NULL.
 */
MIO_API const mio_mesh* mio_reorder_result_mesh(const mio_reorder_result* result);

/**
 * Zero-copy borrow of the node permutation (int64, shape (num_points,),
 * old index -> new index). The pointer is valid until the result is freed.
 * Any out-param may be NULL.
 * @param result a reorder result.
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives num_points.
 */
MIO_API mio_status mio_reorder_result_node_perm(const mio_reorder_result* result, const void** data,
                                                mio_dtype* dtype, int64_t* n);

/**
 * Number of per-block cell permutations in a reorder result (equal to the
 * number of cell blocks of the mesh).
 * @param result a reorder result.
 * @return the block count, or -1 on error (see mio_last_error()).
 */
MIO_API int64_t mio_reorder_result_num_cell_perms(const mio_reorder_result* result);

/**
 * Zero-copy borrow of cell block `block`'s cell permutation (int64, shape
 * (num_cells_in_block,), old index -> new index). Any out-param may be NULL.
 * @param result a reorder result.
 * @param block  cell-block index in [0, mio_reorder_result_num_cell_perms).
 * @param data   receives a pointer into result-owned int64 memory.
 * @param dtype  receives MIO_INT64.
 * @param n      receives the block's cell count.
 */
MIO_API mio_status mio_reorder_result_cell_perm(const mio_reorder_result* result, int64_t block,
                                                const void** data, mio_dtype* dtype, int64_t* n);

/**
 * Transfer ownership of the renumbered mesh out of the result. Afterwards the
 * result no longer owns a mesh (its borrowed accessor yields an empty mesh).
 * @param result a reorder result.
 * @return a new owning mesh handle (free it with mio_mesh_free), or NULL on error.
 */
MIO_API mio_mesh* mio_reorder_result_take_mesh(mio_reorder_result* result);

/** Free a reorder result (and its owned mesh and permutation arrays). */
MIO_API void mio_reorder_result_free(mio_reorder_result* result);

/**
 * Connectivity bandwidth: the maximum over all cells of (max node index - min
 * node index) within a cell. A before/after measure of a reordering.
 * @param mesh input mesh.
 * @return the bandwidth (0 for a node-less mesh), or -1 on error.
 */
MIO_API int64_t mio_compute_bandwidth(const mio_mesh* mesh);

/**
 * Compare two meshes and produce a structured report. Compares points, cell
 * blocks (types + counts + connectivity), and point/cell/field data within the
 * tolerance abs_err <= atol + rtol*|expected| (expected taken from mesh `a`).
 * Named point_sets/cell_sets are NOT compared (they never reach the C++ core).
 * @param a         first ("expected") mesh.
 * @param b         second mesh.
 * @param atol      absolute tolerance.
 * @param rtol      relative tolerance.
 * @param unordered nonzero to match points by spatial proximity (tolerant to a
 *                  shuffled node order) instead of by index.
 * @param out       receives a new result handle (free with mio_diff_result_free).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_diff(const mio_mesh* a, const mio_mesh* b, double atol, double rtol,
                            int unordered, mio_diff_result** out);

/**
 * Convenience boolean: are two meshes equal within tolerance? (verdict is not
 * MIO_DIFF_DIFFERENT). Named sets are not considered.
 * @param a,b       the meshes to compare.
 * @param atol,rtol tolerances.
 * @param unordered nonzero for proximity node matching.
 * @param out_equal receives 1 (equal) or 0 (different).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_meshes_equal(const mio_mesh* a, const mio_mesh* b, double atol, double rtol,
                                    int unordered, int* out_equal);

/** Overall verdict of a diff result (MIO_DIFF_DIFFERENT on a NULL result). */
MIO_API mio_diff_verdict mio_diff_result_verdict(const mio_diff_result* result);

/**
 * Points comparison summary from a diff result. Any out-param may be NULL.
 * @param result        a diff result.
 * @param max_abs_error largest absolute coordinate error.
 * @param max_rel_error largest relative coordinate error.
 * @param worst_index   flat index of the worst-offending coordinate, or -1.
 * @param num_exceeding number of coordinates beyond tolerance.
 * @return MIO_OK, or an error status.
 */
MIO_API mio_status mio_diff_result_point_summary(const mio_diff_result* result,
                                                 double* max_abs_error, double* max_rel_error,
                                                 int64_t* worst_index, int64_t* num_exceeding);

/** Number of per-block comparisons in a diff result (-1 on a NULL result). */
MIO_API int64_t mio_diff_result_num_block_diffs(const mio_diff_result* result);

/**
 * One block comparison from a diff result. Any out-param may be NULL.
 * @param result             a diff result.
 * @param block              block index in [0, mio_diff_result_num_block_diffs).
 * @param type_mismatch      set to 1 if the two blocks have different cell types.
 * @param count_mismatch     set to 1 if they have different cell counts.
 * @param conn_mismatch_count number of cells whose connectivity differs.
 * @return MIO_OK, MIO_ERR_NOT_FOUND if `block` is out of range, else an error.
 */
MIO_API mio_status mio_diff_result_block(const mio_diff_result* result, int64_t block,
                                         int* type_mismatch, int* count_mismatch,
                                         int64_t* conn_mismatch_count);

/** Free a diff result. */
MIO_API void mio_diff_result_free(mio_diff_result* result);

/* ---------------------------------------------------------------------
 * Building a mesh (setters -- all COPY caller memory)
 * --------------------------------------------------------------------- */

/**
 * Assign the point coordinates, replacing any previous ones.
 * @param dtype      MIO_FLOAT32 or MIO_FLOAT64; stored as given.
 * @param num_points number of points.
 * @param dim        coordinates per point (usually 2 or 3).
 * @param xyz        row-major `(num_points, dim)` buffer.
 */
MIO_API mio_status mio_mesh_set_points(mio_mesh* mesh, mio_dtype dtype, int64_t num_points,
                                       int64_t dim, const void* xyz);

/**
 * Append one homogeneous cell block.
 * @param cell_type      meshio type name (e.g. "triangle", "tetra10").
 * @param num_cells      number of cells in the block.
 * @param nodes_per_cell nodes per cell (must match the type's fixed count
 *                       when it has one).
 * @param dtype          MIO_INT32 or MIO_INT64; widened to int64 internally
 *                       (the core's connectivity type).
 * @param connectivity   row-major `(num_cells, nodes_per_cell)` buffer of
 *                       0-based point indices.
 */
MIO_API mio_status mio_mesh_add_cell_block(mio_mesh* mesh, const char* cell_type, int64_t num_cells,
                                           int64_t nodes_per_cell, mio_dtype dtype,
                                           const void* connectivity);

/**
 * Append one 1-level ragged (jagged polygon) cell block, in flat CSR form.
 *
 * @param cell_type   meshio type name, e.g. "polygon" or "polygon2".
 * @param num_cells   number of cells in the block.
 * @param row_offsets `num_cells + 1` entries: each cell's start index into
 *                    `nodes`. Must be non-decreasing, start at 0 and end at
 *                    `num_nodes`, so cell `c`'s node ids are
 *                    `nodes[row_offsets[c] .. row_offsets[c + 1])`.
 * @param nodes       every row's 0-based node ids concatenated.
 * @param num_nodes   length of `nodes`.
 *
 * Both arrays are int64 -- unlike mio_mesh_add_cell_block there is no `dtype`
 * parameter. A CSR pair is two arrays that must agree, one dtype covering both
 * invites the wrong pairing and two doubles the arity for no real gain; offsets
 * are inherently int64-ranged; and the int32 path on the rectangular setter
 * exists because numpy/Fortran meshes commonly *are* int32 rectangular, which a
 * hand-built CSR is not. Widen int32 ragged data once into a scratch buffer.
 */
MIO_API mio_status mio_mesh_add_polygon_block(mio_mesh* mesh, const char* cell_type,
                                              int64_t num_cells, const int64_t* row_offsets,
                                              const int64_t* nodes, int64_t num_nodes);

/**
 * Append one 2-level ragged (polyhedron) cell block, in flat CSR form: each
 * cell is a list of faces, each face a list of node ids.
 *
 * @param cell_type    meshio type name, e.g. "polyhedron" or "polyhedron12".
 * @param num_cells    number of cells in the block.
 * @param cell_offsets `num_cells + 1` entries: each cell's start index into the
 *                     FACE list (not into `nodes`), ending at `num_faces`.
 * @param num_faces    total number of faces across every cell.
 * @param face_offsets `num_faces + 1` entries: each face's start index into
 *                     `nodes`, ending at `num_nodes`.
 * @param nodes        every face's 0-based node ids concatenated.
 * @param num_nodes    length of `nodes`.
 *
 * So face `f` of cell `c` spans
 * `nodes[face_offsets[cell_offsets[c] + f] .. face_offsets[cell_offsets[c] + f + 1])`.
 * This is exactly the shape the JS API calls `{data, faceOffsets, cellOffsets}`.
 *
 * Faces should be wound so their right-hand normal points out of the cell, but
 * meshio++ does not require it: the geometric kernels repair an inconsistent
 * winding rather than rejecting it. See doc/polyhedra.md.
 */
MIO_API mio_status mio_mesh_add_polyhedron_block(mio_mesh* mesh, const char* cell_type,
                                                 int64_t num_cells, const int64_t* cell_offsets,
                                                 int64_t num_faces, const int64_t* face_offsets,
                                                 const int64_t* nodes, int64_t num_nodes);

/**
 * Attach a named per-point data array. `shape[0]` must equal the number of
 * points (e.g. `{num_points}` for a scalar field, `{num_points, 3}` for a
 * vector field).
 */
MIO_API mio_status mio_mesh_add_point_data(mio_mesh* mesh, const char* name, mio_dtype dtype,
                                           int32_t ndim, const int64_t* shape, const void* data);

/**
 * Append one per-cell-block array to the named cell-data field: call once per
 * cell block, in block order, after adding the blocks (`shape[0]` must equal
 * that block's cell count).
 */
MIO_API mio_status mio_mesh_append_cell_data(mio_mesh* mesh, const char* name, mio_dtype dtype,
                                             int32_t ndim, const int64_t* shape, const void* data);

/** Attach a named mesh-level (field) data array of arbitrary shape. */
MIO_API mio_status mio_mesh_add_field_data(mio_mesh* mesh, const char* name, mio_dtype dtype,
                                           int32_t ndim, const int64_t* shape, const void* data);

/* ---------------------------------------------------------------------
 * Reading a mesh back (getters -- zero-copy, see rule 3)
 * --------------------------------------------------------------------- */

/** @return the number of points, or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_num_points(const mio_mesh* mesh);

/** @return coordinates per point (usually 2 or 3), or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_point_dim(const mio_mesh* mesh);

/** Borrow the `(num_points, point_dim)` row-major coordinate buffer. */
MIO_API mio_status mio_mesh_get_points(const mio_mesh* mesh, const void** data, mio_dtype* dtype);

/** @return the number of cell blocks, or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_num_cell_blocks(const mio_mesh* mesh);

/**
 * Describe cell block `block`. Any out-param may be NULL.
 * A ragged block (`is_ragged == 1`: polygons/polyhedra of varying size)
 * reports `nodes_per_cell == 0`; read its connectivity with
 * mio_poly_conn_create(), and use mio_mesh_cell_block_info_ex() to learn
 * whether it is 1-level (polygon) or 2-level (polyhedron).
 */
MIO_API mio_status mio_mesh_cell_block_info(const mio_mesh* mesh, int64_t block, int64_t* num_cells,
                                            int64_t* nodes_per_cell, int32_t* is_ragged);

/**
 * One cell block's full shape -- the growable successor to the five-argument
 * mio_mesh_cell_block_info(), which cannot gain an out-param without breaking
 * ABI and so stays supported unchanged. Grows only into `reserved`, exactly
 * like mio_read_opts / mio_write_opts.
 */
typedef struct mio_cell_block_info {
    int64_t num_cells;
    int64_t nodes_per_cell; /**< 0 for a ragged block. */
    int32_t is_ragged;      /**< 1 for a polygon or polyhedron block. */
    int32_t is_polyhedron;  /**< 1 for a 2-level block; implies `is_ragged`. */
    int64_t num_faces;      /**< total faces; `num_cells` unless `is_polyhedron`. */
    int64_t num_nodes;      /**< total node ids the block stores. */
    int64_t reserved[6];
} mio_cell_block_info;

/**
 * Fill `out` with cell block `block`'s shape.
 *
 * Note `num_faces` / `num_nodes` are an O(cells) walk on the MESHIO backend,
 * which stores ragged blocks as nested vectors rather than CSR -- fine to size
 * a buffer with, not something to call per cell in a loop.
 */
MIO_API mio_status mio_mesh_cell_block_info_ex(const mio_mesh* mesh, int64_t block,
                                               mio_cell_block_info* out);

/** Copy cell block `block`'s meshio type name into `buf` (string rule 5). */
MIO_API int64_t mio_mesh_cell_block_type(const mio_mesh* mesh, int64_t block, char* buf,
                                         int64_t buflen);

/** Borrow cell block `block`'s row-major `(num_cells, nodes_per_cell)`
 *  0-based connectivity. Fails with MIO_ERR_UNSUPPORTED on a ragged block,
 *  which has no rectangular buffer to borrow -- use mio_poly_conn_create(). */
MIO_API mio_status mio_mesh_cell_block_conn(const mio_mesh* mesh, int64_t block, const void** conn,
                                            mio_dtype* dtype);

/* ---------------------------------------------------------------------
 * Ragged (polygon / polyhedron) connectivity
 *
 * A ragged block's connectivity has no single rectangular buffer to borrow, so
 * it is read through an owning flat-CSR *snapshot* rather than a rule-3 borrow:
 * the MESHIO backend stores nested vectors and the KRATOS backend rebuilds its
 * blocks lazily, so there is no offsets array inside the mesh to point at. The
 * snapshot is therefore independent of the mesh once created -- it stays valid
 * across mutating calls, unlike every other getter here -- and must be released
 * with mio_poly_conn_free().
 *
 * Layout, identical to the JS boundary's and to the setters above:
 *   nodes         concatenated 0-based node ids of every face
 *   face_offsets  num_faces + 1 entries, each face's start in `nodes`
 *   cell_offsets  num_cells + 1 entries, each cell's start in the FACE list
 *
 * A 1-level (polygon) block has exactly one face per cell: `face_offsets` is
 * then what the JS API calls `rowOffsets`, and `cell_offsets` is NULL with a
 * count of 0 -- a NULL nobody can mistake for data, rather than a synthesized
 * 0,1,2,... identity that looks like information.
 *
 * See doc/polyhedra.md.
 * --------------------------------------------------------------------- */

/** Opaque snapshot of one ragged block's connectivity. Free with
 *  mio_poly_conn_free(). */
typedef struct mio_poly_conn mio_poly_conn;

/** Fixed-size description of a snapshot's CSR shape. */
typedef struct mio_poly_conn_shape {
    int32_t is_polyhedron; /**< 1 = 2-level (cell -> faces -> nodes), 0 = 1-level. */
    int32_t reserved0;
    int64_t num_cells;
    int64_t num_faces; /**< 2-level: total faces. 1-level: equal to `num_cells`. */
    int64_t num_nodes; /**< length of the node array. */
    int64_t reserved[4];
} mio_poly_conn_shape;

/**
 * Snapshot cell block `block`'s ragged connectivity.
 * Fails with MIO_ERR_UNSUPPORTED on a rectangular block -- use
 * mio_mesh_cell_block_conn(), which borrows and does not copy.
 * @return a handle (free with mio_poly_conn_free), or NULL on failure.
 */
MIO_API mio_poly_conn* mio_poly_conn_create(const mio_mesh* mesh, int64_t block);

/** Fill `out` with the snapshot's shape. */
MIO_API mio_status mio_poly_conn_get_shape(const mio_poly_conn* poly, mio_poly_conn_shape* out);

/** Borrow the concatenated node ids. `count` may be NULL. */
MIO_API const int64_t* mio_poly_conn_nodes(const mio_poly_conn* poly, int64_t* count);

/** Borrow the `num_faces + 1` face offsets into the node array. */
MIO_API const int64_t* mio_poly_conn_face_offsets(const mio_poly_conn* poly, int64_t* count);

/** Borrow the `num_cells + 1` cell offsets into the face list.
 *  Returns NULL with `*count = 0` for a 1-level (polygon) block. */
MIO_API const int64_t* mio_poly_conn_cell_offsets(const mio_poly_conn* poly, int64_t* count);

/** Destroy a snapshot. Safe to call with NULL. */
MIO_API void mio_poly_conn_free(mio_poly_conn* poly);

/** @return the number of named point-data arrays, or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_num_point_data(const mio_mesh* mesh);

/** Copy the `index`-th point-data name (ascending lexicographic order --
 *  identical on every mesh backend) into `buf` (string rule 5). */
MIO_API int64_t mio_mesh_point_data_name(const mio_mesh* mesh, int64_t index, char* buf,
                                         int64_t buflen);

/** Borrow the named point-data array. `shape` (when non-NULL) must hold
 *  MIO_MAX_NDIM elements; any out-param may be NULL. */
MIO_API mio_status mio_mesh_get_point_data(const mio_mesh* mesh, const char* name,
                                           const void** data, mio_dtype* dtype, int32_t* ndim,
                                           int64_t* shape);

/** @return the number of named cell-data fields, or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_num_cell_data(const mio_mesh* mesh);

/** Copy the `index`-th cell-data name (sorted, as above) into `buf`. */
MIO_API int64_t mio_mesh_cell_data_name(const mio_mesh* mesh, int64_t index, char* buf,
                                        int64_t buflen);

/** @return how many per-block arrays the named cell-data field has (normally
 *          the number of cell blocks), or -1 on error. */
MIO_API int64_t mio_mesh_cell_data_num_blocks(const mio_mesh* mesh, const char* name);

/** Borrow the named cell-data field's array for cell block `block`. */
MIO_API mio_status mio_mesh_get_cell_data(const mio_mesh* mesh, const char* name, int64_t block,
                                          const void** data, mio_dtype* dtype, int32_t* ndim,
                                          int64_t* shape);

/** @return the number of named field-data arrays, or -1 if `mesh` is NULL. */
MIO_API int64_t mio_mesh_num_field_data(const mio_mesh* mesh);

/** Copy the `index`-th field-data name (sorted, as above) into `buf`. */
MIO_API int64_t mio_mesh_field_data_name(const mio_mesh* mesh, int64_t index, char* buf,
                                         int64_t buflen);

/** Borrow the named field-data array. */
MIO_API mio_status mio_mesh_get_field_data(const mio_mesh* mesh, const char* name,
                                           const void** data, mio_dtype* dtype, int32_t* ndim,
                                           int64_t* shape);

/** Store a UTF-8 string in field_data under `name` (roadmap §8.2 convention). */
MIO_API mio_status mio_mesh_set_field_string(mio_mesh* mesh, const char* name, const char* value);

/** Copy a UTF-8 string stored in field_data under `name` into `buf`.
 *  @return the byte length (excluding NUL), or -1 if absent / not a string. */
MIO_API int64_t mio_mesh_get_field_string(const mio_mesh* mesh, const char* name, char* buf,
                                          int64_t buflen);

/* ---------------------------------------------------------------------
 * Apache Arrow C Data Interface
 *
 * Points, connectivity and data arrays as Arrow arrays, for anything that
 * imports them (pyarrow, polars, DuckDB, arrow-rs, nanoarrow). meshio++ does
 * not link Arrow, and no value is copied: an exported array points at the
 * mesh's own buffers and keeps them alive until it is released, also past
 * mio_mesh_free(). Replacing the points or a point-data array of a mesh with
 * live exports leaves these as they were (the handle goes on with a copy).
 *
 *   (n,)              the primitive type
 *   (n, k)            fixed-size list "+w:k"
 *   polygon block     large list "+L" of int64 node ids
 *   polyhedron block  large list of faces, each a large list of node ids
 *   all arrays        struct "+s", which consumers read as a record batch
 *
 * The caller allocates both structures (their previous contents are ignored)
 * and must call their `release`, or pass them to a consumer that does. When a
 * function fails there is nothing to release. See doc/interop.md.
 * --------------------------------------------------------------------- */

/* The structures as the Arrow specification gives them for copying. */
#ifndef ARROW_C_DATA_INTERFACE
#define ARROW_C_DATA_INTERFACE

#define ARROW_FLAG_DICTIONARY_ORDERED 1
#define ARROW_FLAG_NULLABLE 2
#define ARROW_FLAG_MAP_KEYS_SORTED 4

struct ArrowSchema {
    const char* format;
    const char* name;
    const char* metadata;
    int64_t flags;
    int64_t n_children;
    struct ArrowSchema** children;
    struct ArrowSchema* dictionary;
    void (*release)(struct ArrowSchema*);
    void* private_data;
};

struct ArrowArray {
    int64_t length;
    int64_t null_count;
    int64_t offset;
    int64_t n_buffers;
    int64_t n_children;
    const void** buffers;
    struct ArrowArray** children;
    struct ArrowArray* dictionary;
    void (*release)(struct ArrowArray*);
    void* private_data;
};

#endif /* ARROW_C_DATA_INTERFACE */

/** Export the `(num_points, point_dim)` coordinates. */
MIO_API mio_status mio_mesh_export_points_arrow(const mio_mesh* mesh, struct ArrowSchema* schema,
                                                struct ArrowArray* array);

/** Export cell block `block`'s 0-based connectivity, ragged blocks included. */
MIO_API mio_status mio_mesh_export_cells_arrow(const mio_mesh* mesh, int64_t block,
                                               struct ArrowSchema* schema,
                                               struct ArrowArray* array);

/**
 * Export the data array `name`, or with `name` NULL every array of `location`
 * as one struct array. `location` is MIO_DATA_POINT (`block` is ignored) or
 * MIO_DATA_CELL, whose arrays are per cell block: one export per block, as
 * Arrow tables hold one batch per chunk. Field data have no rows and are
 * refused with MIO_ERR_UNSUPPORTED.
 */
MIO_API mio_status mio_mesh_export_data_arrow(const mio_mesh* mesh, mio_data_location location,
                                              const char* name, int64_t block,
                                              struct ArrowSchema* schema,
                                              struct ArrowArray* array);

/**
 * Attach an Arrow array as the data array `name`, or with `name` NULL every
 * field of a struct array under its own name: as mio_mesh_add_point_data() for
 * MIO_DATA_POINT and mio_mesh_append_cell_data() for MIO_DATA_CELL. Numbers,
 * booleans (as uint8) and fixed-size lists of them, without nulls. The values
 * are copied, like every setter's, since Arrow data are immutable. Both
 * structures are released on success and untouched on failure.
 */
MIO_API mio_status mio_mesh_import_data_arrow(mio_mesh* mesh, mio_data_location location,
                                              const char* name, struct ArrowSchema* schema,
                                              struct ArrowArray* array);

/* ---------------------------------------------------------------------
 * Named regions
 *
 * A region is a named group of mesh entities: a gmsh physical group, an Exodus
 * block / node set / side set, an Abaqus *NSET / *ELSET / *SURFACE, a MED
 * family, a Kratos SubModelPart. Before meshio++ 8.1 these never left the
 * Python layer at all -- this section is what closed that gap. See
 * doc/regions.md.
 *
 * Entry conventions, by kind:
 *   MIO_REGION_POINT  point indices,                     stride 1
 *   MIO_REGION_CELL   GLOBAL cell indices, block-major   stride 1
 *                     (block 0's cells first, then block 1's, ...)
 *   MIO_REGION_SIDE   (global cell index, local facet)   stride 2
 *
 * Facets are numbered as meshio++ numbers the faces of a 3-D cell and the edges
 * of a 2-D one. Entries are stored ascending and de-duplicated.
 * --------------------------------------------------------------------- */

/** Opaque snapshot of a mesh's regions. Destroy with mio_regions_free(). */
typedef struct mio_regions mio_regions;

/**
 * Snapshot every named region a mesh carries (read-only).
 * @return a handle (free with mio_regions_free), or NULL on failure.
 */
MIO_API mio_regions* mio_regions_create(const mio_mesh* mesh);

/** @return the number of regions described, or -1 on error. */
MIO_API int64_t mio_regions_count(const mio_regions* regions);

/**
 * Copy the `index`-th region's name into `buf`.
 * @return the required length excluding the NUL (so a value >= buflen means the
 *         name was truncated), or -1 on error.
 */
MIO_API int64_t mio_regions_name(const mio_regions* regions, int64_t index, char* buf,
                                 int64_t buflen);

/** Fill `out` with the `index`-th region's kind / dim / tag / sizes. */
MIO_API mio_status mio_regions_info(const mio_regions* regions, int64_t index,
                                    mio_region_info* out);

/**
 * Borrow the `index`-th region's entries: `num_entries * stride` int64 values,
 * row-major. Valid until mio_regions_free().
 * @param count receives `num_entries * stride` (may be NULL).
 * @return the entry buffer, or NULL on error / when the region is empty.
 */
MIO_API const int64_t* mio_regions_entries(const mio_regions* regions, int64_t index,
                                           int64_t* count);

/** Destroy a regions handle. Safe to call with NULL. */
MIO_API void mio_regions_free(mio_regions* regions);

/**
 * Add a region to a mesh, replacing any existing one with the same
 * (kind, name, dim, tag). Entries are copied and canonicalized (sorted,
 * de-duplicated).
 * @param entries `count` int64 values: `count` indices for POINT/CELL, or
 *                `count / 2` (cell, facet) pairs for SIDE.
 */
MIO_API mio_status mio_mesh_add_region(mio_mesh* mesh, const char* name, mio_region_kind kind,
                                       int32_t dim, int64_t tag, const int64_t* entries,
                                       int64_t count);

/* ---------------------------------------------------------------------
 * Transient (time-series) XDMF writing
 *
 * The write half of what mio_read_opts.time_step / mio_read_metadata_time_value
 * expose on the read side. A solver writes the mesh ONCE and then one cheap step
 * per solve, so this is a stateful handle rather than a (path, mesh) call -- the
 * one writer here that mio_write() cannot express.
 *
 *   mio_xdmf_series* s = mio_xdmf_series_create("out.xdmf", "HDF", -1);
 *   mio_xdmf_series_write_points_cells(s, mesh);
 *   for (k = 0; k < nsteps; ++k) { solve(); mio_xdmf_series_write_data(s, k*dt, mesh); }
 *   mio_xdmf_series_free(s);          // finalizes if mio_xdmf_series_finalize wasn't called
 *
 * The .xdmf light data is buffered and written once, at finalize; a series is
 * therefore only readable after the handle is finalized or freed. Heavy data for
 * "HDF" goes to a <path minus extension>.h5 SIBLING of the .xdmf.
 * --------------------------------------------------------------------- */

/** Opaque transient XDMF writer. Destroy with mio_xdmf_series_free(). */
typedef struct mio_xdmf_series mio_xdmf_series;

/** Owning Exodus series handle. Geometry, Point/Side sets and exodus:attr:*
 * arrays are fixed by write_points_cells. The first step fixes field names,
 * dtypes and shapes. Requires a netCDF-enabled library; absent support fails
 * by name through mio_last_error. Free is NULL-safe; finalize/flush are idempotent. */
typedef struct mio_exodus_series mio_exodus_series;
MIO_API mio_exodus_series* mio_exodus_series_create(const char* path);
MIO_API mio_status mio_exodus_series_write_points_cells(mio_exodus_series* series,
                                                        const mio_mesh* mesh);
MIO_API mio_status mio_exodus_series_write_data(mio_exodus_series* series, double time,
                                                const mio_mesh* mesh);
MIO_API mio_status mio_exodus_series_flush(mio_exodus_series* series);
MIO_API mio_status mio_exodus_series_finalize(mio_exodus_series* series);
MIO_API int64_t mio_exodus_series_num_steps(const mio_exodus_series* series);
MIO_API int32_t mio_exodus_series_finalized(const mio_exodus_series* series);
MIO_API void mio_exodus_series_free(mio_exodus_series* series);

/**
 * Open a transient XDMF series for writing. Nothing is written yet.
 * @param path        the .xdmf/.xmf light-data file to write.
 * @param data_format "HDF" (NULL means "HDF"; needs an HDF5-enabled build),
 *                    "XML" or "Binary".
 * @param gzip_level  gzip level for "HDF" datasets, negative for none.
 * @return a handle (free with mio_xdmf_series_free), or NULL on failure -- an
 *         unknown data_format, or "HDF" without HDF5 support.
 */
MIO_API mio_xdmf_series* mio_xdmf_series_create(const char* path, const char* data_format,
                                                int32_t gzip_level);

/** How a series relates to a file already at its path (see mio_xdmf_series_opts). */
typedef enum mio_xdmf_series_mode {
    MIO_XDMF_SERIES_TRUNCATE = 0, /**< start a fresh series (the default) */
    MIO_XDMF_SERIES_APPEND = 1    /**< continue the existing one, if any */
} mio_xdmf_series_mode;

/**
 * Options for mio_xdmf_series_create_ex().
 *
 * ABI NOTE: as for mio_read_opts/mio_write_opts, new fields may only be
 * appended, replacing `reserved` capacity; never reorder, resize or repurpose
 * an existing field. Always zero-initialize through mio_xdmf_series_opts_init().
 */
typedef struct mio_xdmf_series_opts {
    /** "HDF" (NULL means "HDF"), "XML" or "Binary". */
    const char* data_format;
    int32_t gzip_level; /**< gzip level for "HDF" datasets, negative for none */
    int32_t mode;       /**< a mio_xdmf_series_mode */
    /** Nonzero flushes the light data after every write_data. Off by default:
     *  a flush re-serializes the whole document, so per-step flushing is
     *  quadratic in the step count. Drive mio_xdmf_series_flush() yourself for
     *  any other cadence. */
    int32_t auto_flush;
    int32_t reserved_pad; /**< must be zero; keeps the int64 tail aligned */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_xdmf_series_opts;

/** Initialize `opts` to the defaults (HDF, no gzip, truncate, no auto-flush). */
MIO_API void mio_xdmf_series_opts_init(mio_xdmf_series_opts* opts);

/**
 * Open a transient XDMF series honouring `opts`. mio_xdmf_series_create() is
 * exactly mio_xdmf_series_create_ex(path, <defaults with that data_format and
 * gzip_level>) and is unchanged.
 * @return a handle (free with mio_xdmf_series_free), or NULL on failure.
 */
MIO_API mio_xdmf_series* mio_xdmf_series_create_ex(const char* path,
                                                   const mio_xdmf_series_opts* opts);

/**
 * Write the static grid every step shares. Call once, before the first
 * mio_xdmf_series_write_data(). Uses the mesh's points, cells and fixed regions.
 */
MIO_API mio_status mio_xdmf_series_write_points_cells(mio_xdmf_series* series,
                                                      const mio_mesh* mesh);

/**
 * Write one time step's point_data and cell_data; the mesh's geometry is
 * ignored, and its cell blocks must match those of the static grid.
 */
MIO_API mio_status mio_xdmf_series_write_data(mio_xdmf_series* series, double time,
                                              const mio_mesh* mesh);

/**
 * Write the .xdmf and close the heavy-data container. Idempotent, and done by
 * mio_xdmf_series_free() too -- call it explicitly to see a write failure.
 */
MIO_API mio_status mio_xdmf_series_finalize(mio_xdmf_series* series);

/** One solver array for mio_xdmf_series_write_data_arrays(). Nothing is owned:
 *  `values` is read during the call and may be freed afterwards. */
typedef struct mio_named_array {
    const char* name;
    int64_t num_components; /**< values per entity; 1 for a scalar field */
    const double* values;   /**< row-major, entities * num_components doubles */
    int64_t num_values;     /**< length of `values`, validated against the grid */
} mio_named_array;

/**
 * Write one step from raw solver arrays instead of a whole mesh -- the
 * granularity a solver has once mio_xdmf_series_write_points_cells() has fixed
 * the geometry. Arrays are emitted in the order given.
 * @param point_arrays nodal arrays (may be NULL when num_point_arrays is 0).
 * @param cell_arrays  cell arrays (may be NULL when num_cell_arrays is 0).
 * @return MIO_OK, or an error if an array's length does not match the grid.
 */
MIO_API mio_status mio_xdmf_series_write_data_arrays(mio_xdmf_series* series, double time,
                                                     const mio_named_array* point_arrays,
                                                     int64_t num_point_arrays,
                                                     const mio_named_array* cell_arrays,
                                                     int64_t num_cell_arrays);

/**
 * Write the .xdmf as it currently stands, without finalizing, so a run that is
 * killed or still going leaves a readable file covering every flushed step.
 * The document is written to a temp file and renamed, so a crash during a flush
 * cannot truncate the previous one. Safe to call repeatedly; a no-op once
 * finalized.
 */
MIO_API mio_status mio_xdmf_series_flush(mio_xdmf_series* series);

/** @return the number of steps written so far, or -1 on error. */
MIO_API int64_t mio_xdmf_series_num_steps(const mio_xdmf_series* series);

/** @return 1 if the series has been finalized, 0 if not, -1 on error. */
MIO_API int32_t mio_xdmf_series_finalized(const mio_xdmf_series* series);

/** Finalize (if needed) and destroy a series handle. Safe to call with NULL. */
MIO_API void mio_xdmf_series_free(mio_xdmf_series* series);

/* --------------------------------------------------------------------------
 * Writing a mesh a slice at a time (doc/streaming_writer.md).
 *
 * mio_write() takes a finished mesh. A block writer takes the counts, types and
 * dtypes first and the values afterwards, in slices of any size, so a file far
 * larger than memory can be written. Formats: vtkhdf, vtu (raw appended data),
 * xdmf and exodus.
 *
 *   mio_block_writer* w = mio_block_writer_create("big.vtkhdf", NULL, npoints, 3, MIO_FLOAT64);
 *   mio_block_writer_add_cell_block(w, "tetra", ncells, MIO_INT64);
 *   mio_block_writer_add_point_data(w, "T", MIO_FLOAT64, 0, NULL);
 *   mio_block_writer_open(w);                          // the declaration is fixed, the file made
 *   while (...) mio_block_writer_write_points(w, n, xyz);
 *   while (...) mio_block_writer_write_cells(w, 0, n, conn);
 *   while (...) mio_block_writer_write_point_data(w, "T", n, values);
 *   mio_block_writer_finish(w);
 *   mio_block_writer_free(w);                          // unfinished: removes the partial file
 *
 * The rows come in the file's order: points, cells block by block, point data
 * by name in sorted order, cell data by name in sorted order and, within a name,
 * block by block. Any other call fails, says in mio_last_error() what comes
 * next, and changes nothing. Buffers are row-major, of the declared dtype, and
 * read during the call only.
 * -------------------------------------------------------------------------- */

/** Opaque block writer. Destroy with mio_block_writer_free(). */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_block_writer mio_block_writer;

/**
 * Start declaring a file. Nothing is created until mio_block_writer_open().
 * @param format    "vtkhdf", "vtu", "xdmf" or "exodus"; NULL for the extension's.
 * @param point_dim coordinates per point, 1 to 3.
 * @param dtype     MIO_FLOAT32 or MIO_FLOAT64.
 * @return a handle, or NULL on a bad argument.
 */
MIO_API mio_block_writer* mio_block_writer_create(const char* path, const char* format,
                                                  int64_t num_points, int64_t point_dim,
                                                  mio_dtype dtype);

/** Declare the next cell block. `cell_type` has a fixed node count; `dtype` is
 *  that of the connectivity slices, an integer one. */
MIO_API mio_status mio_block_writer_add_cell_block(mio_block_writer* writer, const char* cell_type,
                                                   int64_t num_cells, mio_dtype dtype);

/** Declare a point data array. `row_shape` is the shape of one row: `ndim` 0
 *  (and NULL) for a scalar, `{3}` for a vector. */
MIO_API mio_status mio_block_writer_add_point_data(mio_block_writer* writer, const char* name,
                                                   mio_dtype dtype, int32_t ndim,
                                                   const int64_t* row_shape);

/** Declare a cell data array, which covers every block. */
MIO_API mio_status mio_block_writer_add_cell_data(mio_block_writer* writer, const char* name,
                                                  mio_dtype dtype, int32_t ndim,
                                                  const int64_t* row_shape);

/** Add a region; the arguments are mio_mesh_add_region()'s, copied. */
MIO_API mio_status mio_block_writer_add_region(mio_block_writer* writer, const char* name,
                                               mio_region_kind kind, int32_t dim, int64_t tag,
                                               const int64_t* entries, int64_t count);

/** Add a mesh-level array; the arguments are mio_mesh_add_field_data()'s, copied. */
MIO_API mio_status mio_block_writer_add_field_data(mio_block_writer* writer, const char* name,
                                                   mio_dtype dtype, int32_t ndim,
                                                   const int64_t* shape, const void* data);

/**
 * How the values are stored. An option the format has no use for makes
 * mio_block_writer_open() fail.
 * @param codec       a mio_write_codec value (vtu); MIO_CODEC_DEFAULT is none.
 * @param gzip_level  0 to 9, -1 for none, -2 for the format's default (vtkhdf, xdmf HDF).
 * @param data_format "HDF" or "Binary" (xdmf); NULL for "HDF".
 */
MIO_API mio_status mio_block_writer_set_options(mio_block_writer* writer, int32_t codec,
                                                int32_t gzip_level, const char* data_format);

/** Check the declaration and create the file; the writes follow. */
MIO_API mio_status mio_block_writer_open(mio_block_writer* writer);

/** The next `num_rows` points: `(num_rows, point_dim)` values. */
MIO_API mio_status mio_block_writer_write_points(mio_block_writer* writer, int64_t num_rows,
                                                 const void* xyz);

/** The next cells of a block: `(num_rows, nodes per cell)` 0-based point indices. */
MIO_API mio_status mio_block_writer_write_cells(mio_block_writer* writer, int64_t block,
                                                int64_t num_rows, const void* connectivity);

/** The next rows of a declared point data array. */
MIO_API mio_status mio_block_writer_write_point_data(mio_block_writer* writer, const char* name,
                                                     int64_t num_rows, const void* values);

/** The next rows of a declared cell data array on one block. */
MIO_API mio_status mio_block_writer_write_cell_data(mio_block_writer* writer, const char* name,
                                                    int64_t block, int64_t num_rows,
                                                    const void* values);

/** Complete the file. Fails, leaving the writer usable, while rows are missing. */
MIO_API mio_status mio_block_writer_finish(mio_block_writer* writer);

/** Destroy a writer; the partial file of an unfinished one is removed. Safe with NULL. */
MIO_API void mio_block_writer_free(mio_block_writer* writer);

/* --------------------------------------------------------------------------
 * Settings pipeline (v9.11.0). A settings.json document describes read ->
 * operation chain -> write (PascalCase ops/keys; see doc/pipeline.md), and
 * these run it whole -- the flat ABI carries JSON text only, no step struct.
 * -------------------------------------------------------------------------- */

/**
 * Run the settings pipeline stored in the file at `settings_path`.
 * @return MIO_OK, or an error (schema errors name the offending op/key).
 */
MIO_API mio_status mio_pipeline_run_file(const char* settings_path);

/**
 * Run the settings pipeline given as JSON text.
 * @return MIO_OK, or an error (schema errors name the offending op/key).
 */
MIO_API mio_status mio_pipeline_run_json(const char* json_text);

/** @return 1: every build since v24 carries the JSON pipeline parser (0 meant none). */
MIO_API int32_t mio_pipeline_has_json(void);

/** Owned report of a successful pipeline run. NULL on error; use last_error.
 * Running happens once, not during the caller-buffer accessor. Existing
 * status-only entry points remain unchanged. */
typedef struct mio_pipeline_report mio_pipeline_report;
MIO_API mio_pipeline_report* mio_pipeline_run_file_report(const char* settings_path);
MIO_API mio_pipeline_report* mio_pipeline_run_json_report(const char* json_text);
MIO_API mio_pipeline_report* mio_sequence_pipeline_run_file_report(const char* settings_path);
MIO_API mio_pipeline_report* mio_sequence_pipeline_run_json_report(const char* json_text);
/** String rule 5: required byte length excluding NUL, -1 on error.
 * JSON is {"steps":[{"op":"Clean",...counters}],"warnings":[...]}; non-finite
 * counters are null. Buffer may be NULL/zero to query length. */
MIO_API int64_t mio_pipeline_report_json(const mio_pipeline_report* report, char* buf,
                                         int64_t buflen);
/** NULL is allowed. Accessors expire when their owning report is freed. */
MIO_API void mio_pipeline_report_free(mio_pipeline_report* report);

/** MED named-mesh APIs. Count/name return -1 on error; names follow string
 * rule 5. Mesh reads return owning handles. Profiles expand with NaN fill. */
MIO_API int64_t mio_med_mesh_count(const char* path);
MIO_API int64_t mio_med_mesh_name(const char* path, int64_t index, char* buf, int64_t buflen);
MIO_API mio_mesh* mio_med_read_named(const char* path, const char* name, const mio_read_opts* opts);
/** Write one MED file from count named meshes. Names must be unique/nonempty.
 * NULL version selects 4.1.0. Inputs are borrowed only for this call. */
MIO_API mio_status mio_med_write_multi(const char* path, const mio_mesh* const* meshes,
                                       const char* const* names, int64_t count,
                                       const char* version);

/** OpenFOAM Lagrangian cloud read. Returns an owning vertex-block mesh for
 * `lagrangian/<cloud>` at `opts->time_step` (Cartesian or barycentric). */
MIO_API mio_mesh* mio_openfoam_read_cloud(const char* path, const char* cloud,
                                          const mio_read_opts* opts);

/* ---------------------------------------------------------------------------
 * Sequences: multi-file / transient datasets (doc/sequences.md).
 *
 * A sequence is an ordered plan -- files, the step inside each, and a time
 * value -- built once by mio_sequence_open*, then read ONE STEP AT A TIME.
 * That is the whole point: a 500-step dataset must be traversable without
 * materializing it, so this handle stores the plan and never a mesh.
 *
 * Ordering is natural-numeric, so out_9.vtu precedes out_10.vtu.
 * -------------------------------------------------------------------------- */

/**
 * Options for opening a sequence.
 *
 * Same append-only rule as mio_read_opts / mio_write_opts: new fields may only
 * replace `reserved` capacity, never reorder or resize an existing one. Always
 * zero-initialize through mio_sequence_opts_init().
 */
typedef struct mio_sequence_opts {
    const char* format;  /**< NULL/"" resolves per file (with the sniff fallback). */
    const double* times; /**< explicit per-entry times, or NULL to derive them. */
    int64_t num_times;   /**< length of `times`; 0 when it is NULL. */
    int32_t time_from;   /**< 0 auto, 1 file, 2 filename, 3 index. */
    int32_t sort;        /**< nonzero also natural-sorts an explicit path LIST. */
    int64_t reserved[6]; /**< must be zero; room for additive growth. */
} mio_sequence_opts;

/** Zero-initialize `opts` to the documented defaults. */
MIO_API void mio_sequence_opts_init(mio_sequence_opts* opts);

/**
 * Open a sequence from a glob pattern (`*` and `?` only; the directory part is
 * taken literally). A pattern matching nothing is an error, never an empty
 * sequence.
 * @return a handle (free with mio_sequence_free), or NULL on failure.
 */
MIO_API mio_sequence* mio_sequence_open(const char* pattern);

/** mio_sequence_open with options; `opts` may be NULL for the defaults. */
MIO_API mio_sequence* mio_sequence_open_ex(const char* pattern, const mio_sequence_opts* opts);

/**
 * Open a sequence from an explicit, ordered path list. The order is the
 * caller's and is kept unless `opts->sort` asks otherwise.
 * @return a handle (free with mio_sequence_free), or NULL on failure.
 */
MIO_API mio_sequence* mio_sequence_open_list(const char* const* paths, int64_t num_paths,
                                             const mio_sequence_opts* opts);

/** Number of steps in the sequence, or -1 on error. */
MIO_API int64_t mio_sequence_count(const mio_sequence* seq);

/**
 * Copy entry `index`'s file path into `buf`.
 * @return the untruncated length, or -1 on error (string-getter protocol).
 */
MIO_API int64_t mio_sequence_path(const mio_sequence* seq, int64_t index, char* buf,
                                  int64_t buflen);

/** Entry `index`'s step index WITHIN its file (0 for a single-step file), or -1. */
MIO_API int64_t mio_sequence_step(const mio_sequence* seq, int64_t index);

/** Write entry `index`'s time value to `out_time`. */
MIO_API mio_status mio_sequence_time(const mio_sequence* seq, int64_t index, double* out_time);

/**
 * Where entry `index`'s time came from: 0 explicit, 1 file, 2 filename,
 * 3 index (the fallback). -1 on error.
 *
 * Reported rather than left to be guessed: "this time is 0.25 because the file
 * said so" and "this time is 3 because nothing said anything" are different
 * facts, and a caller plotting against it needs to know which it has.
 */
MIO_API int32_t mio_sequence_time_source(const mio_sequence* seq, int64_t index);

/**
 * Read entry `index`.
 *
 * The returned mesh is OWNED -- free it with mio_mesh_free(). Deliberately not
 * the borrow shape mio_split_result_mesh() uses: a borrow would force this
 * handle to cache every mesh it handed out, which is exactly the accumulation
 * the streaming guarantee forbids. The C ABI expresses the rule.
 *
 * @return a new owning mesh handle, or NULL on failure.
 */
MIO_API mio_mesh* mio_sequence_read(mio_sequence* seq, int64_t index);

/** Free a sequence handle. The meshes it produced are unaffected (it owns none). */
MIO_API void mio_sequence_free(mio_sequence* seq);

/**
 * Fan-in: write every step of `seq` into one multi-step file at `out_path`.
 *
 * Streams -- one mesh alive at a time. A format that cannot hold a series
 * fails naming itself and pointing at '{step}', never a silent truncation to
 * the first step.
 */
MIO_API mio_status mio_sequence_to_timeseries(const mio_sequence* seq, const char* out_path,
                                              const char* out_format);

/**
 * mio_sequence_to_timeseries with write options (currently only `encoding` is
 * meaningful here: MIO_ENCODING_ASCII selects the XDMF "XML" data format --
 * everything inline, no HDF5 needed -- while the default/MIO_ENCODING_BINARY
 * selects "HDF", which needs an HDF5-enabled build). `opts` may be NULL for
 * mio_sequence_to_timeseries's defaults. `codec`/`float_format` are accepted
 * but XDMF honours neither, so non-default values there fail by name exactly
 * as mio_write_ex's do.
 */
MIO_API mio_status mio_sequence_to_timeseries_ex(const mio_sequence* seq, const char* out_path,
                                                 const char* out_format,
                                                 const mio_write_opts* opts);

/**
 * Fan-out: write each step of the multi-step file `in_path` to `out_pattern`,
 * which must contain '{step}' or '{index}'. Streams likewise.
 */
MIO_API mio_status mio_timeseries_to_sequence(const char* in_path, const char* in_format,
                                              const char* out_pattern, const char* out_format);

/**
 * Run a sequence settings document (the pipeline schema plus Mode /
 * Input.Pattern / Input.Paths / Input.Times / Input.TimeFrom). A document
 * using none of those behaves exactly as mio_pipeline_run_file would.
 *
 * Needs the JSON parser, like the pipeline entry points above.
 */
/**
 * Linear interpolation between two steps of one mesh: `a` with every floating-
 * point data array replaced by (1 - w) a + w b (v16.25.0; see
 * doc/sequences.md#resampling). The steps must share a topology.
 * @param blend_points nonzero blends the point coordinates too.
 * @return the blended mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_blend_steps(const mio_mesh* a, const mio_mesh* b, double w,
                                  int32_t blend_points);

/** Options for mio_sequence_resample. Initialize through mio_resample_opts_init(). */
typedef struct mio_resample_opts {
    const double* times;  /**< the target times; one output step each */
    int64_t num_times;    /**< length of `times` */
    int32_t method;       /**< 0 linear (default), 1 nearest, 2 previous */
    int32_t extrapolate;  /**< 0 error (default), 1 clamp */
    int32_t blend_points; /**< nonzero blends the point coordinates too */
    int32_t reserved_pad; /**< must be zero */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_resample_opts;

/** Initialize resample options: no times, linear, error outside the range. */
MIO_API void mio_resample_opts_init(mio_resample_opts* opts);

/**
 * Resample a sequence onto new times and write it: one file per target time
 * when `out_path` carries `{step}`/`{index}`, else one series file of a format
 * that carries time. At most two source meshes are held at once.
 */
MIO_API mio_status mio_sequence_resample(const mio_sequence* seq, const char* out_path,
                                         const char* out_format, const mio_resample_opts* opts);

MIO_API mio_status mio_sequence_pipeline_run_file(const char* settings_path);

/** mio_sequence_pipeline_run_file over JSON text. */
MIO_API mio_status mio_sequence_pipeline_run_json(const char* json_text);

/* ---------------------------------------------------------------------
 * Analysis and editing (v16.23.0): feature edges, the Hausdorff distance,
 * region set algebra and periodic node pairs. See doc/feature_edges.md,
 * doc/hausdorff.md, doc/regions.md#editing-regions and doc/periodic.md.
 * --------------------------------------------------------------------- */

/**
 * Options for mio_feature_edges.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always initialize through
 * mio_feature_edges_opts_init(): every category defaults to ON and the angle to
 * 30, so an all-zero struct is NOT the default.
 */
typedef struct mio_feature_edges_opts {
    /** Restrict to this named cell region; NULL or "" takes every cell. */
    const char* region;
    /** The largest dihedral angle, in degrees, still treated as smooth; [0, 180]. */
    double feature_angle;
    int32_t feature;      /**< nonzero reports sharp edges */
    int32_t boundary;     /**< nonzero reports open edges */
    int32_t non_manifold; /**< nonzero reports edges used by three or more faces */
    int32_t inconsistent; /**< nonzero reports pairs wound the same way */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_feature_edges_opts;

/** Initialize feature-edge options: 30 degrees, every category on, no region. */
MIO_API void mio_feature_edges_opts_init(mio_feature_edges_opts* opts);

/** How many edges of each category the surface has (selected or not). */
typedef struct mio_feature_edges_report {
    int64_t num_feature;
    int64_t num_boundary;
    int64_t num_non_manifold;
    int64_t num_inconsistent;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_feature_edges_report;

/**
 * The sharp, open, non-manifold and inconsistently wound edges of a surface
 * (or of a volume mesh's skin), as a mesh of `line` cells over the input's
 * points, with Int32 cell data "feature:kind" (1 feature, 2 boundary,
 * 3 non-manifold, 4 inconsistent) and Float64 "feature:angle" (degrees).
 *
 * @param mesh   a surface or volume mesh.
 * @param opts   options; NULL means every mio_feature_edges_opts_init() default.
 * @param report optional out: the per-category edge counts.
 * @return the edge mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_feature_edges(const mio_mesh* mesh, const mio_feature_edges_opts* opts,
                                    mio_feature_edges_report* report);

/* ---------------------------------------------------------------------
 * Skin to CAD (roadmap §6.3): smooth patches and primitive fits. See
 * doc/segment.md, doc/fit_primitives.md and doc/cad_fit.md.
 * --------------------------------------------------------------------- */

/**
 * Options for mio_segment. Same ABI rules as mio_feature_edges_opts; always
 * initialize through mio_segment_opts_init(): the feature angle defaults to 30
 * and min_patch_cells to 1, so an all-zero struct is NOT the default.
 */
typedef struct mio_segment_opts {
    /** Restrict to this named cell region; NULL or "" takes every cell. */
    const char* region;
    /** The patch regions are named "<prefix>:<k>"; NULL or "" means "patch". */
    const char* prefix;
    /** The largest dihedral angle, in degrees, still crossed; [0, 180]. */
    double feature_angle;
    /** The largest angle, in degrees, between a cell's normal and its seed's; 0 = off. */
    double normal_tolerance;
    /** The largest curvature-estimate difference from the patch mean (1/length); 0 = off. */
    double curvature_tolerance;
    /** Patches with fewer cells merge into a neighbour; >= 1. */
    int64_t min_patch_cells;
    /** How a patch ends (v17.9.0, was reserved): a mio_segment_method; 0
     *  (MIO_SEGMENT_ANGLE) is the behaviour before the field existed. */
    int32_t method;
    int32_t reserved32; /**< must be zero */
    /** MIO_SEGMENT_PRIMITIVE only (v17.9.0, was reserved): how far a point
     *  may lie from its patch's primitive, relative to the bounding-box
     *  diagonal; <= 0 takes 1e-3. */
    double tolerance;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_segment_opts;

/** mio_segment_opts.method (v17.9.0). */
typedef enum mio_segment_method {
    /** By angles alone: a patch grows across every smooth edge. */
    MIO_SEGMENT_ANGLE = 0,
    /** By the surfaces the facets lie on: a smooth area one plane, sphere,
     *  cylinder, cone or torus explains is one patch, any other is split into
     *  the regions primitives explain (a fillet apart from its tangent
     *  planes); see doc/segment.md. */
    MIO_SEGMENT_PRIMITIVE = 1
} mio_segment_method;

/** Initialize segment options: 30 degrees, no tolerances, min_patch_cells 1,
 *  the angle method, a primitive tolerance of 1e-3. */
MIO_API void mio_segment_opts_init(mio_segment_opts* opts);

/** What mio_segment found. */
typedef struct mio_segment_report {
    int64_t num_patches;
    int64_t num_merged;
    int64_t num_feature_edges;
    int64_t num_boundary_edges;
    int64_t num_non_manifold_edges;
    int64_t reserved[3]; /**< must be zero; room for additive growth */
} mio_segment_report;

/**
 * Split a surface into smooth patches by region growing, bounded by its feature
 * edges. Returns the input unchanged plus Int64 cell data "segment:patch"
 * (-1 off the surface), Int64 field data "segment:adjacency" ((m, 3): patch a,
 * patch b, shared edges) and one cell region per patch.
 *
 * @param mesh   a surface mesh (volume blocks fail; take the skin first).
 * @param opts   options; NULL means every mio_segment_opts_init() default.
 * @param report optional out: the counts.
 * @return the annotated mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_segment(const mio_mesh* mesh, const mio_segment_opts* opts,
                              mio_segment_report* report);

/* ---------------------------------------------------------------------
 * Selection: one named region from geometry, data, quality, component or a
 * grown patch. See doc/select.md.
 * --------------------------------------------------------------------- */

/** mio_select_opts.mode: how a cell or side reduces its nodes for the box,
 *  plane and sphere. */
typedef enum mio_select_mode {
    MIO_SELECT_ALL = 0,     /**< every node inside */
    MIO_SELECT_ANY = 1,     /**< at least one node inside */
    MIO_SELECT_CENTROID = 2 /**< the mean of its distinct nodes inside */
} mio_select_mode;

/**
 * Options for mio_select. Same ABI rules as mio_feature_edges_opts; always
 * initialize through mio_select_opts_init(): the kind defaults to
 * MIO_REGION_CELL, the tag and component to -1, boundary_only to 1 and the
 * feature angle to 30, so an all-zero struct is NOT the default. A candidate
 * is selected when it passes every criterion set; at least one is required.
 */
typedef struct mio_select_opts {
    /** The region's name; required. A region of the same name and kind is replaced. */
    const char* name;
    /** A mio_region_kind: what the region groups. */
    int32_t kind;
    /** A mio_select_mode, for the box, plane and sphere. */
    int32_t mode;
    /** The region's tag; -1 for none. */
    int64_t tag;
    /** Side regions: nonzero considers only facets owned by one cell. */
    int32_t boundary_only;
    /** Nonzero enables the box criterion: box_lo <= p <= box_hi. */
    int32_t use_box;
    /** Nonzero enables the half-space criterion: (p - plane_point) . plane_normal >= 0. */
    int32_t use_plane;
    /** Nonzero enables the ball criterion: |p - sphere_center| <= sphere_radius. */
    int32_t use_sphere;
    /** Nonzero grows a patch from the facet nearest `seed`. */
    int32_t use_seed;
    /** A mio_refine_compare for where_array. */
    int32_t where_compare;
    /** A mio_refine_compare for quality_metric. */
    int32_t quality_compare;
    int32_t reserved32; /**< must be zero */
    double box_lo[3];
    double box_hi[3];
    double plane_point[3];
    double plane_normal[3];
    double sphere_center[3];
    double sphere_radius;
    /** A scalar point_data (points) or cell_data (cells, sides) array; NULL or "" = off. */
    const char* where_array;
    double where_value;
    /** A compute_quality metric (cells and sides only); NULL or "" = off. */
    const char* quality_metric;
    double quality_value;
    /** The k-th node-connected component, as split's "component" pieces; -1 = off. */
    int64_t component;
    double seed[3];
    /** The largest dihedral angle, in degrees, the growth crosses; [0, 180]. */
    double feature_angle;
    /** The largest angle, in degrees, between a grown facet's normal and the seed's; 0 = off. */
    double normal_tolerance;
    int64_t reserved[8]; /**< must be zero; room for additive growth */
} mio_select_opts;

/** Initialize select options: a cell region, mode all, no tag, boundary
 *  facets only, no criterion, 30 degrees, no normal tolerance. */
MIO_API void mio_select_opts_init(mio_select_opts* opts);

/** What mio_select found. */
typedef struct mio_select_report {
    int64_t num_candidates; /**< points, cells or sides considered */
    int64_t num_selected;   /**< the region's size */
    int64_t num_grown;      /**< facets of the grown patch; -1 without a seed */
    int64_t num_components; /**< node-connected components; -1 without that criterion */
    int64_t reserved[4];    /**< must be zero; room for additive growth */
} mio_select_report;

/**
 * Select points, cells or sides and write them as one named region. Returns
 * the input unchanged -- points, connectivity, data and the other regions --
 * plus the region (Cell entries are global block-major cell indices, Side
 * entries (cell, local facet) pairs).
 *
 * @param mesh   the input mesh.
 * @param opts   options (required: the name).
 * @param report optional out: the counts.
 * @return the mesh with the region (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_select(const mio_mesh* mesh, const mio_select_opts* opts,
                             mio_select_report* report);

/** The values of "fit:type" / "fit:patch_type"; `1 << type` selects a type. */
typedef enum mio_fit_type {
    MIO_FIT_NONE = 0,
    MIO_FIT_PLANE = 1,
    MIO_FIT_SPHERE = 2,
    MIO_FIT_CYLINDER = 3,
    MIO_FIT_CONE = 4,
    MIO_FIT_TORUS = 5
} mio_fit_type;

/** Every primitive: `(1 << MIO_FIT_PLANE) | ... | (1 << MIO_FIT_TORUS)`. */
#define MIO_FIT_ALL_TYPES 0x3Eu

/**
 * Options for mio_fit_primitives. Same ABI rules as above; always initialize
 * through mio_fit_primitives_opts_init().
 */
typedef struct mio_fit_primitives_opts {
    /** The Int cell-data patch label; NULL means "segment:patch", "" the whole surface. */
    const char* patch_data;
    /** The acceptance tolerance on the orthogonal distance; > 0. */
    double tolerance;
    /** The share of a patch's points that must lie within tolerance; [0, 1]. */
    double min_inlier_fraction;
    /** Nonzero: tolerance is a fraction of each patch's bounding-box diagonal. */
    int32_t relative;
    /** The types to try, as `1 << mio_fit_type` bits; MIO_FIT_ALL_TYPES by default. */
    uint32_t types;
    /** The Levenberg-Marquardt iteration cap per fit; >= 1. */
    int64_t max_iterations;
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_fit_primitives_opts;

/** Initialize fit options: tolerance 1e-3 relative, 0.9 inliers, every type, 50 iterations. */
MIO_API void mio_fit_primitives_opts_init(mio_fit_primitives_opts* opts);

/** How many patches took each type. */
typedef struct mio_fit_primitives_report {
    int64_t num_patches;
    int64_t num_plane;
    int64_t num_sphere;
    int64_t num_cylinder;
    int64_t num_cone;
    int64_t num_torus;
    int64_t num_unfitted;
    int64_t num_feature_cells; /**< seed mode: the cells written as output_region */
    int64_t num_warnings;      /**< see mio_fit_primitives_warnings() */
    int64_t reserved[3];       /**< must be zero; room for additive growth */
} mio_fit_primitives_report;

/**
 * Fit a plane, sphere, cylinder, cone or torus to each patch of a surface. Returns
 * the input unchanged plus cell data "fit:type" (Int64, a mio_fit_type or -1),
 * "fit:rms" and "fit:max", and per-patch field data "fit:patch_id",
 * "fit:patch_type", "fit:patch_params" ((m, 10) Float64), "fit:patch_rms",
 * "fit:patch_max", "fit:patch_fraction" and "fit:patch_tolerance". See
 * doc/fit_primitives.md for the parameter layout.
 *
 * @param mesh   a surface mesh carrying the patch labels.
 * @param opts   options; NULL means every mio_fit_primitives_opts_init() default.
 * @param report optional out: the per-type counts.
 * @return the annotated mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_fit_primitives(const mio_mesh* mesh, const mio_fit_primitives_opts* opts,
                                     mio_fit_primitives_report* report);

/** mio_fit_primitives_ex_opts.used_points (roadmap 7.1.2). */
typedef enum mio_fit_used_points {
    MIO_FIT_USED_AUTO = 0,   /**< 3 sigma with a region or seeds, every point otherwise */
    MIO_FIT_USED_ALL = 1,    /**< every point */
    MIO_FIT_USED_SIGMA3 = 2, /**< refit on the points within 3 RMS distances, until stable */
    MIO_FIT_USED_SIGMA2 = 3,
    MIO_FIT_USED_SIGMA1 = 4
} mio_fit_used_points;

/** mio_fit_primitives_ex_opts.criterion: the reference a fit is measured
 *  against (roadmap 7.1.4). */
typedef enum mio_fit_criterion {
    MIO_FIT_LEAST_SQUARES = 0,     /**< the least-squares fit (the default) */
    MIO_FIT_MINIMUM_ZONE = 1,      /**< the narrowest zone holding every point */
    MIO_FIT_MIN_CIRCUMSCRIBED = 2, /**< the smallest enclosing sphere or cylinder */
    MIO_FIT_MAX_INSCRIBED = 3,     /**< the largest sphere or cylinder no point is inside */
} mio_fit_criterion;

/**
 * mio_fit_primitives with roadmap 7.1's region and seed modes and sigma
 * trimming, which the fixed struct above has no room for. Initialise with
 * mio_fit_primitives_ex_opts_init. 192 bytes.
 */
typedef struct mio_fit_primitives_ex_opts {
    mio_fit_primitives_opts base; /**< the options of mio_fit_primitives */
    const char* region;           /**< fit this named Cell region as one patch; NULL: none */
    const double* seeds;          /**< num_seeds (x, y, z) triples: grow and fit a feature */
    int64_t num_seeds;
    double feature_angle;      /**< seed growth: edges sharper are not crossed (init: 30) */
    double rim_angle;          /**< seed growth: peel rim faces turning more (init: 15) */
    const char* output_region; /**< seed growth: the region written; NULL: "fit:feature" */
    int32_t used_points;       /**< a mio_fit_used_points (init: AUTO) */
    int32_t criterion;         /**< a mio_fit_criterion (init: LEAST_SQUARES; roadmap 7.1.4) */
    int64_t reserved[6];
} mio_fit_primitives_ex_opts;

MIO_API void mio_fit_primitives_ex_opts_init(mio_fit_primitives_ex_opts* opts);
/** mio_fit_primitives with the options of mio_fit_primitives_ex_opts (roadmap 7.1.1, 7.1.2). */
MIO_API mio_mesh* mio_fit_primitives_ex(const mio_mesh* mesh,
                                        const mio_fit_primitives_ex_opts* opts,
                                        mio_fit_primitives_report* report);
/** The warnings of this thread's last fit_primitives call; string rule 5. */
MIO_API int64_t mio_fit_primitives_warnings(char* buf, int64_t buflen);

/**
 * Options for mio_refine_patches (v17.11.0). Same ABI rules as above; always
 * initialize through mio_refine_patches_opts_init(): the tolerance, normal
 * weight, epsilon, feature angle, iteration and cell counts, seed, types and
 * the three switches are not zero by default, so an all-zero struct is NOT the
 * default (and is refused: a zero tolerance and min_patch_cells are out of
 * range).
 */
typedef struct mio_refine_patches_opts {
    /** The tolerance every point of a patch must lie within its proxy; > 0. A
     *  fraction of the surface's bounding-box diagonal when `relative` is set. */
    double tolerance;
    /** The weight of the normal term in a cell's cost; >= 0. */
    double normal_weight;
    /** Stop when an iteration adds less than this to the area share
     *  primitives explain; >= 0. */
    double epsilon;
    /** The dihedral angle, in degrees, above which an edge is a feature edge
     *  no patch crosses; [0, 180]. */
    double feature_angle;
    /** The most iterations; >= 0 (0 rewrites the outputs of the input partition). */
    int64_t max_iterations;
    /** A freeform or facets patch with fewer cells joins a neighbour; >= 1. */
    int64_t min_patch_cells;
    /** The seed of the RANSAC split's splitmix64 generator. */
    uint64_t ransac_seed;
    /** The primitives a proxy may be, as `1 << mio_fit_type` bits; MIO_FIT_ALL_TYPES by default. */
    uint32_t types;
    /** Nonzero: tolerance is a fraction of the bounding-box diagonal. */
    int32_t relative;
    /** Nonzero: a freeform patch is searched for a primitive inside it and split. */
    int32_t allow_split;
    /** Nonzero: two neighbouring patches one primitive explains are merged. */
    int32_t allow_merge;
    /** The patch regions are named "<prefix>:<k>"; NULL or "" means "patch". */
    const char* prefix;
    int64_t reserved[8]; /**< must be zero; room for additive growth */
} mio_refine_patches_opts;

/** The default mio_refine_patches_opts.ransac_seed: the bytes of "meshio++". */
#define MIO_REFINE_DEFAULT_SEED 0x6d657368696f2b2bull

/** Initialize refine options: tolerance 1e-3 relative, normal weight 1,
 *  epsilon 1e-3, 30 degrees, 10 iterations, min_patch_cells 3, the default
 *  seed, every type, splitting and merging on, the "patch" prefix. */
MIO_API void mio_refine_patches_opts_init(mio_refine_patches_opts* opts);

/** mio_refine_patches_report.stop: why refinement stopped (v17.11.0). */
typedef enum mio_refine_stop {
    /** The partition did not change. */
    MIO_REFINE_UNCHANGED = 0,
    /** An iteration added less than epsilon to the explained area share. */
    MIO_REFINE_SMALL_GAIN = 1,
    /** max_iterations iterations ran. */
    MIO_REFINE_ITERATION_CAP = 2,
    /** The Lloyd step would have raised the energy (undone) and no move applied. */
    MIO_REFINE_ENERGY_ROSE = 3
} mio_refine_stop;

/** What mio_refine_patches did (v17.11.0). */
typedef struct mio_refine_patches_report {
    int64_t num_patches;
    int64_t num_iterations; /**< Lloyd steps kept */
    int64_t num_splits;
    int64_t num_merges;
    int64_t num_absorbed;
    int64_t num_primitive; /**< patches a primitive explains */
    int64_t num_freeform;
    int64_t num_facets;
    double tolerance;                       /**< the absolute tolerance applied */
    double explained_area_fraction;         /**< the area share primitives explain */
    double initial_explained_area_fraction; /**< the same, before refinement */
    double hausdorff_max; /**< the largest distance of a skin point from its proxy */
    double hausdorff_rms;
    double initial_energy;
    double energy;
    int32_t stop;        /**< a mio_refine_stop */
    int32_t reserved32;  /**< zero */
    int64_t reserved[8]; /**< zero; room for additive growth */
} mio_refine_patches_report;

/**
 * Refine the "segment:patch" labels of a surface by variational shape
 * approximation (v17.11.0): patch boundaries move, a freeform patch is split
 * where seeded RANSAC finds a primitive inside it, and two neighbouring
 * patches one primitive explains are merged, until each patch is explained by
 * one plane, sphere, cylinder, cone or torus, or a freeform proxy. Returns the
 * input -- points, connectivity, block order, data and regions bit-identical
 * -- with "segment:patch", "segment:adjacency" and the "<prefix>:<k>" regions
 * rewritten, the "fit:*" data of mio_fit_primitives on the refined patches,
 * and per-patch "refine:*" field data. See doc/refine_patches.md.
 *
 * @param mesh   a surface mesh carrying "segment:patch" (from mio_segment).
 * @param opts   options; NULL means every mio_refine_patches_opts_init() default.
 * @param report optional out: what was done.
 * @return the refined mesh (free with mio_mesh_free), or NULL on failure
 *         (no "segment:patch", an option out of range, a volume block).
 */
MIO_API mio_mesh* mio_refine_patches(const mio_mesh* mesh, const mio_refine_patches_opts* opts,
                                     mio_refine_patches_report* report);

/**
 * Options for mio_fit_cad. Same ABI rules as above; always initialize through
 * mio_fit_cad_opts_init(): exact_edges, types and max_demotion_rounds are not
 * zero by default.
 */
typedef struct mio_fit_cad_opts {
    /** The largest distance a face may lie from the skin; <= 0 takes three times
     *  the largest accepted "fit:patch_tolerance". */
    double tolerance;
    /** The chordal deflection of the re-meshed solid; <= 0 takes tolerance / 4. */
    double mesh_deflection;
    /** Rounds of demoting failed faces before every patch is faceted; >= 0. */
    int64_t max_demotion_rounds;
    /** Nonzero: try the exact intersection of two analytic surfaces first. */
    int32_t exact_edges;
    /** The accepted types that become analytic faces, as `1 << mio_fit_type`
     *  bits; MIO_FIT_ALL_TYPES by default, 0 facets everything. */
    uint32_t types;
    /** Nonzero: a patch no primitive explains is tried as a freeform B-spline
     *  face (on after mio_fit_cad_opts_init; a zero-filled struct keeps it
     *  off, as before the field existed). */
    int32_t freeform;
    /** The freeform B-spline's highest degree, 3 to 8; 0 takes 3. */
    int32_t freeform_degree;
    /** The most grid points per direction a freeform fit samples, 4 to 1024;
     *  0 takes 64. */
    int64_t freeform_max_control;
    /** Nonzero: a freeform patch that folds over both its best-fit plane and
     *  an unrolled cylinder is split into pieces fitted as their own B-spline
     *  faces (on after mio_fit_cad_opts_init; a zero-filled struct keeps it
     *  off, as before the field existed). */
    int32_t freeform_split;
    /** Nonzero: a patch no primitive explains, between two analytic faces, is
     *  tried as a rolling-ball fillet face ("fit_cad:type" 7). On after
     *  mio_fit_cad_opts_init; a zero-filled struct keeps it off. */
    int32_t fillets;
    /** Nonzero: a patch no primitive explains, beside a cylinder or cone, is
     *  tried as a straight-flank thread face ("fit_cad:type" 8). On after
     *  mio_fit_cad_opts_init; a zero-filled struct keeps it off. */
    int32_t threads;
    /** Nonzero: faces on one surface are merged and collinear edges joined
     *  once the solid is built, kept only when it stays valid (v17.9.0, was
     *  reserved). On after mio_fit_cad_opts_init; a zero-filled struct keeps
     *  it off. */
    int32_t merge_faces;
    /** The engine, a mio_fit_cad_backend (v17.9.0, was reserved); 0
     *  (MIO_FIT_CAD_AUTO) is OpenCASCADE when the library carries it, else
     *  the kernel-free native backend. */
    int32_t backend;
    int32_t reserved32;  /**< must be zero */
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_fit_cad_opts;

/** mio_fit_cad_opts.backend (v17.9.0). */
typedef enum mio_fit_cad_backend {
    /** OpenCASCADE when this library carries it, else MIO_FIT_CAD_NATIVE. */
    MIO_FIT_CAD_AUTO = 0,
    /** OpenCASCADE: trimmed, sewn and checked faces, freeform, fillet and
     *  thread faces; fails in a build without it. */
    MIO_FIT_CAD_OCCT = 1,
    /** No CAD kernel: the fitted patches become analytic STEP faces and the
     *  rest coplanar polygons; the returned mesh is the skin itself. */
    MIO_FIT_CAD_NATIVE = 2
} mio_fit_cad_backend;

/** Initialize fit_cad options: automatic tolerance and deflection, 8 rounds,
 *  exact edges, every type, freeform faces of degree 3 on up to 64 x 64,
 *  freeform splitting, fillet faces, thread faces, merged faces and the
 *  automatic backend. */
MIO_API void mio_fit_cad_opts_init(mio_fit_cad_opts* opts);

/** What mio_fit_cad built. */
typedef struct mio_fit_cad_report {
    double tolerance;     /**< the tolerance applied */
    double volume;        /**< the solid's volume */
    double skin_volume;   /**< the volume the skin encloses */
    double volume_ratio;  /**< volume / skin_volume */
    double max_deviation; /**< symmetric Hausdorff distance, skin to re-meshed solid */
    int64_t num_faces;
    int64_t num_plane;
    int64_t num_sphere;
    int64_t num_cylinder;
    int64_t num_cone;
    int64_t num_torus;
    int64_t num_faceted_faces;
    int64_t num_patches;
    int64_t num_demoted; /**< accepted patches demoted to facets: the features dropped */
    int64_t num_exact_edges;
    int64_t num_approx_edges;
    int64_t num_solids;
    int32_t valid; /**< nonzero when the solid passed OpenCASCADE's B-rep check */
    /** Of the helical faces, those whose profile is not a straight line (a
     *  rounded root or crest); was a zero reserved field before v16.44.0. */
    int32_t num_rounded_thread;
    int64_t num_bspline;       /**< freeform B-spline faces ("fit_cad:type" 6) */
    int64_t num_split_patches; /**< pieces folding freeform patches were split into */
    int64_t num_fillet;        /**< rolling-ball fillet and blend faces ("fit_cad:type" 7) */
    int64_t num_helical;       /**< helical thread faces ("fit_cad:type" 8) */
    /** Of the fillet faces, those whose radius varies along them; this and
     *  num_blend took the reserved tail in v16.44.0, which leaves this struct
     *  no room to grow: later counts are in mio_fit_cad_report_ex. */
    int64_t num_variable_fillet;
    int64_t num_blend; /**< of the fillet faces, the blends beside a freeform face */
} mio_fit_cad_report;

/** What mio_fit_cad_ex built beyond mio_fit_cad_report (v17.2.0, roadmap
 *  6.3): the counts mio_fit_cad_report has no room for. Zero what you pass. */
typedef struct mio_fit_cad_report_ex {
    int64_t num_vertex_blend; /**< vertex blends: corners where 3+ blends meet ("fit_cad:type" 9) */
    int64_t num_chamfer;      /**< chamfers: straight cross-sections ("fit_cad:type" 10) */
    int64_t num_conic_blend;  /**< of the fillet faces, the conic blends */
    int64_t num_tapered_thread;        /**< of the helical faces, those cut on a taper */
    int64_t num_variable_pitch_thread; /**< of the helical faces, those of varying pitch */
    /** The engine that built the solid: MIO_FIT_CAD_OCCT or MIO_FIT_CAD_NATIVE
     *  (v17.9.0, was reserved). */
    int64_t backend;
    int64_t reserved[10]; /**< zero; room for additive growth */
} mio_fit_cad_report_ex;

/** Nonzero when this library was built with the OpenCASCADE backend
 *  (-DMESHIOPLUSPLUS_WITH_OCCT=ON) that mio_fit_cad's MIO_FIT_CAD_OCCT
 *  backend needs. */
MIO_API int mio_has_occt(void);

/**
 * Build a CAD solid from the fitted patches of a closed skin: each accepted
 * patch becomes a plane, sphere, cylinder, cone or torus face ("fit_cad:type"
 * 1 to 5, as mio_fit_type), a patch no primitive explains a rolling-ball
 * fillet or conic blend (7), thread flank (8), chamfer (10) or freeform
 * B-spline (6) face where one fits, a corner where three or more blends meet
 * a vertex blend (9), the rest coplanar polygons (0), sewn and checked by
 * OpenCASCADE; a face that fails the check or
 * strays beyond the tolerance is demoted to facets. Without "segment:patch",
 * segment runs first with the primitive method and fit_primitives at its
 * tolerance; without the "fit:patch_*" table, fit_primitives with its
 * defaults. See doc/fit_cad.md.
 *
 * Without OpenCASCADE (or with MIO_FIT_CAD_NATIVE), the native backend writes
 * the fitted patches as analytic STEP faces and the rest as coplanar polygons,
 * and returns the skin itself with the "fit_cad:*" cell data; its volumes
 * are NaN. MIO_FIT_CAD_OCCT fails (NULL, with mio_last_error() naming
 * -DMESHIOPLUSPLUS_WITH_OCCT=ON) in a build without it; mio_has_occt() tells
 * in advance.
 *
 * @param mesh      a closed, consistently wound surface mesh.
 * @param step_path write the solid here as AP214 STEP; NULL or "" writes nothing.
 * @param opts      options; NULL means every mio_fit_cad_opts_init() default.
 * @param report    optional out: what was built.
 * @return the solid re-meshed as triangles with Int64 cell data "fit_cad:face",
 *         "fit_cad:type" and "fit_cad:patch" (free with mio_mesh_free), or
 *         NULL on failure.
 */
MIO_API mio_mesh* mio_fit_cad(const mio_mesh* mesh, const char* step_path,
                              const mio_fit_cad_opts* opts, mio_fit_cad_report* report);

/**
 * mio_fit_cad, also reporting what mio_fit_cad_report has no room for
 * (v17.2.0): the vertex blends, chamfers, conic blends and tapered and
 * variable-pitch threads. `report` and `report_ex` are both optional;
 * mio_fit_cad(mesh, path, opts, report) is mio_fit_cad_ex(mesh, path, opts,
 * report, NULL).
 */
MIO_API mio_mesh* mio_fit_cad_ex(const mio_mesh* mesh, const char* step_path,
                                 const mio_fit_cad_opts* opts, mio_fit_cad_report* report,
                                 mio_fit_cad_report_ex* report_ex);

/**
 * Options of mio_fit_cad2 beyond mio_fit_cad_opts (v17.11.0), whose reserved
 * tail is spent. Same ABI rules as above; always initialize through
 * mio_fit_cad_opts_ex_init(): `refine` holds mio_refine_patches_opts_init()
 * defaults, which are not zero. The reserved tail is where later options grow.
 */
typedef struct mio_fit_cad_opts_ex {
    /** Nonzero: the patches are refined by mio_refine_patches, with `refine`,
     *  after any segmentation and fit fit_cad runs itself, before the faces
     *  are built. Off by default, so the output is what it was without it. */
    int32_t refine_segmentation;
    /** Nonzero: a patch the plane and unrolled-cylinder freeform fit leaves
     *  unexplained is tried as a general freeform B-spline face (a disc
     *  parametrisation and an iterative least-squares fit), halved up to
     *  max_freeform_splits times when that fails (v17.11.0). Off by default. */
    int32_t freeform_general;
    /** The refinement's options, read when refine_segmentation is nonzero; a
     *  NULL or "" prefix means "patch". */
    mio_refine_patches_opts refine;
    /** The general fit's target at the vertices, >= 0; 0 takes a quarter of
     *  the tolerance (v17.11.0). */
    double freeform_tolerance;
    /** The general fit's thin-plate weight, >= 0 (default 1e-12; 0 is taken
     *  as given). */
    double freeform_smoothing;
    /** The most poles per direction of a general freeform face, 4 to 1024;
     *  0 reads as the default 40. */
    int64_t max_freeform_poles;
    /** The general fit's iteration budget, >= 1; 0 reads as the default 30. */
    int64_t max_freeform_iterations;
    /** How many times a patch the general fit cannot explain is halved, >= 0
     *  (default 2; 0 is taken as given: never halved). */
    int64_t max_freeform_splits;
    /** The tolerance the faces are sewn at, >= 0; 0 sews at the tolerance
     *  itself. OpenCASCADE backend only. */
    double sew_tolerance;
    /** Nonzero: freeform B-spline surfaces are extended past their patches
     *  before the edges are built. OpenCASCADE backend only. */
    int32_t extend_surfaces;
    /** Nonzero: the vertices where analytic faces meet are placed by a
     *  least-squares solve on their tangent planes. OpenCASCADE backend only. */
    int32_t snap_junctions;
    /** Nonzero: each face's two-sided distance to the skin is measured, as the
     *  "fit_cad:face_hausdorff" and "fit_cad:face_rms" field data and the
     *  report's hausdorff_max / hausdorff_rms. OpenCASCADE backend only. */
    int32_t face_deviation;
    int32_t reserved32b; /**< must be zero */
    int64_t reserved[8]; /**< must be zero; room for additive growth */
} mio_fit_cad_opts_ex;

/** Initialize the extended fit_cad options: no refinement, the refinement's
 *  options at their mio_refine_patches_opts_init() defaults, no general
 *  freeform fit (freeform_smoothing 1e-12, max_freeform_poles 40,
 *  max_freeform_iterations 30, max_freeform_splits 2), and sew_tolerance,
 *  extend_surfaces, snap_junctions and face_deviation off. */
MIO_API void mio_fit_cad_opts_ex_init(mio_fit_cad_opts_ex* opts);

/** What mio_fit_cad2 reports beyond mio_fit_cad_report and
 *  mio_fit_cad_report_ex (v17.11.0). Zero what you pass. */
typedef struct mio_fit_cad_report_ex2 {
    /** 1 when refine_segmentation refined the patches, else 0 (and the counts
     *  below are zero). */
    int64_t refined;
    int64_t refine_iterations; /**< the refinement's Lloyd steps kept */
    int64_t num_refine_splits;
    int64_t num_refine_merges;
    /** The area share primitives explain before and after the refinement. */
    double initial_explained_area_fraction;
    double explained_area_fraction;
    /** Of the B-spline faces, those the general freeform fit built (v17.11.0). */
    int64_t num_freeform_general;
    /** Their knot insertion rounds, summed. */
    int64_t num_freeform_refinements;
    /** Their mean pole count (0 without any). */
    double avg_freeform_poles;
    /** Exact edges found by intersecting extend_surfaces' extended surfaces. */
    int64_t num_extended_edges;
    /** B-rep vertices snap_junctions placed by its least-squares solve. */
    int64_t num_snapped_junctions;
    /** With face_deviation: the two-sided Hausdorff distance between the
     *  re-meshed solid and the skin, and the root mean square of those
     *  distances; NaN when they were not measured. */
    double hausdorff_max;
    double hausdorff_rms;
    /** 1 when every shell is closed (every edge borders two faces), else 0. */
    int64_t closed;
    /** 1 when the solid was built from the refined patches, else 0 (always 0
     *  without refine_segmentation): the OpenCASCADE backend also builds it
     *  from the patches as given and keeps that one when it is better. */
    int64_t refinement_kept;
    int64_t reserved[7]; /**< zero; room for additive growth */
} mio_fit_cad_report_ex2;

/**
 * mio_fit_cad with the options mio_fit_cad_opts has no room for (v17.11.0):
 * the segmentation refinement, the general freeform fit, the sewing tolerance,
 * extended surfaces, junction snapping and face deviation, and their report. Every pointer but
 * `mesh` is optional: NULL `opts` means every mio_fit_cad_opts_init() default and NULL `opts_ex`
 * every mio_fit_cad_opts_ex_init() default (no refinement). mio_fit_cad_ex(mesh, path, opts,
 * report, report_ex) is mio_fit_cad2(mesh, path, opts, NULL, report, report_ex, NULL). With
 * refinement on, the result also carries the refinement's "refine:*" field data, and with
 * face_deviation the "fit_cad:face_hausdorff" and "fit_cad:face_rms" field data.
 */
MIO_API mio_mesh* mio_fit_cad2(const mio_mesh* mesh, const char* step_path,
                               const mio_fit_cad_opts* opts, const mio_fit_cad_opts_ex* opts_ex,
                               mio_fit_cad_report* report, mio_fit_cad_report_ex* report_ex,
                               mio_fit_cad_report_ex2* report_ex2);

/** fit_cad's freeform modes (v17.12.0), FitCadFreeformMode's values. */
typedef enum mio_fit_cad_freeform_mode {
    MIO_FREEFORM_LEGACY = 0,   /**< the freeform stages as before v17.12.0 (the default) */
    MIO_FREEFORM_ADAPTIVE = 1, /**< general fit, parametrisation and escalation ladders */
    MIO_FREEFORM_NETWORK = 2,  /**< a quad-layout B-spline patch network per residual region */
    MIO_FREEFORM_AUTO = 3      /**< adaptive first, a network for what still fails */
} mio_fit_cad_freeform_mode;

/** FitCadParameterization's values. */
typedef enum mio_fit_cad_parameterization {
    MIO_PARAM_AUTO = 0,
    MIO_PARAM_PROJECTION = 1,
    MIO_PARAM_LSCM = 2,
    MIO_PARAM_HARMONIC = 3
} mio_fit_cad_parameterization;

/** FitCadExtraordinaryVertex's values. */
typedef enum mio_fit_cad_extraordinary_vertex {
    MIO_EV_G0 = 0,
    MIO_EV_G1 = 1,
    MIO_EV_G1X = 2,
    MIO_EV_G1XX = 3
} mio_fit_cad_extraordinary_vertex;

/** FitCadLocalRefine's values. */
typedef enum mio_fit_cad_local_refine {
    MIO_LOCAL_REFINE_KNOTS = 0,
    MIO_LOCAL_REFINE_THB = 1
} mio_fit_cad_local_refine;

/** FitCadFreeformFitSchedule's values (unreleased). */
typedef enum mio_fit_cad_fit_schedule {
    MIO_FIT_SCHEDULE_LEGACY = 0,
    MIO_FIT_SCHEDULE_CONTINUATION = 1
} mio_fit_cad_fit_schedule;

/** FitCadFreeformObjective's values (unreleased). */
typedef enum mio_fit_cad_objective {
    MIO_OBJECTIVE_DEFAULT = 0,
    MIO_OBJECTIVE_PDM = 1,
    MIO_OBJECTIVE_TDM = 2,
    MIO_OBJECTIVE_SDM = 3
} mio_fit_cad_objective;

/** FitCadNetworkG1Solve's values (unreleased). */
typedef enum mio_fit_cad_g1_solve {
    MIO_G1_SOLVE_SWEEPS = 0,
    MIO_G1_SOLVE_COUPLED = 1
} mio_fit_cad_g1_solve;

/** FitCadDemotionReason's values: column 4 of the "fit_cad:face_table" field data. */
typedef enum mio_fit_cad_demotion_reason {
    MIO_DEMOTION_NONE = 0,
    MIO_DEMOTION_PARAM_NOT_INJECTIVE = 1,
    MIO_DEMOTION_HAUSDORFF_EXCEEDED = 2,
    MIO_DEMOTION_TRIM_FAILED = 3,
    MIO_DEMOTION_SEW_FAILED = 4,
    MIO_DEMOTION_BREP_CHECK_FAILED = 5,
    MIO_DEMOTION_TOO_SMALL = 6,
    MIO_DEMOTION_NON_DISC = 7,
    MIO_DEMOTION_KERNEL_MESH_COARSE = 8,
    MIO_DEMOTION_BUDGET_EXCEEDED = 9,
    MIO_DEMOTION_OTHER = 10
} mio_fit_cad_demotion_reason;

/**
 * fit_cad's freeform-mode options (v17.12.0), beyond mio_fit_cad_opts and
 * mio_fit_cad_opts_ex. Always initialize through mio_fit_cad_opts_ex2_init():
 * an all-zero struct is the legacy mode, but turns layout_snap_to_features and
 * validate_by_surface_sampling off and resegment_rounds to 0. 128 bytes.
 */
typedef struct mio_fit_cad_opts_ex2 {
    int32_t freeform_mode;             /**< a mio_fit_cad_freeform_mode */
    int32_t freeform_parameterization; /**< a mio_fit_cad_parameterization */
    int32_t extraordinary_vertex;      /**< a mio_fit_cad_extraordinary_vertex */
    int32_t local_refine;              /**< a mio_fit_cad_local_refine */
    /** The largest normal jump across an edge between network faces, in
     *  degrees; 0 reads as the default, 1. */
    double freeform_g1_tolerance_deg;
    /** The most poles of one freeform face; 0 reads as the default, 400. */
    int64_t freeform_max_control_points;
    /** A layout patch's target size relative to the bounding-box diagonal; 0
     *  reads as the default, 0.1. */
    double layout_target_patch_size;
    /** The largest departure from valence 4 of a layout vertex, 1 to 3; 0
     *  reads as the default, 2. */
    int64_t layout_max_valence_deviation;
    /** Re-segmentation rounds of a residual region, >= 0 (default 2). */
    int64_t resegment_rounds;
    int32_t layout_snap_to_features;      /**< nonzero: layout edges snap to feature edges */
    int32_t validate_by_surface_sampling; /**< nonzero: freeform faces are sampled too */
    /** Nonzero: related primitives are fitted together (coaxial cylinders,
     *  cones, tori and spheres share one axis; parallel and perpendicular
     *  planes, nearly equal radii), each change kept only where its patch
     *  still passes its fit. Both backends; 0 (the default) leaves every
     *  primitive as fitted on its own (unreleased). */
    int32_t constrain_primitives;
    /** Nonzero: the built solid is measured against the skin (two-sided
     *  sampled distance, normal deviation, the STEP file read back), reported
     *  in mio_fit_cad_report_ex4; the solid is the same either way. Takes the
     *  former `reserved32`; 0 (the default) measures nothing (unreleased). */
    int32_t validation_report;
    /** Nonzero: every freeform face is also held to those measures before it
     *  is accepted. Takes the front of the former reserved[0] (unreleased). */
    int32_t validation_acceptance;
    /** The freeform B-spline fit's schedule, a mio_fit_cad_fit_schedule; 0
     *  (legacy) is the fit as before. Takes the former `reserved32`
     *  (unreleased). */
    int32_t freeform_fit_schedule;
    /** Its objective, a mio_fit_cad_objective; 0 (default) as before. Takes
     *  the front of the former reserved[0] (unreleased). */
    int32_t freeform_objective;
    /** Nonzero: a patch no primitive explains is first tried as a kinematic
     *  surface (a surface of linear extrusion, of revolution or a helical
     *  surface, fit_cad:type 11, 12 and 8). Takes the former `reserved32`;
     *  0 (the default) tries none (unreleased). */
    int32_t kinematic_surfaces;
    /** How the patch network reaches G1, a mio_fit_cad_g1_solve; 0 (sweeps)
     *  as before. Takes the front of the former reserved[0] (unreleased). */
    int32_t freeform_g1_solve;
    int32_t reserved32b; /**< must be zero */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_fit_cad_opts_ex2;

/** Initialize the freeform-mode options to fit_cad's defaults (legacy mode). */
MIO_API void mio_fit_cad_opts_ex2_init(mio_fit_cad_opts_ex2* opts);

/**
 * What mio_fit_cad3 reports beyond mio_fit_cad_report, mio_fit_cad_report_ex
 * and mio_fit_cad_report_ex2 (v17.12.0). 184 bytes.
 */
typedef struct mio_fit_cad_report_ex3 {
    /** 1 when OpenCASCADE's B-rep check ran on the solid (0 from the native
     *  backend, whose `valid` is its writer's topology check). */
    int64_t brep_checked;
    int32_t freeform_mode; /**< the mio_fit_cad_freeform_mode applied */
    int32_t reserved32;
    int64_t num_freeform_adaptive;
    int64_t num_network_patches;
    int64_t num_network_edges;
    int64_t num_extraordinary_vertices;
    int64_t num_resegmented;
    int64_t num_escalations;
    /** The share of the result's area on facet faces (fit_cad:type 0). */
    double facet_area_fraction;
    double max_g1_angle_deg;
    double max_freeform_distance;
    double rms_freeform_distance;
    /** Patches tried as a surface: the rows of "fit_cad:face_table", which the
     *  result carries as field data outside the legacy mode. */
    int64_t num_face_records;
    /** With constrain_primitives: the patches whose primitive took a shared
     *  axis, normal or radius, and the coaxial groups, parallel-normal
     *  families and equal-radius sets of two or more formed (unreleased). */
    int64_t num_constrained_primitives;
    int64_t num_constraint_groups;
    int64_t reserved[8]; /**< zero; room for additive growth */
} mio_fit_cad_report_ex3;

/**
 * mio_fit_cad2 with the freeform-mode options and report (v17.12.0). NULL
 * `opts_ex2` means every mio_fit_cad_opts_ex2_init() default (the legacy
 * mode); mio_fit_cad2(...) is mio_fit_cad3(..., NULL opts_ex2, ..., NULL
 * report_ex3). Outside the legacy mode the result carries the
 * "fit_cad:face_table" field data: one row per patch tried as a surface, the
 * columns patch, face, kind, param_method, demotion_reason, num_ctrl,
 * iterations, refinements, escalation_steps, max_dist, rms_dist,
 * reverse_max_dist and max_g1_angle_deg.
 */
MIO_API mio_mesh* mio_fit_cad3(const mio_mesh* mesh, const char* step_path,
                               const mio_fit_cad_opts* opts, const mio_fit_cad_opts_ex* opts_ex,
                               const mio_fit_cad_opts_ex2* opts_ex2, mio_fit_cad_report* report,
                               mio_fit_cad_report_ex* report_ex, mio_fit_cad_report_ex2* report_ex2,
                               mio_fit_cad_report_ex3* report_ex3);

/**
 * What mio_fit_cad4 reports beyond mio_fit_cad_report_ex3 (unreleased,
 * doc/fit_cad_freeform_plan.md): with opts_ex2->validation_report, the solid
 * measured against the skin. The distances are NaN, and the flags 0, when
 * nothing was measured. 272 bytes; later fields take the reserved tail.
 */
typedef struct mio_fit_cad_report_ex4 {
    int32_t validation_reported;     /**< 1 when the solid was measured */
    int32_t step_round_trip_checked; /**< 1 when the STEP file was read back */
    int32_t step_round_trip_valid;   /**< 1 when it was a valid closed solid */
    int32_t reserved32;
    /** The largest, 95th- and 99th-percentile distance of the faces' samples
     *  from the skin. */
    double cad_to_mesh_max;
    double cad_to_mesh_p95;
    double cad_to_mesh_p99;
    /** The same of the skin's vertices and facet centres from the solid. */
    double mesh_to_cad_max;
    double mesh_to_cad_p95;
    double mesh_to_cad_p99;
    /** The largest and 95th-percentile facet-normal deviation, in degrees. */
    double normal_deviation_max_deg;
    double normal_deviation_p95_deg;
    /** The read-back solid's volume over the skin's. */
    double step_round_trip_volume_ratio;
    /** The control points of the faces no primitive is. */
    int64_t total_freeform_control_points;
    /** With opts_ex2->kinematic_surfaces: the surfaces of linear extrusion
     *  and of revolution, and the helical faces the kinematic stage built.
     *  Take the front of the former reserved tail (unreleased). */
    int64_t num_extrusion;
    int64_t num_revolution;
    int64_t num_kinematic_helical;
    /** Outside the legacy mode: the largest G1 angle between network faces
     *  away from the extraordinary vertices and next to them only, in
     *  degrees; with freeform_g1_solve, the regions whose coupled solve was
     *  kept (unreleased). */
    double max_g1_angle_away_deg;
    double max_g1_angle_at_ev_deg;
    int64_t num_coupled_regions;
    int64_t reserved[16]; /**< zero; room for additive growth */
} mio_fit_cad_report_ex4;

/**
 * mio_fit_cad3 with the validation report (unreleased). mio_fit_cad3(...) is
 * mio_fit_cad4(..., NULL report_ex4). With opts_ex2->validation_report the
 * result carries the "fit_cad:face_deviation" field data: per face, the
 * columns cad_to_mesh_max, cad_to_mesh_p95, mesh_to_cad_max,
 * normal_max_deg and num_samples.
 */
MIO_API mio_mesh* mio_fit_cad4(const mio_mesh* mesh, const char* step_path,
                               const mio_fit_cad_opts* opts, const mio_fit_cad_opts_ex* opts_ex,
                               const mio_fit_cad_opts_ex2* opts_ex2, mio_fit_cad_report* report,
                               mio_fit_cad_report_ex* report_ex, mio_fit_cad_report_ex2* report_ex2,
                               mio_fit_cad_report_ex3* report_ex3,
                               mio_fit_cad_report_ex4* report_ex4);

/* ---------------------------------------------------------------------
 * Isogeometric layer (v16.43.0): evaluate, refine and sample the NURBS model
 * a reader kept in a mio_format_info handle -- an "mfem" NURBS mesh's patches
 * or the trimmed faces of a "cad_json", "step" or "iges" B-rep -- without going
 * through its sampling. See doc/iga.md.
 * --------------------------------------------------------------------- */

/**
 * Options for mio_iga_refine and mio_iga_sample. Same ABI rules as above;
 * always initialize through mio_iga_opts_init(): the subdivisions default to 1
 * and trim_samples to 16, so an all-zero struct is NOT the default.
 */
typedef struct mio_iga_opts {
    /** mio_iga_refine: parts every nonzero knot span is split into, per
     *  direction (1 = none; 1 to 64). An "mfem" model refines every direction alike. */
    int32_t subdivisions[3];
    /** mio_iga_refine: degrees to add per direction, applied before the knots are inserted. */
    int32_t elevate[3];
    /** The sampling: cells per knot span and direction; 0 is automatic (one per
     *  span, about 16 per direction on a trimmed face, the MFEM reader's own
     *  sampling for an "mfem" model). 0 to 64. */
    int32_t sample_subdivisions;
    /** B-rep: points per knot span a trimming curve is sampled at; 2 to 4096. */
    int32_t trim_samples;
    /** B-rep: nonzero samples the edges that have a 3-D curve as line cells. */
    int32_t edges;
    /** B-rep: nonzero keeps only the cells inside the trimming loops. */
    int32_t trim;
    int32_t reserved32[2]; /**< must be zero */
    int64_t reserved[6];   /**< must be zero; room for additive growth */
} mio_iga_opts;

/** Initialize IGA options: no refinement, automatic sampling, 16 trim samples, edges and trimming
 * on. */
MIO_API void mio_iga_opts_init(mio_iga_opts* opts);

/**
 * Refine every patch (every face surface of a B-rep) exactly: degree elevation by
 * `opts->elevate`, then knot insertion splitting each nonzero span in
 * `opts->subdivisions` parts. The geometry, fields and trimming loops do not
 * change. The refined model is sampled (see `sample_subdivisions`).
 *
 * @param info    an "mfem" (NURBS mesh), "cad_json", "step" or "iges" handle from
 *                mio_read_with_info(); anything else fails with MIO_ERR_INVALID_ARG.
 * @param opts    options; NULL means every mio_iga_opts_init() default.
 * @param refined optional out: a new handle holding the refined model, of the
 *                same format, for mio_write_with_info() with the returned mesh
 *                (free with mio_format_info_free).
 * @return the sampled mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_iga_refine(const mio_format_info* info, const mio_iga_opts* opts,
                                 mio_format_info** refined);

/**
 * Sample a NURBS model into Lagrange cells (`opts->sample_subdivisions`,
 * `trim_samples`, `edges`, `trim`): for a NURBS mesh one block of the highest
 * degree's line, quad or hexahedron family cells with the NURBS fields as point
 * data and Int64 cell data "iga:patch" and "iga:span"; for a B-rep the cells
 * read_cad_json() makes.
 *
 * @param mapped optional out: a new handle holding the model with the sampling's
 *               cell-to-patch maps filled (free with mio_format_info_free).
 */
MIO_API mio_mesh* mio_iga_sample(const mio_format_info* info, const mio_iga_opts* opts,
                                 mio_format_info** mapped);

/** What mio_iga_evaluation_array reads. */
typedef enum mio_iga_array {
    /** Float64 (N, space dimension). */
    MIO_IGA_POINTS = 0,
    /** Float64 (N, parametric dimension, space dimension): d x / d u_k; with derivatives = 1. */
    MIO_IGA_DERIVATIVES = 1,
    /** Float64 (N, 3): the unit normals of a surface in 3-D; with derivatives = 1. */
    MIO_IGA_NORMALS = 2,
    /** UInt8 (N): 1 where a B-rep face's trimming loops contain the point. */
    MIO_IGA_INSIDE = 3,
    /** Float64 (N, components): NURBS field `index` of a patch. */
    MIO_IGA_FIELD = 4,
    /** Float64 (N, parametric dimension, parametric dimension, space dimension):
     *  the symmetric second derivatives d2 x / d u_k d u_l; with derivatives = 2. */
    MIO_IGA_SECOND_DERIVATIVES = 5
} mio_iga_array;

/** Opaque result of mio_iga_evaluate. Destroy with mio_iga_evaluation_free(). */
typedef struct mio_iga_evaluation mio_iga_evaluation;

/**
 * Evaluate patch `patch` of an "mfem" model, or face `patch` of a B-rep, at
 * `num_points` parametric coordinates: `params` holds `num_points * d` doubles
 * (d the parametric dimension: mio_nurbs_info_int(MIO_NURBS_PATCHES, patch,
 * field 0), 2 for a face), point after point, each inside the knot range.
 *
 * @param derivatives 0; 1 for the first derivatives and the surface normals; 2
 *        also for the second derivatives (MIO_IGA_SECOND_DERIVATIVES).
 * @param trim_samples B-rep: points per knot span a trimming curve is sampled at.
 * @return the result (free with mio_iga_evaluation_free), or NULL on failure.
 */
MIO_API mio_iga_evaluation* mio_iga_evaluate(const mio_format_info* info, int64_t patch,
                                             const double* params, int64_t num_points,
                                             int32_t derivatives, int32_t trim_samples);

/** The number of NURBS fields the evaluation carries, or -1 on an invalid handle. */
MIO_API int64_t mio_iga_evaluation_num_fields(const mio_iga_evaluation* evaluation);

/**
 * Borrow an array of the evaluation until it is freed. Any out pointer may be
 * NULL; `shape` must hold MIO_MAX_NDIM entries. An array the evaluation does not
 * hold (derivatives not requested, no trimming for MIO_IGA_INSIDE, a surface not
 * in 3-D for the normals) fails with MIO_ERR_INVALID_ARG.
 */
MIO_API mio_status mio_iga_evaluation_array(const mio_iga_evaluation* evaluation, int32_t which,
                                            int64_t index, const void** data, mio_dtype* dtype,
                                            int32_t* ndim, int64_t* shape);

/** Destroy an evaluation. NULL is a no-op. */
MIO_API void mio_iga_evaluation_free(mio_iga_evaluation* evaluation);

/**
 * The point of patch `patch` (0-based) of a NURBS model closest to each of
 * `num_points` query points: `points` is `num_points * space_dim` doubles
 * (row-major, space_dim the patch's), a curve or a surface, rational or not
 * (see doc/iga.md). Each output pointer is optional and caller-allocated:
 * `params` `num_points * d` doubles (d the patch's parametric dimension, 1 or
 * 2, so `2 * num_points` always suffices), `closest` `num_points * space_dim`,
 * `distances` `num_points`; `param_dim` receives d.
 * @return MIO_OK, or MIO_ERR_INVALID_ARG with mio_last_error() for a volume, a
 *         B-rep, a bad patch or a non-finite point.
 */
MIO_API mio_status mio_iga_closest_point(const mio_format_info* info, int64_t patch,
                                         const double* points, int64_t num_points, double* params,
                                         double* closest, double* distances, int32_t* param_dim);

/**
 * Options for mio_iga_remove_knots (72 bytes). Initialize through
 * mio_iga_remove_opts_init().
 */
typedef struct mio_iga_remove_opts {
    /** The patch, 0-based. */
    int64_t patch;
    /** The parametric direction to remove knots from, 0-based. */
    int32_t direction;
    /** The sampling of the returned cells: cells per knot span, 0 automatic (0 to 64). */
    int32_t sample_subdivisions;
    /** The largest deviation of the geometry; 0 removes only what is exact up to rounding. */
    double tolerance;
    /** The knot values to remove, each entry one copy; NULL or num_knots == 0 asks for every
     *  copy of every interior knot. */
    const double* knots;
    int64_t num_knots;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_iga_remove_opts;

/** Initialize knot-removal options: patch 0, direction 0, tolerance 0, every knot, automatic
 * sampling. */
MIO_API void mio_iga_remove_opts_init(mio_iga_remove_opts* opts);

/**
 * Knot removal on one patch of a NURBS model (The NURBS Book's A5.8; see
 * doc/iga.md): interior knots of `opts->direction` go while the geometry and
 * the NURBS fields move by at most `opts->tolerance`. The reduced model is
 * sampled again, like mio_iga_refine.
 *
 * @param reduced optional out: a new handle holding the reduced model (free
 *                with mio_format_info_free).
 * @param capacity entries the three report arrays can hold.
 * @param report_knots optional out: each distinct knot value tried, ascending.
 * @param report_requested optional out: the copies asked for of each.
 * @param report_removed optional out: the copies removed of each.
 * @param num_report optional out: the number of distinct knot values (may exceed
 *                   capacity, which only limits what is written).
 * @return the sampled cells (free with mio_mesh_free), or NULL on failure (a bad patch,
 *         direction or tolerance, a knot that is not an interior knot, a B-rep, a model
 *         whose topology joins several patches): see mio_last_error().
 */
MIO_API mio_mesh* mio_iga_remove_knots(const mio_format_info* info, const mio_iga_remove_opts* opts,
                                       mio_format_info** reduced, int64_t capacity,
                                       double* report_knots, int32_t* report_requested,
                                       int32_t* report_removed, int64_t* num_report);

/**
 * Bezier extraction of one patch of a NURBS model: every interior knot raised
 * to multiplicity p, the net cut into one VTK_BEZIER_CURVE, _QUADRILATERAL or
 * _HEXAHEDRON cell per knot-span product ((p+1)^d unshared points each, in
 * Cartesian coordinates), with Float64 cell data "HigherOrderDegrees" (cells x
 * 3), Int64 "iga:patch" and "iga:span", point data "RationalWeights" when the
 * patch is rational and the NURBS fields. See doc/iga.md.
 *
 * @param info  a model handle of a NURBS mesh (not a B-rep).
 * @param patch the patch, 0-based.
 * @return the cells (free with mio_mesh_free), or NULL on failure (a bad patch,
 *         unequal degrees, a B-rep): see mio_last_error().
 */
MIO_API mio_mesh* mio_iga_bezier_extract(const mio_format_info* info, int64_t patch);

/* ---------------------------------------------------------------------
 * Mesh generation from CAD (v17.13.0): a conforming triangle mesh of the
 * faces of the B-rep a "cad_json", "step" or "iges" reader kept in a
 * mio_format_info handle, at one target edge size, with no CAD kernel.
 * See doc/mesh_cad.md.
 * --------------------------------------------------------------------- */

/** Why a face was left out (MeshCadFaceStatus). */
typedef enum mio_mesh_cad_face_status {
    MIO_MESH_CAD_OK = 0,
    MIO_MESH_CAD_EMPTY = 1,             /**< its loops enclose nothing */
    MIO_MESH_CAD_OPEN_LOOP = 2,         /**< its loops do not bound a domain consistently */
    MIO_MESH_CAD_SELF_INTERSECTING = 3, /**< its boundary meets itself, even after splitting */
    MIO_MESH_CAD_DEGENERATE = 4,        /**< distinct boundary samples coincide */
    MIO_MESH_CAD_PROJECTION_FAILED = 5, /**< an edge could not be carried to its trim */
    MIO_MESH_CAD_BUDGET_EXCEEDED = 6,   /**< more points than max_points */
    MIO_MESH_CAD_UNSUPPORTED = 7,       /**< an invalid surface or trim */
    MIO_MESH_CAD_OTHER = 8
} mio_mesh_cad_face_status;

/** How smoothing moves an interior point (MeshCadSmoothing). */
typedef enum mio_mesh_cad_smoothing {
    MIO_MESH_CAD_SMOOTH_LAPLACIAN = 0, /**< toward the centroid of its neighbours */
    MIO_MESH_CAD_SMOOTH_ODT = 1        /**< to its star's area-weighted circumcentre */
} mio_mesh_cad_smoothing;

/** The bins of mio_mesh_cad_surface_angle_histogram(): 10 degrees each, 0 to 180. */
#define MIO_MESH_CAD_ANGLE_BINS 18

/**
 * Options for mio_mesh_cad_surface. Same ABI rules as above; always initialize
 * through mio_mesh_cad_surface_opts_init() (the flags default on and
 * max_points to 50000000, so an all-zero struct is NOT the default), then set
 * target_size, which is required.
 */
typedef struct mio_mesh_cad_surface_opts {
    double target_size;           /**< the target edge length h; required, > 0 */
    double max_chordal_deviation; /**< sagitta cap of the boundary segments; 0 is off */
    double tolerance;             /**< 0: 1e-7 of the control nets' box diagonal */
    int64_t min_points_per_edge;  /**< at least this many points inside every edge */
    int64_t max_points;           /**< the most points in the result */
    int32_t record_face_ids; /**< nonzero: "cad:face" cell data and a face:<k> region per face */
    int32_t edges;           /**< nonzero: a line block of the edges with "cad:edge" */
    int32_t match_unreferenced_trims; /**< nonzero: pair trims no edge names by their images */
    int32_t strict;                   /**< nonzero: fail when any face cannot be meshed */
    /** v17.15.0: refine until every angle on the surface is at least this
     *  (degrees, under 60); 0 keeps the unrefined mesh. */
    double min_angle_deg;
    int32_t smooth_iterations; /**< v17.15.0: passes of guarded smoothing; 0 is none */
    int32_t smooth_method;     /**< v17.15.0: a mio_mesh_cad_smoothing */
    /** v17.16.0: 1 linear triangles; 2 and 3 curved triangle6 and triangle10
     *  (and line3, line4), their nodes on the surface and edges; 0 is 1. */
    int32_t order;
    /** v17.18.0: rings of points seeded around each pole, so it is no longer
     *  a fan's apex; 0 keeps the fan, at most 8. */
    int32_t pole_rings;
    /** v17.18.0: the size's largest growth, |grad h| <= grading - 1; 0 is
     *  1.5. Acts only with curvature_deviation or cells_across_gaps on. */
    double grading;
    /** v17.18.0: size each region so a chord sits at most this far from the
     *  surface (by its largest principal curvature); 0 is off. */
    double curvature_deviation;
    /** v17.18.0: size each region so at least this many elements span its
     *  local feature size (a wall's thickness, a slot's width); 0 is off.
     *  This fills the options' tail: further options take a new entry point. */
    double cells_across_gaps;
} mio_mesh_cad_surface_opts;

/** What mio_mesh_cad_surface did. */
typedef struct mio_mesh_cad_surface_report {
    int64_t num_points;
    int64_t num_triangles;
    int64_t num_edge_segments;
    int64_t num_faces;
    int64_t num_failed;
    int64_t num_edges;              /**< edges discretised, named and implicit */
    int64_t num_open_edges;         /**< triangle edges used once */
    int64_t num_non_manifold_edges; /**< used more than twice */
    int64_t num_misoriented_edges;  /**< used twice the same way round */
    int64_t num_degenerate_dropped; /**< triangles a pole collapsed */
    double tolerance;               /**< the geometric tolerance used */
    double min_angle_deg;
    double max_angle_deg;
    double min_edge;
    double max_edge;
    double max_edge_gap;  /**< how far two uses of one edge or corner disagree */
    int64_t num_warnings; /**< see mio_mesh_cad_surface_warnings() */
    /* v17.15.0: refinement and smoothing. */
    int64_t num_refinement_points; /**< points refinement added, inside faces and on edges */
    int64_t num_faces_below_bound; /**< faces with a triangle under min_angle_deg */
    int64_t num_smoothed;          /**< moves smoothing kept */
    double min_input_angle_deg;    /**< the sharpest corner under 60 degrees; 180 for none */
    /** v17.16.0: curved elements whose Jacobian was not positive everywhere,
     *  written straight-sided. */
    int64_t num_curved_straightened;
    int64_t reserved[3]; /**< zeroed */
} mio_mesh_cad_surface_report;

/**
 * A corner that keeps triangles under min_angle_deg (MeshCadCorner): two trims
 * meeting at less than 60 degrees in the face's plane, or a pole.
 */
typedef struct mio_mesh_cad_corner {
    int64_t face;
    int64_t point; /**< the mesh point at it */
    double u;      /**< its parameters on the face */
    double v;
    double x[3];
    double angle_deg;      /**< in the face's plane; 0 at a pole */
    double min_forced_deg; /**< the smallest angle of the triangles it forces */
    double reach;          /**< a pole's reach on the surface; 0 for a small angle */
    int32_t pole;          /**< nonzero: a pole */
    int32_t reserved0;
    int64_t reserved[4];
} mio_mesh_cad_corner;

/** Initialize mesh_cad_surface options: every flag on, no deflection, automatic tolerance. */
MIO_API void mio_mesh_cad_surface_opts_init(mio_mesh_cad_surface_opts* opts);

/**
 * Triangulate the faces of a B-rep into one conforming surface mesh: each edge
 * sampled once and shared by the faces that use it, each face a constrained
 * Delaunay triangulation of its parameters lifted onto its surface. A face
 * that cannot be meshed is left out and recorded (mio_mesh_cad_surface_face_status
 * and _reason), never meshed wrong; with `strict` the call fails instead.
 *
 * @param info   a "cad_json", "step" or "iges" handle from mio_read_with_info();
 *               anything else fails with MIO_ERR_INVALID_ARG.
 * @param opts   options (target_size set); NULL fails, since the size is required.
 * @param report receives the summary, or NULL.
 * @return the surface mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_mesh_cad_surface(const mio_format_info* info,
                                       const mio_mesh_cad_surface_opts* opts,
                                       mio_mesh_cad_surface_report* report);

/**
 * The status (mio_mesh_cad_face_status) of face `face` in this thread's last
 * mio_mesh_cad_surface call, or -1 when out of range.
 */
MIO_API int32_t mio_mesh_cad_surface_face_status(int64_t face);

/**
 * Why face `face` of this thread's last call was left out (empty when meshed).
 * String rule 5: required byte length excluding NUL, -1 on error.
 */
MIO_API int64_t mio_mesh_cad_surface_face_reason(int64_t face, char* buf, int64_t buflen);

/**
 * The warnings of this thread's last mio_mesh_cad_surface call, one per line.
 * String rule 5: required byte length excluding NUL, -1 on error.
 */
MIO_API int64_t mio_mesh_cad_surface_warnings(char* buf, int64_t buflen);

/**
 * v17.15.0: the angle histogram of this thread's last mio_mesh_cad_surface
 * call, every angle of every triangle on the surface in 10-degree bins. Copies
 * min(n, MIO_MESH_CAD_ANGLE_BINS) bins into `bins` (which may be NULL when n
 * is 0) and returns MIO_MESH_CAD_ANGLE_BINS, or -1 on error.
 */
MIO_API int64_t mio_mesh_cad_surface_angle_histogram(int64_t* bins, int64_t n);

/** v17.15.0: how many corners this thread's last call reported, every face's. */
MIO_API int64_t mio_mesh_cad_surface_num_corners(void);

/**
 * v17.15.0: corner `index` (0 .. mio_mesh_cad_surface_num_corners() - 1) of
 * this thread's last call, in face order then mesh-point order.
 */
MIO_API mio_status mio_mesh_cad_surface_corner(int64_t index, mio_mesh_cad_corner* corner);

/** The metric a face is meshed in (v17.19.0), MeshCadMetric's values. */
typedef enum mio_mesh_cad_metric {
    MIO_MESH_CAD_METRIC_MEAN = 0,   /**< the face's mean first fundamental form (the default) */
    MIO_MESH_CAD_METRIC_VARYING = 1 /**< the surface's metric as it varies over the face */
} mio_mesh_cad_metric;

/**
 * Options of mio_mesh_cad_surface2 beyond mio_mesh_cad_surface_opts (v17.19.0),
 * whose reserved tail is spent. Same ABI rules as above; always initialize
 * through mio_mesh_cad_surface_opts_ex_init(). Every pointer is borrowed for
 * the call only.
 *
 * Given sizes (roadmap 6.3.1) join the size field the curvature and gap sizes
 * make, the smallest at a point winning, graded by `grading`; they only
 * refine (nothing is coarser than target_size). A face size covers every
 * point of the face (0-based indices into the B-rep's faces), an edge size
 * every point of the edge (into its edges); the background's one-component
 * point_data `background_array` is the size at its points, read at its
 * nearest surface point (a volume mesh is skinned first).
 */
typedef struct mio_mesh_cad_surface_opts_ex {
    int32_t metric;                 /**< a mio_mesh_cad_metric */
    int32_t virtual_edges;          /**< nonzero: sample chains of short edges as one (6.5.2) */
    const int64_t* face_size_faces; /**< num_face_sizes face indices */
    const double* face_sizes;       /**< their sizes */
    int64_t num_face_sizes;
    const int64_t* edge_size_edges; /**< num_edge_sizes edge indices */
    const double* edge_sizes;       /**< their sizes */
    int64_t num_edge_sizes;
    const mio_mesh* background;   /**< NULL: none */
    const char* background_array; /**< NULL or "": "size" */
    /** v17.20.0: mesh a face whose metric's condition number over its coarse
     *  mesh exceeds this in a flattening of that mesh (6.4.4); 0 is off,
     *  otherwise above 1; at order 2 or 3 the curved nodes sit at the
     *  flattening's coordinates. */
    double reparam_condition_number;
    /** v17.20.0: nonzero: accept the gaps the model declares (6.5.1); 1 from
     *  mio_mesh_cad_surface_opts_ex_init() since v19.0.0, zero is off. */
    int32_t model_tolerances;
    /** v17.20.0: nonzero: mesh sliver faces with a neighbour (6.5.2); 1 from
     *  mio_mesh_cad_surface_opts_ex_init() since v19.0.0, zero is off. */
    int32_t virtual_faces;
    /** v17.20.0: nonzero: lop acute corners (Pav and Walkington 2005) in place
     *  of concentric shells (6.2.3); only with refinement. */
    int32_t lop_corners;
    /** Unreleased (roadmap 6.6.3): nonzero, with order 2 or 3: move a face's
     *  own high-order nodes on the surface (quads' too) to untangle a folded
     *  curved element before it is straightened (Toulorge et al. 2013). */
    int32_t untangle;
    /** Since v17.22.0 (roadmap 6.10.2): an anisotropic metric from a field's
     *  Hessian, the 9-component point_data `metric_array` of
     *  `metric_background` (unreleased: or a 1-component one, the field
     *  itself, whose Hessian is then taken), with the target interpolation
     *  error `metric_error` (positive): its metric R |L| R^T /
     *  (8 metric_error), its sizes between a 64th of target_size and the
     *  local size, sizes the triangles in every direction (Loseille and
     *  Alauzet 2011), at any order (mio_mesh_cad_surface_min_metric_angle).
     *  NULL: none. */
    const mio_mesh* metric_background;
    const char* metric_array; /**< the Hessian's (e.g. "f:hessian") or the field's name */
    double metric_error;
    /** Unreleased (roadmap 6.8): a mio_mesh_cad_quads; with order 2 or 3
     *  either mode writes quad9 or quad16 (6.8.3) beside triangle6 or
     *  triangle10; MIO_MESH_CAD_QUADS_ALL takes no virtual_edges. */
    int32_t quads;
    /** Unreleased (roadmap 6.8.1): a mio_mesh_cad_quad_pairs, how triangles
     *  pair into quads (0, the default, a maximum matching). */
    int32_t quad_pairs;
    int64_t reserved[1]; /**< zero */
} mio_mesh_cad_surface_opts_ex;

/** Quadrilaterals (roadmap 6.8): none, quad-dominant (pairs of triangles
 *  recombined where they make a good quad), or all-quad (the quad-dominant
 *  mesh of twice the size, each quad split into four and each triangle into
 *  three; the size sources asked for twice their size). */
typedef enum mio_mesh_cad_quads {
    MIO_MESH_CAD_QUADS_NONE = 0,
    MIO_MESH_CAD_QUADS_DOMINANT = 1,
    MIO_MESH_CAD_QUADS_ALL = 2
} mio_mesh_cad_quads;

/** How triangles pair into quads (roadmap 6.8.1). */
typedef enum mio_mesh_cad_quad_pairs {
    /** A maximum-cardinality matching of greatest total quality (Blossom-quad). */
    MIO_MESH_CAD_QUAD_PAIRS_MATCHING = 0,
    /** Best pair first. */
    MIO_MESH_CAD_QUAD_PAIRS_GREEDY = 1
} mio_mesh_cad_quad_pairs;

/** Initialize the extended options: the mean metric, no virtual edges, no
 *  given sizes, no background, no reparametrisation, the model's tolerances
 *  and virtual faces (both 1 since v19.0.0: a struct zeroed by hand has them
 *  off), no corner lopping, no metric background, no untangling and no
 *  quads. */
MIO_API void mio_mesh_cad_surface_opts_ex_init(mio_mesh_cad_surface_opts_ex* opts);

/**
 * mio_mesh_cad_surface with the extended options (v17.19.0); a NULL `opts_ex`
 * is every mio_mesh_cad_surface_opts_ex_init() default, which is
 * mio_mesh_cad_surface(info, opts, report).
 */
MIO_API mio_mesh* mio_mesh_cad_surface2(const mio_format_info* info,
                                        const mio_mesh_cad_surface_opts* opts,
                                        const mio_mesh_cad_surface_opts_ex* opts_ex,
                                        mio_mesh_cad_surface_report* report);

/**
 * v17.19.0: the edges (0-based B-rep edge indices) whose sampling this
 * thread's last call found finer than face `face`'s given size allows (6.3.8):
 * copies up to `n` into `edges` and returns how many there are, or -1 for a
 * face out of range.
 */
MIO_API int64_t mio_mesh_cad_surface_face_size_limits(int64_t face, int64_t* edges, int64_t n);

/** v17.19.0: how many virtual edges (6.5.2) this thread's last call made. */
MIO_API int64_t mio_mesh_cad_surface_num_virtual_edges(void);

/**
 * v17.19.0: virtual edge `index`'s chain of B-rep edge indices: copies up to
 * `n` into `edges` and returns its length, or -1 for an index out of range.
 */
MIO_API int64_t mio_mesh_cad_surface_virtual_edge(int64_t index, int64_t* edges, int64_t n);

/**
 * v17.20.0: how many faces this thread's last call found over
 * `reparam_condition_number` (6.4.4), meshed in their flattening or declined.
 */
MIO_API int64_t mio_mesh_cad_surface_num_reparametrised(void);

/**
 * v17.20.0: reparametrised face record `index`: its face, its condition number
 * over its coarse mesh and in its flattening (0 when none was built), and its
 * method: 1 least-squares conformal, 2 mean-value on a circle, 3 between two
 * concentric circles (an annulus), 0 declined
 * (see mio_mesh_cad_surface_reparam_reason). Any output may be NULL.
 */
MIO_API mio_status mio_mesh_cad_surface_reparametrised(int64_t index, int64_t* face,
                                                       double* condition_number,
                                                       double* condition_number_disc,
                                                       int32_t* method);

/** v17.20.0: why reparametrised record `index` was declined ("" when taken),
 *  copied as mio_mesh_cad_surface_face_reason does. */
MIO_API int64_t mio_mesh_cad_surface_reparam_reason(int64_t index, char* buf, int64_t buflen);

/** v17.20.0: how many sliver faces this thread's last call found (6.5.2). */
MIO_API int64_t mio_mesh_cad_surface_num_merged_faces(void);

/**
 * v17.20.0: sliver record `index`: the sliver's and its host's face indices
 * (-1 for no host), its width (twice its area over its perimeter) and
 * whether it was meshed with the host. Any output may be NULL.
 */
MIO_API mio_status mio_mesh_cad_surface_merged_face(int64_t index, int64_t* sliver, int64_t* host,
                                                    double* width, int32_t* merged);

/** v17.20.0: the B-rep edges sliver record `index` shares with its host:
 *  copies up to `n` and returns how many, or -1 for an index out of range. */
MIO_API int64_t mio_mesh_cad_surface_merged_face_edges(int64_t index, int64_t* edges, int64_t n);

/** v17.20.0: why sliver record `index` was not merged ("" when it was). */
MIO_API int64_t mio_mesh_cad_surface_merged_face_reason(int64_t index, char* buf, int64_t buflen);

/** Where a model's declared tolerance accepted a gap (v17.20.0, 6.5.1). */
typedef enum mio_mesh_cad_tolerance_where {
    MIO_MESH_CAD_TOLERANCE_CLOSED_START = 0, /**< a closed edge's uses start at one point */
    MIO_MESH_CAD_TOLERANCE_CORNER = 1,       /**< a corner's uses lie within it */
    MIO_MESH_CAD_TOLERANCE_PROJECTION = 2,   /**< an edge's uses lie within it */
    MIO_MESH_CAD_TOLERANCE_PAIRING = 3       /**< the file-level tolerance paired trims no
                                                  edge names (Kratos `model_tolerance`) */
} mio_mesh_cad_tolerance_where;

/** v17.20.0: how many places a declared tolerance accepted a gap (6.5.1). */
MIO_API int64_t mio_mesh_cad_surface_num_tolerance_uses(void);

/**
 * v17.20.0: tolerance use `index`: the B-rep edge, the tolerance it declares,
 * the gap accepted and where (a mio_mesh_cad_tolerance_where). Any output
 * may be NULL.
 */
MIO_API mio_status mio_mesh_cad_surface_tolerance_use(int64_t index, int64_t* edge,
                                                      double* declared, double* gap,
                                                      int32_t* where);

/** Unreleased (6.6.3): how many curved elements this thread's last call kept
 *  curved by untangling, which straightening alone would have made
 *  straight-sided. */
MIO_API int64_t mio_mesh_cad_surface_num_untangled(void);

/**
 * Unreleased (6.8): this thread's last call's quads, the triangles left
 * beside them, and the least scaled Jacobian of a quad (0 with none). Any
 * output may be NULL.
 */
MIO_API mio_status mio_mesh_cad_surface_quad_stats(int64_t* num_quads,
                                                   int64_t* num_leftover_triangles,
                                                   double* min_scaled_jacobian);

/** Unreleased (6.10.2): with a metric_background, the least corner angle of a
 *  cell of this thread's last call measured in the metric at its centroid,
 *  in degrees (the measure refinement judges by); 0 without one. */
MIO_API double mio_mesh_cad_surface_min_metric_angle(void);

/* ---- project_to_cad (roadmap 6.10.1) ------------------------------------ */

/**
 * Options of mio_project_to_cad. Initialise with mio_project_to_cad_opts_init.
 * 64 bytes, with a reserved tail.
 */
typedef struct mio_project_to_cad_opts {
    /** The cell data naming each triangle's or quad's CAD face; NULL is "cad:face". */
    const char* face_array;
    /** The cell data naming each line's CAD edge; NULL is "cad:edge". */
    const char* edge_array;
    /** A point farther than this from where it would go stays (0: no limit). */
    double max_distance;
    /** Samples per knot span when testing a face's trims (0 is 16; 2 to 1024). */
    int32_t trim_samples;
    int32_t reserved_pad;
    int64_t reserved[4];
} mio_project_to_cad_opts;

/** What mio_project_to_cad did. 96 bytes, with a reserved tail. */
typedef struct mio_project_to_cad_report {
    int64_t num_projected;    /**< points moved onto a face or an edge */
    int64_t num_on_edges;     /**< of those, onto an edge */
    int64_t num_corners;      /**< of those, on two or more edges */
    int64_t num_ambiguous;    /**< on two faces and no edge: left */
    int64_t num_too_far;      /**< beyond max_distance: left */
    int64_t num_failed;       /**< whose face or edge is unusable: left */
    int64_t num_outside_trim; /**< projected outside their face's trims */
    double max_move;          /**< the largest distance a point moved */
    int64_t num_on_curves;    /**< of those on edges, onto the edge's own 3-D curve */
    int64_t reserved[3];
} mio_project_to_cad_report;

MIO_API void mio_project_to_cad_opts_init(mio_project_to_cad_opts* opts);

/**
 * Move every point of `mesh` onto the CAD face or edge its cells name
 * (`cad:face` on triangles and quads, `cad:edge` on lines, as
 * mio_mesh_cad_surface writes them) of the B-rep in `info` (a "cad_json",
 * "step" or "iges" mio_format_info): a point on one edge's lines onto that
 * edge (its own 3-D curve where the model gives one its trim follows, else
 * the trim lifted through its face), on two or more (a corner) onto the
 * lowest, a point whose cells name
 * one face onto that face's surface (Newton point inversion); a point on two
 * faces and no edge stays. A projection outside its face's trims is kept and
 * counted. Data and regions pass through; only coordinates change.
 *
 * @param opts   NULL for the defaults.
 * @param report out, nullable.
 * @return the projected mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_project_to_cad(const mio_mesh* mesh, const mio_format_info* info,
                                     const mio_project_to_cad_opts* opts,
                                     mio_project_to_cad_report* report);

/**
 * The points the thread's last mio_project_to_cad projected outside their
 * face's trims, ascending: copies up to `n` into `points` and returns the
 * full count.
 */
MIO_API int64_t mio_project_to_cad_outside_trim(int64_t* points, int64_t n);

/* ---- error_size (roadmap 6.10.2) ---------------------------------------- */

/**
 * Options of mio_error_size. Initialise with mio_error_size_opts_init.
 * 80 bytes, with a reserved tail.
 */
typedef struct mio_error_size_opts {
    /** The one-component cell_data indicator; NULL is "error:zz". */
    const char* error_array;
    /** The target global error, in the indicator's norm (positive). */
    double target_error;
    /** The indicator's rate in the cell size (positive; 1 for linear cells). */
    double order;
    /** The sizes' bounds; 0 is none. */
    double min_size;
    double max_size;
    /** The point_data array written; NULL is "size". */
    const char* output;
    /** Nonzero to replace an existing array of that name. */
    int32_t overwrite;
    int32_t reserved_pad;
    int64_t reserved[3];
} mio_error_size_opts;

/** What mio_error_size did. 64 bytes, with a reserved tail. */
typedef struct mio_error_size_report {
    int64_t num_cells;   /**< cells evaluated */
    int64_t num_skipped; /**< cells whose indicator or size is not finite */
    int64_t num_clamped; /**< cell sizes the bounds clamped */
    double min_size;     /**< the least point size written */
    double max_size;     /**< the greatest */
    int64_t reserved[3];
} mio_error_size_report;

MIO_API void mio_error_size_opts_init(mio_error_size_opts* opts);

/**
 * A per-point size field from a per-cell error indicator (what
 * mio_estimate_error writes): the adaptive procedure of Zienkiewicz and Zhu
 * (1987). With N cells evaluated and a target global error eta, a cell of
 * diameter h_K and indicator eta_K asks h_K (eta / sqrt(N) / eta_K)^(1/order),
 * clamped to [min_size, max_size]; a point takes the least of its cells' (NaN
 * where none is evaluated). The result feeds mio_mesh_cad_surface2's
 * `background`. Geometry, regions and arrays pass through.
 *
 * @param opts   must name a positive target_error (mio_error_size_opts_init
 *               leaves it 0).
 * @param report out, nullable.
 * @return the mesh with the size array (free with mio_mesh_free), or NULL on
 *         failure.
 */
MIO_API mio_mesh* mio_error_size(const mio_mesh* mesh, const mio_error_size_opts* opts,
                                 mio_error_size_report* report);

/* ---- check_conformity (roadmap 3.2.1) ----------------------------------- */

/** Which find_interface mode suits a mesh, as mio_check_conformity judges it. */
typedef enum mio_conformity_mode {
    MIO_CONFORMITY_CONFORMING = 0, /**< nothing reported */
    MIO_CONFORMITY_WELD = 1,       /**< only unwelded facets: merge the points first */
    MIO_CONFORMITY_PROXIMITY = 2   /**< hanging nodes or partly overlapping facets */
} mio_conformity_mode;

/**
 * Options of mio_check_conformity. Initialise with mio_conformity_opts_init.
 * 48 bytes, with a reserved tail.
 */
typedef struct mio_conformity_opts {
    /** Distances at or below this fraction of the examined facets' bounding-box
     *  diagonal count as zero (init: 1e-9). */
    double tolerance;
    /** Nonzero to attach the Int64 conformity:hanging point data (init: 1). */
    int32_t attach_flags;
    int32_t reserved32; /**< must be zero */
    int64_t reserved[4];
} mio_conformity_opts;

/** What mio_check_conformity found. 104 bytes, with a reserved tail. */
typedef struct mio_conformity_report {
    int64_t dimension;               /**< 3, 2, or 0 when nothing was examined */
    int64_t num_hanging_nodes;       /**< points on a volume cell's face it does not use */
    int64_t num_t_junctions;         /**< points on a 2-D cell's edge it does not use */
    int64_t num_partial_overlaps;    /**< pairs of partly overlapping unmatched facets */
    int64_t num_unwelded_facets;     /**< pairs of coincident facets with other point ids */
    int64_t num_boundary_facets;     /**< facets one cell uses */
    int64_t num_non_manifold_facets; /**< facets three or more cells use */
    int32_t conforming;              /**< nonzero when none of the four defects is found */
    int32_t interface_mode;          /**< a mio_conformity_mode */
    int64_t num_warnings;            /**< see mio_check_conformity_warnings() */
    int64_t reserved[4];
} mio_conformity_report;

MIO_API void mio_conformity_opts_init(mio_conformity_opts* opts);

/**
 * Report the hanging nodes, T-junctions, partly overlapping and unwelded
 * facets of a mesh's volume cells (else its 2-D cells). Points, connectivity,
 * data and regions pass through unchanged; with attach_flags the result carries
 * conformity:hanging (0, 1 hanging node, 2 T-junction).
 *
 * @param opts   options, or NULL for the mio_conformity_opts_init() defaults.
 * @param report out, nullable.
 * @return the mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_check_conformity(const mio_mesh* mesh, const mio_conformity_opts* opts,
                                       mio_conformity_report* report);

/**
 * The warnings of this thread's last mio_check_conformity call, one per line.
 * String rule 5: required byte length excluding NUL, -1 on error; the buffer
 * may be NULL/zero to query the length.
 */
MIO_API int64_t mio_check_conformity_warnings(char* buf, int64_t buflen);

/* ---- check_tetrahedra ---------------------------------------------------- */

/**
 * Options of mio_check_tetrahedra. Initialise with mio_check_tetrahedra_opts_init.
 * 40 bytes, with a reserved tail.
 */
typedef struct mio_check_tetrahedra_opts {
    /** A volume under this fraction of the longest edge cubed (plus the effect of
     *  the written coordinates' precision) counts as zero (init: 1e-6). */
    double zero_volume_factor;
    int64_t reserved[4]; /**< must be zero */
} mio_check_tetrahedra_opts;

/** What mio_check_tetrahedra found. 96 bytes, with a reserved tail. */
typedef struct mio_check_tetrahedra_report {
    int64_t num_tetrahedra; /**< tetra and tetra10 cells examined */
    int64_t num_inverted;   /**< volume below minus the tolerance */
    int64_t num_degenerate; /**< volume within the tolerance */
    int64_t num_overlaps;   /**< pairs overlapping across a shared face */
    double min_volume;      /**< smallest signed volume (0 without tetrahedra) */
    double max_volume;      /**< largest signed volume (0 without tetrahedra) */
    int32_t valid;          /**< nonzero: no inverted or degenerate tetrahedron, no overlap */
    int32_t reserved32;     /**< zeroed */
    int64_t num_warnings;   /**< see mio_check_tetrahedra_warnings() */
    int64_t reserved[4];    /**< zeroed */
} mio_check_tetrahedra_report;

MIO_API void mio_check_tetrahedra_opts_init(mio_check_tetrahedra_opts* opts);

/**
 * Report the inverted, degenerate and overlapping tetrahedra of a mesh's tetra
 * and tetra10 cells (doc/check_tetrahedra.md). The mesh is not changed.
 *
 * @param opts   options, or NULL for the mio_check_tetrahedra_opts_init() defaults.
 * @param report receives the summary (must be non-NULL).
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_check_tetrahedra(const mio_mesh* mesh, const mio_check_tetrahedra_opts* opts,
                                        mio_check_tetrahedra_report* report);

/**
 * The warnings of this thread's last mio_check_tetrahedra call, one per line.
 * String rule 5: required byte length excluding NUL, -1 on error; the buffer
 * may be NULL/zero to query the length.
 */
MIO_API int64_t mio_check_tetrahedra_warnings(char* buf, int64_t buflen);

/* ---- mesh repair --------------------------------------------------------- */

/**
 * The report of this thread's last repair operation as JSON text: of
 * mio_split_non_manifold, mio_fill_holes, mio_fix_cell_orientation, mio_stitch,
 * mio_remove_degenerate_faces, mio_resolve_self_intersections, mio_wrap or
 * mio_repair_ladder; empty when that call failed. The ids in it are 0-based.
 * With the two-call protocol of every string getter.
 */
MIO_API int64_t mio_repair_report_json(char* buf, int64_t buflen);

/** Options of mio_split_non_manifold. Initialise with mio_split_non_manifold_opts_init. 48 bytes.
 */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_split_non_manifold_opts {
    int32_t vertices;          /**< split the points whose faces form several fans (init: 1) */
    int32_t edges;             /**< split the edges used by more than two faces (init: 1) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int32_t reserved32;        /**< must be zero */
    int64_t reserved[4];       /**< must be zero */
} mio_split_non_manifold_opts;

MIO_API void mio_split_non_manifold_opts_init(mio_split_non_manifold_opts* opts);

/**
 * Cut a surface apart where it is not manifold. Edges used by more than two faces are cut
 * so that at most two faces share each, and points whose faces form several fans get one
 * copy per fan. No face is added or removed and nothing moves. See
 * doc/split_non_manifold.md.
 *
 * @param opts options, or NULL for the mio_split_non_manifold_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_split_non_manifold(const mio_mesh* mesh,
                                         const mio_split_non_manifold_opts* opts);

/** Options of mio_fill_holes. Initialise with mio_fill_holes_opts_init. 104 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_fill_holes_opts {
    const char* const* keep_boundaries; /**< regions whose holes stay open: side regions, cell
                                           regions of lines or point regions (init: NULL) */
    int64_t num_keep_boundaries;        /**< how many keep_boundaries there are (init: 0) */
    const char*
        region_for_new_cells; /**< the cell region the new cells join; NULL for none (init: NULL) */
    double max_hole_size; /**< the longest bounding-box diagonal of a hole to close; 0 for no limit
                             (init: 0.1) */
    double density;       /**< the higher, the finer the patch (init: sqrt(2)) */
    double
        fill_value; /**< the floating-point data of the new cells; NaN when not given (init: NaN) */
    int64_t max_hole_edges; /**< the most edges a hole may have to be closed; 0 for no limit (init:
                               100) */
    int32_t
        relative; /**< max_hole_size is a fraction of the mesh's bounding-box diagonal (init: 1) */
    int32_t fill_style;        /**< how a hole is filled, a mio_repair_fill_style (init:
                                  MIO_REPAIR_FILL_CURVED) */
    int32_t refine;            /**< refine the patch to the density of the rim (init: 1) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int64_t reserved[4];       /**< must be zero */
} mio_fill_holes_opts;

MIO_API void mio_fill_holes_opts_init(mio_fill_holes_opts* opts);

/**
 * Close the holes of a surface with patches. Each hole is closed by the triangulation of
 * its rim that bends least, refined to the density of the rim and faired, after Liepa
 * (2003). See doc/fill_holes.md.
 *
 * @param opts options, or NULL for the mio_fill_holes_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_fill_holes(const mio_mesh* mesh, const mio_fill_holes_opts* opts);

/** Options of mio_fix_cell_orientation. Initialise with mio_fix_cell_orientation_opts_init. 48
 * bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_fix_cell_orientation_opts {
    const char* const* types; /**< the cell types to look at; all when not given (init: NULL) */
    int64_t num_types;        /**< how many types there are (init: 0) */
    int64_t reserved[4];      /**< must be zero */
} mio_fix_cell_orientation_opts;

MIO_API void mio_fix_cell_orientation_opts_init(mio_fix_cell_orientation_opts* opts);

/**
 * Turn the mirrored volume cells of a mesh right side out. A volume cell whose corners are
 * all inside out is renumbered. A cell with corners of both signs is tangled: it is left
 * alone and counted, for untangle. See doc/fix_cell_orientation.md.
 *
 * @param opts options, or NULL for the mio_fix_cell_orientation_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_fix_cell_orientation(const mio_mesh* mesh,
                                           const mio_fix_cell_orientation_opts* opts);

/** Options of mio_stitch. Initialise with mio_stitch_opts_init. 56 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_stitch_opts {
    double tolerance;    /**< how far apart two points may be to be joined (init: 1e-06) */
    int32_t relative;    /**< tolerance is a fraction of the bounding-box diagonal (init: 1) */
    int32_t t_junctions; /**< cut edges where a boundary point lies on them (init: 1) */
    int32_t only_within_component; /**< join only edges of one connected component (init: 0) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int64_t reserved[4];       /**< must be zero */
} mio_stitch_opts;

MIO_API void mio_stitch_opts_init(mio_stitch_opts* opts);

/**
 * Join the boundary edges of a surface that lie on each other. Boundary edges that run
 * opposite ways between the same places within the tolerance are joined, the lower point
 * staying, and edges are cut where a boundary point lies on them (T-junctions). See
 * doc/stitch.md.
 *
 * @param opts options, or NULL for the mio_stitch_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_stitch(const mio_mesh* mesh, const mio_stitch_opts* opts);

/** Options of mio_remove_degenerate_faces. Initialise with mio_remove_degenerate_faces_opts_init.
 * 72 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_remove_degenerate_faces_opts {
    double needle_ratio; /**< a triangle whose shortest edge is below this fraction of its longest
                            is a needle (init: 0.01) */
    double cap_angle;    /**< a triangle with an angle of at least this, in degrees, is a cap (init:
                            177) */
    double feature_angle;      /**< the angle of a feature edge, in degrees (init: 30) */
    int32_t max_iterations;    /**< rounds at most (init: 10) */
    int32_t preserve_boundary; /**< keep the boundary where it is (init: 1) */
    int32_t preserve_features; /**< keep the edges where the faces meet at more than feature_angle
                                  (init: 1) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int64_t reserved[4];       /**< must be zero */
} mio_remove_degenerate_faces_opts;

MIO_API void mio_remove_degenerate_faces_opts_init(mio_remove_degenerate_faces_opts* opts);

/**
 * Remove the needles and caps of a triangle surface. Needles are collapsed and caps are
 * flipped or cut away, where that keeps the surface manifold and turns no face over. See
 * doc/remove_degenerate_faces.md.
 *
 * @param opts options, or NULL for the mio_remove_degenerate_faces_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_remove_degenerate_faces(const mio_mesh* mesh,
                                              const mio_remove_degenerate_faces_opts* opts);

/** Options of mio_resolve_self_intersections. Initialise with
 * mio_resolve_self_intersections_opts_init. 72 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_resolve_self_intersections_opts {
    const char*
        region_for_new_cells; /**< the cell region the new cells join; NULL for none (init: NULL) */
    double
        fill_value; /**< the floating-point data of the new cells; NaN when not given (init: NaN) */
    int64_t max_hole_edges; /**< the most edges a hole may have to be closed; 0 for no limit (init:
                               100) */
    int32_t ring;           /**< rings of faces to remove round the intersecting ones (init: 1) */
    int32_t max_iterations; /**< rounds at most (init: 10) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int32_t reserved32;        /**< must be zero */
    int64_t reserved[4];       /**< must be zero */
} mio_resolve_self_intersections_opts;

MIO_API void mio_resolve_self_intersections_opts_init(mio_resolve_self_intersections_opts* opts);

/**
 * Cut the self-intersections out of a surface and close the gaps. The faces that pass
 * through each other and the faces round them are removed and patched, in rounds, while
 * that lowers the number of intersecting pairs. This is no union of bodies: a component
 * that would lose more than half of its faces is left alone. See
 * doc/resolve_self_intersections.md.
 *
 * @param opts options, or NULL for the mio_resolve_self_intersections_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_resolve_self_intersections(const mio_mesh* mesh,
                                                 const mio_resolve_self_intersections_opts* opts);

/** Options of mio_wrap. Initialise with mio_wrap_opts_init. 128 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_wrap_opts {
    const char* const*
        keep_boundaries; /**< with local: regions whose holes stay open: side regions, cell regions
                            of lines or point regions (init: NULL) */
    int64_t num_keep_boundaries; /**< how many keep_boundaries there are (init: 0) */
    double cell_size;            /**< the size of the lattice cells at the input (init: 0.01) */
    double offset;   /**< everything within this distance of the input counts as inside (init: 0) */
    double isovalue; /**< the winding number that counts as inside, between 0 and 1 (init: 0.5) */
    double feature_angle; /**< the least angle between two faces that makes the edge between them
                             sharp, in degrees (init: 30) */
    double close_gaps;    /**< fill the gaps up to this width without making the rest thicker; 0 for
                             none; in the units of cell_size (init: 0) */
    double max_hole_size; /**< with local: the longest bounding-box diagonal of a hole to close, in
                             the units of cell_size; 0 for no limit (init: 0.1) */
    int64_t max_cells;    /**< the most lattice cells to make (init: 20000000) */
    int32_t
        relative; /**< cell_size and offset are fractions of the bounding-box diagonal (init: 1) */
    int32_t project;       /**< move the points onto the input where it is near (not with an offset)
                              (init: 1) */
    int32_t sharp_edges;   /**< put points on the edges and corners of the input (init: 0) */
    int32_t transfer_data; /**< give the new cells and points the data and the cell regions of the
                              nearest input (init: 0) */
    int32_t local; /**< rebuild only the places with defects and keep every other cell (init: 0) */
    int32_t rings; /**< with local: rings of cells round a defect to rebuild as well (init: 1) */
    int64_t reserved[4]; /**< must be zero */
} mio_wrap_opts;

MIO_API void mio_wrap_opts_init(mio_wrap_opts* opts);

/**
 * A new closed manifold surface round what a surface encloses. For surfaces past mending:
 * soups, overlapping bodies, large holes. The new surface follows the winding number of the
 * input, or a distance to it with an offset. It has no data and no regions of the input
 * unless transfer_data is set. With local, only the places with defects are rebuilt and
 * every other cell stays as it is. See doc/wrap.md.
 *
 * @param opts options, or NULL for the mio_wrap_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_wrap(const mio_mesh* mesh, const mio_wrap_opts* opts);

/** What mio_repair_ladder does when the rounds leave defects. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_repair_fallback {
    MIO_REPAIR_FALLBACK_NONE = 0,  /**< nothing */
    MIO_REPAIR_FALLBACK_LOCAL = 1, /**< wrap the places that have some */
    MIO_REPAIR_FALLBACK_FULL = 2   /**< wrap the whole surface */
} mio_repair_fallback;

/** Options of mio_repair_ladder. Initialise with mio_repair_ladder_opts_init. 192 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_repair_ladder_opts {
    const char* const*
        steps; /**< the steps of a round, in order: clean, split_non_manifold, orient, stitch,
                  fill_holes, orient_outward, remove_degenerate_faces, resolve_self_intersections,
                  remove_islands, remove_orphans; the default ones when not given (init: NULL) */
    int64_t num_steps;                  /**< how many steps there are (init: 0) */
    const char* const* keep_boundaries; /**< regions whose holes stay open: side regions, cell
                                           regions of lines or point regions (init: NULL) */
    int64_t num_keep_boundaries;        /**< how many keep_boundaries there are (init: 0) */
    const char*
        region_for_new_cells; /**< the cell region the new cells join; NULL for none (init: NULL) */
    double weld_tolerance;    /**< the distance within which points are joined (init: 1e-09) */
    double stitch_tolerance;  /**< stitch's tolerance, as a fraction of the bounding-box diagonal
                                 (init: 1e-06) */
    double max_hole_size; /**< the largest hole to close, as a fraction of the mesh's bounding-box
                             diagonal; 0 for no limit (init: 0.1) */
    double needle_ratio;  /**< a triangle whose shortest edge is below this fraction of its longest
                             is a needle (init: 0.01) */
    double cap_angle; /**< a triangle with an angle of at least this, in degrees, is a cap (init:
                         177) */
    double feature_angle; /**< the angle of an edge that remove_degenerate_faces keeps, in degrees
                             (init: 30) */
    double min_island_diagonal; /**< remove_islands drops the components below this fraction of the
                                   mesh's bounding-box diagonal (init: 0.01) */
    double
        fill_value; /**< the floating-point data of the new cells; NaN when not given (init: NaN) */
    double fallback_cell_size; /**< the lattice cells of the fallback, as a fraction of the
                                  bounding-box diagonal (init: 0.01) */
    int64_t max_hole_edges; /**< the most edges a hole may have to be closed; 0 for no limit (init:
                               100) */
    int32_t max_rounds;     /**< rounds at most (init: 3) */
    int32_t relative; /**< weld_tolerance is a fraction of the bounding-box diagonal (init: 1) */
    int32_t check_intersections;        /**< count self-intersections in the diagnoses (init: 1) */
    int32_t resolve_self_intersections; /**< add that step to the default ones (init: 0) */
    int32_t remove_islands;             /**< add that step to the default ones (init: 0) */
    int32_t fill_style;                 /**< how a hole is filled, a mio_repair_fill_style (init:
                                           MIO_REPAIR_FILL_CURVED) */
    int32_t ring; /**< rings of faces that resolve_self_intersections removes (init: 1) */
    int32_t record_parent_ids; /**< attach repair:parent_cell and repair:source_point (init: 0) */
    int32_t fallback; /**< what to do when the rounds leave defects, a mio_repair_fallback (init:
                         MIO_REPAIR_FALLBACK_NONE) */
    int32_t fallback_sharp_edges; /**< put points on the edges and corners of the input in the
                                     fallback (init: 0) */
    int64_t reserved[4];          /**< must be zero */
} mio_repair_ladder_opts;

MIO_API void mio_repair_ladder_opts_init(mio_repair_ladder_opts* opts);

/**
 * Repair a surface in rounds of steps, with a diagnosis before and after. The steps repeat
 * while diagnose counts fewer defects and at most max_rounds times; a round that makes
 * things worse is taken back. With a fallback, what the rounds leave is wrapped, and that
 * is kept when it has fewer defects. See doc/repair.md.
 *
 * @param opts options, or NULL for the mio_repair_ladder_opts_init() defaults.
 * @return a new mesh, or NULL on failure. mio_repair_report_json gives the report.
 */
MIO_API mio_mesh* mio_repair_ladder(const mio_mesh* mesh, const mio_repair_ladder_opts* opts);

/** Options of mio_clean_ex. Initialise with mio_clean_opts_init. 80 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_clean_opts {
    double atol; /**< weld points at most this far apart (init: 1e-8) */
    double rtol; /**< above 0, weld within this fraction of the bounding-box diagonal instead (init:
                    0) */
    double degenerate_area;       /**< drop cells of at most this area or volume; negative for the
                                       built-in threshold (init: -1) */
    int32_t weld;                 /**< fuse coincident points (init: 0) */
    int32_t remove_orphans;       /**< drop points no cell uses (init: 1) */
    int32_t drop_degenerate;      /**< drop degenerate cells (init: 1) */
    int32_t drop_duplicate_cells; /**< drop exact-duplicate cells (init: 1) */
    int32_t mean_point_data;      /**< a welded point gets the mean of the floating-point data
                                       instead of the first point's (init: 0) */
    int32_t reserved32;           /**< must be zero */
    int64_t reserved[4];          /**< must be zero */
} mio_clean_opts;

/** What mio_clean_ex removed. 64 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_clean_report {
    int64_t points_welded;
    int64_t points_removed_orphan;
    int64_t cells_dropped_degenerate;
    int64_t cells_dropped_duplicate;
    double weld_tolerance; /**< the distance the weld used; 0 without a weld */
    int64_t reserved[3];
} mio_clean_report;

MIO_API void mio_clean_opts_init(mio_clean_opts* opts);

/**
 * mio_clean with every option.
 *
 * @param opts   options, or NULL for the mio_clean_opts_init() defaults.
 * @param report receives what was removed; may be NULL.
 * @return a new mesh, or NULL on failure.
 */
MIO_API mio_mesh* mio_clean_ex(const mio_mesh* mesh, const mio_clean_opts* opts,
                               mio_clean_report* report);

/* ---- diagnose ------------------------------------------------------------ */

/** Options of mio_diagnose. Initialise with mio_diagnose_opts_init. 64 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_diagnose_opts {
    double tolerance;            /**< the length below which two things coincide (init: 1e-9) */
    double needle_ratio;         /**< shortest over longest edge of a needle (init: 0.01) */
    double cap_angle;            /**< a larger angle, in degrees, makes a cap (init: 177) */
    int64_t max_listed;          /**< entries kept in each list (init: 100) */
    int32_t relative;            /**< tolerance is a fraction of the bbox diagonal (init: 1) */
    int32_t check_intersections; /**< count self-intersections, the slowest check (init: 1) */
    int32_t quality;             /**< add the quality summary (init: 1) */
    int32_t reserved32;          /**< must be zero */
    int64_t reserved[2];         /**< must be zero */
} mio_diagnose_opts;

/** The verdict of mio_diagnose. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef enum mio_diagnose_verdict {
    MIO_DIAGNOSE_CLEAN = 0,      /**< no defect found */
    MIO_DIAGNOSE_REPAIRABLE = 1, /**< a meshio++ operation fixes each kind found */
    MIO_DIAGNOSE_DEFECTIVE = 2
} mio_diagnose_verdict;

MIO_API void mio_diagnose_opts_init(mio_diagnose_opts* opts);

/**
 * Report every defect of a mesh's 2-D cells and of its volume cells, with its
 * quality and a verdict (doc/diagnose.md). The mesh is not changed.
 *
 * @param opts    options, or NULL for the mio_diagnose_opts_init() defaults.
 * @param verdict receives a mio_diagnose_verdict; may be NULL.
 * @return MIO_OK, or an error status (see mio_last_error()).
 */
MIO_API mio_status mio_diagnose(const mio_mesh* mesh, const mio_diagnose_opts* opts,
                                int32_t* verdict);

/**
 * The report of this thread's last mio_diagnose call as JSON, the text the
 * command line prints. String rule 5: required byte length excluding NUL, -1 on
 * error; the buffer may be NULL/zero to query the length.
 */
MIO_API int64_t mio_diagnose_report_json(char* buf, int64_t buflen);

/* ---- boundary_layer (roadmap 6.9) --------------------------------------- */

/** Options of mio_boundary_layer; initialise with mio_boundary_layer_opts_init. 64 bytes. */
typedef struct mio_boundary_layer_opts {
    double first_height;       /**< the first layer's thickness (required, > 0) */
    double growth;             /**< each layer over the one before, 1 to 10 (init: 1.2) */
    double collision_fraction; /**< of the distance a point's ray hits, (0, 1] (init: 0.45) */
    int32_t num_layers;        /**< 1 to 1000 (init: 3) */
    int32_t reverse;           /**< nonzero: grow against the faces' normals */
    int32_t smooth_iterations; /**< (init: 5) */
    int32_t max_shrink;        /**< halvings before a point collapses (init: 6) */
    /** How a point whose cells fold gives way: MIO_BOUNDARY_LAYER_COLLAPSE_POINTS
     *  (init) or MIO_BOUNDARY_LAYER_COLLAPSE_LAYERS (was reserved). */
    int32_t collapse;
    /** Laplacian passes over the growth directions, 0 to 1000 (init: 0; was reserved). */
    int32_t normal_smooth_iterations;
    /** Nonzero: test the last layer's faces against each other and the surface
     *  (init: 1; was reserved). */
    int32_t front_check;
    int32_t reserved_pad;
    int64_t reserved[1];
} mio_boundary_layer_opts;

/** mio_boundary_layer_opts.collapse. */
typedef enum mio_boundary_layer_collapse {
    MIO_BOUNDARY_LAYER_COLLAPSE_POINTS = 0, /**< layers halved, then the point collapsed */
    MIO_BOUNDARY_LAYER_COLLAPSE_LAYERS = 1  /**< the top layer dropped: fewer layers there */
} mio_boundary_layer_collapse;

/** What mio_boundary_layer did. 128 bytes. */
typedef struct mio_boundary_layer_report {
    int64_t num_cells; /**< volume cells */
    int64_t num_wedges;
    int64_t num_hexahedra;
    int64_t num_pyramids;
    int64_t num_tetrahedra;
    int64_t num_shrunk;      /**< points whose layers are thinner than asked */
    int64_t num_collapsed;   /**< of those, points that do not grow */
    int64_t num_not_visible; /**< of those, points no direction sees all faces from */
    double min_scaled_jacobian;
    double min_thickness;
    double max_thickness;
    int32_t cap_closed;
    int32_t reserved_pad;
    /** With MIO_BOUNDARY_LAYER_COLLAPSE_LAYERS, the points that grow fewer
     *  layers than asked (but some; was reserved). */
    int64_t num_fewer_layers;
    /** Pairs of last-layer faces found crossing or touching another face, over
     *  every round of the front test (was reserved). */
    int64_t num_front_crossings;
    int64_t reserved[2];
} mio_boundary_layer_report;

MIO_API void mio_boundary_layer_opts_init(mio_boundary_layer_opts* opts);

/**
 * Grow prismatic boundary layers from the triangle and quad surface `mesh`
 * (roadmap 6.9): wedges from triangles and hexahedra from quads along each
 * point's most normal normal (Aubry and Löhner 2009), stopped before they
 * collide, the points of a cell that would fold shrunk and then collapsed
 * into pyramids and tetrahedra; the wall and the cap come out as faces, with
 * the `boundary_layer:layer` cell data and the surface's data carried.
 *
 * @param opts   required (first_height has no default).
 * @param report out, nullable.
 * @return the layers (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_boundary_layer(const mio_mesh* mesh, const mio_boundary_layer_opts* opts,
                                     mio_boundary_layer_report* report);

/* ---- extrude and revolve (roadmap 3.1.2, 3.1.3) -------------------------- */

/** Options of mio_extrude; initialise with mio_extrude_opts_init. 96 bytes. */
typedef struct mio_extrude_opts {
    double direction[3]; /**< the whole displacement of the last level (init: 0, 0, 1) */
    double ratio;        /**< each layer over the one below, > 0 (init: 1, uniform) */
    /** Explicit level fractions (increasing, the last 1), or NULL; borrowed for
     *  the call only. */
    const double* offsets;
    int64_t num_offsets;   /**< entries of offsets (init: 0) */
    int64_t max_cells;     /**< profile cells times layers; <= 0 disables (init: 20000000) */
    int32_t num_layers;    /**< >= 1; with offsets, 1 or num_offsets (init: 1) */
    int32_t record_layers; /**< nonzero: attach Int32 extrude:layer cell data */
    int64_t reserved[4];
} mio_extrude_opts;

/** Options of mio_revolve; initialise with mio_revolve_opts_init. 112 bytes. */
typedef struct mio_revolve_opts {
    double axis_point[3];  /**< a point of the axis (init: origin) */
    double axis[3];        /**< the axis direction (init: 0, 1, 0) */
    double angle;          /**< degrees, 0 < |angle| <= 360, right-hand rule (init: 360) */
    double tolerance;      /**< on the axis: fraction of the bounding-box diagonal (init: 1e-9) */
    int64_t max_cells;     /**< as mio_extrude_opts.max_cells */
    int32_t num_layers;    /**< steps of the turn; >= 3 for a full one (init: 16) */
    int32_t record_layers; /**< nonzero: attach Int32 revolve:layer cell data */
    int64_t reserved[4];
} mio_revolve_opts;

/** What mio_extrude and mio_revolve did. 128 bytes. */
typedef struct mio_sweep_report {
    int64_t num_cells;
    int64_t num_hexahedra;
    int64_t num_wedges;
    int64_t num_pyramids;
    int64_t num_tetrahedra;
    int64_t num_quads;          /**< a swept curve's */
    int64_t num_triangles;      /**< a swept curve's, where an end is on the axis */
    int64_t num_flipped;        /**< profile cells turned to face the sweep */
    int64_t num_on_axis;        /**< profile points on the axis (revolve) */
    int64_t num_warnings;       /**< see mio_extrude_warnings() / mio_revolve_warnings() */
    double min_scaled_jacobian; /**< of the volume cells; 0 for a swept curve */
    int32_t full;               /**< nonzero: a full turn, closed on itself */
    int32_t reserved32;
    int64_t reserved[4];
} mio_sweep_report;

MIO_API void mio_extrude_opts_init(mio_extrude_opts* opts);
MIO_API void mio_revolve_opts_init(mio_revolve_opts* opts);

/**
 * Sweep a surface's triangles and quads into wedges and hexahedra (or, with no
 * 2-D cells, its lines into quads) along a vector, in layers: the swept cells
 * only, layer by layer, with Side regions bottom, top and side and the input's
 * regions and data carried.
 *
 * @param opts   options, or NULL for the mio_extrude_opts_init() defaults.
 * @param report out, nullable.
 * @return the swept mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_extrude(const mio_mesh* mesh, const mio_extrude_opts* opts,
                              mio_sweep_report* report);

/** As mio_extrude, around an axis; Side regions start, end (a partial turn) and side. */
MIO_API mio_mesh* mio_revolve(const mio_mesh* mesh, const mio_revolve_opts* opts,
                              mio_sweep_report* report);

/** The warnings of this thread's last mio_extrude call; string rule 5. */
MIO_API int64_t mio_extrude_warnings(char* buf, int64_t buflen);
/** The warnings of this thread's last mio_revolve call; string rule 5. */
MIO_API int64_t mio_revolve_warnings(char* buf, int64_t buflen);

/* ---- curved, swept and hex-dominant meshes (roadmap 16) ------------------- */

/** Options of mio_check_curved_jacobian; initialise with mio_check_curved_jacobian_opts_init. 48
 * bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_check_curved_jacobian_opts {
    int64_t
        max_parts;   /**< parts a cell may be split into before it is left undecided (init: 4096) */
    int32_t attach;  /**< nonzero: attach the four `curved:*` cell data (init: nonzero) */
    int32_t tighten; /**< nonzero: close the gap between the two bounds of valid cells to a
                        hundredth, instead of stopping at the proof (init: 0) */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_check_curved_jacobian_opts;

/** What mio_check_curved_jacobian did. 112 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_check_curved_jacobian_report {
    int64_t num_checked;   /**< cells checked */
    int64_t num_valid;     /**< cells proved valid */
    int64_t num_invalid;   /**< cells proved folded */
    int64_t num_undecided; /**< cells neither proved */
    int64_t num_skipped;   /**< surface and volume cells of a type or order not covered */
    int64_t worst_cell;    /**< the cell with the least `curved:scaled`, from 0, or -1 */
    int64_t num_warnings;  /**< see mio_check_curved_jacobian_warnings() */
    double min_bound;      /**< the least proved lower bound of a determinant */
    double min_sampled;    /**< the least determinant found at a point */
    double min_scaled;     /**< the least bound over its cell's largest determinant */
    int64_t reserved[4];   /**< must be zero; room for additive growth */
} mio_check_curved_jacobian_report;

MIO_API void mio_check_curved_jacobian_opts_init(mio_check_curved_jacobian_opts* opts);

/**
 * Bound the Jacobian determinant of every cell of orders 1 to 4 by its
 * Bernstein coefficients, splitting the cell until its sign is proved, and
 * attach the cell data `curved:bound`, `curved:sampled`, `curved:scaled` and
 * `curved:status`. See doc/untangle_curved.md.
 *
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_check_curved_jacobian(const mio_mesh* mesh,
                                            const mio_check_curved_jacobian_opts* opts,
                                            mio_check_curved_jacobian_report* report);

/** The warnings of this thread's last mio_check_curved_jacobian call; string rule 5. */
MIO_API int64_t mio_check_curved_jacobian_warnings(char* buf, int64_t buflen);

/** Options of mio_untangle_curved; initialise with mio_untangle_curved_opts_init. 80 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_untangle_curved_opts {
    const uint8_t*
        frozen; /**< more points to keep: one entry per point, nonzero keeps it (init: NULL) */
    int64_t num_frozen; /**< entries of `frozen`: 0 or the point count */
    double target; /**< the least Bernstein coefficient to reach, as a part of the straight cell's
                      determinant; in [0, 1) (init: 0.1) */
    int64_t max_iterations; /**< sweeps at most for each of the two rounds (init: 100) */
    int64_t rings; /**< rings of cells around one short of the target whose nodes move (init: 1) */
    int32_t fix_boundary; /**< nonzero: keep the points on the mesh's boundary (init: nonzero) */
    int32_t move_corners; /**< nonzero: move inner corners too, once the other nodes have settled
                             (init: nonzero) */
    int64_t reserved[4];  /**< must be zero; room for additive growth */
} mio_untangle_curved_opts;

/** What mio_untangle_curved did. 112 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_untangle_curved_report {
    int64_t num_checked;        /**< cells checked */
    int64_t num_skipped;        /**< cells not covered, left alone */
    int64_t num_invalid_before; /**< cells not proved valid, before */
    int64_t num_invalid_after;  /**< cells not proved valid, after */
    int64_t num_moved;          /**< points moved */
    int64_t iterations;         /**< sweeps run */
    int64_t num_warnings;       /**< see mio_untangle_curved_warnings() */
    double min_scaled_before;   /**< the least `curved:scaled`, before */
    double min_scaled_after;    /**< the least `curved:scaled`, after */
    double max_displacement;    /**< the farthest a point moved */
    int64_t reserved[4];        /**< must be zero; room for additive growth */
} mio_untangle_curved_report;

MIO_API void mio_untangle_curved_opts_init(mio_untangle_curved_opts* opts);

/**
 * Move the nodes on the edges and faces and inside curved cells, then the
 * inner corners, by a moving log barrier until every cell's Jacobian
 * determinant is proved positive. See doc/untangle_curved.md.
 *
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_untangle_curved(const mio_mesh* mesh, const mio_untangle_curved_opts* opts,
                                      mio_untangle_curved_report* report);

/** The warnings of this thread's last mio_untangle_curved call; string rule 5. */
MIO_API int64_t mio_untangle_curved_warnings(char* buf, int64_t buflen);

/** Options of mio_sweep_path; initialise with mio_sweep_path_opts_init. 136 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_sweep_path_opts {
    const double* rail_points; /**< x, y, z of each point when the rail is not a mesh; borrowed */
    int64_t num_rail_points;   /**< points of `rail_points` (init: 0) */
    int64_t subdivisions;      /**< levels added inside every rail segment (init: 0) */
    double scale_start;        /**< the profile's scale at the rail's start (init: 1) */
    double scale_end;          /**< the profile's scale at the rail's end (init: 1) */
    double twist; /**< the profile's turn about the rail from start to end, in degrees (init: 0) */
    double up[3]; /**< the direction the profile's x axis starts out nearest to; zero picks an axis
                     (init: zero) */
    int64_t max_cells;   /**< refuse more profile cells times layers; 0 or less has no limit (init:
                            20000000) */
    int32_t smooth_rail; /**< nonzero: run the cubic spline through the rail's points instead of the
                            polyline (init: 0) */
    int32_t closed;      /**< nonzero: join the rail's end to its start (init: 0) */
    int32_t cap_ends;    /**< nonzero: close the ends of a swept closed loop of lines with triangles
                            (init: nonzero) */
    int32_t
        in_place; /**< nonzero: the profile already stands at the rail's first point (init: 0) */
    int32_t allow_folded;  /**< nonzero: return folded cells, counted, instead of refusing them
                              (init: 0) */
    int32_t record_layers; /**< nonzero: attach `sweep_path:layer` cell data (init: 0) */
    int64_t reserved[4];   /**< must be zero; room for additive growth */
} mio_sweep_path_opts;

/** What mio_sweep_path did. 128 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_sweep_path_report {
    int64_t num_layers;         /**< layers swept */
    int64_t num_cells;          /**< cells made */
    int64_t num_hexahedra;      /**< hexahedra */
    int64_t num_wedges;         /**< wedges */
    int64_t num_quads;          /**< quads, from a curve */
    int64_t num_cap_triangles;  /**< triangles closing the ends of a tube */
    int64_t num_flipped;        /**< profile cells turned to face the sweep */
    int64_t num_folded;         /**< cells with a corner that is not positive */
    int64_t num_warnings;       /**< see mio_sweep_path_warnings() */
    double length;              /**< the rail's length */
    double holonomy;            /**< the turn, in degrees, a closed rail leaves, spread along it */
    double min_scaled_jacobian; /**< the least scaled Jacobian of a volume cell */
    int64_t reserved[4];        /**< must be zero; room for additive growth */
} mio_sweep_path_report;

MIO_API void mio_sweep_path_opts_init(mio_sweep_path_opts* opts);

/**
 * Carry a profile of triangles and quads (or of lines) along a rail in frames
 * that do not twist, into wedges and hexahedra (or quads). See
 * doc/sweep_path.md.
 *
 * @param rail   a mesh with one chain of line cells, or NULL for opts->rail_points.
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_sweep_path(const mio_mesh* mesh, const mio_mesh* rail,
                                 const mio_sweep_path_opts* opts, mio_sweep_path_report* report);

/** The warnings of this thread's last mio_sweep_path call; string rule 5. */
MIO_API int64_t mio_sweep_path_warnings(char* buf, int64_t buflen);

/** Options of mio_loft; initialise with mio_loft_opts_init. 72 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_loft_opts {
    int64_t subdivisions_per_span; /**< layers between two consecutive sections (init: 4) */
    const char* interpolation; /**< the curve through each node's places: "linear", "catmull-rom" or
                                  "bspline" (init: "catmull-rom") */
    int64_t max_cells; /**< refuse more section cells times layers; 0 or less has no limit (init:
                          20000000) */
    int32_t closed;    /**< nonzero: join the last section to the first (init: 0) */
    int32_t cap_ends;  /**< nonzero: close the ends of a swept closed loop of lines with triangles
                          (init: nonzero) */
    int32_t allow_folded;  /**< nonzero: return folded cells, counted, instead of refusing them
                              (init: 0) */
    int32_t record_layers; /**< nonzero: attach `loft:layer` cell data (init: 0) */
    int64_t reserved[4];   /**< must be zero; room for additive growth */
} mio_loft_opts;

/** What mio_loft did. 120 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_loft_report {
    int64_t num_layers;         /**< layers swept */
    int64_t num_cells;          /**< cells made */
    int64_t num_hexahedra;      /**< hexahedra */
    int64_t num_wedges;         /**< wedges */
    int64_t num_quads;          /**< quads, from a curve */
    int64_t num_cap_triangles;  /**< triangles closing the ends of a tube */
    int64_t num_flipped;        /**< profile cells turned to face the sweep */
    int64_t num_folded;         /**< cells with a corner that is not positive */
    int64_t num_warnings;       /**< see mio_loft_warnings() */
    double length;              /**< the sections' summed mean distance */
    double min_scaled_jacobian; /**< the least scaled Jacobian of a volume cell */
    int64_t reserved[4];        /**< must be zero; room for additive growth */
} mio_loft_report;

MIO_API void mio_loft_opts_init(mio_loft_opts* opts);

/**
 * Join two or more sections of the same connectivity, node by node, into
 * wedges and hexahedra (or quads from curves). See doc/sweep_path.md.
 *
 * @param sections     the sections, in order.
 * @param num_sections how many; at least two.
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_loft(const mio_mesh* const* sections, int64_t num_sections,
                           const mio_loft_opts* opts, mio_loft_report* report);

/** The warnings of this thread's last mio_loft call; string rule 5. */
MIO_API int64_t mio_loft_warnings(char* buf, int64_t buflen);

/** Options of mio_sweep_hex; initialise with mio_sweep_hex_opts_init. 80 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_sweep_hex_opts {
    const char* source; /**< the cell region of the source cap (init: "source") */
    const char* target; /**< the cell region of the target cap; empty when the target is open (init:
                           "target") */
    const char*
        wall; /**< the cell region of the wall; empty takes every other surface cell (init: "") */
    int64_t max_cells; /**< refuse more cells than this; 0 or less has no limit (init: 20000000) */
    int32_t copy_target; /**< nonzero: put the source's cells on the target even where its own match
                            (init: 0) */
    int32_t untangle; /**< nonzero: move the inner points when a cell comes out with a corner that
                         is not positive (init: nonzero) */
    int32_t record_layers; /**< nonzero: attach `sweep_hex:layer` cell data (init: 0) */
    int32_t pad;           /**< must be zero */
    int64_t reserved[4];   /**< must be zero; room for additive growth */
} mio_sweep_hex_opts;

/** What mio_sweep_hex did. 112 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_sweep_hex_report {
    int64_t num_layers;          /**< layers of the wall */
    int64_t num_loops;           /**< loops of the source's rim */
    int64_t num_hexahedra;       /**< hexahedra */
    int64_t num_wedges;          /**< wedges */
    int64_t num_new_points;      /**< points added */
    int64_t num_inverted_placed; /**< cells with a corner that is not positive, as placed */
    int64_t num_inverted;        /**< such cells at the end */
    int64_t num_warnings;        /**< see mio_sweep_hex_warnings() */
    double min_scaled_jacobian;  /**< the least corner scaled Jacobian */
    int32_t target_copied;       /**< nonzero: the source's cells were copied onto the target */
    int32_t pad;                 /**< must be zero */
    int64_t reserved[4];         /**< must be zero; room for additive growth */
} mio_sweep_hex_report;

MIO_API void mio_sweep_hex_opts_init(mio_sweep_hex_opts* opts);

/**
 * Sweep the cells of the source cap to the target cap inside a skin whose
 * wall is layers of quads. See doc/sweep_hex.md.
 *
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_sweep_hex(const mio_mesh* mesh, const mio_sweep_hex_opts* opts,
                                mio_sweep_hex_report* report);

/** The warnings of this thread's last mio_sweep_hex call; string rule 5. */
MIO_API int64_t mio_sweep_hex_warnings(char* buf, int64_t buflen);

/** Options of mio_clean_quads; initialise with mio_clean_quads_opts_init. 80 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_clean_quads_opts {
    double feature_angle;     /**< the dihedral angle, in degrees, above which an edge is a crease
                                 (init: 30) */
    double flat_corner_angle; /**< a boundary corner of at least this many degrees is flat (init:
                                 165) */
    double min_quality; /**< the least corner scaled Jacobian a move may leave, or the worst there
                           before; in [0, 1) (init: 0.2) */
    int64_t max_iterations; /**< passes at most (init: 20) */
    int32_t doublets; /**< nonzero: merge pairs of quads that share two edges (init: nonzero) */
    int32_t
        flat_corners; /**< nonzero: fold away quads with a flat boundary corner (init: nonzero) */
    int32_t valence;  /**< nonzero: collapse, open and swap to lower the valence defect (init:
                         nonzero) */
    int32_t pad;      /**< must be zero */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_clean_quads_opts;

/** What mio_clean_quads did. 144 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_clean_quads_report {
    int64_t num_doublets;         /**< doublets merged */
    int64_t num_flat_corners;     /**< quads folded away for a flat corner */
    int64_t num_collapsed;        /**< quads collapsed */
    int64_t num_opened;           /**< points drawn apart */
    int64_t num_swapped;          /**< edges swapped */
    int64_t num_doublets_left;    /**< doublets still there */
    int64_t num_irregular_before; /**< points with another number of quads than the ideal, before */
    int64_t num_irregular_after;  /**< and after */
    int64_t defect_before;        /**< the sum of the squared differences, before */
    int64_t defect_after;         /**< and after */
    int64_t iterations;           /**< passes made */
    int64_t num_warnings;         /**< see mio_clean_quads_warnings() */
    double min_quality_before;    /**< the least corner scaled Jacobian of a quad, before */
    double min_quality_after;     /**< and after */
    int64_t reserved[4];          /**< must be zero; room for additive growth */
} mio_clean_quads_report;

MIO_API void mio_clean_quads_opts_init(mio_clean_quads_opts* opts);

/**
 * Remove doublets and flat boundary corners and lower the irregular points of
 * a quad surface by local moves, with creases, borders and regions held. See
 * doc/clean_quads.md.
 *
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_clean_quads(const mio_mesh* mesh, const mio_clean_quads_opts* opts,
                                  mio_clean_quads_report* report);

/** The warnings of this thread's last mio_clean_quads call; string rule 5. */
MIO_API int64_t mio_clean_quads_warnings(char* buf, int64_t buflen);

/** Options of mio_pillow_hex; initialise with mio_pillow_hex_opts_init. 72 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_pillow_hex_opts {
    const char* region; /**< a cell or side region to pillow; empty for the whole skin (init: "") */
    double thickness;   /**< the sheet's thickness over the shortest edge at a point; in (0, 0.5)
                           (init: 0.3) */
    int64_t iterations; /**< rounds of optimisation; 0 leaves the points where they were put (init:
                           3) */
    int64_t rings;      /**< edges from the sheet the optimisation reaches (init: 4) */
    int32_t hold_interfaces; /**< nonzero: keep the points between cells of different cell regions
                                or blocks (init: nonzero) */
    int32_t record_layer;    /**< nonzero: attach `pillow:layer` cell data (init: 0) */
    int64_t reserved[4];     /**< must be zero; room for additive growth */
} mio_pillow_hex_opts;

/** What mio_pillow_hex did. 96 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_pillow_hex_report {
    int64_t num_pillows;    /**< hexahedra inserted */
    int64_t num_new_points; /**< points doubled */
    int64_t num_added;      /**< hexahedra added to the region so its skin does not meet itself */
    int64_t num_multi_face_before; /**< hexahedra with two or more of the pillowed faces, before */
    int64_t num_multi_face_after;  /**< and after */
    int64_t num_warnings;          /**< see mio_pillow_hex_warnings() */
    double min_scaled_jacobian_before; /**< the least corner scaled Jacobian, before */
    double min_scaled_jacobian_after;  /**< and after */
    int64_t reserved[4];               /**< must be zero; room for additive growth */
} mio_pillow_hex_report;

MIO_API void mio_pillow_hex_opts_init(mio_pillow_hex_opts* opts);

/**
 * Double the points of the skin of a set of hexahedra, shrink the set away
 * from it and fill the gap with one hexahedron per face, then optimise around
 * the sheet. See doc/pillow_hex.md.
 *
 * @param opts   options, or NULL for the defaults.
 * @param report out, nullable.
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_pillow_hex(const mio_mesh* mesh, const mio_pillow_hex_opts* opts,
                                 mio_pillow_hex_report* report);

/** The warnings of this thread's last mio_pillow_hex call; string rule 5. */
MIO_API int64_t mio_pillow_hex_warnings(char* buf, int64_t buflen);

/* ---- mirror (roadmap 3.2.5) ----------------------------------------------- */

/** Options of mio_mirror; initialise with mio_mirror_opts_init. 104 bytes. */
typedef struct mio_mirror_opts {
    double origin[3];      /**< a point of the plane (init: origin) */
    double normal[3];      /**< the plane's normal, not zero (init: 1, 0, 0) */
    double tolerance;      /**< on the plane: fraction of the bounding-box diagonal (init: 1e-9) */
    int32_t keep_original; /**< nonzero: the input followed by its image */
    int32_t weld;          /**< with keep_original, share the points on the plane (init: 1) */
    int32_t reflect_vector_data; /**< nonzero: reflect float 3- and 9-column data */
    int32_t reserved32;
    int64_t reserved[4];
} mio_mirror_opts;

/** What mio_mirror did. 72 bytes. */
typedef struct mio_mirror_report {
    int64_t num_flipped_cells;   /**< reflected cells written */
    int64_t num_points_on_plane; /**< input points on the plane */
    int64_t num_dropped_cells;   /**< copies dropped as lying on the plane (weld) */
    int64_t num_dropped_sides;   /**< Side entries dropped as interior (weld) */
    int64_t num_warnings;        /**< see mio_mirror_warnings() */
    int64_t reserved[4];
} mio_mirror_report;

MIO_API void mio_mirror_opts_init(mio_mirror_opts* opts);

/**
 * Reflect a mesh across a plane with every cell right side out (its nodes
 * permuted, Side region entries moved to their facets' new numbers). With
 * keep_original, the input followed by its image.
 *
 * @param opts   options, or NULL for the mio_mirror_opts_init() defaults.
 * @param report out, nullable.
 * @return the mirrored mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_mirror(const mio_mesh* mesh, const mio_mirror_opts* opts,
                             mio_mirror_report* report);

/** The warnings of this thread's last mio_mirror call; string rule 5. */
MIO_API int64_t mio_mirror_warnings(char* buf, int64_t buflen);

/* ---- tetrahedralize (roadmap 6.7) --------------------------------------- */

/** mio_tetrahedralize_opts.backend. */
typedef enum mio_tetrahedralize_backend {
    MIO_TETRAHEDRALIZE_BACKEND_AUTO = 0,   /**< Netgen when built in, else the octree backend */
    MIO_TETRAHEDRALIZE_BACKEND_NETGEN = 1, /**< Netgen's nglib (MESHIOPLUSPLUS_WITH_NETGEN): kept */
    MIO_TETRAHEDRALIZE_BACKEND_OCTREE = 2, /**< native isosurface stuffing: the boundary fitted */
    /** The mesher named by mio_tetrahedralize_opts.provider (unreleased, after
     *  v18.0.0): the installed "tetgen" or "gmsh", run as a separate process,
     *  or a plugin's; see mio_tet_mesher_name(). */
    MIO_TETRAHEDRALIZE_BACKEND_NAMED = 3,
    /** Built-in constrained Delaunay tetrahedra: the surface kept (new in
     *  v23.0.0). */
    MIO_TETRAHEDRALIZE_BACKEND_NATIVE = 4
} mio_tetrahedralize_backend;

/**
 * Options of mio_tetrahedralize. Initialise with mio_tetrahedralize_opts_init.
 * 80 bytes, with a reserved tail.
 */
typedef struct mio_tetrahedralize_opts {
    double max_size;   /**< the largest edge asked of the tetrahedra (0: none) */
    double max_volume; /**< the largest volume asked of a tetrahedron (0: none) */
    double grading;    /**< how fast the size grows away from the surface, [0, 1] (init: 0.3) */
    int64_t max_cells; /**< refuse a result of more tetrahedra (init: 50000000) */
    /** The cell data naming each triangle's CAD face; NULL is "cad:face". */
    const char* face_array;
    int32_t backend;        /**< a mio_tetrahedralize_backend (init: AUTO) */
    int32_t optimize_steps; /**< passes of the backend's volume optimisation, 0 to 100 (init: 3) */
    /** MIO_TETRAHEDRALIZE_BACKEND_NAMED: the mesher's name (borrowed; was
     *  reserved, unreleased after v18.0.0). */
    const char* provider;
    /** Non-zero: optimize_volume on each region after the backend, the
     *  boundary and the points kept (init: 0; was reserved, unreleased after
     *  v20.2.0). */
    int32_t post_optimize;
    /** Non-zero: fail when points had to be added on the surface, rather than
     *  report it (init: 0; was reserved, new in v23.0.0). */
    int32_t strict_boundary;
    /** Non-zero: mend a surface that crosses itself first (as
     *  mio_resolve_self_intersections does), rather than refuse it (init: 0;
     *  was reserved, new in v24.0.0). */
    int32_t resolve_intersections;
    /** Non-zero: points on the surface's edges where that clears a flat
     *  tetrahedron, with the native backend only and not with strict_boundary
     *  (init: 0; was reserved, new in v24.0.0). */
    int32_t split_surface;
    int64_t reserved[1];
} mio_tetrahedralize_opts;

/** What mio_tetrahedralize did. 128 bytes. */
typedef struct mio_tetrahedralize_report {
    int64_t num_tetrahedra;
    int64_t num_points;     /**< every point of the result */
    int64_t num_new_points; /**< of those, inside the surface */
    int64_t num_regions;    /**< enclosed regions, one per shell */
    int64_t num_boundary_triangles;
    double hausdorff_to_surface; /**< zero when the boundary is preserved (Netgen) */
    double min_dihedral_deg;
    double max_dihedral_deg;
    double volume;              /**< the tetrahedra's total */
    int32_t boundary_preserved; /**< every surface triangle and point kept exactly */
    int32_t backend;            /**< the mio_tetrahedralize_backend that ran */
    /** The name of the backend that ran ("octree", "netgen", "tetgen", ...);
     *  static, valid for the library's lifetime (was reserved, unreleased
     *  after v18.0.0). */
    const char* backend_name;
    /** Points added on the surface's edges and triangles, which then come back
     *  cut in pieces; the surface itself is where it was. */
    int64_t num_boundary_points_added;
    int32_t boundary_subdivided; /**< nonzero when there are any */
    /** Pairs of triangles that crossed; nonzero when resolve_intersections
     *  changed the surface (this and the rest were reserved, new in v24.0.0). */
    int32_t num_intersections_resolved;
    double surface_deviation;           /**< of the surface meshed from the one given */
    int64_t num_flat_tetrahedra;        /**< with a dihedral angle under 1 degree */
    int64_t num_forced_flat_tetrahedra; /**< of those, the ones the surface forces */
} mio_tetrahedralize_report;

MIO_API void mio_tetrahedralize_opts_init(mio_tetrahedralize_opts* opts);

/** Nonzero when this library was built with mio_tetrahedralize's Netgen
 *  backend (-DMESHIOPLUSPLUS_WITH_NETGEN=ON); the octree and native backends
 *  always are. */
MIO_API int mio_has_netgen(void);

/** The number of backend names mio_tetrahedralize takes besides AUTO:
 *  "native", "octree" and every registered mesher ("netgen", the installed
 *  "tetgen" and "gmsh"), sorted (unreleased, after v18.0.0). */
MIO_API int64_t mio_tet_mesher_count(void);
/** Backend name `index` (0-based, as mio_tet_mesher_count() counts them);
 *  static, valid for the library's lifetime. NULL when out of range. */
MIO_API const char* mio_tet_mesher_name(int64_t index);

/**
 * Fill the closed, manifold, consistently oriented triangle surface `mesh`
 * (a mio_mesh_cad_surface result, say) with tetrahedra: each connected shell
 * bounds a region (a box inside a box gives two), meshed on its own. With
 * Netgen the surface's triangles and points are kept exactly (the input's
 * points first, then the new ones, and the surface's `triangle` block), so
 * neighbouring regions conform. NATIVE, always built, keeps them too without
 * Netgen; where it has to add a point on the surface, that triangle comes back
 * in pieces and boundary_subdivided says so. The octree backend fits the
 * boundary within the reported hausdorff_to_surface (new points, and the
 * tetrahedra's boundary facets as the `triangle` block). AUTO takes Netgen
 * when mio_has_netgen() is nonzero and the octree backend otherwise; NETGEN
 * without it fails with MIO_ERR_UNSUPPORTED naming
 * MESHIOPLUSPLUS_WITH_NETGEN. The cell data `tetrahedralize:region` and,
 * when the surface carries `face_array`, that array on the triangles. An
 * open, non-manifold or misoriented surface fails by name.
 *
 * @param opts   NULL for the defaults.
 * @param report out, nullable.
 * @return the volume mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_tetrahedralize(const mio_mesh* mesh, const mio_tetrahedralize_opts* opts,
                                     mio_tetrahedralize_report* report);

/** v17.20.0: how many corners this thread's last call lopped (6.2.3). */
MIO_API int64_t mio_mesh_cad_surface_num_lopped_corners(void);

/**
 * v17.20.0: lopped corner `index`, by face then point: its face and mesh
 * point, its smallest acute wedge in the face's plane (degrees), the distance
 * to the face's nearest other corner, its ball's radius at the end, the most
 * any boundary piece of the face turns (degrees), Corollary 3's bound for that
 * turning on a planar face (0 on a curved one), the triangles under min_angle
 * left in its ball and the smallest angle among them (180 for none), whether
 * they all lie within twice the radius (Lemma 7), and whether the bound is
 * guaranteed (see mio_mesh_cad_surface_lopped_corner_reason). Any output may
 * be NULL.
 */
MIO_API mio_status mio_mesh_cad_surface_lopped_corner(
    int64_t index, int64_t* face, int64_t* point, double* angle_deg, double* lfs0, double* radius,
    double* turning_deg, double* stated_bound_deg, int64_t* num_forced, double* min_forced_deg,
    int32_t* within_two_radii, int32_t* guaranteed);

/** v17.20.0: why lopped corner `index`'s bound is not guaranteed ("" when it
 *  is), copied as mio_mesh_cad_surface_face_reason does. */
MIO_API int64_t mio_mesh_cad_surface_lopped_corner_reason(int64_t index, char* buf, int64_t buflen);

/**
 * Options for mio_hausdorff_distance. Same ABI rules as above; an all-zero
 * struct IS the default here, but initialize through mio_hausdorff_opts_init().
 */
typedef struct mio_hausdorff_opts {
    const char* region_a; /**< cell region of surface cells of A; NULL or "" for all */
    const char* region_b; /**< likewise for B */
    /** 0 samples vertices only; s > 0 also the centroids of s*s sub-triangles
     *  of every triangle. */
    int64_t face_samples;
    double grid_cell_size; /**< ignored since ABI 40 (the replaced search grid's bucket size) */
    int64_t reserved[6];   /**< must be zero; room for additive growth */
} mio_hausdorff_opts;

/** Initialize Hausdorff options: vertices only, no regions, automatic grid. */
MIO_API void mio_hausdorff_opts_init(mio_hausdorff_opts* opts);

/** The distances between two surfaces. */
typedef struct mio_hausdorff_report {
    double distance;    /**< max(a_to_b, b_to_a) */
    double a_to_b;      /**< largest distance from a sample of A to B */
    double b_to_a;      /**< largest distance from a sample of B to A */
    double mean_a_to_b; /**< mean distance of A's samples to B */
    double rms_a_to_b;  /**< root-mean-square distance of A's samples to B */
    double mean_b_to_a;
    double rms_b_to_a;
    int64_t num_samples_a;
    int64_t num_samples_b;
    double worst_point_a[3]; /**< the sample of A farthest from B */
    double worst_point_b[3]; /**< the sample of B farthest from A */
    int64_t reserved[4];     /**< zero; room for additive growth */
} mio_hausdorff_report;

/**
 * The (sampled) Hausdorff distance between the surfaces of two meshes; a
 * volume mesh contributes its skin. Vertex sampling is a lower bound unless the
 * farthest point is a vertex.
 * @param report required out.
 */
MIO_API mio_status mio_hausdorff_distance(const mio_mesh* a, const mio_mesh* b,
                                          const mio_hausdorff_opts* opts,
                                          mio_hausdorff_report* report);

/* ---- find_intersections (roadmap 3.1.2) ---------------------------------- */

/** Opaque result of mio_find_intersections(): owns the flagged meshes, the
 * segment mesh and the pairs. Destroy with mio_find_intersections_result_free(). */
typedef struct mio_find_intersections_result mio_find_intersections_result;

/** Options of mio_find_intersections; initialise with
 *  mio_find_intersections_opts_init. 64 bytes. */
typedef struct mio_find_intersections_opts {
    const char* region;   /**< Cell region of the first surface; NULL or "" for all */
    const char* region_b; /**< likewise for the second surface */
    int64_t max_pairs;    /**< keep at most this many pairs (init: 0, all) */
    int32_t attach_flags; /**< attach intersections:count (init: 1) */
    int32_t segments;     /**< build the segment mesh (init: 1) */
    int64_t reserved[4];
} mio_find_intersections_opts;

/** What mio_find_intersections found. 96 bytes. */
typedef struct mio_find_intersections_report {
    int64_t num_pairs;          /**< intersecting cell pairs, every one */
    int64_t num_triangle_pairs; /**< triangle pairs that meet */
    int64_t num_coplanar;       /**< of those, overlapping in one plane */
    int64_t num_segments;       /**< cells of the segment mesh */
    int64_t num_cells_a;        /**< cells of the first surface that intersect */
    int64_t num_cells_b;        /**< cells of the second that do (0 for one surface) */
    int32_t truncated;          /**< the pair list was capped by max_pairs */
    int32_t clean;              /**< no pair at all */
    int64_t num_warnings;       /**< see mio_find_intersections_warnings() */
    int64_t reserved[4];
} mio_find_intersections_report;

MIO_API void mio_find_intersections_opts_init(mio_find_intersections_opts* opts);

/**
 * Where the surface `a` intersects itself (`b` NULL), or where the surfaces
 * `a` and `b` interpenetrate or touch, by exact triangle-triangle tests. See
 * doc/find_intersections.md.
 *
 * @param opts   options, or NULL for the mio_find_intersections_opts_init() defaults.
 * @param report out, nullable.
 * @return the result (free with mio_find_intersections_result_free), or NULL on failure.
 */
MIO_API mio_find_intersections_result* mio_find_intersections(
    const mio_mesh* a, const mio_mesh* b, const mio_find_intersections_opts* opts,
    mio_find_intersections_report* report);
/** Take the first surface with intersections:count (free with mio_mesh_free);
 *  NULL once taken. */
MIO_API mio_mesh* mio_find_intersections_result_take_mesh(mio_find_intersections_result* result);
/** Take the second surface likewise; NULL for a one-surface check or once taken. */
MIO_API mio_mesh* mio_find_intersections_result_take_mesh_b(mio_find_intersections_result* result);
/** Take the segment mesh; NULL when not built or once taken. */
MIO_API mio_mesh* mio_find_intersections_result_take_segments(
    mio_find_intersections_result* result);
/** Borrow the pairs, flattened `(cell of a, cell of b)` Int64 global cell ids;
 *  count is rows. Valid until the result is freed. */
MIO_API const int64_t* mio_find_intersections_result_pairs(
    const mio_find_intersections_result* result, int64_t* count);
MIO_API void mio_find_intersections_result_free(mio_find_intersections_result* result);
/** The warnings of this thread's last mio_find_intersections call; string rule 5. */
MIO_API int64_t mio_find_intersections_warnings(char* buf, int64_t buflen);

/* ---- thickness (roadmap 3.1.4) -------------------------------------------- */

/** mio_thickness_opts.direction. */
typedef enum mio_thickness_direction {
    MIO_THICKNESS_AUTO = 0,   /**< inward for one surface, outward for two */
    MIO_THICKNESS_INWARD = 1, /**< against the normal, to the far side of the wall */
    MIO_THICKNESS_OUTWARD = 2 /**< along the normal, across a gap */
} mio_thickness_direction;

/** mio_thickness_opts.method (roadmap 7.5.1). */
typedef enum mio_thickness_method {
    MIO_THICKNESS_RAY = 0,    /**< one ray along the normal */
    MIO_THICKNESS_SPHERE = 1, /**< twice the ray midpoint's distance to the nearest other surface */
    MIO_THICKNESS_CONE = 2    /**< the shortest of a fan of rays within cone_angle */
} mio_thickness_method;

/** Options of mio_thickness; initialise with mio_thickness_opts_init. 72 bytes. */
typedef struct mio_thickness_opts {
    const char* region;          /**< Cell region measured; NULL or "" for all */
    const char* region_target;   /**< Cell region of the target surface reached */
    double max_distance;         /**< longest ray; 0 = the bounding-box diagonal (init: 0) */
    double threshold;            /**< count hits below it when positive (init: 0) */
    int32_t direction;           /**< a mio_thickness_direction (init: AUTO) */
    int32_t attach;              /**< attach thickness:distance and :hit_cell (init: 1) */
    int32_t method;              /**< a mio_thickness_method (init: RAY) */
    int32_t two_sided;           /**< rays both ways, either face counting (init: 0) */
    double cone_angle;           /**< MIO_THICKNESS_CONE: half-angle, degrees (init: 15) */
    int64_t cone_rays;           /**< MIO_THICKNESS_CONE: rays of the fan (init: 16) */
    double max_normal_deviation; /**< step over more edge-on faces, degrees (init: 90) */
} mio_thickness_opts;

/** What mio_thickness measured. 144 bytes. */
typedef struct mio_thickness_report {
    int32_t direction;    /**< the direction the rays ran: INWARD or OUTWARD */
    int32_t method;       /**< the mio_thickness_method used */
    int64_t num_cells;    /**< cells measured */
    int64_t num_hit;      /**< rays that reached a wall */
    int64_t num_missed;   /**< rays that did not */
    int64_t num_below;    /**< hits below threshold */
    double min;           /**< least distance over the hits (0 when none) */
    double max;           /**< largest distance over the hits */
    double mean;          /**< mean distance over the hits */
    int64_t min_cell;     /**< global cell of the least distance, -1 when none */
    double min_point[3];  /**< where its ray started */
    double max_distance;  /**< the ray length used */
    int64_t num_warnings; /**< see mio_thickness_warnings() */
    double p2;            /**< the 2nd percentile of the hit distances */
    double p95;           /**< the 95th percentile */
    int64_t reserved[2];
} mio_thickness_report;

MIO_API void mio_thickness_opts_init(mio_thickness_opts* opts);

/**
 * Wall thickness (inward) or clearance (outward) per facet of `mesh`, against
 * itself (`target` NULL) or against `target`, by a ray along each facet's
 * normal. See doc/thickness.md.
 *
 * @param opts   options, or NULL for the mio_thickness_opts_init() defaults.
 * @param report out, nullable.
 * @return `mesh` with the measures as cell data (free with mio_mesh_free), or
 *         NULL on failure.
 */
MIO_API mio_mesh* mio_thickness(const mio_mesh* mesh, const mio_mesh* target,
                                const mio_thickness_opts* opts, mio_thickness_report* report);
/** The warnings of this thread's last mio_thickness call; string rule 5. */
MIO_API int64_t mio_thickness_warnings(char* buf, int64_t buflen);

/* ---- deviation (roadmap 7.4) --------------------------------------------- */

/** Options of mio_deviation; initialise with mio_deviation_opts_init. 88 bytes. */
typedef struct mio_deviation_opts {
    double tolerance;             /**< report the share within +-tolerance when > 0 (init: 0) */
    int64_t bins;                 /**< histogram bins, at least 1 (init: 20) */
    double range_min;             /**< histogram range; range_min >= range_max takes */
    double range_max;             /**<   +-max|d| (init: 0, 0) */
    double max_normal_angle;      /**< far-side rule, degrees; 180 turns it off (init: 90) */
    const char* reference_region; /**< Cell region of the reference; NULL or "" for all */
    int32_t attach;               /**< attach deviation:distance (init: 1) */
    int32_t register_first;       /**< register the scan first (mio_deviation only; init: 0) */
    int64_t reserved[4];
} mio_deviation_opts;

/** What mio_deviation measured. 176 bytes. */
typedef struct mio_deviation_report {
    int64_t num_points;         /**< scan points */
    int64_t num_measured;       /**< points with a finite distance */
    int64_t num_outside_range;  /**< measured points outside the histogram range */
    int64_t num_without_normal; /**< points measured without the far-side rule */
    double min;                 /**< statistics over the measured points */
    double max;
    double mean;
    double rms;
    double sigma;            /**< population standard deviation */
    double percentiles[5];   /**< the 1st, 5th, 50th, 95th and 99th percentiles */
    double share_within;     /**< share within +-tolerance (NaN without one) */
    double suggested_range;  /**< p95 of |d| rounded up to two significant figures */
    int64_t num_bins;        /**< see mio_deviation_histogram() */
    int64_t num_warnings;    /**< see mio_deviation_warnings() */
    int64_t registered;      /**< nonzero with register_first; see mio_deviation_matrix() */
    double registration_rms; /**< the registration's final RMS pair distance */
    int64_t reserved[2];
} mio_deviation_report;

MIO_API void mio_deviation_opts_init(mio_deviation_opts* opts);

/**
 * The signed deviation of every point of `scan` from the surface `reference`
 * (positive outside it), and its statistics. See doc/deviation.md.
 *
 * @param opts   options, or NULL for the mio_deviation_opts_init() defaults.
 * @param report out, nullable.
 * @return `scan` with the point data deviation:distance (free with
 *         mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_deviation(const mio_mesh* scan, const mio_mesh* reference,
                                const mio_deviation_opts* opts, mio_deviation_report* report);
/**
 * The signed deviation of every point of `scan` from a fitted primitive:
 * `type` 1 plane, 2 sphere, 3 cylinder, 4 cone, 5 torus, and its ten
 * fit:patch_params entries. The far-side rule and reference_region are unused.
 */
MIO_API mio_mesh* mio_deviation_primitive(const mio_mesh* scan, int32_t type,
                                          const double params[10], const mio_deviation_opts* opts,
                                          mio_deviation_report* report);
/**
 * Copy the histogram of this thread's last mio_deviation or
 * mio_deviation_primitive call: up to `capacity` counts into `counts` and
 * `capacity + 1` edges into `edges` (either nullable). Returns the number of
 * bins, or -1 on failure.
 */
MIO_API int64_t mio_deviation_histogram(int64_t* counts, double* edges, int64_t capacity);
/** The warnings of this thread's last deviation call; string rule 5. */
MIO_API int64_t mio_deviation_warnings(char* buf, int64_t buflen);
/**
 * Copy the registration of this thread's last deviation call (row-major 4x4,
 * scan onto reference; the identity without register_first) into `matrix`.
 * Returns 1 when it registered, 0 when not, -1 on failure.
 */
MIO_API int64_t mio_deviation_matrix(double matrix[16]);

/** Options of mio_deviation_regions; initialise with mio_deviation_regions_opts_init. 64 bytes. */
typedef struct mio_deviation_regions_opts {
    double tolerance;   /**< cells beyond +-tolerance are excess or missing (required, > 0) */
    double min_area;    /**< drop regions smaller than this (init: 0) */
    const char* field;  /**< the signed deviation point data; NULL: "deviation:distance" */
    const char* prefix; /**< region name prefix; NULL: "deviation:" */
    int64_t reserved[4];
} mio_deviation_regions_opts;

/** What mio_deviation_regions found. 72 bytes. */
typedef struct mio_deviation_regions_report {
    int64_t num_regions; /**< see mio_deviation_region_get() */
    int64_t num_excess;
    int64_t num_missing;
    int64_t num_dropped;  /**< regions below min_area */
    int64_t num_warnings; /**< see mio_deviation_regions_warnings() */
    int64_t reserved[4];
} mio_deviation_regions_report;

/** One region of this thread's last mio_deviation_regions call. 136 bytes. */
typedef struct mio_deviation_region_info {
    int64_t sign; /**< +1 excess material, -1 missing material */
    int64_t num_cells;
    double area;
    double extreme; /**< the largest (excess) or least (missing) cell value */
    double mean;    /**< area-weighted mean deviation */
    double volume;  /**< signed volume estimate, the sum of d * area */
    double centroid[3];
    double bounds[6]; /**< lo x, y, z, hi x, y, z */
    int64_t reserved[2];
} mio_deviation_region_info;

MIO_API void mio_deviation_regions_opts_init(mio_deviation_regions_opts* opts);
/**
 * The connected regions (cells joined across shared edges) of a measured
 * surface whose deviation lies beyond +-tolerance, written as the named cell
 * regions <prefix>excess_<k> and <prefix>missing_<k> with the cell data
 * deviation:region (roadmap 7.4.3). See doc/deviation.md.
 * @return the mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_deviation_regions(const mio_mesh* mesh,
                                        const mio_deviation_regions_opts* opts,
                                        mio_deviation_regions_report* report);
/** Region `index` (0-based, largest |volume| first) of this thread's last
 *  mio_deviation_regions call into `info`; MIO_OK, or an error past the end. */
MIO_API mio_status mio_deviation_region_get(int64_t index, mio_deviation_region_info* info);
/** Its name; string rule 5. */
MIO_API int64_t mio_deviation_region_name(int64_t index, char* buf, int64_t buflen);
/** The warnings of this thread's last mio_deviation_regions call; string rule 5. */
MIO_API int64_t mio_deviation_regions_warnings(char* buf, int64_t buflen);

/** Options of mio_exaggerate; initialise with mio_exaggerate_opts_init. 64 bytes. */
typedef struct mio_exaggerate_opts {
    const char* field;      /**< signed deviation point data; NULL: "deviation:distance" */
    double scale;           /**< displacement per unit deviation (init: 10) */
    double clamp;           /**< clamp to +-clamp first; 0: the suggested range (init: 0) */
    double smooth_fraction; /**< smoothing radius over the diagonal (init: 0.01) */
    int64_t reserved[4];
} mio_exaggerate_opts;

/** What mio_exaggerate did. 64 bytes. */
typedef struct mio_exaggerate_report {
    double clamp;         /**< the clamp applied */
    double radius;        /**< the smoothing radius applied */
    int64_t num_moved;    /**< points with a normal and a finite deviation */
    int64_t num_warnings; /**< see mio_exaggerate_warnings() */
    int64_t reserved[4];
} mio_exaggerate_report;

MIO_API void mio_exaggerate_opts_init(mio_exaggerate_opts* opts);
/**
 * A copy of the surface `mesh` with each point displaced along its normal by
 * `scale` times its clamped, smoothed deviation (roadmap 7.4.4), for a
 * figure; the input is not changed. See doc/deviation.md.
 */
MIO_API mio_mesh* mio_exaggerate(const mio_mesh* mesh, const mio_exaggerate_opts* opts,
                                 mio_exaggerate_report* report);
/** The warnings of this thread's last mio_exaggerate call; string rule 5. */
MIO_API int64_t mio_exaggerate_warnings(char* buf, int64_t buflen);

/* ---- colorize (roadmap 7.4.4) ---------------------------------------------- */

/** Options of mio_colorize; initialise with mio_colorize_opts_init. 96 bytes. */
typedef struct mio_colorize_opts {
    const char* field;     /**< the point or cell data to colour by (required) */
    const char* cmap;      /**< a colormap name; NULL: "viridis" */
    double vmin;           /**< the range; vmin >= vmax takes the field's min and max */
    double vmax;           /**<   (init: 0, 0) */
    const char* nan_color; /**< "#rrggbb" for a non-finite value; NULL: "#808080" */
    int64_t steps;         /**< bands at fixed steps; 0 or 1 continuous (init: 0) */
    int64_t component;     /**< colour by this component; -1 the magnitude (init: -1) */
    int32_t symmetric;     /**< automatic range +-max|v| (init: 0) */
    int32_t reserved32;
    int64_t reserved[4];
} mio_colorize_opts;

/** What mio_colorize used. 56 bytes. */
typedef struct mio_colorize_report {
    double vmin;
    double vmax;
    int32_t location; /**< 0: point data, 1: cell data */
    int32_t reserved32;
    int64_t reserved[4];
} mio_colorize_report;

MIO_API void mio_colorize_opts_init(mio_colorize_opts* opts);
/**
 * Bake a field into the UInt8 data red, green and blue through a colormap
 * (banded with steps), on the field's location: the vertex or face colours
 * PLY carries. See doc/colorize.md.
 */
MIO_API mio_mesh* mio_colorize(const mio_mesh* mesh, const mio_colorize_opts* opts,
                               mio_colorize_report* report);

/** "Any" in a mio_region_selector, "inherit" in mio_edit_regions. */
#define MIO_REGION_ANY (-2)

/**
 * Names one region: a name plus, optionally, its kind, dim and tag. It must
 * match exactly one region. Initialize through mio_region_selector_init().
 */
typedef struct mio_region_selector {
    const char* name;
    int32_t kind;         /**< a mio_region_kind, or -1 for any kind */
    int32_t reserved_pad; /**< must be zero */
    int64_t dim;          /**< the dimension to match, or MIO_REGION_ANY */
    int64_t tag;          /**< the tag to match, or MIO_REGION_ANY */
    int64_t reserved[2];  /**< must be zero; room for additive growth */
} mio_region_selector;

typedef enum mio_interface_mode {
    MIO_INTERFACE_CONFORMING = 0,
    MIO_INTERFACE_PROXIMITY = 1
} mio_interface_mode;

typedef enum mio_interface_master {
    MIO_INTERFACE_MASTER_A = 0,
    MIO_INTERFACE_MASTER_B = 1
} mio_interface_master;

/** Options for mio_find_interface. Initialize with mio_find_interface_opts_init. */
typedef struct mio_find_interface_opts {
    int32_t mode;             /**< mio_interface_mode; conforming by default */
    int32_t master;           /**< mio_interface_master; A by default */
    double gap_tolerance;     /**< zero derives 1% of mean boundary edge length */
    double angle_tolerance;   /**< opposing-normal tolerance in degrees */
    double overlap_tolerance; /**< additional accepted gap/penetration allowance */
    int64_t reserved[4];      /**< initialize to zero; reserved for ABI-compatible growth */
} mio_find_interface_opts;

/** Options for mio_contact_pairs. Initialize with mio_contact_pairs_opts_init. */
typedef struct mio_contact_pairs_opts {
    double tolerance;         /**< zero derives 1% of the master mean edge length */
    int32_t require_complete; /**< nonzero fails if any slave point is unmatched */
    int32_t reserved_pad;
    int64_t reserved[4]; /**< initialize to zero; reserved for ABI-compatible growth */
} mio_contact_pairs_opts;

/** Options for mio_split_interface. Initialize with mio_split_interface_opts_init. */
typedef struct mio_split_interface_opts {
    int32_t add_cohesive; /**< insert cohesive line/wedge/hexahedron cells */
    int32_t reserved_pad;
    int64_t reserved[4]; /**< initialize to zero; reserved for ABI-compatible growth */
} mio_split_interface_opts;

MIO_API void mio_find_interface_opts_init(mio_find_interface_opts* opts);
MIO_API void mio_contact_pairs_opts_init(mio_contact_pairs_opts* opts);
MIO_API void mio_split_interface_opts_init(mio_split_interface_opts* opts);

/** Initialize a selector for `name` (borrowed) with any kind, dim and tag. */
MIO_API void mio_region_selector_init(mio_region_selector* sel, const char* name);

/** What mio_edit_regions does. */
typedef enum mio_region_op {
    MIO_REGION_UNION = 0,
    MIO_REGION_INTERSECTION = 1,
    MIO_REGION_DIFFERENCE = 2,
    MIO_REGION_RENAME = 3,
    MIO_REGION_RETAG = 4,
    MIO_REGION_DELETE = 5
} mio_region_op;

/**
 * Apply one region edit to a copy of `mesh` (points, cells and data are
 * untouched). Union/intersection/difference take two or more regions of one
 * kind and add `output`; rename moves one region to `output`; retag sets its
 * `dim` and/or `tag`; delete removes the inputs. See doc/regions.md.
 *
 * @param output      the result's name (NULL for retag/delete).
 * @param dim         the result's dimension, or MIO_REGION_ANY to inherit.
 * @param tag         the result's tag, or MIO_REGION_ANY to inherit.
 * @param keep_inputs set operations: nonzero keeps the input regions.
 * @return the edited copy (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_edit_regions(const mio_mesh* mesh, int32_t op,
                                   const mio_region_selector* inputs, int64_t num_inputs,
                                   const char* output, int64_t dim, int64_t tag,
                                   int32_t keep_inputs);

/**
 * Build a mesh of conforming facets shared by selected Cell regions. An empty
 * selector list selects all Cell regions; if fewer than two exist, distinct
 * cell blocks are used as groups when available. Facets carry parent-cell,
 * local-facet, group-index and measure cell data. See doc/region_adjacency.md.
 * @return the adjacency mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_region_adjacency(const mio_mesh* mesh, const mio_region_selector* regions,
                                       int64_t num_regions);

/** Find an interface between Cell regions. A NULL mesh_b selects both sides
 * from mesh_a. Result mesh and Side-entry accessors are borrowed until the
 * result is freed. See doc/region_adjacency.md. */
MIO_API mio_find_interface_result* mio_find_interface(const mio_mesh* mesh_a,
                                                      const mio_region_selector* region_a,
                                                      const mio_mesh* mesh_b,
                                                      const mio_region_selector* region_b,
                                                      const mio_find_interface_opts* opts);
MIO_API const mio_mesh* mio_find_interface_result_mesh(const mio_find_interface_result* result);
MIO_API mio_mesh* mio_find_interface_result_take_mesh(mio_find_interface_result* result);
MIO_API mio_status mio_find_interface_result_report(const mio_find_interface_result* result,
                                                    int64_t* num_pairs, double* area,
                                                    double* max_gap, int64_t* unmatched_a,
                                                    int64_t* unmatched_b);
/** Borrow flattened `(cell, local_facet)` Int64 Side entries; count is rows. */
MIO_API const int64_t* mio_find_interface_result_side_a(const mio_find_interface_result* result,
                                                        int64_t* count);
/** Borrow flattened `(cell, local_facet)` Int64 Side entries; count is rows. */
MIO_API const int64_t* mio_find_interface_result_side_b(const mio_find_interface_result* result,
                                                        int64_t* count);
MIO_API void mio_find_interface_result_free(mio_find_interface_result* result);

/** Project Point-region entries to the closest facets in a Cell region.
 * Set master_mesh to NULL to use slave_mesh as both inputs. All result arrays
 * are borrowed until mio_contact_pairs_result_free(); geometric arrays are
 * Float64 and ids are Int64. */
MIO_API mio_contact_pairs_result* mio_contact_pairs(const mio_mesh* slave_mesh,
                                                    const mio_region_selector* slave_points,
                                                    const mio_mesh* master_mesh,
                                                    const mio_region_selector* master_cells,
                                                    const mio_contact_pairs_opts* opts);
MIO_API mio_status mio_contact_pairs_result_info(const mio_contact_pairs_result* result,
                                                 int64_t* count, int64_t* unmatched_count);
MIO_API const int64_t* mio_contact_pairs_slave_point(const mio_contact_pairs_result* result);
MIO_API const int64_t* mio_contact_pairs_master_cell(const mio_contact_pairs_result* result);
MIO_API const int64_t* mio_contact_pairs_master_facet(const mio_contact_pairs_result* result);
MIO_API const int64_t* mio_contact_pairs_master_subfacet(const mio_contact_pairs_result* result);
MIO_API const double* mio_contact_pairs_local_coordinates(const mio_contact_pairs_result* result);
MIO_API const double* mio_contact_pairs_closest_point(const mio_contact_pairs_result* result);
MIO_API const double* mio_contact_pairs_gap(const mio_contact_pairs_result* result);
MIO_API const double* mio_contact_pairs_normal(const mio_contact_pairs_result* result);
MIO_API const int64_t* mio_contact_pairs_unmatched(const mio_contact_pairs_result* result);
MIO_API void mio_contact_pairs_result_free(mio_contact_pairs_result* result);

/** Duplicate point fans along a Side region. Polyhedron inputs are refused.
 * Optional count outputs may be NULL. */
MIO_API mio_mesh* mio_split_interface(const mio_mesh* mesh, const mio_region_selector* side,
                                      const mio_split_interface_opts* opts,
                                      int64_t* num_duplicated_points, int64_t* num_cohesive_cells);

/** Remove the `index`-th region (mio_regions_create order) from `mesh`. */
MIO_API mio_status mio_mesh_remove_region(mio_mesh* mesh, int64_t index);

/**
 * Options for mio_match_periodic_nodes. Initialize through
 * mio_periodic_opts_init(): the matrix defaults to the identity.
 */
typedef struct mio_periodic_opts {
    /** Row-major 4x4 affine matrix mapping a slave node onto its master. */
    double matrix[16];
    double atol;              /**< match tolerance, > 0; default 1e-8 */
    int32_t require_complete; /**< nonzero (the default) fails on an unmatched slave node */
    int32_t reserved_pad;     /**< must be zero */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_periodic_opts;

/** Initialize periodic options: identity matrix, atol 1e-8, require complete. */
MIO_API void mio_periodic_opts_init(mio_periodic_opts* opts);

/** Opaque matched pairs. Destroy with mio_periodic_pairs_free(). */
typedef struct mio_periodic_pairs mio_periodic_pairs;

/**
 * The master node each node of the `slave` region maps onto under
 * `opts->matrix`, within `opts->atol`. See doc/periodic.md.
 * @return the pairs (free with mio_periodic_pairs_free), or NULL on failure.
 */
MIO_API mio_periodic_pairs* mio_match_periodic_nodes(const mio_mesh* mesh,
                                                     const mio_region_selector* slave,
                                                     const mio_region_selector* master,
                                                     const mio_periodic_opts* opts);

/** Counters of a pairs handle; any out pointer may be NULL. */
MIO_API mio_status mio_periodic_pairs_info(const mio_periodic_pairs* pairs, int64_t* num_pairs,
                                           int64_t* num_unmatched, int64_t* num_fixed,
                                           double* max_residual);

/** Borrow the slave node ids (ascending), valid until mio_periodic_pairs_free(). */
MIO_API const int64_t* mio_periodic_pairs_slave(const mio_periodic_pairs* pairs, int64_t* count);

/** Borrow the master node ids, aligned with mio_periodic_pairs_slave(). */
MIO_API const int64_t* mio_periodic_pairs_master(const mio_periodic_pairs* pairs, int64_t* count);

/** Borrow the unmatched slave node ids (only without require_complete). */
MIO_API const int64_t* mio_periodic_pairs_unmatched(const mio_periodic_pairs* pairs,
                                                    int64_t* count);

/** Destroy a pairs handle. Safe to call with NULL. */
MIO_API void mio_periodic_pairs_free(mio_periodic_pairs* pairs);

/* ------------------------------------------------------------------ */
/* Adjacency graphs and graph files (doc/adjacency.md)                 */
/* ------------------------------------------------------------------ */

/** Opaque CSR graph. Destroy with mio_adjacency_free(). */
typedef struct mio_adjacency mio_adjacency;

/**
 * The `kind` graph of `mesh` in compressed-sparse-row form: `"node"` (nodes
 * joined by a cell edge; NULL means this), `"clique"` (nodes sharing a cell:
 * the FEM sparsity pattern) or `"cell"` (cells sharing a facet, numbered
 * block-major). Rows are ascending, without duplicates or self-loops, and
 * each undirected edge is stored both ways. Indices are 0-based.
 * @return the graph (free with mio_adjacency_free), or NULL on failure.
 */
MIO_API mio_adjacency* mio_adjacency_create(const mio_mesh* mesh, const char* kind);

/** Borrow the row offsets (`n + 1` entries), valid until mio_adjacency_free(). */
MIO_API const int64_t* mio_adjacency_indptr(const mio_adjacency* graph, int64_t* count);

/** Borrow the neighbour ids (`indptr[n]` entries), valid until mio_adjacency_free(). */
MIO_API const int64_t* mio_adjacency_indices(const mio_adjacency* graph, int64_t* count);

/** Destroy a graph handle. Safe to call with NULL. */
MIO_API void mio_adjacency_free(mio_adjacency* graph);

/**
 * Write the `kind` graph of `mesh` (as mio_adjacency_create) to `path` as a
 * METIS (`"metis"`, 1-based) or Scotch (`"scotch"`, 0-based) graph file;
 * `format` NULL or empty infers it from the extension (`.graph`/`.metis`,
 * `.grf`). Any out pointer may be NULL.
 * @return MIO_ERR_INVALID_ARG for an unknown kind or format, or an extension
 *         naming neither; MIO_ERR_WRITE when the file cannot be written.
 */
MIO_API mio_status mio_write_graph(const mio_mesh* mesh, const char* kind, const char* path,
                                   const char* format, int64_t* num_vertices, int64_t* num_edges,
                                   int64_t* max_degree);

/** Opaque multiscale graph. Destroy with mio_multiscale_graph_free(). */
typedef struct mio_multiscale_graph mio_multiscale_graph;

/**
 * The graph of `mesh` and `num_levels` coarsenings of it
 * (doc/proximity_graphs.md; unreleased, after v23.1.1).
 * @param coarsening `"bistride"` (NULL means this): every other breadth-first
 *        level of each component; `"decimate"`: the triangle mesh after
 *        mio_decimate; `"agglomerate"`: the groups of cells of mio_agglomerate.
 * @param kind `"node"` or `"cell"`; NULL for the one the coarsening needs.
 * @param ratio the share of its triangles or cells a level keeps, in (0, 1);
 *        `"bistride"` does not read it.
 * @param edge_features nonzero to compute them.
 * @param world_radius also join the finest level's nodes closer than this that
 *        share no edge; 0 for none.
 * @return the graph (free with mio_multiscale_graph_free), or NULL on failure.
 */
MIO_API mio_multiscale_graph* mio_multiscale_graph_create(const mio_mesh* mesh,
                                                          const char* coarsening, const char* kind,
                                                          int64_t num_levels, double ratio,
                                                          int32_t edge_features,
                                                          double world_radius);

/** The number of levels, the finest included: `num_levels + 1`. */
MIO_API int64_t mio_multiscale_graph_num_levels(const mio_multiscale_graph* graph);

/**
 * Borrow an Int64 array of level `level` (0 the finest), row-major and valid
 * until mio_multiscale_graph_free(): `"edge_index"` (2, e), 0-based; `"ids"`, the
 * nodes that are the next level's; `"indptr"` and `"indices"`, the rows of the
 * interpolation from the next level; and on level 0 `"world_edge_index"`.
 * `*rows` is -1 for an array that is absent, and -2 on failure: no such level
 * or name (see mio_last_error()). NULL shape pointers are allowed.
 * @return the data, or NULL when it is absent or empty, or on failure.
 */
MIO_API const int64_t* mio_multiscale_graph_ints(const mio_multiscale_graph* graph, int64_t level,
                                                 const char* name, int64_t* rows, int64_t* cols);

/**
 * As mio_multiscale_graph_ints, for the Float64 arrays: `"points"` (n, d);
 * `"edge_features"` (e, d + 1), source minus target and its length;
 * `"weights"`, beside `"indices"`; and on level 0 `"world_edge_features"`.
 */
MIO_API const double* mio_multiscale_graph_reals(const mio_multiscale_graph* graph, int64_t level,
                                                 const char* name, int64_t* rows, int64_t* cols);

/** Destroy a multiscale graph. Safe to call with NULL. */
MIO_API void mio_multiscale_graph_free(mio_multiscale_graph* graph);

/* --------------------------------------------------------------------------
 * Software rendering (v16.33.0 core, v16.34.0 field rendering): a
 * deterministic software rasterizer and its terminal, HTML and PNG encodings.
 * It needs no display, GPU or windowing library, and a frame is the same bytes
 * on every platform and thread count. See doc/tui.md.
 *
 * The interactive terminal loop is CLI-only and has no entry point here.
 * Colours are packed 0xRRGGBBAA (R in the most significant byte); alpha 0 is
 * transparent.
 * -------------------------------------------------------------------------- */

/** `view` names, `shading`, `edges`, `scale` and `diagnostic` values. */
#define MIO_SHADING_NONE 0
#define MIO_SHADING_FLAT 1
#define MIO_SHADING_SMOOTH 2
#define MIO_EDGES_NONE 0
#define MIO_EDGES_ALL 1
#define MIO_EDGES_FEATURE 2
#define MIO_SCALE_LINEAR 0
#define MIO_SCALE_LOG 1
#define MIO_SCALE_SYMLOG 2
#define MIO_DIAGNOSTIC_NONE 0
#define MIO_DIAGNOSTIC_QUALITY 1
#define MIO_DIAGNOSTIC_INVERTED 2
#define MIO_DIAGNOSTIC_DEGENERATE 3
#define MIO_DIAGNOSTIC_ORIENTATION 4
#define MIO_DIAGNOSTIC_FREE_EDGES 5
#define MIO_DIAGNOSTIC_EDGE_LENGTH 6

/**
 * Options for mio_render and the functions built on it.
 *
 * ABI NOTE: this struct is part of the installed library's permanent ABI. New
 * fields may only be appended, replacing `reserved` capacity; never reorder,
 * resize or repurpose an existing field. Always initialize through
 * mio_render_opts_init(): an all-zero struct is NOT the default (a zero width
 * is an error). String fields are borrowed for the call; NULL or "" means unset.
 */
typedef struct mio_render_opts {
    const char*
        view; /**< "iso", "+x" ... "-z": the side the camera sits on; overrides azimuth/elevation */
    const char* color_by; /**< data array to colour by; NULL for the fill colour */
    const char* cmap;     /**< colormap name (default "viridis") */
    const char* reduce;   /**< "mises", "hydrostatic" or "principal" tensor reduction of color_by */
    const char* expr;     /**< a data_calc expression to colour by instead of color_by */
    const char* vectors;  /**< vector point array drawn as arrows */
    const char* warp;     /**< displacement point array that moves the points */
    const char* quality_metric; /**< metric of MIO_DIAGNOSTIC_QUALITY, e.g. "scaled_jacobian" */
    const double* iso_levels;   /**< explicit contour levels (num_iso_levels of them), or NULL */
    int64_t num_iso_levels;
    double pixel_aspect; /**< height over width of a pixel; 1 for an image */
    double azimuth;      /**< degrees; default 45 (isometric) */
    double elevation;    /**< degrees; default 35.264389682754654 */
    double roll;         /**< degrees */
    double fov_deg; /**< vertical field of view of the perspective camera, (0, 180); default 30 */
    double zoom;    /**< magnification over the fitted view; default 1 */
    double pan_x;   /**< shift, in fractions of the frame */
    double pan_y;
    double ambient; /**< light floor in [0, 1]; default 0.25 */
    double light_x; /**< direction toward the light in camera space; default (0, 0, 1) */
    double light_y;
    double light_z;
    double split_angle;   /**< crease angle of smooth shading, degrees; default 30 */
    double feature_angle; /**< crease angle of MIO_EDGES_FEATURE, degrees; default 30 */
    double point_radius;  /**< disc radius of drawn points, pixels; default 1.5 */
    double vmin;          /**< range low end, used when has_vmin */
    double vmax;
    double clip_low; /**< percentile bounding the automatic range, used when has_clip_low */
    double clip_high;
    double scale_threshold; /**< linear region of MIO_SCALE_SYMLOG; default 1 */
    double vector_length;   /**< model units of every arrow; 0 scales them by magnitude */
    double warp_scale;      /**< default 1 */
    int32_t width;          /**< pixels; default 320 */
    int32_t height;         /**< default 240 */
    int32_t supersample;    /**< 1, 2 or 4 samples per pixel along each axis; default 1 */
    int32_t perspective;    /**< nonzero: a pinhole camera instead of an orthographic one */
    int32_t shading;        /**< MIO_SHADING_*; default MIO_SHADING_FLAT */
    int32_t two_sided;      /**< nonzero lights both sides of a face; default 1 */
    int32_t edges;          /**< MIO_EDGES_*; default MIO_EDGES_NONE */
    int32_t component;      /**< component of a vector or tensor array; -1 takes the magnitude */
    int32_t has_vmin;
    int32_t has_vmax;
    int32_t has_clip_low;
    int32_t has_clip_high;
    int32_t colorbar;       /**< nonzero draws a colour bar with ticks */
    int32_t axes;           /**< nonzero draws the world axes */
    int32_t scale_bar;      /**< nonzero draws a scale bar (orthographic only) */
    int32_t symmetric;      /**< nonzero makes the range symmetric about zero */
    int32_t scale;          /**< MIO_SCALE_*; default MIO_SCALE_LINEAR */
    int32_t categorical;    /**< nonzero colours integer data as categories */
    int32_t color_regions;  /**< nonzero colours cells by their first named cell region */
    int32_t category_edges; /**< nonzero draws the edges where two categories meet */
    int32_t isolines; /**< number of equally spaced contour levels of the point array color_by */
    int32_t vector_count;   /**< about this many arrows; default 200 */
    int32_t warp_outline;   /**< nonzero also draws the undeformed outline */
    int32_t diagnostic;     /**< MIO_DIAGNOSTIC_* */
    uint32_t edge_color;    /**< default 0x000000FF */
    uint32_t fill_color;    /**< default 0xC8C5BDFF */
    uint32_t line_color;    /**< default 0x000080FF */
    uint32_t background;    /**< default 0x00000000 (transparent) */
    uint32_t nan_color;     /**< default 0x808080FF */
    uint32_t iso_color;     /**< default 0x1E1E1EFF */
    uint32_t vector_color;  /**< default 0xDC3232FF */
    uint32_t outline_color; /**< default 0x969696FF */
    /** v16.36.0: up to two cut-away planes, `num_cutaways` of them, each six
     * consecutive doubles (a point, then the normal of the side kept); NULL
     * for none. Borrowed for the call. */
    const double* cutaways;
    int32_t num_cutaways;
    uint32_t cutaway_tint; /**< back faces seen through a cut; default 0xE88034FF */
    /** v16.37.0: streamlines of this vector point array (NULL or "" for none),
     * from about `stream_seeds` seeds (default 40), each growing at most
     * `stream_length` diagonals of the model (default 0.5) from its seed, in
     * `stream_color` (default 0xF050A0FF). Take three of the former `reserved`
     * slots; size unchanged. */
    const char* streamlines;
    int32_t stream_seeds;
    uint32_t stream_color;
    double stream_length;
    int64_t reserved[1]; /**< must be zero; room for additive growth */
} mio_render_opts;

/** Initialize render options to the defaults named above. */
MIO_API void mio_render_opts_init(mio_render_opts* opts);

/** `encoding` values of mio_text_opts. */
#define MIO_ENCODING_HALFBLOCK 0
#define MIO_ENCODING_QUADRANT 1
#define MIO_ENCODING_SEXTANT 2
#define MIO_ENCODING_BRAILLE 3
/** Not `MIO_ENCODING_ASCII`: that name is mio_write_encoding's enumerator (1). */
#define MIO_TEXT_ENCODING_ASCII 4
#define MIO_ENCODING_KITTY 5
#define MIO_ENCODING_ITERM2 6
#define MIO_ENCODING_SIXEL 7
/** `color_depth` values. */
#define MIO_COLOR_TRUECOLOR 0
#define MIO_COLOR_256 1
#define MIO_COLOR_16 2
#define MIO_COLOR_MONO 3
/** `format` values. */
#define MIO_TEXT_ANSI 0
#define MIO_TEXT_PLAIN 1
#define MIO_TEXT_HTML 2

/**
 * Options for the text encodings. Same ABI rules as mio_render_opts; initialize
 * through mio_text_opts_init().
 */
typedef struct mio_text_opts {
    double cell_aspect;        /**< height over width of a terminal cell; default 2 */
    int32_t encoding;          /**< MIO_ENCODING_*; default MIO_ENCODING_HALFBLOCK */
    int32_t color_depth;       /**< MIO_COLOR_*; default MIO_COLOR_TRUECOLOR */
    int32_t format;            /**< MIO_TEXT_*; default MIO_TEXT_ANSI */
    int32_t cols;              /**< terminal size mio_render_text fits the frame to; default 80 */
    int32_t rows;              /**< default 24 */
    int32_t cell_pixel_width;  /**< pixel size of a cell, for the graphics protocols; default 8 */
    int32_t cell_pixel_height; /**< default 16 */
    int32_t tmux;              /**< nonzero wraps graphics protocols for tmux passthrough */
    int32_t notes;       /**< nonzero appends the frame's notes under the picture; default 1 */
    int32_t flags;       /**< must be zero */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_text_opts;

/** Initialize text options to the defaults named above. */
MIO_API void mio_text_opts_init(mio_text_opts* opts);

/** An owned rendered image. */
typedef struct mio_frame mio_frame;

/**
 * Render a mesh into an RGBA frame with a per-pixel cell-id buffer.
 * @param mesh a mesh (volume cells are drawn through their boundary skin).
 * @param opts options; NULL means every mio_render_opts_init() default.
 * @return the frame (free with mio_frame_free), or NULL on failure.
 */
MIO_API mio_frame* mio_render(const mio_mesh* mesh, const mio_render_opts* opts);

/** NULL is allowed. Everything borrowed from the frame expires with it. */
MIO_API void mio_frame_free(mio_frame* frame);

/** Size in pixels; 0 on a NULL frame. */
MIO_API int32_t mio_frame_width(const mio_frame* frame);
MIO_API int32_t mio_frame_height(const mio_frame* frame);

/** Borrow `width * height * 4` bytes, RGBA, rows top to bottom, straight alpha. */
MIO_API const uint8_t* mio_frame_rgba(const mio_frame* frame);

/** Borrow `width * height` ids: the input cell (global, block-major) drawn at
 * each pixel, -1 for none. */
MIO_API const int64_t* mio_frame_cell_ids(const mio_frame* frame);

/** @return 1 when a field was mapped (then *vmin and *vmax, either may be NULL,
 * receive its range), 0 when not, -1 on error. */
MIO_API int32_t mio_frame_range(const mio_frame* frame, double* vmin, double* vmax);

/** @return the number of text notes (colour range, ticks, keys), or -1. */
MIO_API int64_t mio_frame_num_notes(const mio_frame* frame);

/** String rule 5: required byte length excluding NUL, -1 on error. */
MIO_API int64_t mio_frame_note(const mio_frame* frame, int64_t index, char* buf, int64_t buflen);

/**
 * Encode a frame as text (terminal cells, or a graphics-protocol image). A cell
 * encoding needs a frame whose size is a multiple of its cell grid; use
 * mio_render_text to have it sized. String rule 5; buffer may be NULL/zero to
 * query the length.
 */
MIO_API int64_t mio_frame_text(const mio_frame* frame, const mio_text_opts* opts, char* buf,
                               int64_t buflen);

/**
 * Encode a frame as an RGBA PNG. `compress` 0 writes stored deflate blocks (the
 * same bytes everywhere, no zlib needed); 1-9 compress through zlib where the
 * build has it. Returns the required byte length (the bytes are not
 * NUL-terminated), or -1 on error; the buffer may be NULL/zero to query it.
 */
MIO_API int64_t mio_frame_png(const mio_frame* frame, int32_t compress, uint8_t* buf,
                              int64_t buflen);

/**
 * Render a mesh to text sized to opts->cols x opts->rows cells. String rule 5.
 * @param render render options (NULL for defaults; width and height are
 *        replaced by the size the encoding needs).
 */
MIO_API int64_t mio_render_text(const mio_mesh* mesh, const mio_render_opts* render,
                                const mio_text_opts* text, char* buf, int64_t buflen);

/** Options of mio_write_snapshot beyond the render and text ones. */
typedef struct mio_snapshot_opts {
    double cast_fps;      /**< asciicast frame rate; default 12 */
    double cast_degrees;  /**< azimuth swept by an asciicast orbit; default 360 */
    int32_t png_compress; /**< 0 stored; 1-9 zlib; default 0 */
    int32_t cast_frames;  /**< asciicast frames; default 36 */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_snapshot_opts;

MIO_API void mio_snapshot_opts_init(mio_snapshot_opts* opts);

/**
 * Render a mesh to a file chosen by extension: `.png`, `.txt`, `.ansi`, `.html`
 * or `.cast` (an asciinema orbit). Text forms are sized by text->cols and rows.
 * Any option may be NULL for its defaults.
 */
MIO_API mio_status mio_write_snapshot(const char* path, const mio_mesh* mesh,
                                      const mio_render_opts* render, const mio_text_opts* text,
                                      const mio_snapshot_opts* snapshot);

/**
 * The colour depth a terminal advertises: pass the values of NO_COLOR,
 * COLORTERM and TERM (NULL when unset). @return a MIO_COLOR_* value.
 */
MIO_API int32_t mio_detect_color_depth(const char* no_color, const char* color_term,
                                       const char* term);

/* ------------------------------------------------------------------------
 * The optional MMG backend (roadmap 3.2; doc/mmg.md). MMG is LGPL-3.0 and
 * linked dynamically only, in builds configured with
 * -DMESHIOPLUSPLUS_WITH_MMG=ON; without it every MMG entry point fails with
 * MIO_ERR_UNSUPPORTED naming the flag.
 * ------------------------------------------------------------------------ */

/** Nonzero when this library was built with the MMG backend. */
MIO_API int mio_has_mmg(void);

/** Nonzero when the linked MMG was built with ELAS, which mio_move needs. */
MIO_API int mio_has_mmg_elas(void);

/** The width in bits of the linked MMG's MMG5_int (32 or 64); 0 without MMG. */
MIO_API int mio_mmg_index_bits(void);

/** Sizes for the entities of one named region; a negative value keeps the global one. */
typedef struct mio_mmg_local {
    const char* region; /**< a cell or side region's name */
    double hmin;
    double hmax;
    double hausd;
} mio_mmg_local;

/**
 * The parameters every MMG operation shares. A negative size, distance or
 * gradation leaves MMG's default; mio_mmg_params_init sets them all so.
 */
typedef struct mio_mmg_params {
    double hmin;            /**< minimal edge size */
    double hmax;            /**< maximal edge size */
    double hausd;           /**< how far the boundary may move (Hausdorff distance) */
    double hgrad;           /**< gradation */
    double hgradreq;        /**< gradation from required entities */
    double angle_detection; /**< ridge angle in degrees; <= 0 turns detection off; default 45 */
    int32_t optim;          /**< nonzero: keep the size, only improve quality */
    int32_t noinsert;       /**< nonzero: no point insertion or removal */
    int32_t noswap;         /**< nonzero: no edge or face flip */
    int32_t nomove;         /**< nonzero: no point relocation */
    int32_t nosurf;         /**< nonzero: leave the boundary (not mmgs) */
    int32_t nreg;           /**< nonzero: regularise the normals */
    int32_t opnbdy;         /**< nonzero: keep internal open boundaries (mmg3d, mmg2d) */
    int32_t verbose;        /**< MMG's verbosity; default -1, silent */
    int64_t mem;            /**< MMG's memory budget in MB; <= 0 its default */
    const int64_t* frozen;  /**< point ids MMG must keep (NULL: none) */
    int64_t num_frozen;
    const char* const* required; /**< region names whose entities MMG must keep */
    int64_t num_required;
    const mio_mmg_local* local; /**< per-region sizes */
    int64_t num_local;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_mmg_params;

MIO_API void mio_mmg_params_init(mio_mmg_params* params);

/** What an MMG operation reports. */
typedef struct mio_mmg_report {
    int32_t status; /**< 0: MMG5_SUCCESS; 1: MMG5_LOWFAILURE, a valid mesh MMG could not finish */
    int32_t reserved_pad; /**< zero */
    char library[8];      /**< "mmg2d", "mmgs" or "mmg3d", NUL-terminated */
    int64_t num_points_in;
    int64_t num_points_out;
    int64_t num_elements_in; /**< triangles or tetrahedra (and prisms, quads) */
    int64_t num_elements_out;
    double quality_min; /**< the result's quality:aspect_ratio (1 is ideal) */
    double quality_mean;
    double quality_max;
    int64_t quality_histogram[10]; /**< over [quality_min, quality_max] */
    int64_t num_warnings;
    int64_t reserved[4]; /**< zero; room for additive growth */
} mio_mmg_report;

/** The options of mio_adapt; give at most one of hsiz, size and metric. */
typedef struct mio_adapt_opts {
    mio_mmg_params params;
    double hsiz;         /**< > 0: a constant target edge size */
    const char* size;    /**< a one-component point_data name, the size per point (NULL: none) */
    const char* metric;  /**< a symmetric-tensor point_data name, six components (three in 2-D)
                              in the lower-triangle order of a Medit .sol (NULL: none) */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_adapt_opts;

MIO_API void mio_adapt_opts_init(mio_adapt_opts* opts);

/**
 * Remesh `mesh` to a size or a metric with MMG (roadmap 3.2.1; doc/mmg.md):
 * mmg3d for tetrahedra, mmg2d for a planar triangle mesh, mmgs for another
 * triangle surface. Cell and side regions (and a medit:ref array) come back
 * under their names; point regions when their points are required; other data
 * is dropped. `opts` and `report` may be NULL. Fails with
 * MIO_ERR_UNSUPPORTED naming MESHIOPLUSPLUS_WITH_MMG without the backend.
 * @return a new mesh the caller frees, or NULL with the error set.
 */
MIO_API mio_mesh* mio_adapt(const mio_mesh* mesh, const mio_adapt_opts* opts,
                            mio_mmg_report* report);

/** One material of mio_discretize_levelset (MMG's Set_multiMat). */
typedef struct mio_mmg_material {
    int64_t ref;          /**< the medit:ref of the cells it applies to */
    int32_t split;        /**< nonzero: cut them by the level set; zero: keep them whole */
    int32_t reserved_pad; /**< zero */
    int64_t ref_inside;   /**< the reference where the level set is below the isovalue */
    int64_t ref_outside;  /**< ... above it */
} mio_mmg_material;

/** The options of mio_discretize_levelset. */
typedef struct mio_discretize_levelset_opts {
    mio_mmg_params params;
    const char* level_set;             /**< a one-component point_data name (required) */
    double isovalue;                   /**< default 0 */
    double remove_small_components;    /**< MMG's rmc, a volume fraction; <= 0 keeps them */
    const mio_mmg_material* materials; /**< NULL: one material, cut into 3 and 2 */
    int64_t num_materials;
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_discretize_levelset_opts;

MIO_API void mio_discretize_levelset_opts_init(mio_discretize_levelset_opts* opts);

/**
 * Embed a level set's isovalue in `mesh` conformally and remesh both sides
 * with MMG (roadmap 3.2.2): mmg3d, mmg2d or mmgs by the mesh. The elements
 * carry MMG's references as cell data medit:ref (3 inside, 2 outside, or the
 * materials') and the cell regions "inside" and "outside"; the interface is
 * the side region "interface". `report` may be NULL. Fails with
 * MIO_ERR_UNSUPPORTED naming MESHIOPLUSPLUS_WITH_MMG without the backend.
 */
MIO_API mio_mesh* mio_discretize_levelset(const mio_mesh* mesh,
                                          const mio_discretize_levelset_opts* opts,
                                          mio_mmg_report* report);

/** The options of mio_mesh_domain. */
typedef struct mio_mesh_domain_opts {
    mio_mmg_params params;
    double hsiz;      /**< > 0: a constant target edge size */
    const char* size; /**< a one-component point_data name, the size at the boundary (NULL: none) */
    const double* holes; /**< x, y of one point inside each hole */
    int64_t num_holes;   /**< points (holes has 2 * num_holes values) */
    int64_t reserved[4]; /**< must be zero; room for additive growth */
} mio_mesh_domain_opts;

MIO_API void mio_mesh_domain_opts_init(mio_mesh_domain_opts* opts);

/**
 * Triangulate the planar domain bounded by the line cells of `boundary` with
 * MMG (MMG2D_mmg2dmesh, roadmap 3.2.3). Each enclosed region is a cell region
 * "subdomain:<k>"; the holes' regions are left out. `report`,
 * `num_subdomains` and `num_holes` may be NULL.
 */
MIO_API mio_mesh* mio_mesh_domain(const mio_mesh* boundary, const mio_mesh_domain_opts* opts,
                                  mio_mmg_report* report, int64_t* num_subdomains,
                                  int64_t* num_holes);

/** The options of mio_move. */
typedef struct mio_move_opts {
    mio_mmg_params params;
    const char* displacement;  /**< a point_data vector name, dim components (required) */
    const char* const* moving; /**< the cell or side regions whose boundary moves */
    int64_t num_moving;
    int32_t lagrangian;   /**< MMG's lag: 0 moves only, 1 (default) swaps, 2 also inserts */
    int32_t reserved_pad; /**< zero */
    int64_t reserved[4];  /**< must be zero; room for additive growth */
} mio_move_opts;

MIO_API void mio_move_opts_init(mio_move_opts* opts);

/**
 * Move `mesh` by the displacement of the boundary facets of the `moving`
 * regions and remesh as it deforms, with MMG's Lagrangian mode
 * (MMG3D_mmg3dmov or MMG2D_mmg2dmov, roadmap 3.2.4): MMG extends the
 * displacement inward by linear elasticity (ELAS) and keeps the rest of the
 * boundary in place. `report` may be NULL. Fails with MIO_ERR_UNSUPPORTED
 * without the backend or with an MMG built without ELAS (mio_has_mmg_elas).
 */
MIO_API mio_mesh* mio_move(const mio_mesh* mesh, const mio_move_opts* opts, mio_mmg_report* report);

/**
 * The anisotropic metric of the row-major point_data Hessian `hessian`
 * ((n, 9) or (n, 4)), for mio_adapt: M = c/error |H|, its sizes clamped to
 * [hmin, hmax], written as point_data `output` (NULL: "metric") in the
 * lower-triangle order of a Medit .sol. Needs no MMG.
 * @return a new mesh the caller frees, or NULL with the error set.
 */
MIO_API mio_mesh* mio_metric_from_hessian(const mio_mesh* mesh, const char* hessian, double error,
                                          double hmin, double hmax, const char* output);

/**
 * Options for mio_mass_properties (roadmap 9.4). Same ABI rules as above:
 * initialize through mio_mass_properties_opts_init(). Size: 56 bytes. The
 * strings are borrowed for the call only.
 */
typedef struct mio_mass_properties_opts {
    double density;            /**< density of every cell (default 1) */
    const char* density_array; /**< scalar cell_data array of per-cell densities; NULL or "" for
                                  `density` */
    const char* region;  /**< restrict the total to this cell region; NULL or "" for all cells */
    double thickness;    /**< above 0, surface cells are a shell of this thickness */
    int32_t about;       /**< 0: inertia about the centre of mass; 1: about the origin */
    int32_t reserved0;   /**< must be zero */
    int64_t reserved[2]; /**< must be zero; room for additive growth */
} mio_mass_properties_opts;

/** Initialize mass-properties options: density 1, no array or region, no shell, about the centre.
 */
MIO_API void mio_mass_properties_opts_init(mio_mass_properties_opts* opts);

/** One set of cells' mass properties (the whole selection, or one cell region).
 *  Size: 232 bytes. */
typedef struct mio_mass_entry {
    int64_t num_cells; /**< cells that took part */
    double measure;    /**< volume, or area for a shell */
    double mass;
    double centre[3];            /**< centre of mass */
    double inertia[6];           /**< xx yy zz xy yz zx, about the chosen point */
    double principal_moments[3]; /**< ascending */
    double principal_axes[9];    /**< row-major 3x3; column k belongs to moment k */
    double gyration_radii[3];
    int64_t reserved[2]; /**< zero; room for additive growth */
} mio_mass_entry;

/** Opaque mass-properties report; see mio_mass_properties. */
typedef struct mio_mass_report mio_mass_report;

/**
 * Mass, centre of mass and inertia of a body: volume cells, a closed surface,
 * or a shell when opts->thickness > 0 (operations/mass_properties.hpp).
 * @return a report the caller frees with mio_mass_report_free, or NULL with
 *         the error set (an open surface without a thickness, an unknown
 *         region or density array, a non-finite density, nothing to integrate).
 */
MIO_API mio_mass_report* mio_mass_properties(const mio_mesh* mesh,
                                             const mio_mass_properties_opts* opts);

/** "solid" or "shell", copied by the string-getter rule 5; -1 on error. */
MIO_API int64_t mio_mass_report_kind(const mio_mass_report* report, char* buf, int64_t buflen);

/** Number of entries: 1 (the total, index 0) plus one per named cell region; -1 on error. */
MIO_API int64_t mio_mass_report_count(const mio_mass_report* report);

/** Fill `out` with entry `index` (0 is the total). */
MIO_API mio_status mio_mass_report_entry(const mio_mass_report* report, int64_t index,
                                         mio_mass_entry* out);

/** The name of entry `index` ("" for the total), string-getter rule 5; -1 on error. */
MIO_API int64_t mio_mass_report_entry_name(const mio_mass_report* report, int64_t index, char* buf,
                                           int64_t buflen);

/** The report's warnings joined by '\n', string-getter rule 5; -1 on error. */
MIO_API int64_t mio_mass_report_warnings(const mio_mass_report* report, char* buf, int64_t buflen);

/** Free a report; NULL is a no-op. */
MIO_API void mio_mass_report_free(mio_mass_report* report);

/**
 * Options for mio_cast_rays (roadmap 9.3). Same ABI rules as above:
 * initialize through mio_cast_rays_opts_init(). Size: 64 bytes. The string is
 * borrowed for the call only.
 */
typedef struct mio_cast_rays_opts {
    double max_distance; /**< ignore hits farther than this; 0 for no limit */
    const char* region;  /**< restrict the surface to this cell region; NULL or "" for all */
    int64_t all_hits;    /**< non-zero: every crossing (used by mio_cast_rays_all) */
    int64_t reserved[5]; /**< must be zero; room for additive growth */
} mio_cast_rays_opts;

/** Initialize ray-casting options: no distance limit, every surface cell. */
MIO_API void mio_cast_rays_opts_init(mio_cast_rays_opts* opts);

/**
 * The nearest surface hit of `num_rays` rays (operations/cast_rays.hpp).
 * `origins` holds three doubles per ray; `directions` holds `num_directions`
 * triples, which must be 1 (one direction for every ray) or `num_rays`; a
 * direction need not be a unit vector. Every output pointer is optional (NULL
 * skips it) and, when given, holds: `hit` num_rays values (1 or 0), `distance`
 * num_rays (NaN on a miss), `point` and `normal` 3 * num_rays (NaN on a miss;
 * the normal is the unit triangle normal on its winding side), `cell`
 * num_rays (the global input cell hit, -1 on a miss) and `num_hits` one value.
 * The surface is the mesh's triangle, quad and polygon cells; a hit needs t > 0.
 * @return MIO_OK, or MIO_ERR_INVALID_ARG with the error set (a zero or
 *         non-finite direction, a volume mesh, an unknown region, no surface).
 */
MIO_API mio_status mio_cast_rays(const mio_mesh* mesh, const double* origins, int64_t num_rays,
                                 const double* directions, int64_t num_directions,
                                 const mio_cast_rays_opts* opts, int32_t* hit, double* distance,
                                 double* point, double* normal, int64_t* cell, int64_t* num_hits);

/** Opaque all-hits ray-casting result in CSR layout (roadmap 9.3.1). */
typedef struct mio_cast_rays_result mio_cast_rays_result;

/** Cast rays and return every crossing along each ray in CSR layout. */
MIO_API mio_cast_rays_result* mio_cast_rays_all(const mio_mesh* mesh, const double* origins,
                                                int64_t num_rays, const double* directions,
                                                int64_t num_directions,
                                                const mio_cast_rays_opts* opts);
MIO_API int64_t mio_cast_rays_result_num_rays(const mio_cast_rays_result* res);
MIO_API int64_t mio_cast_rays_result_num_hits(const mio_cast_rays_result* res);
MIO_API const int64_t* mio_cast_rays_result_ray_offset(const mio_cast_rays_result* res);
MIO_API const double* mio_cast_rays_result_distance(const mio_cast_rays_result* res);
MIO_API const double* mio_cast_rays_result_point(const mio_cast_rays_result* res);
MIO_API const double* mio_cast_rays_result_normal(const mio_cast_rays_result* res);
MIO_API const int64_t* mio_cast_rays_result_cell(const mio_cast_rays_result* res);
MIO_API void mio_cast_rays_result_free(mio_cast_rays_result* res);

/**
 * A reusable surface query handle (roadmap 9.3.2; operations/surface_query.hpp):
 * the triangle soup of `mesh`'s triangle, quad and polygon cells (or of cell
 * region `region`, NULL or "" for all) and its hierarchies, built once and
 * queried many times. The handle copies the surface; `mesh` may change or be
 * freed afterwards. Queries are read-only and may run on several threads.
 * @return a handle (free with mio_surface_query_free), or NULL on failure (an
 *         unknown region, a mesh with no surface cell).
 */
typedef struct mio_surface_query mio_surface_query;
MIO_API mio_surface_query* mio_surface_query_create(const mio_mesh* mesh, const char* region);
MIO_API void mio_surface_query_free(mio_surface_query* query);
/** The surface's triangles (quads and polygons fanned), or -1 on error. */
MIO_API int64_t mio_surface_query_num_triangles(const mio_surface_query* query);
/** mio_cast_rays against the handle's surface; the same outputs, bit-identical. */
MIO_API mio_status mio_surface_query_cast_rays(const mio_surface_query* query,
                                               const double* origins, int64_t num_rays,
                                               const double* directions, int64_t num_directions,
                                               double max_distance, int32_t* hit, double* distance,
                                               double* point, double* normal, int64_t* cell,
                                               int64_t* num_hits);
/**
 * The nearest surface point of each of `num_points` points (three doubles
 * each). Every output is optional: `point` 3 * num_points, `distance`
 * num_points (unsigned), `cell` num_points (the global input cell).
 */
MIO_API mio_status mio_surface_query_closest_points(const mio_surface_query* query,
                                                    const double* points, int64_t num_points,
                                                    double* point, double* distance, int64_t* cell);

/**
 * Options for mio_locate_points (roadmap 9.3). Size: 64 bytes.
 */
typedef struct mio_locate_points_opts {
    double tolerance;    /**< a barycentric weight at least -tolerance counts as inside */
    int64_t reserved[7]; /**< must be zero; room for additive growth */
} mio_locate_points_opts;

/** Initialize location options: tolerance 1e-12. */
MIO_API void mio_locate_points_opts_init(mio_locate_points_opts* opts);

/**
 * The cell of `mesh` containing each of `num_points` points
 * (operations/locate_points.hpp), searched as mio_interpolate searches it. The
 * mesh is reduced to simplices; the first containing one, in ascending order,
 * wins. `points` holds three doubles per point. Every output pointer is
 * optional and, when given, holds: `cell` num_points values (the global input
 * cell, -1 outside), `nodes` 4 * num_points (the containing simplex's point ids,
 * -1 outside or as padding), `barycentric` 4 * num_points (its weights, 0
 * outside or as padding) and `num_located` one value.
 * @return MIO_OK, or MIO_ERR_INVALID_ARG with the error set (a negative
 *         tolerance, a non-finite coordinate, no tetrahedron or triangle).
 */
MIO_API mio_status mio_locate_points(const mio_mesh* mesh, const double* points, int64_t num_points,
                                     const mio_locate_points_opts* opts, int64_t* cell,
                                     int64_t* nodes, double* barycentric, int64_t* num_located);

/**
 * Options for mio_filter_points (roadmap 9.9). Same ABI rules as above:
 * initialize through mio_filter_points_opts_init(). Size: 80 bytes. A step is
 * off at 0; at least one must be on.
 */
#define MIO_VOXEL_NEAREST 0
#define MIO_VOXEL_AVERAGE 1

typedef struct mio_filter_points_opts {
    int64_t statistical_k; /**< statistical outlier removal: neighbours per mean distance */
    double std_ratio;      /**< ... standard deviations above the mean (default 1) */
    double radius;         /**< radius outlier removal: the search radius */
    int64_t min_neighbors; /**< ... other points needed within `radius` (default 4) */
    double voxel_size;     /**< voxel thinning: the cube side */
    double min_distance;   /**< Poisson-disk thinning: minimum distance between kept points */
    int64_t voxel_mode;    /**< MIO_VOXEL_NEAREST (0) or MIO_VOXEL_AVERAGE (1) */
    int64_t reserved[3];   /**< must be zero; room for additive growth */
} mio_filter_points_opts;

/** Initialize point-filter options: every step off, std_ratio 1, min_neighbors 4. */
MIO_API void mio_filter_points_opts_init(mio_filter_points_opts* opts);

/**
 * Remove outliers from, and thin, a point cloud (operations/filter_points.hpp):
 * statistical outlier removal, radius outlier removal, voxel thinning and
 * Poisson-disk thinning, in that order. The result is a point cloud: the
 * surviving points with every per-point array gathered, one `vertex` block,
 * Point regions following, cells and cell/side regions dropped.
 * @param point_map optional; room for the input mesh's point count int64 values;
 *        the first `mio_mesh_num_points(result)` receive each output point's input
 *        point (0-based).
 * @param num_removed optional; four int64 values: removed by the statistical,
 *        radius, voxel and Poisson-disk steps.
 * @return a new mesh the caller frees, or NULL with the error set (a negative or
 *         non-finite parameter, no step enabled, a non-finite coordinate, a
 *         voxel size too small for the extent).
 */
MIO_API mio_mesh* mio_filter_points(const mio_mesh* mesh, const mio_filter_points_opts* opts,
                                    int64_t* point_map, int64_t* num_removed);

/** The warnings of the calling thread's last mio_filter_points, joined by '\n'
 *  (string-getter rule 5); -1 on error. */
MIO_API int64_t mio_filter_points_warnings(char* buf, int64_t buflen);

#define MIO_SUBSAMPLE_FARTHEST 0
#define MIO_SUBSAMPLE_GRID 1
#define MIO_SUBSAMPLE_RANDOM 2

/** Options for mio_subsample_points (roadmap 9.9.2). Size: 120 bytes. */
typedef struct mio_subsample_points_opts {
    int64_t count;       /**< number of points to select (>= 1) */
    int32_t method;      /**< MIO_SUBSAMPLE_FARTHEST / GRID / RANDOM */
    int32_t has_bounds;  /**< non-zero to filter candidates to `bounds` */
    int64_t seed;        /**< RNG seed for RANDOM or start < 0 */
    int64_t start;       /**< starting point index (0-based), or -1 for seeded draw */
    double bounds[6];    /**< [xlo, ylo, zlo, xhi, yhi, zhi] when has_bounds != 0 */
    int64_t max_cells;   /**< lattice ceiling for GRID (default 16000000) */
    int64_t record_ids;  /**< non-zero to attach budget:original_point_id */
    int64_t reserved[3]; /**< must be zero; room for additive growth */
} mio_subsample_points_opts;

MIO_API void mio_subsample_points_opts_init(mio_subsample_points_opts* opts);
MIO_API mio_mesh* mio_subsample_points(const mio_mesh* mesh, const mio_subsample_points_opts* opts,
                                       int64_t* point_map);
MIO_API int64_t mio_subsample_points_warnings(char* buf, int64_t buflen);

/* ------------------------------------------------------------------------
 * Smooth subdivision surfaces, physical units, CRS metadata and surface
 * booleans (roadmap 9.1, 9.2, 9.10). See doc/subdivide_surface.md,
 * doc/units.md and doc/mesh_boolean.md.
 * ------------------------------------------------------------------------ */

#define MIO_SUBDIVIDE_LOOP 0
#define MIO_SUBDIVIDE_CATMULL_CLARK 1

/** Options for mio_subdivide_surface (roadmap 9.2). Size: 64 bytes. */
typedef struct mio_subdivide_surface_opts {
    int32_t scheme;                 /**< MIO_SUBDIVIDE_LOOP or MIO_SUBDIVIDE_CATMULL_CLARK */
    int32_t levels;                 /**< subdivision levels (>= 0; 0 returns a copy) */
    double crease_angle;            /**< dihedral crease threshold in degrees (<= 0 disables) */
    int32_t preserve_boundary;      /**< nonzero applies the boundary crease rules */
    int32_t interpolate_point_data; /**< nonzero interpolates float point_data */
    int32_t record_parent_ids;      /**< nonzero attaches subdivide:parent_cell */
    int32_t reserved_pad;           /**< must be zero */
    int64_t reserved[4];            /**< must be zero; room for additive growth */
} mio_subdivide_surface_opts;

/** Defaults: Loop, one level, 60 degree creases, boundary preserved, data interpolated. */
MIO_API void mio_subdivide_surface_opts_init(mio_subdivide_surface_opts* opts);
/**
 * Loop or Catmull-Clark subdivision of a surface with Hoppe crease and boundary
 * rules. Either count may be NULL.
 * @return the subdivided mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_subdivide_surface(const mio_mesh* mesh,
                                        const mio_subdivide_surface_opts* opts,
                                        int64_t* num_crease_edges, int64_t* num_boundary_edges);
/** The last mio_subdivide_surface call's warnings on this thread, '\n'-separated
 *  (string-getter rule 5); -1 on error. */
MIO_API int64_t mio_subdivide_surface_warnings(char* buf, int64_t buflen);

/**
 * Declare the physical unit of the point or cell data array `array`
 * (`field_data["meshio:unit:<array>"]`, roadmap 9.10.1) from a unit name
 * ("m", "mm", "Pa", "MPa", "N", "kg/m^3", "m/s", "K", ...).
 */
MIO_API mio_status mio_set_field_unit(mio_mesh* mesh, const char* array, const char* unit);
/**
 * The declared unit of `array` as `[scale_to_SI, m, kg, s, K, A, mol, cd]` in
 * `out8`: 1 when declared, 0 when not (out8 untouched), -1 on error.
 */
MIO_API int mio_field_unit(const mio_mesh* mesh, const char* array, double* out8);
/**
 * Convert every declared field and the points to the consistent unit system
 * `system` ("SI", "mm-t-s", "mm-kg-ms", "cm-g-s", "mm-g-ms"). Nonzero `strict`
 * fails on an undeclared point/cell data array; zero leaves it with a warning.
 * @return the converted mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_convert_units(const mio_mesh* mesh, const char* system, int strict,
                                    int64_t* num_arrays_converted);
/** The last mio_convert_units call's warnings on this thread (string-getter rule 5). */
MIO_API int64_t mio_convert_units_warnings(char* buf, int64_t buflen);

/** The CRS the mesh records (`field_data["meshio:crs"]`), "" when none
 *  (string-getter rule 5); -1 on error. */
MIO_API int64_t mio_mesh_crs(const mio_mesh* mesh, char* buf, int64_t buflen);
/** Record `crs` (`"EPSG:<code>"` or WKT2) as the mesh's CRS; "" clears it. */
MIO_API mio_status mio_set_mesh_crs(mio_mesh* mesh, const char* crs);

#define MIO_BOOLEAN_UNION 0
#define MIO_BOOLEAN_DIFFERENCE 1
#define MIO_BOOLEAN_INTERSECTION 2

/**
 * A watertight surface boolean of two closed, oriented triangle meshes through
 * the registered boolean provider (Manifold, -DMESHIOPLUSPLUS_WITH_MANIFOLD=ON;
 * roadmap 9.1). `backend` NULL or "" takes the registered provider; another
 * name must match it. Fails with MIO_ERR_UNSUPPORTED when none is registered.
 * @return the result surface (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_mesh_boolean(const mio_mesh* a, const mio_mesh* b, int op,
                                   const char* backend, int64_t* num_triangles);
/** 1 when a surface boolean provider is registered, else 0. */
MIO_API int mio_has_boolean_provider(void);

/* ------------------------------------------------------------------------
 * Discrete operators, streamlines, transfer operators, spectral descriptors,
 * FVM quality, denoising, skeleton, geodesic paths, FFD/RBF, high-order
 * (roadmap 9.11-9.15, 15.2.2, 15.3, 15.4.1, 15.5.2, 15.6).
 * ------------------------------------------------------------------------ */

/** Owned compressed-row sparse matrix returned by mio_mesh_operator / mio_transfer_operator. */
typedef struct mio_sparse_operator mio_sparse_operator;

MIO_API void mio_sparse_operator_free(mio_sparse_operator* op);
MIO_API int64_t mio_sparse_operator_rows(const mio_sparse_operator* op);
MIO_API int64_t mio_sparse_operator_cols(const mio_sparse_operator* op);
MIO_API int64_t mio_sparse_operator_nnz(const mio_sparse_operator* op);
MIO_API int64_t mio_sparse_operator_num_degenerate(const mio_sparse_operator* op);
MIO_API const int64_t* mio_sparse_operator_indptr(const mio_sparse_operator* op, int64_t* count);
MIO_API const int64_t* mio_sparse_operator_indices(const mio_sparse_operator* op, int64_t* count);
MIO_API const double* mio_sparse_operator_values(const mio_sparse_operator* op, int64_t* count);

/** P1 finite-element operator kind for mio_mesh_operator. */
typedef enum mio_mesh_operator_kind {
    MIO_OPERATOR_LAPLACIAN = 0,
    MIO_OPERATOR_MASS_LUMPED = 1,
    MIO_OPERATOR_MASS_CONSISTENT = 2,
    MIO_OPERATOR_GRADIENT = 3
} mio_mesh_operator_kind;

/** Assemble a P1 finite-element operator on triangles or tetrahedra (roadmap 15.2.2). */
MIO_API mio_sparse_operator* mio_mesh_operator(const mio_mesh* mesh, int32_t kind);

/** Options for mio_mesh_operator_ex (roadmap 17.1). Size: 32 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_mesh_operator_opts {
    int32_t kind;               /**< a mio_mesh_operator_kind */
    int32_t intrinsic_delaunay; /**< nonzero assembles on the intrinsic Delaunay triangulation */
    int64_t reserved[3];        /**< must be zero; room for additive growth */
} mio_mesh_operator_opts;

/** Initialize mesh-operator options: the Laplacian of the input triangles. */
MIO_API void mio_mesh_operator_opts_init(mio_mesh_operator_opts* opts);

/**
 * mio_mesh_operator with options. `intrinsic_delaunay` is for a triangle
 * surface: tetrahedra and MIO_OPERATOR_GRADIENT are refused with it. `opts`
 * NULL uses the defaults.
 */
MIO_API mio_sparse_operator* mio_mesh_operator_ex(const mio_mesh* mesh,
                                                  const mio_mesh_operator_opts* opts);

/** Options for mio_intrinsic_delaunay (roadmap 17.1). Size: 32 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_intrinsic_delaunay_opts {
    int64_t max_flips;   /**< the flip cap; 0 picks one (default) */
    int64_t reserved[3]; /**< must be zero; room for additive growth */
} mio_intrinsic_delaunay_opts;

/** Report for mio_intrinsic_delaunay. Size: 112 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_intrinsic_delaunay_report {
    int64_t num_flips;              /**< edges flipped */
    int64_t num_interior_edges;     /**< edges between two triangles */
    int64_t num_boundary_edges;     /**< edges of one triangle, never flipped */
    int64_t num_fixed_edges;        /**< non-manifold or unorientable edges, never flipped */
    int64_t num_negative_before;    /**< interior edges with a negative weight in the input */
    int64_t num_negative_after;     /**< the same afterwards: 0 unless the cap was hit */
    int64_t num_degenerate;         /**< zero-area triangles left out */
    double min_cotan_weight_before; /**< the least interior weight in the input */
    double min_cotan_weight_after;  /**< the least interior weight afterwards */
    int32_t converged;              /**< zero when max_flips stopped the flips */
    int32_t reserved_pad;           /**< zero */
    int64_t reserved[4];            /**< zero; room for additive growth */
} mio_intrinsic_delaunay_report;

/** Initialize intrinsic-Delaunay options: an automatic flip cap. */
MIO_API void mio_intrinsic_delaunay_opts_init(mio_intrinsic_delaunay_opts* opts);

/**
 * The cotangent Laplacian and the lumped mass of a triangle surface over its
 * intrinsic Delaunay triangulation: edges are flipped in the metric of their
 * lengths alone, so every interior edge gets a non-negative weight and no point
 * moves. See doc/intrinsic_delaunay.md.
 *
 * @param opts NULL uses the defaults.
 * @param laplacian receives the Laplacian (free with mio_sparse_operator_free);
 *        may be NULL.
 * @param mass receives the diagonal mass, likewise; may be NULL.
 * @param report may be NULL.
 */
MIO_API mio_status mio_intrinsic_delaunay(const mio_mesh* mesh,
                                          const mio_intrinsic_delaunay_opts* opts,
                                          mio_sparse_operator** laplacian,
                                          mio_sparse_operator** mass,
                                          mio_intrinsic_delaunay_report* report);

/** Options for mio_smooth_field (roadmap 15.2.2). Size: 64 bytes. */
typedef struct mio_smooth_field_opts {
    const char* array;
    const char* output;
    double length;
    double tolerance;
    int64_t max_iterations;
    int64_t reserved[3];
} mio_smooth_field_opts;

/** Report for mio_smooth_field. Size: 48 bytes. */
typedef struct mio_smooth_field_report {
    int64_t num_degenerate;
    int64_t iterations;
    int32_t converged;
    int32_t reserved0;
    int64_t reserved[3];
} mio_smooth_field_report;

MIO_API void mio_smooth_field_opts_init(mio_smooth_field_opts* opts);
MIO_API mio_mesh* mio_smooth_field(const mio_mesh* mesh, const mio_smooth_field_opts* opts,
                                   mio_smooth_field_report* report);

/** Options for mio_streamlines (roadmap 15.4.1). Size: 112 bytes. */
typedef struct mio_streamlines_opts {
    const char* array;
    int64_t seeds;
    const double* seed_points;
    int64_t num_seed_points;
    int32_t direction;
    int32_t integrator;
    double step;
    double max_length;
    int64_t max_steps;
    double terminal_speed;
    double tolerance;
    int64_t reserved[4];
} mio_streamlines_opts;

/** Owned report handle for mio_streamlines (free with mio_streamlines_report_free). */
typedef struct mio_streamlines_report mio_streamlines_report;

MIO_API void mio_streamlines_opts_init(mio_streamlines_opts* opts);
MIO_API mio_mesh* mio_streamlines(const mio_mesh* mesh, const mio_streamlines_opts* opts,
                                  mio_streamlines_report** report);
MIO_API void mio_streamlines_report_free(mio_streamlines_report* report);
MIO_API int64_t mio_streamlines_report_num_lines(const mio_streamlines_report* report);
MIO_API int64_t mio_streamlines_report_num_seeds_outside(const mio_streamlines_report* report);
MIO_API int32_t mio_streamlines_report_dim(const mio_streamlines_report* report);
MIO_API const int64_t* mio_streamlines_report_seed_ids(const mio_streamlines_report* report,
                                                       int64_t* count);
MIO_API const int32_t* mio_streamlines_report_end_backward(const mio_streamlines_report* report,
                                                           int64_t* count);
MIO_API const int32_t* mio_streamlines_report_end_forward(const mio_streamlines_report* report,
                                                          int64_t* count);

/** Options for mio_transfer_operator (roadmap 15.5.2). Size: 48 bytes. */
typedef struct mio_transfer_operator_opts {
    int32_t mode;
    int32_t transpose;
    double tolerance;
    int32_t fallback_nearest;
    int32_t reserved0;
    int64_t reserved[3];
} mio_transfer_operator_opts;

MIO_API void mio_transfer_operator_opts_init(mio_transfer_operator_opts* opts);
MIO_API mio_sparse_operator* mio_transfer_operator(const mio_mesh* coarse, const mio_mesh* fine,
                                                   const mio_transfer_operator_opts* opts);

/** Options for mio_spectral_descriptors (roadmap 15.6). Size: 96 bytes. */
typedef struct mio_spectral_descriptors_opts {
    int32_t kind;
    int32_t scale_invariant;
    int64_t num_modes;
    int64_t num_scales;
    int32_t reuse_eigenmodes;
    int32_t intrinsic_delaunay; /**< nonzero as in mio_eigenmode_opts; never reuses modes */
    double wks_variance;
    double tolerance;
    int64_t max_iterations;
    const char* output;
    int64_t reserved[4];
} mio_spectral_descriptors_opts;

MIO_API void mio_spectral_descriptors_opts_init(mio_spectral_descriptors_opts* opts);
MIO_API mio_mesh* mio_spectral_descriptors(const mio_mesh* mesh,
                                           const mio_spectral_descriptors_opts* opts,
                                           int64_t* num_modes_used, int32_t* reused_eigenmodes);

/** Attach FVM interior face-pair quality arrays to a 3-D volume mesh (roadmap 9.11). */
MIO_API mio_mesh* mio_attach_fvm_quality(const mio_mesh* mesh);

/** Options for mio_denoise_surface (roadmap 9.12). Size: 88 bytes. */
typedef struct mio_denoise_surface_opts {
    int32_t method;
    int32_t fix_boundary;
    int64_t normal_iterations;
    int64_t vertex_iterations;
    double sigma_spatial;
    double sigma_normal;
    int32_t guard_foldover;
    int32_t reserved0;
    const char* region;
    int64_t reserved[4];
} mio_denoise_surface_opts;

MIO_API void mio_denoise_surface_opts_init(mio_denoise_surface_opts* opts);
MIO_API mio_mesh* mio_denoise_surface(const mio_mesh* mesh, const mio_denoise_surface_opts* opts,
                                      int64_t* num_nodes_moved, double* max_displacement);

/** Options for mio_extract_skeleton (roadmap 9.13). Size: 80 bytes. */
typedef struct mio_skeleton_opts {
    int64_t max_iterations;
    double contraction_weight;
    double attraction_weight;
    double volume_tolerance;
    double merge_tolerance;
    int32_t recenter;
    int32_t reserved0;
    int64_t reserved[4];
} mio_skeleton_opts;

MIO_API void mio_skeleton_opts_init(mio_skeleton_opts* opts);
MIO_API mio_mesh* mio_extract_skeleton(const mio_mesh* mesh, const mio_skeleton_opts* opts,
                                       int64_t* num_nodes, int64_t* num_segments);

/** Options for mio_shortest_path (roadmap 9.14.1). Size: 112 bytes. */
typedef struct mio_shortest_path_opts {
    int64_t source;
    int64_t target;
    int32_t has_source_point;
    int32_t has_target_point;
    double source_point[3];
    double target_point[3];
    int32_t method;
    int32_t reserved0;
    double time_factor;
    int64_t reserved[3];
} mio_shortest_path_opts;

MIO_API void mio_shortest_path_opts_init(mio_shortest_path_opts* opts);
MIO_API mio_mesh* mio_shortest_path(const mio_mesh* mesh, const mio_shortest_path_opts* opts,
                                    double* total_length, int32_t* reached);

/** Multi-source geodesic Voronoi partitioning (roadmap 9.14.2). */
MIO_API mio_mesh* mio_geodesic_voronoi(const mio_mesh* mesh, const int64_t* sources,
                                       int64_t num_sources, const double* seed_points,
                                       int64_t num_seed_points, int32_t attach_cell_labels,
                                       int64_t* num_unreached, double* max_distance);

/** Options for mio_deform_ffd (roadmap 9.15.1). Size: 144 bytes. */
typedef struct mio_deform_ffd_opts {
    int64_t grid_dims[3];
    int64_t degrees[3];
    const double* displacements;
    int64_t num_displacements;
    int32_t has_bounds;
    int32_t reserved0;
    double box_min[3];
    double box_max[3];
    const char* region;
    int64_t reserved[2];
} mio_deform_ffd_opts;

MIO_API void mio_deform_ffd_opts_init(mio_deform_ffd_opts* opts);
MIO_API mio_mesh* mio_deform_ffd(const mio_mesh* mesh, const mio_deform_ffd_opts* opts,
                                 int64_t* num_inverted, double* max_displacement);

/** Options for mio_deform_rbf (roadmap 9.15.2). Size: 88 bytes. */
typedef struct mio_deform_rbf_opts {
    const double* control_points;
    const double* displacements;
    int64_t num_control_points;
    int32_t kernel;
    int32_t polynomial;
    double radius;
    double regularization;
    const char* region;
    int64_t reserved[4];
} mio_deform_rbf_opts;

MIO_API void mio_deform_rbf_opts_init(mio_deform_rbf_opts* opts);
MIO_API mio_mesh* mio_deform_rbf(const mio_mesh* mesh, const mio_deform_rbf_opts* opts,
                                 int64_t* num_inverted, double* max_displacement);

/**
 * Options for mio_deform_arap. Initialize through mio_deform_arap_opts_init().
 * Size: 112 bytes. Every pointer is borrowed for the call.
 */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_deform_arap_opts {
    const char* fixed_region;       /**< a Point or Cell region that stays, or NULL */
    const int64_t* fixed_points;    /**< points that stay, or NULL */
    int64_t num_fixed;              /**< entries of `fixed_points` */
    const int64_t* handle_points;   /**< the points to move, or NULL */
    const double* handle_positions; /**< where to: x, y, z of each */
    int64_t num_handles;            /**< entries of `handle_points` */
    const char* handle_array;       /**< point data of displacements, NaN rows free, or NULL */
    int64_t max_iterations;         /**< local and global steps at most (default 25) */
    double tolerance;               /**< the last step's move over the diagonal (1e-5) */
    int32_t spokes_and_rims;        /**< triangles: nonzero for the consistent energy (default) */
    int32_t reserved_pad;           /**< must be zero */
    int64_t reserved[4];            /**< must be zero; room for additive growth */
} mio_deform_arap_opts;

/** Initialize deform_arap options: 25 steps, tolerance 1e-5, spokes and rims. */
MIO_API void mio_deform_arap_opts_init(mio_deform_arap_opts* opts);

/** What mio_deform_arap did. Size: 104 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_deform_arap_report {
    int64_t num_nodes_moved; /**< points that moved */
    double max_displacement; /**< the farthest any did */
    int64_t num_inverted;    /**< volume cells with a negative volume afterwards */
    int64_t num_handles;     /**< points put where asked */
    int64_t num_fixed;       /**< points held */
    int64_t num_free;        /**< points solved for */
    int64_t iterations;      /**< steps taken */
    int32_t converged;       /**< 1 when the last step was within the tolerance */
    int32_t reserved_pad;    /**< zero */
    double energy;           /**< mean squared distance of the gradient from a rotation */
    int64_t reserved[4];     /**< zero; room for additive growth */
} mio_deform_arap_report;

/**
 * As-rigid-as-possible deformation (Sorkine and Alexa 2007; Chao et al. 2010):
 * the handles go where asked, the fixed points stay, and the rest follows by
 * turning rather than by shearing. See doc/deform_arap.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_deform_arap(const mio_mesh* mesh, const mio_deform_arap_opts* opts,
                                  mio_deform_arap_report* report);

/** Options for mio_deform_cage. Size: 32 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_deform_cage_opts {
    int32_t coordinates;  /**< 0 mean value (default), 1 Green */
    int32_t reserved_pad; /**< must be zero */
    int64_t reserved[3];  /**< must be zero; room for additive growth */
} mio_deform_cage_opts;

/** Initialize deform_cage options: mean value coordinates. */
MIO_API void mio_deform_cage_opts_init(mio_deform_cage_opts* opts);

/** What mio_deform_cage did. Size: 64 bytes. */
// NOLINTNEXTLINE(modernize-use-using): a C header
typedef struct mio_deform_cage_report {
    int64_t num_nodes_moved; /**< points that moved */
    double max_displacement; /**< the farthest any did */
    int64_t num_inverted;    /**< volume cells with a negative volume afterwards */
    int64_t num_outside;     /**< points outside the cage */
    int64_t reserved[4];     /**< zero; room for additive growth */
} mio_deform_cage_report;

/**
 * Carry a mesh of any kind along from a closed triangle cage to its deformed
 * twin, by mean value coordinates (Ju et al. 2005) or Green coordinates (Lipman
 * et al. 2008; inside the cage only). `opts` NULL uses the defaults; `report`
 * may be NULL. See doc/deform_cage.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_deform_cage(const mio_mesh* mesh, const mio_mesh* cage,
                                  const mio_mesh* cage_deformed, const mio_deform_cage_opts* opts,
                                  mio_deform_cage_report* report);

/** Convert between Lagrange and Bezier cells (roadmap 15.3.2). */
MIO_API mio_mesh* mio_change_basis(const mio_mesh* mesh, int32_t target, int32_t transform_fields,
                                   int64_t* num_converted);

/** Options for mio_critical_points (roadmap 15.3.3). Size: 72 bytes. */
typedef struct mio_critical_points_opts {
    const char* array;
    double tolerance;
    int64_t max_iterations;
    double merge_tolerance;
    int64_t seed_subdivisions;
    int64_t reserved[4];
} mio_critical_points_opts;

MIO_API void mio_critical_points_opts_init(mio_critical_points_opts* opts);
MIO_API mio_mesh* mio_critical_points(const mio_mesh* mesh, const mio_critical_points_opts* opts,
                                      int64_t* num_minima, int64_t* num_maxima,
                                      int64_t* num_saddles);

/* --------------------------------------------------------------------------
 * Math on meshes (roadmap 15)
 *
 * Every string option may be NULL for its default. Every report may be NULL.
 * -------------------------------------------------------------------------- */

// NOLINTBEGIN(modernize-use-using): a C header
/** Options for mio_error_metric. Initialize through mio_error_metric_opts_init(). */
typedef struct mio_error_metric_opts {
    const char* array;      /**< the one-component point field */
    double target_vertices; /**< the vertex count to aim at */
    double norm;         /**< the L^p norm of the error (at least 1); 0 is infinity (default 2) */
    double hmin;         /**< the smallest size asked; 0 open */
    double hmax;         /**< the largest; 0 is the mesh's diagonal */
    double gradation;    /**< the largest growth per unit length (> 1); 0 skips */
    const char* output;  /**< the metric's point-data name (default "metric") */
    int32_t overwrite;   /**< nonzero: replace an existing array of that name */
    int32_t pad;         /**< must be zero */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_error_metric_opts;

/** What mio_error_metric found. */
typedef struct mio_error_metric_report {
    double complexity;       /**< integral of sqrt(det M), about the vertices a mesher makes */
    double max_anisotropy;   /**< the greatest ratio of two sizes at one point */
    int64_t num_graded;      /**< points the gradation changed */
    int64_t num_unrecovered; /**< points without a recovered Hessian */
    int64_t reserved[6];     /**< must be zero; room for additive growth */
} mio_error_metric_report;

/** Initialize the options to their defaults. */
MIO_API void mio_error_metric_opts_init(mio_error_metric_opts* opts);

/**
 * Recover the Hessian of a point field patch by patch and turn it into the
 * anisotropic metric that spends `target_vertices` where the interpolation
 * error is, ready for `adapt`. See doc/error_metric.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_error_metric(const mio_mesh* mesh, const mio_error_metric_opts* opts,
                                   mio_error_metric_report* report);

/** Options for mio_vortex_criteria. Initialize through mio_vortex_criteria_opts_init(). */
typedef struct mio_vortex_criteria_opts {
    const char* velocity;        /**< the 2- or 3-component point field */
    const char* const* criteria; /**< of q, lambda2, delta, enstrophy, helicity, wall_shear, all;
                                    none is every one but wall_shear */
    int64_t num_criteria;        /**< entries of `criteria` */
    const char* method;          /**< "green-gauss" or "least-squares" (default "green-gauss") */
    const char* location;        /**< where the criteria go: "cell" or "point" (default "cell") */
    double viscosity;            /**< the dynamic viscosity of the wall shear (default 1) */
    const char* const*
        wall_regions;         /**< the side regions that are walls; none is every outer facet */
    int64_t num_wall_regions; /**< entries of `wall_regions` */
    int32_t wall_facets;      /**< nonzero: also return the walls as cells, with their own stress */
    int32_t overwrite;        /**< nonzero: replace existing vortex:* arrays */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_vortex_criteria_opts;

/** What mio_vortex_criteria found. */
typedef struct mio_vortex_criteria_report {
    int64_t num_skipped;      /**< cells without a gradient (NaN) */
    int64_t num_fallback;     /**< cells where least squares fell back */
    int64_t num_wall_facets;  /**< wall facets with a stress */
    int64_t num_wall_skipped; /**< wall facets without one */
    double wall_area;         /**< the area of the wall facets */
    double wall_force[3];     /**< the integral of the wall shear stress */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_vortex_criteria_report;

/** Initialize the options to their defaults. */
MIO_API void mio_vortex_criteria_opts_init(mio_vortex_criteria_opts* opts);

/**
 * Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall shear
 * stress of a velocity field from one gradient per cell, into `vortex:*`
 * arrays. See doc/vortex_criteria.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_vortex_criteria(const mio_mesh* mesh, const mio_vortex_criteria_opts* opts,
                                      mio_vortex_criteria_report* report);

/** Options for mio_vector_field_topology. Initialize through mio_vector_field_topology_opts_init().
 */
typedef struct mio_vector_field_topology_opts {
    const char* array;      /**< the 2- or 3-component point field */
    double tolerance;       /**< the relative residual Newton stops at (default 1e-10) */
    int64_t max_iterations; /**< Newton steps at most (default 50) */
    double merge_tolerance; /**< zeroes closer than this share of the diagonal are one (default
                               1e-6) */
    double
        center_tolerance; /**< the growth of a center, as a share of its rotation (default 0.01) */
    double
        offset; /**< where lines start off a saddle, as a share of the diagonal (default 0.001) */
    double max_length;    /**< the longest line, in diagonals (default 2) */
    int64_t max_steps;    /**< steps per line; 0 is 20000 */
    int32_t separatrices; /**< nonzero: trace the separatrices of the saddles (default 1) */
    int32_t pad;          /**< must be zero */
    int64_t reserved[6];  /**< must be zero; room for additive growth */
} mio_vector_field_topology_opts;

/** What mio_vector_field_topology found. */
typedef struct mio_vector_field_topology_report {
    int64_t num_attracting_nodes; /**< attracting nodes */
    int64_t num_repelling_nodes;  /**< repelling nodes */
    int64_t num_attracting_foci;  /**< attracting foci */
    int64_t num_repelling_foci;   /**< repelling foci */
    int64_t num_saddles;          /**< saddles */
    int64_t num_centers;          /**< centers */
    int64_t num_degenerate;       /**< points with a zero eigenvalue */
    int64_t num_separatrices;     /**< lines traced */
    int64_t num_connected;        /**< lines that end in another critical point */
    int64_t num_skipped;          /**< cells of a type that cannot be searched */
    int64_t reserved[6];          /**< must be zero; room for additive growth */
} mio_vector_field_topology_report;

/** Initialize the options to their defaults. */
MIO_API void mio_vector_field_topology_opts_init(mio_vector_field_topology_opts* opts);

/**
 * Find the zeroes of a vector field, classify each by the eigenvalues of its
 * Jacobian and trace the separatrices of the saddles, as a mesh of vertices and
 * lines. See doc/vector_field_topology.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_vector_field_topology(const mio_mesh* mesh,
                                            const mio_vector_field_topology_opts* opts,
                                            mio_vector_field_topology_report* report);

/** Options for mio_helmholtz_hodge. Initialize through mio_helmholtz_hodge_opts_init(). */
typedef struct mio_helmholtz_hodge_opts {
    const char* array; /**< the vector field, or an edge form */
    const char*
        location;      /**< "point", "cell", or "field" for one value per edge (default "point") */
    const char* star;  /**< "cotan", "circumcentric" or "barycentric" (default "cotan") */
    double tolerance;  /**< the relative residual iterative solves stop at (default 1e-13) */
    int32_t overwrite; /**< nonzero: replace existing output arrays */
    int32_t pad;       /**< must be zero */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_helmholtz_hodge_opts;

/** What mio_helmholtz_hodge found. */
typedef struct mio_helmholtz_hodge_report {
    double energy;          /**< the squared norm of the field */
    double energy_exact;    /**< of its gradient part */
    double energy_coexact;  /**< of its curl part */
    double energy_harmonic; /**< of the rest */
    int64_t num_edges;      /**< edges of the mesh */
    int64_t num_clamped;    /**< star entries raised to keep the star positive */
    int64_t reserved[6];    /**< must be zero; room for additive growth */
} mio_helmholtz_hodge_report;

/** Initialize the options to their defaults. */
MIO_API void mio_helmholtz_hodge_opts_init(mio_helmholtz_hodge_opts* opts);

/**
 * Split a vector field on triangles or tetrahedra into a gradient, a curl and a
 * harmonic part, orthogonal to each other, with the potential and the stream
 * function. See doc/dec_operators.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_helmholtz_hodge(const mio_mesh* mesh, const mio_helmholtz_hodge_opts* opts,
                                      mio_helmholtz_hodge_report* report);

/** Options for mio_sequence_pod. Initialize through mio_sequence_pod_opts_init(). */
typedef struct mio_sequence_pod_opts {
    const char* field;        /**< the numeric array to decompose */
    const char* location;     /**< "point" or "cell" (default "point") */
    int64_t num_modes;        /**< modes to return at most (default 10) */
    const char* method;       /**< "auto", "snapshots" or "randomized" (default "auto") */
    int64_t oversampling;     /**< extra directions of the randomized sketch (default 10) */
    int64_t power_iterations; /**< passes that refine the sketch (default 1) */
    int64_t seed;             /**< seed of the sketch */
    int64_t max_snapshots;    /**< the most steps held in memory at once (default 64) */
    int32_t subtract_mean;    /**< nonzero: decompose the fluctuation about the mean (default 1) */
    int32_t mass_weighted;    /**< nonzero: weigh by the lumped mass (default 1) */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_sequence_pod_opts;

/** What mio_sequence_pod found. */
typedef struct mio_sequence_pod_report {
    int64_t num_steps;      /**< steps of the sequence */
    int64_t num_modes;      /**< modes returned */
    int64_t num_reads;      /**< steps read, repeats included */
    double total_energy;    /**< the squared norm of all steps */
    double captured_energy; /**< the share of it the modes hold */
    int32_t randomized;     /**< whether the sketch was used */
    int32_t pad;            /**< zero */
    int64_t reserved[6];    /**< must be zero; room for additive growth */
} mio_sequence_pod_report;

/** Initialize the options to their defaults. */
MIO_API void mio_sequence_pod_opts_init(mio_sequence_pod_opts* opts);

/**
 * The mass-orthonormal modes that hold the most energy of a field over time,
 * out of core. See doc/modal_decomposition.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_sequence_pod(mio_sequence* seq, const mio_sequence_pod_opts* opts,
                                   mio_sequence_pod_report* report);

/** Options for mio_sequence_dmd. Initialize through mio_sequence_dmd_opts_init(). */
typedef struct mio_sequence_dmd_opts {
    const char* field;    /**< the numeric array to decompose */
    const char* location; /**< "point" or "cell" (default "point") */
    int64_t rank;         /**< the rank of the linear map; 0 is every direction above `tolerance` */
    double tolerance;     /**< the smallest singular value kept, over the largest (default 1e-10) */
    int64_t delays;       /**< consecutive steps stacked into one state (default 1) */
    double sparsity;      /**< 0 keeps every mode, towards 1 fewer */
    double time_step;     /**< the spacing of the steps; 0 takes it from their times */
    const char* method;   /**< "auto", "snapshots" or "randomized" (default "auto") */
    int64_t oversampling; /**< extra directions of the randomized sketch (default 10) */
    int64_t power_iterations; /**< passes that refine the sketch (default 1) */
    int64_t seed;             /**< seed of the sketch */
    int64_t max_snapshots;    /**< the most steps held in memory at once (default 64) */
    int64_t max_directions;   /**< the largest subspace when `rank` is 0 (default 64) */
    int32_t subtract_mean;    /**< nonzero: fit the fluctuation about the mean */
    int32_t mass_weighted;    /**< nonzero: weigh by the lumped mass (default 1) */
    int64_t reserved[6];      /**< must be zero; room for additive growth */
} mio_sequence_dmd_opts;

/** What mio_sequence_dmd found. */
typedef struct mio_sequence_dmd_report {
    int64_t num_steps;   /**< steps of the sequence */
    int64_t rank;        /**< the rank of the linear map */
    int64_t num_modes;   /**< modes kept */
    int64_t num_reads;   /**< steps read, repeats included */
    double time_step;    /**< the spacing of the steps */
    double residual;     /**< the relative error of the reconstruction */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_sequence_dmd_report;

/** Initialize the options to their defaults. */
MIO_API void mio_sequence_dmd_opts_init(mio_sequence_dmd_opts* opts);

/**
 * The modes of a field over time that grow, decay or oscillate at one rate
 * each, with their rates, frequencies and amplitudes. See
 * doc/modal_decomposition.md.
 *
 * @return the new mesh (free with mio_mesh_free), or NULL on failure.
 */
MIO_API mio_mesh* mio_sequence_dmd(mio_sequence* seq, const mio_sequence_dmd_opts* opts,
                                   mio_sequence_dmd_report* report);

/** Options for mio_mortar_interface. Initialize through mio_mortar_interface_opts_init(). */
typedef struct mio_mortar_interface_opts {
    const char* slave_region;  /**< the slave surface's side or cell region; empty is all of it */
    const char* master_region; /**< the same for the master */
    const char* basis;         /**< "dual" or "standard" (default "dual") */
    double
        max_gap; /**< the greatest distance between the surfaces; 0 is a tenth of the mean edge */
    double normal_angle;       /**< the greatest angle between facets, in degrees (default 45) */
    int64_t order;             /**< the degree of the quadrature; 0 picks it */
    int32_t return_quadrature; /**< nonzero: also return the quadrature points */
    int32_t pad;               /**< must be zero */
    int64_t reserved[6];       /**< must be zero; room for additive growth */
} mio_mortar_interface_opts;

/** What mio_mortar_interface found. */
typedef struct mio_mortar_interface_report {
    int64_t num_slave_facets;  /**< facets of the slave surface */
    int64_t num_master_facets; /**< facets of the master surface */
    int64_t num_pairs;         /**< pairs of facets that overlap */
    int64_t num_quadrature;    /**< quadrature points on them */
    int64_t num_partial;       /**< slave facets covered less than their area */
    int64_t num_uncovered;     /**< slave points no overlap reaches */
    int64_t num_lumped;        /**< facets that fell back to lumped functions */
    double slave_area;         /**< the area of the slave surface */
    double master_area;        /**< the area of the master surface */
    double overlap_area;       /**< the area of the overlaps */
    double gap;                /**< the greatest distance found */
    double max_gap;            /**< the limit it was held to */
    int64_t reserved[6];       /**< must be zero; room for additive growth */
} mio_mortar_interface_report;

/** Initialize the options to their defaults. */
MIO_API void mio_mortar_interface_opts_init(mio_mortar_interface_opts* opts);

/**
 * The mortar matrices that carry a point field from the surface of `master` to
 * the non-matching one of `slave`: `d` (slave x master points), `m` (slave x
 * slave) and, for the dual basis, the projection `p = m^-1 d` (no entries for
 * the standard one). See doc/mortar_interface.md.
 *
 * Any of `d`, `m`, `p` may be NULL to skip it; the others receive a matrix to
 * free with mio_sparse_operator_free(). `quadrature` (NULL to skip) receives the
 * quadrature points with `return_quadrature`, else NULL; free it with
 * mio_mesh_free(). `opts` may be NULL for the defaults.
 */
MIO_API mio_status mio_mortar_interface(const mio_mesh* slave, const mio_mesh* master,
                                        const mio_mortar_interface_opts* opts,
                                        mio_sparse_operator** d, mio_sparse_operator** m,
                                        mio_sparse_operator** p, mio_mesh** quadrature,
                                        mio_mortar_interface_report* report);

/** Options for mio_dec_operators. Initialize through mio_dec_operators_opts_init(). */
typedef struct mio_dec_operators_opts {
    const char* star;    /**< "cotan" (default), "circumcentric" or "barycentric" */
    int32_t positive;    /**< nonzero: raise star entries that are not positive */
    int32_t pad;         /**< must be zero */
    int64_t reserved[6]; /**< must be zero; room for additive growth */
} mio_dec_operators_opts;

/** Initialize the options to their defaults. */
MIO_API void mio_dec_operators_opts_init(mio_dec_operators_opts* opts);

/** The exterior calculus of a mesh, returned by mio_dec_operators. */
typedef struct mio_dec mio_dec;

/**
 * The incidence matrices and Hodge stars of a mesh of triangles or tetrahedra.
 * See doc/dec_operators.md. `opts` may be NULL for the defaults.
 *
 * @return a handle (free with mio_dec_free), or NULL on failure.
 */
MIO_API mio_dec* mio_dec_operators(const mio_mesh* mesh, const mio_dec_operators_opts* opts);
MIO_API void mio_dec_free(mio_dec* dec);
/** 2 for triangles, 3 for tetrahedra; -1 on error. */
MIO_API int64_t mio_dec_dim(const mio_dec* dec);
/** Star entries `positive` raised; -1 on error. */
MIO_API int64_t mio_dec_num_clamped(const mio_dec* dec);
/** Cells without a measure; -1 on error. */
MIO_API int64_t mio_dec_num_degenerate(const mio_dec* dec);
/** The points of each edge, lower index first. `count` receives the edges;
 *  the array has twice as many values and lives as long as the handle. */
MIO_API const int64_t* mio_dec_edges(const mio_dec* dec, int64_t* count);
/** The points of each face; three values each, as mio_dec_edges. */
MIO_API const int64_t* mio_dec_faces(const mio_dec* dec, int64_t* count);
/** The exterior derivative of `degree`-forms (0, 1 or 2), a matrix of its own to
 *  free with mio_sparse_operator_free(); NULL on failure. */
MIO_API mio_sparse_operator* mio_dec_derivative(const mio_dec* dec, int32_t degree);
/** The diagonal of the Hodge star of `degree`-forms (0 to 3); lives as long as
 *  the handle. */
MIO_API const double* mio_dec_star(const mio_dec* dec, int32_t degree, int64_t* count);

// NOLINTEND(modernize-use-using)

/* --------------------------------------------------------------------------
 * Cooperative cancellation and progress reporting (roadmap 9.16)
 * -------------------------------------------------------------------------- */

/** Opaque thread-safe cancellation token. Destroy with mio_cancel_token_free(). */
typedef struct mio_cancel_token mio_cancel_token;

/** Progress callback returning non-zero to continue, 0 to cancel. */
typedef int (*mio_progress_cb)(double fraction, const char* stage, void* user_data);

MIO_API mio_cancel_token* mio_cancel_token_create(void);
MIO_API void mio_cancel_token_cancel(mio_cancel_token* token);
MIO_API void mio_cancel_token_reset(mio_cancel_token* token);
MIO_API int mio_cancel_token_is_cancelled(const mio_cancel_token* token);
MIO_API void mio_cancel_token_free(mio_cancel_token* token);

/** Install a thread-local progress callback and/or cancel token for subsequent
 *  operations on the calling thread. Either argument may be NULL; passing both
 *  NULL clears the thread-local context. */
MIO_API void mio_set_progress_callback(mio_progress_cb cb, void* user_data,
                                       mio_cancel_token* token);

/** Clear any thread-local progress callback and cancel token on the calling thread. */
MIO_API void mio_clear_progress_callback(void);

/** Options for mio_bake_texture (roadmap 2.4.8). Initialize through
 *  mio_bake_texture_opts_init(). Size: 96 bytes. */
typedef struct mio_bake_texture_opts {
    const char* array;   /**< required point_data or cell_data array name */
    int64_t width;       /**< texture width in pixels (default 512) */
    int64_t height;      /**< texture height in pixels (default 512) */
    const char* cmap;    /**< colormap name (NULL -> "viridis") */
    double vmin;         /**< lower range bound when has_vmin != 0 */
    double vmax;         /**< upper range bound when has_vmax != 0 */
    int64_t component;   /**< 0-based component, or -1 for magnitude (default -1) */
    int32_t has_vmin;    /**< non-zero to use vmin */
    int32_t has_vmax;    /**< non-zero to use vmax */
    int64_t reserved[4]; /**< zero; reserved for future options */
} mio_bake_texture_opts;

/** Report for mio_bake_texture. Size: 56 bytes. */
typedef struct mio_bake_texture_report {
    double vmin;            /**< lower range bound used */
    double vmax;            /**< upper range bound used */
    int64_t covered_pixels; /**< number of pixels covered by UV triangles */
    int64_t reserved[4];    /**< zero; reserved for future fields */
} mio_bake_texture_report;

MIO_API void mio_bake_texture_opts_init(mio_bake_texture_opts* opts);

/** Bake a point or cell field into a UV-mapped PNG texture (`field_data["texture:png"]`).
 *  @param image optional caller buffer of `width * height * 4` bytes receiving
 *         row-major `(height, width, 4)` RGBA uint8 pixels (top row first).
 *  @param report optional output report.
 *  @return a new mesh carrying `field_data["texture:png"]`, or NULL on error. */
MIO_API mio_mesh* mio_bake_texture(const mio_mesh* mesh, const mio_bake_texture_opts* opts,
                                   uint8_t* image, mio_bake_texture_report* report);

/** Warnings from the calling thread's last mio_bake_texture, joined by '\n'
 *  (string-getter rule 5); -1 on error. */
MIO_API int64_t mio_bake_texture_warnings(char* buf, int64_t buflen);

/* -----------------------------------------------------------------------------
 * An embedded Model Context Protocol server: the mesh operations as tools an AI
 * agent calls with JSON-RPC 2.0 messages. Every tool reads and writes files
 * (doc/mcp.md, "Embedding the server").
 * -------------------------------------------------------------------------- */

/** An MCP server. One thread at a time may use it; distinct servers are
 *  independent. Destroy with mio_mcp_server_free(). */
typedef struct mio_mcp_server mio_mcp_server;

/** Where a tool of the host's own puts its result (see mio_mcp_tool_fn). */
typedef struct mio_mcp_reply mio_mcp_reply;

/** What a server offers. Size: 88 bytes. */
typedef struct mio_mcp_opts {
    const char* root;         /**< directory no path may leave; NULL or "" -> no limit */
    const char* const* tools; /**< the built-in tools to offer; NULL -> all of them */
    int64_t num_tools;        /**< entries of `tools` */
    int64_t cache_bytes;      /**< meshes kept between calls; 0 none, negative (default):
                                   MESHIOPLUSPLUS_MCP_CACHE_MB or 512 MiB */
    const char* name;         /**< server name given to clients; NULL -> "meshioplusplus" */
    const char* version;      /**< its version; NULL -> this library's */
    const char* instructions; /**< told to the model; NULL -> meshio++'s own */
    int64_t reserved[4];      /**< zero; reserved for future options */
} mio_mcp_opts;

MIO_API void mio_mcp_opts_init(mio_mcp_opts* opts);

/** Create a server; `opts` may be NULL.
 *  @return the server, or NULL (the root is not a directory, an unknown tool). */
MIO_API mio_mcp_server* mio_mcp_server_create(const mio_mcp_opts* opts);

/** NULL is allowed. */
MIO_API void mio_mcp_server_free(mio_mcp_server* server);

/** Handle one JSON-RPC message, or a batch of them, whatever transport it came
 *  by. A malformed message or a failing tool is answered, not an error here.
 *  @param message UTF-8 text of `message_len` bytes; negative -> NUL-terminated.
 *  @param reply the reply, NUL-terminated and without line breaks, borrowed from
 *         `server` until its next call; "" for a message that gets none.
 *  @param reply_len its length; may be NULL. */
MIO_API mio_status mio_mcp_server_handle(mio_mcp_server* server, const char* message,
                                         int64_t message_len, const char** reply,
                                         int64_t* reply_len);

/** A tool of the host's own. `arguments` is the call's argument object as JSON,
 *  checked against the tool's schema, and valid during the call alone. Give the
 *  result to mio_mcp_reply_json() or the failure to mio_mcp_reply_error(); a
 *  function that gives neither fails. It runs on the thread that called
 *  mio_mcp_server_handle(), may itself call the server, and must return: no
 *  longjmp out of it. */
typedef void (*mio_mcp_tool_fn)(const char* arguments, void* user_data, mio_mcp_reply* reply);

/** Offer a tool of the host's own after the built-in ones.
 *  @param schema the JSON Schema of its arguments, an object's; NULL or "" ->
 *         it takes none.
 *  @param user_data handed to `fn`; the caller keeps it alive as long as the server. */
MIO_API mio_status mio_mcp_server_add_tool(mio_mcp_server* server, const char* name,
                                           const char* description, const char* schema,
                                           mio_mcp_tool_fn fn, void* user_data);

/** Set a tool call's result, JSON text; an object also becomes the structured
 *  content. A NULL `json` is ignored. */
MIO_API void mio_mcp_reply_json(mio_mcp_reply* reply, const char* json);

/** Make the tool call fail with a message for the model. */
MIO_API void mio_mcp_reply_error(mio_mcp_reply* reply, const char* message);

/** Serve MCP's stdio transport on standard input and output until input ends.
 *  Meanwhile whatever else the process writes to standard output goes to
 *  standard error. */
MIO_API mio_status mio_mcp_server_serve_stdio(mio_mcp_server* server);

#ifdef __cplusplus
}
#endif

#endif /* MESHIOPLUSPLUS_H */
