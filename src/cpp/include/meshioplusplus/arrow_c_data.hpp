//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

/**
 * @file arrow_c_data.hpp
 * @brief Mesh arrays through the Apache Arrow C Data Interface: points,
 * connectivity, polygons and polyhedra, and data arrays, handed to anything
 * that speaks it (pyarrow, polars, DuckDB, arrow-rs, nanoarrow) without copying
 * a value and without linking Arrow.
 *
 * | Array | Arrow type |
 * | --- | --- |
 * | `(N,)` | the primitive type |
 * | `(N, K)` | fixed-size list of `K` (`(N, K, L)` nests) |
 * | a rectangular cell block | fixed-size list of the nodes per cell |
 * | a polygon block | large list of int64 node ids |
 * | a polyhedron block | large list of faces, each a large list of node ids |
 * | several named arrays | struct, which consumers read as a record batch |
 *
 * **Lifetime.** An exported array points at the mesh's own buffers, so it holds
 * a reference to whatever owns them, the `Owner` given to the export, until the
 * consumer calls `release`. The buffers must not be modified meanwhile: Arrow
 * data are immutable.
 *
 * See `doc/interop.md`.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

// The structures of the Arrow C Data Interface and its stream extension, as the
// Arrow specification gives them for copying into a project: the guards are the
// specification's, so any other copy of them in the translation unit is the same.
#ifndef ARROW_C_DATA_INTERFACE
#define ARROW_C_DATA_INTERFACE

// NOLINTBEGIN(modernize-macro-to-enum,readability-identifier-naming): the specification's own text
#define ARROW_FLAG_DICTIONARY_ORDERED 1
#define ARROW_FLAG_NULLABLE 2
#define ARROW_FLAG_MAP_KEYS_SORTED 4

extern "C" {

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

}  // extern "C"

#endif  // ARROW_C_DATA_INTERFACE

#ifndef ARROW_C_STREAM_INTERFACE
#define ARROW_C_STREAM_INTERFACE

extern "C" {

struct ArrowArrayStream {
    int (*get_schema)(struct ArrowArrayStream*, struct ArrowSchema* out);
    int (*get_next)(struct ArrowArrayStream*, struct ArrowArray* out);
    const char* (*get_last_error)(struct ArrowArrayStream*);
    void (*release)(struct ArrowArrayStream*);
    void* private_data;
};

}  // extern "C"

#endif  // ARROW_C_STREAM_INTERFACE
// NOLINTEND(modernize-macro-to-enum,readability-identifier-naming)

namespace meshioplusplus {

/// What keeps exported buffers alive. Released on whichever thread the consumer
/// releases the array, so its deleter must be safe to run on any.
using ArrowOwner = std::shared_ptr<const void>;

/**
 * @brief One column of `export_columns_to_arrow`.
 */
struct ArrowColumn {
    std::string mName;
    /// The values: `(N,)`, or `(N, K)` for a fixed-size list. A view is exported
    /// as it is; an array that owns its buffer is moved into the export.
    NDArray mValues;
    /// Empty, or for a text column its `N + 1` Int32 or Int64 offsets into
    /// `mValues`, which then holds the UTF-8 bytes (UInt8).
    NDArray mOffsets;
};

/// Pairs of the schema's metadata.
using ArrowMetadata = std::vector<std::pair<std::string, std::string>>;

/**
 * @brief Export @p rArray, whose buffer @p pOwner keeps alive, without copying.
 *
 * @p pSchema and @p pArray are caller-allocated and are written whole; the
 * caller (or the consumer they are passed to) must call their `release`. On an
 * exception neither needs releasing.
 */
MESHIOPLUSPLUS_API void export_ndarray_to_arrow(const NDArray& rArray, const ArrowOwner& rOwner,
                                                ArrowSchema* pSchema, ArrowArray* pArray);

/**
 * @brief The connectivity of cell block @p Block of @p rMesh, which @p pOwner
 * keeps alive: 0-based node ids, one row per cell.
 * @throws std::out_of_range when there is no such block.
 */
MESHIOPLUSPLUS_API void export_cells_to_arrow(const Mesh& rMesh, std::size_t Block,
                                              const ArrowOwner& rOwner, ArrowSchema* pSchema,
                                              ArrowArray* pArray);

/**
 * @brief Named arrays of one length as a struct array, which consumers read as
 * a record batch, with @p rMetadata as the schema's.
 * @throws std::invalid_argument when the lengths differ or a text column's
 *         offsets are not Int32 or Int64.
 */
MESHIOPLUSPLUS_API void export_columns_to_arrow(std::vector<ArrowColumn> Columns,
                                                const ArrowMetadata& rMetadata, ArrowOwner pOwner,
                                                ArrowSchema* pSchema, ArrowArray* pArray);

/**
 * @brief A stream of the one batch @p pSchema and @p pArray hold, which it takes
 * over (they are left released). For consumers that only take streams.
 */
MESHIOPLUSPLUS_API void export_arrow_stream(ArrowSchema* pSchema, ArrowArray* pArray,
                                            ArrowArrayStream* pStream);

/**
 * @brief An array another library exported, as an owned `NDArray`.
 *
 * Primitive types, booleans (as UInt8) and fixed-size lists of them, nested or
 * not. The values are **copied**: Arrow data are immutable, and may lie in
 * read-only memory, while the arrays of a mesh are writable. On success both
 * structures are released; on an exception they are untouched.
 *
 * @throws std::invalid_argument on nulls, on any other type, and on a structure
 *         that contradicts itself.
 */
MESHIOPLUSPLUS_API NDArray import_ndarray_from_arrow(ArrowSchema* pSchema, ArrowArray* pArray);

/**
 * @brief The fields of an exported struct array (a record batch) as named
 * arrays, each as `import_ndarray_from_arrow` gives it.
 */
MESHIOPLUSPLUS_API std::vector<std::pair<std::string, NDArray>> import_columns_from_arrow(
    ArrowSchema* pSchema, ArrowArray* pArray);

}  // namespace meshioplusplus
