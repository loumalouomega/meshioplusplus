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
//
#pragma once

/**
 * @file formats/pmsh.hpp
 * @brief PhysicsNeMo `.pmsh`: the tensordict memory-mapped mesh directory.
 *
 * A store is a directory: two `meta.json` files with shapes and torch dtypes, one per
 * data group, and one raw little-endian C-order blob per array. It holds one simplex
 * kind (`vertex`, `line`, `triangle` or `tetra`), named by the width of its cells array.
 *
 *  - **Writing** keeps the cells of one topological dimension, tessellated when they are
 *    not simplices (`convert_cells`: linearize, then simplexify), and says what it drops.
 *    An empty array has no blob, as tensordict itself writes none.
 *  - **Reading** a `.pmsh` directory with a `zarr.json` in it reads the Zarr store that it
 *    is (`formats/zarr.hpp`), as PhysicsNeMo's own reader does.
 *
 * Python twin: `src/python/meshioplusplus/pmsh/_pmsh.py`. See doc/formats/pmsh.md.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// An array of a store whose type `NDArray` has not: it was read as the next wider one.
struct StoreRetyped {
    /// `"point_data"`, `"cell_data"` or `"global_data"`.
    std::string mGroup;
    /// The array's name.
    std::string mName;
    /// The type in the store: `"float16"`, which is read as Float32.
    std::string mType;
};

/// What reading a PhysicsNeMo store (`.pmsh`, `.zarr`) left out or changed.
struct StoreReport {
    /// One sentence for each thing dropped.
    std::vector<std::string> mNotes;
    /// The arrays read as another type.
    std::vector<StoreRetyped> mRetyped;
};

/// Options of `write_pmsh`.
struct PmshWriteOptions {
    /// The topological dimension to keep, 0 to 3; -1 is the highest one present.
    std::int32_t mManifoldDim = -1;
    /// Points as 32-bit reals, PhysicsNeMo's own convention.
    bool mFloat32 = true;
};

/**
 * @brief Read a `.pmsh` directory.
 * @param rPath The directory.
 * @param pReport Receives what was dropped or retyped; null logs the notes instead.
 * @return The mesh: one block of simplices, or none for a point cloud. `global_data`
 *         becomes field data.
 * @throws ReadError if it is no `.pmsh` store, or a blob is missing or too short.
 */
MESHIOPLUSPLUS_API Mesh read_pmsh(const std::string& rPath, StoreReport* pReport = nullptr);

/**
 * @brief Write a mesh as a `.pmsh` directory.
 * @param rPath The directory; an existing store there is replaced, anything else refused.
 * @param rMesh The mesh.
 * @param rOptions The dimension to keep and the points' precision.
 * @param pNotes Receives one sentence for each thing dropped; null logs them instead.
 * @throws WriteError for an array type without a torch counterpart (unsigned integers
 *         wider than 8 bits), or when @p rPath is something else.
 */
MESHIOPLUSPLUS_API void write_pmsh(const std::string& rPath, const Mesh& rMesh,
                                   const PmshWriteOptions& rOptions = {},
                                   std::vector<std::string>* pNotes = nullptr);

}  // namespace meshioplusplus
