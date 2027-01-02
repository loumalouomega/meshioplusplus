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
 * @file formats/zarr.hpp
 * @brief Zarr v3 stores in PhysicsNeMo's mesh layout (`physicsnemo.mesh.io.from_zarr`).
 *
 * A store is a directory: a root group with the attribute `physicsnemo_mesh_type`,
 * arrays `points` and `cells`, and the groups `point_data`, `cell_data` and
 * `global_data`. The mesh in it is a `.pmsh`'s (`formats/pmsh.hpp`).
 *
 *  - **Reads** Zarr v3 (the core specification) from a local directory: regular chunk
 *    grids, both chunk key encodings, the codecs `bytes`, `zstd`, `gzip`, `crc32c` and
 *    `sharding_indexed`. Another codec (`blosc`, `transpose`), a Zarr v2 store and a
 *    `zstd` or `gzip` chunk in a build without that library are refused by name.
 *  - **Writes** chunks of whole rows compressed with Zstandard, and uncompressed ones in
 *    a build without it, with the metadata consolidated as zarr-python does.
 *
 * Python twin, over zarr-python: `src/python/meshioplusplus/zarr/_zarr.py`. See
 * doc/formats/zarr.md.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Options of `write_zarr`.
struct ZarrWriteOptions {
    /// The topological dimension to keep, 0 to 3; -1 is the highest one present.
    std::int32_t mManifoldDim = -1;
    /// Points as 32-bit reals, PhysicsNeMo's own convention.
    bool mFloat32 = true;
    /// Rows per chunk.
    std::int64_t mChunkRows = 200000;
    /// Zstandard's level; 0 writes uncompressed chunks.
    std::int32_t mZstdLevel = 3;
};

/**
 * @brief Read a Zarr store in PhysicsNeMo's mesh layout.
 * @param rPath The directory.
 * @param pReport Receives what was dropped or retyped; null logs the notes instead.
 * @return The mesh, as `read_pmsh` returns it.
 * @throws ReadError if it is no such store or is damaged, or has a codec, a data type or a
 *         Zarr version that only zarr-python reads.
 */
MESHIOPLUSPLUS_API Mesh read_zarr(const std::string& rPath, StoreReport* pReport = nullptr);

/**
 * @brief Write a mesh as a Zarr v3 store in PhysicsNeMo's mesh layout.
 * @param rPath The directory; an existing store there is replaced, anything else refused.
 * @param rMesh The mesh.
 * @param rOptions The dimension to keep, the points' precision, the chunks and their
 *        compression.
 * @param pNotes Receives one sentence for each thing dropped; null logs them instead.
 * @throws WriteError when @p rPath is something else or cannot be written.
 */
MESHIOPLUSPLUS_API void write_zarr(const std::string& rPath, const Mesh& rMesh,
                                   const ZarrWriteOptions& rOptions = {},
                                   std::vector<std::string>* pNotes = nullptr);

}  // namespace meshioplusplus
