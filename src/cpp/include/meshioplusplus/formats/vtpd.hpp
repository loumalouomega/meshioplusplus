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
 * @file formats/vtpd.hpp
 * @brief VTK XML PartitionedDataSet (`.vtpd`): an index file plus one `.vtu`
 * (or `.vtp`/`.vti`/`.vtr`/`.vts`) piece per partition (roadmap 2.4.10.1).
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/**
 * @brief Write a mesh as VTK XML PartitionedDataSet (`.vtpd`).
 *
 * When `cell_data["partition:part"]` is present, one `.vtu` piece is written
 * per unique partition id into `<stem>/part_<p>.vtu`; otherwise one piece is
 * written.
 */
MESHIOPLUSPLUS_API void write_vtpd(const std::string& rPath, const Mesh& rMesh, bool binary = true,
                                   bool zlib = true);

/** @brief Write a VTK XML PartitionedDataSet with an explicit per-piece block codec. */
MESHIOPLUSPLUS_API void write_vtpd_codec(const std::string& rPath, const Mesh& rMesh, bool binary,
                                         detail::VtkCodec codec);

/** @brief Read a VTK XML PartitionedDataSet (`.vtpd`), merging pieces with `partition:part`. */
MESHIOPLUSPLUS_API Mesh read_vtpd(const std::string& rPath,
                                  const ReadOptions& rOptions = ReadOptions{});

/** @brief Read metadata summary from a VTK XML PartitionedDataSet without loading pieces. */
MESHIOPLUSPLUS_API MeshMetadata read_vtpd_metadata(const std::string& rPath,
                                                   const ReadOptions& rOptions = ReadOptions{});

}  // namespace meshioplusplus
