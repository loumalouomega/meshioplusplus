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
 * @file formats/vtpc.hpp
 * @brief VTK XML PartitionedDataSetCollection (`.vtpc`): an index of partitioned
 * datasets, each a list of `.vtu` (or `.vtp`/`.vti`/`.vtr`/`.vts`) files, and the
 * `<DataAssembly>` tree that arranges them (roadmap 2.4.10.2).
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
 * @brief Write a mesh as a VTK XML PartitionedDataSetCollection (`.vtpc`).
 *
 * The cells are divided so that no cell is written twice whatever its regions:
 * each distinct set of `Cell` regions a cell is in makes one partitioned dataset,
 * and each region is an assembly node, at the path its `/` name gives, listing the
 * datasets it is made of. `cell_data["partition:part"]` divides a dataset into its
 * partitions. The files are `<stem>/<stem>_<dataset>_<partition>.vtu`, as VTK
 * names them; they carry the `Point` and `Side` regions.
 */
MESHIOPLUSPLUS_API void write_vtpc(const std::string& rPath, const Mesh& rMesh, bool binary = true,
                                   bool zlib = true);

/** @brief `write_vtpc` with an explicit block codec for the pieces. */
MESHIOPLUSPLUS_API void write_vtpc_codec(const std::string& rPath, const Mesh& rMesh, bool binary,
                                         detail::VtkCodec codec);

/**
 * @brief Read a VTK XML PartitionedDataSetCollection (`.vtpc`), merging its files
 * without welding.
 *
 * An assembly node that lists datasets is a `Cell` region of their cells, named by
 * the `/` path of the nodes' labels below the root; one with nothing below it is an
 * entry of `field_data["meshio:tree"]`. A dataset whose name no such node has is a
 * region too. `ReadOptions::mPiece` picks one file, counted over every dataset.
 */
MESHIOPLUSPLUS_API Mesh read_vtpc(const std::string& rPath,
                                  const ReadOptions& rOptions = ReadOptions{});

/** @brief Summarize a `.vtpc` from its files' headers. */
MESHIOPLUSPLUS_API MeshMetadata read_vtpc_metadata(const std::string& rPath,
                                                   const ReadOptions& rOptions = ReadOptions{});

}  // namespace meshioplusplus
