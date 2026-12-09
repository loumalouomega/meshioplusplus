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
 * @file formats/openvdb.hpp
 * @brief OpenVDB (`.vdb`) sparse-volume reader and writer, dispatched through
 * the runtime `openvdb_provider()` (`meshioplusplus-openvdb` add-on or
 * `-DMESHIOPLUSPLUS_WITH_OPENVDB=ON`).
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Read an OpenVDB `.vdb` file into a uniform 3D hexahedral lattice `Mesh`.
/// Throws `Unsupported` when no OpenVDB provider is registered, or `ReadError`
/// on a malformed or unreadable file.
MESHIOPLUSPLUS_API Mesh read_openvdb(const std::string& rFilename);

/// Write a uniform 3D hexahedral lattice `Mesh` (such as `voxelize` or `sdf`
/// output) to an OpenVDB `.vdb` file. Throws `Unsupported` when no OpenVDB
/// provider is registered, or `WriteError` if the mesh is not a uniform 3D
/// lattice.
MESHIOPLUSPLUS_API void write_openvdb(const std::string& rFilename, const Mesh& rMesh);

}  // namespace meshioplusplus
