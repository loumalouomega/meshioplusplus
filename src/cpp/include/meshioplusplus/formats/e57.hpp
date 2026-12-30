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
 * @file formats/e57.hpp
 * @brief ASTM E2807 E57 terrestrial LiDAR point clouds (`.e57`, roadmap 2.4.6.3).
 *
 * Native reading and writing are gated on `MESHIOPLUSPLUS_WITH_E57` (`libE57Format`,
 * BSL-1.0); the Python twin uses `pye57`. Reads one `vertex` block per `data3D`
 * scan with its pose applied (or a single scan via `E57ReadOptions::mScan`),
 * attaching `intensity` and `red`/`green`/`blue` point data when present.
 * @see doc/formats/e57.md
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/** @brief Options for reading an E57 point-cloud file. */
struct E57ReadOptions {
    int mScan = -1;          ///< -1 reads all data3D scans; >= 0 selects one scan
    bool mApplyPose = true;  ///< apply each scan's rigid pose transform
};

/** @brief Read an E57 terrestrial LiDAR point cloud. */
MESHIOPLUSPLUS_API Mesh read_e57(const std::string& rPath, const E57ReadOptions& rE57Options = {},
                                 const ReadOptions& rOptions = {});

/** @brief Write a mesh's points as an E57 file (one data3D scan). */
MESHIOPLUSPLUS_API void write_e57(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
