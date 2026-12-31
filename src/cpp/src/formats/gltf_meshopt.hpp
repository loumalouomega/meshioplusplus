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
#pragma once

/**
 * @file formats/gltf_meshopt.hpp
 * @brief `EXT_meshopt_compression` applied to a rendered glTF file.
 *
 * Core-private (not installed).
 */

// System includes
#include <string>

namespace meshioplusplus::detail {

/// Whether this build links meshoptimizer.
bool has_meshopt() noexcept;

/**
 * @brief Compress the buffer views of a glTF file whose data is one buffer.
 *
 * Works on what a writer is about to store, so the glTF writer and `tile` share
 * it. A view of indices or vertex attributes is replaced by its compressed bytes
 * when those are fewer; every other one (an image, a property table) stays. The
 * compression is lossless, except that a triangle may start at another of its
 * corners. The file then requires the extension.
 *
 * @param rJson the file's JSON, rewritten.
 * @param rBin the bytes of buffer 0, rewritten.
 * @throws Unsupported in a build without meshoptimizer.
 */
void gltf_compress_meshopt(std::string& rJson, std::string& rBin);

}  // namespace meshioplusplus::detail
