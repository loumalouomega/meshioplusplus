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
 * @file providers/occt/occt_csg.hpp
 * @brief Build an OpenCASCADE `TopoDS_Shape` from OpenSCAD `.csg` text.
 *
 * Core-private (not installed); compiled only with `MESHIOPLUSPLUS_HAS_OCCT`.
 */

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

// External includes (OpenCASCADE)
#include <TopoDS_Shape.hxx>

namespace meshioplusplus::detail {

/// Parses OpenSCAD `.csg` text and constructs the corresponding OpenCASCADE
/// B-rep `TopoDS_Shape`. Skipped constructs append human-readable notes to
/// @p rWarnings. Throws `ReadError` if parsing fails or no geometry is built.
TopoDS_Shape occt_build_csg_shape(std::string_view rCsgText, std::int32_t UseMaxFn,
                                  std::vector<std::string>& rWarnings);

}  // namespace meshioplusplus::detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
