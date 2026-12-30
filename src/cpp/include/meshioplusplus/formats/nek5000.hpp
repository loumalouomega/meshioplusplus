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
 * @file formats/nek5000.hpp
 * @brief Nek5000 / NekRS binary mesh (`.re2`) and spectral-element field
 * (`.fld` / `.f00001`) format (roadmap 2.4.9.2).
 *
 * Reads binary `.re2` meshes (`#v002` and `#v004`, automatic endianness detection
 * via `6.54321`, element corners, curved-side count, and boundary condition tags
 * as `RegionKind::Side` regions) and `#std` spectral-element field files (single
 * or double precision, 2-D/3-D GLL tensor grids mapped to `quad`/`hexahedron` or
 * `vtk_lagrange_quadrilateral`/`vtk_lagrange_hexahedron`, velocity/pressure/
 * temperature/passive-scalar point data, and simulation time in
 * `field_data["meshio:time"]`). Writes `#v002` `.re2` meshes.
 * @see doc/formats/nek5000.md
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/** @brief Read a Nek5000 / NekRS binary `.re2` mesh or `#std` `.fld` field file. */
MESHIOPLUSPLUS_API Mesh read_nek5000(const std::string& rPath, const ReadOptions& rOptions = {});

/** @brief Write a 2-D quad or 3-D hexahedron mesh as a Nek5000 `#v002` `.re2` file. */
MESHIOPLUSPLUS_API void write_nek5000(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
