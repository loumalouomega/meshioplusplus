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
 * @file formats/pyfr.hpp
 * @brief PyFR HDF5 mesh (`.pyfrm`) and solution (`.pyfrs`) files (roadmap 2.4.9.1).
 *
 * Reads shape-point datasets `spt_<type>_p<n>` (`tri`, `quad`, `tet`, `hex`, `pri`,
 * `pyr`), boundary condition tables `bcon_<name>_p<n>` (as `RegionKind::Side` regions),
 * and an optional companion `.pyfrs` solution file (`soln_<type>_p<n>` averaged to
 * cell data per field, with `tcurr` from `stats` in `field_data["meshio:time"]`).
 * Writes `.pyfrm` meshes with `mesh_uuid`, `spt_<type>_p<n>`, and `bcon_<name>_p<n>`.
 * @see doc/formats/pyfr.md
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/** @brief Options for reading a PyFR `.pyfrm` mesh (optional companion `.pyfrs`). */
struct PyfrReadOptions {
    std::string mSolution;
};

/** @brief Read a PyFR `.pyfrm` HDF5 mesh and optional companion `.pyfrs` solution. */
MESHIOPLUSPLUS_API Mesh read_pyfr(const std::string& rPath,
                                  const PyfrReadOptions& rPyfrOptions = {},
                                  const ReadOptions& rOptions = {});

/** @brief Write a mesh as a PyFR `.pyfrm` HDF5 file. */
MESHIOPLUSPLUS_API void write_pyfr(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
