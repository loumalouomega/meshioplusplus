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
 * Reads the layout of PyFR 3 (`eles/<type>`, `nodes`, `codec`) and that of PyFR 1 and
 * 2 (`spt_<type>_p<n>`, `bcon_<name>_p<n>`), boundaries and periodic faces as
 * `RegionKind::Side` regions, with the values and the time of a companion `.pyfrs`
 * solution. Writes the layout of PyFR 3.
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
    /** The `.pyfrs` solution to read with the mesh; none when empty. */
    std::string mSolution;
    /**
     * Give every element nodes of its own, and the solution's polynomials at them as
     * point data. Otherwise the mesh keeps its nodes and each value is a mean per cell.
     */
    bool mDiscontinuous = false;
};

/** @brief Read a PyFR `.pyfrm` HDF5 mesh and optional companion `.pyfrs` solution. */
MESHIOPLUSPLUS_API Mesh read_pyfr(const std::string& rPath,
                                  const PyfrReadOptions& rPyfrOptions = {},
                                  const ReadOptions& rOptions = {});

/** @brief Write a mesh as a PyFR 3 `.pyfrm` HDF5 file. */
MESHIOPLUSPLUS_API void write_pyfr(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
