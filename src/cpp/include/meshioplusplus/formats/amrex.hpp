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
#pragma once

/**
 * @file formats/amrex.hpp
 * @brief AMReX (BoxLib) plotfiles: directories of block-structured AMR data.
 *
 * A plotfile holds a `Header`, and per level a `Level_<l>` directory whose `Cell_H`
 * lists the level's boxes and whose `Cell_D_<n>` files hold their values, x fastest and
 * component after component.
 *
 * Reading:
 *  - One cell block per level, the coarsest first: hexahedra, quads or lines by the
 *    plotfile's dimension, box after box, each box with nodes of its own. Points have
 *    three coordinates.
 *  - `cell_data["vtkhdf:amr:level"]` and `cell_data["vtkhdf:amr:blanked"]` (1 where a
 *    finer level covers the cell) are what `read_vtkhdf` makes of an `OverlappingAMR`.
 *  - Variables keep their names; `amrexvec_<name>_x`, `_y` (and `_z`) become the vector
 *    `<name>`. Nodal multifabs become point data.
 *  - Every multifab header version (1 to 4), 32- and 64-bit reals of either byte order.
 *  - Particles are not read.
 *
 * Writing: a mesh of one block of hexahedra or quads per level laid out as above (a
 * single uniform grid is one level), as AMReX writes 64-bit plotfiles.
 * See doc/formats/amrex.md.
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/**
 * @brief Read an AMReX plotfile.
 * @param rPath The plotfile directory, or its `Header`.
 * @param rOptions `mPointsOnly` and `mDataArrays` narrow what is read; `mTimeStep` can
 *        only name the one step there is.
 * @return The mesh, one block per level.
 * @throws ReadError if it is no plotfile, a file of it is missing or damaged, or its reals
 *         are neither 32- nor 64-bit.
 */
MESHIOPLUSPLUS_API Mesh read_amrex(const std::string& rPath, const ReadOptions& rOptions = {});

/**
 * @brief Summarize a plotfile from its headers.
 * @param rPath The plotfile directory, or its `Header`.
 * @param rOptions Unused.
 * @return The summary, with the plotfile's time.
 * @throws ReadError as `read_amrex` does for the headers.
 */
MESHIOPLUSPLUS_API MeshMetadata read_amrex_metadata(const std::string& rPath,
                                                    const ReadOptions& rOptions);

/**
 * @brief Write a mesh of lattices as an AMReX plotfile.
 *
 * Cell data become the variables and point data a nodal multifab, all as 64-bit reals;
 * `field_data["meshio:time"]` is the time.
 * @param rPath The directory to write, created if absent.
 * @param rMesh The mesh: one block of hexahedra or quads per level, the coarsest first.
 * @throws WriteError if a block is no list of boxes, or a level does not refine the one
 *         above by one whole number.
 */
MESHIOPLUSPLUS_API void write_amrex(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
