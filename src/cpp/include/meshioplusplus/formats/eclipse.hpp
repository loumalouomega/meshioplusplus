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
 * @file formats/eclipse.hpp
 * @brief Eclipse corner-point grids: `.grdecl` decks and binary `.egrid` files with
 * their `.init` and `.unrst` results (roadmap 2.4.11).
 *
 * A corner-point grid is `nx * ny * nz` cells between `(nx + 1) * (ny + 1)` pillars,
 * straight lines given by two points each (`COORD`), with the depth of every corner of
 * every cell on its pillar (`ZCORN`). Each cell becomes a hexahedron, in the file's
 * order (`i` fastest). Corners of neighbouring cells at one depth of a pillar are one
 * point; across a fault the depths differ and so do the points. A pinched-out cell is a
 * hexahedron whose points repeat. Coordinates are the file's: `z` is the depth,
 * positive down. The points of a cell are ordered for a positive volume, whatever the
 * handedness of the file's axes.
 *
 * - `field_data["eclipse:dims"]`: `nx, ny, nz` (int64).
 * - `field_data["eclipse:coord"]`: the pillars, six numbers each, so that a writer
 *   gives them back as they were.
 * - `field_data["eclipse:mapaxes"]`: `MAPAXES`, when the file has it and
 *   `mMapAxes` did not apply it.
 * - `field_data["eclipse:nnc"]`: the non-neighbour connections, two 0-based cells of
 *   the full grid each; `eclipse:nnc_trans` their transmissibilities, if any is not 0.
 * - `cell_data["eclipse:actnum"]` (int32): `ACTNUM`, when the file has it.
 * - `cell_data["eclipse:cell"]`: the 0-based cell of the full grid, only when
 *   `mDropInactive` removed some.
 * - Every other keyword with one value per cell is cell data under its own name
 *   (`PORO`, `PERMX`, `SATNUM`).
 *
 * The Python twins are `meshioplusplus.grdecl` and `meshioplusplus.egrid`.
 * @see doc/formats/grdecl.md
 * @see doc/formats/egrid.md
 */

// System includes
#include <array>
#include <cstdint>
#include <optional>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/** @brief How an Eclipse grid becomes a mesh. */
struct EclipseReadOptions {
    /// Corners of one pillar within this depth of each other are one point (0: only
    /// equal depths).
    double mPinchTolerance = 0.0;
    /// Leave out the cells `ACTNUM` switches off, and the points only they use.
    bool mDropInactive = false;
    /// Move the points to the map coordinates `MAPAXES` defines.
    bool mMapAxes = false;
    /// `.egrid` only: read the `.init` and `.unrst` (or `.x0000`...) beside the grid.
    bool mSiblings = true;
    /// Generic options: the report step of `.unrst`, and which arrays to keep.
    ReadOptions mRead;
};

/** @brief Read a `.grdecl` deck, following its `INCLUDE`s. */
MESHIOPLUSPLUS_API Mesh read_grdecl(const std::string& rPath, const EclipseReadOptions& rOptions);

/** @brief Read a `.grdecl` deck through the registry's options. */
MESHIOPLUSPLUS_API Mesh read_grdecl(const std::string& rPath, const ReadOptions& rOptions = {});

/**
 * @brief Write `nx * ny * nz` hexahedra as a `.grdecl` deck.
 * @param rDims The cells along each axis; by default `eclipse:dims`, else
 *        `meshio:structured:0`.
 * @throws WriteError when the cells are not that many hexahedra in that order, or their
 *         points do not lie on straight pillars.
 */
MESHIOPLUSPLUS_API void write_grdecl(
    const std::string& rPath, const Mesh& rMesh,
    const std::optional<std::array<std::int64_t, 3>>& rDims = std::nullopt);

/** @brief Read a binary `.egrid` and the results beside it. */
MESHIOPLUSPLUS_API Mesh read_egrid(const std::string& rPath, const EclipseReadOptions& rOptions);

/** @brief Read a binary `.egrid` through the registry's options. */
MESHIOPLUSPLUS_API Mesh read_egrid(const std::string& rPath, const ReadOptions& rOptions = {});

/** @brief The summary of an `.egrid`, with the time of every report step in days. */
MESHIOPLUSPLUS_API MeshMetadata read_egrid_metadata(const std::string& rPath,
                                                    const ReadOptions& rOptions);

/**
 * @brief Write `nx * ny * nz` hexahedra as an `.egrid`, their cell data as the `.init`
 * beside it (the values of active cells only, as Eclipse stores them).
 * @param rDims As in `write_grdecl`.
 */
MESHIOPLUSPLUS_API void write_egrid(
    const std::string& rPath, const Mesh& rMesh,
    const std::optional<std::array<std::int64_t, 3>>& rDims = std::nullopt);

}  // namespace meshioplusplus
