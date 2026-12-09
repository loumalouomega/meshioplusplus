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
 * @file formats/pvtk_structured.hpp
 * @brief Readers of the VTK XML parallel indexes of structured data: `.pvti`
 *        (`<PImageData>`), `.pvtr` (`<PRectilinearGrid>`) and `.pvts`
 *        (`<PStructuredGrid>`).
 *
 * An index holds the whole grid's `WholeExtent` and one `<Piece Extent=...
 * Source=...>` per part, each a standalone `.vti`, `.vtr` or `.vts` file. Every
 * piece is placed by its `Extent` in the `WholeExtent` lattice, so the points of
 * a plane two pieces share become one layer of points (the placement is the
 * weld) and the cells are the whole lattice's (hexahedra, quads, lines or a
 * vertex by how many axes have more than one point), with one `piece_<i>` cell
 * region per piece whose cell count matches its `Extent`. `ReadOptions::mPiece`
 * reads one piece alone, as its own reader returns it. A missing piece file, a
 * piece whose point count disagrees with its `Extent`, or a gap in the cover is
 * a `ReadError`. Twin of `meshioplusplus/_pvtk_structured.py`.
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/// Read a `.pvti` index and its `.vti` pieces.
MESHIOPLUSPLUS_API Mesh read_pvti(const std::string& rPath, const ReadOptions& rOpts = {});

/// Read a `.pvtr` index and its `.vtr` pieces.
MESHIOPLUSPLUS_API Mesh read_pvtr(const std::string& rPath, const ReadOptions& rOpts = {});

/// Read a `.pvts` index and its `.vts` pieces.
MESHIOPLUSPLUS_API Mesh read_pvts(const std::string& rPath, const ReadOptions& rOpts = {});

/// Write a `.pvti` index and its `.vti` piece(s), splitting by `partition:part` when parts are
/// boxes.
MESHIOPLUSPLUS_API void write_pvti(const std::string& rPath, const Mesh& rMesh, bool binary = true);

/// Write a `.pvtr` index and its `.vtr` piece(s), splitting by `partition:part` when parts are
/// boxes.
MESHIOPLUSPLUS_API void write_pvtr(const std::string& rPath, const Mesh& rMesh, bool binary = true);

/// Write a `.pvts` index and its `.vts` piece(s), splitting by `partition:part` when parts are
/// boxes.
MESHIOPLUSPLUS_API void write_pvts(const std::string& rPath, const Mesh& rMesh, bool binary = true);

}  // namespace meshioplusplus
