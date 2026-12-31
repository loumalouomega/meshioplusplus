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
 * @file detail/amr_boxes.hpp
 * @brief Block-structured AMR as a mesh and back: levels of index boxes, each box a
 * lattice with nodes of its own.
 *
 * `vtkhdf` (`OverlappingAMR`) and `amrex` share the layout: one block of hexahedra
 * (quads, lines) per level, the coarsest first, box after box, x fastest within a box.
 * The Python twin is `meshioplusplus/_amr.py`. Core-private (not installed).
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::detail {

/// The cell data that names each cell's level.
inline constexpr const char* kAmrLevel = "vtkhdf:amr:level";
/// The cell data (`uint8`) that flags the cells a finer level's box covers.
inline constexpr const char* kAmrBlanked = "vtkhdf:amr:blanked";

/// A box of cells, by its first and last one in its level's indices. An axis whose last
/// is before its first has no cells and one node.
struct AmrBox {
    std::array<std::int64_t, 3> mLo{}, mHi{};

    /// Cells along an axis.
    std::int64_t Cells(std::size_t Axis) const {
        return mHi[Axis] < mLo[Axis] ? 0 : mHi[Axis] - mLo[Axis] + 1;
    }
    /// Nodes of the box.
    std::size_t NumNodes() const {
        return static_cast<std::size_t>((Cells(0) + 1) * (Cells(1) + 1) * (Cells(2) + 1));
    }
    /// Cells of the box, those of the axes that have some.
    std::size_t NumCells() const {
        std::size_t n = 1;
        for (std::size_t a = 0; a < 3; ++a)
            n *= Cells(a) > 0 ? static_cast<std::size_t>(Cells(a)) : 1;
        return n;
    }
};

/// The boxes of one level and the size of its cells.
struct AmrLevel {
    std::vector<AmrBox> mBoxes;
    std::array<double, 3> mSpacing{};
};

/// What `amr_build` makes of one level.
struct AmrBlock {
    std::string mType;                   ///< Cell type.
    NDArray mConn;                       ///< `(cells, nodes)`, `int64`.
    std::vector<std::uint8_t> mBlanked;  ///< Per cell, whether a finer box covers it.
    std::size_t mNumNodes = 0;           ///< Nodes of the level's boxes.
    std::size_t mNumCells = 0;           ///< Cells of the level's boxes.
};

/**
 * @brief The points and blocks of an AMR hierarchy.
 * @param rOrigin Where index 0 of every level is.
 * @param rLevels The levels, the coarsest first.
 * @param rPoints Receives the points, box after box.
 * @param rBlocks Receives one block per level.
 * @return The number of the first level that mixes boxes of different dimensions, which is
 *         as far as the blocks go, or `rLevels.size()`.
 */
std::size_t amr_build(const std::array<double, 3>& rOrigin, const std::vector<AmrLevel>& rLevels,
                      NDArray& rPoints, std::vector<AmrBlock>& rBlocks);

/// The hierarchy of a mesh laid out as `amr_build` makes one.
struct AmrHierarchy {
    std::array<double, 3> mOrigin{};      ///< The least corner of the coarsest level.
    std::vector<AmrLevel> mLevels;        ///< The levels.
    std::vector<std::size_t> mFirstNode;  ///< Per level its first point, and the end.
};

/**
 * @brief Recover the boxes of a mesh of one block per level.
 *
 * Every block must be hexahedra (or, with @p AllowQuads, quads) in lattices with nodes of
 * their own; `kAmrLevel`, when there, must agree.
 * @param rMesh The mesh.
 * @param AllowQuads Whether 2-D hierarchies are taken.
 * @param rPrefix What an error message begins with, as `meshio++: vtkhdf: OverlappingAMR`.
 * @param rAdvice What it ends with when a level is no list of boxes, or empty.
 * @throws WriteError naming the level that is not a list of boxes on one grid that refines
 *         the level above by whole numbers.
 */
AmrHierarchy amr_recover(const Mesh& rMesh, bool AllowQuads, const std::string& rPrefix,
                         const std::string& rAdvice);

}  // namespace meshioplusplus::detail
