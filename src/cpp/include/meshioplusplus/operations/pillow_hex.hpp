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
 * @file operations/pillow_hex.hpp
 * @brief Pillowing (roadmap 16.4.2): a sheet of hexahedra inserted under the
 * skin of a set of hexahedra, one behind every face of it (S. A. Mitchell and
 * T. J. Tautges, "Pillowing doublets", 4th IMR, 1995; J. F. Shepherd and C. R.
 * Johnson, "Hexahedral mesh generation constraints", Eng. Comput. 24, 2008).
 *
 * A hexahedron with two or three faces on one smooth surface has a corner that
 * the surface flattens, and no motion of its points opens it. Pillowing changes
 * what lies there: the set shrinks away from its skin, its points on the skin
 * doubled, and the gap is filled by one hexahedron per skin face, so every
 * hexahedron behind the skin has a single face on it and the old ones have
 * room to be smoothed.
 *
 * **What is pillowed** (`mRegion`): nothing named, the whole skin of the
 * hexahedra; a `Cell` region, the skin of its hexahedra (where the set borders
 * other cells the sheet runs between the two); a `Side` region, only the faces
 * it names, the sheet then ending on the neighbouring faces of the boundary.
 * For a body with both a curved wall and flat ends meeting at sharp edges,
 * name the wall.
 *
 * Every skin point moves in by `mThickness` of the shortest edge there, along
 * the direction that sees all its faces best (`detail/offset_normals.hpp`); one
 * where the sheet ends slides along the boundary. Then `mIterations` rounds
 * move the points within `mRings` edges of the sheet, each to raise the worst
 * corner scaled Jacobian around it (the optimiser `octree_mesh` ends with):
 * inner points anywhere, those on flat parts of the boundary in their plane.
 * Points on curved or bent boundary, between cells of different `Cell` regions
 * or blocks (unless `mHoldInterfaces` is off), on the border of a `Side` region, in a `Point`
 * region or used by a cell that is not a hexahedron stay where they are, and so do the skin points
 * of a region inside the mesh.
 *
 * A skin that meets itself along an edge has no sheet: a `Cell` region is
 * grown by the hexahedra around the edge (`mNumAdded`), and a whole mesh or a
 * `Side` region refused. Where it meets itself at a point alone, each side gets
 * its own copy.
 *
 * The old cells keep their numbers and blocks, the skin points theirs; the new
 * hexahedra come after, one block for each block of hexahedra they lie on, with
 * the data and `Cell` regions of the hexahedron each lies on. `Side` entries on
 * the skin move to the new hexahedra. With `mRecordLayer`, the Int32 cell data `pillow:layer` is 1
 * on the new cells and 0 on the rest.
 *
 * Deterministic.
 *
 * @see doc/pillow_hex.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Cell data (Int32): 1 on the inserted hexahedra, with `mRecordLayer`.
inline constexpr const char* kPillowLayerName = "pillow:layer";

/// Options for `pillow_hex`.
struct PillowHexOptions {
    /// A `Cell` or `Side` region to pillow; empty for the whole skin.
    std::string mRegion;
    /// The sheet's thickness over the shortest edge at a point; in (0, 0.5).
    double mThickness = 0.3;
    /// Rounds of optimisation, of 30 sweeps each; 0 leaves the points where they were put.
    std::int32_t mIterations = 3;
    /// Edges from the sheet the optimisation reaches; at least 1.
    std::int32_t mRings = 4;
    /// Keep the points between cells of different `Cell` regions or blocks. Turn
    /// it off where regions only sort cells (`octree_mesh`'s castellated output
    /// marks the cells the skin cuts) and are not materials.
    bool mHoldInterfaces = true;
    /// Attach `pillow:layer`.
    bool mRecordLayer = false;
};

/// What `pillow_hex` did.
struct PillowHexResult {
    Mesh mMesh;
    std::int64_t mNumPillows = 0;    ///< hexahedra inserted
    std::int64_t mNumNewPoints = 0;  ///< points doubled
    /// Hexahedra added to the region so its skin does not meet itself.
    std::int64_t mNumAdded = 0;
    /// Hexahedra with two or more of the pillowed faces, before and after.
    std::int64_t mNumMultiFaceBefore = 0;
    std::int64_t mNumMultiFaceAfter = 0;
    /// The least corner scaled Jacobian of a hexahedron, before and after.
    double mMinScaledJacobianBefore = 0.0;
    double mMinScaledJacobianAfter = 0.0;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Insert a sheet of hexahedra under a skin (see the file comment).
 * @throws std::invalid_argument on a mesh without hexahedra, an unknown or
 *         unsuitable region, a skin that meets itself along an edge, a face
 *         used by three cells, or a bad option.
 */
MESHIOPLUSPLUS_API PillowHexResult pillow_hex(const Mesh& rMesh,
                                              const PillowHexOptions& rOptions = {});

}  // namespace meshioplusplus
