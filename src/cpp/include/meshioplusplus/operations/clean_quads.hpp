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
 * @file operations/clean_quads.hpp
 * @brief Topological cleanup of a quadrilateral surface (roadmap 16.4.1): the
 * connectivity faults no smoothing can mend, removed by local moves.
 *
 * Smoothing moves points; it cannot help a *doublet* (two quads sharing two
 * edges, whose common point has only them and so a flat corner in one), a quad
 * whose corner lies flat on the boundary, or a cluster of points where three
 * or six quads meet instead of four. Each is changed by a move that touches a
 * few quads only:
 *
 *  - **doublet**: the two quads become one and their common point goes;
 *  - **flat corner**: a quad with a boundary corner opened past
 *    `mFlatCornerDeg` is folded away along the diagonal from that corner, when
 *    the quads around it then have better corners than before;
 *  - **collapse**: a quad is folded away along a diagonal, its two ends becoming
 *    one point;
 *  - **open**, the reverse: a point is drawn apart into two with a new quad
 *    between;
 *  - **swap**: the edge between two quads turns to another diagonal of the
 *    hexagon they fill.
 *
 * The last three are made only when they strictly lower `sum (v - v*)^2` over
 * the points they touch, `v` the quads at a point and `v*` the ideal count: four
 * inside, and on a boundary or a crease one per right angle each side of it
 * opens to. No move is made that turns a quad over, or leaves the quads it
 * touches with a corner worse than the worst before (or than
 * `mMinQuality`, when they are better than that).
 *
 * **What is held.** The edges of the boundary, of creases sharper than
 * `mFeatureAngleDeg`, between cells of different `Cell` regions, named by a
 * `Side` region or by a `line` cell, and next to cells that are not quads stay
 * as they are, with their points; so do the points of `Point` regions.
 *
 * Quads keep the block, the data and the regions of the quad they come from; a
 * new one takes those of a neighbour. A joined pair of points lies midway, or
 * at the held one, and a point drawn apart takes the data of the point it was;
 * `smooth` is the natural next step. Points no longer used are removed.
 *
 * Serial and deterministic: quads and points are visited in index order.
 *
 * @see doc/clean_quads.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Options for `clean_quads`.
struct CleanQuadsOptions {
    /// Merge doublets.
    bool mDoublets = true;
    /// Fold away quads with a flat boundary corner.
    bool mFlatCorners = true;
    /// Collapse, open and swap to lower the valence defect.
    bool mValence = true;
    /// The dihedral angle, in degrees, above which an edge is a crease.
    double mFeatureAngleDeg = 30.0;
    /// A boundary corner of at least this many degrees is flat.
    double mFlatCornerDeg = 165.0;
    /// The least corner scaled Jacobian a move may leave (or the worst there
    /// before it, when that is lower); in [0, 1).
    double mMinQuality = 0.2;
    /// Passes at most; at least 1.
    std::int32_t mMaxIterations = 20;
};

/// What `clean_quads` did.
struct CleanQuadsResult {
    Mesh mMesh;
    std::int64_t mNumDoublets = 0;     ///< doublets merged
    std::int64_t mNumFlatCorners = 0;  ///< quads folded away for a flat corner
    std::int64_t mNumCollapsed = 0;
    std::int64_t mNumOpened = 0;
    std::int64_t mNumSwapped = 0;
    /// Doublets still there (held points, or a merge that would turn a quad over).
    std::int64_t mNumDoubletsLeft = 0;
    /// Points whose number of quads is not the ideal one, before and after.
    std::int64_t mNumIrregularBefore = 0;
    std::int64_t mNumIrregularAfter = 0;
    /// The sum of the squared differences.
    std::int64_t mDefectBefore = 0;
    std::int64_t mDefectAfter = 0;
    /// The least corner scaled Jacobian of a quad.
    double mMinQualityBefore = 0.0;
    double mMinQualityAfter = 0.0;
    std::int64_t mIterations = 0;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Clean up the quads of @p rMesh (see the file comment).
 * @throws std::invalid_argument on a mesh without quads, a cell naming a
 *         missing point or a bad option.
 */
MESHIOPLUSPLUS_API CleanQuadsResult clean_quads(const Mesh& rMesh,
                                                const CleanQuadsOptions& rOptions = {});

}  // namespace meshioplusplus
