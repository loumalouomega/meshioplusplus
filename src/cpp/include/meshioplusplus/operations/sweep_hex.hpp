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
 * @file operations/sweep_hex.hpp
 * @brief Fill a sweepable solid with hexahedra and wedges between two matching
 * caps (roadmap 16.3): the Cooper scheme's submapping contract (T. D. Blacker,
 * "The Cooper Tool", 5th IMR, 1996; M. L. Staten, S. A. Canann and S. J. Owen,
 * "BMSweep: Locating interior nodes during sweeping", Eng. Comput. 15, 1999).
 *
 * The input is a skin of triangles and quads: a *source* cap, a *target* cap and
 * between them a *wall* of quads in layers. `extrude` and `sweep_path` move a
 * profile where they are told; here the wall says how many layers there are and
 * where their rims lie, and both caps may be curved, tilted or scaled.
 *
 *  1. **Wall.** From every loop of the source's rim (outer and holes) the quads
 *     are walked layer by layer. Every loop must reach the target's rim, all
 *     after the same number of layers; a face that is not a quad, or a point
 *     where the layers do not meet, is refused by name.
 *  2. **Caps.** The target's cells are matched to the source's from the rim
 *     inwards. Where they do not match (or `mTargetRegion` is empty, or
 *     `mCopyTarget`), the source's cells are copied onto the target surface,
 *     its points placed as below and projected to it.
 *  3. **Inner points.** A point inside the caps is a mean-value-coordinate
 *     average of its neighbours (M. S. Floater, 2003), so its place in a layer
 *     follows from that layer's rims by a linear solve; what the averages miss
 *     on a curved cap is added turned and scaled with the rim. The placements
 *     from the source and from the target are blended by the arc length
 *     travelled, and are exact at each.
 *  4. **Cells.** A source quad gives `hexahedron` cells and a triangle `wedge`
 *     cells, one per layer. If one comes out with a corner that is not
 *     positive, `untangle` moves the inner points (`mUntangle`).
 *
 * The input's points keep their numbers when the target matched; a copied
 * target's unused points are removed. Every `Cell` region of the skin becomes a
 * `Side` region of the same name on the solids' faces; one other than the source
 * that holds source cells also becomes a `Cell` region of the solids swept from
 * them. Cell data comes from the source cell; floating-point point data is
 * blended between the caps. With `mRecordLayers`, the Int32 cell data
 * `sweep_hex:layer` is 1 to the number of layers.
 *
 * Deterministic.
 *
 * @see doc/sweep_hex.md, doc/sweep_hex_plan.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Cell data (Int32): a cell's layer from the source, with `mRecordLayers`.
inline constexpr const char* kSweepHexLayerName = "sweep_hex:layer";

/// Options for `sweep_hex`.
struct SweepHexOptions {
    /// The `Cell` region of the source cap.
    std::string mSourceRegion = "source";
    /// The `Cell` region of the target cap; empty when the target is open.
    std::string mTargetRegion = "target";
    /// The `Cell` region of the wall; empty takes every other surface cell.
    std::string mWallRegion;
    /// Put the source's cells on the target even where its own match.
    bool mCopyTarget = false;
    /// Run `untangle` when a cell has a corner that is not positive.
    bool mUntangle = true;
    /// Attach `sweep_hex:layer`.
    bool mRecordLayers = false;
    /// Refuse a sweep of more cells; non-positive disables the budget.
    std::int64_t mMaxCells = 20000000;
};

/// What `sweep_hex` built.
struct SweepHexResult {
    Mesh mMesh;
    std::int64_t mNumLayers = 0;
    std::int64_t mNumLoops = 0;  ///< loops of the source's rim
    std::int64_t mNumHexahedra = 0;
    std::int64_t mNumWedges = 0;
    std::int64_t mNumNewPoints = 0;  ///< points added
    /// The source's cells were copied onto the target.
    bool mTargetCopied = false;
    /// Cells with a corner that is not positive, as placed and at the end.
    std::int64_t mNumInvertedPlaced = 0;
    std::int64_t mNumInverted = 0;
    /// The least corner scaled Jacobian (1 for a right prism) at the end.
    double mMinScaledJacobian = 0.0;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Sweep the solid inside @p rSkin (see the file comment).
 * @throws std::invalid_argument on an unknown or empty region, a cell that is
 *         not a triangle or a quad, a source without a rim or meeting itself, a
 *         wall that is not layers of quads from rim to rim, a target whose rim
 *         the wall does not reach, or an exceeded budget.
 */
MESHIOPLUSPLUS_API SweepHexResult sweep_hex(const Mesh& rSkin,
                                            const SweepHexOptions& rOptions = {});

}  // namespace meshioplusplus
