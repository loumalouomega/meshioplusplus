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
 * @file detail/solid_corners.hpp
 * @brief The range of the scaled Jacobians at the corners of a linear solid:
 * what tells a mirrored cell from a tangled one (`diagnose`,
 * `fix_cell_orientation`).
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <numbers>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "fem_kernels.hpp"

namespace meshioplusplus::detail {

/// A corner whose three edges span less than this (of a cube corner's 1) is flat:
/// it has no sign, so rounding does not make a cell tangled.
inline constexpr double kFlatCorner = 1e-12;

struct SolidCorners {
    bool mKnown = false;  ///< the corner count is that of a linear solid
    double mLeast = 0.0;
    double mMost = 0.0;

    /// Some corners are the right way round and others are not.
    bool IsTangled() const { return mKnown && mLeast < -kFlatCorner && mMost > kFlatCorner; }
    /// Every corner that has a sign has the wrong one.
    bool IsMirrored() const { return mKnown && mLeast < -kFlatCorner && !(mMost > kFlatCorner); }
};

/// The corner frames of the four linear solids, each scaled so that the ideal
/// cell gives 1 (`compute_quality`'s scaled Jacobian).
inline SolidCorners solid_corners(const Vec3* pP, std::size_t Corners) {
    SolidCorners out;
    const auto corner = [&](int At, int A, int B, int C, double Scale) {
        const double j =
            Scale * corner_jacobian_ratio(vec3_sub(pP[A], pP[At]), vec3_sub(pP[B], pP[At]),
                                          vec3_sub(pP[C], pP[At]), 0.0);
        out.mLeast = out.mKnown ? std::min(out.mLeast, j) : j;
        out.mMost = out.mKnown ? std::max(out.mMost, j) : j;
        out.mKnown = true;
    };
    constexpr double root2 = std::numbers::sqrt2;
    constexpr double wedge = 2.0 / std::numbers::sqrt3;
    switch (Corners) {
        case 4:
            corner(0, 1, 2, 3, root2);
            corner(1, 2, 0, 3, root2);
            corner(2, 0, 1, 3, root2);
            corner(3, 0, 2, 1, root2);
            break;
        case 5:  // the base corners; the apex has four edges and no frame
            for (int i = 0; i < 4; ++i)
                corner(i, (i + 1) % 4, (i + 3) % 4, 4, root2);
            break;
        case 6:
            for (int i = 0; i < 6; ++i)
                corner(i, kWedgeCornerEdges[i][0], kWedgeCornerEdges[i][1], kWedgeCornerEdges[i][2],
                       wedge);
            break;
        case 8:
            for (int i = 0; i < 8; ++i)
                corner(i, kHexCornerEdges[i][0], kHexCornerEdges[i][1], kHexCornerEdges[i][2], 1.0);
            break;
        default:
            break;
    }
    return out;
}

}  // namespace meshioplusplus::detail
