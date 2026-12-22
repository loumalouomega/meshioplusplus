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
 * @file detail/point_patterns.hpp
 * @brief The rectangular grids, rows and equally spaced circles a set of
 * planar points is made of -- the hole patterns of `recognize_holes`.
 *
 * A pattern is **sites**, not a cloud: every member is on a site of its own.
 *
 *  - **Grid.** `o + i p u + j q v`, `u` and `v` orthonormal, at least 2 x 2, or
 *    one row of at least 3. A lattice only appears through its extent: `i` and
 *    `j` start at 0 and their steps have no common divisor.
 *  - **Circle.** `c + r (cos, sin)(phi + 2 pi k / n)`, at least 3 sites.
 *
 * Candidates come from pairs (grid) and triples (circle) of near neighbours,
 * are grown over the points and refined by Gauss-Newton. A member must lie
 * within the tolerance of its site in the pattern fitted to the **other**
 * members, so a displaced point is not hidden by the fit bending towards it; the
 * worst is dropped until all pass. A pattern with missing sites is kept only
 * with four members or more and at most a quarter of its sites missing.
 *
 * The pattern with the most members wins (then the fewest missing sites, then
 * the grid), its points are taken out, and the rest are searched again. When a
 * grid and a circle explain the same points (a square), both are given.
 *
 * Every loop follows the order of the points, so an input sorted by position
 * gives one answer whatever its original order. Serial.
 *
 * A **core-private** header (the `lsq_fit.hpp` precedent): nothing installed
 * names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <vector>

namespace meshioplusplus::detail {

using PatternPoint = std::array<double, 2>;

/// A rectangular grid, or one row (`mCount[1] == 1`, `mPitch[1] == 0`).
struct PointGrid {
    std::array<int, 2> mCount{0, 0};  ///< sites along `mU` and `mV`
    std::array<double, 2> mPitch{0.0, 0.0};
    PatternPoint mOrigin{0.0, 0.0};  ///< site (0, 0)
    PatternPoint mU{1.0, 0.0};       ///< `mV` is `mU` turned by +90 degrees
    PatternPoint mV{0.0, 1.0};
};

/// Equally spaced sites on a circle, counter-clockwise from `mPhase`.
struct PointCircle {
    int mCount = 0;
    double mRadius = 0.0;
    PatternPoint mCentre{0.0, 0.0};
    double mPhase = 0.0;  ///< the angle of site 0, in `[0, 2 pi / mCount)`
};

/// A point that is no member but lies nearest a missing site.
struct PatternOutlier {
    std::size_t mPoint = 0;
    std::size_t mSite = 0;
    double mDistance = 0.0;
};

/// One pattern. A grid's site `(i, j)` is numbered `i + j * mCount[0]`.
struct PointPattern {
    bool mIsGrid = false;
    bool mIsCircle = false;  ///< with `mIsGrid`: both explain the same points
    PointGrid mGrid;
    PointCircle mCircle;
    std::vector<std::size_t> mMembers;  ///< point indices, by site (the grid's when both)
    std::vector<std::size_t> mSites;    ///< the site of each member
    std::vector<std::size_t> mMissing;  ///< sites with no member
    std::vector<PatternOutlier> mOutliers;
    double mResidual = 0.0;  ///< the largest distance of a member from its site

    /// The position of a site (the grid's when both).
    PatternPoint SitePoint(std::size_t Site) const;
    /// The least distance between two neighbouring sites.
    double Spacing() const;
};

/**
 * @brief The patterns among @p rPoints, best first.
 * @param Tolerance the largest distance of a member from its site; > 0. A pattern
 *        whose sites are closer than four times this is not looked for.
 */
std::vector<PointPattern> find_point_patterns(const std::vector<PatternPoint>& rPoints,
                                              double Tolerance);

}  // namespace meshioplusplus::detail
