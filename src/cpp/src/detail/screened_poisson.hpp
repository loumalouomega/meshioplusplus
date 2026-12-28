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
 * @file detail/screened_poisson.hpp
 * @brief Screened Poisson surface reconstruction (Kazhdan and Hoppe, ACM TOG
 * 32(3), 2013) on a linear octree that is fine where the samples are dense.
 *
 * The indicator function of the solid, -1/2 inside and +1/2 outside, is the
 * function whose gradient comes nearest the samples' normals, spread over the
 * area each stands for, and that is zero at the samples (the screening). It is
 * sought among the continuous functions that are trilinear on every leaf of a
 * 2:1-balanced octree: a hanging corner takes the mean of the corners of the
 * larger leaf it lies on. On the box around, 1.25 times the samples', it is
 * +1/2, so the surface is closed and stays in the box.
 *
 * The trees cut off at each coarser level give nested spaces, so the same
 * assembly on each of them is a multigrid hierarchy; one symmetric V-cycle with
 * Chebyshev smoothing preconditions the conjugate gradients. The level set
 * through the samples is contoured by `dual_octree_contour`, without cracks and
 * manifold.
 *
 * A **core-private** header: nothing installed names it. Every sum runs in a
 * fixed order, so the result is the same on every backend and thread count.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "point_knn.hpp"

namespace meshioplusplus::detail {

/// How `screened_poisson` reconstructs.
struct ScreenedPoissonOptions {
    /// The deepest level a leaf may have, the box being level 0.
    std::int32_t mDepth = 8;
    /// The weight of the samples' positions against their normals.
    double mPointWeight = 4.0;
    /// The samples a leaf's face stands for, about.
    double mSamplesPerNode = 1.5;
    /// The most leaves the tree may have.
    std::int64_t mMaxLeaves = 20'000'000;
};

/// The reconstructed surface.
struct ScreenedPoissonResult {
    std::vector<Vec3> mPoints;
    /// Wound so that the normals point the way the samples' do.
    std::vector<std::array<std::int64_t, 3>> mTriangles;
    std::int64_t mNumLeaves = 0;
    std::int64_t mNumCorners = 0;
    /// The deepest level used, and the edge of its leaves.
    std::int32_t mDepth = 0;
    double mCellSize = 0.0;
    /// The value contoured: the mean over the samples.
    double mIsoValue = 0.0;
    std::int64_t mIterations = 0;
};

/**
 * @brief Reconstruct the surface of the samples @p rCloud.
 * @param rNormals a unit normal per sample.
 * @param rAreas the area of the surface each sample stands for.
 */
ScreenedPoissonResult screened_poisson(const PointKnn& rCloud, const std::vector<Vec3>& rNormals,
                                       const std::vector<double>& rAreas,
                                       const ScreenedPoissonOptions& rOptions);

}  // namespace meshioplusplus::detail
