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


#pragma once

/**
 * @file detail/point_kdtree.hpp
 * @brief Flat, array-backed 3-D KD-tree answering exact nearest-point queries
 * with the tie-break of `interpolate`: smallest squared distance
 * (`dx*dx + dy*dy + dz*dz`, in that order), then the lowest point id.
 *
 * Median-split implicit tree: node `m` of a range `[lo, hi)` sits at
 * `m = (lo + hi) / 2`, the split axis is the widest extent of the range, and
 * the coordinates and ids are stored in tree order (one allocation each).
 * Unlike a bucket grid, the query cost does not depend on the gap between
 * query and source (graded meshes, mismatched domains). Queries are const and
 * may run concurrently.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {
namespace detail {

class PointKdTree {
public:
    PointKdTree() = default;

    /// Index @p N points; @p rCoord maps `std::size_t i` to a `Vec3`.
    template <class TCoord>
    PointKdTree(std::size_t N, TCoord&& rCoord) : mIds(N), mXyz(3 * N), mAxis(N, 0) {
        std::vector<Vec3> pts(N);
        for (std::size_t i = 0; i < N; ++i) {
            pts[i] = rCoord(i);
            mIds[i] = static_cast<std::int64_t>(i);
        }
        Build(pts, 0, N);
        for (std::size_t k = 0; k < N; ++k)
            for (std::size_t d = 0; d < 3; ++d)
                mXyz[3 * k + d] = pts[static_cast<std::size_t>(mIds[k])][d];
    }

    /// Id of the point nearest to @p rP (lowest id on ties); -1 when empty.
    std::int64_t Nearest(const Vec3& rP) const {
        double best_d2 = std::numeric_limits<double>::infinity();
        std::int64_t best = -1;
        Search(rP, 0, mIds.size(), best_d2, best);
        return best;
    }

private:
    void Build(const std::vector<Vec3>& rPts, std::size_t Lo, std::size_t Hi) {
        // Iterative over the larger side would do; depth is log2(N).
        if (Hi - Lo <= 1)
            return;
        double lo[3] = {std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::infinity(),
                        std::numeric_limits<double>::infinity()};
        double hi[3] = {-lo[0], -lo[1], -lo[2]};
        for (std::size_t k = Lo; k < Hi; ++k) {
            const Vec3& p = rPts[static_cast<std::size_t>(mIds[k])];
            for (std::size_t d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
        std::size_t axis = 0;
        for (std::size_t d = 1; d < 3; ++d)
            if (hi[d] - lo[d] > hi[axis] - lo[axis])
                axis = d;
        const std::size_t mid = (Lo + Hi) / 2;
        std::nth_element(mIds.begin() + static_cast<std::ptrdiff_t>(Lo),
                         mIds.begin() + static_cast<std::ptrdiff_t>(mid),
                         mIds.begin() + static_cast<std::ptrdiff_t>(Hi),
                         [&](std::int64_t a, std::int64_t b) {
                             const double x = rPts[static_cast<std::size_t>(a)][axis];
                             const double y = rPts[static_cast<std::size_t>(b)][axis];
                             return x < y || (x == y && a < b);
                         });
        mAxis[mid] = static_cast<unsigned char>(axis);
        Build(rPts, Lo, mid);
        Build(rPts, mid + 1, Hi);
    }

    void Search(const Vec3& rP, std::size_t Lo, std::size_t Hi, double& rBestD2,
                std::int64_t& rBest) const {
        while (Lo < Hi) {
            const std::size_t mid = (Lo + Hi) / 2;
            const double* q = &mXyz[3 * mid];
            double d2 = 0.0;
            for (std::size_t d = 0; d < 3; ++d) {
                const double delta = rP[d] - q[d];
                d2 += delta * delta;
            }
            const std::int64_t id = mIds[mid];
            if (d2 < rBestD2 || (d2 == rBestD2 && id < rBest)) {
                rBestD2 = d2;
                rBest = id;
            }
            if (Hi - Lo == 1)
                return;
            const std::size_t axis = mAxis[mid];
            const double diff = rP[axis] - q[axis];
            // Points equal to the split value may lie on either side, so the
            // far side is skipped only when its plane is strictly farther.
            const bool left_first = diff < 0.0;
            const std::size_t nlo = left_first ? Lo : mid + 1;
            const std::size_t nhi = left_first ? mid : Hi;
            const std::size_t flo = left_first ? mid + 1 : Lo;
            const std::size_t fhi = left_first ? Hi : mid;
            Search(rP, nlo, nhi, rBestD2, rBest);
            if (diff * diff > rBestD2)
                return;
            Lo = flo;
            Hi = fhi;
        }
    }

    std::vector<std::int64_t> mIds;
    std::vector<double> mXyz;
    std::vector<unsigned char> mAxis;
};

}  // namespace detail
}  // namespace meshioplusplus
