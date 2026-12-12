//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

// System includes
#include <cstdint>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/point_kdtree.hpp"

using meshioplusplus::detail::PointKdTree;
using meshioplusplus::detail::Vec3;

namespace {

std::int64_t brute_nearest(const std::vector<Vec3>& rPts, const Vec3& rP) {
    double best_d2 = 1e300;
    std::int64_t best = -1;
    for (std::size_t i = 0; i < rPts.size(); ++i) {
        double d2 = 0.0;
        for (std::size_t d = 0; d < 3; ++d) {
            const double delta = rP[d] - rPts[i][d];
            d2 += delta * delta;
        }
        if (d2 < best_d2) {
            best_d2 = d2;
            best = static_cast<std::int64_t>(i);
        }
    }
    return best;
}

void check(const std::vector<Vec3>& rPts, const std::vector<Vec3>& rQueries) {
    const PointKdTree tree(rPts.size(), [&](std::size_t i) { return rPts[i]; });
    for (const Vec3& q : rQueries)
        EXPECT_EQ(tree.Nearest(q), brute_nearest(rPts, q));
}

}  // namespace

TEST(PointKdTree, EmptyAndSingle) {
    const PointKdTree empty(0, [](std::size_t) { return Vec3{}; });
    EXPECT_EQ(empty.Nearest({0, 0, 0}), -1);
    const PointKdTree one(1, [](std::size_t) { return Vec3{1, 2, 3}; });
    EXPECT_EQ(one.Nearest({9, 9, 9}), 0);
}

TEST(PointKdTree, RandomMatchesBruteForce) {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<Vec3> pts(2000), qs(500);
    for (auto& p : pts)
        p = {u(rng), u(rng), 0.1 * u(rng)};
    for (auto& q : qs)
        q = {3.0 * u(rng), 3.0 * u(rng), u(rng)};
    check(pts, qs);
}

TEST(PointKdTree, TiesResolveToLowestId) {
    // Lattice with many equidistant points and exact duplicates.
    std::vector<Vec3> pts;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            for (int k = 0; k < 6; ++k)
                pts.push_back({double(i), double(j), double(k)});
    for (int i = 0; i < 20; ++i)
        pts.push_back({2.0, 2.0, 2.0});
    std::vector<Vec3> qs;
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 12; ++j)
            qs.push_back({0.5 * i, 0.5 * j, 2.5});
    check(pts, qs);
}
