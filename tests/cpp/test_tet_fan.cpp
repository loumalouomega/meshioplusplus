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
// Whether a narrow edge of a surface forces a flat tetrahedron
// (src/cpp/src/detail/tet_fan.*): never said where a fan without one is at hand, and said
// where the two triangles differ too much for the room between them.

// System includes
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/tet_fan.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"

namespace {

namespace d = meshioplusplus::detail;

const d::Vec3 tfa_a{0.0, 0.0, 0.0}, tfa_b{1.0, 0.0, 0.0};

// `Along` the edge, so `Far` from it, and turned around it by `Deg`.
d::Vec3 tfa_at(double Along, double Far, double Deg) {
    const double a = Deg / d::kTetRadToDeg;
    return {Along, Far * std::cos(a), Far * std::sin(a)};
}

bool tfa_flat(const d::Vec3& rC, const d::Vec3& rD, double Deg, std::int64_t Work = 200000000) {
    std::int64_t work = Work;
    const bool flat =
        d::tet_fan_is_flat(tfa_a, tfa_b, rC, rD, Deg / d::kTetRadToDeg, d::kTetFlatDeg, work);
    // The same from the other end, and the other way around.
    work = Work;
    EXPECT_EQ(flat, d::tet_fan_is_flat(tfa_b, tfa_a, rD, rC, Deg / d::kTetRadToDeg, d::kTetFlatDeg,
                                       work));
    return flat;
}

TEST(TetFan, UnderTwoDegreesThereIsRoomForOneAlone) {
    // The one tetrahedron is as good as its shape.
    EXPECT_FALSE(tfa_flat(tfa_at(0.5, 0.8, 0.0), tfa_at(0.5, 0.8, 1.9), 1.9));
    EXPECT_TRUE(tfa_flat(tfa_at(0.05, 0.1, 0.0), tfa_at(0.95, 0.1, 1.9), 1.9));
}

TEST(TetFan, TrianglesTooUnlikeForTheRoomBetweenThem) {
    // One leans over the one end of the edge, the other over the other end, both low.
    const d::Vec3 c = tfa_at(1.15, 0.0047, 0.0);
    EXPECT_TRUE(tfa_flat(c, tfa_at(0.0, 0.0047, 3.4), 3.4));
    // With enough room, or of the same shape, there is a fan.
    EXPECT_FALSE(tfa_flat(c, tfa_at(0.0, 0.0047, 60.0), 60.0));
    EXPECT_FALSE(tfa_flat(c, tfa_at(1.15, 0.0047, 3.4), 3.4));
    // Out of work nothing is said.
    std::int64_t work = 100;
    EXPECT_FALSE(d::tet_fan_is_flat(tfa_a, tfa_b, c, tfa_at(0.0, 0.0047, 3.4),
                                    3.4 / d::kTetRadToDeg, d::kTetFlatDeg, work));
}

// Fans of good tetrahedra that wander off, so that their ends are far from alike: there
// they are, so none may be said to be impossible.
TEST(TetFan, NeverWhereThereIsAFan) {
    std::mt19937 rng(17);
    const auto unit = [&]() { return static_cast<double>(rng() % 1000000) / 1e6; };
    int fans = 0, unlike = 0;
    for (int round = 0; round < 4000 && fans < 400; ++round) {
        const int cells = 3 + static_cast<int>(rng() % 6);
        double far = std::exp(-6.0 + 8.0 * unit()), along = -1.0 + 3.0 * unit(), turn = 0.0;
        const double wider = 1.2 * (unit() - 0.5), on = 1.5 * (unit() - 0.5);
        const d::Vec3 first = tfa_at(along, far, 0.0);
        const double before = along / far;
        d::Vec3 last = first;
        bool there = true;
        for (int i = 0; i < cells && there; ++i) {
            there = false;
            for (int k = 0; k < 60 && !there; ++k) {
                const double t = turn + 1.0 + 0.15 * unit(),
                             f = far * std::exp(wider + 0.7 * (unit() - 0.5)),
                             a = along + far * (on + 1.2 * (unit() - 0.5));
                const d::Vec3 p = tfa_at(a, f, t);
                if (d::tet_min_dihedral(tfa_a, tfa_b, last, p) < 1.0)
                    continue;
                there = true;
                last = p;
                turn = t;
                far = f;
                along = a;
            }
        }
        if (!there)
            continue;
        ++fans;
        unlike += std::fabs(std::asinh(before) - std::asinh(along / far)) > 1.0 ? 1 : 0;
        std::int64_t work = 20000000;
        EXPECT_FALSE(d::tet_fan_is_flat(tfa_a, tfa_b, first, last, turn / d::kTetRadToDeg,
                                        d::kTetFlatDeg, work))
            << round;
    }
    EXPECT_EQ(fans, 400);
    EXPECT_GT(unlike, 50);
}

// The flat tetrahedron on such an edge counts as forced, unless the edge is one that
// was made by a point put on the surface.
TEST(TetFan, ForcesTheTetrahedronOnTheEdge) {
    // Others on its two other sides, so that no edge of it is sharp in all.
    const std::vector<d::Vec3> points{tfa_a, tfa_b, tfa_at(1.15, 0.0047, 0.0),
                                      tfa_at(0.0, 0.0047, 3.4), d::Vec3{0.5, 0.3, 0.5}};
    const std::vector<std::array<std::int64_t, 4>> tets{{0, 1, 2, 3}, {0, 2, 3, 4}, {1, 2, 3, 4}};
    const std::vector<std::int32_t> component{0, 0, 0};
    const std::vector<std::array<std::int64_t, 3>> surface{{0, 2, 1}, {0, 1, 3}};
    const auto flat = d::tet_flat_cells(points, tets, component, surface);
    ASSERT_EQ(flat[0], 1);
    std::vector<std::uint8_t> kinds = flat;
    d::tet_flat_forced(points, tets, component, surface, 3, kinds);
    EXPECT_EQ(kinds[0], 1);
    d::tet_flat_forced(points, tets, component, surface, 4, kinds);
    EXPECT_EQ(kinds[0], 2);
}

// An edge of a needle 1800 times longer than high beside a triangle that is not: 9.9
// degrees are room for nine tetrahedra, but the cheapest fan takes 10.6. It needs boxes
// so fine that not the whole plane can have them.
TEST(TetFan, ANeedleBesideAWideTriangleNeedsFineBoxes) {
    // The cotangents of the angles at the two ends, of either.
    const auto beside = [](double AtA, double AtB, double Deg) {
        return tfa_at(AtA / (AtA + AtB), 1.0 / (AtA + AtB), Deg);
    };
    const d::Vec3 wide = beside(4.044, 0.06787, 0.0);
    EXPECT_TRUE(tfa_flat(wide, beside(121.2, 1703.0, 9.9), 9.9, 1500000000));
    // Not without the work.
    std::int64_t work = 1000000;
    EXPECT_FALSE(d::tet_fan_is_flat(tfa_a, tfa_b, wide, beside(121.2, 1703.0, 9.9),
                                    9.9 / d::kTetRadToDeg, d::kTetFlatDeg, work));
}

}  // namespace
