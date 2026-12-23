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
// The 3-D Delaunay kernel (detail/dt3d.hpp): the empty-sphere property by
// brute force and by facets, uniqueness under a shuffled input, the queries.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/dt3d.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"

namespace {

using meshioplusplus::detail::Dt3d;
using meshioplusplus::detail::insphere;
using meshioplusplus::detail::orient3d;
using meshioplusplus::detail::Vec3;
using Points = std::vector<Vec3>;
using Tets = std::vector<std::array<std::int64_t, 4>>;

const double* dt_at(const Points& rP, std::int64_t I) {
    return rP[static_cast<std::size_t>(I)].data();
}

double dt_unit(std::mt19937_64& rG) {
    return static_cast<double>(rG() >> 11) * 0x1p-53;
}

Points dt_random(std::size_t N, unsigned Seed) {
    std::mt19937_64 g(Seed);
    Points p(N);
    for (Vec3& q : p)
        q = {dt_unit(g), dt_unit(g), dt_unit(g)};
    return p;
}

Points dt_grid(int N, double Step) {
    Points p;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k)
                p.push_back({i * Step, j * Step, k * Step});
    return p;
}

/// Integer points on one sphere: exactly cospherical.
Points dt_cospherical() {
    Points p;
    for (int x = -25; x <= 25; ++x)
        for (int y = -25; y <= 25; ++y)
            for (int z = -25; z <= 25; ++z)
                if (x * x + y * y + z * z == 625)
                    p.push_back({double(x), double(y), double(z)});
    return p;
}

Points dt_near_coplanar(std::size_t N) {
    Points p = dt_random(N, 5);
    for (Vec3& q : p)
        q[2] *= 1e-12;
    return p;
}

Points dt_clustered(std::size_t N) {
    Points p = dt_random(N, 6);
    for (std::size_t i = 0; i < N; ++i) {
        const double b = static_cast<double>(i % 5), c = static_cast<double>(i % 3);
        p[i] = {b + 1e-6 * p[i][0], b * b + 1e-6 * p[i][1], c + 1e-6 * p[i][2]};
    }
    return p;
}

/// The volume, every tetrahedron positive in the usual orientation.
double dt_volume(const Points& rP, const Tets& rT) {
    double v = 0.0;
    for (const auto& t : rT) {
        const double o =
            -orient3d(dt_at(rP, t[0]), dt_at(rP, t[1]), dt_at(rP, t[2]), dt_at(rP, t[3]));
        EXPECT_GT(o, 0.0);
        v += o / 6.0;
    }
    return v;
}

/// The structure: links go back, cells across a facet share it, the ghosts
/// close the hull, and across each facet the empty sphere holds (which, for
/// every facet, makes it hold everywhere: Delaunay's lemma).
void dt_check_structure(const Dt3d& rDt) {
    for (Dt3d::Cell c = 0; c < rDt.NumSlots(); ++c) {
        if (!rDt.Alive(c))
            continue;
        const Dt3d::Tet& v = rDt.Vertices(c);
        for (int k = 0; k < 4; ++k) {
            const Dt3d::Cell n = rDt.Neighbour(c, k);
            ASSERT_TRUE(rDt.Alive(n));
            const Dt3d::Tet& w = rDt.Vertices(n);
            int back = -1, shared = 0;
            for (int j = 0; j < 4; ++j) {
                if (rDt.Neighbour(n, j) == c)
                    back = j;
                shared += std::count(v.begin(), v.end(), w[static_cast<std::size_t>(j)]) > 0;
            }
            ASSERT_GE(back, 0);
            ASSERT_EQ(shared, 3);
            if (rDt.Ghost(c) || rDt.Ghost(n))
                continue;
            const auto at = [&](Dt3d::Vertex V) { return rDt.Point(V).data(); };
            ASSERT_LE(insphere(at(v[0]), at(v[1]), at(v[2]), at(v[3]),
                               at(w[static_cast<std::size_t>(back)])),
                      0.0);
        }
    }
}

/// No point strictly inside any circumsphere, by brute force.
void dt_check_empty(const Points& rP, const Tets& rT) {
    for (const auto& t : rT)
        for (std::size_t i = 0; i < rP.size(); ++i)
            ASSERT_LE(insphere(dt_at(rP, t[1]), dt_at(rP, t[0]), dt_at(rP, t[2]), dt_at(rP, t[3]),
                               rP[i].data()),
                      0.0)
                << "point " << i;
}

/// The tetrahedra of a shuffled copy, in the ids of the original.
Tets dt_shuffled(const Points& rP, unsigned Seed) {
    std::vector<std::size_t> perm(rP.size());
    std::iota(perm.begin(), perm.end(), std::size_t{0});
    std::mt19937_64 g(Seed);
    for (std::size_t i = perm.size(); i > 1; --i)
        std::swap(perm[i - 1], perm[g() % i]);
    Points q(rP.size());
    for (std::size_t i = 0; i < perm.size(); ++i)
        q[i] = rP[perm[i]];
    Dt3d dt;
    EXPECT_TRUE(dt.Build(q));
    Tets out = dt.CanonicalTets();
    for (auto& t : out) {
        for (auto& v : t)
            v = static_cast<std::int64_t>(perm[static_cast<std::size_t>(v)]);
        std::sort(t.begin(), t.end());
    }
    std::sort(out.begin(), out.end());
    return out;
}

Tets dt_sorted(Tets T) {
    for (auto& t : T)
        std::sort(t.begin(), t.end());
    std::sort(T.begin(), T.end());
    return T;
}

void dt_check_all(const Points& rP, bool Brute) {
    Dt3d dt;
    ASSERT_TRUE(dt.Build(rP));
    dt_check_structure(dt);
    const Tets t = dt.CanonicalTets();
    ASSERT_FALSE(t.empty());
    EXPECT_TRUE(std::is_sorted(t.begin(), t.end()));
    (void)dt_volume(rP, t);
    if (Brute)
        dt_check_empty(rP, t);
    const Tets want = dt_sorted(t);
    for (const unsigned seed : {1u, 2u})
        EXPECT_EQ(dt_shuffled(rP, seed), want) << "the order of the input changed the result";
}

}  // namespace

TEST(Dt3d, RandomPointsAreDelaunay) {
    dt_check_all(dt_random(2000, 1), true);
}

TEST(Dt3d, GridsAreDelaunayWithoutFlatCells) {
    dt_check_all(dt_grid(8, 1.0), true);
    dt_check_all(dt_grid(7, 0.1), true);
    // The volume of a grid is the cube's: no cell overlaps, none is missing.
    Dt3d dt;
    const Points p = dt_grid(12, 1.0);
    ASSERT_TRUE(dt.Build(p));
    EXPECT_NEAR(dt_volume(p, dt.CanonicalTets()), 11.0 * 11.0 * 11.0, 1e-9);
}

TEST(Dt3d, CosphericalPointsAreDelaunayWithoutFlatCells) {
    const Points p = dt_cospherical();
    ASSERT_GT(p.size(), 100u);
    dt_check_all(p, true);
    // The corners of a cube: exactly cospherical, and coplanar by fours.
    dt_check_all(dt_grid(2, 1.0), true);
}

TEST(Dt3d, NearCoplanarPointsAreDelaunay) {
    dt_check_all(dt_near_coplanar(2000), true);
}

TEST(Dt3d, ClusteredPointsAreDelaunay) {
    dt_check_all(dt_clustered(600), true);
    dt_check_all(dt_clustered(2000), false);
}

TEST(Dt3d, ManyPointsPassTheFacetTest) {
    dt_check_all(dt_random(30000, 9), false);
}

// Small integer sets: duplicates, collinear and coplanar subsets, everything
// degenerate at once.
TEST(Dt3d, SmallDegenerateSets) {
    std::mt19937_64 g(17);
    int built = 0;
    for (int trial = 0; trial < 400; ++trial) {
        const std::size_t n = 4 + g() % 24;
        const std::uint64_t side = 2 + g() % 3;
        Points p(n);
        for (Vec3& q : p)
            q = {double(g() % side), double(g() % side), double(g() % side)};
        Dt3d dt;
        if (!dt.Build(p))
            continue;
        ++built;
        dt_check_structure(dt);
        const Tets t = dt.CanonicalTets();
        (void)dt_volume(p, t);
        dt_check_empty(p, t);
        Points distinct = p;
        std::sort(distinct.begin(), distinct.end());
        distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
        EXPECT_EQ(static_cast<std::size_t>(dt.NumVertices()), distinct.size());
        EXPECT_EQ(static_cast<std::size_t>(dt.NumDuplicates()), n - distinct.size());
    }
    EXPECT_GT(built, 200);
}

// Ranks choose among the Delaunay tetrahedralizations of cospherical points:
// the coordinates' own order is the default, and any other gives one too.
TEST(Dt3d, RanksBreakTheTies) {
    const Points p = dt_grid(5, 1.0);
    std::vector<std::size_t> order(p.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(),
              [&](std::size_t A, std::size_t B) { return p[A] < p[B]; });
    std::vector<std::int64_t> ranks(p.size());
    for (std::size_t i = 0; i < order.size(); ++i)
        ranks[order[i]] = static_cast<std::int64_t>(i);
    Dt3d plain, same, other;
    ASSERT_TRUE(plain.Build(p));
    ASSERT_TRUE(same.Build(p, ranks));
    EXPECT_EQ(plain.CanonicalTets(), same.CanonicalTets());
    std::mt19937_64 g(3);
    std::shuffle(ranks.begin(), ranks.end(), g);
    ASSERT_TRUE(other.Build(p, ranks));
    dt_check_structure(other);
    const Tets t = other.CanonicalTets();
    dt_check_empty(p, t);
    EXPECT_NEAR(dt_volume(p, t), 64.0, 1e-9);
    EXPECT_NE(t, plain.CanonicalTets());
}

TEST(Dt3d, TheFirstOfCoincidentPointsStays) {
    Points p = dt_grid(3, 1.0);
    const std::size_t n = p.size();
    p.insert(p.end(), p.begin(), p.begin() + static_cast<std::ptrdiff_t>(n));
    Dt3d dt;
    ASSERT_TRUE(dt.Build(p));
    EXPECT_EQ(dt.NumDuplicates(), static_cast<std::int64_t>(n));
    for (const auto& t : dt.CanonicalTets())
        for (const std::int64_t v : t)
            EXPECT_LT(v, static_cast<std::int64_t>(n));
    for (std::size_t i = 0; i < n; ++i)
        EXPECT_EQ(dt.VertexOf(i), dt.VertexOf(i + n));
}

TEST(Dt3d, PointsWithoutVolumeAreRefused) {
    Dt3d dt;
    EXPECT_FALSE(dt.Build({}));
    EXPECT_FALSE(dt.Build(Points(10, Vec3{1, 2, 3})));
    EXPECT_FALSE(dt.Build({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}, {4, 4, 4}}));
    Points plane;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            plane.push_back({double(i), double(j), double(i + 2 * j)});
    EXPECT_FALSE(dt.Build(plane));
    plane.push_back({0, 0, 0x1p-40});
    EXPECT_TRUE(dt.Build(plane));
}

TEST(Dt3d, InsertingOneByOneEqualsBuilding) {
    Points p = dt_grid(5, 1.0);
    const Points more = dt_random(100, 3);
    for (const Vec3& q : more)
        p.push_back({6.0 * q[0] - 1.0, 6.0 * q[1] - 1.0, 6.0 * q[2] - 1.0});
    Dt3d whole;
    ASSERT_TRUE(whole.Build(p));
    const auto shape = [&](const Dt3d& rDt) {
        std::vector<std::array<Vec3, 4>> out;
        for (Dt3d::Cell c = 0; c < rDt.NumSlots(); ++c) {
            if (!rDt.Kept(c))
                continue;
            std::array<Vec3, 4> x{};
            for (std::size_t k = 0; k < 4; ++k)
                x[k] = rDt.Point(rDt.Vertices(c)[k]);
            std::sort(x.begin(), x.end());
            out.push_back(x);
        }
        std::sort(out.begin(), out.end());
        return out;
    };
    Dt3d grown;
    ASSERT_TRUE(grown.Build(Points(p.begin(), p.begin() + 60)));
    for (std::size_t i = 60; i < p.size(); ++i) {
        // The cavity is what the insertion removes.
        const std::vector<Dt3d::Cell> hole = grown.Cavity(p[i]);
        ASSERT_FALSE(hole.empty());
        std::vector<Dt3d::Tet> gone;
        for (const Dt3d::Cell c : hole)
            gone.push_back(grown.Vertices(c));
        const Dt3d::Vertex v = grown.Insert(p[i]);
        EXPECT_EQ(grown.Point(v), p[i]);
        EXPECT_EQ(grown.InputOf(v), -1);
        for (const Dt3d::Cell c : grown.Star(v)) {
            const Dt3d::Tet& w = grown.Vertices(c);
            EXPECT_EQ(std::count(w.begin(), w.end(), v), 1);
        }
        EXPECT_TRUE(grown.Cavity(p[i]).empty());
        EXPECT_EQ(grown.Insert(p[i]), v);
    }
    EXPECT_EQ(shape(grown), shape(whole));
}

TEST(Dt3d, StarsHoldEveryCellOfAVertex) {
    Dt3d dt;
    ASSERT_TRUE(dt.Build(dt_random(300, 4)));
    std::vector<std::vector<Dt3d::Cell>> want(static_cast<std::size_t>(dt.NumVertices()));
    for (Dt3d::Cell c = 0; c < dt.NumSlots(); ++c)
        if (dt.Alive(c))
            for (const Dt3d::Vertex v : dt.Vertices(c))
                if (v != Dt3d::kInfinite)
                    want[static_cast<std::size_t>(v)].push_back(c);
    for (std::size_t v = 0; v < want.size(); ++v)
        EXPECT_EQ(dt.Star(static_cast<Dt3d::Vertex>(v)), want[v]);
}

TEST(Dt3d, RemovedCellsLeaveTheResultButNotTheStructure) {
    Dt3d dt;
    const Points p = dt_random(200, 8);
    ASSERT_TRUE(dt.Build(p));
    const std::size_t all = dt.CanonicalTets().size();
    std::vector<std::uint8_t> mask(static_cast<std::size_t>(dt.NumSlots()), 0);
    std::size_t gone = 0;
    for (Dt3d::Cell c = 0; c < dt.NumSlots(); ++c)
        if (dt.Kept(c)) {
            double r2 = 0.0;
            const Vec3 o = dt.Circumcentre(c, &r2);
            for (const Dt3d::Vertex v : dt.Vertices(c)) {
                const Vec3& q = dt.Point(v);
                EXPECT_NEAR(std::hypot(q[0] - o[0], q[1] - o[1], q[2] - o[2]), std::sqrt(r2),
                            1e-6 * std::sqrt(r2));
            }
            if (r2 > 0.04) {
                mask[static_cast<std::size_t>(c)] = 1;
                ++gone;
            }
        }
    ASSERT_GT(gone, 0u);
    dt.Remove(mask);
    EXPECT_EQ(dt.CanonicalTets().size(), all - gone);
    dt_check_structure(dt);
    dt.Insert({0.5, 0.5, 0.5});
    dt_check_structure(dt);
}
