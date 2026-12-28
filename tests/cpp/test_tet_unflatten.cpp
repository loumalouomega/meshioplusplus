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

// Flat tetrahedra: which of them the surface forces (`tet_flat_cells`), and the
// ones it does not cleared (src/cpp/src/detail/tet_unflatten.*). The meshes are
// Delaunay tetrahedra of a cube with rows of points close to its edges, as the
// native mesher leaves them, and small surfaces through `tetrahedralize`.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numbers>
#include <random>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/dt3d.hpp"
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"
#include "../../src/cpp/src/detail/tet_unflatten.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"

namespace {

namespace mio = meshioplusplus;
namespace d = meshioplusplus::detail;

using TufTet = std::array<std::int64_t, 4>;
using TufTri = std::array<std::int64_t, 3>;

const d::Vec3& tuf_at(const d::TetPlc::Result& rM, std::int64_t V) {
    return rM.mPoints[static_cast<std::size_t>(V)];
}

std::int64_t tuf_flat(const d::TetPlc::Result& rM, std::uint8_t Kind) {
    const auto flat = d::tet_flat_cells(rM.mPoints, rM.mTets, rM.mComponent, rM.mTriangles);
    return std::count(flat.begin(), flat.end(), Kind);
}

double tuf_volume(const d::TetPlc::Result& rM) {
    double sum = 0.0;
    for (const TufTet& t : rM.mTets) {
        const d::Vec3 &a = tuf_at(rM, t[0]), &b = tuf_at(rM, t[1]), &c = tuf_at(rM, t[2]),
                      &e = tuf_at(rM, t[3]);
        EXPECT_LT(d::orient3d(a.data(), b.data(), c.data(), e.data()), 0.0);  // positive
        sum += d::tet_volume6(a, b, c, e) / 6.0;
    }
    return sum;
}

// The facets with the number of cells on each.
std::map<TufTri, int> tuf_facets(const std::vector<TufTet>& rTets) {
    std::map<TufTri, int> out;
    for (const TufTet& t : rTets)
        for (std::size_t k = 0; k < 4; ++k) {
            TufTri f{t[(k + 1) % 4], t[(k + 2) % 4], t[(k + 3) % 4]};
            std::sort(f.begin(), f.end());
            ++out[f];
        }
    return out;
}

// The unit cube, a point in the middle of each side of it, and inside: random
// points, and rows of them close to four of the edges.
d::TetPlc::Result tuf_cube(int Random, int Row, double Off) {
    std::vector<d::Vec3> points;
    for (int c = 0; c < 8; ++c)
        points.push_back({1.0 * (c & 1), 1.0 * (c >> 1 & 1), 1.0 * (c >> 2 & 1)});
    for (std::size_t k = 0; k < 3; ++k)
        for (const double s : {0.0, 1.0}) {
            d::Vec3 p{0.5, 0.5, 0.5};
            p[k] = s;
            points.push_back(p);
        }
    std::mt19937 rng(7);
    const auto unit = [&]() { return 0.1 + 0.8 * static_cast<double>(rng() % 100000) / 1e5; };
    for (int i = 0; i < Random; ++i) {
        const double x = unit(), y = unit(), z = unit();
        points.push_back({x, y, z});
    }
    for (int i = 0; i < Row; ++i)
        for (int e = 0; e < 4; ++e) {
            const double z = (i + 1.0) / (Row + 1.0), o = Off * (1.0 + 0.1 * unit());
            points.push_back({(e & 1) != 0 ? 1.0 - o : o, (e & 2) != 0 ? 1.0 - 2.0 * o : o, z});
        }
    d::Dt3d dt;
    EXPECT_TRUE(dt.Build(points));
    d::TetPlc::Result m;
    m.mPoints = points;
    m.mTets = dt.CanonicalTets();
    for (TufTet& t : m.mTets) {
        const d::Vec3 &a = tuf_at(m, t[0]), &b = tuf_at(m, t[1]), &c = tuf_at(m, t[2]),
                      &e = tuf_at(m, t[3]);
        if (d::orient3d(a.data(), b.data(), c.data(), e.data()) > 0.0)
            std::swap(t[0], t[1]);
    }
    m.mComponent.assign(m.mTets.size(), 0);
    for (const auto& [f, n] : tuf_facets(m.mTets))
        if (n == 1)
            m.mTriangles.push_back(f);
    return m;
}

mio::Mesh tuf_mesh(const std::vector<d::Vec3>& rX, const std::vector<TufTri>& rT) {
    mio::Mesh m;
    mio::NDArray x = mio::NDArray::Uninit(mio::DType::Float64, {rX.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rX.size(); ++i)
        std::copy(rX[i].begin(), rX[i].end(), x.As<double>() + 3 * i);
    m.AssignPoints(std::move(x));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {rT.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rT.size(); ++i)
        std::copy(rT[i].begin(), rT[i].end(), c.As<std::int64_t>() + 3 * i);
    m.AddCellBlock("triangle", std::move(c));
    return m;
}

// A plate `Thick` thick of N x N squares, each cut in two.
mio::Mesh tuf_plate(int N, double Thick) {
    std::vector<d::Vec3> x;
    std::vector<TufTri> t;
    const auto at = [&](int I, int J, int Top) {
        return static_cast<std::int64_t>(Top * (N + 1) * (N + 1) + J * (N + 1) + I);
    };
    for (int top = 0; top < 2; ++top)
        for (int j = 0; j <= N; ++j)
            for (int i = 0; i <= N; ++i)
                x.push_back({static_cast<double>(i), static_cast<double>(j), top * Thick});
    const auto quad = [&](std::int64_t A, std::int64_t B, std::int64_t C, std::int64_t D) {
        t.push_back({A, B, C});
        t.push_back({A, C, D});
    };
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            quad(at(i, j, 0), at(i, j + 1, 0), at(i + 1, j + 1, 0), at(i + 1, j, 0));
            quad(at(i, j, 1), at(i + 1, j, 1), at(i + 1, j + 1, 1), at(i, j + 1, 1));
        }
    for (int i = 0; i < N; ++i) {
        quad(at(i, 0, 0), at(i + 1, 0, 0), at(i + 1, 0, 1), at(i, 0, 1));
        quad(at(i + 1, N, 0), at(i, N, 0), at(i, N, 1), at(i + 1, N, 1));
        quad(at(0, i + 1, 0), at(0, i, 0), at(0, i, 1), at(0, i + 1, 1));
        quad(at(N, i, 0), at(N, i + 1, 0), at(N, i + 1, 1), at(N, i, 1));
    }
    return tuf_mesh(x, t);
}

}  // namespace

// The low pyramid on a triangle: another triangle over it forces the cell on it
// flat when it runs through the pyramid's top, and not when it passes over it, or
// behind the triangle, or beside it.
TEST(TetFlatCells, ATriangleJustBehindForcesTheCell) {
    const double top = std::tan(std::numbers::pi / 180.0);  // the inradius is 1
    const double r3 = std::sqrt(3.0);
    d::TetPlc::Result m;
    // The flat cell, and three on its other sides, so that no edge is sharp.
    m.mPoints = {
        {-r3, -1.0, 0.0}, {r3, -1.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.2 * top}, {0.0, 0.0, 1.0}};
    m.mTets = {{0, 1, 2, 3}, {0, 1, 3, 4}, {1, 2, 3, 4}, {2, 0, 3, 4}};
    m.mComponent = {0, 0, 0, 0};
    m.mTriangles = {{0, 1, 2}};
    const auto with = [&](double Z, double X) {
        d::TetPlc::Result now = m;
        for (const d::Vec3& p : {d::Vec3{X - 9.0, -9.0, Z}, {X + 9.0, -9.0, Z}, {X, 9.0, Z}})
            now.mPoints.push_back(p);
        now.mTriangles.push_back({5, 6, 7});
        return tuf_flat(now, 2);
    };
    EXPECT_EQ(tuf_flat(m, 1), 1);
    EXPECT_EQ(tuf_flat(m, 2), 0);
    EXPECT_EQ(with(0.90 * top, 0.0), 1);
    EXPECT_EQ(with(0.40 * top, 0.0), 1);
    EXPECT_EQ(with(1.02 * top, 0.0), 0);
    EXPECT_EQ(with(-0.5 * top, 0.0), 0);
    EXPECT_EQ(with(0.5 * top, 40.0), 0);
    // The same whichever way the triangle is wound.
    m.mTriangles = {{0, 2, 1}};
    EXPECT_EQ(with(0.90 * top, 0.0), 1);
    EXPECT_EQ(with(1.02 * top, 0.0), 0);
}

TEST(TetFlatCells, AThinPlateForcesACellOnEachTriangle) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    const auto thin = mio::tetrahedralize(tuf_plate(3, 0.002), o);
    // Those between an edge above and one below are flat too, but nothing says
    // that there must be one at any given place.
    EXPECT_EQ(thin.mNumForcedFlatTetrahedra, 4 * 3 * 3);
    EXPECT_GE(thin.mNumFlatTetrahedra, thin.mNumForcedFlatTetrahedra);
    const auto thick = mio::tetrahedralize(tuf_plate(3, 0.2), o);
    EXPECT_EQ(thick.mNumFlatTetrahedra, 0);
    EXPECT_EQ(thick.mNumForcedFlatTetrahedra, 0);
}

TEST(TetUnflatten, RowsOfPointsAlongTheEdgesAreThinnedOut) {
    d::TetPlc::Result m = tuf_cube(60, 40, 1e-5);
    const std::vector<d::Vec3> points = m.mPoints;
    const std::vector<TufTri> skin = m.mTriangles;
    ASSERT_GT(tuf_flat(m, 1), 50);
    EXPECT_NEAR(tuf_volume(m), 1.0, 1e-9);
    EXPECT_GT(d::tet_unflatten(m, 14), 0);
    EXPECT_EQ(tuf_flat(m, 1), 0);
    EXPECT_NEAR(tuf_volume(m), 1.0, 1e-9);
    EXPECT_LT(m.mPoints.size(), points.size());
    EXPECT_TRUE(std::equal(points.begin(), points.begin() + 14, m.mPoints.begin()));
    EXPECT_EQ(m.mTriangles, skin);
    EXPECT_EQ(m.mComponent.size(), m.mTets.size());
    std::size_t free = 0;
    for (const auto& [f, n] : tuf_facets(m.mTets)) {
        EXPECT_LE(n, 2);
        if (n == 1) {
            ++free;
            EXPECT_TRUE(std::binary_search(skin.begin(), skin.end(), f));
        }
    }
    EXPECT_EQ(free, skin.size());
}

// Two components: the interface between them stays, as the outside does.
TEST(TetUnflatten, TheInterfaceOfTwoComponentsStays) {
    d::TetPlc::Result m = tuf_cube(60, 40, 1e-5);
    for (std::size_t t = 0; t < m.mTets.size(); ++t) {
        double x = 0.0;
        for (const std::int64_t v : m.mTets[t])
            x += 0.25 * tuf_at(m, v)[0];
        m.mComponent[t] = x > 0.5 ? 1 : 0;
    }
    const auto split = [&]() {
        std::vector<TufTet> half;
        for (std::size_t t = 0; t < m.mTets.size(); ++t)
            if (m.mComponent[t] == 0)
                half.push_back(m.mTets[t]);
        std::vector<TufTri> skin;
        for (const auto& [f, n] : tuf_facets(half))
            if (n == 1)
                skin.push_back(f);
        return skin;
    };
    const std::vector<TufTri> before = split();
    for (const TufTri& f : before)
        if (std::find(m.mTriangles.begin(), m.mTriangles.end(), f) == m.mTriangles.end())
            m.mTriangles.push_back(f);
    std::vector<std::array<d::Vec3, 3>> place;
    for (const TufTri& f : m.mTriangles)
        place.push_back({tuf_at(m, f[0]), tuf_at(m, f[1]), tuf_at(m, f[2])});
    const std::int64_t flat = tuf_flat(m, 1);
    EXPECT_GT(d::tet_unflatten(m, 14), 0);
    EXPECT_LT(tuf_flat(m, 1), flat);
    EXPECT_NEAR(tuf_volume(m), 1.0, 1e-9);
    ASSERT_EQ(place.size(), m.mTriangles.size());
    for (std::size_t i = 0; i < place.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(place[i][k], tuf_at(m, m.mTriangles[i][k]));
    // The facets with one cell of the first component are those there were.
    std::vector<TufTri> now = split(), all = m.mTriangles;
    EXPECT_EQ(now.size(), before.size());
    for (TufTri& f : all)
        std::sort(f.begin(), f.end());
    std::sort(all.begin(), all.end());
    for (const TufTri& f : now)
        EXPECT_TRUE(std::binary_search(all.begin(), all.end(), f));
}

TEST(TetUnflatten, WithoutFlatCellsNothingChanges) {
    d::TetPlc::Result m = tuf_cube(0, 0, 0.0);
    ASSERT_EQ(tuf_flat(m, 1), 0);
    const auto tets = m.mTets;
    const auto points = m.mPoints;
    EXPECT_EQ(d::tet_unflatten(m, 14), 0);
    EXPECT_EQ(m.mTets, tets);
    EXPECT_EQ(m.mPoints, points);
}

// Points inside pushed past their neighbours turn cells over, as rounding does.
TEST(TetUntangle, CellsTurnedOverAreReplaced) {
    d::TetPlc::Result m = tuf_cube(60, 0, 0.0);
    const std::vector<TufTri> skin = m.mTriangles;
    for (const std::size_t p : {20U, 33U, 47U, 60U})
        for (std::size_t k = 0; k < 3; ++k)
            m.mPoints[p][k] += 0.4 * (0.5 - m.mPoints[p][k]) + 0.03 * static_cast<double>(k);
    const auto turned = [&]() {
        return std::count_if(m.mTets.begin(), m.mTets.end(), [&](const TufTet& rT) {
            return !(d::orient3d(tuf_at(m, rT[0]).data(), tuf_at(m, rT[1]).data(),
                                 tuf_at(m, rT[2]).data(), tuf_at(m, rT[3]).data()) < 0.0);
        });
    };
    ASSERT_GT(turned(), 3);
    EXPECT_EQ(d::tet_untangle(m, 14), 0U);
    EXPECT_NEAR(tuf_volume(m), 1.0, 1e-9);
    EXPECT_EQ(m.mTriangles, skin);
    std::size_t free = 0;
    for (const auto& [f, n] : tuf_facets(m.mTets)) {
        EXPECT_LE(n, 2);
        free += n == 1;
    }
    EXPECT_EQ(free, skin.size());
    // With nothing turned over it is left as it is.
    const auto tets = m.mTets;
    EXPECT_EQ(d::tet_untangle(m, 14), 0U);
    EXPECT_EQ(m.mTets, tets);
}

// A point of the surface behind the rest of it leaves cells that nothing turns.
TEST(TetUntangle, WhatTheSurfaceTurnsOverIsCounted) {
    d::TetPlc::Result m = tuf_cube(20, 0, 0.0);
    m.mPoints[8] = {2.0, 0.5, 0.5};  // the middle of one side, past the opposite one
    EXPECT_GT(d::tet_untangle(m, 14), 0U);
}
