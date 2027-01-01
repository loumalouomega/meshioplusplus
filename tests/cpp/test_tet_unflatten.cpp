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
#include <initializer_list>
#include <map>
#include <numbers>
#include <random>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>
#if defined(MESHIOPLUSPLUS_PARALLEL_OPENMP)
#include <omp.h>
#endif

// Project includes
#include "../../src/cpp/src/detail/dt3d.hpp"
#include "../../src/cpp/src/detail/fem_kernels.hpp"
#include "../../src/cpp/src/detail/predicates.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"
#include "../../src/cpp/src/detail/tet_unflatten.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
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

// How many cells have a dihedral angle under `Deg`.
std::int64_t tuf_under(const d::TetPlc::Result& rM, double Deg) {
    return std::count_if(rM.mTets.begin(), rM.mTets.end(), [&](const TufTet& rT) {
        return d::tet_min_dihedral(tuf_at(rM, rT[0]), tuf_at(rM, rT[1]), tuf_at(rM, rT[2]),
                                   tuf_at(rM, rT[3])) < Deg;
    });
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

// Points and cells of `K` corners each.
template <std::size_t K>
mio::Mesh tuf_mesh(const std::vector<d::Vec3>& rX,
                   const std::vector<std::array<std::int64_t, K>>& rCells) {
    mio::Mesh m;
    mio::NDArray x = mio::NDArray::Uninit(mio::DType::Float64, {rX.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rX.size(); ++i)
        std::copy(rX[i].begin(), rX[i].end(), x.As<double>() + 3 * i);
    m.AssignPoints(std::move(x));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {rCells.size(), K});
    for (std::size_t i = 0; i < rCells.size(); ++i)
        std::copy(rCells[i].begin(), rCells[i].end(), c.As<std::int64_t>() + K * i);
    m.AddCellBlock(K == 3 ? "triangle" : "tetra", std::move(c));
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

// A prism `High` high over the regular `N`-gon around the unit circle, each end
// fanned out from one corner: the one numbered 0 below, `Turn` above. The fans are
// needles, whose neighbours want different points between them.
mio::Mesh tuf_prism(int N, double High, int Turn) {
    std::vector<d::Vec3> x;
    std::vector<TufTri> t;
    for (int top = 0; top < 2; ++top)
        for (int i = 0; i < N; ++i) {
            const double a = 2.0 * std::numbers::pi * i / N;
            x.push_back({std::cos(a), std::sin(a), top * High});
        }
    for (std::int64_t i = 0; i < N; ++i) {
        const std::int64_t j = (i + 1) % N;
        t.push_back({i, j, N + j});
        t.push_back({i, N + j, N + i});
    }
    for (std::int64_t i = 1; i + 1 < N; ++i) {
        t.push_back({0, i + 1, i});
        t.push_back({N + Turn, N + (Turn + i) % N, N + (Turn + i + 1) % N});
    }
    return tuf_mesh(x, t);
}

// A tube 50 long over the regular `N`-gon, its walls 0.4 thick: each side of it is
// two needles, with all the room they need above them.
mio::Mesh tuf_tube(int N) {
    std::vector<d::Vec3> x;
    std::vector<TufTri> t;
    for (const double radius : {1.0, 0.6})
        for (const double z : {0.0, 50.0})
            for (int i = 0; i < N; ++i) {
                const double a = 2.0 * std::numbers::pi * i / N;
                x.push_back({radius * std::cos(a), radius * std::sin(a), z});
            }
    for (std::int64_t i = 0; i < N; ++i) {
        const std::int64_t j = (i + 1) % N;
        const auto quad = [&](std::int64_t A, std::int64_t B, std::int64_t C, std::int64_t D) {
            t.push_back({A, B, C});
            t.push_back({A, C, D});
        };
        quad(i, j, N + j, N + i);                          // outside
        quad(2 * N + j, 2 * N + i, 3 * N + i, 3 * N + j);  // inside
        quad(j, i, 2 * N + i, 2 * N + j);                  // below
        quad(N + i, N + j, 3 * N + j, 3 * N + i);          // above
    }
    return tuf_mesh(x, t);
}

// The tetrahedra of a mesh, and the facets that only one of them has.
d::TetPlc::Result tuf_cells(const mio::Mesh& rMade) {
    d::TetPlc::Result m;
    for (std::size_t v = 0; v < rMade.NumPoints(); ++v)
        m.mPoints.push_back({mio::detail::read_double(rMade.Points(), 3 * v),
                             mio::detail::read_double(rMade.Points(), 3 * v + 1),
                             mio::detail::read_double(rMade.Points(), 3 * v + 2)});
    for (std::size_t b = 0; b < rMade.NumCellBlocks(); ++b) {
        const auto cells = rMade.Cells(b);
        if (cells.Type() != "tetra")
            continue;
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            TufTet tet{};
            for (std::size_t k = 0; k < 4; ++k)
                tet[k] = mio::detail::read_int(cells.Conn(), 4 * c + k);
            m.mTets.push_back(tet);
        }
    }
    m.mComponent.assign(m.mTets.size(), 0);
    for (const auto& [f, n] : tuf_facets(m.mTets))
        if (n == 1)
            m.mTriangles.push_back(f);
    return m;
}

// What the mesher makes of a surface; with no `Steps`, what it has when it comes to
// `tet_unflatten`.
d::TetPlc::Result tuf_result(const mio::Mesh& rSurface, int Steps = 0) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    o.mOptimizeSteps = Steps;
    return tuf_cells(mio::tetrahedralize(rSurface, o).mMesh);
}

// The cells with points put in where they are flat. Only a test of the OpenMP
// build calls it.
[[maybe_unused]] d::TetPlc::Result tuf_finer(const d::TetPlc::Result& rM) {
    mio::OptimizeVolumeOptions o;
    o.mObjective = mio::OptimizeVolumeObjective::Worst;
    o.mInsertVertices = true;
    o.mImproveBelow = 2.0;
    o.mMaxIterations = 1;
    return tuf_cells(mio::optimize_volume(tuf_mesh(rM.mPoints, rM.mTets), o).mMesh);
}

// The cells fill what they did, and have its surface and no other free facet.
void tuf_check(const d::TetPlc::Result& rM, const std::vector<TufTri>& rSkin, double Volume) {
    EXPECT_NEAR(tuf_volume(rM), Volume, 1e-9);
    EXPECT_EQ(rM.mTriangles, rSkin);
    EXPECT_EQ(rM.mComponent.size(), rM.mTets.size());
    std::vector<TufTri> free;
    for (const auto& [f, n] : tuf_facets(rM.mTets)) {
        EXPECT_LE(n, 2);
        if (n == 1)
            free.push_back(f);
    }
    EXPECT_EQ(free, rSkin);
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

// Twice as thick as what forces a cell on each triangle, it still forces one for each two
// that face each other: both would need more than half of the room.
TEST(TetFlatCells, FacingTrianglesForceACellTogether) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    o.mOptimizeSteps = 0;  // what is proved is the surface's, whatever the mesh
    const mio::Mesh plate = tuf_plate(2, 0.0075);
    EXPECT_EQ(mio::tetrahedralize(plate, o).mNumForcedFlatTetrahedra, 2 * 2 * 2);
    EXPECT_EQ(mio::tetrahedralize(tuf_plate(2, 0.0105), o).mNumForcedFlatTetrahedra, 0);

    // No search gets below what is proved.
    d::TetPlc::Result m = tuf_result(plate);
    const auto before = tuf_flat(m, 1) + tuf_flat(m, 2);
    d::tet_unflatten(m, plate.NumPoints());
    EXPECT_LT(tuf_flat(m, 1) + tuf_flat(m, 2), before);
    EXPECT_GE(tuf_flat(m, 1) + tuf_flat(m, 2), 2 * 2 * 2);
}

TEST(TetUnflatten, RowsOfPointsAlongTheEdgesAreThinnedOut) {
    d::TetPlc::Result m = tuf_cube(60, 40, 1e-5);
    const std::vector<d::Vec3> points = m.mPoints;
    const std::vector<TufTri> skin = m.mTriangles;
    ASSERT_GT(tuf_flat(m, 1), 50);
    EXPECT_NEAR(tuf_volume(m), 1.0, 1e-9);
    EXPECT_TRUE(d::tet_unflatten(m, 14));
    EXPECT_EQ(tuf_flat(m, 1), 0);
    EXPECT_LT(m.mPoints.size(), points.size());
    EXPECT_TRUE(std::equal(points.begin(), points.begin() + 14, m.mPoints.begin()));
    tuf_check(m, skin, 1.0);
}

// Where one cavity at a time gains nothing, several together do. What they may
// take is counted in tetrahedra judged, and with none of it they are not tried.
TEST(TetUnflatten, SeveralCavitiesTogetherClearWhatOneCannot) {
    for (const auto& [n, high] : {std::pair{48, 0.03}, std::pair{96, 0.03}}) {
        const d::TetPlc::Result start = tuf_result(tuf_prism(n, high, n / 2));
        const double volume = tuf_volume(start);
        d::TetPlc::Result one = start, all = start;
        d::tet_unflatten(one, static_cast<std::size_t>(2 * n), 0.0);
        EXPECT_GT(tuf_flat(one, 1), 0);
        tuf_check(one, start.mTriangles, volume);
        EXPECT_TRUE(d::tet_unflatten(all, static_cast<std::size_t>(2 * n)));
        EXPECT_EQ(tuf_flat(all, 1), 0);
        tuf_check(all, start.mTriangles, volume);
        for (std::size_t v = 0; v < static_cast<std::size_t>(2 * n); ++v)
            EXPECT_EQ(all.mPoints[v], start.mPoints[v]);
    }
}

TEST(TetUnflatten, FannedPrismsKeepNoFlatCell) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    for (const auto& [n, high] : {std::pair{32, 0.03}, std::pair{64, 0.03}, std::pair{96, 0.05}}) {
        const auto r = mio::tetrahedralize(tuf_prism(n, high, n / 2), o);
        EXPECT_EQ(r.mNumFlatTetrahedra, 0);
        EXPECT_TRUE(r.mBoundaryPreserved);
    }
}

// Rows of needles, all with room above them: a point clears the one below it and
// costs its neighbours, so they only go once there are points over all of them.
TEST(TetUnflatten, RowsOfNeedlesKeepNoFlatCell) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    const mio::Mesh tube = tuf_tube(60);
    d::TetPlc::Result m = tuf_result(tube);
    d::tet_unflatten(m, 240);
    EXPECT_GT(tuf_flat(m, 1), 0);  // not by the search over cavities alone

    const auto r = mio::tetrahedralize(tube, o);
    EXPECT_EQ(r.mNumFlatTetrahedra, 0);
    EXPECT_TRUE(r.mBoundaryPreserved);
    EXPECT_FALSE(r.mBoundarySubdivided);
    const double area = 30.0 * std::sin(2.0 * std::numbers::pi / 60.0);  // of the 60-gon
    EXPECT_NEAR(tuf_volume(tuf_cells(r.mMesh)), 50.0 * area * (1.0 - 0.36), 1e-9);
}

// No more than `mMaxCells`: with what fits of the clearing, or refused.
TEST(TetUnflatten, NoStepGoesPastTheMostCells) {
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    const mio::Mesh tube = tuf_tube(24);
    const auto cleared = mio::tetrahedralize(tube, o);
    EXPECT_EQ(cleared.mNumFlatTetrahedra, 0);
    EXPECT_GT(cleared.mNumTetrahedra, 400);
    o.mMaxCells = 300;
    const auto few = mio::tetrahedralize(tube, o);
    EXPECT_LE(few.mNumTetrahedra, 300);
    EXPECT_GT(few.mNumFlatTetrahedra, 0);
    EXPECT_TRUE(few.mBoundaryPreserved);

    // Whatever the limit: optimising alone makes some more too.
    int refused = 0;
    for (const std::int64_t most : {150, 250, 280, 300, 310}) {
        o.mMaxCells = most;
        try {
            EXPECT_LE(mio::tetrahedralize(tuf_tube(30), o).mNumTetrahedra, most);
        } catch (const std::length_error&) {
            ++refused;
        }
    }
    EXPECT_GT(refused, 0);

    // Splitting the surface as well.
    d::TetPlc::Result m = tuf_result(tuf_prism(5, 0.01, 1));
    const std::vector<TufTet> tets = m.mTets;
    EXPECT_EQ(d::tet_split_surface(m, 10, tets.size()), 0);
    EXPECT_EQ(m.mTets, tets);
    EXPECT_GT(d::tet_split_surface(m, 10), 0);
    EXPECT_GT(m.mTets.size(), tets.size());
}

#if defined(MESHIOPLUSPLUS_PARALLEL_OPENMP)
// Several threads look at the flat cells ahead and try chains side by side, but what
// they find counts in the order of one thread: the same points and cells to the bit.
TEST(TetUnflatten, TheNumberOfThreadsChangesNothing) {
    const int threads = omp_get_max_threads();
    std::int64_t judged = 0;  // where the search ends depends on that
    const auto expect_same = [&](const auto& rRun, std::initializer_list<int> Threads = {2, 4}) {
        omp_set_num_threads(1);
        const d::TetPlc::Result one = rRun();
        const std::int64_t by_one = judged;
        for (const int n : Threads) {
            omp_set_num_threads(n);
            const d::TetPlc::Result many = rRun();
            EXPECT_EQ(many.mPoints, one.mPoints) << n;
            EXPECT_EQ(many.mTets, one.mTets) << n;
            EXPECT_EQ(judged, by_one) << n;
        }
    };
    const auto unflatten = [&](const d::TetPlc::Result& rStart, std::size_t Kept) {
        d::TetPlc::Result m = rStart;
        d::tet_unflatten(m, Kept, 1.0, 0, &judged);
        EXPECT_GT(judged, 0);
        return m;
    };
    const d::TetPlc::Result prism = tuf_result(tuf_prism(96, 0.03, 48));
    expect_same([&]() { return unflatten(prism, 192); });
    // Many small cells, and at last fewer flat ones than there are threads.
    for (const auto& [high, turn] : {std::pair{0.025, 5}, std::pair{0.02, 8}}) {
        const d::TetPlc::Result fine = tuf_finer(tuf_result(tuf_prism(16, high, turn)));
        expect_same([&]() { return unflatten(fine, 32); }, {2, 4, 8, 16});
    }
    // Points that settle make cells bad that were not when the threads looked.
    d::TetPlc::Result shaken = tuf_cube(300, 20, 1e-2);
    std::mt19937 rng(3);
    for (std::size_t i = 14; i < 314; ++i)
        for (double& r_x : shaken.mPoints[i])
            r_x += 0.06 * (static_cast<double>(rng() % 1000) / 500.0 - 1.0);
    expect_same([&]() {
        d::TetPlc::Result m = shaken;
        EXPECT_EQ(d::tet_untangle(m, 14), 0u);
        return m;
    });
    // Cells that are not flat, only close to it.
    const d::TetPlc::Result plate = tuf_result(tuf_prism(64, 0.1, 20));
    expect_same([&]() {
        d::TetPlc::Result m = plate;
        EXPECT_TRUE(d::tet_raise_angles(m, 128));
        return m;
    });
    omp_set_num_threads(threads);
}
#endif

// What does not gain is taken back: here nothing more does, and after some
// thousand cavities filled and taken back the mesh is the same to the last bit.
TEST(TetUnflatten, WhatDoesNotGainIsTakenBack) {
    d::TetPlc::Result m = tuf_result(tuf_prism(16, 0.02, 5));
    const std::vector<TufTri> skin = m.mTriangles;
    const double volume = tuf_volume(m);
    int runs = 0;
    d::TetPlc::Result before = m;
    while (d::tet_unflatten(m, 32) && ++runs < 10) {
        tuf_check(m, skin, volume);
        EXPECT_LE(tuf_flat(m, 1), tuf_flat(before, 1));
        before = m;
    }
    ASSERT_LT(runs, 10);
    EXPECT_GT(tuf_flat(m, 1), 0);
    EXPECT_EQ(m.mPoints, before.mPoints);
    EXPECT_EQ(m.mTets, before.mTets);
    EXPECT_EQ(m.mComponent, before.mComponent);
}

// What neither points nor cavities clear can still go when its surroundings are meshed
// anew. The surface and the rest of the mesh stay.
TEST(TetRenew, PiecesAreMeshedAnewWhereThatLeavesFewer) {
    for (const auto& [n, turn] : {std::pair{24, 0}, std::pair{16, 7}}) {
        const auto kept = static_cast<std::size_t>(2 * n);
        d::TetPlc::Result m = tuf_result(tuf_prism(n, 0.02, turn));
        const std::vector<TufTri> skin = m.mTriangles;
        const double volume = tuf_volume(m);
        while (d::tet_unflatten(m, kept, 0.2)) {
        }
        ASSERT_GT(tuf_flat(m, 1), 0);
        d::TetPlc::Result now = m;
        EXPECT_TRUE(d::tet_native_renew(now, kept, {}));
        EXPECT_EQ(tuf_flat(now, 1), 0);
        tuf_check(now, skin, volume);
        for (std::size_t v = 0; v < kept; ++v)
            EXPECT_EQ(now.mPoints[v], m.mPoints[v]);
        // Not beyond the limit, though.
        d::TetNativeOptions few;
        few.mMaxCells = static_cast<std::int64_t>(m.mTets.size());
        d::TetPlc::Result same = m;
        d::tet_native_renew(same, kept, few);
        EXPECT_LE(same.mTets.size(), m.mTets.size());
#if defined(MESHIOPLUSPLUS_PARALLEL_OPENMP)
        const int threads = omp_get_max_threads();
        for (const int k : {1, 4}) {
            omp_set_num_threads(k);
            d::TetPlc::Result again = m;
            EXPECT_TRUE(d::tet_native_renew(again, kept, {}));
            EXPECT_EQ(again.mPoints, now.mPoints) << k;
            EXPECT_EQ(again.mTets, now.mTets) << k;
        }
        omp_set_num_threads(threads);
#endif
    }
    // Nothing happens where there is none.
    d::TetPlc::Result cube = tuf_cube(60, 0, 1e-5);
    d::tet_unflatten(cube, 14);
    ASSERT_EQ(tuf_flat(cube, 1), 0);
    const std::vector<TufTet> tets = cube.mTets;
    EXPECT_FALSE(d::tet_native_renew(cube, 14, {}));
    EXPECT_EQ(cube.mTets, tets);
}

// Two thin plates, one on the other, each of whose triangles is a face of its
// own: with `mSplitSurface` points go on their edges, the interface's among them,
// and the parts keep the face, the area and the region of what they are of.
TEST(TetUnflatten, SplittingTheSurfaceClearsWhatItsTrianglesForce) {
    for (const int plates : {1, 2}) {
        const mio::Mesh one = tuf_plate(1, 0.01);
        std::vector<d::Vec3> x;
        std::vector<TufTri> t;
        for (int p = 0; p < plates; ++p) {
            const auto base = static_cast<std::int64_t>(x.size());
            for (std::size_t v = 0; v < one.NumPoints(); ++v)
                x.push_back({mio::detail::read_double(one.Points(), 3 * v),
                             mio::detail::read_double(one.Points(), 3 * v + 1),
                             0.01 * p + mio::detail::read_double(one.Points(), 3 * v + 2)});
            for (std::size_t c = 0; c < one.Cells(0).NumCells(); ++c)
                t.push_back({base + mio::detail::read_int(one.Cells(0).Conn(), 3 * c),
                             base + mio::detail::read_int(one.Cells(0).Conn(), 3 * c + 1),
                             base + mio::detail::read_int(one.Cells(0).Conn(), 3 * c + 2)});
        }
        mio::Mesh s = tuf_mesh(x, t);
        mio::NDArray face = mio::NDArray::Uninit(mio::DType::Int64, {t.size()});
        for (std::size_t c = 0; c < t.size(); ++c)
            face.As<std::int64_t>()[c] = static_cast<std::int64_t>(c);
        std::vector<mio::NDArray> blocks;
        blocks.push_back(std::move(face));
        s.AddCellData("cad:face", std::move(blocks));

        mio::TetrahedralizeOptions o;
        o.mBackend = mio::TetrahedralizeBackend::Native;
        const auto kept = mio::tetrahedralize(s, o);
        EXPECT_GT(kept.mNumFlatTetrahedra, 0);
        EXPECT_TRUE(kept.mBoundaryPreserved);
        o.mSplitSurface = true;
        const auto r = mio::tetrahedralize(s, o);
        EXPECT_EQ(r.mNumFlatTetrahedra, 0);  // a small mesh gets work enough for it
        EXPECT_GT(r.mNumBoundaryPointsAdded, 0);
        EXPECT_TRUE(r.mBoundarySubdivided);
        EXPECT_FALSE(r.mBoundaryPreserved);
        EXPECT_EQ(r.mWarnings.size(), kept.mWarnings.size() + 1);
        EXPECT_EQ(r.mNumRegions, plates);
        EXPECT_LT(r.mHausdorffToSurface, 1e-12);
        EXPECT_NEAR(r.mVolume, 0.01 * plates, 1e-12);

        // The result conforms: every triangle listed is a facet of the cells, and
        // the parts of each triangle given have its area.
        d::TetPlc::Result m;
        for (std::size_t v = 0; v < r.mMesh.NumPoints(); ++v)
            m.mPoints.push_back({mio::detail::read_double(r.mMesh.Points(), 3 * v),
                                 mio::detail::read_double(r.mMesh.Points(), 3 * v + 1),
                                 mio::detail::read_double(r.mMesh.Points(), 3 * v + 2)});
        for (std::size_t c = 0; c < r.mMesh.Cells(0).NumCells(); ++c) {
            TufTet tet{};
            for (std::size_t k = 0; k < 4; ++k)
                tet[k] = mio::detail::read_int(r.mMesh.Cells(0).Conn(), 4 * c + k);
            m.mTets.push_back(tet);
        }
        const auto facets = tuf_facets(m.mTets);
        const auto area = [](const d::Vec3& rA, const d::Vec3& rB, const d::Vec3& rC) {
            const d::Vec3 n = d::vec3_cross(d::vec3_sub(rB, rA), d::vec3_sub(rC, rA));
            return 0.5 * std::sqrt(d::vec3_dot(n, n));
        };
        std::vector<double> sum(t.size(), 0.0);
        std::size_t between = 0;
        for (std::size_t c = 0; c < r.mMesh.Cells(1).NumCells(); ++c) {
            TufTri f{};
            for (std::size_t k = 0; k < 3; ++k)
                f[k] = mio::detail::read_int(r.mMesh.Cells(1).Conn(), 3 * c + k);
            const auto of =
                static_cast<std::size_t>(mio::detail::read_int(r.mMesh.CellData("cad:face", 1), c));
            sum[of] += area(tuf_at(m, f[0]), tuf_at(m, f[1]), tuf_at(m, f[2]));
            std::sort(f.begin(), f.end());
            ASSERT_EQ(facets.count(f), 1u) << c;
            between += facets.at(f) == 2 ? 1 : 0;
        }
        EXPECT_EQ(between > 0, plates == 2);
        for (std::size_t c = 0; c < t.size(); ++c)
            EXPECT_NEAR(
                sum[c],
                area(x[static_cast<std::size_t>(t[c][0])], x[static_cast<std::size_t>(t[c][1])],
                     x[static_cast<std::size_t>(t[c][2])]),
                1e-12)
                << c;
        std::size_t entries = 0;
        for (std::size_t i = 0; i < r.mMesh.NumRegions(); ++i)
            if (r.mMesh.Region(i).mKind == mio::RegionKind::Side)
                entries += r.mMesh.Region(i).NumEntries();
        EXPECT_GE(entries, r.mMesh.Cells(1).NumCells());
        // The same again, to the last bit.
        const auto again = mio::tetrahedralize(s, o);
        EXPECT_EQ(again.mNumTetrahedra, r.mNumTetrahedra);
        EXPECT_TRUE(std::equal(r.mMesh.Points().As<double>(),
                               r.mMesh.Points().As<double>() + 3 * r.mMesh.NumPoints(),
                               again.mMesh.Points().As<double>()));
    }
}

// Fewer flat ones in all, or the surface stays as it is.
TEST(TetUnflatten, SplittingTheSurfaceLeavesNoMoreFlatCells) {
    for (const int n : {5, 8})
        for (const double high : {0.01, 0.03}) {
            d::TetPlc::Result m = tuf_result(tuf_prism(n, high, n / 3));
            const auto count = [&]() { return tuf_flat(m, 1) + tuf_flat(m, 2); };
            const auto before = count();
            const std::size_t triangles = m.mTriangles.size(), tets = m.mTets.size();
            const auto points = d::tet_split_surface(m, static_cast<std::size_t>(2 * n));
            if (points > 0) {
                EXPECT_LT(count(), before) << n << " " << high;
            } else {
                EXPECT_EQ(m.mTriangles.size(), triangles);
                EXPECT_EQ(m.mTets.size(), tets);
            }
        }
}

TEST(TetUnflatten, SplittingTheSurfaceIsRefusedWhereItCannotBeKept) {
    mio::TetrahedralizeOptions o;
    o.mSplitSurface = true;
    o.mStrictBoundary = true;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    EXPECT_THROW((void)mio::tetrahedralize(tuf_plate(1, 0.5), o), std::invalid_argument);
    o.mStrictBoundary = false;
    // Nothing is flat, so nothing is split.
    EXPECT_TRUE(mio::tetrahedralize(tuf_plate(1, 0.5), o).mBoundaryPreserved);
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    EXPECT_THROW((void)mio::tetrahedralize(tuf_plate(1, 0.5), o), std::invalid_argument);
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
    EXPECT_TRUE(d::tet_unflatten(m, 14));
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
    EXPECT_FALSE(d::tet_unflatten(m, 14));
    EXPECT_EQ(m.mTets, tets);
    EXPECT_EQ(m.mPoints, points);
}

// Once nothing is flat, the cells just over that are raised too: most of those under 5
// degrees go, without a flat one more, and the surface stays as it is.
TEST(TetRaiseAngles, FewSmallAnglesAreLeftOnNeedles) {
    for (const auto& [n, high, turn] : {std::tuple{64, 0.1, 20}, std::tuple{160, 0.05, 53}}) {
        const std::size_t kept = static_cast<std::size_t>(2 * n);
        d::TetPlc::Result m = tuf_result(tuf_prism(n, high, turn));
        d::tet_unflatten(m, kept);
        const d::TetPlc::Result before = m;
        const double volume = tuf_volume(before);
        EXPECT_FALSE(d::tet_raise_angles(m, kept, 100));  // no room for what it takes
        EXPECT_EQ(m.mTets, before.mTets);
        EXPECT_EQ(m.mPoints, before.mPoints);
        ASSERT_EQ(tuf_under(before, 1.0), 0);
        ASSERT_GT(tuf_under(before, 5.0), n);
        EXPECT_TRUE(d::tet_raise_angles(m, kept));
        EXPECT_EQ(tuf_under(m, 1.0), 0);
        EXPECT_LT(4 * tuf_under(m, 2.0), std::max<std::int64_t>(4, tuf_under(before, 2.0)) * 3);
        EXPECT_LT(4 * tuf_under(m, 5.0), tuf_under(before, 5.0));
        tuf_check(m, before.mTriangles, volume);
        for (std::size_t v = 0; v < kept; ++v)
            EXPECT_EQ(m.mPoints[v], before.mPoints[v]);
    }
}

// A point between flat cells does not move to where they go but another turns over.
TEST(TetRaiseAngles, NoCellIsTurnedOverForFlatOnes) {
    for (const auto& [random, off] : {std::pair{20, 1e-3}, std::pair{60, 1e-5}}) {
        d::TetPlc::Result m = tuf_cube(random, 40, off);
        const std::vector<TufTri> skin = m.mTriangles;
        const std::int64_t flat = tuf_under(m, 1.0);
        ASSERT_GT(flat, 50);
        EXPECT_TRUE(d::tet_raise_angles(m, 14));
        EXPECT_LT(tuf_under(m, 1.0), flat);
        tuf_check(m, skin, 1.0);  // positive, all of them
    }
}

TEST(TetRaiseAngles, WithoutSmallAnglesNothingChanges) {
    d::TetPlc::Result m = tuf_cube(0, 0, 0.0);
    ASSERT_EQ(tuf_under(m, 5.0), 0);
    const auto tets = m.mTets;
    const auto points = m.mPoints;
    EXPECT_FALSE(d::tet_raise_angles(m, 14));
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
