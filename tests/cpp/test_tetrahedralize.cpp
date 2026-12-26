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
// Tests for tetrahedralize (roadmap 6.7): tetrahedra filling a closed
// triangle surface through the Netgen backend, its triangles kept.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "brep_solids.hpp"
#include "../../src/cpp/benchmark/mesh_digest.hpp"
#include "../../src/cpp/src/detail/tet_native.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/providers.hpp"

namespace {

namespace mio = meshioplusplus;

constexpr double kPi = 3.14159265358979323846;

std::uint64_t digest(const mio::Mesh& rM) {
    mio::bench::MeshDigest d;
    d.Of(rM);
    return d.Value();
}

/// The triangles of a mesh_cad_surface result, alone.
mio::Mesh skin(const mio::BrepInfo& rB, double H) {
    mio::MeshCadSurfaceOptions o;
    o.mTargetSize = H;
    o.mEdges = false;
    return mio::mesh_cad_surface(rB, o).mMesh;
}

/// The axis-aligned box [Lo, Hi]^3 as 12 triangles, facing out (or in).
void add_box(std::vector<double>& rX, std::vector<std::int64_t>& rT, double Lo, double Hi,
             bool Inward = false) {
    const auto base = static_cast<std::int64_t>(rX.size() / 3);
    const double p[8][3] = {{Lo, Lo, Lo}, {Hi, Lo, Lo}, {Hi, Hi, Lo}, {Lo, Hi, Lo},
                            {Lo, Lo, Hi}, {Hi, Lo, Hi}, {Hi, Hi, Hi}, {Lo, Hi, Hi}};
    for (const auto& r_p : p)
        rX.insert(rX.end(), r_p, r_p + 3);
    const std::int64_t t[12][3] = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7},
                                   {0, 1, 5}, {0, 5, 4}, {1, 2, 6}, {1, 6, 5},
                                   {2, 3, 7}, {2, 7, 6}, {3, 0, 4}, {3, 4, 7}};
    for (const auto& r_t : t) {
        rT.push_back(base + r_t[0]);
        rT.push_back(base + (Inward ? r_t[2] : r_t[1]));
        rT.push_back(base + (Inward ? r_t[1] : r_t[2]));
    }
}

mio::Mesh triangles(const std::vector<double>& rX, const std::vector<std::int64_t>& rT) {
    mio::Mesh m;
    mio::NDArray p = mio::NDArray::Uninit(mio::DType::Float64, {rX.size() / 3, std::size_t{3}});
    std::copy(rX.begin(), rX.end(), p.As<double>());
    m.AssignPoints(std::move(p));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {rT.size() / 3, std::size_t{3}});
    std::copy(rT.begin(), rT.end(), c.As<std::int64_t>());
    m.AddCellBlock("triangle", std::move(c));
    return m;
}

/// The facets of the tetra block, sorted, with how many tetrahedra use each.
std::map<std::array<std::int64_t, 3>, int> facets(const mio::Mesh& rM) {
    std::map<std::array<std::int64_t, 3>, int> out;
    for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b) {
        const auto cells = rM.Cells(b);
        if (cells.Type() != "tetra")
            continue;
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            std::array<std::int64_t, 4> t{};
            for (std::size_t k = 0; k < 4; ++k)
                t[k] = mio::detail::read_int(cells.Conn(), 4 * c + k);
            for (std::size_t skip = 0; skip < 4; ++skip) {
                std::array<std::int64_t, 3> f{};
                std::size_t j = 0;
                for (std::size_t k = 0; k < 4; ++k)
                    if (k != skip)
                        f[j++] = t[k];
                std::sort(f.begin(), f.end());
                ++out[f];
            }
        }
    }
    return out;
}

}  // namespace

// Netgen asked for where it is not built in is refused by name; Auto falls
// back to the native octree backend with a warning.
TEST(Tetrahedralize, AutoTakesNetgenWhenBuiltElseTheOctree) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    const auto r = mio::tetrahedralize(triangles(x, t));
    if (mio::tetrahedralize_has_netgen()) {
        EXPECT_EQ(r.mBackend, "netgen");
        EXPECT_TRUE(r.mWarnings.empty());
        return;
    }
    EXPECT_EQ(r.mBackend, "octree");
    ASSERT_FALSE(r.mWarnings.empty());
    EXPECT_NE(r.mWarnings[0].find("MESHIOPLUSPLUS_WITH_NETGEN"), std::string::npos);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Netgen;
    try {
        (void)mio::tetrahedralize(triangles(x, t), o);
        FAIL() << "no Netgen, no throw";
    } catch (const mio::Unsupported& rE) {
        EXPECT_NE(std::string(rE.what()).find("MESHIOPLUSPLUS_WITH_NETGEN"), std::string::npos);
    }
}

// The native backend (roadmap 6.7): the sphere's skin filled by isosurface
// stuffing. Every tetrahedron is positive, the boundary is closed and within
// a small fraction of h of the skin (not kept: boundary_preserved is false),
// the volume is the skin's within that, and two runs agree.
TEST(Tetrahedralize, TheOctreeBackendFillsTheSphere) {
    const double h = 0.2;
    const mio::Mesh s = skin(brep_solids::sphere(1.0), h);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    const auto r = mio::tetrahedralize(s, o);
    std::printf(
        "[6.7] sphere, octree: %lld tetrahedra, boundary within %.4f, dihedral %.1f to %.1f, "
        "volume %.6f\n",
        static_cast<long long>(r.mNumTetrahedra), r.mHausdorffToSurface, r.mMinDihedralDeg,
        r.mMaxDihedralDeg, r.mVolume);
    EXPECT_EQ(r.mBackend, "octree");
    EXPECT_TRUE(r.mWarnings.empty());  // asked for by name
    EXPECT_FALSE(r.mBoundaryPreserved);
    EXPECT_GT(r.mHausdorffToSurface, 0.0);
    EXPECT_LT(r.mHausdorffToSurface, 0.1 * h);
    EXPECT_EQ(r.mNumRegions, 1);
    EXPECT_EQ(r.mNumNewPoints, r.mNumPoints);
    EXPECT_GT(r.mMinDihedralDeg, 0.0);
    EXPECT_LT(r.mMaxDihedralDeg, 180.0);
    // The skin's own enclosed volume, by the divergence theorem.
    double skin_volume = 0.0;
    {
        const double* p = s.Points().As<double>();
        const auto tri = s.Cells(0);
        for (std::size_t c = 0; c < tri.NumCells(); ++c) {
            const double* a = p + 3 * mio::detail::read_int(tri.Conn(), 3 * c);
            const double* b = p + 3 * mio::detail::read_int(tri.Conn(), 3 * c + 1);
            const double* d = p + 3 * mio::detail::read_int(tri.Conn(), 3 * c + 2);
            skin_volume +=
                (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
                 a[2] * (b[0] * d[1] - b[1] * d[0])) /
                6.0;
        }
    }
    EXPECT_NEAR(r.mVolume, skin_volume, 0.01 * skin_volume);
    // The triangle block is the tetrahedra's boundary: each a facet of one
    // tetrahedron, every other facet of two.
    const auto f = facets(r.mMesh);
    std::size_t once = 0;
    for (const auto& [k, n] : f) {
        EXPECT_LE(n, 2);
        once += n == 1 ? 1 : 0;
    }
    EXPECT_EQ(static_cast<std::int64_t>(once), r.mNumBoundaryTriangles);
    EXPECT_EQ(r.mMesh.Cells(1).NumCells(), once);
    EXPECT_EQ(digest(mio::tetrahedralize(s, o).mMesh), digest(r.mMesh));
}

namespace {

/// Checks a filled nest: every facet between two regions is one listed triangle, the
/// regions share its points, the listed triangles are the facets of one tetrahedron
/// and those between regions, each once. Returns the volume of each region.
std::vector<double> expect_conforming(const mio::TetrahedralizeResult& rR) {
    const mio::Mesh& m = rR.mMesh;
    const auto cells = m.Cells(0);
    const mio::NDArray& region = m.CellData(mio::kTetrahedralizeRegion, 0);
    const double* p = m.Points().As<double>();
    std::vector<double> volume(static_cast<std::size_t>(rR.mNumRegions), 0.0);
    std::map<std::array<std::int64_t, 3>, std::vector<std::int64_t>> sides;
    for (std::size_t c = 0; c < cells.NumCells(); ++c) {
        std::array<std::int64_t, 4> t{};
        for (std::size_t k = 0; k < 4; ++k)
            t[k] = mio::detail::read_int(cells.Conn(), 4 * c + k);
        const auto e = [&](std::size_t K, std::size_t D) {
            return p[3 * t[K] + static_cast<std::int64_t>(D)] -
                   p[3 * t[0] + static_cast<std::int64_t>(D)];
        };
        const double v = (e(1, 0) * (e(2, 1) * e(3, 2) - e(2, 2) * e(3, 1)) -
                          e(1, 1) * (e(2, 0) * e(3, 2) - e(2, 2) * e(3, 0)) +
                          e(1, 2) * (e(2, 0) * e(3, 1) - e(2, 1) * e(3, 0))) /
                         6.0;
        EXPECT_GT(v, 0.0) << c;
        const std::int64_t of = mio::detail::read_int(region, c);
        volume.at(static_cast<std::size_t>(of)) += v;
        for (std::size_t skip = 0; skip < 4; ++skip) {
            std::array<std::int64_t, 3> f{};
            for (std::size_t k = 0, j = 0; k < 4; ++k)
                if (k != skip)
                    f[j++] = t[k];
            std::sort(f.begin(), f.end());
            sides[f].push_back(of);
        }
    }
    std::size_t want = 0, interfaces = 0;
    for (const auto& [f, of] : sides) {
        EXPECT_LE(of.size(), 2u);
        interfaces += of.size() == 2 && of[0] != of[1];
        want += of.size() == 1 || of[0] != of[1];
    }
    EXPECT_GT(interfaces, 0u);
    const auto tri = m.Cells(1);
    EXPECT_EQ(tri.NumCells(), want);
    std::map<std::array<std::int64_t, 3>, int> listed;
    for (std::size_t c = 0; c < tri.NumCells(); ++c) {
        std::array<std::int64_t, 3> f{};
        for (std::size_t k = 0; k < 3; ++k)
            f[k] = mio::detail::read_int(tri.Conn(), 3 * c + k);
        std::sort(f.begin(), f.end());
        EXPECT_EQ(++listed[f], 1);
        const auto at = sides.find(f);
        EXPECT_TRUE(at != sides.end() &&
                    (at->second.size() == 1 || at->second[0] != at->second[1]));
    }
    return volume;
}

void add_mesh(std::vector<double>& rX, std::vector<std::int64_t>& rT, const mio::Mesh& rM,
              double Scale, double Shift) {
    const auto base = static_cast<std::int64_t>(rX.size() / 3);
    const double* p = rM.Points().As<double>();
    for (std::size_t i = 0; i < 3 * rM.NumPoints(); ++i)
        rX.push_back(Scale * p[i] + (i % 3 == 0 ? Shift : 0.0));
    for (std::size_t i = 0; i < 3 * rM.Cells(0).NumCells(); ++i)
        rT.push_back(base + mio::detail::read_int(rM.Cells(0).Conn(), i));
}

}  // namespace

// Nested regions share the points and facets between them, whatever the nesting:
// one inside another, two beside each other inside a third, and three deep.
TEST(Tetrahedralize, TheOctreeBackendConformsAcrossNestedRegions) {
    const mio::Mesh ball = skin(brep_solids::sphere(1.0), 0.25);
    const double unit = 4.0 / 3.0 * kPi;
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxSize = 0.12;
    struct Case {
        std::vector<std::array<double, 2>> mBalls;  // scale, shift
        std::vector<double> mVolumes;
    };
    const Case cases[] = {
        {{{1.0, 0.0}, {0.5, 0.0}}, {unit * 0.875, unit * 0.125}},
        {{{1.0, 0.0}, {0.3, -0.45}, {0.3, 0.45}},
         {unit * (1.0 - 0.054), unit * 0.027, unit * 0.027}},
        {{{1.0, 0.0}, {0.7, 0.0}, {0.4, 0.0}}, {unit * 0.657, unit * 0.279, unit * 0.064}},
    };
    for (const Case& r_case : cases) {
        std::vector<double> x;
        std::vector<std::int64_t> t;
        for (const auto& [scale, shift] : r_case.mBalls)
            add_mesh(x, t, ball, scale, shift);
        const auto r = mio::tetrahedralize(triangles(x, t), o);
        EXPECT_TRUE(r.mWarnings.empty()) << r.mWarnings.front();
        ASSERT_EQ(static_cast<std::size_t>(r.mNumRegions), r_case.mVolumes.size());
        const std::vector<double> volume = expect_conforming(r);
        for (std::size_t i = 0; i < volume.size(); ++i)
            EXPECT_NEAR(volume[i], r_case.mVolumes[i], 0.1 * r_case.mVolumes[i]) << i;
        EXPECT_LT(r.mHausdorffToSurface, 0.05);
        EXPECT_GT(r.mMinDihedralDeg, 5.0);
        EXPECT_EQ(digest(mio::tetrahedralize(triangles(x, t), o).mMesh), digest(r.mMesh));
    }
    // The improvement keeps the regions and what they share.
    o.mPostOptimize = true;
    std::vector<double> x;
    std::vector<std::int64_t> t;
    for (const auto& [scale, shift] : cases[0].mBalls)
        add_mesh(x, t, ball, scale, shift);
    (void)expect_conforming(mio::tetrahedralize(triangles(x, t), o));
}

// Each surface takes its own edges and corners: the corners of a box nearly as
// large as the ball around it pulled the ball's boundary in to them.
TEST(Tetrahedralize, AnInnerRegionsCornersLeaveTheOuterSkin) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_mesh(x, t, skin(brep_solids::sphere(1.0), 0.1), 1.0, 0.0);
    add_box(x, t, -0.5, 0.5);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxSize = 0.17;  // more than the 0.13 between a corner and the ball
    const auto r = mio::tetrahedralize(triangles(x, t), o);
    ASSERT_EQ(r.mNumRegions, 2);
    const std::vector<double> volume = expect_conforming(r);
    EXPECT_NEAR(volume[1], 1.0, 1e-9);  // the box's edges are followed
    EXPECT_LT(r.mHausdorffToSurface, 0.02);
    EXPECT_GT(r.mMinDihedralDeg, 10.0);
}

// The octree backend keeps the regions and the CAD faces: a box in a box gives two
// regions that share their interface, and the capped cylinder's faces become Side
// regions on the fitted boundary.
TEST(Tetrahedralize, TheOctreeBackendKeepsRegionsAndFaces) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    add_box(x, t, 0.3, 0.6, true);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxSize = 0.1;
    const auto r = mio::tetrahedralize(triangles(x, t), o);
    ASSERT_EQ(r.mNumRegions, 2);
    EXPECT_TRUE(r.mWarnings.empty());
    (void)expect_conforming(r);
    double vol[2] = {0.0, 0.0};
    const double* p = r.mMesh.Points().As<double>();
    const auto cells = r.mMesh.Cells(0);
    const mio::NDArray& region = r.mMesh.CellData(mio::kTetrahedralizeRegion, 0);
    for (std::size_t c = 0; c < cells.NumCells(); ++c) {
        std::array<const double*, 4> q{};
        for (std::size_t k = 0; k < 4; ++k)
            q[k] = p + 3 * mio::detail::read_int(cells.Conn(), 4 * c + k);
        const double a[3] = {q[1][0] - q[0][0], q[1][1] - q[0][1], q[1][2] - q[0][2]};
        const double b[3] = {q[2][0] - q[0][0], q[2][1] - q[0][1], q[2][2] - q[0][2]};
        const double d[3] = {q[3][0] - q[0][0], q[3][1] - q[0][1], q[3][2] - q[0][2]};
        const double v = (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
                          a[2] * (b[0] * d[1] - b[1] * d[0])) /
                         6.0;
        EXPECT_GT(v, 0.0) << c;
        vol[mio::detail::read_int(region, c)] += v;
    }
    EXPECT_NEAR(vol[0], 1.0 - 0.027, 0.02);
    EXPECT_NEAR(vol[1], 0.027, 0.005);

    const mio::Mesh s = skin(brep_solids::capped_cylinder(1.0, 2.0), 0.4);
    const auto c = mio::tetrahedralize(s, o);
    std::size_t sides = 0, entries = 0;
    for (std::size_t i = 0; i < c.mMesh.NumRegions(); ++i) {
        const mio::Region& r_r = c.mMesh.Region(i);
        if (r_r.mKind == mio::RegionKind::Side) {
            ++sides;
            entries += r_r.NumEntries();
        }
    }
    EXPECT_EQ(sides, 3u);  // the side and the two caps
    EXPECT_EQ(static_cast<std::int64_t>(entries), c.mNumBoundaryTriangles);
    const mio::NDArray& face = c.mMesh.CellData("cad:face", 1);
    for (std::size_t i = 0; i < c.mMesh.Cells(1).NumCells(); ++i)
        EXPECT_GE(mio::detail::read_int(face, i), 0) << i;
    // max_cells bounds it too.
    o = {};
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxCells = 2;
    EXPECT_THROW((void)mio::tetrahedralize(s, o), std::length_error);
}

// Roadmap 6.7.6: the sphere's skin filled. Every tetrahedron is positive,
// the surface's triangles are facets of exactly one, the volume is the
// surface's own enclosed volume (so within the skin's chordal error of
// 4/3 pi), and two runs agree.
TEST(Tetrahedralize, TheSphereIsFilledKeepingItsSkin) {
    if (!mio::tetrahedralize_has_netgen())
        GTEST_SKIP() << "built without Netgen";
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.2);
    mio::TetrahedralizeOptions o;
    o.mMaxSize = 0.2;
    const auto r = mio::tetrahedralize(s, o);
    std::printf(
        "[6.7] sphere: %lld tetrahedra, %lld new points, dihedral %.1f to %.1f, volume "
        "%.6f (4/3 pi %.6f)\n",
        static_cast<long long>(r.mNumTetrahedra), static_cast<long long>(r.mNumNewPoints),
        r.mMinDihedralDeg, r.mMaxDihedralDeg, r.mVolume, 4.0 / 3.0 * kPi);
    EXPECT_TRUE(r.mBoundaryPreserved);
    EXPECT_EQ(r.mHausdorffToSurface, 0.0);
    EXPECT_EQ(r.mNumRegions, 1);
    EXPECT_GT(r.mNumNewPoints, 0);
    EXPECT_GT(r.mMinDihedralDeg, 0.0);
    EXPECT_LT(r.mMaxDihedralDeg, 180.0);
    EXPECT_NEAR(r.mVolume, 4.0 / 3.0 * kPi, 0.05);
    // The input's points first, unchanged.
    const double* p0 = s.Points().As<double>();
    const double* p1 = r.mMesh.Points().As<double>();
    for (std::size_t i = 0; i < 3 * s.NumPoints(); ++i)
        ASSERT_EQ(p0[i], p1[i]) << i;
    // Each surface triangle a facet of one tetrahedron, every other facet of
    // two.
    const auto f = facets(r.mMesh);
    std::set<std::array<std::int64_t, 3>> surface;
    const auto tri = s.Cells(0);
    for (std::size_t c = 0; c < tri.NumCells(); ++c) {
        std::array<std::int64_t, 3> k{};
        for (std::size_t j = 0; j < 3; ++j)
            k[j] = mio::detail::read_int(tri.Conn(), 3 * c + j);
        std::sort(k.begin(), k.end());
        surface.insert(k);
        ASSERT_TRUE(f.count(k)) << c;
        EXPECT_EQ(f.at(k), 1) << c;
    }
    for (const auto& [k, n] : f)
        if (!surface.count(k)) {
            EXPECT_EQ(n, 2);
        }
    EXPECT_EQ(digest(mio::tetrahedralize(s, o).mMesh), digest(r.mMesh));
    // A smaller size gives more tetrahedra.
    o.mMaxSize = 0.1;
    EXPECT_GT(mio::tetrahedralize(s, o).mNumTetrahedra, r.mNumTetrahedra);
}

// Roadmap 7.7.2: the installed TetGen and Gmsh as named meshers, run as
// separate processes; each keeps the sphere's skin (checked by the core).
TEST(Tetrahedralize, ExternalMeshersKeepTheSkin) {
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.25);
    int ran = 0;
    for (const char* p_name : {"tetgen", "gmsh"}) {
        const auto names = mio::tetrahedralize_backends();
        if (std::find(names.begin(), names.end(), p_name) == names.end())
            continue;
        ++ran;
        mio::TetrahedralizeOptions o;
        o.mBackend = mio::TetrahedralizeBackend::Named;
        o.mProvider = p_name;
        o.mMaxSize = 0.25;
        const auto r = mio::tetrahedralize(s, o);
        EXPECT_EQ(r.mBackend, p_name);
        EXPECT_TRUE(r.mBoundaryPreserved) << p_name;
        EXPECT_EQ(r.mHausdorffToSurface, 0.0) << p_name;
        EXPECT_GT(r.mNumTetrahedra, 0) << p_name;
        EXPECT_NEAR(r.mVolume, 4.0 / 3.0 * kPi, 0.1) << p_name;
        const double* p0 = s.Points().As<double>();
        const double* p1 = r.mMesh.Points().As<double>();
        for (std::size_t i = 0; i < 3 * s.NumPoints(); ++i)
            ASSERT_EQ(p0[i], p1[i]) << p_name << " " << i;
        // Two regions, a box in a box, through the same program.
        std::vector<double> x;
        std::vector<std::int64_t> t;
        add_box(x, t, 0.0, 3.0);
        add_box(x, t, 1.0, 2.0);
        const auto two = mio::tetrahedralize(triangles(x, t), o);
        EXPECT_EQ(two.mNumRegions, 2) << p_name;
        EXPECT_TRUE(two.mBoundaryPreserved) << p_name;
        EXPECT_NEAR(two.mVolume, 27.0, 1e-9) << p_name;
    }
    if (!ran)
        GTEST_SKIP() << "neither tetgen nor gmsh is installed";
}

// A named mesher that fits its own boundary (`mKeepsBoundary` false, as
// fTetWild): a fan of tetrahedra from the region's centroid to its triangles
// pushed out by 0.1%. Its points are all new, its boundary is the tetrahedra's
// facets, and the distance to the skin is measured instead of refused.
TEST(Tetrahedralize, AFittingMesherIsMeasuredNotRefused) {
    mio::TetMesherProvider p;
    p.mName = "test_fitting";
    p.mKeepsBoundary = false;
    p.mMeshRegion = [](const mio::TetMeshRegionRequest& rRequest) {
        mio::TetMeshRegionResult r;
        std::array<double, 3> c{0.0, 0.0, 0.0};
        for (const auto& r_p : rRequest.mPoints)
            for (std::size_t k = 0; k < 3; ++k)
                c[k] += r_p[k] / static_cast<double>(rRequest.mPoints.size());
        for (const auto& r_p : rRequest.mPoints)
            r.mPoints.push_back({c[0] + 1.001 * (r_p[0] - c[0]), c[1] + 1.001 * (r_p[1] - c[1]),
                                 c[2] + 1.001 * (r_p[2] - c[2])});
        const auto centre = static_cast<std::int64_t>(r.mPoints.size());
        r.mPoints.push_back(c);
        for (const auto& r_t : rRequest.mTriangles)
            r.mTets.push_back({centre, r_t[0], r_t[1], r_t[2]});
        r.mBoundaryPreserved = false;
        return r;
    };
    mio::add_tet_mesher(p);
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.25);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Named;
    o.mProvider = "test_fitting";
    const auto r = mio::tetrahedralize(s, o);
    mio::remove_tet_mesher("test_fitting");
    EXPECT_EQ(r.mBackend, "test_fitting");
    EXPECT_FALSE(r.mBoundaryPreserved);
    EXPECT_EQ(r.mNumPoints, static_cast<std::int64_t>(s.NumPoints()) + 1);
    EXPECT_EQ(r.mNumNewPoints, r.mNumPoints);
    EXPECT_GT(r.mHausdorffToSurface, 0.0);
    EXPECT_LT(r.mHausdorffToSurface, 2e-3);
    std::size_t n_tri = 0;
    for (std::size_t b = 0; b < s.NumCellBlocks(); ++b)
        if (std::string(s.Cells(b).Type()) == "triangle")
            n_tri += s.Cells(b).NumCells();
    EXPECT_EQ(r.mNumBoundaryTriangles, static_cast<std::int64_t>(n_tri));
    EXPECT_EQ(r.mNumTetrahedra, static_cast<std::int64_t>(n_tri));
    EXPECT_NEAR(r.mVolume, 4.0 / 3.0 * kPi, 0.1);
}

// The installed fTetWild (FloatTetwild_bin) as a named mesher: the boundary
// fitted within its envelope, the distance measured, the volume close.
TEST(Tetrahedralize, FTetWildFitsTheSkin) {
    const auto names = mio::tetrahedralize_backends();
    if (std::find(names.begin(), names.end(), "ftetwild") == names.end())
        GTEST_SKIP() << "fTetWild (FloatTetwild_bin) is not installed";
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.25);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Named;
    o.mProvider = "ftetwild";
    o.mMaxSize = 0.25;
    const auto r = mio::tetrahedralize(s, o);
    EXPECT_EQ(r.mBackend, "ftetwild");
    EXPECT_FALSE(r.mBoundaryPreserved);
    EXPECT_GT(r.mNumTetrahedra, 0);
    EXPECT_LT(r.mHausdorffToSurface, 0.02);
    EXPECT_NEAR(r.mVolume, 4.0 / 3.0 * kPi, 0.1);
    EXPECT_GT(r.mMinDihedralDeg, 0.0);
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 3.0);
    add_box(x, t, 1.0, 2.0);
    const auto two = mio::tetrahedralize(triangles(x, t), o);
    EXPECT_EQ(two.mNumRegions, 2);
    EXPECT_NEAR(two.mVolume, 27.0, 0.27);
}

// Roadmap 6.7.4 and 6.7.6: a box inside a box gives two cell regions that
// share the inner box's triangles; facing in, a shell is turned.
TEST(Tetrahedralize, ABoxInABoxGivesTwoRegions) {
    if (!mio::tetrahedralize_has_netgen())
        GTEST_SKIP() << "built without Netgen";
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    add_box(x, t, 0.3, 0.6, true);  // facing in: turned
    mio::TetrahedralizeOptions o;
    o.mMaxSize = 0.25;
    const auto r = mio::tetrahedralize(triangles(x, t), o);
    ASSERT_EQ(r.mNumRegions, 2);
    EXPECT_NEAR(r.mVolume, 1.0, 1e-12);
    double vol[2] = {0.0, 0.0};
    const double* p = r.mMesh.Points().As<double>();
    const auto cells = r.mMesh.Cells(0);
    const mio::NDArray& region = r.mMesh.CellData(mio::kTetrahedralizeRegion, 0);
    for (std::size_t c = 0; c < cells.NumCells(); ++c) {
        std::array<const double*, 4> q{};
        for (std::size_t k = 0; k < 4; ++k)
            q[k] = p + 3 * mio::detail::read_int(cells.Conn(), 4 * c + k);
        const double a[3] = {q[1][0] - q[0][0], q[1][1] - q[0][1], q[1][2] - q[0][2]};
        const double b[3] = {q[2][0] - q[0][0], q[2][1] - q[0][1], q[2][2] - q[0][2]};
        const double d[3] = {q[3][0] - q[0][0], q[3][1] - q[0][1], q[3][2] - q[0][2]};
        const double v = (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
                          a[2] * (b[0] * d[1] - b[1] * d[0])) /
                         6.0;
        EXPECT_GT(v, 0.0) << c;
        vol[mio::detail::read_int(region, c)] += v;
    }
    EXPECT_NEAR(vol[0], 1.0 - 0.027, 1e-12);
    EXPECT_NEAR(vol[1], 0.027, 1e-12);
    EXPECT_TRUE(r.mMesh.HasRegion("region:0", mio::RegionKind::Cell));
    EXPECT_TRUE(r.mMesh.HasRegion("region:1", mio::RegionKind::Cell));
    // The inner box's triangles are a facet of a tetrahedron on each side.
    const auto f = facets(r.mMesh);
    for (std::size_t c = 12; c < 24; ++c) {
        std::array<std::int64_t, 3> k{t[3 * c], t[3 * c + 1], t[3 * c + 2]};
        std::sort(k.begin(), k.end());
        EXPECT_EQ(f.at(k), 2) << c;
    }
}

// The CAD faces become Side regions on the tetrahedra's facets, one per
// face of the model.
TEST(Tetrahedralize, CadFacesBecomeSideRegions) {
    if (!mio::tetrahedralize_has_netgen())
        GTEST_SKIP() << "built without Netgen";
    const mio::Mesh s = skin(brep_solids::capped_cylinder(1.0, 2.0), 0.4);
    const auto r = mio::tetrahedralize(s);
    std::size_t sides = 0, entries = 0;
    for (std::size_t i = 0; i < r.mMesh.NumRegions(); ++i) {
        const mio::Region& r_r = r.mMesh.Region(i);
        if (r_r.mKind == mio::RegionKind::Side) {
            ++sides;
            entries += r_r.NumEntries();
        }
    }
    EXPECT_EQ(sides, 3u);  // the side and the two caps
    EXPECT_EQ(entries, s.Cells(0).NumCells());
    EXPECT_TRUE(r.mMesh.HasCellData("cad:face"));
}

// Roadmap 6.9.1 with 6.7: the volume behind a boundary layer. The sphere's
// layers grown inward, their cap filled: the cap's triangles are facets of
// the tetrahedra, so the two meshes conform along it.
TEST(Tetrahedralize, TheVolumeBehindABoundaryLayerConforms) {
    if (!mio::tetrahedralize_has_netgen())
        GTEST_SKIP() << "built without Netgen";
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.25);
    mio::BoundaryLayerOptions bo;
    bo.mFirstHeight = 0.02;
    bo.mNumLayers = 3;
    bo.mReverse = true;
    const auto layers = mio::boundary_layer(s, bo);
    ASSERT_TRUE(layers.mCapClosed);
    // The cap alone: the triangle cells of the cap region.
    const mio::Mesh& lm = layers.mMesh;
    const std::size_t cap_at = lm.FindRegion(mio::kBoundaryLayerCap, mio::RegionKind::Cell);
    ASSERT_NE(cap_at, mio::Mesh::npos);
    const mio::Region& cap = lm.Region(cap_at);
    std::vector<std::int64_t> global(cap.NumEntries());
    for (std::size_t i = 0; i < global.size(); ++i)
        global[i] = mio::detail::read_int(cap.mEntries, i);
    std::vector<std::int64_t> conn;
    std::size_t first = 0;
    for (std::size_t b = 0; b < lm.NumCellBlocks(); ++b) {
        const auto cells = lm.Cells(b);
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            const auto g = static_cast<std::int64_t>(first + c);
            if (cells.Type() == "triangle" && std::binary_search(global.begin(), global.end(), g))
                for (std::size_t k = 0; k < 3; ++k)
                    conn.push_back(mio::detail::read_int(cells.Conn(), 3 * c + k));
        }
        first += cells.NumCells();
    }
    ASSERT_FALSE(conn.empty());
    std::vector<double> x(lm.Points().As<double>(), lm.Points().As<double>() + 3 * lm.NumPoints());
    // The cap faces away from the wall, into the sphere's middle: turned
    // outward by the operation, as every shell is.
    const auto r = mio::tetrahedralize(triangles(x, conn));
    EXPECT_TRUE(r.mBoundaryPreserved);
    const auto f = facets(r.mMesh);
    for (std::size_t c = 0; c < conn.size() / 3; ++c) {
        std::array<std::int64_t, 3> k{conn[3 * c], conn[3 * c + 1], conn[3 * c + 2]};
        std::sort(k.begin(), k.end());
        EXPECT_EQ(f.count(k), 1u) << c;
    }
}

namespace {

mio::TetrahedralizeResult native(const mio::Mesh& rS, mio::TetrahedralizeOptions O = {}) {
    O.mBackend = mio::TetrahedralizeBackend::Native;
    return mio::tetrahedralize(rS, O);
}

/// Each region's volume, every tetrahedron checked positive.
std::vector<double> region_volumes(const mio::TetrahedralizeResult& rR) {
    std::vector<double> out(static_cast<std::size_t>(rR.mNumRegions), 0.0);
    const double* p = rR.mMesh.Points().As<double>();
    const auto cells = rR.mMesh.Cells(0);
    const mio::NDArray& region = rR.mMesh.CellData(mio::kTetrahedralizeRegion, 0);
    for (std::size_t c = 0; c < cells.NumCells(); ++c) {
        std::array<mio::detail::Vec3, 4> q{};
        for (std::size_t k = 0; k < 4; ++k)
            for (std::size_t d = 0; d < 3; ++d)
                q[k][d] = p[3 * mio::detail::read_int(cells.Conn(), 4 * c + k) +
                            static_cast<std::int64_t>(d)];
        const double v = mio::detail::triple_product(mio::detail::vec3_sub(q[1], q[0]),
                                                     mio::detail::vec3_sub(q[2], q[0]),
                                                     mio::detail::vec3_sub(q[3], q[0])) /
                         6.0;
        EXPECT_GT(v, 0.0) << c;
        out[static_cast<std::size_t>(mio::detail::read_int(region, c))] += v;
    }
    return out;
}

/// The leaves hook of the split-triangle path, undone at the end of the test.
struct KeepEdgePoints {
    KeepEdgePoints() { mio::detail::tet_native_keep_edge_points(true); }
    ~KeepEdgePoints() { mio::detail::tet_native_keep_edge_points(false); }
    KeepEdgePoints(const KeepEdgePoints&) = delete;
    KeepEdgePoints& operator=(const KeepEdgePoints&) = delete;
};

/// Two polygons of N corners apart along x, one turned: a drum whose sides'
/// diagonals all bend in.
mio::Mesh twisted_drum(int N, double Twist, double Length) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    for (int side = 0; side < 2; ++side)
        for (int k = 0; k < N; ++k) {
            const double a = 2.0 * kPi * k / N + side * Twist;
            x.insert(x.end(), {Length * side, std::cos(a), std::sin(a)});
        }
    for (std::int64_t k = 0; k + 2 < N; ++k) {
        for (const std::int64_t v : {std::int64_t{0}, k + 2, k + 1})
            t.push_back(v);
        for (const std::int64_t v : {std::int64_t{0}, k + 1, k + 2})
            t.push_back(v + N);
    }
    for (std::int64_t k = 0; k < N; ++k) {
        const std::int64_t n = (k + 1) % N;
        for (const std::int64_t v : {k, n, n + N, k, n + N, k + N})
            t.push_back(v);
    }
    return triangles(x, t);
}

}  // namespace

TEST(TetrahedralizeNative, TheSphereIsFilledKeepingItsSkin) {
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.2);
    const auto r = native(s);
    EXPECT_EQ(r.mBackend, "native");
    EXPECT_TRUE(r.mBoundaryPreserved);
    EXPECT_FALSE(r.mBoundarySubdivided);
    EXPECT_EQ(r.mNumBoundaryPointsAdded, 0);
    EXPECT_EQ(r.mHausdorffToSurface, 0.0);
    EXPECT_TRUE(r.mWarnings.empty());
    EXPECT_GT(r.mMinDihedralDeg, 15.0);
    EXPECT_GT(r.mNumNewPoints, 0);
    // The surface's points first, unchanged; its triangles the free facets.
    ASSERT_GE(r.mMesh.NumPoints(), s.NumPoints());
    const double* a = s.Points().As<double>();
    const double* b = r.mMesh.Points().As<double>();
    EXPECT_TRUE(std::equal(a, a + 3 * s.NumPoints(), b));
    const auto f = facets(r.mMesh);
    std::size_t free = 0;
    for (const auto& [key, n] : f)
        free += n == 1;
    EXPECT_EQ(free, s.Cells(0).NumCells());
    for (std::size_t c = 0; c < s.Cells(0).NumCells(); ++c) {
        std::array<std::int64_t, 3> k{};
        for (std::size_t j = 0; j < 3; ++j)
            k[j] = mio::detail::read_int(s.Cells(0).Conn(), 3 * c + j);
        std::sort(k.begin(), k.end());
        EXPECT_EQ(f.at(k), 1) << c;
    }
    EXPECT_EQ(digest(native(s).mMesh), digest(r.mMesh));
}

TEST(TetrahedralizeNative, NestedRegionsShareTheirInterface) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    add_box(x, t, 0.2, 0.8, true);  // facing in: turned
    add_box(x, t, 0.3, 0.6);
    mio::TetrahedralizeOptions o;
    o.mMaxSize = 0.25;
    const auto r = native(triangles(x, t), o);
    ASSERT_EQ(r.mNumRegions, 3);
    EXPECT_TRUE(r.mBoundaryPreserved);
    const auto v = region_volumes(r);
    EXPECT_NEAR(v[0], 1.0 - 0.216, 1e-12);
    EXPECT_NEAR(v[1], 0.216 - 0.027, 1e-12);
    EXPECT_NEAR(v[2], 0.027, 1e-12);
    const auto f = facets(r.mMesh);
    for (std::size_t c = 0; c < t.size() / 3; ++c) {
        std::array<std::int64_t, 3> k{t[3 * c], t[3 * c + 1], t[3 * c + 2]};
        std::sort(k.begin(), k.end());
        EXPECT_EQ(f.at(k), c < 12 ? 1 : 2) << c;
    }
}

// Two boxes with a side in common, each with its own copy of the points there:
// two regions that share the side.
TEST(TetrahedralizeNative, RegionsThatTouchConform) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    add_box(x, t, 0.0, 1.0);
    // Mirrored, so that both cut the side along the same diagonal.
    for (std::size_t i = 8; i < 16; ++i)
        x[3 * i] = 2.0 - x[3 * i];
    const auto r = native(triangles(x, t));
    ASSERT_EQ(r.mNumRegions, 2);
    EXPECT_TRUE(r.mBoundaryPreserved);
    ASSERT_EQ(r.mWarnings.size(), 1u);
    EXPECT_NE(r.mWarnings[0].find("4 of the surface's points coincide"), std::string::npos);
    const auto v = region_volumes(r);
    EXPECT_NEAR(v[0], 1.0, 1e-12);
    EXPECT_NEAR(v[1], 1.0, 1e-12);
    const auto f = facets(r.mMesh);
    std::size_t shared = 0;
    for (std::size_t c = 0; c < 24; ++c) {
        std::array<std::int64_t, 3> k{};
        for (std::size_t j = 0; j < 3; ++j)
            k[j] = mio::detail::read_int(r.mMesh.Cells(1).Conn(), 3 * c + j);
        std::sort(k.begin(), k.end());
        ASSERT_EQ(f.count(k), 1u) << c;
        shared += f.at(k) == 2;
    }
    EXPECT_EQ(shared, 4u);  // two triangles, listed by each box
}

TEST(TetrahedralizeNative, CadFacesBecomeSideRegions) {
    const mio::Mesh s = skin(brep_solids::capped_cylinder(1.0, 2.0), 0.4);
    const auto r = native(s);
    std::size_t sides = 0, entries = 0;
    for (std::size_t i = 0; i < r.mMesh.NumRegions(); ++i) {
        const mio::Region& r_r = r.mMesh.Region(i);
        if (r_r.mKind == mio::RegionKind::Side) {
            ++sides;
            entries += r_r.NumEntries();
        }
    }
    EXPECT_EQ(sides, 3u);
    EXPECT_EQ(entries, s.Cells(0).NumCells());
}

// Points left on the surface's edges (by a hook: no surface tried needs them):
// the triangles are split, the pieces keep their face, the result says so, and
// strict_boundary refuses.
TEST(TetrahedralizeNative, SplitTrianglesAreReportedAndKeepTheirFace) {
    mio::Mesh s = twisted_drum(8, 0.35, 12.0);
    {
        mio::NDArray face = mio::NDArray::Uninit(mio::DType::Int64, {s.Cells(0).NumCells()});
        for (std::size_t c = 0; c < s.Cells(0).NumCells(); ++c)
            face.As<std::int64_t>()[c] = static_cast<std::int64_t>(c);
        std::vector<mio::NDArray> blocks;
        blocks.push_back(std::move(face));
        s.AddCellData("cad:face", std::move(blocks));
    }
    const auto whole = native(s);
    EXPECT_TRUE(whole.mBoundaryPreserved);
    const KeepEdgePoints hook;
    const auto r = native(s);
    if (r.mNumBoundaryPointsAdded == 0)
        GTEST_SKIP() << "the drum needed no point on its edges";
    EXPECT_TRUE(r.mBoundarySubdivided);
    EXPECT_FALSE(r.mBoundaryPreserved);
    EXPECT_EQ(r.mWarnings.size(), 1u);
    EXPECT_LT(r.mHausdorffToSurface, 1e-12);
    EXPECT_NEAR(r.mVolume, whole.mVolume, 1e-9 * whole.mVolume);
    EXPECT_GT(r.mNumBoundaryTriangles, static_cast<std::int64_t>(s.Cells(0).NumCells()));
    // The pieces of each triangle have its area.
    const auto area = [](const mio::Mesh& rM, std::size_t Block, std::size_t C) {
        std::array<mio::detail::Vec3, 3> q{};
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t d = 0; d < 3; ++d)
                q[k][d] =
                    rM.Points()
                        .As<double>()[3 * mio::detail::read_int(rM.Cells(Block).Conn(), 3 * C + k) +
                                      static_cast<std::int64_t>(d)];
        const auto n = mio::detail::vec3_cross(mio::detail::vec3_sub(q[1], q[0]),
                                               mio::detail::vec3_sub(q[2], q[0]));
        return 0.5 * std::sqrt(mio::detail::vec3_dot(n, n));
    };
    std::vector<double> sum(s.Cells(0).NumCells(), 0.0);
    for (std::size_t c = 0; c < r.mMesh.Cells(1).NumCells(); ++c)
        sum[static_cast<std::size_t>(mio::detail::read_int(r.mMesh.CellData("cad:face", 1), c))] +=
            area(r.mMesh, 1, c);
    for (std::size_t c = 0; c < sum.size(); ++c)
        EXPECT_NEAR(sum[c], area(s, 0, c), 1e-9) << c;
    mio::TetrahedralizeOptions o;
    o.mStrictBoundary = true;
    EXPECT_THROW((void)native(s, o), std::runtime_error);
}

TEST(TetrahedralizeNative, RefusalsAreByName) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    add_box(x, t, 0.5, 1.5);
    try {
        (void)native(triangles(x, t));
        ADD_FAILURE() << "two boxes that cross were meshed";
    } catch (const std::runtime_error& rErr) {
        EXPECT_NE(std::string(rErr.what()).find("cross"), std::string::npos) << rErr.what();
    }
    // Unless it may be mended first.
    mio::TetrahedralizeOptions mend;
    mend.mResolveIntersections = true;
    const mio::Mesh ball = mio::icosa_sphere(1.0, 3);
    std::vector<double> two;
    std::vector<std::int64_t> tri;
    for (const double at : {0.0, 1.5}) {
        const auto base = static_cast<std::int64_t>(two.size() / 3);
        for (std::size_t i = 0; i < ball.NumPoints(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                two.push_back(mio::detail::read_double(ball.Points(), 3 * i + k) +
                              (k == 0 ? at : 0.0));
        const auto cb = ball.Cells(0);
        for (std::size_t i = 0; i < 3 * cb.NumCells(); ++i)
            tri.push_back(base + mio::detail::read_int(cb.Conn(), i));
    }
    const auto mended = native(triangles(two, tri), mend);
    EXPECT_TRUE(mended.mSurfaceChanged);
    EXPECT_GT(mended.mNumIntersectionsResolved, 0);
    EXPECT_GT(mended.mSurfaceDeviation, 0.0);
    EXPECT_LE(mended.mNumForcedFlatTetrahedra, mended.mNumFlatTetrahedra);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mStrictBoundary = true;
    std::vector<double> bx;
    std::vector<std::int64_t> bt;
    add_box(bx, bt, 0.0, 1.0);
    EXPECT_THROW((void)mio::tetrahedralize(triangles(bx, bt), o), std::invalid_argument);
    o = {};
    o.mMaxCells = 2;
    o.mMaxSize = 0.1;
    EXPECT_THROW((void)native(triangles(bx, bt), o), std::length_error);
    // By name, as any other mesher.
    o = {};
    o.mBackend = mio::TetrahedralizeBackend::Named;
    o.mProvider = "native";
    EXPECT_EQ(mio::tetrahedralize(triangles(bx, bt), o).mBackend, "native");
    const auto names = mio::tetrahedralize_backends();
    EXPECT_TRUE(std::binary_search(names.begin(), names.end(), std::string("native")));
}

TEST(Tetrahedralize, RefusalsAreByName) {
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 1.0);
    // Open: a triangle left out.
    std::vector<std::int64_t> open(t.begin(), t.end() - 3);
    EXPECT_THROW((void)mio::tetrahedralize(triangles(x, open)), std::invalid_argument);
    mio::TetrahedralizeOptions o;
    o.mGrading = 2.0;
    EXPECT_THROW((void)mio::tetrahedralize(triangles(x, t), o), std::invalid_argument);
    o = {};
    o.mMaxSize = -1.0;
    EXPECT_THROW((void)mio::tetrahedralize(triangles(x, t), o), std::invalid_argument);
    o = {};
    o.mBackend = static_cast<mio::TetrahedralizeBackend>(9);
    EXPECT_THROW((void)mio::tetrahedralize(triangles(x, t), o), std::invalid_argument);
    // A quad block.
    mio::Mesh q;
    mio::NDArray p = mio::NDArray::Uninit(mio::DType::Float64, {4, 3});
    const double c4[12] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    std::copy(c4, c4 + 12, p.As<double>());
    q.AssignPoints(std::move(p));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {1, 4});
    for (std::int64_t i = 0; i < 4; ++i)
        c.As<std::int64_t>()[i] = i;
    q.AddCellBlock("quad", std::move(c));
    EXPECT_THROW((void)mio::tetrahedralize(q), std::invalid_argument);
    if (mio::tetrahedralize_has_netgen()) {
        o = {};
        o.mMaxCells = 2;
        o.mMaxSize = 0.1;
        EXPECT_THROW((void)mio::tetrahedralize(triangles(x, t), o), std::length_error);
    }
}

// post_optimize: optimize_volume on each region after the backend. The worst
// tetrahedron is no worse, the volume and the boundary are unchanged, the
// points stay where they were on the boundary, and two regions still share
// their interface; with a mesher that keeps the skin, it still keeps it.
TEST(Tetrahedralize, PostOptimizeRaisesTheWorstAndKeepsTheSkin) {
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.3);
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Octree;
    o.mMaxSize = 0.3;
    const auto plain = mio::tetrahedralize(s, o);
    o.mPostOptimize = true;
    const auto opt = mio::tetrahedralize(s, o);
    EXPECT_GE(opt.mMinDihedralDeg, plain.mMinDihedralDeg - 1e-9);
    EXPECT_NEAR(opt.mVolume, plain.mVolume, 1e-12 * plain.mVolume);
    EXPECT_EQ(opt.mNumPoints, plain.mNumPoints);
    EXPECT_EQ(opt.mNumBoundaryTriangles, plain.mNumBoundaryTriangles);
    EXPECT_EQ(opt.mHausdorffToSurface, plain.mHausdorffToSurface);
    // The boundary facets, as point coordinates, are the same set.
    const auto boundary = [](const mio::Mesh& rM) {
        std::set<std::array<double, 9>> out;
        const double* p = rM.Points().As<double>();
        for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b) {
            const auto cells = rM.Cells(b);
            if (std::string(cells.Type()) != "triangle")
                continue;
            for (std::size_t t = 0; t < cells.NumCells(); ++t) {
                std::array<std::array<double, 3>, 3> v{};
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t d = 0; d < 3; ++d)
                        v[k][d] = p[3 * mio::detail::read_int(cells.Conn(), 3 * t + k) + d];
                std::sort(v.begin(), v.end());
                out.insert({v[0][0], v[0][1], v[0][2], v[1][0], v[1][1], v[1][2], v[2][0], v[2][1],
                            v[2][2]});
            }
        }
        return out;
    };
    EXPECT_EQ(boundary(opt.mMesh), boundary(plain.mMesh));
    // Two regions: each optimised on its own, their interface kept.
    std::vector<double> x;
    std::vector<std::int64_t> t;
    add_box(x, t, 0.0, 3.0);
    add_box(x, t, 1.0, 2.0);
    const auto two = mio::tetrahedralize(triangles(x, t), o);
    EXPECT_EQ(two.mNumRegions, 2);
    EXPECT_NEAR(two.mVolume, 27.0, 1e-9);
    std::map<std::array<std::int64_t, 3>, int> uses;
    const auto tets = two.mMesh.Cells(0);
    ASSERT_EQ(std::string(tets.Type()), "tetra");
    static constexpr int kFace[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
    for (std::size_t c = 0; c < tets.NumCells(); ++c)
        for (const auto& r_f : kFace) {
            std::array<std::int64_t, 3> f{};
            for (std::size_t k = 0; k < 3; ++k)
                f[k] = mio::detail::read_int(tets.Conn(), 4 * c + static_cast<std::size_t>(r_f[k]));
            std::sort(f.begin(), f.end());
            ++uses[f];
        }
    for (const auto& [f, n] : uses)
        EXPECT_LE(n, 2) << "a facet in three tetrahedra";
    // A mesher that keeps the skin still keeps it.
    const auto names = mio::tetrahedralize_backends();
    for (const char* p_name : {"netgen", "tetgen"}) {
        if (std::find(names.begin(), names.end(), p_name) == names.end())
            continue;
        mio::TetrahedralizeOptions k;
        k.mBackend = mio::TetrahedralizeBackend::Named;
        k.mProvider = p_name;
        k.mMaxSize = 0.3;
        k.mPostOptimize = true;
        const auto r = mio::tetrahedralize(s, k);
        EXPECT_TRUE(r.mBoundaryPreserved) << p_name;
        k.mPostOptimize = false;
        EXPECT_GE(r.mMinDihedralDeg, mio::tetrahedralize(s, k).mMinDihedralDeg - 1e-9) << p_name;
    }
}

// A drum whose lids are fans of needles from one point of the rim, the rim going
// up and down a little: many of the needles take more points than their budget,
// and what one leaves behind must not put the next out of reach (with 100 needles a
// lid, 24 s before the mesh was put back as it was, 4 s since).
TEST(TetrahedralizeNative, NeedleFansKeepTheirTriangles) {
    constexpr std::int64_t n = 60;
    mio::Mesh skin;
    mio::NDArray points = mio::NDArray::Uninit(mio::DType::Float64, {2 * n, 3});
    for (std::int64_t s = 0; s < 2; ++s)
        for (std::int64_t i = 0; i < n; ++i) {
            const double a = 2.0 * 3.14159265358979323846 * static_cast<double>(i) / n;
            const double r = 1.0 + 1e-4 * std::sin(7.3 * static_cast<double>(i + s));
            double* p = points.As<double>() + 3 * (s * n + i);
            p[0] = r * std::cos(a);
            p[1] = r * std::sin(a);
            p[2] = static_cast<double>(s) + 1e-4 * std::sin(3.1 * static_cast<double>(i + s));
        }
    std::vector<std::int64_t> tri;
    for (std::int64_t i = 0; i < n; ++i) {
        const std::int64_t j = (i + 1) % n;
        tri.insert(tri.end(), {i, j, n + j, i, n + j, n + i});
    }
    for (std::int64_t i = 1; i + 1 < n; ++i) {
        tri.insert(tri.end(), {0, i + 1, i});
        const std::int64_t o = n + n / 2;
        tri.insert(tri.end(), {o, n + (n / 2 + i) % n, n + (n / 2 + i + 1) % n});
    }
    mio::NDArray conn = mio::NDArray::Uninit(mio::DType::Int64, {tri.size() / 3, 3});
    std::copy(tri.begin(), tri.end(), conn.As<std::int64_t>());
    skin.AssignPoints(std::move(points));
    skin.AddCellBlock("triangle", std::move(conn));
    mio::TetrahedralizeOptions o;
    o.mBackend = mio::TetrahedralizeBackend::Native;
    o.mOptimizeSteps = 0;
    const auto r = mio::tetrahedralize(skin, o);
    EXPECT_TRUE(r.mBoundaryPreserved);
    EXPECT_EQ(r.mNumBoundaryTriangles, static_cast<std::int64_t>(tri.size() / 3));
    EXPECT_NEAR(r.mVolume, 3.13, 0.03);
}
