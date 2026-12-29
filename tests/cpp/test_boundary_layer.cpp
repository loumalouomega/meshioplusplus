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
// boundary_layer (roadmap 6.9): prisms grown from a surface along its most
// normal normals, cut short where they would collide, never written folded.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <gtest/gtest.h>

#include "thread_sweep.hpp"

// Project includes
#include "brep_solids.hpp"
#include "../../src/cpp/benchmark/mesh_digest.hpp"
#include "../../src/cpp/src/detail/bernstein_jacobian.hpp"
#include "../../src/cpp/src/detail/layer_sweep.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/quality.hpp"

namespace {

namespace mio = meshioplusplus;
namespace mdt = meshioplusplus::detail;

constexpr double kPi = 3.14159265358979323846;

std::uint64_t digest(const mio::Mesh& rM) {
    mio::bench::MeshDigest d;
    d.Of(rM);
    return d.Value();
}

mio::Mesh skin(const mio::BrepInfo& rB, double H, mio::MeshCadQuads Q = mio::MeshCadQuads::None) {
    mio::MeshCadSurfaceOptions o;
    o.mTargetSize = H;
    mio::MeshCadSurfaceExtras ex;
    ex.mQuads = Q;
    return mio::mesh_cad_surface(rB, o, mio::MeshCadSizeSources{}, ex).mMesh;
}

mio::BoundaryLayerOptions layers(double H, int N, double G = 1.2) {
    mio::BoundaryLayerOptions o;
    o.mFirstHeight = H;
    o.mNumLayers = N;
    o.mGrowth = G;
    return o;
}

/// The volume a block's closed faces enclose (divergence theorem); quads
/// by their two triangles from corner 0.
double enclosed(const mio::Mesh& rM, std::size_t Block) {
    const double* x = rM.Points().As<double>();
    const auto cells = rM.Cells(Block);
    const std::size_t k = cells.NodesPerCell();
    double v = 0.0;
    for (std::size_t c = 0; c < cells.NumCells(); ++c) {
        std::array<std::int64_t, 4> p{};
        for (std::size_t i = 0; i < k; ++i)
            p[i] = mio::detail::read_int(cells.Conn(), k * c + i);
        const auto tet = [&](std::int64_t A, std::int64_t B, std::int64_t C) {
            const double* a = x + 3 * A;
            const double* b = x + 3 * B;
            const double* d = x + 3 * C;
            v += (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
                  a[2] * (b[0] * d[1] - b[1] * d[0])) /
                 6.0;
        };
        tet(p[0], p[1], p[2]);
        if (k == 4)
            tet(p[0], p[2], p[3]);
    }
    return v;
}

/// compute_quality's sum of the volume cells' volumes and their least
/// scaled Jacobian.
std::pair<double, double> cells_volume(const mio::Mesh& rM) {
    const mio::QualityReport q = mio::compute_quality(rM);
    double vol = 0.0, sj = 1.0;
    for (const auto& [name, r_blocks] : q.mCellArrays) {
        if (name != "quality:volume" && name != "quality:scaled_jacobian")
            continue;
        for (std::size_t b = 0; b < r_blocks.size(); ++b) {
            const std::string type(rM.Cells(b).Type());
            if (type != "wedge" && type != "hexahedron" && type != "pyramid" && type != "tetra")
                continue;
            const double* v = r_blocks[b].As<double>();
            for (std::size_t c = 0; c < rM.Cells(b).NumCells(); ++c) {
                if (name == "quality:volume")
                    vol += v[c];
                else
                    sj = std::min(sj, v[c]);
            }
        }
    }
    return {vol, sj};
}

}  // namespace

// The unit cube grown outward: at its edges and corners the most normal
// normal ((1, 1, 1) / sqrt 3 at a corner) and its stretch keep every face's
// layers their thickness, so the cap lies on the planes at the total
// thickness off the faces; the cells fill the shell between wall and cap.
TEST(BoundaryLayer, TheCubesCapKeepsItsThickness) {
    const mio::Mesh s = skin(brep_solids::box(), 0.25);
    const auto o = layers(0.01, 4, 1.3);
    const double total = 0.01 * (1.0 + 1.3 + 1.3 * 1.3 + 1.3 * 1.3 * 1.3);
    const auto r = mio::boundary_layer(s, o);
    EXPECT_EQ(r.mNumCollapsed, 0);
    EXPECT_EQ(r.mNumShrunk, 0);
    EXPECT_TRUE(r.mCapClosed);
    EXPECT_GT(r.mMinScaledJacobian, 0.1);
    EXPECT_NEAR(r.mMinThickness, total, 1e-12);
    // Every cap point lies on the cube grown by the total thickness.
    const double* x = r.mMesh.Points().As<double>();
    std::size_t cap = 0, wall = 0;
    for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b) {
        const auto& r_l = r.mMesh.CellData(mio::kBoundaryLayerName, b);
        if (mio::detail::read_int(r_l, 0) == o.mNumLayers + 1)
            cap = b;
        if (mio::detail::read_int(r_l, 0) == 0)
            wall = b;
    }
    const auto cells = r.mMesh.Cells(cap);
    for (std::size_t c = 0; c < cells.NumCells(); ++c)
        for (std::size_t i = 0; i < 3; ++i) {
            const auto p = static_cast<std::size_t>(mio::detail::read_int(cells.Conn(), 3 * c + i));
            double far = 0.0;
            for (std::size_t k = 0; k < 3; ++k)
                far = std::max({far, -x[3 * p + k], x[3 * p + k] - 1.0});
            EXPECT_NEAR(far, total, 1e-12) << p;
        }
    const auto [vol, sj] = cells_volume(r.mMesh);
    EXPECT_NEAR(vol, enclosed(r.mMesh, cap) - enclosed(r.mMesh, wall), 1e-12);
    EXPECT_GT(sj, 0.1);
}

// The sphere grown outward and inward: closed caps, the cells filling the
// shell exactly, every cell valid, and the result independent of threads.
TEST(BoundaryLayer, TheSphereGrowsBothWays) {
    const mio::Mesh s = skin(brep_solids::sphere(1.0), 0.2);
    for (const bool reverse : {false, true}) {
        auto o = layers(0.02, 3);
        o.mReverse = reverse;
        const auto r = mio::boundary_layer(s, o);
        std::printf("[6.9] sphere %s: %lld wedges, least scaled Jacobian %.3f, thickness %.4f\n",
                    reverse ? "inward" : "outward", static_cast<long long>(r.mNumWedges),
                    r.mMinScaledJacobian, r.mMinThickness);
        EXPECT_EQ(r.mNumCollapsed, 0) << reverse;
        EXPECT_EQ(r.mNumShrunk, 0) << reverse;
        EXPECT_TRUE(r.mCapClosed);
        EXPECT_GT(r.mMinScaledJacobian, 0.1);
        const auto [vol, sj] = cells_volume(r.mMesh);
        EXPECT_GT(sj, 0.1);
        // Thickness 0.02 (1 + 1.2 + 1.44): the shell's volume.
        const double t = 0.02 * 3.64;
        const double shell = reverse ? 4.0 / 3.0 * kPi * (1.0 - std::pow(1.0 - t, 3))
                                     : 4.0 / 3.0 * kPi * (std::pow(1.0 + t, 3) - 1.0);
        EXPECT_NEAR(vol / shell, 1.0, 0.03) << reverse;
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
        const std::uint64_t ref = digest(r.mMesh);
        const int saved = mio_test::max_threads();
        for (int threads : {1, 3}) {
            mio_test::set_threads(threads);
            EXPECT_EQ(digest(mio::boundary_layer(s, o).mMesh), ref) << threads;
        }
        mio_test::set_threads(saved);
#endif
    }
}

// A slab 0.05 thick grown inward 0.1: the layers growing toward each other
// stop at 0.45 of the gap, valid, the cap not crossing the middle.
TEST(BoundaryLayer, LayersStopBeforeTheyMeet) {
    const mio::Mesh s = skin(brep_solids::box(1.0, 1.0, 0.05), 0.1);
    auto o = layers(0.02, 4, 1.0);
    o.mReverse = true;
    const auto r = mio::boundary_layer(s, o);
    std::printf("[6.9] slab: %lld of the points thinner, thickness %.4f to %.4f\n",
                static_cast<long long>(r.mNumShrunk), r.mMinThickness, r.mMaxThickness);
    EXPECT_GT(r.mNumShrunk, 0);
    EXPECT_LE(r.mMaxThickness, 0.45 * 0.05 + 1e-12);
    EXPECT_GT(r.mMinScaledJacobian, 0.0);
    const auto [vol, sj] = cells_volume(r.mMesh);
    EXPECT_LT(vol, 0.05);  // inside the slab
    EXPECT_GT(sj, 0.0);
}

// An all-quad cube grows hexahedra; the face data is carried to the cells.
TEST(BoundaryLayer, QuadsGrowHexahedra) {
    const mio::Mesh s = skin(brep_solids::box(), 0.25, mio::MeshCadQuads::All);
    const auto r = mio::boundary_layer(s, layers(0.02, 2));
    EXPECT_GT(r.mNumHexahedra, 0);
    EXPECT_EQ(r.mNumWedges, 0);
    EXPECT_TRUE(r.mCapClosed);
    EXPECT_GT(r.mMinScaledJacobian, 0.1);
    ASSERT_TRUE(r.mMesh.HasCellData(mio::kMeshCadFaceName));
    for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b) {
        const auto& r_f = r.mMesh.CellData(mio::kMeshCadFaceName, b);
        for (std::size_t c = 0; c < r.mMesh.Cells(b).NumCells(); ++c) {
            const auto f = mio::detail::read_int(r_f, c);
            EXPECT_TRUE(f >= 0 && f < 6) << b << " " << c;
        }
    }
}

// The sweep alone: a point whose offsets are zero collapses its cells into
// a pyramid (one corner) and a tetrahedron (two), both positive, and the
// wall and cap faces come out split like their column.
TEST(BoundaryLayer, TheSweepCollapsesAPointIntoPyramidsAndTetrahedra) {
    // Two triangles of the unit square, normals +z; point 0 collapsed.
    const std::vector<double> x = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    mdt::LayerSweepInput in;
    in.pPoints = x.data();
    in.mNumPoints = 4;
    in.mFaces = {{0, 1, 2, -1}, {0, 2, 3, -1}};
    in.mLayers = 2;
    in.mDirections = {0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1};
    in.mOffsets = {0, 0, 0.1, 0.2, 0.1, 0.2, 0.1, 0.2};
    auto r = mdt::layer_sweep(in);
    EXPECT_EQ(r.mWedges.size(), 0u);
    EXPECT_EQ(r.mPyramids.size(), 4u);
    for (const auto& r_c : r.mPyramids)
        EXPECT_GT(mdt::layer_cell_scaled_jacobian(r.mPoints.data(), r_c, 5), 0.0);
    // Collapsing point 1 too leaves a tetrahedron per layer of the first
    // triangle.
    in.mOffsets = {0, 0, 0, 0, 0.1, 0.2, 0.1, 0.2};
    r = mdt::layer_sweep(in);
    EXPECT_EQ(r.mTetrahedra.size(), 2u);
    for (const auto& r_c : r.mTetrahedra)
        EXPECT_GT(mdt::layer_cell_scaled_jacobian(r.mPoints.data(), r_c, 4), 0.0);
    // A quad with a collapsed corner is split into two triangles' columns.
    in.mFaces = {{0, 1, 2, 3}};
    in.mOffsets = {0, 0, 0.1, 0.2, 0.1, 0.2, 0.1, 0.2};
    r = mdt::layer_sweep(in);
    EXPECT_EQ(r.mHexahedra.size(), 0u);
    EXPECT_EQ(r.mPyramids.size(), 4u);
    EXPECT_EQ(r.mWallTriangles.size(), 2u);
    EXPECT_EQ(r.mCapTriangles.size(), 2u);
    // Nothing collapsed: a hexahedron per layer, a right one.
    in.mOffsets = {0.1, 0.2, 0.1, 0.2, 0.1, 0.2, 0.1, 0.2};
    r = mdt::layer_sweep(in);
    ASSERT_EQ(r.mHexahedra.size(), 2u);
    EXPECT_NEAR(mdt::layer_cell_scaled_jacobian(r.mPoints.data(), r.mHexahedra[0], 8), 1.0, 1e-12);
}

// Two triangles folded back onto each other across their shared edge: no
// direction sees both from the edge's points, which stay on the surface;
// the rest grows, and every cell written is valid.
TEST(BoundaryLayer, APointNoDirectionSeesStaysPut) {
    mio::Mesh m;
    mio::NDArray p = mio::NDArray::Uninit(mio::DType::Float64, {4, 3});
    const double coords[12] = {0, 0, 0, 1, 0, 0, 0.5, 1, 0, 0.5, 1, 0.05};
    std::copy(coords, coords + 12, p.As<double>());
    m.AssignPoints(std::move(p));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {2, 3});
    const std::int64_t tris[6] = {0, 1, 2, 1, 0, 3};
    std::copy(tris, tris + 6, c.As<std::int64_t>());
    m.AddCellBlock("triangle", std::move(c));
    const auto r = mio::boundary_layer(m, layers(0.01, 2));
    EXPECT_EQ(r.mNumNotVisible, 2);
    EXPECT_GE(r.mNumCollapsed, 2);
    EXPECT_EQ(r.mNumWedges, 0);
    for (std::size_t b = 0; b < r.mMesh.NumCellBlocks(); ++b) {
        const std::string type(r.mMesh.Cells(b).Type());
        EXPECT_TRUE(type == "tetra" || type == "pyramid" || type == "triangle") << type;
    }
    if (r.mNumCells > 0) {
        EXPECT_GT(r.mMinScaledJacobian, 0.0);
    }
    EXPECT_FALSE(r.mWarnings.empty());
}

TEST(BoundaryLayer, RefusalsAreByName) {
    const mio::Mesh s = skin(brep_solids::box(), 0.5);
    EXPECT_THROW((void)mio::boundary_layer(s, layers(0.0, 3)), std::invalid_argument);
    EXPECT_THROW((void)mio::boundary_layer(s, layers(0.01, 0)), std::invalid_argument);
    EXPECT_THROW((void)mio::boundary_layer(s, layers(0.01, 3, 0.5)), std::invalid_argument);
    auto o = layers(0.01, 3);
    o.mCollisionFraction = 0.0;
    EXPECT_THROW((void)mio::boundary_layer(s, o), std::invalid_argument);
    // A tetrahedral mesh is not a surface.
    mio::Mesh tet;
    mio::NDArray p = mio::NDArray::Uninit(mio::DType::Float64, {4, 3});
    const double coords[12] = {0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::copy(coords, coords + 12, p.As<double>());
    tet.AssignPoints(std::move(p));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {1, 4});
    for (std::int64_t i = 0; i < 4; ++i)
        c.As<std::int64_t>()[i] = i;
    tet.AddCellBlock("tetra", std::move(c));
    EXPECT_THROW((void)mio::boundary_layer(tet, layers(0.01, 3)), std::invalid_argument);
}

namespace {

/// A surface of two triangle squares: the unit square at z = 0 facing +z,
/// and a small one, [0.3, 0.6]^2 at z = Z, facing it (-z).
mio::Mesh plate_and_lid(double Z) {
    mio::Mesh m;
    mio::NDArray p = mio::NDArray::Uninit(mio::DType::Float64, {8, 3});
    const double coords[24] = {0,   0,   0, 1,   0,   0, 1,   1,   0, 0,   1,   0,
                               0.3, 0.3, Z, 0.6, 0.3, Z, 0.6, 0.6, Z, 0.3, 0.6, Z};
    std::copy(coords, coords + 24, p.As<double>());
    m.AssignPoints(std::move(p));
    mio::NDArray c = mio::NDArray::Uninit(mio::DType::Int64, {4, 3});
    const std::int64_t tris[12] = {0, 1, 2, 0, 2, 3, 4, 6, 5, 4, 7, 6};
    std::copy(tris, tris + 12, c.As<std::int64_t>());
    m.AddCellBlock("triangle", std::move(c));
    return m;
}

/// The highest point of the layers grown from the first four points.
[[maybe_unused]] double top_of_plate(const mio::Mesh& rM) {
    const double* x = rM.Points().As<double>();
    double top = 0.0;
    for (std::size_t i = 0; i < rM.NumPoints(); ++i) {
        const double* p = x + 3 * i;
        const bool over_plate = p[2] < 0.49 && (p[0] < 0.29 || p[0] > 0.61 || p[1] < 0.29 ||
                                                p[1] > 0.61 || std::fabs(p[2]) < 1.0);
        if (over_plate && (std::fabs(p[0]) < 1e-12 || std::fabs(p[0] - 1.0) < 1e-12))
            top = std::max(top, p[2]);
    }
    return top;
}

}  // namespace

// Roadmap 6.9.1: the front test. The plate's corners' rays miss the small
// lid above it, so without the test the plate's layers (1.0 thick) pass
// through the lid at z = 0.5; with it, the plate's last layer crosses the
// lid's faces, its points give way until it no longer does, and the lid's
// own layers (cut short by their rays) do not meet the plate's.
TEST(BoundaryLayer, TheFrontTestStopsLayersTheRaysMiss) {
    const mio::Mesh s = plate_and_lid(0.5);
    auto o = layers(0.2, 5, 1.0);
    o.mSmoothIterations = 0;
    o.mFrontCheck = false;
    const auto off = mio::boundary_layer(s, o);
    o.mFrontCheck = true;
    const auto on = mio::boundary_layer(s, o);
    std::printf(
        "[6.9.1] plate under a lid: thickest %.3f without the front test, %.3f with "
        "(%lld crossings)\n",
        off.mMaxThickness, on.mMaxThickness, static_cast<long long>(on.mNumFrontCrossings));
    EXPECT_EQ(off.mNumFrontCrossings, 0);
    EXPECT_NEAR(off.mMaxThickness, 1.0, 1e-12);
    EXPECT_GT(on.mNumFrontCrossings, 0);
    EXPECT_LT(on.mMaxThickness, 0.5);
    EXPECT_GT(on.mMinScaledJacobian, 0.0);
    // Deterministic.
    EXPECT_EQ(digest(mio::boundary_layer(s, o).mMesh), digest(on.mMesh));
    // A lid far above: nothing crosses, and the mesh is the test off's.
    const mio::Mesh far = plate_and_lid(5.0);
    o.mFrontCheck = false;
    const std::uint64_t ref = digest(mio::boundary_layer(far, o).mMesh);
    o.mFrontCheck = true;
    const auto r = mio::boundary_layer(far, o);
    EXPECT_EQ(r.mNumFrontCrossings, 0);
    EXPECT_EQ(digest(r.mMesh), ref);
}

// Roadmap 6.9.1: fewer layers at a point (Garimella and Shephard 2000). The
// sweep alone: a point whose offsets stop growing after one level grows one
// layer, and its corner of the cells above is collapsed, a pyramid per
// layer above the first, every cell valid.
TEST(BoundaryLayer, ThePointThatStopsGrowingLeavesPyramidsAbove) {
    const std::vector<double> x = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0};
    mdt::LayerSweepInput in;
    in.pPoints = x.data();
    in.mNumPoints = 4;
    in.mFaces = {{0, 1, 2, -1}, {0, 2, 3, -1}};
    in.mLayers = 3;
    in.mDirections = {0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, 1};
    in.mOffsets = {0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.1, 0.2, 0.3, 0.1, 0.2, 0.3};
    const auto r = mdt::layer_sweep(in);
    EXPECT_EQ(r.mWedges.size(), 2u);    // the first layer
    EXPECT_EQ(r.mPyramids.size(), 4u);  // two per layer above
    for (const auto& r_c : r.mWedges)
        EXPECT_GT(mdt::layer_cell_scaled_jacobian(r.mPoints.data(), r_c, 6), 0.0);
    for (const auto& r_c : r.mPyramids)
        EXPECT_GT(mdt::layer_cell_scaled_jacobian(r.mPoints.data(), r_c, 5), 0.0);
    // The cap at point 0 is its first level's copy.
    EXPECT_EQ(r.mCapTriangles.size(), 2u);
    // With collapse = layers the plate under the lid keeps its first layers
    // whole and drops its top ones, where halving thins every layer.
    const mio::Mesh s = plate_and_lid(0.5);
    auto o = layers(0.2, 5, 1.0);
    o.mSmoothIterations = 0;
    const auto halved = mio::boundary_layer(s, o);
    o.mCollapse = mio::BoundaryLayerCollapse::Layers;
    const auto fewer = mio::boundary_layer(s, o);
    std::printf(
        "[6.9.1] plate under a lid: %lld points with fewer layers, thickest %.3f, "
        "%lld pyramids and %lld tetrahedra\n",
        static_cast<long long>(fewer.mNumFewerLayers), fewer.mMaxThickness,
        static_cast<long long>(fewer.mNumPyramids), static_cast<long long>(fewer.mNumTetrahedra));
    EXPECT_GT(fewer.mNumFewerLayers, 0);
    EXPECT_LT(fewer.mMaxThickness, 0.5);
    EXPECT_GT(fewer.mMinScaledJacobian, 0.0);
    // Its layers that are kept are 0.2 thick, a multiple of the first.
    EXPECT_NEAR(std::fmod(fewer.mMaxThickness + 1e-12, 0.2), 0.0, 1e-9);
    EXPECT_NE(digest(fewer.mMesh), digest(halved.mMesh));
    o.mCollapse = static_cast<mio::BoundaryLayerCollapse>(9);
    EXPECT_THROW((void)mio::boundary_layer(s, o), std::invalid_argument);
}

// Roadmap 6.9.1: smoothed normals. On the cube's coarse skin the most
// normal normals turn by 45 degrees from a face's middle to its edge;
// smoothing turns them less from point to point, every cell stays valid,
// and with no pass the mesh is the plain one.
TEST(BoundaryLayer, SmoothedNormalsTurnLessFromPointToPoint) {
    const mio::Mesh s = skin(brep_solids::box(), 0.25);
    auto o = layers(0.02, 3);
    const auto plain = mio::boundary_layer(s, o);
    o.mNormalSmoothIterations = 10;
    const auto smooth = mio::boundary_layer(s, o);
    EXPECT_GT(smooth.mMinScaledJacobian, 0.0);
    EXPECT_NE(digest(smooth.mMesh), digest(plain.mMesh));
    o.mNormalSmoothIterations = 0;
    EXPECT_EQ(digest(mio::boundary_layer(s, o).mMesh), digest(plain.mMesh));
    o.mNormalSmoothIterations = -1;
    EXPECT_THROW((void)mio::boundary_layer(s, o), std::invalid_argument);
}

namespace {

mio::Mesh curved_skin(const mio::BrepInfo& rB, double H, mio::MeshCadQuads Q) {
    mio::MeshCadSurfaceOptions o;
    o.mTargetSize = H;
    mio::MeshCadSurfaceExtras ex;
    ex.mQuads = Q;
    o.mOrder = 2;
    return mio::mesh_cad_surface(rB, o, mio::MeshCadSizeSources{}, ex).mMesh;
}

/// The volume of a mesh's curved solids: the mean of each one's Jacobian
/// coefficients over its reference cell.
double curved_volume(const mio::Mesh& rM) {
    double v = 0.0;
    const double* x = rM.Points().As<double>();
    for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b) {
        const auto cells = rM.Cells(b);
        const std::size_t n = cells.NodesPerCell();
        const auto* e = mdt::bernstein_element(mio::cell_type_from_name(cells.Type()), n);
        if (e == nullptr || e->mDim != 3)
            continue;
        const double ref = e->mNumCorners == 4 ? 1.0 / 6.0 : (e->mNumCorners == 6 ? 0.5 : 1.0);
        std::vector<double> coeff(e->mNumCoefficients);
        std::vector<mdt::Vec3> p(n);
        mdt::BernsteinScratch scratch;
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            for (std::size_t i = 0; i < n; ++i) {
                const auto id = mio::detail::read_int(cells.Conn(), n * c + i);
                p[i] = {x[3 * id], x[3 * id + 1], x[3 * id + 2]};
            }
            mdt::bernstein_coefficients(*e, p.data(), {0, 0, 1}, coeff.data(), scratch);
            double sum = 0.0;
            for (const double k : coeff)
                sum += k;
            v += ref * sum / static_cast<double>(coeff.size());
        }
    }
    return v;
}

}  // namespace

// From a quadratic sphere (16.1.3), wedge15 and hexahedron27: every cell
// proved valid, the wall the surface's own nodes, neighbours sharing theirs,
// and the shell's volume to the stretch the corners' flat faces give.
TEST(BoundaryLayer, QuadraticSkinsGrowQuadraticCells) {
    const auto sphere = brep_solids::sphere();
    const double r = 1.0;
    for (const auto quads : {mio::MeshCadQuads::None, mio::MeshCadQuads::All}) {
        const mio::Mesh s = curved_skin(sphere, 0.5, quads);
        const auto o = layers(0.03, 3);
        const auto got = mio::boundary_layer(s, o);
        const bool tri = quads == mio::MeshCadQuads::None;
        EXPECT_EQ(std::string(got.mMesh.Cells(0).Type()), tri ? "wedge15" : "hexahedron27");
        EXPECT_GT(got.mMinScaledJacobian, 0.0);
        EXPECT_TRUE(got.mCapClosed);
        EXPECT_TRUE(got.mWarnings.empty());
        const auto check = mio::check_curved_jacobian(got.mMesh);
        EXPECT_EQ(check.mNumValid, check.mNumChecked);
        EXPECT_EQ(check.mNumSkipped, 0);
        const double* a = s.Points().As<double>();
        const double* b = got.mMesh.Points().As<double>();
        EXPECT_TRUE(std::equal(a, a + 3 * s.NumPoints(), b));
        const double t = 0.03 * (1 + 1.2 + 1.44);
        const double want = 4.0 / 3.0 * kPi * (std::pow(r + t, 3) - std::pow(r, 3));
        EXPECT_NEAR(curved_volume(got.mMesh), want, 0.03 * want);
        const auto conform = mio::check_conformity(got.mMesh);
        EXPECT_EQ(conform.mNumNonManifoldFacets, 0);
    }
}

// quad8 gives hexahedron20; a wall bent more than its thin layers follow in a
// straight line is mended by moving the nodes off it.
TEST(BoundaryLayer, AQuad8PatchGrowsHexahedron20) {
    mio::Mesh s;
    const double bump = 0.15;
    const std::vector<double> x = {0,   0, 0,    1, 0,   0,    1,   1, 0,    0, 1,   0,
                                   0.5, 0, bump, 1, 0.5, bump, 0.5, 1, bump, 0, 0.5, bump};
    mio::NDArray pts = mio::NDArray::Uninit(mio::DType::Float64, {8, 3});
    std::copy(x.begin(), x.end(), pts.As<double>());
    mio::NDArray conn = mio::NDArray::Uninit(mio::DType::Int64, {1, 8});
    for (std::int64_t i = 0; i < 8; ++i)
        conn.As<std::int64_t>()[i] = i;
    s.AssignPoints(std::move(pts));
    s.AddCellBlock("quad8", std::move(conn));
    const auto r = mio::boundary_layer(s, layers(0.1, 2));
    ASSERT_EQ(std::string(r.mMesh.Cells(0).Type()), "hexahedron20");
    EXPECT_EQ(r.mNumHexahedra, 2);
    EXPECT_GT(r.mMinScaledJacobian, 0.0);
    // Two layers over eight nodes, and four middles between the levels each.
    EXPECT_EQ(r.mMesh.NumPoints(), 8U + 2U * 8U + 2U * 4U);
    EXPECT_FALSE(r.mMesh.HasPointData("boundary_layer:origin"));
    mio::Mesh mixed;
    mixed.AssignPoints(mio::detail::data_owned_copy(s.Points()));
    mixed.AddCellBlock("quad8", mio::detail::data_owned_copy(s.Cells(0).Conn()));
    mio::NDArray tri = mio::NDArray::Uninit(mio::DType::Int64, {1, 3});
    tri.As<std::int64_t>()[0] = 0;
    tri.As<std::int64_t>()[1] = 1;
    tri.As<std::int64_t>()[2] = 2;
    mixed.AddCellBlock("triangle", std::move(tri));
    EXPECT_THROW((void)mio::boundary_layer(mixed, layers(0.1, 2)), std::invalid_argument);
}
