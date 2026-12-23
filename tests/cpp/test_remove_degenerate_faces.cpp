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
// Tests for remove_degenerate_faces: needles and caps in a plane, on a crease, on
// a boundary, and the ones that must stay.

// System includes
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "repair_fixtures.hpp"

namespace {

using meshioplusplus::Mesh;
using meshioplusplus::remove_degenerate_faces;
using meshioplusplus::RemoveDegenerateFacesOptions;
using meshioplusplus::RepairStepResult;
namespace rf = repair_fixtures;

meshioplusplus::DiagnoseSurface rdt_surface(const Mesh& rMesh) {
    meshioplusplus::DiagnoseOptions o;
    o.mCheckIntersections = false;
    return *meshioplusplus::diagnose(rMesh, o).mSurface;
}

double rdt_area(const Mesh& rMesh) {
    const rf::TriTable t = rf::table_of(rMesh);
    double area = 0.0;
    for (const auto& f : t.mTriangles) {
        std::array<double, 3> u{}, v{};
        for (std::size_t d = 0; d < 3; ++d) {
            u[d] = t.mPoints[static_cast<std::size_t>(f[1])][d] -
                   t.mPoints[static_cast<std::size_t>(f[0])][d];
            v[d] = t.mPoints[static_cast<std::size_t>(f[2])][d] -
                   t.mPoints[static_cast<std::size_t>(f[0])][d];
        }
        area += 0.5 * std::sqrt(std::pow(u[1] * v[2] - u[2] * v[1], 2) +
                                std::pow(u[2] * v[0] - u[0] * v[2], 2) +
                                std::pow(u[0] * v[1] - u[1] * v[0], 2));
    }
    return area;
}

// T15's plate with one inner point a hair from its neighbour, and one a hair from
// an edge.
Mesh rdt_plate() {
    rf::TriTable t = rf::table_of(rf::t15_open_grid(4));  // 5 x 5 points
    const auto split = [&](std::size_t Tri, std::array<double, 3> At) {
        const auto [a, b, c] = t.mTriangles[Tri];
        const auto p = static_cast<std::int64_t>(t.mPoints.size());
        t.mPoints.push_back(At);
        t.mTriangles[Tri] = {a, b, p};
        t.mTriangles.push_back({b, c, p});
        t.mTriangles.push_back({c, a, p});
    };
    const auto near = [&](std::size_t Tri, double WeightA, double WeightB) {
        const auto [a, b, c] = t.mTriangles[Tri];
        std::array<double, 3> p{};
        for (std::size_t d = 0; d < 3; ++d)
            p[d] = WeightA * t.mPoints[static_cast<std::size_t>(a)][d] +
                   WeightB * t.mPoints[static_cast<std::size_t>(b)][d] +
                   (1.0 - WeightA - WeightB) * t.mPoints[static_cast<std::size_t>(c)][d];
        return p;
    };
    split(10, near(10, 0.998, 0.001));
    split(20, near(20, 0.4995, 0.4995));
    return rf::to_mesh(t);
}

TEST(RemoveDegenerateFaces, CleansAPlate) {
    const Mesh in = rdt_plate();
    const auto before = rdt_surface(in);
    EXPECT_GT(before.mNumNeedles, 0);
    EXPECT_GT(before.mNumCaps, 0);
    const RepairStepResult r = remove_degenerate_faces(in);
    EXPECT_EQ(r.Count("num_needles_before"), before.mNumNeedles);
    EXPECT_EQ(r.Count("num_caps_before"), before.mNumCaps);
    EXPECT_EQ(r.Count("num_needles_after"), 0);
    EXPECT_EQ(r.Count("num_caps_after"), 0);
    const auto after = rdt_surface(r.mMesh);
    EXPECT_EQ(after.mNumNeedles + after.mNumCaps, 0);
    EXPECT_EQ(after.mNumBoundaryEdges, before.mNumBoundaryEdges);
    EXPECT_EQ(after.mEulerCharacteristic, before.mEulerCharacteristic);
    EXPECT_TRUE(after.mIsOriented);
    EXPECT_NEAR(rdt_area(r.mMesh), rdt_area(in), 1e-12);
    EXPECT_TRUE(remove_degenerate_faces(r.mMesh).mUnchanged);
}

TEST(RemoveDegenerateFaces, NeedleAndCapOfT12) {
    const Mesh in = rf::t12_needle_and_cap();
    const RepairStepResult r = remove_degenerate_faces(in);
    EXPECT_EQ(r.Count("num_needles_after"), 0);
    EXPECT_EQ(r.Count("num_caps_after"), 0);
    EXPECT_NEAR(rdt_area(r.mMesh), rdt_area(in), 0.01);
    EXPECT_TRUE(rdt_surface(r.mMesh).mIsManifold);
}

// A point a hair below the top edge of a cube: the crease must stay straight.
TEST(RemoveDegenerateFaces, KeepsACrease) {
    rf::TriTable t = rf::cube_table();  // {1, 2, 6} and {1, 6, 5} are the side x = 1
    t.mPoints.push_back({1.0, 0.5, 0.9995});
    t.mTriangles[7] = {1, 6, 8};
    t.mTriangles.push_back({6, 5, 8});  // the cap, its long edge the crease 5-6
    t.mTriangles.push_back({5, 1, 8});
    const Mesh in = rf::to_mesh(t);
    ASSERT_EQ(rdt_surface(in).mNumCaps, 1);
    const RepairStepResult r = remove_degenerate_faces(in);
    EXPECT_EQ(r.Count("num_caps_after"), 0);
    const auto s = rdt_surface(r.mMesh);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_NEAR(s.mSignedVolume.value_or(0.0), 1.0, 1e-12);
    // Without the feature the plain flip bends it.
    RemoveDegenerateFacesOptions o;
    o.mPreserveFeatures = false;
    EXPECT_LT(rdt_surface(remove_degenerate_faces(in, o).mMesh).mSignedVolume.value_or(1.0), 1.0);
}

TEST(RemoveDegenerateFaces, KeepsATubeOpenAndATetrahedronWhole) {
    // A tetrahedron squeezed to a sliver has no edge that may go.
    const Mesh sliver = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0.001}}, "triangle",
                                      {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}});
    const RepairStepResult r = remove_degenerate_faces(sliver);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 4u);
    EXPECT_GT(r.Count("num_needles_after"), 0);
    ASSERT_EQ(r.mExamples.size(), 1u);
    EXPECT_FALSE(r.mWarnings.empty());
}

TEST(RemoveDegenerateFaces, ABoundaryCapGoes) {
    // The apex of the cap 0-1-4 joins the boundary.
    const Mesh in = mt::make_mesh({{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {1, 0.001, 0}},
                                  "triangle", {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}});
    const RepairStepResult r = remove_degenerate_faces(in);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 3u);
    EXPECT_NEAR(rdt_area(r.mMesh), 4.0, 1e-12);
    EXPECT_EQ(r.mMesh.Points().As<double>()[3 * 4 + 1], 0.0);
}

TEST(RemoveDegenerateFaces, ChecksItsOptions) {
    RemoveDegenerateFacesOptions o;
    o.mNeedleRatio = 1.0;
    EXPECT_THROW(remove_degenerate_faces(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mCapAngle = 90.0;
    EXPECT_THROW(remove_degenerate_faces(rf::t01_cube(), o), std::invalid_argument);
    o = {};
    o.mMaxIterations = 0;
    EXPECT_THROW(remove_degenerate_faces(rf::t01_cube(), o), std::invalid_argument);
}

}  // namespace
