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

// diagnose: every fixture's report against counts worked out by hand, the shared
// topology and nesting helpers under it, and that the report depends neither on
// the thread count nor on the mesh backend.

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/repair.hpp"

#include "../../src/cpp/src/detail/component_nesting.hpp"
#include "../../src/cpp/src/detail/surface_topology.hpp"
#include "golden_fixtures.hpp"
#include "repair_fixtures.hpp"
#include "thread_sweep.hpp"

using meshioplusplus::diagnose;
using meshioplusplus::diagnose_failures;
using meshioplusplus::diagnose_report_json;
using meshioplusplus::DiagnoseOptions;
using meshioplusplus::DiagnoseReport;
using meshioplusplus::DiagnoseSurface;
using meshioplusplus::DiagnoseVerdict;
using meshioplusplus::DiagnoseVolume;
using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using namespace repair_fixtures;

namespace {

using Ids = std::vector<std::int64_t>;

const Ids& listed(const DiagnoseReport& rReport, const std::string& rName) {
    for (const auto& r_list : rReport.mExamples)
        if (r_list.mName == rName)
            return r_list.mIds;
    ADD_FAILURE() << "no list named " << rName;
    static const Ids none;
    return none;
}

void expect_shape(const DiagnoseSurface& rS, std::int64_t Points, std::int64_t Cells,
                  std::int64_t Edges, std::int64_t Components, std::int64_t Euler) {
    EXPECT_EQ(rS.mNumPoints, Points);
    EXPECT_EQ(rS.mNumCells, Cells);
    EXPECT_EQ(rS.mNumEdges, Edges);
    EXPECT_EQ(rS.mNumComponents, Components);
    EXPECT_EQ(rS.mEulerCharacteristic, Euler);
}

}  // namespace

TEST(Diagnose, T01CubeIsClean) {
    const DiagnoseReport r = diagnose(t01_cube());
    ASSERT_TRUE(r.mSurface.has_value());
    EXPECT_FALSE(r.mVolume.has_value());
    const DiagnoseSurface& s = *r.mSurface;
    expect_shape(s, 8, 12, 18, 1, 2);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_TRUE(s.mIsOriented);
    EXPECT_TRUE(s.mIsWatertight);
    ASSERT_TRUE(s.mGenus.has_value());
    EXPECT_EQ(*s.mGenus, 0);
    ASSERT_TRUE(s.mSignedVolume.has_value());
    EXPECT_DOUBLE_EQ(*s.mSignedVolume, 1.0);
    EXPECT_EQ(s.mNumSelfIntersectingPairs, 0);
    EXPECT_EQ(s.mComponentSizes, Ids{12});
    EXPECT_TRUE(s.mBoundaryLoopLengths.empty());
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);
    EXPECT_TRUE(r.mSkipped.empty());
    EXPECT_TRUE(r.mWarnings.empty());
    ASSERT_TRUE(r.mQuality.has_value());
    EXPECT_EQ(r.mQuality->mNumCells, 12);
    EXPECT_TRUE(r.mQuality->mCellArrays.empty());
    for (const auto& r_list : r.mExamples)
        EXPECT_TRUE(r_list.mIds.empty()) << r_list.mName;
}

TEST(Diagnose, T02SoupIsReportedAsStored) {
    const DiagnoseReport r = diagnose(t02_cube_soup());
    const DiagnoseSurface& s = *r.mSurface;
    expect_shape(s, 36, 12, 36, 12, 12);
    EXPECT_EQ(s.mNumDuplicatePoints, 28);
    EXPECT_EQ(s.mNumBoundaryEdges, 36);
    EXPECT_EQ(s.mNumBoundaryLoops, 12);
    EXPECT_EQ(s.mBoundaryLoopLengths, Ids(12, 3));
    EXPECT_EQ(s.mNumSelfIntersectingPairs, 0);
    EXPECT_EQ(s.mNumTJunctions, 0);
    EXPECT_FALSE(s.mSignedVolume.has_value());
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T03ToleranceDecidesWhatCoincides) {
    const Mesh mesh = t03_jittered_soup();
    DiagnoseOptions options;
    options.mCheckIntersections = false;
    EXPECT_EQ(diagnose(mesh, options).mSurface->mNumDuplicatePoints, 28);
    options.mTolerance = 1e-12;
    EXPECT_EQ(diagnose(mesh, options).mSurface->mNumDuplicatePoints, 0);
    options.mRelative = false;
    options.mTolerance = 1e-9;
    EXPECT_EQ(diagnose(mesh, options).mSurface->mNumDuplicatePoints, 28);
    // At zero, and far below the coordinates' spacing, only equal points coincide.
    for (const double tolerance : {0.0, 1e-300}) {
        options.mTolerance = tolerance;
        EXPECT_EQ(diagnose(mesh, options).mSurface->mNumDuplicatePoints, 0);
        EXPECT_EQ(diagnose(t02_cube_soup(), options).mSurface->mNumDuplicatePoints, 28);
    }
}

TEST(Diagnose, T04OpenBoxHasOneLoop) {
    const DiagnoseReport r = diagnose(t04_open_box());
    const DiagnoseSurface& s = *r.mSurface;
    expect_shape(s, 8, 10, 17, 1, 1);
    EXPECT_EQ(s.mNumBoundaryEdges, 4);
    EXPECT_EQ(s.mNumBoundaryLoops, 1);
    EXPECT_EQ(s.mBoundaryLoopLengths, Ids{4});
    EXPECT_FALSE(s.mIsWatertight);
    EXPECT_FALSE(s.mGenus.has_value());
    EXPECT_FALSE(s.mSignedVolume.has_value());
    EXPECT_EQ(listed(r, "boundary_edges"), (Ids{4, 5, 4, 7, 5, 6, 6, 7}));
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T05CutSphereHasOneLongLoop) {
    const DiagnoseReport r = diagnose(t05_cut_sphere());
    const DiagnoseSurface& s = *r.mSurface;
    EXPECT_EQ(s.mNumBoundaryLoops, 1);
    EXPECT_GE(s.mNumBoundaryEdges, 24);
    EXPECT_LE(s.mNumBoundaryEdges, 40);
    EXPECT_EQ(s.mBoundaryLoopLengths, Ids{s.mNumBoundaryEdges});
    EXPECT_EQ(s.mEulerCharacteristic, 1);
    EXPECT_GT(s.mNumUnreferencedPoints, 0);  // the cap's own points stay behind
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T06FlippedTriangle) {
    const DiagnoseReport r = diagnose(t06_flipped_triangle());
    const DiagnoseSurface& s = *r.mSurface;
    EXPECT_EQ(s.mNumInconsistentEdges, 3);
    EXPECT_TRUE(s.mIsManifold);
    EXPECT_FALSE(s.mIsOriented);
    EXPECT_FALSE(s.mIsWatertight);
    EXPECT_EQ(s.mNumUnorientableComponents, 0);
    EXPECT_EQ(s.mGenus, 0);
    EXPECT_FALSE(s.mSignedVolume.has_value());
    EXPECT_EQ(s.mNumInsideOutComponents, 0);
    EXPECT_EQ(listed(r, "inconsistent_edges"), (Ids{0, 1, 0, 2, 1, 2}));
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T07InsideOutCube) {
    const DiagnoseReport r = diagnose(t07_inside_out_cube());
    const DiagnoseSurface& s = *r.mSurface;
    EXPECT_DOUBLE_EQ(*s.mSignedVolume, -1.0);
    EXPECT_EQ(s.mNumInsideOutComponents, 1);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_EQ(listed(r, "inside_out_components"), Ids{0});
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T08NestingDecidesWhichWayIsOut) {
    const DiagnoseReport wrong = diagnose(t08_nested_spheres(false));
    EXPECT_EQ(wrong.mSurface->mNumComponents, 2);
    EXPECT_EQ(wrong.mSurface->mNumInsideOutComponents, 1);
    EXPECT_EQ(listed(wrong, "inside_out_components"), Ids{1280});
    EXPECT_EQ(wrong.mVerdict, DiagnoseVerdict::Repairable);

    const DiagnoseReport right = diagnose(t08_nested_spheres(true));
    EXPECT_EQ(right.mSurface->mNumInsideOutComponents, 0);
    EXPECT_EQ(right.mSurface->mGenus, 0);
    EXPECT_EQ(right.mVerdict, DiagnoseVerdict::Clean);
    const double exact = 4.0 / 3.0 * std::acos(-1.0) * (8.0 - 1.0);
    EXPECT_NEAR(*right.mSurface->mSignedVolume, exact, 0.02 * exact);
}

TEST(Diagnose, T09TouchingCubes) {
    const DiagnoseReport r = diagnose(t09_touching_cubes());
    const DiagnoseSurface& s = *r.mSurface;
    expect_shape(s, 15, 24, 36, 2, 3);
    EXPECT_EQ(s.mNumNonManifoldEdges, 0);
    EXPECT_EQ(s.mNumNonManifoldVertices, 1);
    EXPECT_EQ(listed(r, "non_manifold_vertices"), Ids{6});
    EXPECT_FALSE(s.mIsManifold);
    EXPECT_FALSE(s.mGenus.has_value());
    EXPECT_DOUBLE_EQ(*s.mSignedVolume, 2.0);
    EXPECT_EQ(s.mNumInsideOutComponents, 0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);

    // Parting the cubes leaves two points in one place, which is no defect.
    const DiagnoseReport parted = diagnose(meshioplusplus::repair(t09_touching_cubes()).mMesh);
    EXPECT_EQ(parted.mSurface->mNumDuplicatePoints, 1);
    EXPECT_EQ(parted.mSurface->mNumNonManifoldVertices, 0);
    EXPECT_EQ(parted.mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, T10NonManifoldEdges) {
    const DiagnoseReport fin = diagnose(t10_fin());
    expect_shape(*fin.mSurface, 5, 3, 7, 3, 1);
    EXPECT_EQ(fin.mSurface->mNumNonManifoldEdges, 1);
    EXPECT_EQ(fin.mSurface->mNumNonManifoldVertices, 2);
    EXPECT_EQ(fin.mSurface->mNumBoundaryEdges, 6);
    EXPECT_EQ(fin.mSurface->mBoundaryLoopLengths, (Ids{2, 2, 2}));
    EXPECT_EQ(listed(fin, "non_manifold_edges"), (Ids{0, 1}));
    EXPECT_EQ(fin.mVerdict, DiagnoseVerdict::Repairable);

    const DiagnoseReport tets = diagnose(t10_tetrahedra_on_an_edge());
    expect_shape(*tets.mSurface, 6, 8, 11, 2, 3);
    EXPECT_EQ(tets.mSurface->mNumNonManifoldEdges, 1);
    EXPECT_EQ(tets.mSurface->mNumNonManifoldVertices, 2);
    EXPECT_EQ(tets.mSurface->mNumBoundaryEdges, 0);
    EXPECT_FALSE(tets.mSurface->mIsWatertight);
    EXPECT_FALSE(tets.mSurface->mSignedVolume.has_value());
    EXPECT_EQ(tets.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T11TJunction) {
    const DiagnoseReport r = diagnose(t11_t_junction());
    EXPECT_EQ(r.mSurface->mNumTJunctions, 1);
    EXPECT_EQ(listed(r, "t_junctions"), Ids{3});
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
    // The same junction seen through an absolute tolerance.
    DiagnoseOptions options;
    options.mTolerance = 1e-6;
    options.mRelative = false;
    EXPECT_EQ(diagnose(t11_t_junction(), options).mSurface->mNumTJunctions, 1);
}

TEST(Diagnose, T12NeedleAndCap) {
    const DiagnoseReport r = diagnose(t12_needle_and_cap());
    EXPECT_EQ(r.mSurface->mNumCaps, 1);
    EXPECT_EQ(r.mSurface->mNumNeedles, 1);
    EXPECT_EQ(r.mSurface->mNumZeroAreaCells, 0);
    EXPECT_EQ(listed(r, "caps"), Ids{0});
    EXPECT_EQ(listed(r, "needles"), Ids{4});
    // Neither is a defect: the open border alone makes the patch repairable.
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
    DiagnoseOptions options;
    options.mNeedleRatio = 0.0;
    options.mCapAngle = 180.0;
    const DiagnoseReport lax = diagnose(t12_needle_and_cap(), options);
    EXPECT_EQ(lax.mSurface->mNumCaps, 0);
    EXPECT_EQ(lax.mSurface->mNumNeedles, 0);
    // A tolerance above the cap's height makes it a cell of no area.
    options.mTolerance = 0.002;
    options.mRelative = false;
    EXPECT_EQ(diagnose(t12_needle_and_cap(), options).mSurface->mNumZeroAreaCells, 1);
}

TEST(Diagnose, T13OverlappingCubes) {
    const DiagnoseReport r = diagnose(t13_overlapping_cubes());
    const DiagnoseSurface& s = *r.mSurface;
    EXPECT_GT(*s.mNumSelfIntersectingPairs, 0);
    EXPECT_FALSE(listed(r, "self_intersecting_pairs").empty());
    EXPECT_EQ(s.mNumComponents, 2);
    EXPECT_TRUE(s.mIsWatertight);
    EXPECT_EQ(s.mNumInsideOutComponents, 0);  // overlapping, not nested
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);

    DiagnoseOptions options;
    options.mCheckIntersections = false;
    const DiagnoseReport blind = diagnose(t13_overlapping_cubes(), options);
    EXPECT_FALSE(blind.mSurface->mNumSelfIntersectingPairs.has_value());
    ASSERT_EQ(blind.mSkipped.size(), 1u);
    EXPECT_EQ(blind.mSkipped[0].mWhat, "self_intersections");
    EXPECT_EQ(blind.mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, T14TorusHasGenusOne) {
    const DiagnoseReport r = diagnose(t14_torus());
    EXPECT_EQ(r.mSurface->mEulerCharacteristic, 0);
    EXPECT_EQ(r.mSurface->mGenus, 1);
    EXPECT_GT(*r.mSurface->mSignedVolume, 0.0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, T15OpenGrid) {
    const DiagnoseReport r = diagnose(t15_open_grid(4));
    expect_shape(*r.mSurface, 25, 32, 56, 1, 1);
    EXPECT_EQ(r.mSurface->mBoundaryLoopLengths, Ids{16});
    EXPECT_FALSE(r.mSurface->mGenus.has_value());
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, T16MirroredSolids) {
    for (const char* type : {"tetra", "tetra10", "pyramid", "wedge", "hexahedron"}) {
        SCOPED_TRACE(type);
        const DiagnoseReport good = diagnose(t16_solid(type, false));
        EXPECT_FALSE(good.mSurface.has_value());
        ASSERT_TRUE(good.mVolume.has_value());
        EXPECT_EQ(good.mVerdict, DiagnoseVerdict::Clean);
        ASSERT_EQ(good.mVolume->mMinScaledJacobian.size(), 1u);
        const double least = *good.mVolume->mMinScaledJacobian[0].second;
        EXPECT_GT(least, 0.0);

        const DiagnoseReport bad = diagnose(t16_solid(type, true));
        ASSERT_EQ(bad.mVolume->mNumInvertedCells.size(), 1u);
        EXPECT_EQ(bad.mVolume->mNumInvertedCells[0].first, type);
        EXPECT_EQ(bad.mVolume->mNumInvertedCells[0].second, 1);
        EXPECT_EQ(bad.mVolume->mNumTangledCells, 0);
        EXPECT_LT(*bad.mVolume->mMinScaledJacobian[0].second, 0.0);
        EXPECT_EQ(listed(bad, "inverted_cells"), Ids{0});
        EXPECT_EQ(bad.mVerdict, DiagnoseVerdict::Repairable);
        // compute_quality measures the same corners.
        for (const auto& [name, summary] : good.mQuality->mMetrics)
            if (name == "quality:scaled_jacobian") {
                EXPECT_NEAR(summary.mMin, least, 1e-14);
            }
    }
}

TEST(Diagnose, T17TangledHexahedron) {
    const DiagnoseReport r = diagnose(t17_tangled_hexahedron());
    EXPECT_EQ(r.mVolume->mNumTangledCells, 1);
    EXPECT_LT(*r.mVolume->mMinScaledJacobian[0].second, 0.0);
    EXPECT_EQ(listed(r, "tangled_cells"), Ids{0});
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Defective);
}

TEST(Diagnose, T18MixedMeshGetsBothSections) {
    const DiagnoseReport r = diagnose(t18_mixed());
    ASSERT_TRUE(r.mSurface.has_value());
    ASSERT_TRUE(r.mVolume.has_value());
    EXPECT_EQ(r.mSurface->mNumCells, 12);
    EXPECT_EQ(r.mSurface->mNumPoints, 9);
    EXPECT_EQ(r.mSurface->mNumUnreferencedPoints, 0);  // the tetrahedra use the centre
    EXPECT_TRUE(r.mSurface->mIsWatertight);
    EXPECT_EQ(r.mVolume->mNumCells, 12);
    EXPECT_EQ(r.mVolume->mNumNonConformingFaces, 0);
    EXPECT_EQ(r.mVolume->mNumHangingNodes, 0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, CellIdsAreGlobal) {
    // A line block first: the surface's cells start at 1.
    Mesh mesh;
    mesh.AssignPoints(points_array(cube_table().mPoints));
    mesh.AddCellBlock("line", mt::conn_from({{0, 6}}));
    mesh.AddCellBlock("triangle", mt::conn_from({{0, 1, 1}, {0, 2, 1}, {1, 0, 2}}));
    const DiagnoseReport r = diagnose(mesh);
    EXPECT_EQ(r.mSurface->mNumDegenerateCells, 1);
    EXPECT_EQ(listed(r, "degenerate_cells"), Ids{1});
    EXPECT_EQ(r.mSurface->mNumDuplicateCells, 1);
    EXPECT_EQ(listed(r, "duplicate_cells"), Ids{3});
    EXPECT_EQ(listed(r, "unreferenced_points"), (Ids{3, 4, 5, 7}));
}

TEST(Diagnose, ADuplicateCellIsMendableAndNoIntersection) {
    TriTable t = cube_table();
    t.mTriangles.push_back(t.mTriangles[5]);
    const DiagnoseReport r = diagnose(to_mesh(t));
    EXPECT_EQ(r.mSurface->mNumDuplicateCells, 1);
    EXPECT_EQ(r.mSurface->mNumNonManifoldEdges, 3);  // as stored
    EXPECT_EQ(r.mSurface->mNumSelfIntersectingPairs, 0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);  // clean drops the copy
}

TEST(Diagnose, QuadsAndPolygonsStayWhole) {
    Mesh mesh;
    mesh.AssignPoints(points_array(cube_table().mPoints));
    mesh.AddCellBlock("quad", mt::conn_from({{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}}));
    mesh.AddPolygonBlock("polygon", {{1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}});
    const DiagnoseReport r = diagnose(mesh);
    expect_shape(*r.mSurface, 8, 6, 12, 1, 2);
    EXPECT_TRUE(r.mSurface->mIsWatertight);
    EXPECT_DOUBLE_EQ(*r.mSurface->mSignedVolume, 1.0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, ACollapsedQuadIsItsTriangle) {
    // Two triangles of a tetrahedron stored as quads with a repeated corner.
    Mesh mesh;
    mesh.AssignPoints(points_array({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}));
    mesh.AddCellBlock("quad", mt::conn_from({{0, 2, 1, 1}, {0, 0, 1, 3}}));
    mesh.AddCellBlock("triangle", mt::conn_from({{1, 2, 3}, {2, 0, 3}}));
    const DiagnoseReport r = diagnose(mesh);
    EXPECT_EQ(r.mSurface->mNumDegenerateCells, 2);
    EXPECT_TRUE(r.mSurface->mIsWatertight);
    EXPECT_NEAR(*r.mSurface->mSignedVolume, 1.0 / 6.0, 1e-15);
}

TEST(Diagnose, MoebiusStripIsUnorientable) {
    // Six squares round with a half twist: nodes 2 i (low) and 2 i + 1 (high).
    TriTable t;
    const int n = 6;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < 2; ++j) {
            const double u = 2.0 * std::acos(-1.0) * i / n, w = j == 0 ? -0.3 : 0.3;
            const double r = 1.0 + w * std::cos(u / 2.0);
            t.mPoints.push_back({r * std::cos(u), r * std::sin(u), w * std::sin(u / 2.0)});
        }
    for (std::int64_t i = 0; i < n; ++i) {
        const std::int64_t a = 2 * i, b = 2 * i + 1;
        const std::int64_t c = i + 1 < n ? 2 * i + 3 : 0, d = i + 1 < n ? 2 * i + 2 : 1;
        t.mTriangles.push_back({a, d, c});
        t.mTriangles.push_back({a, c, b});
    }
    const DiagnoseReport r = diagnose(to_mesh(t));
    EXPECT_EQ(r.mSurface->mNumUnorientableComponents, 1);
    EXPECT_EQ(r.mSurface->mNumBoundaryLoops, 1);
    EXPECT_EQ(r.mSurface->mEulerCharacteristic, 0);
    EXPECT_TRUE(r.mSurface->mIsManifold);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Defective);
}

TEST(Diagnose, NestingCountsParityThroughManyLevels) {
    // Four shells one in another, each facing the way its depth asks for, beside a
    // fifth: nothing to report. Turning any one of them is reported as that one.
    const auto shells = [](int Wrong) {
        TriTable t;
        const std::array<double, 4> radii = {4.0, 3.0, 2.0, 1.0};
        for (int i = 0; i < 5; ++i) {
            TriTable shell = table_of(mt::icosphere(1, i < 4 ? radii[i] : 0.5));
            if ((i < 4 && i % 2 == 1) != (i == Wrong))
                shell.Reverse();
            t.Append(shell,
                     i < 4 ? std::array<double, 3>{0, 0, 0} : std::array<double, 3>{10, 0, 0});
        }
        return to_mesh(t);
    };
    EXPECT_EQ(diagnose(shells(-1)).mVerdict, DiagnoseVerdict::Clean);
    for (int wrong = 0; wrong < 5; ++wrong) {
        const DiagnoseReport r = diagnose(shells(wrong));
        EXPECT_EQ(listed(r, "inside_out_components"), Ids{80 * wrong});
    }
}

TEST(Diagnose, BoundaryLoopsThroughAPinchedVertex) {
    // Two triangles that share one vertex: split there they are two loops.
    const DiagnoseReport r = diagnose(to_mesh(
        {{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}}, {{0, 1, 2}, {0, 3, 4}}}));
    EXPECT_EQ(r.mSurface->mBoundaryLoopLengths, (Ids{3, 3}));
    EXPECT_EQ(r.mSurface->mNumNonManifoldVertices, 1);
}

TEST(Diagnose, HangingNodesAndUnweldedFaces) {
    // Two unit cubes side by side on points of their own.
    Mesh mesh;
    std::vector<std::array<double, 3>> points = cube_table().mPoints;
    for (std::size_t k = 0; k < 8; ++k)
        points.push_back({points[k][0] + 1.0, points[k][1], points[k][2]});
    mesh.AssignPoints(points_array(points));
    mesh.AddCellBlock("hexahedron",
                      mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}, {8, 9, 10, 11, 12, 13, 14, 15}}));
    const DiagnoseReport r = diagnose(mesh);
    EXPECT_EQ(r.mVolume->mNumUnweldedFaces, 1);
    EXPECT_EQ(r.mVolume->mNumNonConformingFaces, 0);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Repairable);
}

TEST(Diagnose, ZeroVolumeIsRelativeToTheCell) {
    // A hexahedron of side 1e-6 is sound, though its volume is 1e-18; a flat one is not.
    for (const double height : {1.0, 0.0}) {
        Mesh cube = t16_solid("hexahedron", false);
        std::vector<std::array<double, 3>> points = cube_table().mPoints;
        for (auto& p : points)
            p = {1e-6 * p[0], 1e-6 * p[1], 1e-6 * height * p[2]};
        Mesh mesh;
        mesh.AssignPoints(points_array(points));
        mesh.AddCellBlock("hexahedron", mt::conn_from({{0, 1, 2, 3, 4, 5, 6, 7}}));
        EXPECT_EQ(diagnose(mesh).mVolume->mNumZeroVolumeCells, height > 0.0 ? 0 : 1);
    }
}

TEST(Diagnose, PolyhedraAndHigherOrderCells) {
    const Mesh prisms = golden::ft_pentagon_prisms();
    const DiagnoseReport r = diagnose(prisms);
    ASSERT_TRUE(r.mVolume.has_value());
    EXPECT_EQ(r.mVolume->mNumInvertedCells[0].second, 0);
    EXPECT_FALSE(r.mVolume->mMinScaledJacobian[0].second.has_value());
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);

    const DiagnoseReport curved = diagnose(mt::triangle6_mesh());
    EXPECT_EQ(curved.mWarnings.size(), 1u);
    EXPECT_EQ(curved.mSurface->mNumDegenerateCells, 0);
    EXPECT_EQ(curved.mSurface->mNumUnreferencedPoints, 0);
}

TEST(Diagnose, ListsAreCappedButCountsAreNot) {
    DiagnoseOptions options;
    options.mMaxListed = 5;
    const DiagnoseReport r = diagnose(t02_cube_soup(), options);
    EXPECT_EQ(r.mSurface->mNumBoundaryEdges, 36);
    EXPECT_EQ(listed(r, "boundary_edges").size(), 10u);  // five edges of two ids
    EXPECT_EQ(listed(r, "duplicate_points").size(), 5u);
    EXPECT_EQ(r.mSurface->mComponentSizes.size(), 5u);
    options.mMaxListed = 0;
    EXPECT_TRUE(listed(diagnose(t02_cube_soup(), options), "boundary_edges").empty());
}

TEST(Diagnose, NothingToExamine) {
    const DiagnoseReport r = diagnose(mt::line_mesh());
    EXPECT_FALSE(r.mSurface.has_value());
    EXPECT_FALSE(r.mVolume.has_value());
    EXPECT_EQ(r.mWarnings.size(), 1u);
    EXPECT_EQ(r.mVerdict, DiagnoseVerdict::Clean);
    EXPECT_EQ(diagnose(Mesh{}).mVerdict, DiagnoseVerdict::Clean);
}

TEST(Diagnose, RefusesWhatItCannotMeasure) {
    const Mesh cube = t01_cube();
    const auto with = [](const std::function<void(DiagnoseOptions&)>& rSet) {
        DiagnoseOptions options;
        rSet(options);
        return options;
    };
    EXPECT_THROW(diagnose(cube, with([](auto& r) { r.mTolerance = -1.0; })), std::invalid_argument);
    EXPECT_THROW(diagnose(cube, with([](auto& r) { r.mNeedleRatio = 2.0; })),
                 std::invalid_argument);
    EXPECT_THROW(diagnose(cube, with([](auto& r) { r.mCapAngle = 10.0; })), std::invalid_argument);
    EXPECT_THROW(diagnose(cube, with([](auto& r) { r.mMaxListed = -1; })), std::invalid_argument);
    TriTable t = cube_table();
    t.mTriangles[3][1] = 99;
    EXPECT_THROW(diagnose(to_mesh(t)), std::invalid_argument);
    t = cube_table();
    t.mPoints[2][0] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(diagnose(to_mesh(t)), std::invalid_argument);
}

TEST(Diagnose, GateNamesTheFailingCounts) {
    using Keys = std::vector<std::string>;
    const DiagnoseReport open = diagnose(t04_open_box());
    EXPECT_EQ(diagnose_failures(open), Keys{"verdict"});
    EXPECT_EQ(diagnose_failures(open, {"num_non_manifold_edges", "num_boundary_edges"}),
              Keys{"num_boundary_edges"});
    EXPECT_TRUE(diagnose_failures(open, {"num_inverted_cells"}).empty());  // no volume cells
    EXPECT_TRUE(diagnose_failures(diagnose(t01_cube())).empty());
    EXPECT_EQ(diagnose_failures(diagnose(t16_solid("wedge")), {"num_inverted_cells"}),
              Keys{"num_inverted_cells"});
    EXPECT_THROW(diagnose_failures(open, {"num_points"}), std::invalid_argument);
    DiagnoseOptions options;
    options.mCheckIntersections = false;
    EXPECT_THROW(
        diagnose_failures(diagnose(t04_open_box(), options), {"num_self_intersecting_pairs"}),
        std::invalid_argument);
}

TEST(Diagnose, JsonHasTheDocumentedKeysInOrder) {
    const std::string text = diagnose_report_json(diagnose(t18_mixed()), 0);
    std::size_t at = 0;
    for (const char* key :
         {"surface", "num_points", "num_unreferenced_points", "num_edges", "genus", "signed_volume",
          "num_t_junctions", "volume", "num_inverted_cells", "tetra", "min_scaled_jacobian",
          "quality", "metrics", "verdict", "examples", "duplicate_points", "hanging_nodes",
          "skipped", "warnings"}) {
        const std::size_t found = text.find("\"" + std::string(key) + "\"", at);
        ASSERT_NE(found, std::string::npos) << key;
        at = found;
    }
    EXPECT_NE(diagnose_report_json(diagnose(t16_solid("tetra")), 0).find("\"surface\":null"),
              std::string::npos);
}

TEST(Diagnose, SummaryNamesTheNonZeroCounts) {
    using meshioplusplus::diagnose_summary;
    EXPECT_EQ(diagnose_summary(diagnose(t01_cube())),
              "clean\nsurface: 12 cells, 8 points, 1 component(s), watertight\n");
    EXPECT_EQ(diagnose_summary(diagnose(t04_open_box())),
              "repairable\nsurface: 10 cells, 8 points, 1 component(s), not watertight\n"
              "  num_boundary_edges: 4\n  num_boundary_loops: 1\n");
    EXPECT_EQ(diagnose_summary(diagnose(t16_solid("tetra"))),
              "repairable\nvolume: 1 cells\n  num_inverted_cells: 1\n");
}

namespace {

struct DgCase {
    const char* mName;
    std::function<Mesh()> mMake;
};

const std::vector<DgCase>& dg_cases() {
    static const std::vector<DgCase> cases = {
        {"t01", t01_cube},
        {"t02", t02_cube_soup},
        {"t03", t03_jittered_soup},
        {"t04", t04_open_box},
        {"t05", t05_cut_sphere},
        {"t06", t06_flipped_triangle},
        {"t07", t07_inside_out_cube},
        {"t08", [] { return t08_nested_spheres(false); }},
        {"t09", t09_touching_cubes},
        {"t10a", t10_fin},
        {"t10b", t10_tetrahedra_on_an_edge},
        {"t11", t11_t_junction},
        {"t12", t12_needle_and_cap},
        {"t13", t13_overlapping_cubes},
        {"t15", [] { return t15_open_grid(40); }},
        {"t16", [] { return t16_solid("wedge"); }},
        {"t17", t17_tangled_hexahedron},
        {"t18", t18_mixed},
        {"tets", [] { return golden::ft_tet_cube(8, 0.05); }},
        {"polyhedra", [] { return golden::ft_hex_grid(6, 0.0, true); }},
    };
    return cases;
}

}  // namespace

TEST(Diagnose, LeavesTheMeshAlone) {
    for (const DgCase& r_case : dg_cases()) {
        const Mesh mesh = r_case.mMake();
        const std::uint64_t before = golden::ft_mesh(mesh);
        (void)diagnose(mesh);
        EXPECT_EQ(golden::ft_mesh(mesh), before) << r_case.mName;
    }
}

#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
TEST(Diagnose, TheReportDoesNotDependOnTheThreadCount) {
    const int before = mio_test::max_threads();
    std::vector<DgCase> cases = dg_cases();
    // Large enough for every parallel path, the chunked counting sort included.
    cases.push_back({"soup", [] { return to_mesh(exploded(table_of(t15_open_grid(130)))); }});
    cases.push_back({"spheres", [] {
                         TriTable t;
                         const TriTable one = table_of(mt::icosphere(3, 0.4));
                         for (int i = 0; i < 12; ++i)
                             t.Append(one, {static_cast<double>(i), 0.0, 0.0});
                         return to_mesh(t);
                     }});
    for (const DgCase& r_case : cases) {
        const Mesh mesh = r_case.mMake();
        mio_test::set_threads(1);
        const std::string one = diagnose_report_json(diagnose(mesh));
        for (const int threads : {2, 4, 8}) {
            mio_test::set_threads(threads);
            EXPECT_EQ(diagnose_report_json(diagnose(mesh)), one)
                << r_case.mName << " at " << threads << " threads";
        }
    }
    mio_test::set_threads(before);
}
#endif

#ifdef GOLDEN_PINNED
TEST(Diagnose, TheReportTextIsPinned) {
    // FNV-1a of the JSON of every fixture free of the C library's functions. A change
    // to the report, its keys or their order moves it: record the new one and say why.
    std::uint64_t digest = 14695981039346656037ull;
    DiagnoseOptions options;
    options.mQuality = false;  // its angles come from `acos`
    for (const DgCase& r_case : dg_cases())
        for (const char c : diagnose_report_json(diagnose(r_case.mMake(), options)))
            digest = (digest ^ static_cast<unsigned char>(c)) * 1099511628211ull;
    EXPECT_EQ(digest, 0x4bfc79d6151f2773ull) << "0x" << std::hex << digest;
}
#endif

TEST(SurfaceTopology, OrientationFlipsMakeNeighboursAgree) {
    // Every third triangle of a sphere turned: the solved flips undo it, up to
    // turning the whole.
    TriTable t = table_of(mt::icosphere(2, 1.0));
    for (std::size_t f = 0; f < t.mTriangles.size(); f += 3)
        std::swap(t.mTriangles[f][1], t.mTriangles[f][2]);
    meshioplusplus::detail::SurfaceRings rings;
    for (std::size_t f = 0; f < t.mTriangles.size(); ++f) {
        rings.mNodes.insert(rings.mNodes.end(), t.mTriangles[f].begin(), t.mTriangles[f].end());
        rings.mStart.push_back(static_cast<std::int64_t>(rings.mNodes.size()));
        rings.mCell.push_back(static_cast<std::int64_t>(f));
    }
    const auto topology = meshioplusplus::detail::build_surface_topology(rings, t.mPoints.size());
    const auto solved = meshioplusplus::detail::orient_surface(topology);
    ASSERT_EQ(solved.mUnorientable, std::vector<std::uint8_t>{0});
    for (std::size_t f = 0; f < t.mTriangles.size(); ++f)
        EXPECT_EQ(solved.mFlip[f] != solved.mFlip[0], (f % 3 == 0) != (0 % 3 == 0)) << f;
}

TEST(SurfaceTopology, DropsRingsThatAreNoFace) {
    meshioplusplus::detail::SurfaceRings rings;
    for (const Ids& ring : {Ids{0, 1, 1, 2}, Ids{0, 1, 0, 2}, Ids{3, 3, 4}, Ids{4, 5, 6, 4}}) {
        rings.mNodes.insert(rings.mNodes.end(), ring.begin(), ring.end());
        rings.mStart.push_back(static_cast<std::int64_t>(rings.mNodes.size()));
        rings.mCell.push_back(static_cast<std::int64_t>(rings.mCell.size()));
    }
    const auto topology = meshioplusplus::detail::build_surface_topology(rings, 7);
    EXPECT_EQ(topology.mNumDropped, 2);
    EXPECT_EQ(topology.mFaces.mCell, (Ids{0, 3}));
    EXPECT_EQ(topology.mFaces.mNodes, (Ids{0, 1, 2, 4, 5, 6}));
    EXPECT_EQ(topology.NumEdges(), 6u);
}
