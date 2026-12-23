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
// Tests for the mesh cleanup operation (weld / prune / de-dup).

// System includes
#include <cmath>
#include <cstdint>
#include <stdexcept>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/clean.hpp"

namespace {

using meshioplusplus::clean;
using meshioplusplus::CleanOptions;
using meshioplusplus::CleanResult;
using meshioplusplus::Mesh;

TEST(Clean, RefusesCellsThatNameMissingPoints) {
    for (const std::int64_t bad : {std::int64_t{3}, std::int64_t{-1}}) {
        const Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, bad}});
        EXPECT_THROW(clean(m), std::invalid_argument);
    }
}

TEST(Clean, WeldReducesPointCount) {
    // node 3 coincides with node 0
    Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0}}, "triangle",
                           {{0, 1, 2}, {3, 1, 2}});
    CleanOptions opts;
    opts.weld = true;
    opts.atol = 1e-9;
    opts.remove_orphans = false;
    opts.drop_degenerate = false;
    opts.drop_duplicate_cells = false;
    CleanResult r = clean(m, opts);
    EXPECT_EQ(r.mMesh.NumPoints(), 3u);
    EXPECT_EQ(r.mPointsWelded, 1);
}

TEST(Clean, RemovesOrphans) {
    Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {9, 9, 9}}, "triangle", {{0, 1, 2}});
    CleanOptions opts;  // defaults: remove orphans on
    CleanResult r = clean(m, opts);
    EXPECT_EQ(r.mMesh.NumPoints(), 3u);
    EXPECT_EQ(r.mPointsRemovedOrphan, 1);
}

TEST(Clean, DropsDegenerateAndDuplicate) {
    Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle",
                           {{0, 1, 2}, {0, 1, 2}, {0, 0, 1}});
    CleanOptions opts;
    CleanResult r = clean(m, opts);
    EXPECT_EQ(r.mCellsDroppedDuplicate, 1);
    EXPECT_EQ(r.mCellsDroppedDegenerate, 1);
    ASSERT_EQ(r.mMesh.NumCellBlocks(), 1u);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 1u);
}

TEST(Clean, DefaultDoesNotWeld) {
    Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 0}}, "triangle",
                           {{0, 1, 2}, {3, 1, 2}});
    CleanOptions opts;  // weld off by default
    CleanResult r = clean(m, opts);
    EXPECT_EQ(r.mPointsWelded, 0);
    EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 2u);
}

// Two triangles sharing an edge whose ends are stored twice, 1e-10 apart, with
// point data that differs between the copies.
Mesh clean_jittered_pair() {
    Mesh m =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1e-10, 0, 0}, {1, 1e-10, 0}, {1, 1, 0}},
                      "triangle", {{0, 1, 2}, {4, 5, 2}, {3, 4, 5}});
    m.AddPointData("t", mt::data_array({0, 10, 20, 4, 30, 50}));
    m.AddPointData("id", mt::int_data_array({1, 2, 3, 4, 5, 6}));
    return m;
}

TEST(Clean, RelativeToleranceReplacesTheAbsoluteOne) {
    const Mesh m = clean_jittered_pair();
    CleanOptions opts;
    opts.weld = true;
    opts.rtol = 1e-9;
    const CleanResult welded = clean(m, opts);
    EXPECT_EQ(welded.mPointsWelded, 2);
    EXPECT_NEAR(welded.mWeldTolerance, 1e-9 * std::sqrt(2.0), 1e-18);
    // 1e-12 of the diagonal is too tight, although `atol` alone would weld.
    opts.rtol = 1e-12;
    EXPECT_EQ(clean(m, opts).mPointsWelded, 0);
    opts.rtol = 0.0;
    EXPECT_EQ(clean(m, opts).mPointsWelded, 2);
    // Without `weld` nothing is fused.
    opts.weld = false;
    opts.rtol = 1e-3;
    EXPECT_EQ(clean(m, opts).mPointsWelded, 0);
    EXPECT_EQ(clean(m, opts).mWeldTolerance, 0.0);
}

TEST(Clean, MeanMergesFloatingPointDataOnly) {
    const Mesh m = clean_jittered_pair();
    CleanOptions opts;
    opts.weld = true;
    const CleanResult first = clean(m, opts);
    EXPECT_EQ(first.mMesh.PointData("t").As<double>()[0], 0.0);
    opts.point_data_merge = "mean";
    const CleanResult mean = clean(m, opts);
    ASSERT_EQ(mean.mMesh.NumPoints(), 4u);
    const double* t = mean.mMesh.PointData("t").As<double>();
    EXPECT_EQ(t[0], 2.0);   // 0 and 4
    EXPECT_EQ(t[1], 20.0);  // 10 and 30
    EXPECT_EQ(t[2], 20.0);  // not welded
    EXPECT_EQ(meshioplusplus::detail::read_int(mean.mMesh.PointData("id"), 0), 1);
    // The points themselves stay the first ones.
    EXPECT_EQ(mean.mMesh.Points().As<double>()[0], 0.0);
}

TEST(Clean, DegenerateAreaIsTheCallersLimit) {
    // Areas 0.5, 5e-4 and exactly 0.
    const Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 1e-3, 0}, {2, 0, 0}},
                                 "triangle", {{0, 1, 2}, {0, 1, 3}, {0, 1, 4}});
    CleanOptions opts;
    EXPECT_EQ(clean(m, opts).mCellsDroppedDegenerate, 1);
    opts.degenerate_area = 0.0;
    EXPECT_EQ(clean(m, opts).mCellsDroppedDegenerate, 1);
    opts.degenerate_area = 1e-3;
    EXPECT_EQ(clean(m, opts).mCellsDroppedDegenerate, 2);
    // The limit is a volume for a volume cell.
    const Mesh tet =
        mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1e-15}}, "tetra", {{0, 1, 2, 3}});
    CleanOptions exact;
    EXPECT_EQ(clean(tet, exact).mCellsDroppedDegenerate, 1);
    exact.degenerate_area = 0.0;
    EXPECT_EQ(clean(tet, exact).mCellsDroppedDegenerate, 0);
}

TEST(Clean, RefusesBadOptions) {
    const Mesh m = mt::make_mesh({{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}, "triangle", {{0, 1, 2}});
    CleanOptions opts;
    opts.rtol = -1.0;
    EXPECT_THROW(clean(m, opts), std::invalid_argument);
    opts = {};
    opts.degenerate_area = std::nan("");
    EXPECT_THROW(clean(m, opts), std::invalid_argument);
    opts = {};
    opts.point_data_merge = "median";
    EXPECT_THROW(clean(m, opts), std::invalid_argument);
}

}  // namespace
