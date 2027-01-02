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
/**
 * @file test_multiscale_graph.cpp
 * @brief `multiscale_graph` and `bistride_hierarchy`: counts by hand, the
 *        interpolation's rows, and the refusals. tests/python/test_multiscale_graph.py
 *        compares with the numpy twin.
 */

#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/multiscale_graph.hpp"

namespace {

using meshioplusplus::AdjacencyKind;
using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::MultiscaleCoarsening;
using meshioplusplus::MultiscaleGraph;
using meshioplusplus::MultiscaleGraphLevel;
using meshioplusplus::MultiscaleGraphOptions;
using meshioplusplus::NDArray;

NDArray ints_2d(const std::vector<std::int64_t>& rValues, std::size_t Rows) {
    NDArray out(DType::Int64, {Rows, rValues.size() / Rows});
    std::copy(rValues.begin(), rValues.end(), out.As<std::int64_t>());
    return out;
}

/// A box of `n` x `n` x `n` unit hexahedra.
Mesh hex_box(std::size_t n) {
    NDArray points(DType::Float64, {(n + 1) * (n + 1) * (n + 1), 3});
    double* p = points.As<double>();
    for (std::size_t k = 0; k <= n; ++k)
        for (std::size_t j = 0; j <= n; ++j)
            for (std::size_t i = 0; i <= n; ++i)
                for (const std::size_t v : {i, j, k})
                    *p++ = static_cast<double>(v);
    std::vector<std::int64_t> cells;
    const auto id = [&](std::size_t i, std::size_t j, std::size_t k) {
        return static_cast<std::int64_t>(i + (n + 1) * (j + (n + 1) * k));
    };
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i)
                for (const std::int64_t v : {id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k),
                                             id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1),
                                             id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)})
                    cells.push_back(v);
    Mesh mesh;
    mesh.AssignPoints(std::move(points));
    mesh.AddCellBlock("hexahedron", ints_2d(cells, n * n * n));
    return mesh;
}

/// Rows that each sum to 1, over the next level's nodes.
void expect_interpolation(const MultiscaleGraphLevel& rFine, const MultiscaleGraphLevel& rCoarse) {
    const std::size_t n = rFine.mPoints.Shape()[0];
    const auto m = static_cast<std::int64_t>(rCoarse.mPoints.Shape()[0]);
    ASSERT_EQ(rFine.mIndptr.Size(), n + 1);
    const std::int64_t* p_start = rFine.mIndptr.As<std::int64_t>();
    ASSERT_EQ(static_cast<std::size_t>(p_start[n]), rFine.mIndices.Size());
    ASSERT_EQ(rFine.mIndices.Size(), rFine.mWeights.Size());
    for (std::size_t i = 0; i < n; ++i) {
        double sum = 0.0;
        for (std::int64_t k = p_start[i]; k < p_start[i + 1]; ++k) {
            const auto at = static_cast<std::size_t>(k);
            ASSERT_GE(rFine.mIndices.As<std::int64_t>()[at], 0);
            ASSERT_LT(rFine.mIndices.As<std::int64_t>()[at], m);
            sum += rFine.mWeights.As<double>()[at];
        }
        EXPECT_NEAR(sum, 1.0, 1e-9);
    }
}

TEST(MultiscaleGraph, ACubeKeepsATetrahedron) {
    MultiscaleGraphOptions options;
    options.mNumLevels = 1;
    options.mWorldRadius = 1.5;
    const MultiscaleGraph g = meshioplusplus::multiscale_graph(hex_box(1), options);
    ASSERT_EQ(g.mLevels.size(), 2u);
    const MultiscaleGraphLevel& r_fine = g.mLevels[0];
    const MultiscaleGraphLevel& r_coarse = g.mLevels[1];
    EXPECT_EQ(r_fine.mEdgeIndex.Shape(), (std::vector<std::size_t>{2, 24}));
    EXPECT_EQ(r_fine.mIds.Size(), 4u);
    EXPECT_EQ(r_coarse.mEdgeIndex.Shape(), (std::vector<std::size_t>{2, 12}));
    for (std::size_t e = 0; e < 12; ++e)
        EXPECT_DOUBLE_EQ(r_coarse.mEdgeFeatures.As<double>()[4 * e + 3], std::sqrt(2.0));
    EXPECT_TRUE(r_coarse.mIds.Shape().empty());
    EXPECT_TRUE(r_coarse.mIndptr.Shape().empty());
    expect_interpolation(r_fine, r_coarse);
    // Two face diagonals on each of six faces, both ways.
    EXPECT_EQ(g.mWorldEdgeIndex.Shape(), (std::vector<std::size_t>{2, 24}));
}

TEST(MultiscaleGraph, LevelsShrinkAndInterpolate) {
    const Mesh box = hex_box(8);
    for (const auto coarsening :
         {MultiscaleCoarsening::Bistride, MultiscaleCoarsening::Agglomerate}) {
        MultiscaleGraphOptions options;
        options.mCoarsening = coarsening;
        options.mNumLevels = 2;
        options.mEdgeFeatures = false;
        if (coarsening == MultiscaleCoarsening::Agglomerate)
            options.mKind = AdjacencyKind::Cell;
        const MultiscaleGraph g = meshioplusplus::multiscale_graph(box, options);
        ASSERT_EQ(g.mLevels.size(), 3u);
        for (std::size_t l = 0; l < 2; ++l) {
            EXPECT_LT(g.mLevels[l + 1].mPoints.Shape()[0], g.mLevels[l].mPoints.Shape()[0]);
            EXPECT_TRUE(g.mLevels[l].mEdgeFeatures.Shape().empty());
            expect_interpolation(g.mLevels[l], g.mLevels[l + 1]);
        }
    }
}

TEST(MultiscaleGraph, AGraphOfItsOwn) {
    // A path of four nodes; the survivors are the even depths from node 1.
    const NDArray edges = ints_2d({0, 1, 1, 2, 2, 3, 1, 0, 2, 1, 3, 2}, 2);
    NDArray points(DType::Float64, {4, 1});
    for (std::size_t i = 0; i < 4; ++i)
        points.As<double>()[i] = static_cast<double>(i);
    MultiscaleGraphOptions options;
    options.mNumLevels = 1;
    const MultiscaleGraph g = meshioplusplus::bistride_hierarchy(edges, points, options);
    ASSERT_EQ(g.mLevels[0].mIds.Size(), 2u);
    EXPECT_EQ(g.mLevels[0].mIds.As<std::int64_t>()[0], 1);
    EXPECT_EQ(g.mLevels[0].mIds.As<std::int64_t>()[1], 3);
    EXPECT_EQ(g.mLevels[1].mEdgeIndex.Shape()[1], 2u);

    EXPECT_THROW(meshioplusplus::bistride_hierarchy(ints_2d({0, 1}, 2), points, options),
                 meshioplusplus::Unsupported);
    EXPECT_THROW(meshioplusplus::bistride_hierarchy(ints_2d({0, 4, 4, 0}, 2), points, options),
                 std::invalid_argument);
    options.mNumLevels = 2;
    EXPECT_THROW(meshioplusplus::bistride_hierarchy(edges, points, options), std::invalid_argument);
}

TEST(MultiscaleGraph, Refusals) {
    const Mesh box = hex_box(2);
    const auto refused = [&](auto&& Change) {
        MultiscaleGraphOptions options;
        options.mNumLevels = 1;
        Change(options);
        EXPECT_THROW(meshioplusplus::multiscale_graph(box, options), std::invalid_argument);
    };
    refused([](MultiscaleGraphOptions& rO) { rO.mNumLevels = 0; });
    refused([](MultiscaleGraphOptions& rO) { rO.mNumLevels = 9; });
    refused([](MultiscaleGraphOptions& rO) { rO.mWorldRadius = -1.0; });
    refused([](MultiscaleGraphOptions& rO) { rO.mKind = AdjacencyKind::Clique; });
    refused([](MultiscaleGraphOptions& rO) { rO.mCoarsening = MultiscaleCoarsening::Decimate; });
    refused([](MultiscaleGraphOptions& rO) { rO.mCoarsening = MultiscaleCoarsening::Agglomerate; });
    refused([](MultiscaleGraphOptions& rO) {
        rO.mCoarsening = MultiscaleCoarsening::Agglomerate;
        rO.mKind = AdjacencyKind::Cell;
        rO.mRatio = 0.0;
    });
    EXPECT_THROW(meshioplusplus::multiscale_coarsening_from_name("random"), std::invalid_argument);
    EXPECT_EQ(meshioplusplus::multiscale_coarsening_from_name("agglomerate"),
              MultiscaleCoarsening::Agglomerate);
}

}  // namespace
