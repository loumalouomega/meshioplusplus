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
// The critical points of a vector field and their separatrices (roadmap 15.9).

// System includes
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::jiggled;
using math_mesh::Point;
using math_mesh::sample;

namespace {

std::vector<double> gyre(const Point& rP) {
    return {-M_PI * std::sin(M_PI * rP[0]) * std::cos(M_PI * rP[1]),
            M_PI * std::cos(M_PI * rP[0]) * std::sin(M_PI * rP[1])};
}

VectorFieldTopologyResult run(const Mesh& rMesh, bool Trace = true) {
    VectorFieldTopologyOptions o;
    o.mArray = "v";
    o.mTraceSeparatrices = Trace;
    return vector_field_topology(rMesh, o);
}

/// The point types, at whatever width the mesh backend stores them.
std::vector<std::int32_t> types(const VectorFieldTopologyResult& rResult) {
    const NDArray& data = rResult.mMesh.PointData(kVectorFieldTypeName);
    std::vector<std::int32_t> out(data.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = static_cast<std::int32_t>(detail::read_int(data, i));
    return out;
}

}  // namespace

TEST(VectorFieldTopology, DoubleGyreOnEveryCellType) {
    for (const char* type : {"triangle", "quad"}) {
        for (const int order : {1, 2}) {
            Mesh m = rectangle({{32, 16}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, type, "zigzag", order);
            sample(m, "v", 2, gyre);
            const VectorFieldTopologyResult r = run(m);
            // Two centres, and a saddle at each corner of the two cells: every
            // one sits on a mesh vertex, shared by several cells.
            EXPECT_EQ(r.mNumCenters, 2) << type << order;
            EXPECT_EQ(r.mNumSaddles, 6) << type << order;
            EXPECT_EQ(r.mNumAttractingNodes + r.mNumRepellingNodes + r.mNumAttractingFoci +
                          r.mNumRepellingFoci + r.mNumDegenerate,
                      0)
                << type << order;
            const double* imag = r.mMesh.PointData(kVectorFieldEigenImagName).As<double>();
            for (std::size_t i = 0; i < 8; ++i) {
                const Point p = math_mesh::point(r.mMesh, i);
                if (types(r)[i] == static_cast<std::int32_t>(VectorFieldPointType::Center)) {
                    EXPECT_NEAR(p[1], 0.5, 1e-6);
                    EXPECT_NEAR(std::abs(imag[i * 2]), M_PI * M_PI, 0.3);
                } else {
                    EXPECT_NEAR(p[1], std::round(p[1]), 1e-6);
                    EXPECT_NEAR(p[0], std::round(p[0]), 1e-6);
                }
            }
        }
    }
}

TEST(VectorFieldTopology, DoubleGyreSeparatrixJoinsTheSaddles) {
    Mesh m = rectangle({{32, 16}}, {{2.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle", "center");
    sample(m, "v", 2, gyre);
    const VectorFieldTopologyResult r = run(m);
    // The line x = 1 between the two gyres joins (1, 0) and (1, 1).
    const auto lines = r.mMesh.Cells(1);
    ASSERT_EQ(lines.Type(), "line");
    const std::int64_t* from = r.mMesh.CellData(kVectorFieldSaddleName, 1).As<std::int64_t>();
    const std::int64_t* to = r.mMesh.CellData(kVectorFieldEndName, 1).As<std::int64_t>();
    bool joined = false;
    for (std::size_t s = 0; s < lines.NumCells(); ++s) {
        if (to[s] < 0)
            continue;
        const Point a = math_mesh::point(r.mMesh, static_cast<std::size_t>(from[s]));
        const Point b = math_mesh::point(r.mMesh, static_cast<std::size_t>(to[s]));
        if (std::abs(a[0] - 1.0) < 1e-6 && std::abs(b[0] - 1.0) < 1e-6 &&
            std::abs(a[1] - b[1]) > 0.5)
            joined = true;
    }
    EXPECT_TRUE(joined);
    EXPECT_GT(r.mNumConnected, 0);
}

TEST(VectorFieldTopology, LinearFieldsOfEachKind) {
    struct Case {
        double mA[9];
        VectorFieldPointType mType;
    };
    const Case cases[] = {
        {{-1, 0, 0, 0, -2, 0, 0, 0, -3}, VectorFieldPointType::AttractingNode},
        {{1, 0.2, 0, 0, 2, 0, 0, 0, 3}, VectorFieldPointType::RepellingNode},
        {{-1, -4, 0, 4, -1, 0, 0, 0, -2}, VectorFieldPointType::AttractingFocus},
        {{1, -4, 0, 4, 1, 0, 0, 0, 2}, VectorFieldPointType::RepellingFocus},
        {{1, 0, 0, 0, 2, 0, 0, 0, -3}, VectorFieldPointType::Saddle},
        {{-1, -4, 0, 4, -1, 0, 0, 0, 2}, VectorFieldPointType::Saddle},
        {{0, -4, 0, 4, 0, 0, 0, 0, 1}, VectorFieldPointType::Center},
    };
    for (const char* type : {"tetra", "hexahedron", "wedge"})
        for (const Case& c : cases) {
            Mesh m = jiggled(box({{4, 4, 4}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, type), 0.03);
            const Point zero{0.41, 0.53, 0.47};
            sample(m, "v", 3, [&](const Point& rP) {
                std::vector<double> v(3, 0.0);
                for (std::size_t i = 0; i < 3; ++i)
                    for (std::size_t j = 0; j < 3; ++j)
                        v[i] += c.mA[i * 3 + j] * (rP[j] - zero[j]);
                return v;
            });
            const VectorFieldTopologyResult r = run(m);
            ASSERT_GE(r.mMesh.NumPoints(), 1u) << type;
            EXPECT_EQ(r.mMesh.Cells(0).NumCells(), 1u) << type;
            const Point p = math_mesh::point(r.mMesh, 0);
            for (std::size_t i = 0; i < 3; ++i)
                EXPECT_NEAR(p[i], zero[i], 1e-9) << type;
            EXPECT_EQ(types(r)[0], static_cast<std::int32_t>(c.mType)) << type;
            // The one-dimensional manifold of a saddle leaves both ways.
            EXPECT_EQ(r.mNumSeparatrices, c.mType == VectorFieldPointType::Saddle ? 2 : 0) << type;
        }
}

TEST(VectorFieldTopology, AbcFlowStagnationPoints) {
    // A = B = C = 1: eight stagnation points in a period, all saddles.
    const double l = 2.0 * M_PI;
    Mesh m = box({{20, 20, 20}}, {{l, l, l}}, {{0.1, 0.1, 0.1}}, "tetra");
    const auto flow = [](const Point& rP) {
        return std::vector<double>{std::sin(rP[2]) + std::cos(rP[1]),
                                   std::sin(rP[0]) + std::cos(rP[2]),
                                   std::sin(rP[1]) + std::cos(rP[0])};
    };
    sample(m, "v", 3, flow);
    const VectorFieldTopologyResult r = run(m, false);
    EXPECT_EQ(r.mNumSaddles, 8);
    EXPECT_EQ(r.mMesh.NumPoints(), 8u);
    for (std::size_t i = 0; i < r.mMesh.NumPoints(); ++i)
        for (const double v : flow(math_mesh::point(r.mMesh, i)))
            EXPECT_NEAR(v, 0.0, 0.06);
}

TEST(VectorFieldTopology, NoSlipWallsAreNotCriticalPoints) {
    Mesh m = box({{4, 4, 4}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra");
    sample(m, "v", 3,
           [](const Point& rP) { return std::vector<double>{rP[2] * (1.0 - rP[2]), 0.0, 0.0}; });
    EXPECT_EQ(run(m).mMesh.NumPoints(), 0u);
}

TEST(VectorFieldTopology, TiltedSurfaceIsReadInItsPlane) {
    Mesh m = rectangle({{8, 8}}, {{2.0, 2.0}}, {{-1.0, -1.0, 0.0}}, "triangle");
    NDArray points = detail::data_owned_copy(m.Points());
    double* p = points.As<double>();
    std::vector<double> v;
    for (std::size_t i = 0; i < m.NumPoints(); ++i) {
        const double x = p[i * 3] - 0.06, y = p[i * 3 + 1] - 0.03;
        // (x, -y) in the plane, with a normal part that must not count.
        p[i * 3 + 2] = p[i * 3 + 1];
        v.insert(v.end(), {x, -y + 5.0, -y - 5.0});
    }
    m.AssignPoints(std::move(points));
    m.AddPointData("v", math_mesh::floats(v, {m.NumPoints(), 3}));
    const VectorFieldTopologyResult r = run(m);
    EXPECT_EQ(r.mNumSaddles, 1);
    EXPECT_NEAR(math_mesh::point(r.mMesh, 0)[0], 0.06, 1e-12);
}

TEST(VectorFieldTopology, RefusesWhatItCannotUse) {
    Mesh m = rectangle({{4, 4}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle");
    sample(m, "v", 1, [](const Point& rP) { return std::vector<double>{rP[0]}; });
    EXPECT_THROW(run(m), std::invalid_argument);
    VectorFieldTopologyOptions o;
    o.mArray = "missing";
    EXPECT_THROW(vector_field_topology(m, o), std::invalid_argument);
}
