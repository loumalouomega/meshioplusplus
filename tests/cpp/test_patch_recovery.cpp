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
// Patch recovery: `estimate_error`'s spr method and `error_metric`
// (roadmap 15.10).

// System includes
#include <cmath>
#include <stdexcept>
#include <vector>

// External includes
#include <gtest/gtest.h>

// Project includes
#include "../../src/cpp/src/detail/patch_recovery.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "math_mesh_fixtures.hpp"

using namespace meshioplusplus;
using math_mesh::jiggled;
using math_mesh::Point;
using math_mesh::sample;

namespace {

std::vector<double> quadratic(const Point& rP) {
    return {rP[0] * rP[0] - 2.0 * rP[0] * rP[1] + 3.0 * rP[2] * rP[2] + rP[0] - 1.0};
}

double worst_gradient(const Mesh& rMesh, const detail::PatchRecovery& rRec) {
    double worst = 0.0;
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i) {
        const Point p = math_mesh::point(rMesh, i);
        const double want[3] = {2.0 * p[0] - 2.0 * p[1] + 1.0, -2.0 * p[0], 6.0 * p[2]};
        for (std::size_t c = 0; c < 3; ++c)
            worst = std::max(worst, std::abs(rRec.mGradient[i * 3 + c] - want[c]));
    }
    return worst;
}

double estimate_total(const Mesh& rMesh, ErrorMethod Method) {
    ErrorOptions o;
    o.mArrayName = "u";
    o.mMethod = Method;
    return estimate_error(rMesh, o).mGlobalError;
}

}  // namespace

TEST(PatchRecovery, ExactForAQuadraticUpToTheBoundary) {
    for (const char* type : {"tetra", "hexahedron", "wedge"}) {
        Mesh m = jiggled(box({{4, 4, 4}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, type), 0.05);
        sample(m, "u", 1, quadratic);
        const detail::PatchRecovery rec = detail::recover_patches(m, m.PointData("u"), true);
        EXPECT_EQ(rec.mNumLinear, 0) << type;
        EXPECT_EQ(rec.mNumFailed, 0) << type;
        EXPECT_LT(worst_gradient(m, rec), 1e-11) << type;
        const double want[9] = {2.0, -2.0, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 6.0};
        for (std::size_t i = 0; i < m.NumPoints(); ++i)
            for (std::size_t c = 0; c < 9; ++c)
                EXPECT_NEAR(rec.mHessian[i * 9 + c], want[c], 1e-9) << type;
    }
}

TEST(PatchRecovery, SmoothFieldConvergesOnAnIrregularMesh) {
    // A patch that only just determines the quadratic would magnify the cubic
    // part of the field: the worst gradient then grows with the refinement.
    double previous = 0.0;
    for (const std::int64_t n : {6, 12}) {
        Mesh m = jiggled(box({{n, n, n}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra"),
                         0.2 / static_cast<double>(n));
        sample(m, "u", 1, [](const Point& rP) {
            return std::vector<double>{std::sin(3.0 * rP[0]) * std::cos(2.0 * rP[1]) *
                                       std::exp(rP[2])};
        });
        const detail::PatchRecovery rec = detail::recover_patches(m, m.PointData("u"), false);
        double squares = 0.0;
        for (std::size_t i = 0; i < m.NumPoints(); ++i) {
            const Point p = math_mesh::point(m, i);
            const double e = std::exp(p[2]);
            const double want[3] = {3.0 * std::cos(3.0 * p[0]) * std::cos(2.0 * p[1]) * e,
                                    -2.0 * std::sin(3.0 * p[0]) * std::sin(2.0 * p[1]) * e,
                                    std::sin(3.0 * p[0]) * std::cos(2.0 * p[1]) * e};
            for (std::size_t c = 0; c < 3; ++c)
                squares += std::pow(rec.mGradient[i * 3 + c] - want[c], 2);
        }
        const double rms = std::sqrt(squares / static_cast<double>(m.NumPoints()));
        EXPECT_LT(rms, 0.6);
        if (previous > 0.0) {
            EXPECT_GT(previous / rms, 3.0);
        }
        previous = rms;
    }
}

TEST(PatchRecovery, PlanarMeshRecoversInItsPlane) {
    Mesh m = jiggled(rectangle({{6, 6}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle"), 0.04);
    sample(m, "u", 2, [](const Point& rP) {
        return std::vector<double>{rP[0] * rP[1], rP[1] * rP[1] - rP[0]};
    });
    const detail::PatchRecovery rec = detail::recover_patches(m, m.PointData("u"), false);
    for (std::size_t i = 0; i < m.NumPoints(); ++i) {
        const Point p = math_mesh::point(m, i);
        const double want[6] = {p[1], p[0], 0.0, -1.0, 2.0 * p[1], 0.0};
        for (std::size_t c = 0; c < 6; ++c)
            EXPECT_NEAR(rec.mGradient[i * 6 + c], want[c], 1e-11);
    }
}

TEST(ErrorSpr, IndicatorIsTheTrueGradientErrorOfAQuadratic) {
    // The recovered gradient is the exact one, so the estimate is the exact
    // error `|grad u - grad u_h|`: its square is int |H (x - c)|^2 when u_h is
    // the interpolant. Refining halves it; the averaged one is off.
    double previous = 0.0;
    for (const std::int64_t n : {3, 6}) {
        Mesh m = jiggled(box({{n, n, n}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra"),
                         0.15 / static_cast<double>(n));
        sample(m, "u", 1, quadratic);
        const double spr = estimate_total(m, ErrorMethod::Spr);
        EXPECT_GT(spr, 0.0);
        if (previous > 0.0) {
            EXPECT_NEAR(previous / spr, 2.0, 0.1);
        }
        previous = spr;
    }
}

TEST(ErrorSpr, LinearFieldHasNoError) {
    Mesh m = jiggled(box({{3, 3, 3}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "tetra"), 0.05);
    sample(m, "u", 1,
           [](const Point& rP) { return std::vector<double>{2.0 * rP[0] - rP[1] + 0.5 * rP[2]}; });
    EXPECT_NEAR(estimate_total(m, ErrorMethod::Spr), 0.0, 1e-12);
    ErrorOptions o;
    o.mArrayName = "u";
    o.mMethod = error_method_from_name("spr");
    EXPECT_TRUE(estimate_error(m, o).mMesh.HasCellData(kErrorSprName));
}

TEST(ErrorMetric, SizesFollowTheCurvature) {
    // u = 50 x^2 + y^2 / 2: 100 against 1, a ratio of sizes of 10.
    Mesh m = jiggled(rectangle({{12, 12}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle"), 0.02);
    sample(m, "u", 1, [](const Point& rP) {
        return std::vector<double>{50.0 * rP[0] * rP[0] + 0.5 * rP[1] * rP[1]};
    });
    ErrorMetricOptions o;
    o.mArrayName = "u";
    o.mTargetVertices = 400.0;
    const ErrorMetricResult r = error_metric(m, o);
    EXPECT_NEAR(r.mComplexity, 400.0, 1e-6);
    EXPECT_NEAR(r.mMaxAnisotropy, 10.0, 1e-6);
    EXPECT_EQ(r.mNumUnrecovered, 0);
    const NDArray& metric = r.mMesh.PointData("metric");
    ASSERT_EQ(metric.Shape().size(), 2u);
    ASSERT_EQ(metric.Shape()[1], 3u);
    const double* p = metric.As<double>();
    for (std::size_t i = 0; i < m.NumPoints(); ++i) {
        EXPECT_NEAR(p[i * 3 + 1], 0.0, 1e-6 * p[i * 3]);
        EXPECT_NEAR(p[i * 3] / p[i * 3 + 2], 100.0, 1e-4);
    }
}

TEST(ErrorMetric, ShockLayerAsksForThinCellsAcrossIt) {
    Mesh m = jiggled(box({{16, 5, 5}}, {{1.0, 1.0, 1.0}}, {{-0.5, 0.0, 0.0}}, "tetra"), 0.01);
    sample(m, "u", 1, [](const Point& rP) { return std::vector<double>{std::tanh(rP[0] / 0.1)}; });
    ErrorMetricOptions o;
    o.mArrayName = "u";
    o.mTargetVertices = 2000.0;
    o.mHmin = 0.005;
    o.mHmax = 0.5;
    const ErrorMetricResult r = error_metric(m, o);
    EXPECT_GE(r.mMaxAnisotropy, 10.0);
    EXPECT_EQ(r.mMesh.PointData("metric").Shape()[1], 6u);
    o.mGradation = 1.3;
    const ErrorMetricResult graded = error_metric(m, o);
    EXPECT_GT(graded.mNumGraded, 0);
}

TEST(ErrorMetric, RefusesWhatItCannotUse) {
    Mesh m = rectangle({{4, 4}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle");
    sample(m, "u", 1, [](const Point& rP) { return std::vector<double>{rP[0]}; });
    sample(m, "v", 2, [](const Point& rP) { return std::vector<double>{rP[0], rP[1]}; });
    ErrorMetricOptions o;
    o.mArrayName = "u";
    EXPECT_THROW(error_metric(m, o), std::invalid_argument);  // no target
    o.mTargetVertices = 100.0;
    EXPECT_THROW(error_metric(m, o), std::invalid_argument);  // linear
    o.mArrayName = "v";
    EXPECT_THROW(error_metric(m, o), std::invalid_argument);
    o.mArrayName = "missing";
    EXPECT_THROW(error_metric(m, o), std::invalid_argument);
}
