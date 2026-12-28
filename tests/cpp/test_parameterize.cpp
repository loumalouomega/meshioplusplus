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
// parameterize: a UV atlas of a triangle surface (roadmap 7.3.3).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "mesh_fixtures.hpp"
#include "thread_sweep.hpp"

using namespace meshioplusplus;

namespace {

// A torus of R = 2, r = 0.6, N x M quads split in two.
Mesh prm_torus(int N = 24, int M = 12) {
    std::vector<std::vector<double>> pts;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < M; ++j) {
            const double u = 2.0 * M_PI * i / N, v = 2.0 * M_PI * j / M;
            pts.push_back({(2.0 + 0.6 * std::cos(v)) * std::cos(u),
                           (2.0 + 0.6 * std::cos(v)) * std::sin(u), 0.6 * std::sin(v)});
        }
    std::vector<std::vector<std::int64_t>> tris;
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < M; ++j) {
            const std::int64_t a = i * M + j, b = ((i + 1) % N) * M + j;
            const std::int64_t c = ((i + 1) % N) * M + (j + 1) % M, d = i * M + (j + 1) % M;
            tris.push_back({a, b, c});
            tris.push_back({a, c, d});
        }
    return mt::make_mesh(pts, "triangle", tris);
}

// The checks every atlas passes: uv in the unit square, every triangle
// counter-clockwise in uv, parents in range, seams only where charts meet.
void expect_valid_atlas(const Mesh& rIn, const ParameterizeResult& rR) {
    const Mesh& m = rR.mMesh;
    ASSERT_TRUE(m.HasPointData(kUvName));
    const NDArray& uv = m.PointData(kUvName);
    const NDArray& parents = m.PointData(kParameterizeParentPointName);
    ASSERT_EQ(uv.Size(), 2 * m.NumPoints());
    EXPECT_EQ(m.NumPoints(), rIn.NumPoints() + static_cast<std::size_t>(rR.mNumSeamPoints));
    for (std::size_t i = 0; i < m.NumPoints(); ++i) {
        const double u = detail::read_double(uv, 2 * i), v = detail::read_double(uv, 2 * i + 1);
        EXPECT_GE(u, -1e-12);
        EXPECT_LE(u, 1.0 + 1e-12);
        EXPECT_GE(v, -1e-12);
        EXPECT_LE(v, 1.0 + 1e-12);
        const std::int64_t p = detail::read_int(parents, i);
        ASSERT_GE(p, 0);
        ASSERT_LT(static_cast<std::size_t>(p), rIn.NumPoints());
        if (i < rIn.NumPoints()) {
            EXPECT_EQ(p, static_cast<std::int64_t>(i));  // the first copy keeps its index
        }
        for (std::size_t k = 0; k < 3; ++k)
            EXPECT_EQ(detail::read_double(m.Points(), 3 * i + k),
                      detail::read_double(rIn.Points(), 3 * static_cast<std::size_t>(p) + k));
    }
    const NDArray& conn = m.Cells(0).Conn();
    std::size_t flipped = 0;
    for (std::size_t c = 0; c < m.Cells(0).NumCells(); ++c) {
        double s[3], t[3];
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t p = static_cast<std::size_t>(detail::read_int(conn, 3 * c + k));
            s[k] = detail::read_double(uv, 2 * p);
            t[k] = detail::read_double(uv, 2 * p + 1);
        }
        if (!((s[1] - s[0]) * (t[2] - t[0]) - (s[2] - s[0]) * (t[1] - t[0]) > 0.0))
            ++flipped;
    }
    EXPECT_EQ(static_cast<std::int64_t>(flipped), rR.mNumFlipped);
    EXPECT_GE(rR.mStretch, 1.0 - 1e-9);
    EXPECT_GT(rR.mPackingEfficiency, 0.0);
    EXPECT_LE(rR.mPackingEfficiency, 1.0 + 1e-12);
}

/// A hemisphere with two long ears, one disc: `Rings x Around` points.
Mesh prm_ears(int Rings = 30, int Around = 60) {
    std::vector<std::vector<double>> pts;
    const auto put = [&](double T, double Angle) {
        const double d[3] = {std::sin(T) * std::cos(Angle), std::sin(T) * std::sin(Angle),
                             std::cos(T)};
        double r = 1.0;
        for (const double side : {-0.6, 0.6}) {
            const double q =
                (d[0] - side) * (d[0] - side) + d[1] * d[1] + (d[2] - 0.8) * (d[2] - 0.8);
            r += 1.5 * std::exp(-q / 0.02);
        }
        pts.push_back({r * d[0], r * d[1], r * d[2]});
    };
    put(0.0, 0.0);
    for (int i = 1; i <= Rings; ++i)
        for (int j = 0; j < Around; ++j)
            put(0.5 * M_PI * i / Rings, 2.0 * M_PI * j / Around);
    const auto id = [&](int I, int J) {
        return static_cast<std::int64_t>(1 + (I - 1) * Around + J % Around);
    };
    std::vector<std::vector<std::int64_t>> tris;
    for (int j = 0; j < Around; ++j)
        tris.push_back({0, id(1, j), id(1, j + 1)});
    for (int i = 1; i < Rings; ++i)
        for (int j = 0; j < Around; ++j) {
            tris.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
            tris.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
        }
    return mt::make_mesh(pts, "triangle", tris);
}

/// @p N flat ellipses of many sizes and turns, a chart each.
Mesh prm_ellipses(int N) {
    std::vector<std::vector<double>> pts;
    std::vector<std::vector<std::int64_t>> tris;
    for (int c = 0; c < N; ++c) {
        const double a = 0.2 + 0.8 * ((c * 37) % 101) / 101.0;
        const double b = a * (0.3 + 0.7 * ((c * 53) % 97) / 97.0);
        const double turn = 0.1 * c;
        const auto first = static_cast<std::int64_t>(pts.size());
        pts.push_back({0.0, 0.0, 1.0 * c});
        for (int j = 0; j < 24; ++j) {
            const double x = a * std::cos(M_PI * j / 12), y = b * std::sin(M_PI * j / 12);
            pts.push_back({x * std::cos(turn) - y * std::sin(turn),
                           x * std::sin(turn) + y * std::cos(turn), 1.0 * c});
            tris.push_back({first, first + 1 + j, first + 1 + (j + 1) % 24});
        }
    }
    return mt::make_mesh(pts, "triangle", tris);
}

std::vector<double> prm_uv(const ParameterizeResult& rR) {
    const NDArray& uv = rR.mMesh.PointData(kUvName);
    return {uv.As<double>(), uv.As<double>() + uv.Size()};
}

/// Per chart the triangles' corners, for a separation check.
double prm_least_gap(const ParameterizeResult& rR) {
    const std::vector<double> uv = prm_uv(rR);
    const NDArray& chart = rR.mMesh.CellData(kParameterizeChartName, 0);
    std::vector<std::int64_t> of(uv.size() / 2, -1);
    for (std::size_t c = 0; c < chart.Size(); ++c)
        for (std::size_t k = 0; k < 3; ++k)
            of[static_cast<std::size_t>(detail::read_int(rR.mMesh.Cells(0).Conn(), 3 * c + k))] =
                detail::read_int(chart, c);
    double least = 1.0;
    for (std::size_t i = 0; i < of.size(); ++i)
        for (std::size_t j = 0; j < i; ++j)
            if (of[i] != of[j])
                least = std::min(least,
                                 std::hypot(uv[2 * i] - uv[2 * j], uv[2 * i + 1] - uv[2 * j + 1]));
    return least;
}

}  // namespace

TEST(Parameterize, SlimKeepsInOneChartWhatLscmCuts) {
    const Mesh ears = prm_ears();
    const ParameterizeResult cut = parameterize(ears, {});
    EXPECT_GE(cut.mNumCharts, 8);
    // Without a limit on the stretch the conformal map crushes the ears.
    ParameterizeOptions loose;
    loose.mMaxStretch = std::numeric_limits<double>::infinity();
    const ParameterizeResult crushed = parameterize(ears, loose);
    EXPECT_GT(crushed.mStretch, 4.0);

    ParameterizeOptions o;
    o.mMethod = ParameterizeMethod::Slim;
    const ParameterizeResult r = parameterize(ears, o);
    EXPECT_EQ(r.mNumCharts, 1);
    EXPECT_EQ(r.mNumFlipped, 0);
    EXPECT_EQ(r.mNumSeamPoints, 0);
    EXPECT_LT(r.mStretch, 2.0);
    EXPECT_LT(3.0 * r.mDistortion, crushed.mDistortion);
    expect_valid_atlas(ears, r);

    // More steps never raise the energy.
    o.mMaxStretch = std::numeric_limits<double>::infinity();
    o.mSlimIterations = 1;
    const double one = parameterize(ears, o).mDistortion;
    o.mSlimIterations = 60;
    const double sixty = parameterize(ears, o).mDistortion;
    EXPECT_GE(one, r.mDistortion);
    EXPECT_GE(r.mDistortion, sixty);
}

TEST(Parameterize, SlimLeavesAFlatDiscAlone) {
    ParameterizeOptions o;
    o.mMethod = ParameterizeMethod::Slim;
    const ParameterizeResult r = parameterize(disk(1.0, 6, {0.0, 0.0, 0.0}, "triangle"), o);
    EXPECT_NEAR(r.mDistortion, 1.0, 1e-9);
    EXPECT_NEAR(r.mStretch, 1.0, 1e-6);
}

TEST(Parameterize, SkylineFillsTheSquareBetter) {
    const Mesh many = prm_ellipses(150);
    ParameterizeOptions o;
    o.mPadding = 0.001;
    const ParameterizeResult shelf = parameterize(many, o);
    o.mPackMethod = PackMethod::Skyline;
    const ParameterizeResult skyline = parameterize(many, o);
    EXPECT_EQ(skyline.mNumCharts, 150);
    EXPECT_GT(skyline.mPackingEfficiency, 0.76);
    EXPECT_GT(skyline.mPackingEfficiency, shelf.mPackingEfficiency);
    expect_valid_atlas(many, skyline);
}

TEST(Parameterize, SkylineKeepsTheChartsApart) {
    const Mesh many = prm_ellipses(40);
    ParameterizeOptions o;
    o.mPadding = 0.01;
    o.mPackMethod = PackMethod::Skyline;
    const ParameterizeResult r = parameterize(many, o);
    // The gap in uv: 0.01 roots of the area, the atlas scaled by the root of the
    // efficiency over that area.
    EXPECT_GT(prm_least_gap(r), 0.999 * 0.01 * std::sqrt(r.mPackingEfficiency));
}

TEST(Parameterize, SkylineIsNeverWorseThanShelves) {
    for (const Mesh& m : {icosa_sphere(1.0, 3), prm_torus(), prm_ears(20, 40),
                          disk(1.0, 6, {0.0, 0.0, 0.0}, "triangle")}) {
        ParameterizeOptions o;
        const double shelf = parameterize(m, o).mPackingEfficiency;
        o.mPackMethod = PackMethod::Skyline;
        const ParameterizeResult r = parameterize(m, o);
        EXPECT_GE(r.mPackingEfficiency, shelf * (1.0 - 1e-12));
        expect_valid_atlas(m, r);
    }
}

TEST(Parameterize, SameOnEveryThreadCount) {
#if MESHIOPLUSPLUS_TEST_THREAD_SWEEP
    const int saved = mio_test::max_threads();
    for (const Mesh& m : {prm_ears(20, 40), prm_torus(), prm_ellipses(20)})
        for (const ParameterizeMethod method :
             {ParameterizeMethod::Lscm, ParameterizeMethod::Slim}) {
            ParameterizeOptions o;
            o.mMethod = method;
            o.mPackMethod = PackMethod::Skyline;
            mio_test::set_threads(1);
            const std::vector<double> ref = prm_uv(parameterize(m, o));
            for (int threads : {2, 4, 8}) {
                mio_test::set_threads(threads);
                EXPECT_EQ(prm_uv(parameterize(m, o)), ref);
            }
        }
    mio_test::set_threads(saved);
#endif
}

TEST(Parameterize, Names) {
    EXPECT_EQ(parameterize_method_from_name("slim"), ParameterizeMethod::Slim);
    EXPECT_EQ(parameterize_method_from_name("lscm"), ParameterizeMethod::Lscm);
    EXPECT_THROW(parameterize_method_from_name("abf"), std::invalid_argument);
    EXPECT_EQ(pack_method_from_name("skyline"), PackMethod::Skyline);
    EXPECT_EQ(pack_method_from_name("shelf"), PackMethod::Shelf);
    EXPECT_THROW(pack_method_from_name("tetris"), std::invalid_argument);
    ParameterizeOptions bad;
    bad.mMethod = ParameterizeMethod::Slim;
    bad.mSlimIterations = 0;
    EXPECT_THROW(parameterize(prm_ears(4, 8), bad), std::invalid_argument);
}

TEST(Parameterize, ADiscIsOneChartWithNoFlippedTriangle) {
    const Mesh disc = disk(1.0, 6, {0.0, 0.0, 0.0}, "triangle");
    const ParameterizeResult r = parameterize(disc, {});
    EXPECT_EQ(r.mNumCharts, 1);
    EXPECT_EQ(r.mNumFlipped, 0);
    EXPECT_EQ(r.mNumSeamPoints, 0);
    expect_valid_atlas(disc, r);
    // A flat disc flattens isometrically (up to the solver).
    EXPECT_LT(r.mStretch, 1.0 + 1e-6);
}

TEST(Parameterize, ASphereAndATorusGetAtlasesWithoutFlips) {
    const Mesh sphere = icosa_sphere(1.0, 3);
    const ParameterizeResult rs = parameterize(sphere, {});
    EXPECT_GE(rs.mNumCharts, 2);
    EXPECT_EQ(rs.mNumFlipped, 0);
    EXPECT_GT(rs.mNumSeamPoints, 0);
    expect_valid_atlas(sphere, rs);

    const Mesh ring = prm_torus();
    const ParameterizeResult rt = parameterize(ring, {});
    EXPECT_GE(rt.mNumCharts, 2);
    EXPECT_EQ(rt.mNumFlipped, 0);
    expect_valid_atlas(ring, rt);
}

TEST(Parameterize, ChartsAreRecordedAndDataRidesAlong) {
    Mesh sphere = icosa_sphere(1.0, 2);
    std::vector<std::vector<double>> h;
    for (std::size_t i = 0; i < sphere.NumPoints(); ++i)
        h.push_back({detail::read_double(sphere.Points(), 3 * i + 2)});
    sphere.AddPointData("h", mt::points_from(h));
    const ParameterizeResult r = parameterize(sphere, {});
    const Mesh& m = r.mMesh;
    const NDArray& hh = m.PointData("h");
    const NDArray& parents = m.PointData(kParameterizeParentPointName);
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        EXPECT_EQ(detail::read_double(hh, i),
                  detail::read_double(sphere.PointData("h"),
                                      static_cast<std::size_t>(detail::read_int(parents, i))));
    std::set<std::int64_t> charts;
    const NDArray& ids = m.CellData(kParameterizeChartName, 0);
    for (std::size_t c = 0; c < ids.Size(); ++c)
        charts.insert(detail::read_int(ids, c));
    EXPECT_EQ(static_cast<std::int64_t>(charts.size()), r.mNumCharts);
    // Deterministic.
    const ParameterizeResult again = parameterize(sphere, {});
    EXPECT_EQ(detail::read_double(again.mMesh.PointData(kUvName), 7),
              detail::read_double(m.PointData(kUvName), 7));
}

TEST(Parameterize, PaddingSeparatesCharts) {
    const Mesh sphere = icosa_sphere(1.0, 2);
    ParameterizeOptions tight;
    tight.mPadding = 0.0;
    ParameterizeOptions loose;
    loose.mPadding = 0.2;
    EXPECT_GT(parameterize(sphere, tight).mPackingEfficiency,
              parameterize(sphere, loose).mPackingEfficiency);
}

TEST(Parameterize, RefusesWhatIsNotATriangleSurface) {
    EXPECT_THROW(parameterize(box({1, 1, 1}), {}), std::invalid_argument);
    EXPECT_THROW(parameterize(disk(1.0, 4), {}), std::invalid_argument);  // quads
    ParameterizeOptions bad;
    bad.mPadding = -1.0;
    EXPECT_THROW(parameterize(disk(1.0, 4, {0.0, 0.0, 0.0}, "triangle"), bad),
                 std::invalid_argument);
    bad.mPadding = 0.02;
    bad.mMaxDepth = -1;
    EXPECT_THROW(parameterize(disk(1.0, 4, {0.0, 0.0, 0.0}, "triangle"), bad),
                 std::invalid_argument);
}
