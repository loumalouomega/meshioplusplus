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
#pragma once

/**
 * @file hole_fixtures.hpp
 * @brief Drilled plates for `recognize_holes`' tests, generated in code: a
 * rectangular plate with stepped holes and round bosses, optionally moved,
 * scaled and with its triangles shuffled, segmented and fitted like a scan.
 */

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/segment.hpp"

namespace holefix {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;

struct Step {
    double mRadius, mDepth;
};

/// A hole drilled from the top. With `mThrough` the last step's depth is ignored.
struct Hole {
    double mX, mY;
    std::vector<Step> mSteps;
    bool mThrough = true;
};

/// A round boss standing on the top.
struct Boss {
    double mX, mY, mRadius, mHeight;
};

struct Plate {
    double mW = 60.0, mH = 40.0, mT = 5.0;
    std::vector<Hole> mHoles;
    std::vector<Boss> mBosses;
    int mSegments = 32;
};

/// How a plate is presented: scaled, then turned about a skew axis and moved.
struct Pose {
    double mScale = 1.0;
    double mAngle = 0.0;
    std::array<double, 3> mShift{0.0, 0.0, 0.0};

    std::array<double, 3> Apply(std::array<double, 3> P) const {
        const double k[3] = {2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0};
        const double c = std::cos(mAngle), s = std::sin(mAngle);
        for (double& v : P)
            v *= mScale;
        const double d = k[0] * P[0] + k[1] * P[1] + k[2] * P[2];
        const double x[3] = {k[1] * P[2] - k[2] * P[1], k[2] * P[0] - k[0] * P[2],
                             k[0] * P[1] - k[1] * P[0]};
        std::array<double, 3> q{};
        for (std::size_t j = 0; j < 3; ++j)
            q[j] = P[j] * c + x[j] * s + k[j] * d * (1.0 - c) + mShift[j];
        return q;
    }
};

using Loop = std::vector<std::array<double, 2>>;

/// Triangles collected by coordinates and welded.
class Soup {
public:
    void Add(const std::array<double, 3>& rA, const std::array<double, 3>& rB,
             const std::array<double, 3>& rC) {
        for (const auto* p : {&rA, &rB, &rC})
            mTris.push_back(Node(*p));
    }

    /// A flat face with holes at height `Z`, seen from above when `Up`.
    void Face(const std::vector<Loop>& rLoops, double Z, bool Up) {
        const Mesh m = meshioplusplus::triangulate_polygon_2d(rLoops);
        const double* x = m.Points().As<double>();
        const auto cells = m.Cells(0);
        const NDArray& conn = cells.Conn();
        for (std::size_t t = 0; t < cells.NumCells(); ++t) {
            std::array<std::array<double, 3>, 3> p{};
            for (std::size_t k = 0; k < 3; ++k) {
                const auto v =
                    static_cast<std::size_t>(meshioplusplus::detail::read_int(conn, 3 * t + k));
                p[k] = {x[3 * v], x[3 * v + 1], Z};
            }
            const double area = (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) -
                                (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]);
            if ((area > 0.0) == Up)
                Add(p[0], p[1], p[2]);
            else
                Add(p[0], p[2], p[1]);
        }
    }

    /// The side of a prism over `rLoop` (counter-clockwise), its normal away
    /// from the loop's inside when `Outward`.
    void Wall(const Loop& rLoop, double Low, double High, bool Outward, int Rows = 1) {
        for (int r = 0; r < Rows; ++r) {
            const double a = r == 0 ? Low : Low + (High - Low) * r / Rows;
            const double b = r + 1 == Rows ? High : Low + (High - Low) * (r + 1) / Rows;
            for (std::size_t i = 0; i < rLoop.size(); ++i) {
                const auto &p = rLoop[i], &q = rLoop[(i + 1) % rLoop.size()];
                const std::array<double, 3> pa{p[0], p[1], a}, qa{q[0], q[1], a};
                const std::array<double, 3> pb{p[0], p[1], b}, qb{q[0], q[1], b};
                if (Outward) {
                    Add(pa, qa, qb);
                    Add(pa, qb, pb);
                } else {
                    Add(pa, qb, qa);
                    Add(pa, pb, qb);
                }
            }
        }
    }

    /// The triangles as a mesh; a `Seed` shuffles them, their first corners and
    /// the points.
    Mesh Build(const Pose& rPose, std::uint64_t Seed = 0) const {
        const std::size_t n = mTris.size() / 3, np = mXyz.size();
        std::vector<std::size_t> tri(n), pt(np);
        for (std::size_t i = 0; i < n; ++i)
            tri[i] = i;
        for (std::size_t i = 0; i < np; ++i)
            pt[i] = i;
        std::uint64_t state = Seed;
        const auto next = [&state](std::size_t N) {
            state = state * 6364136223846793005ull + 1442695040888963407ull;
            return static_cast<std::size_t>((state >> 33) % N);
        };
        if (Seed != 0) {
            for (std::size_t i = n; i > 1; --i)
                std::swap(tri[i - 1], tri[next(i)]);
            for (std::size_t i = np; i > 1; --i)
                std::swap(pt[i - 1], pt[next(i)]);
        }
        NDArray points = NDArray::Uninit(DType::Float64, {np, 3});
        for (std::size_t i = 0; i < np; ++i) {
            const std::array<double, 3> q = rPose.Apply(mXyz[i]);
            for (std::size_t j = 0; j < 3; ++j)
                points.As<double>()[3 * pt[i] + j] = q[j];
        }
        NDArray conn = NDArray::Uninit(DType::Int64, {n, 3});
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t turn = Seed != 0 ? next(3) : 0;
            for (std::size_t k = 0; k < 3; ++k)
                conn.As<std::int64_t>()[3 * i + k] =
                    static_cast<std::int64_t>(pt[mTris[3 * tri[i] + (k + turn) % 3]]);
        }
        Mesh m;
        m.AssignPoints(std::move(points));
        m.AddCellBlock("triangle", std::move(conn));
        return m;
    }

private:
    std::size_t Node(const std::array<double, 3>& rP) {
        std::array<long long, 3> key{};
        for (std::size_t j = 0; j < 3; ++j)
            key[j] = std::llround(rP[j] * 1e7);
        const auto at = mIndex.emplace(key, mXyz.size());
        if (at.second)
            mXyz.push_back(rP);
        return at.first->second;
    }
    std::vector<std::array<double, 3>> mXyz;
    std::map<std::array<long long, 3>, std::size_t> mIndex;
    std::vector<std::size_t> mTris;
};

inline Loop circle(double X, double Y, double R, int N) {
    Loop out;
    for (int i = 0; i < N; ++i) {
        const double a = 2.0 * 3.14159265358979323846 * i / N;
        out.push_back({X + R * std::cos(a), Y + R * std::sin(a)});
    }
    return out;
}

/// The closed skin of a drilled plate, its bottom at z = 0.
inline Mesh plate_skin(const Plate& rPlate, const Pose& rPose = {}, std::uint64_t Seed = 0) {
    const double t = rPlate.mT;
    const Loop outline{{0.0, 0.0}, {rPlate.mW, 0.0}, {rPlate.mW, rPlate.mH}, {0.0, rPlate.mH}};
    std::vector<Loop> top{outline}, bottom{outline};
    Soup s;
    s.Wall(outline, 0.0, t, true);
    for (const Hole& h : rPlate.mHoles) {
        double z = t;
        for (std::size_t k = 0; k < h.mSteps.size(); ++k) {
            const bool last = k + 1 == h.mSteps.size();
            const Loop c = circle(h.mX, h.mY, h.mSteps[k].mRadius, rPlate.mSegments);
            const double low = last && h.mThrough ? 0.0 : z - h.mSteps[k].mDepth;
            if (k == 0)
                top.push_back(c);
            s.Wall(c, low, z, false, 2);
            if (!last)
                s.Face({c, circle(h.mX, h.mY, h.mSteps[k + 1].mRadius, rPlate.mSegments)}, low,
                       true);
            else if (h.mThrough)
                bottom.push_back(c);
            else
                s.Face({c}, low, true);
            z = low;
        }
    }
    for (const Boss& b : rPlate.mBosses) {
        const Loop c = circle(b.mX, b.mY, b.mRadius, rPlate.mSegments);
        top.push_back(c);
        s.Wall(c, t, t + b.mHeight, true, 2);
        s.Face({c}, t + b.mHeight, true);
    }
    s.Face(top, t, true);
    s.Face(bottom, 0.0, false);
    return s.Build(rPose, Seed);
}

/// `segment` by angles and `fit_primitives` at `1e-5` of the diagonal.
inline Mesh fitted(const Mesh& rSkin) {
    meshioplusplus::FitPrimitivesOptions fo;
    fo.mTolerance = 1e-5;
    return meshioplusplus::fit_primitives(meshioplusplus::segment(rSkin).mMesh, fo).mMesh;
}

inline Hole through(double X, double Y, double R = 3.0) {
    return {X, Y, {{R, 0.0}}, true};
}

/// Six through holes on a 3 x 2 grid of pitch 20 x 16.
inline Plate grid_plate() {
    Plate p;
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < 3; ++i)
            p.mHoles.push_back(through(10.0 + 20.0 * i, 12.0 + 16.0 * j));
    return p;
}

/// `n` through holes on a circle of radius 14 about (30, 20), from `Phase` radians.
inline Plate circle_plate(int N, double Phase = 0.2) {
    Plate p;
    for (int i = 0; i < N; ++i) {
        const double a = Phase + 2.0 * 3.14159265358979323846 * i / N;
        p.mHoles.push_back(through(30.0 + 14.0 * std::cos(a), 20.0 + 14.0 * std::sin(a)));
    }
    return p;
}

}  // namespace holefix
