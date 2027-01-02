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
// Sweep a surface into a volume or a curve into a surface, along a vector
// (extrude, roadmap 3.1.2) or around an axis (revolve, 3.1.3), on the layer
// sweep `boundary_layer` grows its layers with. See operations/extrude.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "../detail/sweep_topology.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {

namespace {

using detail::sweep_face_normal;
using detail::sweep_flip_face;
using detail::sweep_gather;
using detail::sweep_layers;
using detail::SweepPlan;
using detail::SweepProfile;
using detail::Vec3;

void ex_check_count(std::int64_t Layers, const std::string& rOp) {
    if (Layers < 1)
        throw std::invalid_argument("meshio++: " + rOp + ": num_layers must be at least 1");
}

}  // namespace

SweepResult extrude(const Mesh& rMesh, const ExtrudeOptions& rOptions) {
    const ExtrudeOptions& o = rOptions;
    const std::string op = "extrude";
    const Vec3 d = o.mDirection;
    for (const double c : d)
        if (!std::isfinite(c))
            throw std::invalid_argument("meshio++: extrude: the direction must be finite");
    const double dl = detail::vec3_norm(d);
    if (!(dl > 0.0))
        throw std::invalid_argument("meshio++: extrude: the direction must not be zero");
    if (!std::isfinite(o.mRatio) || !(o.mRatio > 0.0))
        throw std::invalid_argument("meshio++: extrude: ratio must be positive and finite");
    std::vector<double> t;  // level fractions, 1..L
    if (!o.mOffsets.empty()) {
        if (o.mRatio != 1.0)
            throw std::invalid_argument(
                "meshio++: extrude: give either offsets or a ratio, not both");
        if (o.mNumLayers != 1 && static_cast<std::size_t>(o.mNumLayers) != o.mOffsets.size())
            throw std::invalid_argument("meshio++: extrude: num_layers (" +
                                        std::to_string(o.mNumLayers) + ") differs from the " +
                                        std::to_string(o.mOffsets.size()) + " offsets");
        double prev = 0.0;
        for (const double v : o.mOffsets) {
            if (!std::isfinite(v) || !(v > prev))
                throw std::invalid_argument(
                    "meshio++: extrude: offsets must be positive and increasing");
            prev = v;
        }
        if (prev != 1.0)
            throw std::invalid_argument("meshio++: extrude: the last offset must be 1");
        t = o.mOffsets;
    } else {
        ex_check_count(o.mNumLayers, op);
        const int L = o.mNumLayers;
        for (int k = 1; k <= L; ++k) {
            if (o.mRatio == 1.0)
                t.push_back(static_cast<double>(k) / static_cast<double>(L));
            else
                t.push_back((std::pow(o.mRatio, k) - 1.0) / (std::pow(o.mRatio, L) - 1.0));
        }
        t.back() = 1.0;
    }
    const int L = static_cast<int>(t.size());
    const bool uniform = o.mOffsets.empty() && o.mRatio == 1.0;

    SweepResult res;
    SweepProfile pr = sweep_gather(rMesh, op);
    if (pr.mCurve) {
        for (std::size_t l = 0; l < pr.mLines.size(); ++l) {
            const Vec3 e = detail::vec3_sub(pr.Point(pr.mLines[l][1]), pr.Point(pr.mLines[l][0]));
            if (detail::vec3_norm(detail::vec3_cross(e, d)) <= 1e-9 * detail::vec3_norm(e) * dl)
                throw std::invalid_argument("meshio++: extrude: line " + std::to_string(l) +
                                            " is parallel to the direction (or has no length)");
        }
    } else {
        for (std::size_t f = 0; f < pr.mFaces.size(); ++f) {
            const Vec3 nrm = sweep_face_normal(pr, pr.mFaces[f]);
            const double s = detail::vec3_dot(nrm, d);
            if (std::abs(s) <= 1e-9 * detail::vec3_norm(nrm) * dl)
                throw std::invalid_argument("meshio++: extrude: face " + std::to_string(f) +
                                            " is parallel to the direction (or has no area)");
            if (s < 0.0) {
                sweep_flip_face(pr.mFaces[f]);
                ++res.mNumFlipped;
            }
        }
    }
    const std::size_t n = rMesh.NumPoints();
    SweepPlan plan;
    plan.mOp = op;
    plan.mLayers = L;
    plan.mOffsets.assign(n * static_cast<std::size_t>(L), 0.0);
    for (std::size_t p = 0; p < n; ++p)
        if (pr.mUsed[p])
            for (int k = 0; k < L; ++k)
                plan.mOffsets[p * static_cast<std::size_t>(L) + static_cast<std::size_t>(k)] =
                    t[static_cast<std::size_t>(k)];
    const std::vector<double>& xyz = pr.mXyz;
    // Uniform levels are computed as `x + (d k) / L`, the way `box` computes
    // its coordinates, so extruding `rectangle` gives `box` bit for bit.
    plan.mPlace = [&, uniform, L](std::size_t P, int K, double* pOut) {
        for (std::size_t c = 0; c < 3; ++c)
            pOut[c] = uniform
                          ? xyz[3 * P + c] + d[c] * static_cast<double>(K) / static_cast<double>(L)
                          : xyz[3 * P + c] + d[c] * t[static_cast<std::size_t>(K - 1)];
    };
    plan.mLayerName = kExtrudeLayerName;
    plan.mRecordLayers = o.mRecordLayers;
    plan.mFirstName = "bottom";
    plan.mLastName = "top";
    plan.mMaxCells = o.mMaxCells;
    sweep_layers(rMesh, pr, plan, res);
    return res;
}

SweepResult revolve(const Mesh& rMesh, const RevolveOptions& rOptions) {
    const RevolveOptions& o = rOptions;
    const std::string op = "revolve";
    Vec3 axis = o.mAxis;
    const Vec3 origin = o.mAxisPoint;
    for (std::size_t c = 0; c < 3; ++c)
        if (!std::isfinite(axis[c]) || !std::isfinite(origin[c]))
            throw std::invalid_argument("meshio++: revolve: the axis must be finite");
    const double al = detail::vec3_norm(axis);
    if (!(al > 0.0))
        throw std::invalid_argument("meshio++: revolve: the axis must not be zero");
    if (!std::isfinite(o.mTolerance) || o.mTolerance < 0.0)
        throw std::invalid_argument("meshio++: revolve: tolerance must be finite and non-negative");
    if (!std::isfinite(o.mAngle) || o.mAngle == 0.0 || std::abs(o.mAngle) > 360.0)
        throw std::invalid_argument(
            "meshio++: revolve: angle must be in (0, 360] degrees, either sign");
    ex_check_count(o.mNumLayers, op);
    const int L = o.mNumLayers;
    const bool full = std::abs(o.mAngle) == 360.0;
    if (full && L < 3)
        throw std::invalid_argument("meshio++: revolve: a full turn needs at least 3 steps");
    double angle = o.mAngle;
    if (angle < 0.0) {
        angle = -angle;
        for (double& c : axis)
            c = -c;
    }
    if (angle / L >= 180.0)
        throw std::invalid_argument("meshio++: revolve: each step must turn less than 180 degrees");
    for (double& c : axis)
        c /= al;

    SweepResult res;
    res.mFull = full;
    SweepProfile pr = sweep_gather(rMesh, op);
    const std::size_t n = rMesh.NumPoints();
    // On the axis: within the tolerance of the used points' bounding-box diagonal.
    Vec3 lo{0.0, 0.0, 0.0}, hi{0.0, 0.0, 0.0};
    bool any = false;
    for (std::size_t p = 0; p < n; ++p) {
        if (!pr.mUsed[p])
            continue;
        const Vec3 x = pr.Point(static_cast<std::int64_t>(p));
        for (std::size_t c = 0; c < 3; ++c) {
            lo[c] = any ? std::min(lo[c], x[c]) : x[c];
            hi[c] = any ? std::max(hi[c], x[c]) : x[c];
        }
        any = true;
    }
    const double tol = o.mTolerance * detail::vec3_norm(detail::vec3_sub(hi, lo));
    std::vector<char> on_axis(n, 0);
    const auto radial = [&](std::int64_t P) {
        const Vec3 r = detail::vec3_sub(pr.Point(P), origin);
        return detail::vec3_cross(axis,
                                  r);  // the motion at P; its length is the distance to the axis
    };
    for (std::size_t p = 0; p < n; ++p)
        if (pr.mUsed[p] && detail::vec3_norm(radial(static_cast<std::int64_t>(p))) <= tol) {
            on_axis[p] = 1;
            ++res.mNumOnAxis;
        }
    if (pr.mCurve) {
        std::int64_t on = 0;
        for (std::size_t l = 0; l < pr.mLines.size(); ++l) {
            const auto& r_l = pr.mLines[l];
            if (on_axis[static_cast<std::size_t>(r_l[0])] &&
                on_axis[static_cast<std::size_t>(r_l[1])]) {
                ++on;
                continue;
            }
            const Vec3 a = pr.Point(r_l[0]), b = pr.Point(r_l[1]);
            const Vec3 e = detail::vec3_sub(b, a);
            const Vec3 mid{0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])};
            const Vec3 m = detail::vec3_cross(axis, detail::vec3_sub(mid, origin));
            if (detail::vec3_norm(detail::vec3_cross(e, m)) <=
                1e-9 * detail::vec3_norm(e) * detail::vec3_norm(m))
                throw std::invalid_argument("meshio++: revolve: line " + std::to_string(l) +
                                            " moves along itself (or has no length)");
        }
        if (on > 0)
            throw std::invalid_argument("meshio++: revolve: " + std::to_string(on) +
                                        " line(s) lie on the axis and would sweep to nothing");
    } else {
        std::int64_t kept = 0;
        for (std::size_t f = 0; f < pr.mFaces.size(); ++f) {
            const Vec3 nrm = sweep_face_normal(pr, pr.mFaces[f]);
            const int k = pr.mFaces[f][3] >= 0 ? 4 : 3;
            int pos = 0, neg = 0;
            for (int i = 0; i < k; ++i) {
                const std::int64_t v = pr.mFaces[f][static_cast<std::size_t>(i)];
                if (on_axis[static_cast<std::size_t>(v)])
                    continue;
                const Vec3 m = radial(v);
                const double s = detail::vec3_dot(nrm, m);
                if (std::abs(s) <= 1e-9 * detail::vec3_norm(nrm) * detail::vec3_norm(m))
                    continue;
                (s > 0.0 ? pos : neg) += 1;
            }
            if (pos > 0 && neg > 0)
                throw std::invalid_argument("meshio++: revolve: face " + std::to_string(f) +
                                            " crosses the axis");
            if (pos == 0 && neg == 0)
                throw std::invalid_argument("meshio++: revolve: face " + std::to_string(f) +
                                            " turns within its own plane (or has no area)");
            if (neg > 0) {
                sweep_flip_face(pr.mFaces[f]);
                ++res.mNumFlipped;
            } else {
                ++kept;
            }
        }
        // Faces turned both ways lie on both sides of the axis: past half a
        // turn, each side sweeps through the other.
        if (kept > 0 && res.mNumFlipped > 0) {
            if (angle > 180.0)
                throw std::invalid_argument(
                    "meshio++: revolve: the profile lies on both sides of the axis, so a turn "
                    "of more than 180 degrees would sweep it through itself");
            res.mWarnings.emplace_back("the profile lies on both sides of the axis");
        }
    }
    SweepPlan plan;
    plan.mOp = op;
    plan.mLayers = L;
    plan.mPeriodic = full;
    plan.mCollapsedEdgeWedges = true;
    plan.mOffsets.assign(n * static_cast<std::size_t>(L), 0.0);
    for (std::size_t p = 0; p < n; ++p)
        if (pr.mUsed[p] && !on_axis[p])
            for (int k = 0; k < L; ++k)
                plan.mOffsets[p * static_cast<std::size_t>(L) + static_cast<std::size_t>(k)] =
                    k + 1;
    const double rad = angle * std::numbers::pi / 180.0;
    std::vector<std::array<double, 16>> rot;
    for (int k = 1; k <= L; ++k)
        rot.push_back(transform_rotation(axis[0], axis[1], axis[2], rad * k / L).mMatrix);
    const std::vector<double>& xyz = pr.mXyz;
    plan.mPlace = [&](std::size_t P, int K, double* pOut) {
        const auto& m = rot[static_cast<std::size_t>(K - 1)];
        const double r[3] = {xyz[3 * P] - origin[0], xyz[3 * P + 1] - origin[1],
                             xyz[3 * P + 2] - origin[2]};
        for (std::size_t c = 0; c < 3; ++c)
            pOut[c] = origin[c] + m[c * 4] * r[0] + m[c * 4 + 1] * r[1] + m[c * 4 + 2] * r[2];
    };
    plan.mLayerName = kRevolveLayerName;
    plan.mRecordLayers = o.mRecordLayers;
    plan.mFirstName = "start";
    plan.mLastName = "end";
    plan.mMaxCells = o.mMaxCells;
    sweep_layers(rMesh, pr, plan, res);
    return res;
}

}  // namespace meshioplusplus
