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
 * @file detail/polygon_clip.hpp
 * @brief The Sutherland-Hodgman half-space clip of a vertex ring, shared by
 * `conservative_interpolate` (triangle and tetrahedron overlaps) and
 * `mortar_interface` (facet pairs in a tangent plane).
 *
 * A **core-private** header (doc/common_utilities.md).
 */

// System includes
#include <cmath>
#include <cstddef>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

// Sutherland-Hodgman clip of a (planar or non-planar-but-convex) vertex ring
// against the half-space {p : dot(p - planePoint, planeNormal) <= 0}, i.e.
// "inside" is the non-positive side. Every newly interpolated (on-plane)
// vertex is additionally appended to *pNewPts when it is not null -- the
// mechanism the 3D tetra-tetra clip uses to collect the chord bounding its
// new capping face. Works unmodified for the 2D triangle-triangle clip too
// (called with pNewPts == nullptr there, since a planar 2D clip needs no
// capping step).
//
// The ring `pPoly[0, n)` is clipped into `rOut` (cleared first, never aliasing
// the input), so a caller reuses its buffers across clips.
inline void clip_ring(const Vec3* pPoly, std::size_t n, const Vec3& rPlanePoint,
                    const Vec3& rPlaneNormal, std::vector<Vec3>& rOut,
                    std::vector<Vec3>* pNewPts, double EpsSide = 0.0) {
    rOut.clear();
    if (n == 0)
        return;
    const Vec3* rPoly = pPoly;
    std::vector<Vec3>& out = rOut;
    auto s = [&](const Vec3& p) {
        return vec3_dot(vec3_sub(p, rPlanePoint), rPlaneNormal);
    };
    // A vertex within EpsSide of the plane is ON it, and on-plane counts as
    // inside. The 3D clip's capping step classifies with the same tolerance;
    // a vertex that is on the plane up to rounding (a coordinate like 1/3)
    // but clipped here as outside left a sliver with no cap over it.
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& cur = rPoly[i];
        const Vec3& prev = rPoly[(i + n - 1) % n];
        const double s_cur = s(cur);
        const double s_prev = s(prev);
        const bool cur_in = s_cur <= EpsSide;
        const bool prev_in = s_prev <= EpsSide;
        if (cur_in != prev_in) {
            // The inside end of the crossing edge: when it lies on the plane
            // it IS the crossing point (interpolating would overshoot it).
            const Vec3& in_end = cur_in ? cur : prev;
            const double s_in = cur_in ? s_cur : s_prev;
            const Vec3 ip =
                std::abs(s_in) <= EpsSide
                    ? in_end
                    : vec3_add(prev, vec3_scale(vec3_sub(cur, prev),
                                                                s_prev / (s_prev - s_cur)));
            out.push_back(ip);
            if (pNewPts != nullptr)
                pNewPts->push_back(ip);
        }
        if (cur_in)
            out.push_back(cur);
    }
}

}  // namespace meshioplusplus::detail
