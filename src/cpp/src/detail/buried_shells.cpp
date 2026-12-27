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
// See buried_shells.hpp for the contract.

// System includes
#include <algorithm>

// Project includes (private, not installed)
#include "buried_shells.hpp"
#include "geometry_utils.hpp"
#include "union_find.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

double soup_winding_sign(const TriangleSoup& rSoup) {
    const double volume = GeometryUtils::ClosedSurfaceVolume(
        rSoup.NumTriangles(),
        [&](std::size_t T) {
            const Vec3* c = &rSoup.mCorners[3 * T];
            return std::array<Vec3, 3>{c[0], c[1], c[2]};
        },
        Vec3{0.0, 0.0, 0.0}, true);
    return volume < 0.0 ? -1.0 : 1.0;
}

Vec3 soup_beside(const TriangleSoup& rSoup, std::size_t Triangle, double Inward,
                 const BuriedShellsSpec& rSpec) {
    const Vec3* corner = &rSoup.mCorners[3 * Triangle];
    const Vec3 &a = corner[0], &b = corner[1], &c = corner[2];
    const Vec3 centroid = vec3_scale(vec3_add(vec3_add(a, b), c), 1.0 / 3.0);
    const Vec3 n = vec3_cross(vec3_sub(b, a), vec3_sub(c, a));
    const double edge =
        std::min({vec3_norm(vec3_sub(b, a)), vec3_norm(vec3_sub(c, b)), vec3_norm(vec3_sub(a, c))});
    if (!(vec3_norm(n) > 0.0))
        return centroid;
    return vec3_sub(
        centroid, vec3_scale(vec3_normalize(n), Inward * rSpec.mWindingSign *
                                                    std::max(1e-3 * edge, 1e-9 * rSpec.mDiagonal)));
}

std::vector<std::uint8_t> buried_triangles(const TriangleSoup& rSoup,
                                           const std::vector<std::array<std::int64_t, 3>>& rTris,
                                           std::size_t NumPoints, const TriBvh* pBvh,
                                           const BuriedShellsSpec& rSpec) {
    const std::size_t nt = rTris.size();
    UnionFind<std::int64_t> shells(NumPoints);
    for (const auto& t : rTris) {
        shells.Unite(t[0], t[1]);
        shells.Unite(t[0], t[2]);
    }
    std::vector<std::size_t> shell(nt);
    parallel_for_bw(nt, [&](std::size_t t) {
        std::int64_t at = rTris[t][0];
        while (shells.Parent(static_cast<std::size_t>(at)) != at)
            at = shells.Parent(static_cast<std::size_t>(at));
        shell[t] = static_cast<std::size_t>(at);
    });
    if (std::all_of(shell.begin(), shell.end(), [&](std::size_t s) { return s == shell[0]; }))
        return {};
    TriBvh own;
    if (pBvh == nullptr) {
        own = build_tri_bvh(rSoup);
        pBvh = &own;
    }
    // One triangle of each shell first: most have the outside beside it.
    std::vector<std::uint8_t> buried(NumPoints, 1), seen(NumPoints, 0);
    const auto probe = [&](const std::vector<std::size_t>& rOf) {
        std::vector<Vec3> beside(2 * rOf.size());
        for (std::size_t k = 0; k < rOf.size(); ++k) {
            beside[2 * k] = soup_beside(rSoup, rOf[k], 1.0, rSpec);
            beside[2 * k + 1] = soup_beside(rSoup, rOf[k], -1.0, rSpec);
        }
        const std::vector<double> w = fast_windings(*pBvh, beside, rSpec.mBeta);
        for (std::size_t k = 0; k < w.size(); ++k)
            if (!(rSpec.mWindingSign * w[k] > rSpec.mThreshold))
                buried[shell[rOf[k / 2]]] = 0;
    };
    std::vector<std::size_t> of;
    for (std::size_t t = 0; t < nt; ++t)
        if (seen[shell[t]] == 0) {
            seen[shell[t]] = 1;
            of.push_back(t);
        }
    probe(of);
    of.clear();
    for (std::size_t t = 0; t < nt; ++t)
        if (buried[shell[t]])
            of.push_back(t);
    if (of.empty())
        return {};
    probe(of);
    std::vector<std::uint8_t> drop(nt, 0);
    bool any = false;
    for (std::size_t t = 0; t < nt; ++t) {
        drop[t] = buried[shell[t]];
        any = any || drop[t] != 0;
    }
    if (!any)
        drop.clear();
    return drop;
}

void soup_drop_triangles(TriangleSoup& rSoup, const std::vector<std::uint8_t>& rDrop) {
    std::size_t to = 0;
    for (std::size_t t = 0; t < rDrop.size(); ++t) {
        if (rDrop[t] != 0)
            continue;
        for (std::size_t k = 0; k < 3; ++k)
            rSoup.mCorners[3 * to + k] = rSoup.mCorners[3 * t + k];
        rSoup.mSourceCell[to] = rSoup.mSourceCell[t];
        rSoup.mVertices[to++] = rSoup.mVertices[t];
    }
    rSoup.mCorners.resize(3 * to);
    rSoup.mSourceCell.resize(to);
    rSoup.mVertices.resize(to);
}

}  // namespace meshioplusplus::detail
