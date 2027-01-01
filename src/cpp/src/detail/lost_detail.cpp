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
// Project includes (private, not installed)
#include "lost_detail.hpp"

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>

// Project includes (private, not installed)
#include "bucket_build.hpp"
#include "exact_weld.hpp"
#include "mesh_from_soup.hpp"
#include "surface_rings.hpp"
#include "surface_topology.hpp"
#include "union_find.hpp"

// Project includes
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/bucket_table.hpp"
#include "meshioplusplus/detail/spatial_hash.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus::detail {

namespace {

// Less of the skin than that is a tip cut off, not a part.
constexpr double kLdtShare = 1e-3;

constexpr const char* kLdtFar = " of the skin is further than a cell (";
constexpr const char* kLdtHoles = "holes through the solid: ";
constexpr const char* kLdtAll = "nothing is left of the skin: ";

// The surface as a mesh whose coincident points are one.
Mesh ldt_welded(const LostDetailSurface& rSurface) {
    std::vector<double> flat;
    flat.reserve(3 * rSurface.mrPoints.size());
    for (const Vec3& r_p : rSurface.mrPoints)
        flat.insert(flat.end(), r_p.begin(), r_p.end());
    const ExactWeld weld =
        exact_weld(flat.data(), rSurface.mrPoints.size(), 3, ExactWeldMode::Values);
    std::vector<Vec3> points;
    points.reserve(weld.NumIds());
    for (const std::size_t row : weld.mFirstRow)
        points.push_back(rSurface.mrPoints[row]);
    std::vector<std::array<std::int64_t, 3>> triangles = rSurface.mrTriangles;
    for (auto& r_t : triangles)
        for (std::int64_t& r_v : r_t)
            r_v = weld.mIdOfRow[static_cast<std::size_t>(r_v)];
    return mesh_from_soup(points, triangles, "triangle");
}

// Of a closed surface of triangles without a point on two sheets: four times its parts
// less four times its genus, which is twice its points less its triangles; and its parts.
std::array<std::int64_t, 2> ldt_counts(const LostDetailSurface& rSurface) {
    UnionFind<std::int64_t> parts(rSurface.mrPoints.size());
    std::vector<std::uint8_t> used(rSurface.mrPoints.size(), 0);
    std::int64_t points = 0, joined = 0;
    for (const auto& r_t : rSurface.mrTriangles) {
        for (const std::int64_t v : r_t) {
            std::uint8_t& r_used = used[static_cast<std::size_t>(v)];
            points += r_used == 0 ? 1 : 0;
            r_used = 1;
        }
        joined += parts.Unite(r_t[0], r_t[1]) ? 1 : 0;
        joined += parts.Unite(r_t[0], r_t[2]) ? 1 : 0;
    }
    return {2 * points - static_cast<std::int64_t>(rSurface.mrTriangles.size()), points - joined};
}

// The genus of all parts together, where they are closed and manifold.
std::optional<std::int64_t> ldt_genus(const LostDetailSurface& rSurface) {
    const Mesh welded = ldt_welded(rSurface);
    const SurfaceTopology topology = build_surface_topology(
        surface_rings(welded, std::vector<std::uint8_t>(rSurface.mrTriangles.size(), 1),
                      "lost_detail: "),
        welded.NumPoints());
    if (topology.mComponents.empty())
        return std::nullopt;
    std::int64_t genus = 0;
    for (const SurfaceComponent& r_part : topology.mComponents) {
        if (!r_part.IsClosed())
            return std::nullopt;
        genus += (2 - r_part.EulerCharacteristic()) / 2;
    }
    return genus;
}

// The boundary's points by the cells of a grid so fine that two in one are within `Cell`.
class LdtNear {
public:
    LdtNear(const LostDetailSurface& rBoundary, double Cell) : mCell(Cell), mEdge(0.57 * Cell) {
        std::vector<std::uint8_t> used(rBoundary.mrPoints.size(), 0);
        for (const auto& r_t : rBoundary.mrTriangles)
            for (const std::int64_t v : r_t)
                used[static_cast<std::size_t>(v)] = 1;
        const auto count =
            static_cast<std::size_t>(std::count(used.begin(), used.end(), std::uint8_t{1}));
        mPoints.reserve(count);
        std::vector<GridKey> keys;
        keys.reserve(count);
        for (std::size_t v = 0; v < used.size(); ++v)
            if (used[v] != 0) {
                mPoints.push_back(rBoundary.mrPoints[v]);
                keys.push_back(KeyOf(mPoints.back()));
            }
        mTable = build_bucket_table(mEdge, keys, keys);
    }
    // Whether one of them is within `Cell`.
    bool Has(const Vec3& rP) const {
        const GridKey at = KeyOf(rP);
        BucketView ids(nullptr, 0);
        if (mTable.Find(at, ids))
            return true;
        for (std::int64_t i = -1; i <= 1; ++i)
            for (std::int64_t j = -1; j <= 1; ++j)
                for (std::int64_t k = -1; k <= 1; ++k) {
                    if (!mTable.Find({at.x + i, at.y + j, at.z + k}, ids))
                        continue;
                    for (const auto v : ids) {
                        const Vec3 way = vec3_sub(mPoints[static_cast<std::size_t>(v)], rP);
                        if (vec3_dot(way, way) <= mCell * mCell)
                            return true;
                    }
                }
        return false;
    }

private:
    GridKey KeyOf(const Vec3& rP) const {
        return {grid_quantize(rP[0], mEdge), grid_quantize(rP[1], mEdge),
                grid_quantize(rP[2], mEdge)};
    }
    double mCell, mEdge;
    std::vector<Vec3> mPoints;
    BucketTable mTable;
};

std::string ldt_number(double Value, const char* pFormat) {
    char text[64];
    snprintf_c(text, sizeof text, pFormat, Value);
    return text;
}

}  // namespace

LostDetail lost_detail(const LostDetailSurface& rSkin, const LostDetailSurface& rBoundary,
                       double Cell) {
    LostDetail out;
    if (rSkin.mrTriangles.empty())
        return out;
    if (rBoundary.mrTriangles.empty()) {
        out.mShare = 1.0;
        out.mNothing = true;
        return out;
    }
    const LdtNear near(rBoundary, Cell);
    std::vector<Vec3> centres;  // of the triangles that need a closer look
    std::vector<double> areas;
    double whole = 0.0;
    for (const auto& r_t : rSkin.mrTriangles) {
        const Vec3 &a = rSkin.mrPoints[static_cast<std::size_t>(r_t[0])],
                   &b = rSkin.mrPoints[static_cast<std::size_t>(r_t[1])],
                   &c = rSkin.mrPoints[static_cast<std::size_t>(r_t[2])];
        const Vec3 n = vec3_cross(vec3_sub(b, a), vec3_sub(c, a));
        const double area = std::sqrt(vec3_dot(n, n));
        const Vec3 centre = vec3_scale(vec3_add(a, vec3_add(b, c)), 1.0 / 3.0);
        whole += area;
        if (!near.Has(centre)) {
            centres.push_back(centre);
            areas.push_back(area);
        }
    }
    if (!centres.empty()) {
        const TriangleSoup soup = build_triangle_soup(
            mesh_from_soup(rBoundary.mrPoints, rBoundary.mrTriangles, "triangle"), "");
        const DistanceQuery query = build_distance_query(soup, {});
        const std::vector<ClosestPointHit> hits = query_closest_points(query, centres);
        double lost = 0.0;
        for (std::size_t t = 0; t < hits.size(); ++t)
            if (hits[t].mDistance > Cell) {
                lost += areas[t];
                out.mFarthest = std::max(out.mFarthest, hits[t].mDistance);
            }
        out.mShare = whole > 0.0 ? lost / whole : 0.0;
    }
    const auto skin = ldt_counts(rSkin), mesh = ldt_counts(rBoundary);
    if (skin[0] - 4 * skin[1] != mesh[0] - 4 * mesh[1]) {
        out.mSkinGenus = ldt_genus(rSkin);
        if (out.mSkinGenus)
            out.mMeshGenus = ldt_genus(rBoundary);
    }
    return out;
}

std::vector<std::string> lost_detail_warnings(const LostDetail& rLost, double Cell) {
    std::vector<std::string> out;
    if (rLost.mNothing)
        out.push_back(kLdtAll + std::string("it is thinner than the cells (") +
                      ldt_number(Cell, "%.3g") + ") everywhere; smaller cells keep it");
    else if (rLost.mShare >= kLdtShare)
        out.push_back(
            ldt_number(100.0 * rLost.mShare, "%.3g") + "%" + kLdtFar + ldt_number(Cell, "%.3g") +
            ") from the mesh, up to " + ldt_number(rLost.mFarthest, "%.3g") +
            ": parts thinner than the cells were left out, or narrow gaps filled; smaller "
            "cells keep them");
    if (rLost.mSkinGenus && rLost.mMeshGenus && *rLost.mSkinGenus != *rLost.mMeshGenus)
        out.push_back(kLdtHoles + std::to_string(*rLost.mMeshGenus) + " in the mesh, " +
                      std::to_string(*rLost.mSkinGenus) +
                      " in the skin: walls closer than a cell were joined, or holes narrower than "
                      "one closed; smaller cells keep them apart");
    return out;
}

bool is_lost_detail_warning(const std::string& rWarning) {
    return rWarning.find(kLdtFar) != std::string::npos ||
           rWarning.find(kLdtHoles) != std::string::npos ||
           rWarning.find(kLdtAll) != std::string::npos;
}

}  // namespace meshioplusplus::detail
