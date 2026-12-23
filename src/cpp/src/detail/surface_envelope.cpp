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

// System includes
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <utility>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/point_triangle.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/sdf.hpp"

// Project includes (private, not installed)
#include "surface_distance_internal.hpp"
#include "surface_envelope.hpp"
#include "tet_remesh.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

Mesh senv_mesh(const std::vector<double>& rXyz,
               const std::vector<std::array<std::int64_t, 3>>& rTris) {
    Mesh m;
    NDArray pts = NDArray::Uninit(DType::Float64, {rXyz.size() / 3, 3});
    std::copy(rXyz.begin(), rXyz.end(), pts.As<double>());
    m.AssignPoints(std::move(pts));
    NDArray conn = NDArray::Uninit(DType::Int64, {rTris.size(), 3});
    std::int64_t* c = conn.As<std::int64_t>();
    for (std::size_t i = 0; i < rTris.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            c[i * 3 + k] = rTris[i][k];
    m.AddCellBlock(cell_type_name(CellType::Triangle), std::move(conn));
    return m;
}

double senv_distance_sq(const Vec3& rP, const std::vector<FaceCorners>& rFaces) {
    double best = std::numeric_limits<double>::infinity();
    for (const FaceCorners& f : rFaces)
        best = std::min(best, closest_point_on_triangle(rP, f[0], f[1], f[2]).mDistanceSq);
    return best;
}

// How many pieces an edge of this length is sampled in.
int senv_pieces(double Length, double Spacing) {
    if (!(Spacing > 0.0) || !(Length > 2.0 * Spacing))
        return 2;
    return static_cast<int>(std::min(8.0, std::ceil(Length / Spacing)));
}

}  // namespace

void SurfaceEnvelope::Build(std::vector<Vec3> Points,
                            std::vector<std::array<std::int64_t, 3>> Triangles,
                            std::vector<std::int32_t> Patch, double Bound, double Diagonal,
                            double Spacing) {
    mSoup = TriangleSoup{};
    mSamples.clear();
    mQuery.reset();
    mGrid.reset();
    mBound = Bound;
    mTriangles = std::move(Triangles);
    mPatch = std::move(Patch);
    mSoup.mPoints = std::move(Points);
    if (mTriangles.empty())
        return;
    const auto point = [&](std::int64_t V) -> const Vec3& {
        return mSoup.mPoints[static_cast<std::size_t>(V)];
    };
    for (std::size_t f = 0; f < mTriangles.size(); ++f) {
        for (const std::int64_t v : mTriangles[f])
            mSoup.mCorners.push_back(point(v));
        mSoup.mVertices.push_back(mTriangles[f]);
        mSoup.mSourceCell.push_back(static_cast<std::int64_t>(f));
    }
    SurfaceDistanceOptions so;
    so.mWatertightCheck = SdfWatertightCheck::Off;
    mQuery = std::make_unique<DistanceQuery>(build_distance_query(mSoup, so));

    // reverse samples: centroids, edge midpoints and every used vertex
    std::vector<std::uint8_t> used(mSoup.mPoints.size(), 0);
    std::vector<std::uint64_t> edges;
    double edge_sum = 0.0;
    for (const auto& t : mTriangles) {
        Vec3 c{0.0, 0.0, 0.0};
        double longest = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            used[static_cast<std::size_t>(t[i])] = 1;
            c = vec3_add(c, point(t[i]));
            edges.push_back(edge_key64(t[i], t[(i + 1) % 3]));
            longest = std::max(longest, vec3_norm(vec3_sub(point(t[(i + 1) % 3]), point(t[i]))));
        }
        mSamples.push_back(vec3_scale(c, 1.0 / 3.0));
        const int n = senv_pieces(longest, Spacing);
        for (int i = 1; n > 2 && i < n; ++i)
            for (int j = 1; i + j < n; ++j) {
                const double u = static_cast<double>(i) / n, v = static_cast<double>(j) / n;
                mSamples.push_back(vec3_add(
                    vec3_add(vec3_scale(point(t[0]), 1.0 - u - v), vec3_scale(point(t[1]), u)),
                    vec3_scale(point(t[2]), v)));
            }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    for (const std::uint64_t e : edges) {
        const Vec3& pa = point(static_cast<std::int64_t>(e >> 32));
        const Vec3& pb = point(static_cast<std::int64_t>(e & 0xFFFFFFFFull));
        mSamples.push_back(vec3_scale(vec3_add(pa, pb), 0.5));
        const double length = vec3_norm(vec3_sub(pa, pb));
        edge_sum += length;
        const int n = senv_pieces(length, Spacing);
        for (int i = 1; n > 2 && i < n; ++i)
            mSamples.push_back(
                vec3_add(pa, vec3_scale(vec3_sub(pb, pa), static_cast<double>(i) / n)));
    }
    for (std::size_t v = 0; v < used.size(); ++v)
        if (used[v])
            mSamples.push_back(mSoup.mPoints[v]);
    double cell = std::max(edge_sum / static_cast<double>(edges.size()), 1e-12 * Diagonal);
    if (Spacing > 0.0)
        cell = std::min(cell, std::max(Spacing, 1e-12 * Diagonal));
    mGrid = std::make_unique<SpatialGrid>(cell);
    for (std::size_t i = 0; i < mSamples.size(); ++i)
        mGrid->Insert(mGrid->KeyOf(mSamples[i].data()), static_cast<std::int64_t>(i));
}

bool SurfaceEnvelope::Project(const Vec3& rP, std::int32_t Patch, SurfaceProjection& rOut) const {
    return mQuery && query_surface_projection_patch(*mQuery, rP, mPatch.data(), Patch,
                                                    std::numeric_limits<double>::infinity(), rOut);
}

bool SurfaceEnvelope::Project(const Vec3& rP, std::int32_t Patch, Vec3& rOut) const {
    SurfaceProjection hit;
    if (!Project(rP, Patch, hit))
        return false;
    rOut = hit.mPoint;
    return true;
}

bool SurfaceEnvelope::Contains(const std::vector<FaceCorners>& rFaces,
                               const std::vector<std::int32_t>& rPatches) const {
    if (!mQuery || rFaces.empty())
        return true;
    // a barycentric grid per face, its spacing at most the bound (2 to 6
    // subdivisions), every sample within 0.9 of the bound of the face's patch:
    // the margin covers the face between the samples
    mScratch.clear();
    for (std::size_t f = 0; f < rFaces.size(); ++f) {
        const FaceCorners& t = rFaces[f];
        double lmax = 0.0;
        for (std::size_t i = 0; i < 3; ++i)
            lmax = std::max(lmax, vec3_norm(vec3_sub(t[(i + 1) % 3], t[i])));
        const int n = std::clamp(static_cast<int>(std::ceil(lmax / mBound)), 2, 6);
        for (int i = 0; i <= n; ++i)
            for (int j = 0; i + j <= n; ++j) {
                const double u = static_cast<double>(i) / n, v = static_cast<double>(j) / n;
                const double w = 1.0 - u - v;
                Sample s{};
                s.mPoint = vec3_add(vec3_add(vec3_scale(t[0], w), vec3_scale(t[1], u)),
                                    vec3_scale(t[2], v));
                std::memcpy(s.mBits.data(), s.mPoint.data(), sizeof(s.mBits));
                s.mPatch = rPatches[f];
                mScratch.push_back(s);
            }
    }
    std::sort(mScratch.begin(), mScratch.end());
    mScratch.erase(std::unique(mScratch.begin(), mScratch.end()), mScratch.end());
    const double max_d = 0.9 * mBound;
    std::int64_t hint = -1;
    std::int32_t hint_patch = -1;
    for (const Sample& s : mScratch) {
        if (s.mPatch != hint_patch) {
            hint = -1;
            hint_patch = s.mPatch;
        }
        if (!any_triangle_within_filtered(*mQuery, s.mPoint, max_d, mPatch.data(), s.mPatch, &hint))
            return false;
    }
    return true;
}

bool SurfaceEnvelope::Covers(const std::vector<FaceCorners>& rOld,
                             const std::vector<FaceCorners>& rNow) const {
    if (!mGrid || rOld.empty())
        return true;
    Vec3 lo = rOld[0][0], hi = rOld[0][0];
    for (const FaceCorners& f : rOld)
        for (const Vec3& p : f)
            for (std::size_t d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
    for (std::size_t d = 0; d < 3; ++d) {
        lo[d] -= mBound;
        hi[d] += mBound;
    }
    const double h2 = mBound * mBound, margin2 = 0.81 * h2;
    bool ok = true;
    mGrid->ForEachInBox(mGrid->KeyOf(lo.data()), mGrid->KeyOf(hi.data()),
                        [&](const std::vector<std::int64_t>& rIds) {
                            for (const std::int64_t i : rIds) {
                                if (!ok)
                                    return;
                                const Vec3& p = mSamples[static_cast<std::size_t>(i)];
                                bool inside = true;
                                for (std::size_t d = 0; d < 3; ++d)
                                    inside = inside && p[d] >= lo[d] && p[d] <= hi[d];
                                if (!inside)
                                    continue;
                                const double before = senv_distance_sq(p, rOld);
                                if (before > h2)
                                    continue;
                                if (senv_distance_sq(p, rNow) > std::max(margin2, before))
                                    ok = false;
                            }
                        });
    return ok;
}

double SurfaceEnvelope::Deviation(
    const std::vector<double>& rXyz,
    const std::vector<std::array<std::int64_t, 3>>& rTriangles) const {
    if (mTriangles.empty())
        return 0.0;
    std::vector<double> ref(mSoup.mPoints.size() * 3);
    for (std::size_t v = 0; v < mSoup.mPoints.size(); ++v)
        for (std::size_t d = 0; d < 3; ++d)
            ref[v * 3 + d] = mSoup.mPoints[v][d];
    HausdorffOptions ho;
    ho.mFaceSamples = 4;
    return hausdorff_distance(senv_mesh(rXyz, rTriangles), senv_mesh(ref, mTriangles), ho)
        .mDistance;
}

}  // namespace detail
}  // namespace meshioplusplus
