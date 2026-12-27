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
#include "meshioplusplus/operations/sdf.hpp"

// Project includes (private, not installed)
#include "bucket_build.hpp"
#include "hausdorff_samples.hpp"
#include "surface_distance_internal.hpp"
#include "surface_envelope.hpp"
#include "tet_remesh.hpp"

namespace meshioplusplus::detail {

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

// A face and its box.
struct SenvFace {
    const FaceCorners* mpFace;
    Vec3 mLo;
    Vec3 mHi;
};

void senv_boxed(const std::vector<FaceCorners>& rFaces, std::vector<SenvFace>& rOut) {
    rOut.clear();
    rOut.reserve(rFaces.size());
    for (const FaceCorners& f : rFaces) {
        SenvFace face{&f, f[0], f[0]};
        for (std::size_t i = 1; i < 3; ++i)
            for (std::size_t d = 0; d < 3; ++d) {
                face.mLo[d] = std::min(face.mLo[d], f[i][d]);
                face.mHi[d] = std::max(face.mHi[d], f[i][d]);
            }
        rOut.push_back(face);
    }
}

// The squared distance to the nearest of the faces, exact where it is above
// @p Enough: the search stops at the first face within that, and a face whose
// box lies no nearer than the best so far is not measured. The box bound is
// taken down by more than its rounding, so it never hides a nearer face.
double senv_distance_sq(const Vec3& rP, std::vector<SenvFace>& rFaces, double Enough) {
    double best = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < rFaces.size(); ++i) {
        const SenvFace& r_face = rFaces[i];
        double bound = 0.0;
        for (std::size_t d = 0; d < 3; ++d) {
            const double out = std::max({r_face.mLo[d] - rP[d], rP[d] - r_face.mHi[d], 0.0});
            bound += out * out;
        }
        if (bound * (1.0 - 1e-9) > best)
            continue;
        const FaceCorners& f = *r_face.mpFace;
        best = std::min(best, closest_point_on_triangle(rP, f[0], f[1], f[2]).mDistanceSq);
        if (best <= Enough) {
            // the next sample is likely near the same face
            std::swap(rFaces[0], rFaces[i]);
            return best;
        }
    }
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
    mSampleGrid = BucketTable();
    mFaceGrid = BucketTable();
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
    std::vector<GridKey> lo(mSamples.size());
    for (std::size_t i = 0; i < lo.size(); ++i)
        lo[i] = bucket_key(mSamples[i].data(), cell);
    mSampleGrid = build_bucket_table(cell, lo, lo);

    // The triangles; larger cells while a few large ones would fill many.
    cell =
        std::max(edge_sum / static_cast<double>(edges.size()), std::max(Bound, 1e-12 * Diagonal));
    lo.resize(mTriangles.size());
    std::vector<GridKey> hi(lo.size());
    // NOLINTNEXTLINE(cert-flp30-c): doubling is exact
    for (;; cell *= 2.0) {
        double filled = 0.0;
        for (std::size_t f = 0; f < lo.size(); ++f) {
            const Vec3* c = &mSoup.mCorners[3 * f];
            Vec3 a = c[0], b = c[0];
            for (std::size_t d = 0; d < 3; ++d) {
                a[d] = std::min({c[0][d], c[1][d], c[2][d]});
                b[d] = std::max({c[0][d], c[1][d], c[2][d]});
            }
            lo[f] = bucket_key(a.data(), cell);
            hi[f] = bucket_key(b.data(), cell);
            filled += static_cast<double>(hi[f].x - lo[f].x + 1) *
                      static_cast<double>(hi[f].y - lo[f].y + 1) *
                      static_cast<double>(hi[f].z - lo[f].z + 1);
        }
        if (!(filled > 16.0 * static_cast<double>(lo.size())))
            break;
    }
    mFaceGrid = build_bucket_table(cell, lo, hi);
}

template <class TDo>
bool SurfaceEnvelope::ForEachNear(const Vec3& rP, double Reach, const TDo& rDo) const {
    Vec3 lo = rP, hi = rP;
    for (std::size_t d = 0; d < 3; ++d) {
        // wider than the rounding of the distances compared with the reach
        const double wide = Reach + (Reach + std::fabs(rP[d])) * 0x1p-40;
        lo[d] -= wide;
        hi[d] += wide;
    }
    const GridKey from = mFaceGrid.KeyOf(lo.data()), to = mFaceGrid.KeyOf(hi.data());
    if (to.x - from.x > 2 || to.y - from.y > 2 || to.z - from.z > 2)
        return false;
    bool done = false;
    mFaceGrid.ForEachInBox(from, to, [&](const BucketView& rIds) {
        for (std::size_t i = 0; !done && i < rIds.size(); ++i)
            done = rDo(rIds[i]);
    });
    return true;
}

double SurfaceEnvelope::DistanceSq(const Vec3& rP, std::int64_t T, double Limit2) const {
    const Vec3* c = &mSoup.mCorners[3 * static_cast<std::size_t>(T)];
    double bound = 0.0;
    for (std::size_t d = 0; d < 3; ++d) {
        const double lo = std::min({c[0][d], c[1][d], c[2][d]});
        const double hi = std::max({c[0][d], c[1][d], c[2][d]});
        const double out = std::max({lo - rP[d], rP[d] - hi, 0.0}) -
                           (std::fabs(rP[d]) + std::fabs(lo) + std::fabs(hi)) * 0x1p-40;
        if (out > 0.0)
            bound += out * out;
    }
    return bound > Limit2 ? std::numeric_limits<double>::infinity()
                          : closest_point_on_triangle(rP, c[0], c[1], c[2]).mDistanceSq;
}

bool SurfaceEnvelope::Project(const Vec3& rP, std::int32_t Patch, SurfaceProjection& rOut,
                              std::int64_t Hint) const {
    constexpr double inf = std::numeric_limits<double>::infinity();
    if (!mQuery)
        return false;
    // The nearest triangle, the lowest on a tie, among those as near as the
    // hint or within the bound: the search of the whole tree finds the same.
    std::int64_t best = -1;
    double best2 = inf;
    const auto measure = [&](std::int64_t T) {
        if (mPatch[static_cast<std::size_t>(T)] == Patch) {
            const double d2 = DistanceSq(rP, T, best2);
            if (d2 < best2 || (d2 == best2 && T < best)) {
                best = T;
                best2 = d2;
            }
        }
        return false;
    };
    if (Hint >= 0)
        measure(Hint);
    const double reach = best >= 0 ? std::sqrt(best2) : mBound;
    if (ForEachNear(rP, reach, measure) && best2 <= reach * reach * (1.0 + 0x1p-40)) {
        surface_projection_on_triangle(*mQuery, rP, best, rOut);
        return true;
    }
    return query_surface_projection_patch(*mQuery, rP, mPatch.data(), Patch, inf, rOut);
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
    thread_local std::vector<Sample> samples;
    samples.clear();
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
                samples.push_back(s);
            }
    }
    std::sort(samples.begin(), samples.end());
    samples.erase(std::unique(samples.begin(), samples.end()), samples.end());
    const double max_d = 0.9 * mBound, max_d2 = max_d * max_d;
    std::int64_t hint = -1;
    std::int32_t hint_patch = -1;
    for (const Sample& s : samples) {
        if (s.mPatch != hint_patch) {
            hint = -1;
            hint_patch = s.mPatch;
        }
        if (hint >= 0 && DistanceSq(s.mPoint, hint, max_d2) <= max_d2)
            continue;
        std::int64_t found = -1;
        const bool walked = ForEachNear(s.mPoint, max_d, [&](std::int64_t T) {
            if (mPatch[static_cast<std::size_t>(T)] == s.mPatch &&
                DistanceSq(s.mPoint, T, max_d2) <= max_d2)
                found = T;
            return found >= 0;
        });
        if (!walked &&
            any_triangle_within_filtered(*mQuery, s.mPoint, max_d, mPatch.data(), s.mPatch, &hint))
            continue;
        if (found < 0)
            return false;
        hint = found;
    }
    return true;
}

bool SurfaceEnvelope::Covers(const std::vector<FaceCorners>& rOld,
                             const std::vector<FaceCorners>& rNow) const {
    if (mSampleGrid.Empty() || rOld.empty())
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
    // One pair of buffers per thread: this is asked once per candidate edit.
    thread_local std::vector<SenvFace> old, now;
    senv_boxed(rOld, old);
    senv_boxed(rNow, now);
    bool ok = true;
    mSampleGrid.ForEachInBox(mSampleGrid.KeyOf(lo.data()), mSampleGrid.KeyOf(hi.data()),
                             [&](const BucketView& rIds) {
                                 for (const std::int64_t i : rIds) {
                                     if (!ok)
                                         return;
                                     const Vec3& p = mSamples[static_cast<std::size_t>(i)];
                                     bool inside = true;
                                     for (std::size_t d = 0; d < 3; ++d)
                                         inside = inside && p[d] >= lo[d] && p[d] <= hi[d];
                                     if (!inside)
                                         continue;
                                     const double after = senv_distance_sq(p, now, margin2);
                                     if (after <= margin2)
                                         continue;
                                     const double before = senv_distance_sq(p, old, -1.0);
                                     if (before <= h2 && after > before)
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
    return hausdorff_max_distance(senv_mesh(rXyz, rTriangles), senv_mesh(ref, mTriangles), 4);
}

}  // namespace meshioplusplus::detail
