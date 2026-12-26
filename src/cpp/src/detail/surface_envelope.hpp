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
 * @file detail/surface_envelope.hpp
 * @brief `SurfaceEnvelope`: a reference surface cut into patches, and the
 * two-sided distance bound an edit of a surface near it must respect.
 *
 * The reference is `adapt_volume`'s input skin or `adapt_surface`'s input. The
 * forward half (`Contains`) samples each new face on a barycentric grid and
 * asks that every sample lie within 0.9 of the bound of the face's own patch;
 * the reverse half (`Covers`) asks that every sample of the reference the old
 * faces covered stay covered. The margin of a tenth covers what lies between
 * the samples; `Deviation` measures the distance that came out.
 *
 * Queries reuse scratch storage: one object serves one thread.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/bucket_table.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"

namespace meshioplusplus::detail {

/// Three corners of a face.
using FaceCorners = std::array<Vec3, 3>;

class SurfaceEnvelope {
public:
    /**
     * @brief Take the reference surface.
     * @param Points its points (kept, with the ones no triangle uses).
     * @param Triangles its triangles, wound.
     * @param Patch the patch of each triangle.
     * @param Bound how far an edited surface may lie from it.
     * @param Diagonal of the model, for the cell size of a surface without edges.
     * @param Spacing with a positive value, edges and triangles longer than it take
     *        more samples than their vertices, midpoint and centroid (at most 8 per
     *        edge).
     */
    void Build(std::vector<Vec3> Points, std::vector<std::array<std::int64_t, 3>> Triangles,
               std::vector<std::int32_t> Patch, double Bound, double Diagonal,
               double Spacing = 0.0);

    bool Empty() const { return mTriangles.empty(); }
    double Bound() const { return mBound; }
    const std::vector<std::array<std::int64_t, 3>>& Triangles() const { return mTriangles; }
    const std::vector<Vec3>& Points() const { return mSoup.mPoints; }
    /// The patch of reference triangle @p T.
    std::int32_t Patch(std::size_t T) const { return mPatch[T]; }

    /// The nearest point of patch @p Patch to @p rP; false when the patch is empty.
    /// @p Hint, a reference triangle likely to be near, only makes it faster.
    bool Project(const Vec3& rP, std::int32_t Patch, SurfaceProjection& rOut,
                 std::int64_t Hint = -1) const;
    bool Project(const Vec3& rP, std::int32_t Patch, Vec3& rOut) const;

    /// Every sample of every face within the bound of its patch.
    bool Contains(const std::vector<FaceCorners>& rFaces,
                  const std::vector<std::int32_t>& rPatches) const;

    /**
     * @brief Every reference sample within the bound of the faces @p rOld stays
     * within max(0.9 bound, its distance to them) of the faces @p rNow: the new
     * faces and the unchanged ones around them.
     */
    bool Covers(const std::vector<FaceCorners>& rOld, const std::vector<FaceCorners>& rNow) const;

    /// The symmetric Hausdorff distance between the reference and the triangles
    /// @p rTriangles over the points @p rXyz (3 per point).
    double Deviation(const std::vector<double>& rXyz,
                     const std::vector<std::array<std::int64_t, 3>>& rTriangles) const;

private:
    /// The buckets of `mFaceGrid` within @p Reach of @p rP, by `rDo(triangle)` until
    /// it returns true; false when they are too many to be worth it.
    template <class TDo>
    bool ForEachNear(const Vec3& rP, double Reach, const TDo& rDo) const;
    /// The squared distance to triangle @p T, or infinity where its box is
    /// farther than @p Limit2.
    double DistanceSq(const Vec3& rP, std::int64_t T, double Limit2) const;

    struct Sample {
        std::array<std::uint64_t, 3> mBits;
        std::int32_t mPatch;
        Vec3 mPoint;
        bool operator<(const Sample& rO) const {
            if (mPatch != rO.mPatch)
                return mPatch < rO.mPatch;
            return mBits < rO.mBits;
        }
        bool operator==(const Sample& rO) const { return mPatch == rO.mPatch && mBits == rO.mBits; }
    };
    TriangleSoup mSoup;
    std::unique_ptr<DistanceQuery> mQuery;
    std::vector<std::int32_t> mPatch;
    std::vector<std::array<std::int64_t, 3>> mTriangles;
    double mBound = 0.0;
    /// Reference vertices, edge points and centroids, and a grid over them.
    std::vector<Vec3> mSamples;
    BucketTable mSampleGrid;
    /// The triangles by the buckets their boxes meet: a query of an edited
    /// surface lies within the bound of the reference, so few buckets answer it.
    BucketTable mFaceGrid;
};

}  // namespace meshioplusplus::detail
