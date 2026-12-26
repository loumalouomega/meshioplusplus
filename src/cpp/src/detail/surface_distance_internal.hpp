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
// Core-private distance-query helpers that avoid changing the installed
// detail/surface_distance.hpp header (roadmap 5.48.3, 5.50.3, 5.51.1).

#ifndef MESHIOPLUSPLUS_SRC_DETAIL_SURFACE_DISTANCE_INTERNAL_HPP
#define MESHIOPLUSPLUS_SRC_DETAIL_SURFACE_DISTANCE_INTERNAL_HPP

#include <cstddef>
#include <cstdint>

#include "meshioplusplus/detail/surface_distance.hpp"

namespace meshioplusplus::detail {

/// Returns true as soon as any triangle whose patch equals `Patch` lies within
/// `MaxDistance` of `rPoint` (inclusive, matching
/// `query_surface_projections_filtered`). When `pHintTri` is non-null and
/// non-negative, that triangle is tested first; on success it is updated to
/// the triangle that answered the query.
bool any_triangle_within_filtered(const DistanceQuery& rQuery, const Vec3& rPoint,
                                  double MaxDistance, const std::int32_t* pTriPatch,
                                  std::int32_t Patch, std::int64_t* pHintTri = nullptr);

/// Single-point patch-filtered projection without allocating a batch vector.
bool query_surface_projection_patch(const DistanceQuery& rQuery, const Vec3& rPoint,
                                    const std::int32_t* pTriPatch, std::int32_t Patch,
                                    double MaxDistance, SurfaceProjection& rOut);

/// The projection of `rPoint` onto the soup's triangle `Tri`: what
/// `query_surface_projection_patch` reports when that triangle is the nearest.
void surface_projection_on_triangle(const DistanceQuery& rQuery, const Vec3& rPoint,
                                    std::int64_t Tri, SurfaceProjection& rOut);

/// Single-point nearest-surface query bounded by squared distance `Limit2`.
/// Returns false if no triangle lies at squared distance `<= Limit2` (when
/// `Limit2` is finite). A true result is guaranteed to be the global nearest
/// triangle, matching `sd_nearest_triangle`.
bool query_closest_point_within(const DistanceQuery& rQuery, const Vec3& rPoint, double Limit2,
                                ClosestPointHit& rOut);

/// Batched nearest-surface query with a per-point squared distance limit.
/// Each entry `i` searches only within `pLimit2[i]`.
void query_closest_points_within(const DistanceQuery& rQuery, const Vec3* pPoints,
                                 const double* pLimit2, std::size_t Count, ClosestPointHit* pOut);

}  // namespace meshioplusplus::detail

#endif
