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
 * @file operations/adapt_surface.hpp
 * @brief Isotropic, size-field-driven remeshing of a triangle surface: edge
 *        split, collapse, flip and tangential relaxation under a target size, a
 *        gradation, a Hausdorff bound and a least angle (doc/adapt_surface.md).
 *
 * The surface counterpart of `adapt_volume`, with its option names, guards,
 * reject counters and report. Every vertex gets a target size `h`: by default
 * the largest edge whose triangles stay within `hausd` of a surface of the local
 * curvature (Dunyach et al. 2013), never above `hmax`, graded so neighbouring
 * sizes differ by at most `hgrad - 1` per unit length. Each iteration splits the
 * edges longer than 4/3 in that metric, collapses those shorter than 4/5, flips
 * edges and relaxes the vertices along the surface (Botsch and Kobbelt 2004). A
 * last phase then works on the triangles below `min_angle` alone (after Hu et
 * al. 2017).
 *
 * Every edit is checked before it is made: the surface stays within `hausd` of
 * the input in both directions, patch by patch, a face's normal turns by at most
 * `max_normal_deviation` and never against the input's, no edit makes an edge or
 * a vertex non-manifold, corners never move, ridge vertices move only along
 * their chain and surface vertices only within their patch. Ridges are the sharp
 * edges, the open boundary, the non-manifold edges, the borders between cell
 * regions, materials and input blocks, the line cells and the edges of side
 * regions.
 *
 * `hausd` bounds the distance to the input, not self-intersection: two sheets
 * closer together than twice `hausd` may touch, unless `mAvoidIntersections` is
 * set, which refuses an edit whose triangles would meet others.
 *
 * Every pass is serial in a fixed order, so the output is byte-identical across
 * mesh backends, parallel backends and thread counts.
 */

// System includes
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Where `adapt_surface`'s sizes come from.
enum class AdaptSurfaceSizing : std::int32_t {
    /// The curvature: the largest edge whose triangles stay within `hausd`,
    /// `hmax` where the surface is flat (the default).
    Geometry = 0,
    /// The input's own resolution: the mean length of each vertex's edges.
    Input = 1,
};

/// Options for `adapt_surface`.
struct AdaptSurfaceOptions {
    /// The smallest target edge length; <= 0 takes `hausd`.
    double mHmin = 0.0;
    /// The largest target edge length; <= 0 takes an eighth of the bounding-box diagonal.
    double mHmax = 0.0;
    /// The gradation: neighbouring sizes differ by at most `(hgrad - 1) |uv|`.
    double mHgrad = 1.3;
    /// How far the surface may move from the input, and the input from it. <= 0
    /// takes 1e-3 of the bounding-box diagonal; with `mHausdRelative`, a
    /// fraction of it.
    double mHausd = 0.0;
    /// Read `mHausd` as a fraction of the bounding-box diagonal.
    bool mHausdRelative = false;
    /// A float `point_data` array of target sizes (one component), each an upper
    /// bound on the size at its point; empty for none.
    std::string mSizeArray;
    /// Where the sizes come from.
    AdaptSurfaceSizing mSizing = AdaptSurfaceSizing::Geometry;
    /// The least angle to work towards, in degrees; 0 leaves out the last phase.
    double mMinAngle = 30.0;
    /// Edges whose faces turn by more than this many degrees are ridges.
    double mFeatureAngle = 30.0;
    /// A ridge vertex where its chain turns by more than this many degrees is a corner.
    double mCornerAngle = 30.0;
    /// The most a face's normal may turn in one edit, in degrees.
    double mMaxNormalDeviation = 30.0;
    /// Leave the open boundary's points and edges bit for bit.
    bool mPreserveBoundary = false;
    /// Keep sharp edges (ridges) and corners.
    bool mPreserveFeatures = true;
    /// Iterations of the split / collapse / flip / relax cycle.
    int mMaxIterations = 10;
    /// Per point, non-zero for a vertex that never moves and is never removed.
    std::vector<std::uint8_t> mFrozen;
    /// Integer cell_data arrays that name materials; empty takes the known names
    /// (`octree_mesh:material`, `medit:ref`, `gmsh:physical`, `gmsh:geometrical`,
    /// `cell_tags`).
    std::vector<std::string> mMaterialArrays;
    /// The four passes, for debugging and ablation.
    bool mEnableCollapse = true;
    bool mEnableSplit = true;
    bool mEnableSwap = true;
    bool mEnableSmooth = true;
    /// Refuse an edit whose triangles meet, away from a shared corner, one that
    /// the triangles they replace do not meet (exact, as `find_intersections`).
    /// A surface that does not cross itself then never comes to.
    bool mAvoidIntersections = false;
};

/// The output of `adapt_surface`.
struct AdaptSurfaceResult {
    /// The adapted mesh: one `triangle` block per input block of 2-D cells, the
    /// `line` and `vertex` blocks beside them.
    Mesh mMesh;
    std::int64_t mNumTrianglesBefore = 0;  ///< with quads and polygons cut into triangles
    std::int64_t mNumTrianglesAfter = 0;
    std::int64_t mNumPointsBefore = 0;
    std::int64_t mNumPointsAfter = 0;
    /// Edits applied.
    std::int64_t mNumCollapsed = 0;
    std::int64_t mNumSplit = 0;
    std::int64_t mNumSwapped = 0;
    std::int64_t mNumSmoothed = 0;
    /// Candidate edits refused, by the first guard that refused them.
    std::int64_t mNumRejectedByLink = 0;
    std::int64_t mNumRejectedByInversion = 0;
    std::int64_t mNumRejectedByQuality = 0;
    std::int64_t mNumRejectedByLength = 0;
    std::int64_t mNumRejectedByClass = 0;
    std::int64_t mNumRejectedByHausdorff = 0;
    std::int64_t mNumRejectedByNormal = 0;
    /// Triangle angles, in degrees, and the mean over the triangles of their least one.
    double mMinAngleBefore = 0.0;
    double mMinAngleAfter = 0.0;
    double mMaxAngleBefore = 0.0;
    double mMaxAngleAfter = 0.0;
    double mMeanMinAngleBefore = 0.0;
    double mMeanMinAngleAfter = 0.0;
    /// The triangles still below `min_angle`, and how many of them have a corner of
    /// the input whose own angle is smaller than that.
    std::int64_t mNumBelowMinAngle = 0;
    std::int64_t mNumBelowAtSharpCorners = 0;
    /// The symmetric Hausdorff distance between the output and the input.
    double mMaxDeviation = 0.0;
    /// The sizes and the Hausdorff bound the run used.
    double mHmin = 0.0;
    double mHmax = 0.0;
    double mHausd = 0.0;
    /// Areas.
    double mAreaBefore = 0.0;
    double mAreaAfter = 0.0;
    /// The classification of the input.
    std::int64_t mNumCorners = 0;
    std::int64_t mNumRidgeVertices = 0;
    std::int64_t mNumChains = 0;
    std::int64_t mNumPatches = 0;
    /// Iterations run.
    int mIterations = 0;
    /// Seconds per stage (`setup`, `split`, `collapse`, `swap`, `smooth`,
    /// `improve`, `output`), each summed over the iterations.
    std::vector<std::pair<std::string, double>> mTimings;
    /// What was dropped, or missed.
    std::vector<std::string> mWarnings;
    /// Edits refused under `mAvoidIntersections`.
    std::int64_t mNumRejectedByIntersection = 0;
};

/**
 * @brief Parse an `AdaptSurfaceSizing` from `"geometry"` or `"input"`.
 * @throws std::invalid_argument naming the accepted values.
 */
MESHIOPLUSPLUS_API AdaptSurfaceSizing adapt_surface_sizing_from_name(const std::string& rName);

/**
 * @brief Remesh a surface to a graded isotropic size field within a distance of it.
 *
 * Point data is interpolated on the input surface (integer data is that of the
 * nearest input point), cell data comes from the input cell under each new one,
 * and regions of every kind are carried.
 *
 * @param rMesh a mesh of triangles, quads and polygons (cut into triangles), with
 *        any `line` and `vertex` cells on it. Points may be 2-D.
 * @param rOptions sizes, gradation, Hausdorff bound, feature policy, least angle
 *        and pass switches.
 * @throws std::invalid_argument on a mesh without 2-D cells, one with volume cells
 *         or higher-order ones, a bad option, or an unknown `size_array` /
 *         material array.
 */
MESHIOPLUSPLUS_API AdaptSurfaceResult adapt_surface(const Mesh& rMesh,
                                                    const AdaptSurfaceOptions& rOptions = {});

}  // namespace meshioplusplus
