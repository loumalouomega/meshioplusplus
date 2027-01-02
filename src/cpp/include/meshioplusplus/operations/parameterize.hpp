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
 * @file operations/parameterize.hpp
 * @brief A UV atlas of a triangle surface: cut into charts, each flattened
 * without flipping a triangle, packed into the unit square.
 *
 * `parameterize(mesh)` returns the surface with `point_data["uv"]`, two
 * texture coordinates per point in `[0, 1]`. Three steps:
 *
 * 1. **Charts.** Each edge-connected piece that is a topological disc is one
 *    chart. A closed or holed genus-0 piece is cut into discs along a cut
 *    graph (`fit_cad`'s); anything else, or a disc that does not flatten
 *    without folding, is halved along the direction its normals spread most
 *    (again `fit_cad`'s split), up to `mMaxDepth` times; so is a chart that
 *    folds nothing but whose L2 stretch exceeds `mMaxStretch`. A piece still folding
 *    at the cap keeps its best map and counts its flipped triangles; one with
 *    no map at all becomes one chart per triangle.
 * 2. **Flattening.** By default least-squares conformal maps (Lévy et al. 2002),
 *    else mean-value coordinates on a circle (Floater 2003), each accepted only
 *    with no flipped triangle. With `ParameterizeMethod::Slim` the best such map,
 *    or Tutte's, is only the start of a free-boundary descent of the symmetric
 *    Dirichlet energy that never flips a triangle (Rabinovich et al. 2017): it
 *    keeps in one chart what the conformal map folds. A chart is scaled so its
 *    area in the plane equals its area on the surface, so every chart has one
 *    texel density, mirrored if needed so its triangles keep their winding, and
 *    turned to its principal axes.
 * 3. **Packing.** The charts' bounding boxes go onto shelves, tallest first,
 *    `mPadding` times the square root of the surface area apart, and the
 *    whole atlas is scaled uniformly into the unit square. With
 *    `PackMethod::Skyline` each chart is nested against the others by its
 *    outline, in the best of several orientations.
 *
 * A point on a seam belongs to several charts and is split: the first copy
 * keeps its index (the chart of the first triangle that uses it) and the
 * others are appended, `point_data["parameterize:parent_point"]` naming the
 * input point of each, so point regions, lines and vertex cells stay valid.
 * Point data is copied to the copies, cell data and regions ride along, and
 * `cell_data["parameterize:chart"]` holds each triangle's chart (-1 on other
 * blocks). A point in no triangle gets `NaN` coordinates.
 *
 * **Scope.** The surface is the mesh's `triangle` blocks; `line` and `vertex`
 * blocks ride along. A volume cell, a quad, a polygon or a higher-order
 * surface cell is refused naming the operation that makes triangles.
 * The charts are solved at the same time and numbered in the order a serial walk
 * meets them, so the result is the same on every backend and thread count. There
 * is no numpy twin: the conformal solve is iterative.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Point data: Float64 `(n, 2)`, the texture coordinates in `[0, 1]`.
inline constexpr const char* kUvName = "uv";
/// Point data: Int64 `(n,)`, the input point each output point copies.
inline constexpr const char* kParameterizeParentPointName = "parameterize:parent_point";
/// Cell data: Int64, the chart of each triangle (-1 on other blocks).
inline constexpr const char* kParameterizeChartName = "parameterize:chart";

/// How `parameterize` flattens a chart.
enum class ParameterizeMethod : std::int32_t {
    /// Least-squares conformal, else mean-value coordinates on a circle.
    Lscm = 0,
    /// The symmetric Dirichlet energy, without a flipped triangle on the way.
    Slim = 1,
};

/// How `parameterize` packs the charts.
enum class PackMethod : std::int32_t {
    /// Bounding boxes on shelves.
    Shelf = 0,
    /// Outlines nested against the skyline, each chart in the best of several
    /// orientations; shelves where those do better.
    Skyline = 1,
};

/// Parse `"lscm"` or `"slim"`.
MESHIOPLUSPLUS_API ParameterizeMethod parameterize_method_from_name(const std::string& rName);
/// Parse `"shelf"` or `"skyline"`.
MESHIOPLUSPLUS_API PackMethod pack_method_from_name(const std::string& rName);

/// How `parameterize` cuts and packs.
struct ParameterizeOptions {
    /// The gap between charts, as a fraction of the square root of the
    /// surface's area (before the atlas is scaled into the unit square).
    double mPadding = 0.02;
    /// How many times a piece that does not flatten may be halved.
    std::int64_t mMaxDepth = 8;
    /// A chart whose L2 stretch exceeds this is halved again (while the depth
    /// allows), even though nothing in it folds; infinity keeps every chart
    /// that does not fold.
    double mMaxStretch = 2.0;
    /// How a chart is flattened.
    ParameterizeMethod mMethod = ParameterizeMethod::Lscm;
    /// `Slim`: descent steps per chart at most; at least 1.
    std::int64_t mSlimIterations = 20;
    /// How the charts are packed.
    PackMethod mPackMethod = PackMethod::Shelf;
};

/// What `parameterize` did.
struct ParameterizeResult {
    /// The surface, split at the seams, with `uv`, the parent points and the charts.
    Mesh mMesh;
    std::int64_t mNumCharts = 0;
    /// Triangles whose orientation in the plane is not their chart's (or of no
    /// area): 0 unless a piece still folded at the depth cap.
    std::int64_t mNumFlipped = 0;
    /// Sander et al.'s area-weighted L2 stretch of the charts at their own
    /// scale (1 for a map that keeps lengths, larger with distortion).
    double mStretch = 0.0;
    /// The fraction of the unit square the charts' triangles cover.
    double mPackingEfficiency = 0.0;
    /// Points added on seams.
    std::int64_t mNumSeamPoints = 0;
    /// The symmetric Dirichlet energy of the charts at their own scale over that
    /// of an isometry: the area-weighted mean of `(s1^2 + s1^-2 + s2^2 + s2^-2)
    /// / 4`, `s` the stretches of a triangle; 1 for a map that keeps lengths.
    /// Flipped triangles are left out.
    double mDistortion = 0.0;
};

/**
 * @brief A UV atlas of @p rMesh's triangles (see the file comment).
 * @throws std::invalid_argument on a cell type outside the scope, no triangle,
 *         a triangle naming a point outside the mesh, a negative `mPadding` or
 *         `mMaxDepth`, an `mMaxStretch` below 1, or `mSlimIterations` below 1.
 */
MESHIOPLUSPLUS_API ParameterizeResult parameterize(const Mesh& rMesh,
                                                   const ParameterizeOptions& rOptions);

}  // namespace meshioplusplus
