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
 * @file operations/error_metric.hpp
 * @brief The anisotropic metric that minimises the interpolation error of a
 * field for a given vertex count (roadmap 15.10.2): `estimate_error`'s patch
 * recovery turned into what `adapt` reads.
 *
 * Per point, the Hessian `H` of the field is recovered by the quadratic patch
 * fit of `estimate_error`'s `spr` method (exact for a quadratic field, the
 * boundary included) and its eigenvalues taken in absolute value. The metric is
 * the continuous-mesh optimum of the L^p norm of the P1 interpolation error,
 * A. Loseille and F. Alauzet, "Continuous mesh framework part I: well-posed
 * continuous interpolation error", SIAM J. Numer. Anal. 49 (2011):
 *
 * `M = N^(2/d) (int det|H|^(p/(2p+d)))^(-2/d) det|H|^(-1/(2p+d)) |H|`,
 *
 * whose complexity is `N`. The normalisation, the clamping of the sizes and the
 * gradation are `prepare_metric`'s, in that order; `hmax` defaults to the
 * diagonal of the mesh's box, since a direction the field is linear in asks for
 * no size at all. Several arrays, or the components of one, are not combined
 * here: write one metric each and intersect them with `prepare_metric`.
 *
 * The result has six components (`m11 m21 m22 m31 m32 m33`) on a volume mesh
 * or a surface in space and three (`m11 m21 m22`) on a planar mesh, the widths
 * `adapt` takes. A point whose Hessian could not be recovered takes the
 * coarsest size and is counted. Serial past the recovery, deterministic.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// What `error_metric` builds.
struct ErrorMetricOptions {
    /// The one-component `point_data` field. Required.
    std::string mArrayName;
    /// The vertex count `N` to aim at. Required, positive.
    double mTargetVertices = 0.0;
    /// The norm `p` of the error (at least 1); 0 is infinity.
    double mNorm = 2.0;
    /// The smallest size asked; 0 leaves it open.
    double mHmin = 0.0;
    /// The largest size asked; 0 is the diagonal of the mesh's box.
    double mHmax = 0.0;
    /// The gradation `beta` (> 1) of `prepare_metric`; 0 skips it.
    double mGradation = 0.0;
    /// The `point_data` name of the result.
    std::string mOutput = "metric";
    /// Allow replacing an existing array of that name.
    bool mOverwrite = false;
};

/// The metric, and what it asks for.
struct ErrorMetricResult {
    /// The mesh with `point_data[mOutput]`; everything else unchanged.
    Mesh mMesh;
    /// The complexity `int sqrt(det M)` of the result, about the vertex count a
    /// mesher produces (the clamping and the gradation move it off the target).
    double mComplexity = 0.0;
    /// Points whose metric the gradation changed.
    std::int64_t mNumGraded = 0;
    /// Points with no recovered Hessian.
    std::int64_t mNumUnrecovered = 0;
    /// The greatest ratio between two sizes asked at one point.
    double mMaxAnisotropy = 1.0;
};

/**
 * @brief The L^p-optimal metric of a point field (see the file comment).
 * @throws std::invalid_argument on a missing, `cell_data` or multi-component
 *         array, a target that is not positive, a bad norm, size or gradation,
 *         an existing output name, a mesh without 2-D or 3-D cells, or a field
 *         whose Hessian is zero everywhere.
 */
MESHIOPLUSPLUS_API ErrorMetricResult error_metric(const Mesh& rMesh,
                                                  const ErrorMetricOptions& rOptions);

}  // namespace meshioplusplus
