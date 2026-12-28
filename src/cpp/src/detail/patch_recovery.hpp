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
 * @file detail/patch_recovery.hpp
 * @brief The nodal gradient and Hessian of a point field, by a quadratic
 * least-squares fit over the patch of cells around each point: the recovery of
 * `estimate_error`'s `spr` method, `error_metric`, `vortex_criteria`'s wall
 * shear and `vector_field_topology`'s Jacobians.
 *
 * Superconvergent patch recovery (Zienkiewicz and Zhu 1992) fits a polynomial
 * to the gradients sampled at the cells' superconvergent points. A simplex of
 * an irregular mesh has none (its centroid is one only on a regular star), so
 * the fit is made on the nodal values with one degree more and differentiated,
 * the polynomial-preserving form of Zhang and Naga ("A new finite element
 * gradient recovery method: superconvergence property", SIAM J. Sci. Comput.
 * 26, 2005). It is therefore exact for a quadratic field on any mesh, up to
 * and including the boundary, where the averaging recovery is not.
 *
 * Each patch starts with the point and the nodes it shares a cell with, and
 * grows by a ring of nodes until the quadratic is well posed, at most
 * `kPatchMaxRings` times: a patch of bare full rank reproduces a quadratic too,
 * but magnifies the rest of the field without bound. A patch that never is
 * takes the quadratic if it has full rank at all, else the linear fit over all
 * it has, and one without even that reads NaN. On a mesh of 2-D cells the
 * fit is made in the least-squares plane of the patch, so the result is exact
 * on a flat surface and its normal derivative is zero.
 *
 * A **core-private** header (doc/common_utilities.md). The numpy twin is
 * `src/python/meshioplusplus/_patch_recovery.py`.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus::detail {

/// The most rings of nodes a patch takes.
inline constexpr int kPatchMaxRings = 4;

/// The recovered derivatives at every point.
struct PatchRecovery {
    std::size_t mComponents = 0;    ///< Components of the field.
    int mDim = 0;                   ///< The mesh's cell dimension.
    std::vector<double> mGradient;  ///< `n x nc x 3`, `[component][derivative]`.
    std::vector<double> mHessian;   ///< `n x nc x 9`, row-major and symmetric; zero for
                                    ///< a linear fit.
    std::int64_t mNumLinear = 0;    ///< Points that fell back to the linear fit.
    std::int64_t mNumFailed = 0;    ///< Points with no fit (NaN), isolated ones included.
};

/**
 * @brief Recovers the gradient and the Hessian of @p rField at every point.
 * @param rField a point array of the mesh, any number of components.
 * @param WithHessian false leaves `mHessian` empty.
 */
PatchRecovery recover_patches(const Mesh& rMesh, const NDArray& rField, bool WithHessian);

}  // namespace meshioplusplus::detail
