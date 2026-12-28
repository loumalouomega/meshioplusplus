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
 * @file operations/vortex_criteria.hpp
 * @brief Vortex-core criteria and wall shear stress of a velocity field, in one
 * pass over one gradient (roadmap 15.7).
 *
 * `G = grad u` (`G_ij = du_i/dx_j`) is computed once per cell by `gradient`'s
 * kernel (Green-Gauss or least squares) and split into `S = (G + G^T) / 2` and
 * `Omega = (G - G^T) / 2`. Each criterion asked for is one array:
 *
 * | Criterion | Array | Value |
 * | --- | --- | --- |
 * | `Q` | `vortex:q` | `(|Omega|^2 - |S|^2) / 2` (Hunt, Wray and Moin 1988) |
 * | `Lambda2` | `vortex:lambda2` | middle eigenvalue of `S^2 + Omega^2` (Jeong and Hussain 1995) |
 * | `Delta` | `vortex:delta` | `(Q/3)^3 + (det G / 2)^2` (Chong, Perry and Cantwell 1990) |
 * | `Enstrophy` | `vortex:enstrophy` | `|curl u|^2 / 2` |
 * | `NormalizedHelicity` | `vortex:helicity` | `u . curl u / (|u| |curl u|)`, in [-1, 1] |
 * | `WallShear` | `vortex:wall_shear`, `vortex:tau_w` | the stress vector and its length |
 *
 * `Q` and `Lambda2` are the values `gradient` writes, bit for bit. `Delta` is
 * the form for an incompressible flow. The normalised helicity is 0 where the
 * velocity or the vorticity is.
 *
 * ### Wall shear
 *
 * On each wall facet, with `n` the unit normal pointing into the fluid,
 * `tau = 2 mu (S n - (n . S n) n)`: the tangential viscous traction the fluid
 * exerts on the wall, `mu du_t/dn` over a no-slip wall. (`2 mu S` is the viscous
 * stress; the factor 2 cancels the half in `S`.) The gradient there is not the
 * cell's, which is off by its distance to the wall, but the nodal gradient of
 * the quadratic patch fit `estimate_error`'s `spr` uses, averaged over the
 * facet's corners: exact for a quadratic velocity profile.
 *
 * The walls are the `Side` regions named in `mWallRegions`, or every exterior
 * facet when none is. The point arrays hold the area-weighted mean of the wall
 * facets at each point and NaN off the walls. With `mWallFacets` the wall also
 * comes back as facet blocks tagged with `meshio:side_of`, carrying the
 * per-facet values under the same names in `cell_data` (NaN on every other
 * block); they are the `Cell` region `vortex:wall`. In 2-D the facets are edges
 * and the area a length.
 *
 * Cells `gradient` cannot differentiate read NaN and are counted. Everything
 * else in the mesh passes through.
 */

// System includes
#include <array>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/gradient.hpp"

namespace meshioplusplus {

/// The criteria, as bits of `VortexCriteriaOptions::mCriteria`.
enum class VortexCriterion : std::uint32_t {
    Q = 1,
    Lambda2 = 2,
    Delta = 4,
    Enstrophy = 8,
    NormalizedHelicity = 16,
    WallShear = 32,
};

/// Every criterion but the wall shear, the default.
inline constexpr std::uint32_t kVortexVolumeCriteria = 31;

inline constexpr const char* kVortexQName = "vortex:q";
inline constexpr const char* kVortexLambda2Name = "vortex:lambda2";
inline constexpr const char* kVortexDeltaName = "vortex:delta";
inline constexpr const char* kVortexEnstrophyName = "vortex:enstrophy";
inline constexpr const char* kVortexHelicityName = "vortex:helicity";
inline constexpr const char* kVortexWallShearName = "vortex:wall_shear";
inline constexpr const char* kVortexTauName = "vortex:tau_w";
/// The `Cell` region of the facet blocks `mWallFacets` adds.
inline constexpr const char* kVortexWallRegionName = "vortex:wall";

/// Options for `vortex_criteria`.
struct VortexCriteriaOptions {
    /// The 2- or 3-component `point_data` velocity. Required.
    std::string mVelocityField;
    /// The criteria to compute, `VortexCriterion` bits.
    std::uint32_t mCriteria = kVortexVolumeCriteria;
    /// How the per-cell gradient is reconstructed.
    GradientMethod mGradientMethod = GradientMethod::GreenGauss;
    /// Where the criteria go: `Cell`, or `Point` as the mean over the cells at
    /// each point, as in `gradient`. The wall shear is on the walls either way.
    DataLocation mLocation = DataLocation::Cell;
    /// The dynamic viscosity `mu`.
    double mDynamicViscosity = 1.0;
    /// The `Side` regions that are walls; empty takes every exterior facet.
    std::vector<std::string> mWallRegions;
    /// Also return the wall as facet blocks with per-facet values.
    bool mWallFacets = false;
    /// Allow replacing existing arrays of the output names.
    bool mOverwrite = false;
};

/// The mesh with the criteria, and what the walls add up to.
struct VortexCriteriaResult {
    Mesh mMesh;
    /// Cells without a gradient (NaN).
    std::int64_t mNumSkipped = 0;
    /// Cells where least squares fell back to Green-Gauss.
    std::int64_t mNumFallback = 0;
    /// Wall facets with a stress, and those left out (degenerate, or no
    /// gradient at a corner).
    std::int64_t mNumWallFacets = 0;
    std::int64_t mNumWallSkipped = 0;
    /// The area of the wall facets, and the integral of the stress over them:
    /// the viscous friction force on the walls.
    double mWallArea = 0.0;
    std::array<double, 3> mWallForce{0.0, 0.0, 0.0};
};

/**
 * @brief Computes the criteria of @p rOptions (see the file comment).
 * @throws std::invalid_argument on a missing, `cell_data` or wrongly shaped
 *         velocity, no criterion or an unknown bit, a negative viscosity, a
 *         wall region that does not exist or is not a `Side` region, or an
 *         output name that exists without `mOverwrite`.
 */
MESHIOPLUSPLUS_API VortexCriteriaResult vortex_criteria(const Mesh& rMesh,
                                                        const VortexCriteriaOptions& rOptions);

/**
 * @brief Parses a criterion: `q`, `lambda2`, `delta`, `enstrophy`, `helicity`
 * or `wall_shear` (`all` is every one).
 * @return its bits.
 * @throws std::invalid_argument on an unknown name.
 */
MESHIOPLUSPLUS_API std::uint32_t vortex_criterion_from_name(const std::string& rName);

}  // namespace meshioplusplus
