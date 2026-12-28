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
 * @file operations/mortar_interface.hpp
 * @brief The mortar coupling of two surface meshes that do not match: the
 * overlaps of their facets, a quadrature over each, and the sparse matrices
 * that carry a field across without losing any of it (roadmap 15.11).
 *
 * For a field `u` given at the master's points, the mortar projection finds the
 * slave values `P u` with
 *
 * `int psi_i (P u) dA = int psi_i u dA` for every slave point `i`,
 *
 * the integrals over the overlap of the two surfaces. With `N_j` the linear
 * (bilinear on quads) shape functions of the master and `N_k` of the slave,
 * that is `M P = D` with `D_ij = int psi_i N_j` and `M_ik = int psi_i N_k`.
 *
 * - `Dual` takes the multiplier functions `psi` biorthogonal to the slave's
 *   (Wohlmuth 2000), built facet by facet over the part of it that is covered.
 *   `M` is then diagonal and `P = M^-1 D` a sparse matrix.
 * - `Standard` takes `psi_i = N_i`. `M` is the slave's consistent mass and `P`,
 *   which would be dense, is left to a solve with it.
 *
 * ### Overlaps
 *
 * Each slave facet is taken in the plane through its centroid. The master
 * facets that face it within `mNormalAngle` and lie within `mMaxGap` are
 * projected onto that plane along its normal and clipped against it; the
 * overlap polygon is fanned into triangles, each with a Dunavant rule.
 *
 * Between flat surfaces everything is exact: `P` reproduces linear fields and
 * keeps the integral of any field. Between two tessellations of a curved
 * surface the facets do not touch, so a linear field comes across with the
 * error of the tessellation, `O(h^2)`; constants stay exact.
 *
 * ### Surfaces
 *
 * Each side is the facets of a region: a `Side` region, or a `Cell` region of
 * 2-D cells. Without a name it is the mesh's 2-D cells or, when it has none,
 * the outer facets of its volume cells. Only the corners of a facet of higher
 * order are used. The rows and columns are the points of the whole meshes, so
 * the matrices apply to `point_data` as it is; a point off the interface has an
 * empty row or column.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"

namespace meshioplusplus {

/// The multiplier space.
enum class MortarBasis : std::int32_t { Dual = 0, Standard = 1 };

/// Parses `dual` or `standard`; throws on anything else.
MESHIOPLUSPLUS_API MortarBasis mortar_basis_from_name(const std::string& rName);

/// Point data of the quadrature cloud (`mReturnQuadrature`).
inline constexpr const char* kMortarWeightName = "mortar:weight";
inline constexpr const char* kMortarSlaveCellName = "mortar:slave_cell";
inline constexpr const char* kMortarMasterCellName = "mortar:master_cell";
inline constexpr const char* kMortarXiSlaveName = "mortar:xi_slave";
inline constexpr const char* kMortarXiMasterName = "mortar:xi_master";
inline constexpr const char* kMortarGapName = "mortar:gap";

/// Options for `mortar_interface`.
struct MortarInterfaceOptions {
    /// The regions of the two surfaces; empty takes the whole of each.
    std::string mSlaveRegion;
    std::string mMasterRegion;
    MortarBasis mBasis = MortarBasis::Dual;
    /// The greatest distance between the surfaces, along the slave's normal; 0
    /// is a tenth of the longer of the two mean edges.
    double mMaxGap = 0.0;
    /// The greatest angle between the facets' planes, in degrees.
    double mNormalAngle = 45.0;
    /// The degree the quadrature is exact to; 0 is 2 between triangles and 4
    /// when a quad is involved.
    int mOrder = 0;
    /// Also return the quadrature points.
    bool mReturnQuadrature = false;
};

/// The matrices, and how much of the slave surface they cover.
struct MortarInterfaceResult {
    /// `slave points x master points`, `int psi_i N_j`.
    MeshOperatorResult mD;
    /// `slave points x slave points`, `int psi_i N_k`; diagonal for `Dual`.
    MeshOperatorResult mM;
    /// `M^-1 D`, for `Dual`; without entries for `Standard`. A row of a covered
    /// point sums to one.
    MeshOperatorResult mP;
    /// With `mReturnQuadrature`, one `vertex` cell per quadrature point, on the
    /// slave's facets: the weight, the global cell on either side, the
    /// reference coordinates in each facet (`[0, 1]`, from its own corners) and
    /// the gap along the slave's normal, positive towards it.
    Mesh mQuadrature;
    std::int64_t mNumSlaveFacets = 0;
    std::int64_t mNumMasterFacets = 0;
    /// Pairs of facets that overlap, and the quadrature points on them.
    std::int64_t mNumPairs = 0;
    std::int64_t mNumQuadrature = 0;
    double mSlaveArea = 0.0;
    double mMasterArea = 0.0;
    double mOverlapArea = 0.0;
    /// Slave facets covered less than their area (to one part in 10^6).
    std::int64_t mNumPartial = 0;
    /// Points of the slave surface no overlap reaches: their rows are empty.
    std::int64_t mNumUncovered = 0;
    /// Facets so little covered that they have no dual basis of their own and
    /// use the standard functions, lumped.
    std::int64_t mNumLumped = 0;
    /// The greatest distance found, and the limit it was held to.
    double mGap = 0.0;
    double mMaxGap = 0.0;
};

/**
 * @brief The mortar matrices from the points of @p rMaster to those of
 * @p rSlave (see the file comment).
 * @throws std::invalid_argument on a region that does not exist or holds no
 *         surface, a side without facets, or an option out of range.
 */
MESHIOPLUSPLUS_API MortarInterfaceResult mortar_interface(
    const Mesh& rSlave, const Mesh& rMaster, const MortarInterfaceOptions& rOptions = {});

}  // namespace meshioplusplus
