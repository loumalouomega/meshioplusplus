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
 * @file operations/vector_field_topology.hpp
 * @brief The topological skeleton of a vector field: its critical points
 * (where the vector vanishes), what the flow does around each, and the
 * separatrices leaving the saddles (roadmap 15.9).
 *
 * The scalar counterpart is `critical_points`, whose field is a gradient; a
 * general vector field also turns, so the matrix that classifies a point is not
 * symmetric and its eigenvalues may be complex.
 *
 * ### Finding the zeroes
 *
 * On a triangle or a tetrahedron the interpolated field is linear and has at
 * most one isolated zero, found by solving for its barycentric coordinates. On
 * every other cell of `detail/reference_element.hpp` (quads, hexahedra, wedges,
 * pyramids, the quadratic and the Lagrange and Bezier families) damped Newton
 * iterations start from a grid of points inside it. A cell whose nodal (or, for
 * a higher order, Bernstein) values of some component all have one sign is
 * passed over. A cell on which the field vanishes along a line or everywhere,
 * such as those on a no-slip wall, has no isolated zero and gives none. A zero
 * on a shared facet, edge or vertex is found by each cell around it and
 * returned once.
 *
 * On a mesh of 2-D cells the field is taken in the plane of each cell.
 *
 * ### Classifying
 *
 * From the eigenvalues of the Jacobian `J_ij = dv_i/dx_j`, recovered at the
 * nodes by the quadratic patch fit of `estimate_error`'s `spr` and interpolated
 * (a higher-order cell uses its own). See `VectorFieldPointType`.
 *
 * ### Separatrices
 *
 * From each saddle, along the eigenvector of each real eigenvalue whose sign no
 * other has: `streamlines`' adaptive integrator starts a small step away on
 * either side and runs forward where the point repels (`vf:direction` 1) or
 * backward where it attracts (-1). In 3-D the other two eigenvalues span a
 * surface, which is not traced. A line that comes within that step of another
 * critical point ends in it.
 *
 * ### The result
 *
 * A mesh of one `vertex` cell per critical point, then `line` cells. The
 * critical points come first; the lines start at their saddle's own point.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Point data: the `VectorFieldPointType`, -1 on the lines' own points.
inline constexpr const char* kVectorFieldTypeName = "vf:type";
/// Point data: the eigenvalues, one column per dimension; NaN on the lines.
inline constexpr const char* kVectorFieldEigenRealName = "vf:eigenvalues_real";
inline constexpr const char* kVectorFieldEigenImagName = "vf:eigenvalues_imag";
/// Point data: the global index of the cell the zero is in; -1 on the lines.
inline constexpr const char* kVectorFieldCellName = "vf:cell";
/// Cell data: the critical point a line leaves, the one it ends in (-1 when it
/// does not), and 1 (with the flow) or -1 (against it). -1, -1, 0 on vertices.
inline constexpr const char* kVectorFieldSaddleName = "vf:saddle_id";
inline constexpr const char* kVectorFieldEndName = "vf:end_id";
inline constexpr const char* kVectorFieldDirectionName = "vf:direction";

/// What the field does around a critical point.
enum class VectorFieldPointType : std::int32_t {
    AttractingNode = 0,   ///< Real eigenvalues, all negative.
    RepellingNode = 1,    ///< Real eigenvalues, all positive.
    AttractingFocus = 2,  ///< A complex pair, every real part negative.
    RepellingFocus = 3,   ///< A complex pair, every real part positive.
    Saddle = 4,           ///< Real parts of both signs.
    Center = 5,           ///< A complex pair without growth.
    Degenerate = 6,       ///< A zero eigenvalue: the linear part does not tell.
};

/// Options for `vector_field_topology`.
struct VectorFieldTopologyOptions {
    /// The 2- or 3-component `point_data` field. Required.
    std::string mArray;
    /// Newton stops at this residual, relative to the greatest vector.
    double mTolerance = 1e-10;
    std::int64_t mMaxIterations = 50;
    /// Zeroes closer than this share of the diagonal are one.
    double mMergeTolerance = 1e-6;
    /// A complex pair is a center when its real part is at most this share of
    /// its modulus.
    double mCenterTolerance = 0.01;
    bool mTraceSeparatrices = true;
    /// Where the lines start off the saddle, as a share of the diagonal.
    double mOffset = 1e-3;
    /// The longest a line may be, as a multiple of the diagonal.
    double mMaxLength = 2.0;
    /// The step limit of a line; 0 is 20000.
    std::int64_t mMaxSteps = 0;
};

/// The skeleton, and the count of each kind of point.
struct VectorFieldTopologyResult {
    Mesh mMesh;
    std::int64_t mNumAttractingNodes = 0;
    std::int64_t mNumRepellingNodes = 0;
    std::int64_t mNumAttractingFoci = 0;
    std::int64_t mNumRepellingFoci = 0;
    std::int64_t mNumSaddles = 0;
    std::int64_t mNumCenters = 0;
    std::int64_t mNumDegenerate = 0;
    /// Lines traced, and those that end in another critical point.
    std::int64_t mNumSeparatrices = 0;
    std::int64_t mNumConnected = 0;
    /// Cells of a type that cannot be searched (polygons, polyhedra).
    std::int64_t mNumSkipped = 0;
};

/**
 * @brief Finds the critical points of a vector field and traces the
 * separatrices of its saddles (see the file comment).
 * @throws std::invalid_argument on a missing, `cell_data` or wrongly shaped
 *         array, a value that is not finite, a mesh without 2-D or 3-D cells,
 *         or an option out of range.
 */
MESHIOPLUSPLUS_API VectorFieldTopologyResult
vector_field_topology(const Mesh& rMesh, const VectorFieldTopologyOptions& rOptions);

/// `attracting_node`, `repelling_node`, `attracting_focus`, `repelling_focus`,
/// `saddle`, `center` or `degenerate`.
MESHIOPLUSPLUS_API const char* vector_field_point_type_name(VectorFieldPointType Type);

}  // namespace meshioplusplus
