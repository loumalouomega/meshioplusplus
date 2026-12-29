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
 * @file detail/bernstein_jacobian.hpp
 * @brief The Jacobian determinant of a curved cell in the Bernstein basis, and
 * a proof of its sign over the whole cell (roadmap 16.1.1; A. Johnen, J.-F.
 * Remacle and C. Geuzaine, "Geometrical validity of curvilinear finite
 * elements", J. Comput. Phys. 233, 2013).
 *
 * A **core-private** header: nothing installed names it. It is the form of
 * `curved_triangle.hpp` and `curved_quad.hpp` for any cell type of orders 1 to
 * 4 but the pyramid: `check_curved_jacobian`, `untangle_curved` and the
 * untangler of `mesh_cad_surface` share it.
 *
 * The determinant of a cell of order p is a polynomial: of degree 2(p - 1) on a
 * triangle and 3(p - 1) on a tetrahedron, 2p - 1 along each side of a quad and
 * 3p - 1 of a hexahedron, 3p - 2 over a wedge's triangle and 3p - 1 along it. Its
 * Bernstein coefficients bound it from both sides, and those at the corners are
 * its values there. So a cell whose coefficients are all positive is valid
 * everywhere, one with a corner value that is not is folded, and in between the
 * polynomial is split in two (de Casteljau) until each part is one or the
 * other.
 *
 * The coefficients come from the determinant's values on the equispaced
 * lattice of its degree, by the inverse of the Bernstein matrix, one factor
 * (a simplex or a line) at a time; what that adds in round-off is estimated, and a
 * sign within it is left undecided. Tables are built once per cell type.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/// The tables of one cell type.
struct BernsteinElement {
    int mDim = 0;    ///< 2 for a surface cell, 3 for a solid
    int mOrder = 0;  ///< of the cell
    std::size_t mNumNodes = 0;
    std::size_t mNumCorners = 0;
    /// Coefficients (and samples) of the determinant.
    std::size_t mNumCoefficients = 0;
    /// Per sample and node, the shape function's gradient.
    std::vector<Vec3> mGrad;
    /// Per node and corner, the straight-sided cell's weight of that corner
    /// where the node is; a node lies on the facets whose corners hold all of
    /// its weight.
    std::vector<double> mWeights;
    /// Which coefficients are values at the cell's corners.
    std::vector<std::size_t> mCornerCoefficients;

    /// One factor of the lattice: a square matrix from samples to coefficients
    /// (row-major), and its place in the index.
    struct Factor {
        std::size_t mSize = 0;
        std::size_t mStride = 1;
        std::vector<double> mMatrix;
    };
    std::vector<Factor> mFactors;
    /// How far a coefficient can be off by round-off, over the largest: the
    /// change of basis amplifies it, up to about 1e-5 on hexahedra of order 4.
    double mRoundOff = 0.0;
    /// The lines of coefficients along each direction the cell can be split:
    /// per direction, the lines one after the other in mLines.
    struct Direction {
        std::vector<std::size_t> mStart;
        std::vector<std::size_t> mLines;
    };
    std::vector<Direction> mDirections;

    double Weight(std::size_t Node, std::size_t Corner) const {
        return mWeights[Node * mNumCorners + Corner];
    }
    bool IsCorner(std::size_t Node) const { return Node < mNumCorners; }
};

/// The tables for cells of @p Type with @p NumNodes nodes, or null for a type
/// (a pyramid, a curve, an order above 4) that has none.
const BernsteinElement* bernstein_element(CellType Type, std::size_t NumNodes);

/// Scratch the functions below reuse.
struct BernsteinScratch {
    std::vector<Vec3> mColumns;
    std::vector<double> mWork;
    std::vector<double> mSlope;
};

/// The coefficients of the determinant of the cell with points @p pX. A surface
/// cell's is taken against the unit normal @p rNormal.
void bernstein_coefficients(const BernsteinElement& rE, const Vec3* pX, const Vec3& rNormal,
                            double* pOut, BernsteinScratch& rScratch);

/**
 * @brief The coefficients and how each changes with node @p Node: moving it by
 * `d` adds `dot(pSlope[k], d)` to coefficient `k`, exactly.
 */
void bernstein_coefficients_and_slope(const BernsteinElement& rE, const Vec3* pX,
                                      const Vec3& rNormal, std::size_t Node, double* pOut,
                                      Vec3* pSlope, BernsteinScratch& rScratch);

/// What is known of the determinant's sign.
enum class JacobianVerdict : std::int8_t { Invalid = -1, Undecided = 0, Valid = 1 };

struct JacobianBounds {
    JacobianVerdict mVerdict = JacobianVerdict::Undecided;
    /// The determinant is nowhere less than this ...
    double mLower = 0.0;
    /// ... and somewhere this small.
    double mSampled = 0.0;
    /// The largest coefficient in magnitude.
    double mLargest = 0.0;
};

/// Decide the sign from the coefficients @p pB, splitting into at most
/// @p MaxParts parts. With @p Tighten, a valid cell is split too, until the
/// two bounds are within a hundredth of the largest coefficient.
JacobianBounds bernstein_bounds(const BernsteinElement& rE, const double* pB,
                                std::size_t MaxParts = 4096, bool Tighten = false);

/// The unit normal of a surface cell with its sides straight (from its
/// corners), zero when it has none.
Vec3 bernstein_corner_normal(const BernsteinElement& rE, const Vec3* pX);

}  // namespace meshioplusplus::detail
