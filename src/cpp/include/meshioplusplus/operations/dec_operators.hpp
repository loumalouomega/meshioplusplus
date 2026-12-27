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
 * @file operations/dec_operators.hpp
 * @brief Discrete exterior calculus on a triangle or tetrahedral mesh: the
 * incidence matrices that are its gradient, curl and divergence, the Hodge
 * stars that carry its metric, and the Helmholtz-Hodge decomposition built from
 * them (roadmap 15.12).
 *
 * A 0-form has a value per point, a 1-form per edge (the line integral along
 * it), a 2-form per face (the flux through it), a 3-form per tetrahedron. The
 * exterior derivatives are the signed incidences and know nothing of lengths:
 *
 * - `d0` (edges x points): the gradient, `value[hi] - value[lo]`;
 * - `d1` (faces x edges): the curl, the circulation around each face;
 * - `d2` (tetrahedra x faces): the divergence, the flux out of each cell.
 *
 * `d1 d0` and `d2 d1` are zero exactly, not to rounding.
 *
 * ### Orientation
 *
 * Edges run from their lower to their higher point index and are numbered in
 * that lexicographic order. On a triangle mesh the faces are the triangles, in
 * input order and with their own winding. On a tetrahedral mesh they are the
 * distinct triangles in lexicographic order of their sorted points, wound in
 * that order, and a tetrahedron's boundary is oriented by its node order.
 *
 * ### Hodge stars
 *
 * Each star is diagonal: the measure of the dual cell over that of the simplex.
 *
 * | `DecStar` | `*0` | `*1` | `*2` (tetrahedra) |
 * | --- | --- | --- | --- |
 * | `Cotan` | barycentric | the cotangent weights | barycentric |
 * | `Circumcentric` | Voronoi | Voronoi | Voronoi |
 * | `Barycentric` | barycentric | barycentric | barycentric |
 *
 * With `Cotan`, `d0^T *1 d0` is the cotangent Laplacian of `mesh_operator`. On
 * triangles its `*1` is the circumcentric one; on tetrahedra the two differ,
 * and only this one gives that Laplacian. Both are zero or negative where a
 * simplex is obtuse; `mPositive` raises every entry to at least a
 * thousandth of the barycentric one, which is always positive, at the price of
 * that identity on those edges. The last star
 * (`*2` on triangles, `*3` on tetrahedra) is one over the measure.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"

namespace meshioplusplus {

/// How the diagonal Hodge stars are built.
enum class DecStar : std::int32_t { Cotan = 0, Circumcentric = 1, Barycentric = 2 };

/// Parses `cotan`, `circumcentric` or `barycentric`; throws on anything else.
MESHIOPLUSPLUS_API DecStar dec_star_from_name(const std::string& rName);

/// Options for `dec_operators`.
struct DecOperatorsOptions {
    DecStar mStar = DecStar::Cotan;
    /// Raise every star entry to at least a thousandth of the barycentric one.
    bool mPositive = false;
};

/// The complex: its simplices, its incidence matrices and its stars.
struct DecOperatorsResult {
    /// 2 (triangles) or 3 (tetrahedra).
    std::int32_t mDim = 0;
    std::int64_t mNumPoints = 0;
    /// `(lo, hi)` per edge.
    std::vector<std::int64_t> mEdges;
    /// Three points per face, in the face's own orientation.
    std::vector<std::int64_t> mFaces;
    MeshOperatorResult mD0;
    MeshOperatorResult mD1;
    /// Empty (0 x faces) on a triangle mesh.
    MeshOperatorResult mD2;
    /// The diagonals, by the degree of the form; `mStar3` is empty on triangles.
    std::vector<double> mStar0;
    std::vector<double> mStar1;
    std::vector<double> mStar2;
    std::vector<double> mStar3;
    /// Star entries `mPositive` raised.
    std::int64_t mNumClamped = 0;
    /// Cells without a measure: in the incidences, but not in the stars.
    std::int64_t mNumDegenerate = 0;
};

/**
 * @brief The exterior derivatives and Hodge stars of a mesh of triangles, or
 * of tetrahedra (see the file comment).
 * @throws std::invalid_argument on another cell type (lines and vertices beside
 *         triangles are ignored), no cell, or every cell degenerate.
 */
MESHIOPLUSPLUS_API DecOperatorsResult dec_operators(const Mesh& rMesh,
                                                    const DecOperatorsOptions& rOptions = {});

/// Suffixes of the arrays `helmholtz_hodge` adds, after the field's name.
inline constexpr const char* kHodgeExactSuffix = ":exact";
inline constexpr const char* kHodgeCoexactSuffix = ":coexact";
inline constexpr const char* kHodgeHarmonicSuffix = ":harmonic";
inline constexpr const char* kHodgePotentialSuffix = ":potential";
inline constexpr const char* kHodgeStreamSuffix = ":stream";
inline constexpr const char* kHodgeDivergenceSuffix = ":divergence";
inline constexpr const char* kHodgeCurlSuffix = ":curl";

/// Options for `helmholtz_hodge`.
struct HelmholtzHodgeOptions {
    /// The field. Required.
    std::string mArray;
    /// `Point` or `Cell`: a 2- or 3-component vector array, turned into a
    /// 1-form by integrating along each edge (the mean of its two points, or of
    /// the cells around it). `Field`: a 1-form itself, one value per edge in
    /// the order of `dec_operators`.
    DataLocation mLocation = DataLocation::Point;
    DecStar mStar = DecStar::Cotan;
    /// The relative residual the iterative solves stop at.
    double mTolerance = 1e-13;
    bool mOverwrite = false;
};

/// The three parts of the field, and how much of it each is.
struct HelmholtzHodgeResult {
    /**
     * The mesh with, for a field `u`:
     * - `cell_data` `u:exact`, `u:coexact`, `u:harmonic`: the parts as vectors
     *   at the cells' centroids (their Whitney interpolation), and `u:curl`;
     * - `point_data` `u:potential` (the gradient of which is the exact part,
     *   zero at the lowest point of each piece) and `u:divergence`;
     * - `cell_data` `u:stream` on triangles, the stream function of the
     *   coexact part;
     * - `field_data` `u:exact`, `u:coexact`, `u:harmonic`: the 1-forms, one
     *   value per edge.
     */
    Mesh mMesh;
    std::int64_t mNumEdges = 0;
    /// Star entries raised to keep the star positive.
    std::int64_t mNumClamped = 0;
    /// The squared norms `omega^T *1 omega`; the parts add up to the total.
    double mEnergy = 0.0;
    double mEnergyExact = 0.0;
    double mEnergyCoexact = 0.0;
    double mEnergyHarmonic = 0.0;
};

/**
 * @brief Splits a vector field into a gradient, a curl and what is neither:
 * `omega = d0 alpha + *1^-1 d1^T beta + h`.
 *
 * The three are orthogonal in the inner product of `*1`, whose entries are made
 * positive as `mPositive` does. `h` has neither divergence nor curl; it is zero
 * on a mesh without holes or handles, and spans one direction per hole or two
 * per handle otherwise. No condition is set on the boundary: the potential is
 * free there, and the coexact part has no circulation along it to spare.
 * @throws std::invalid_argument as `dec_operators`, and on a missing or wrongly
 *         shaped array, an edge form of another length, or an existing output.
 */
MESHIOPLUSPLUS_API HelmholtzHodgeResult helmholtz_hodge(const Mesh& rMesh,
                                                        const HelmholtzHodgeOptions& rOptions);

}  // namespace meshioplusplus
