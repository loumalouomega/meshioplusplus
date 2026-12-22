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
 * @file operations/intrinsic_delaunay.hpp
 * @brief The intrinsic Delaunay triangulation of a triangle surface and the
 * cotangent Laplacian and lumped mass over it (Bobenko and Springborn, "A
 * discrete Laplace-Beltrami operator for simplicial surfaces", 2007; Fisher,
 * Springborn, Schroeder and Bobenko, 2007).
 *
 * A needle or cap triangle gives an edge opposite two wide angles a negative
 * cotangent weight, and the discrete maximum principle goes with it. This
 * operation flips such edges in the metric of the edge lengths alone, as if
 * the two triangles were unfolded into a plane, until every interior edge has
 * a non-negative weight. The surface is the same surface: no point moves,
 * appears or changes its number, and distances along it are unchanged. Only
 * the triangles the operators are assembled on differ.
 *
 * The triangles returned are therefore not a mesh to draw: an edge is a
 * geodesic across the input triangles, two edges may join the same two points,
 * and an edge may join a point to itself.
 *
 * An edge on the boundary has one opposite angle and nothing to flip across,
 * so its weight can stay negative; so can that of an edge of three or more
 * triangles, or one across which a non-orientable piece cannot be oriented. A
 * zero-area triangle is left out and counted, as everywhere. Serial and
 * deterministic: the same on every backend.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"

namespace meshioplusplus {

/// How `intrinsic_delaunay` flips.
struct IntrinsicDelaunayOptions {
    /// The flip cap; 0 takes 10^8 plus 1000 per triangle. The flips end by
    /// themselves; the cap is a guard.
    std::int64_t mMaxFlips = 0;
};

/// What `intrinsic_delaunay` found.
struct IntrinsicDelaunayResult {
    /// The cotangent stiffness over the intrinsic triangles, `n x n`.
    MeshOperatorResult mLaplacian;
    /// The lumped (one-third area) mass over them, diagonal, `n x n`.
    MeshOperatorResult mMass;
    /// The intrinsic triangles' corners, `(T, 3)` flat.
    std::vector<std::int64_t> mTriangles;
    /// The length of the edge opposite each corner, `(T, 3)` flat.
    std::vector<double> mEdgeLengths;
    std::int64_t mNumFlips = 0;
    /// Edges between two triangles, the ones the guarantee is about.
    std::int64_t mNumInteriorEdges = 0;
    std::int64_t mNumBoundaryEdges = 0;
    /// Non-manifold edges, and those where the orientation conflicts.
    std::int64_t mNumFixedEdges = 0;
    /// Interior edges with a negative weight, beyond rounding.
    std::int64_t mNumNegativeBefore = 0;
    std::int64_t mNumNegativeAfter = 0;
    /// The least interior weight `(cot a + cot b) / 2`.
    double mMinCotanWeightBefore = 0.0;
    double mMinCotanWeightAfter = 0.0;
    /// Zero-area triangles left out.
    std::int64_t mNumDegenerate = 0;
    /// False when `mMaxFlips` stopped the flips.
    bool mConverged = true;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Flip @p rMesh's triangle surface to intrinsic Delaunay.
 * @throws std::invalid_argument on a negative `mMaxFlips`, or a mesh
 *         `mesh_operator` refuses as a triangle surface.
 */
MESHIOPLUSPLUS_API IntrinsicDelaunayResult
intrinsic_delaunay(const Mesh& rMesh, const IntrinsicDelaunayOptions& rOptions = {});

}  // namespace meshioplusplus
