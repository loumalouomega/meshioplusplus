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
 * @file operations/deform_arap.hpp
 * @brief As-rigid-as-possible deformation of a surface or a volume (O. Sorkine
 * and M. Alexa, "As-rigid-as-possible surface modeling", SGP 2007; I. Chao,
 * U. Pinkall, P. Sanan and P. Schroeder, "A simple geometric model for elastic
 * deformations", ACM TOG 29(4), 2010).
 *
 * Some points are held (`mFixedRegion`, `mFixedPoints`), some are put where the
 * caller says (the handles), and the rest of the mesh follows by turning rather
 * than by shearing or shrinking: it minimises how far the deformation gradient
 * of every triangle or tetrahedron is from a rotation, so a bent bar keeps its
 * cross-section where `morph`, a linear solve, flattens it at the elbow.
 *
 * - **The cells.** With a volume cell in the mesh, its tetrahedra; otherwise its
 *   triangles. Hexahedra, wedges, pyramids, quads and polygons are cut into
 *   simplices as `convert_cells(mode="simplexify")` cuts them, for the energy
 *   only. Higher-order cells and polyhedra are refused, naming the operation
 *   that makes them linear.
 * - **The energy.** Tetrahedra: `sum V_t |F_t - R_t|^2`. Triangles: the
 *   cotangent-weighted edges of each vertex's triangles (*spokes and rims*,
 *   consistent, so it converges under refinement and never goes below zero), or
 *   of its own edges only with `mSpokesAndRims` off (the 2007 paper's).
 * - **The solve.** Rotations and positions are solved for in turn. The matrix of
 *   the positions never changes, so it is factored once. Positions start from
 *   the harmonic extension of the handles' displacements; Anderson
 *   acceleration, taken back whenever it would raise the energy, makes the
 *   steps longer.
 * - **What stands still.** A point no cell of the top dimension uses keeps its
 *   place unless it is a handle, and so does a connected piece of the mesh with
 *   neither a handle nor a fixed point.
 *
 * A handle that is also fixed is a handle. Points move; connectivity, data and
 * regions pass through. The result is the same for any number of threads.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// What `deform_arap` holds and moves.
struct ArapOptions {
    /// A Point or Cell region whose points stay where they are (empty: none).
    std::string mFixedRegion;
    /// Points that stay where they are, beside the region's.
    std::vector<std::int64_t> mFixedPoints;
    /// The points to move, and where to: `3 * M` coordinates, `x, y, z` of each.
    std::vector<std::int64_t> mHandlePoints;
    std::vector<double> mHandlePositions;
    /// Point data of displacements, `(n, dim)` or `(n, 3)`: every point whose row
    /// is finite is a handle, moved by it; a row with a NaN leaves its point free.
    std::string mHandleArray;
    /// Local and global steps to take at most.
    std::int64_t mMaxIterations = 25;
    /// Stop once no point moves by more than this times the bounding box's
    /// diagonal in one step.
    double mTolerance = 1e-5;
    /// Triangles: the rigidity of a vertex covers the edges opposite to it too.
    bool mSpokesAndRims = true;
};

/// What `deform_arap` did.
struct ArapResult {
    /// The deformed mesh.
    Mesh mMesh;
    /// Points that moved, and the farthest any did.
    std::int64_t mNumNodesMoved = 0;
    double mMaxDisplacement = 0.0;
    /// Volume cells with a negative signed volume afterwards.
    std::int64_t mNumInverted = 0;
    /// Handles, points held (the fixed ones and those that stand still for want
    /// of a constraint), and points solved for.
    std::int64_t mNumHandles = 0;
    std::int64_t mNumFixed = 0;
    std::int64_t mNumFree = 0;
    /// Steps taken, and whether the last one was within the tolerance.
    std::int64_t mIterations = 0;
    bool mConverged = false;
    /// The mean over the area or volume of `|F - R|^2`, the squared distance of
    /// the deformation gradient from a rotation: 0 for a rigid motion.
    double mEnergy = 0.0;
};

/**
 * @brief Move the handles and let the rest of @p rMesh follow as rigidly as it
 *        can (see the file comment).
 * @throws std::invalid_argument without a handle, on a point index outside the
 *         mesh, a point given two positions, positions that are not `3 * M`
 *         finite numbers, an unknown region or array, `mMaxIterations` below 1,
 *         a negative tolerance, a third coordinate for a mesh in the plane, or a
 *         mesh with no linear cell of dimension 2 or 3.
 */
MESHIOPLUSPLUS_API ArapResult deform_arap(const Mesh& rMesh, const ArapOptions& rOptions);

}  // namespace meshioplusplus
