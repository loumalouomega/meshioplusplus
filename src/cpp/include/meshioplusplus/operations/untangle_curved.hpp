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
 * @file operations/untangle_curved.hpp
 * @brief Whether curved cells are valid everywhere, proved, and mending those
 * that are not (roadmap 16.1).
 *
 * A cell of order two or more is folded where its Jacobian determinant is not
 * positive, and that can happen between the points a solver or `compute_quality`
 * looks at. `check_curved_jacobian` decides it for the whole cell: the
 * determinant is a polynomial, its Bernstein coefficients bound it from both
 * sides, and splitting the cell closes the gap (A. Johnen, J.-F. Remacle and C.
 * Geuzaine, "Geometrical validity of curvilinear finite elements", J. Comput.
 * Phys. 233, 2013). `untangle_curved` moves nodes until that proof holds, with
 * the moving log barrier of T. Toulorge, C. Geuzaine, J.-F. Remacle and J.
 * Lambrechts ("Robust untangling of curvilinear meshes", J. Comput. Phys. 254,
 * 2013): the nodes on edges, faces and inside cells first, then the inner corners
 * too.
 *
 * **Cells.** Triangles, quads, tetrahedra, hexahedra and wedges of orders 1 to
 * 4: the linear types, `triangle6`, `quad8`, `quad9`, `tetra10`,
 * `hexahedron20`, `hexahedron27`, `wedge15`, `wedge18`, the fixed types of
 * orders 3 and 4 (`triangle10`, `tetra20`, `hexahedron64`, ...) and the
 * `VTK_LAGRANGE_*` and `VTK_BEZIER_*` cells. Pyramids, polyhedra, higher orders
 * and curves are skipped, and counted.
 *
 * A surface cell's determinant is taken against its own normal, that of the
 * cell with straight sides; in a 2-D mesh, against +z.
 *
 * @see doc/untangle_curved.md, doc/untangle_curved_plan.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Cell data (Float64): the proved lower bound of the determinant.
inline constexpr const char* kCurvedBoundName = "curved:bound";
/// Cell data (Float64): the least determinant met.
inline constexpr const char* kCurvedSampledName = "curved:sampled";
/// Cell data (Float64): the bound over the largest coefficient, 1 for a cell
/// whose determinant is constant.
inline constexpr const char* kCurvedScaledName = "curved:scaled";
/// Cell data (Int32): 1 valid, 0 undecided, -1 folded, -2 not checked.
inline constexpr const char* kCurvedStatusName = "curved:status";

/// Options for `check_curved_jacobian`.
struct CheckCurvedJacobianOptions {
    /// Attach the four `curved:*` cell data.
    bool mAttach = true;
    /// Close the gap between the two bounds of valid cells to a hundredth of the
    /// determinant's size, instead of stopping at the proof.
    bool mTighten = false;
    /// Parts a cell may be split into before it is left undecided; at least 1.
    std::int64_t mMaxParts = 4096;
};

/// What `check_curved_jacobian` found.
struct CheckCurvedJacobianResult {
    /// The input, with the cell data when asked for.
    Mesh mMesh;
    std::int64_t mNumChecked = 0;
    std::int64_t mNumValid = 0;
    std::int64_t mNumInvalid = 0;
    std::int64_t mNumUndecided = 0;
    std::int64_t mNumSkipped = 0;  ///< surface and volume cells not checked
    /// Over the cells checked (0 when there is none).
    double mMinBound = 0.0;
    double mMinSampled = 0.0;
    double mMinScaled = 0.0;
    /// The cell with the least `curved:scaled` (global index), or -1.
    std::int64_t mWorstCell = -1;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Prove the sign of every curved cell's Jacobian determinant.
 * @throws std::invalid_argument on a cell naming a missing point or a bad option.
 */
MESHIOPLUSPLUS_API CheckCurvedJacobianResult
check_curved_jacobian(const Mesh& rMesh, const CheckCurvedJacobianOptions& rOptions = {});

/// Options for `untangle_curved`.
struct UntangleCurvedOptions {
    /// Keep the points on the mesh's boundary.
    bool mFixBoundary = true;
    /// More points to keep: empty, or one entry per point (nonzero keeps it).
    std::vector<std::uint8_t> mFrozen;
    /// Move inner corners too, once the other nodes have settled.
    bool mMoveCorners = true;
    /// Go on until every cell's least coefficient is this part of the
    /// determinant of the cell with straight sides; in [0, 1).
    double mTarget = 0.1;
    /// Sweeps at most for each of the two rounds; at least 1.
    std::int64_t mMaxIterations = 100;
    /// Rings of cells around one short of the target whose nodes move.
    std::int64_t mRings = 1;
};

/// What `untangle_curved` did.
struct UntangleCurvedResult {
    /// The mesh with its points moved.
    Mesh mMesh;
    std::int64_t mNumChecked = 0;
    std::int64_t mNumSkipped = 0;
    /// Cells not proved valid, before and after.
    std::int64_t mNumInvalidBefore = 0;
    std::int64_t mNumInvalidAfter = 0;
    /// The least `curved:scaled`.
    double mMinScaledBefore = 0.0;
    double mMinScaledAfter = 0.0;
    std::int64_t mNumMoved = 0;  ///< points moved
    double mMaxDisplacement = 0.0;
    std::int64_t mIterations = 0;  ///< sweeps run
    std::vector<std::string> mWarnings;
};

/**
 * @brief Untangle the curved cells of @p rMesh (see the file comment): the
 * solids, or the surface cells of a mesh without solids.
 *
 * The points of cells that are skipped, and of a curved surface in space, stay
 * where they are. Connectivity, data and regions pass through. The result has
 * never more folded cells than the input. Runs in parallel with the same result
 * for any number of threads.
 * @throws std::invalid_argument on a mesh without a cell it knows, a `mFrozen`
 *         mask of the wrong length, a cell naming a missing point or a bad
 *         option.
 */
MESHIOPLUSPLUS_API UntangleCurvedResult untangle_curved(const Mesh& rMesh,
                                                        const UntangleCurvedOptions& rOptions = {});

}  // namespace meshioplusplus
