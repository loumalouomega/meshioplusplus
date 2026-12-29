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
 * @file detail/curved_barrier.hpp
 * @brief Untangle curved cells by the moving log barrier on their Bernstein
 * coefficients (roadmap 16.1.2; T. Toulorge, C. Geuzaine, J.-F. Remacle and J.
 * Lambrechts, "Robust untangling of curvilinear meshes", J. Comput. Phys. 254,
 * 2013).
 *
 * A **core-private** header: nothing installed names it. `untangle_curved` runs
 * it on any mesh and `mesh_cad_surface` on the nodes inside a CAD face.
 *
 * With `b` a coefficient of a cell's Jacobian determinant over that of the
 * cell with straight sides, a cell costs the mean of
 * `-log(b - e) + (b - 1)^2 / 2`, where the barrier `e` is 0 for a cell proved
 * valid and just under its least `b` for another, and follows it up. Every
 * coefficient is linear in one node's position, so with the other nodes held the
 * cost is convex: each visit takes up to three Newton steps with a line search
 * and keeps a step only when the cost drops. A node on a surface moves in its
 * tangent plane and is put back on the surface, and the cost checked there.
 *
 * A sweep visits the nodes near the cells short of the target, one colour (no
 * two of a colour share a cell) after the other and each colour in parallel, so
 * the result does not depend on the number of threads.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

// Project includes
#include "bernstein_jacobian.hpp"

namespace meshioplusplus::detail {

/// One cell: its tables, where its nodes start in the connectivity, and the
/// normal a surface cell's determinant is taken against.
struct BarrierCell {
    const BernsteinElement* mpElement = nullptr;
    std::size_t mFirst = 0;
    Vec3 mNormal{0.0, 0.0, 0.0};
};

/// One node that may move.
struct BarrierNode {
    std::int64_t mPoint = 0;
    /// Moved only once the nodes that are not late have settled.
    bool mLate = false;
};

/// How a node moves. Without callbacks, anywhere.
struct BarrierMotion {
    /// The directions node `N` may take at its present place; how many (1 to 3).
    std::function<int(std::size_t N, std::array<Vec3, 3>& rAxes)> mAxes;
    /// Where node `N` comes to from its present place, `D` along the axes.
    std::function<Vec3(std::size_t N, const std::array<double, 3>& rD)> mPlace;
    /// Node `N` has moved by `D`.
    std::function<void(std::size_t N, const std::array<double, 3>& rD)> mKeep;
};

struct BarrierOptions {
    /// Stop when every cell's least coefficient is this part of its
    /// straight-sided determinant.
    double mTarget = 0.1;
    /// Sweeps at most, for each of the two rounds (without and with late nodes).
    std::int64_t mMaxSweeps = 100;
    /// Rings of cells around one short of the target whose nodes move.
    std::int64_t mRings = 1;
    /// Run in the calling thread alone, for callbacks that need it.
    bool mSerial = false;
};

struct BarrierReport {
    std::int64_t mSweeps = 0;
    std::int64_t mMoves = 0;  ///< visits that moved a node
};

/// Move @p rNodes in the packed points @p pX to untangle @p rCells, whose nodes
/// are in @p rConn.
BarrierReport curved_barrier_untangle(const std::vector<BarrierCell>& rCells,
                                      const std::vector<std::int64_t>& rConn, double* pX,
                                      const std::vector<BarrierNode>& rNodes,
                                      const BarrierMotion& rMotion, const BarrierOptions& rOptions);

/// The points of a cell with straight sides on the same corners.
void curved_barrier_straight(const BernsteinElement& rE, const Vec3* pX, Vec3* pOut);

}  // namespace meshioplusplus::detail
