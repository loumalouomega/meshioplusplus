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
#pragma once

/**
 * @file detail/surface_outward.hpp
 * @brief Which way the components of a surface face, and which to turn so that
 * the whole faces outward, cavities inward (`diagnose`, `repair`).
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 */

// System includes
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

// Project includes (private, not installed)
#include "surface_topology.hpp"

namespace meshioplusplus::detail {

/// A closed, consistently wound component.
struct ClosedSide {
    std::size_t mComponent = 0;
    double mVolume = 0.0;  ///< signed: positive when it faces outward
    double mArea = 0.0;
    bool mCavity = false;  ///< inside an odd number of the others

    /// Folded flat to within @p Tolerance: it encloses nothing.
    bool IsFlat(double Tolerance) const { return 2.0 * std::fabs(mVolume) <= Tolerance * mArea; }
    /// It faces outward though it bounds a cavity, or inward though it does not.
    bool FacesWrongWay() const { return (mVolume < 0.0) != mCavity; }
};

/// Every closed, consistently wound component, ascending. @p pXyz holds three
/// coordinates per point.
std::vector<ClosedSide> closed_component_sides(const SurfaceTopology& rTopology,
                                               const double* pXyz);

struct OutwardTurns {
    std::vector<std::uint8_t> mTurn;  ///< per component
    std::int64_t mNumTurned = 0;
    std::int64_t mNumCavities = 0;   ///< closed components facing inward on purpose
    std::int64_t mNumUndecided = 0;  ///< neither side is the outside: a sheet, or folded flat
};

/**
 * @brief The components to turn so that each faces outward, or inward when it
 * bounds a cavity.
 *
 * A closed component's side is the sign of its volume. An open one's is read off
 * its own winding number on the two sides of its largest face: they add up to a
 * positive number when it faces away from the space it wraps, and to nothing for
 * a flat sheet, which is left as it is. Components with an inconsistent or
 * non-manifold edge are not turned.
 * @param Tolerance a length; thinner closed components count as flat.
 */
OutwardTurns outward_turns(const SurfaceTopology& rTopology, const double* pXyz, double Tolerance);

/**
 * @brief Turn the 2-D cells of a mesh to agree with their neighbours, and with
 * @p Outward to face outward as well: the orientation steps of `repair`.
 * @return counts: `num_inconsistent_edges_before`, `num_inconsistent_edges_after`,
 *         `num_flipped`, `num_components`, `num_unorientable`,
 *         `num_components_turned`, `num_cavities`, `num_undecided`.
 */
RepairStepResult orient_surface_cells(const Mesh& rMesh, bool Outward);

}  // namespace meshioplusplus::detail
