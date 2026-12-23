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
#pragma once

/**
 * @file detail/boundary_loops.hpp
 * @brief The holes of a surface as simple loops, and which of them the caller wants
 * open (`fill_holes`, `wrap` with `mLocal`).
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 */

// System includes
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "surface_topology.hpp"

namespace meshioplusplus::detail {

/// A simple loop: edge k runs from mPoints[k] to the next one, against the face that
/// owns the topology slot mSlots[k].
struct BoundaryLoop {
    std::vector<std::int64_t> mPoints;
    std::vector<std::int64_t> mSlots;
};

struct BoundaryLoops {
    std::vector<BoundaryLoop> mSimple;
    std::int64_t mBroken = 0;  ///< walks that do not close
};

/// Walk the boundary edges against the faces, staying in one fan of faces at every
/// vertex; a walk that meets a vertex twice is cut into simple loops there.
BoundaryLoops trace_boundary_loops(const SurfaceTopology& rTop);

/// The edges and points of the regions whose holes stay open.
struct KeptBoundaries {
    std::set<std::pair<std::int64_t, std::int64_t>> mEdges;  ///< sorted pairs
    std::vector<std::vector<std::int64_t>> mPointSets;       ///< each sorted
};

/// @throws std::invalid_argument, naming @p pOp, for a name that is no region.
KeptBoundaries kept_boundaries(const Mesh& rMesh, const std::vector<std::string>& rNames,
                               const char* pOp);

/// Whether a loop has an edge among those kept, or every point in one of the sets.
bool is_kept_boundary(const KeptBoundaries& rKept, const BoundaryLoop& rLoop);

}  // namespace meshioplusplus::detail
