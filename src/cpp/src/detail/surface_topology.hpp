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
 * @file detail/surface_topology.hpp
 * @brief What the repair family needs to know about a surface's connectivity:
 * its undirected edges and their uses, the fans of faces round each vertex, the
 * components, the boundary loops, and which components are closed.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * ### Definitions
 *
 *  - A **face** is a ring of `SurfaceRings` with its consecutive repeated
 *    corners removed (a quad collapsed onto a triangle is that triangle). A
 *    ring left with fewer than three corners, or that still visits a point
 *    twice, is no face and takes no part (`mNumDropped`).
 *  - An **edge** is used once (boundary), twice (manifold) or more often
 *    (non-manifold). A manifold edge is *inconsistent* when both faces walk it
 *    the same way.
 *  - A **fan** at a vertex is a set of face corners joined across manifold
 *    edges. A vertex with more than one fan is non-manifold. Non-manifold edges
 *    join nothing, so their ends have one fan per sheet.
 *  - A **component** is a set of faces joined across manifold edges, numbered by
 *    its lowest face.
 *  - A **boundary loop** is a set of boundary edges joined through fans: the
 *    loops the surface would have were every vertex split into its fans, so two
 *    holes that touch at a point make one loop. A chain ending on a non-manifold
 *    edge counts as a loop too.
 *
 * The edge table is the sort-based one of `slot_runs.hpp`; the union sweeps are
 * serial and the smaller root wins, so every number here is a function of the
 * connectivity alone, whatever the backend or thread count.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <vector>

// Project includes (private, not installed)
#include "slot_runs.hpp"
#include "surface_rings.hpp"

namespace meshioplusplus::detail {

/// Per component: the counts its Euler characteristic and closedness need.
struct SurfaceComponent {
    std::int64_t mFaces = 0;
    std::int64_t mEdges = 0;     ///< boundary and manifold edges
    std::int64_t mVertices = 0;  ///< fans, i.e. vertices once non-manifold ones are split
    std::int64_t mBoundaryEdges = 0;
    std::int64_t mNonManifoldUses = 0;  ///< uses of non-manifold edges
    std::int64_t mInconsistentEdges = 0;
    std::int64_t mFirstFace = -1;

    /// Every edge is manifold.
    bool IsClosed() const { return mBoundaryEdges == 0 && mNonManifoldUses == 0; }
    /// Closed, and every pair of neighbours agrees about the outside.
    bool IsClosedOriented() const { return IsClosed() && mInconsistentEdges == 0; }
    std::int64_t EulerCharacteristic() const { return mVertices - mEdges + mFaces; }
};

/// The connectivity of a surface; see the file comment.
struct SurfaceTopology {
    /// The faces that take part, `mCell` the global cell of each. A *slot* is an
    /// index into `mFaces.mNodes`: a face corner, and the edge from it to the
    /// face's next corner.
    SurfaceRings mFaces;
    std::int64_t mNumDropped = 0;               ///< rings that are no face
    std::vector<std::int64_t> mFaceOf;          ///< per slot: its face
    std::vector<std::int64_t> mEdgeOf;          ///< per slot: the edge it uses
    SlotRuns mEdges;                            ///< per edge: the slots using it, ascending
    std::vector<std::int64_t> mFanOf;           ///< per slot: the fan of its corner
    std::vector<std::int64_t> mFanNode;         ///< per fan: its vertex
    std::vector<std::int64_t> mNumFans;         ///< per point: how many fans (0: unused)
    std::vector<std::int64_t> mComponentOf;     ///< per face
    std::vector<SurfaceComponent> mComponents;  ///< by ascending lowest face
    std::vector<std::int64_t> mLoopOf;    ///< per edge: its boundary loop, -1 when not boundary
    std::vector<std::int64_t> mLoopSize;  ///< per loop: its edge count

    std::size_t NumFaces() const { return mFaces.NumFaces(); }
    std::size_t NumEdges() const { return mEdges.NumRuns(); }

    /// The slot after @p Slot round its face.
    std::int64_t Next(std::int64_t Slot) const {
        const std::int64_t f = mFaceOf[static_cast<std::size_t>(Slot)];
        const std::int64_t end = mFaces.mStart[static_cast<std::size_t>(f) + 1];
        return Slot + 1 < end ? Slot + 1 : mFaces.mStart[static_cast<std::size_t>(f)];
    }
    /// The point at @p Slot.
    std::int64_t Node(std::int64_t Slot) const {
        return mFaces.mNodes[static_cast<std::size_t>(Slot)];
    }
    /// Whether the use at @p Slot walks its edge from the lower to the higher id.
    bool Forward(std::int64_t Slot) const { return Node(Slot) < Node(Next(Slot)); }
    /// The @p K-th slot using edge @p Edge.
    std::int64_t Use(std::size_t Edge, std::size_t K) const {
        return static_cast<std::int64_t>(mEdges.Begin(Edge)[K]);
    }
    /// The edge is manifold and both its faces walk it the same way.
    bool IsInconsistent(std::size_t Edge) const {
        return mEdges.Size(Edge) == 2 && Forward(Use(Edge, 0)) == Forward(Use(Edge, 1));
    }
};

/**
 * @brief Build the topology of @p rRings over @p NumPoints points.
 * Every node id must lie in `[0, NumPoints)` (what `surface_rings` returns).
 */
SurfaceTopology build_surface_topology(const SurfaceRings& rRings, std::size_t NumPoints);

/// Which faces to turn so that neighbours across manifold edges agree.
struct SurfaceOrientation {
    std::vector<std::uint8_t> mFlip;          ///< per face, relative to its component's lowest
    std::vector<std::uint8_t> mUnorientable;  ///< per component: no choice of flips works
};

/// Solve the orientation of every component (a parity union over its manifold edges).
SurfaceOrientation orient_surface(const SurfaceTopology& rTopology);

}  // namespace meshioplusplus::detail
