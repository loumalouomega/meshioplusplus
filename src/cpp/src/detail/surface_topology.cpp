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

// Edges, fans, components and boundary loops of a surface. See surface_topology.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "surface_topology.hpp"
#include "union_find.hpp"

namespace meshioplusplus::detail {

namespace {

// The ring without its consecutive repeated corners; false when what is left is
// no simple polygon.
bool stp_simple_ring(const std::int64_t* pRing, std::size_t Size, std::vector<std::int64_t>& rOut) {
    rOut.clear();
    for (std::size_t k = 0; k < Size; ++k)
        if (rOut.empty() || rOut.back() != pRing[k])
            rOut.push_back(pRing[k]);
    while (rOut.size() > 1 && rOut.back() == rOut.front())
        rOut.pop_back();
    if (rOut.size() < 3)
        return false;
    if (rOut.size() == 3)
        return true;  // neighbours differ and there are only three
    static thread_local std::vector<std::int64_t> sorted;
    sorted.assign(rOut.begin(), rOut.end());
    std::sort(sorted.begin(), sorted.end());
    return std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
}

void stp_collect_faces(const SurfaceRings& rRings, SurfaceTopology& rOut) {
    const std::size_t n = rRings.NumFaces();
    rOut.mFaces.mStart.reserve(n + 1);
    rOut.mFaces.mNodes.reserve(rRings.mNodes.size());
    rOut.mFaces.mCell.reserve(n);
    rOut.mFaceOf.reserve(rRings.mNodes.size());
    std::vector<std::int64_t> ring;
    for (std::size_t f = 0; f < n; ++f) {
        const auto begin = static_cast<std::size_t>(rRings.mStart[f]);
        const auto end = static_cast<std::size_t>(rRings.mStart[f + 1]);
        if (!stp_simple_ring(rRings.mNodes.data() + begin, end - begin, ring)) {
            ++rOut.mNumDropped;
            continue;
        }
        const auto id = static_cast<std::int64_t>(rOut.mFaces.mCell.size());
        rOut.mFaces.mNodes.insert(rOut.mFaces.mNodes.end(), ring.begin(), ring.end());
        rOut.mFaceOf.insert(rOut.mFaceOf.end(), ring.size(), id);
        rOut.mFaces.mStart.push_back(static_cast<std::int64_t>(rOut.mFaces.mNodes.size()));
        rOut.mFaces.mCell.push_back(rRings.mCell[f]);
    }
}

void stp_build_edges(SurfaceTopology& rOut, std::size_t NumPoints) {
    using Key = std::array<std::int64_t, 2>;
    const std::size_t slots = rOut.mFaceOf.size();
    std::vector<Key> keys(slots);
    parallel_for(slots, [&](std::size_t s) {
        const auto slot = static_cast<std::int64_t>(s);
        const std::int64_t a = rOut.Node(slot);
        const std::int64_t b = rOut.Node(rOut.Next(slot));
        keys[s] = a < b ? Key{a, b} : Key{b, a};
    });
    rOut.mEdges =
        group_slots(keys, NumPoints, [](const Key& rK) { return static_cast<std::size_t>(rK[0]); });
    rOut.mEdgeOf.resize(slots);
    parallel_for(rOut.NumEdges(), [&](std::size_t e) {
        for (const std::uint64_t* p = rOut.mEdges.Begin(e); p != rOut.mEdges.End(e); ++p)
            rOut.mEdgeOf[*p] = static_cast<std::int64_t>(e);
    });
}

// Number the sets of a union-find in the order of each one's smallest member,
// which is its root: per member its number, and the number of sets.
std::int64_t stp_number_sets(UnionFind<std::int64_t>& rSets, std::size_t N,
                             std::vector<std::int64_t>& rNumberOf) {
    rNumberOf.resize(N);
    std::int64_t count = 0;
    for (std::size_t i = 0; i < N; ++i) {
        const std::int64_t root = rSets.Find(static_cast<std::int64_t>(i));
        rNumberOf[i] = static_cast<std::size_t>(root) == i
                           ? count++
                           : rNumberOf[static_cast<std::size_t>(root)];
    }
    return count;
}

void stp_build_fans(SurfaceTopology& rOut, std::size_t NumPoints) {
    const std::size_t slots = rOut.mFaceOf.size();
    UnionFind<std::int64_t> corners(slots);
    for (std::size_t e = 0; e < rOut.NumEdges(); ++e) {
        if (rOut.mEdges.Size(e) != 2)
            continue;
        const std::int64_t s = rOut.Use(e, 0);
        const std::int64_t t = rOut.Use(e, 1);
        const std::int64_t s_next = rOut.Next(s);
        const std::int64_t t_next = rOut.Next(t);
        if (rOut.Node(s) == rOut.Node(t)) {
            corners.Unite(s, t);
            corners.Unite(s_next, t_next);
        } else {
            corners.Unite(s, t_next);
            corners.Unite(s_next, t);
        }
    }
    const std::int64_t fans = stp_number_sets(corners, slots, rOut.mFanOf);
    rOut.mFanNode.resize(static_cast<std::size_t>(fans));
    rOut.mNumFans.assign(NumPoints, 0);
    std::int64_t seen = 0;
    for (std::size_t s = 0; s < slots; ++s)
        if (rOut.mFanOf[s] == seen) {  // the fan's first corner
            const std::int64_t v = rOut.Node(static_cast<std::int64_t>(s));
            rOut.mFanNode[static_cast<std::size_t>(seen++)] = v;
            ++rOut.mNumFans[static_cast<std::size_t>(v)];
        }
}

void stp_build_components(SurfaceTopology& rOut) {
    const std::size_t faces = rOut.NumFaces();
    UnionFind<std::int64_t> sets(faces);
    for (std::size_t e = 0; e < rOut.NumEdges(); ++e)
        if (rOut.mEdges.Size(e) == 2)
            sets.Unite(rOut.mFaceOf[static_cast<std::size_t>(rOut.Use(e, 0))],
                       rOut.mFaceOf[static_cast<std::size_t>(rOut.Use(e, 1))]);
    const std::int64_t count = stp_number_sets(sets, faces, rOut.mComponentOf);
    rOut.mComponents.resize(static_cast<std::size_t>(count));
    const auto component_of_slot = [&](std::int64_t Slot) -> SurfaceComponent& {
        const std::int64_t f = rOut.mFaceOf[static_cast<std::size_t>(Slot)];
        return rOut
            .mComponents[static_cast<std::size_t>(rOut.mComponentOf[static_cast<std::size_t>(f)])];
    };
    for (std::size_t f = 0; f < faces; ++f) {
        SurfaceComponent& c = rOut.mComponents[static_cast<std::size_t>(rOut.mComponentOf[f])];
        if (c.mFaces++ == 0)
            c.mFirstFace = static_cast<std::int64_t>(f);
    }
    for (std::size_t e = 0; e < rOut.NumEdges(); ++e) {
        const std::size_t uses = rOut.mEdges.Size(e);
        if (uses > 2) {
            for (std::size_t k = 0; k < uses; ++k)
                ++component_of_slot(rOut.Use(e, k)).mNonManifoldUses;
            continue;
        }
        SurfaceComponent& c = component_of_slot(rOut.Use(e, 0));
        ++c.mEdges;
        c.mBoundaryEdges += uses == 1 ? 1 : 0;
        c.mInconsistentEdges += rOut.IsInconsistent(e) ? 1 : 0;
    }
    // A fan's corners belong to faces joined across manifold edges, so to one
    // component: count it at the fan's first corner.
    std::int64_t seen = 0;
    for (std::size_t s = 0; s < rOut.mFanOf.size(); ++s)
        if (rOut.mFanOf[s] == seen) {
            ++seen;
            ++component_of_slot(static_cast<std::int64_t>(s)).mVertices;
        }
}

void stp_build_loops(SurfaceTopology& rOut) {
    rOut.mLoopOf.assign(rOut.NumEdges(), -1);
    std::vector<std::int64_t> boundary;
    for (std::size_t e = 0; e < rOut.NumEdges(); ++e)
        if (rOut.mEdges.Size(e) == 1)
            boundary.push_back(static_cast<std::int64_t>(e));
    UnionFind<std::int64_t> sets(boundary.size());
    std::vector<std::int64_t> first(rOut.mFanNode.size(), -1);  // per fan: a boundary edge there
    for (std::size_t b = 0; b < boundary.size(); ++b) {
        const std::int64_t s = rOut.Use(static_cast<std::size_t>(boundary[b]), 0);
        for (const std::int64_t corner : {s, rOut.Next(s)}) {
            std::int64_t& r_first =
                first[static_cast<std::size_t>(rOut.mFanOf[static_cast<std::size_t>(corner)])];
            if (r_first < 0)
                r_first = static_cast<std::int64_t>(b);
            else
                sets.Unite(r_first, static_cast<std::int64_t>(b));
        }
    }
    std::vector<std::int64_t> number;
    const std::int64_t count = stp_number_sets(sets, boundary.size(), number);
    rOut.mLoopSize.assign(static_cast<std::size_t>(count), 0);
    for (std::size_t b = 0; b < boundary.size(); ++b) {
        rOut.mLoopOf[static_cast<std::size_t>(boundary[b])] = number[b];
        ++rOut.mLoopSize[static_cast<std::size_t>(number[b])];
    }
}

}  // namespace

SurfaceTopology build_surface_topology(const SurfaceRings& rRings, std::size_t NumPoints) {
    SurfaceTopology out;
    stp_collect_faces(rRings, out);
    stp_build_edges(out, NumPoints);
    stp_build_fans(out, NumPoints);
    stp_build_components(out);
    stp_build_loops(out);
    return out;
}

SurfaceOrientation orient_surface(const SurfaceTopology& rTopology) {
    const std::size_t faces = rTopology.NumFaces();
    SurfaceOrientation out;
    out.mUnorientable.assign(rTopology.mComponents.size(), 0);
    // A union-find whose links carry a parity: whether a face must be turned
    // relative to its parent. The smaller root wins, as in UnionFind.
    std::vector<std::int64_t> parent(faces);
    out.mFlip.assign(faces, 0);
    for (std::size_t f = 0; f < faces; ++f)
        parent[f] = static_cast<std::int64_t>(f);
    std::vector<std::size_t> path;
    // The root of F; afterwards F's link points at it and carries its parity.
    const auto find = [&](std::int64_t F) {
        path.clear();
        auto f = static_cast<std::size_t>(F);
        while (static_cast<std::size_t>(parent[f]) != f) {
            path.push_back(f);
            f = static_cast<std::size_t>(parent[f]);
        }
        std::uint8_t parity = 0;
        for (std::size_t i = path.size(); i-- > 0;) {
            parity ^= out.mFlip[path[i]];
            out.mFlip[path[i]] = parity;
            parent[path[i]] = static_cast<std::int64_t>(f);
        }
        return static_cast<std::int64_t>(f);
    };
    for (std::size_t e = 0; e < rTopology.NumEdges(); ++e) {
        if (rTopology.mEdges.Size(e) != 2)
            continue;
        const std::int64_t a = rTopology.mFaceOf[static_cast<std::size_t>(rTopology.Use(e, 0))];
        const std::int64_t b = rTopology.mFaceOf[static_cast<std::size_t>(rTopology.Use(e, 1))];
        const std::uint8_t differ = rTopology.IsInconsistent(e) ? 1 : 0;
        const std::int64_t ra = find(a);
        const std::uint8_t pa = a == ra ? 0 : out.mFlip[static_cast<std::size_t>(a)];
        const std::int64_t rb = find(b);
        const std::uint8_t pb = b == rb ? 0 : out.mFlip[static_cast<std::size_t>(b)];
        const auto link = static_cast<std::uint8_t>(pa ^ pb ^ differ);
        if (ra == rb) {
            if (link != 0)
                out.mUnorientable[static_cast<std::size_t>(
                    rTopology.mComponentOf[static_cast<std::size_t>(a)])] = 1;
        } else {
            const auto child = static_cast<std::size_t>(std::max(ra, rb));
            parent[child] = std::min(ra, rb);
            out.mFlip[child] = link;
        }
    }
    for (std::size_t f = 0; f < faces; ++f)
        find(static_cast<std::int64_t>(f));
    return out;
}

}  // namespace meshioplusplus::detail
