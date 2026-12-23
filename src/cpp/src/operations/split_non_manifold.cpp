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
// Cutting a surface apart at its non-manifold edges and vertices. See
// operations/split_non_manifold.hpp for the rules.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/predicates.hpp"
#include "../detail/surface_edit.hpp"
#include "../detail/surface_topology.hpp"
#include "../detail/vertex_fans.hpp"

namespace meshioplusplus {

namespace {

using detail::SurfaceTopology;
using detail::Vec3;

// One face on a non-manifold edge.
struct SnmFace {
    std::int64_t mSlot = 0;  // of the topology: the use of the edge
    bool mForward = false;   // walks it from the lower to the higher point id
    Vec3 mApex{};            // the face's corner farthest from the edge's line
    double mAngle = 0.0;
};

// The faces on the edge from A to B in order of their angle round it, counted
// from the first one. Exact: the half turn a face lies in is the sign of
// orient3d, and so is the order of two faces in one half turn.
void snm_sort_by_angle(const Vec3& rA, const Vec3& rB, std::vector<SnmFace>& rFaces) {
    const Vec3 axis = detail::vec3_sub(rB, rA);
    const double length2 = detail::vec3_norm_sq(axis);
    const auto across = [&](const Vec3& rP) {
        const Vec3 d = detail::vec3_sub(rP, rA);
        const double t = length2 > 0.0 ? detail::vec3_dot(d, axis) / length2 : 0.0;
        return detail::vec3_sub(d, detail::vec3_scale(axis, t));
    };
    const Vec3 zero = rFaces[0].mApex;
    const Vec3 u = across(zero);
    const Vec3 v = detail::vec3_cross(axis, u);
    const double length = std::sqrt(length2);
    // orient3d is negative for a point turned from `zero` by less than half a turn.
    const auto side = [&](const Vec3& rP, const Vec3& rQ) {
        return -detail::orient3d(rA.data(), rB.data(), rP.data(), rQ.data());
    };
    const auto quarter = [&](const Vec3& rP) {
        const double s = side(zero, rP);
        if (s > 0.0)
            return 1;
        if (s < 0.0)
            return 3;
        return detail::vec3_dot(u, across(rP)) < 0.0 ? 2 : 0;
    };
    std::vector<int> part(rFaces.size());
    std::vector<std::size_t> order(rFaces.size());
    for (std::size_t i = 0; i < rFaces.size(); ++i) {
        order[i] = i;
        part[i] = quarter(rFaces[i].mApex);
        const Vec3 w = across(rFaces[i].mApex);
        const double angle = std::atan2(detail::vec3_dot(v, w), length * detail::vec3_dot(u, w));
        rFaces[i].mAngle =
            part[i] == 0 ? 0.0 : (angle < 0.0 ? angle + 2.0 * std::acos(-1.0) : angle);
    }
    std::stable_sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) {
        if (part[i] != part[j])
            return part[i] < part[j];
        return part[i] % 2 == 1 && side(rFaces[i].mApex, rFaces[j].mApex) > 0.0;
    });
    std::vector<SnmFace> sorted;
    sorted.reserve(rFaces.size());
    for (const std::size_t i : order)
        sorted.push_back(rFaces[i]);
    rFaces = std::move(sorted);
}

// Pair the faces on one edge; the others keep partner -1.
void snm_pair(const SurfaceTopology& rTop, const detail::SurfaceEdit& rEdit, std::size_t Edge,
              std::vector<std::int64_t>& rPartner) {
    const std::size_t uses = rTop.mEdges.Size(Edge);
    std::int64_t a = rTop.Node(rTop.Use(Edge, 0));
    std::int64_t b = rTop.Node(rTop.Next(rTop.Use(Edge, 0)));
    if (a > b)
        std::swap(a, b);
    const Vec3 &pa = rEdit.Point(a), &pb = rEdit.Point(b);
    std::vector<SnmFace> faces(uses);
    for (std::size_t k = 0; k < uses; ++k) {
        SnmFace& r_f = faces[k];
        r_f.mSlot = rTop.Use(Edge, k);
        r_f.mForward = rTop.Forward(r_f.mSlot);
        double farthest = -1.0;
        const std::int64_t end = rTop.Next(r_f.mSlot);
        for (std::int64_t s = rTop.Next(end); s != r_f.mSlot; s = rTop.Next(s)) {
            const Vec3& r_p = rEdit.Point(rTop.Node(s));
            const double d = detail::vec3_norm_sq(
                detail::vec3_cross(detail::vec3_sub(pb, pa), detail::vec3_sub(r_p, pa)));
            if (d > farthest) {
                farthest = d;
                r_f.mApex = r_p;
            }
        }
    }
    snm_sort_by_angle(pa, pb, faces);
    const double turn = 2.0 * std::acos(-1.0);
    while (faces.size() > 1) {
        // Of the pairs of neighbours round the edge that run opposite ways, the
        // one with the smallest angle between them. The smallest of all pairs is
        // always one of neighbours: a face between two of opposite direction
        // runs against one of them.
        std::size_t best = faces.size();
        double best_angle = 0.0;
        bool best_solid = false;
        std::int64_t best_low = 0;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const std::size_t j = (i + 1) % faces.size();
            if (faces[i].mForward == faces[j].mForward)
                continue;
            double angle = faces[j].mAngle - faces[i].mAngle;
            if (j == 0)
                angle += turn;
            // A face's normal is on the side a left turn about its own direction
            // leads away from; the solid is ahead of i when i runs backward.
            const bool solid = !faces[i].mForward;
            const std::int64_t low = std::min(faces[i].mSlot, faces[j].mSlot);
            const bool tie = std::abs(angle - best_angle) <= 1e-9;
            if (best == faces.size() || (!tie && angle < best_angle) ||
                (tie && (solid != best_solid ? solid : low < best_low))) {
                best = i;
                best_angle = angle;
                best_solid = solid;
                best_low = low;
            }
        }
        if (best == faces.size())
            break;  // all the faces left run the same way
        const std::size_t j = (best + 1) % faces.size();
        rPartner[static_cast<std::size_t>(faces[best].mSlot)] = faces[j].mSlot;
        rPartner[static_cast<std::size_t>(faces[j].mSlot)] = faces[best].mSlot;
        faces.erase(faces.begin() + static_cast<std::ptrdiff_t>(std::max(best, j)));
        faces.erase(faces.begin() + static_cast<std::ptrdiff_t>(std::min(best, j)));
    }
}

struct SnmCounts {
    std::int64_t mEdges = 0;
    std::int64_t mVertices = 0;
};

SnmCounts snm_count(const SurfaceTopology& rTop) {
    SnmCounts out;
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e)
        out.mEdges += rTop.mEdges.Size(e) > 2 ? 1 : 0;
    for (const std::int64_t fans : rTop.mNumFans)
        out.mVertices += fans > 1 ? 1 : 0;
    return out;
}

// Write the topology's (renumbered) corners back into the faces. A face whose
// ring has a repeated corner was dropped or shortened there; it is matched by
// walking both rings.
void snm_store(const SurfaceTopology& rTop, const std::vector<std::int64_t>& rOldNodes,
               detail::SurfaceEdit& rEdit) {
    for (std::size_t f = 0; f < rTop.NumFaces(); ++f) {
        const std::int64_t face = rTop.mFaces.mCell[f];
        std::int64_t* ring = rEdit.Ring(face);
        const auto lo = static_cast<std::size_t>(rTop.mFaces.mStart[f]);
        const auto hi = static_cast<std::size_t>(rTop.mFaces.mStart[f + 1]);
        for (std::size_t k = 0; k < rEdit.FaceSize(face); ++k)
            for (std::size_t s = lo; s < hi; ++s)
                if (rOldNodes[s] == ring[k]) {
                    ring[k] = rTop.mFaces.mNodes[s];
                    break;
                }
    }
}

}  // namespace

RepairStepResult split_non_manifold(const Mesh& rMesh, const SplitNonManifoldOptions& rOptions) {
    detail::SurfaceEdit edit(rMesh, "split_non_manifold", detail::SurfaceFaces::AsStored);
    RepairStepResult out;
    out.mSkipped = edit.PassedThrough();
    SurfaceTopology top = detail::build_surface_topology(edit.Rings(), edit.NumPoints());
    const SnmCounts before = snm_count(top);
    SnmCounts after = before;
    std::int64_t vertices_split = 0, edges_cut = 0;
    // One round normally; one more for every pair that had to be cut out, which
    // the splitting of vertices alone could not separate.
    while ((rOptions.mEdges && after.mEdges > 0) || (rOptions.mVertices && after.mVertices > 0)) {
        const std::size_t slots = top.mFaceOf.size();
        std::vector<std::int64_t> partner(slots, -1);
        std::vector<std::uint8_t> is_split(slots, 0);
        std::vector<std::size_t> crowded;
        for (std::size_t e = 0; e < top.NumEdges(); ++e) {
            if (top.mEdges.Size(e) == 2) {
                partner[static_cast<std::size_t>(top.Use(e, 0))] = top.Use(e, 1);
                partner[static_cast<std::size_t>(top.Use(e, 1))] = top.Use(e, 0);
            } else if (top.mEdges.Size(e) > 2) {
                crowded.push_back(e);
                for (std::size_t k = 0; k < top.mEdges.Size(e); ++k)
                    is_split[static_cast<std::size_t>(top.Use(e, k))] = 1;
            }
        }
        if (rOptions.mEdges)
            parallel_for(crowded.size(),
                         [&](std::size_t i) { snm_pair(top, edit, crowded[i], partner); });
        const std::vector<std::int64_t> old = top.mFaces.mNodes;
        const detail::VertexFanSplit split = detail::split_vertex_fans(
            top.mFaces.mStart.data(), top.NumFaces(), top.mFaces.mNodes.data(), edit.NumPoints(),
            rOptions.mEdges ? &partner : nullptr,
            rOptions.mVertices ? detail::FanScope::Every : detail::FanScope::EdgeOnly, &is_split);
        for (const std::int64_t v : split.mSourceOf)
            edit.CopyPoint(v);
        vertices_split += split.mNumVertices;
        bool cut = false;
        if (rOptions.mEdges)
            for (const std::size_t e : crowded) {
                // The sheets still on one edge: all but the lowest are cut out.
                std::vector<std::int64_t> heads;
                for (std::size_t k = 0; k < top.mEdges.Size(e); ++k) {
                    const std::int64_t s = top.Use(e, k);
                    const std::int64_t p = partner[static_cast<std::size_t>(s)];
                    if (p < 0 || s < p)
                        heads.push_back(s);
                }
                const auto ends = [&](std::int64_t Slot) {
                    const std::int64_t a = top.Node(Slot), b = top.Node(top.Next(Slot));
                    return std::pair<std::int64_t, std::int64_t>(std::min(a, b), std::max(a, b));
                };
                for (std::size_t i = 1; i < heads.size(); ++i) {
                    bool shared = false;
                    for (std::size_t j = 0; j < i; ++j)
                        shared = shared || ends(heads[i]) == ends(heads[j]);
                    if (!shared)
                        continue;
                    const std::int64_t s = heads[i], t = top.Next(s);
                    const std::int64_t p = partner[static_cast<std::size_t>(s)];
                    const std::int64_t old_s = top.Node(s), old_t = top.Node(t);
                    const std::int64_t new_s = edit.CopyPoint(old_s), new_t = edit.CopyPoint(old_t);
                    auto& r_nodes = top.mFaces.mNodes;
                    r_nodes[static_cast<std::size_t>(s)] = new_s;
                    r_nodes[static_cast<std::size_t>(t)] = new_t;
                    if (p >= 0) {
                        const std::int64_t q = top.Next(p);
                        const bool same = top.Node(p) == old_s;
                        r_nodes[static_cast<std::size_t>(p)] = same ? new_s : new_t;
                        r_nodes[static_cast<std::size_t>(q)] = same ? new_t : new_s;
                    }
                    ++edges_cut;
                    cut = true;
                }
            }
        snm_store(top, old, edit);
        if (split.mSourceOf.empty() && !cut)
            break;
        top = detail::build_surface_topology(edit.Rings(), edit.NumPoints());
        after = snm_count(top);
    }
    const auto added = static_cast<std::int64_t>(edit.NumPoints() - edit.NumInputPoints());
    out.mCounts = {{"num_non_manifold_edges_before", before.mEdges},
                   {"num_non_manifold_vertices_before", before.mVertices},
                   {"num_non_manifold_edges_after", after.mEdges},
                   {"num_non_manifold_vertices_after", after.mVertices},
                   {"num_vertices_split", vertices_split},
                   {"num_points_added", added},
                   {"num_edges_cut", edges_cut}};
    out.mDefectsRemain = after.mEdges + after.mVertices > 0;
    if (edges_cut > 0)
        out.mWarnings.push_back(std::to_string(edges_cut) +
                                " sheets were cut out of their surroundings, which opened edges "
                                "next to them");
    if (added == 0 && !rOptions.mRecordParentIds) {
        edit.EmitUnchanged(out);
        return out;
    }
    detail::SurfaceEmitOptions emit;
    emit.mRecordParentIds = rOptions.mRecordParentIds;
    edit.Emit(emit, out);
    out.mUnchanged = added == 0;
    return out;
}

}  // namespace meshioplusplus
