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
// Closing seams. See operations/stitch.hpp for the rules.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/spatial_hash.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/surface_edit.hpp"
#include "../detail/surface_topology.hpp"
#include "../detail/union_find.hpp"

namespace meshioplusplus {

namespace {

using detail::SurfaceTopology;
using detail::Vec3;

double stc_distance(const Vec3& rA, const Vec3& rB) {
    return detail::vec3_norm(detail::vec3_sub(rA, rB));
}

// The boundary half-edges, ascending by slot.
std::vector<std::int64_t> stc_boundary(const SurfaceTopology& rTop) {
    std::vector<std::int64_t> out;
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e)
        if (rTop.mEdges.Size(e) == 1)
            out.push_back(rTop.Use(e, 0));
    std::sort(out.begin(), out.end());
    return out;
}

// Points joined so far, each class with the corners (slots) at its points, and
// the test whether two classes may become one.
class StcClasses {
public:
    StcClasses(const SurfaceTopology& rTop, std::size_t NumPoints)
        : mrTop(rTop), mParent(NumPoints), mCorners(NumPoints) {
        for (std::size_t p = 0; p < NumPoints; ++p)
            mParent[p] = static_cast<std::int64_t>(p);
        for (std::size_t s = 0; s < rTop.mFaceOf.size(); ++s)
            mCorners[static_cast<std::size_t>(rTop.mFaces.mNodes[s])].push_back(
                static_cast<std::int64_t>(s));
    }

    std::int64_t Find(std::int64_t P) const {
        while (mParent[static_cast<std::size_t>(P)] != P)
            P = mParent[static_cast<std::size_t>(P)];
        return P;
    }

    // Join the classes of A and B when the surface stays one; whether it did.
    bool Join(std::int64_t A, std::int64_t B) {
        std::int64_t a = Find(A), b = Find(B);
        if (a == b)
            return true;
        if (a > b)
            std::swap(a, b);
        if (!MayJoin(a, b))
            return false;
        auto& r_a = mCorners[static_cast<std::size_t>(a)];
        const auto& r_b = mCorners[static_cast<std::size_t>(b)];
        mLog.emplace_back(a, b, r_a.size());
        r_a.insert(r_a.end(), r_b.begin(), r_b.end());
        mParent[static_cast<std::size_t>(b)] = a;
        return true;
    }

    std::size_t Mark() const { return mLog.size(); }
    // Take back every join since Mark().
    void Undo(std::size_t Mark) {
        while (mLog.size() > Mark) {
            const auto& [into, from, size] = mLog.back();
            mCorners[static_cast<std::size_t>(into)].resize(size);
            mParent[static_cast<std::size_t>(from)] = from;
            mLog.pop_back();
        }
    }
    // The joins made, as (kept, gone).
    const std::vector<std::tuple<std::int64_t, std::int64_t, std::size_t>>& Joins() const {
        return mLog;
    }

private:
    bool MayJoin(std::int64_t A, std::int64_t B) const {
        // The faces and the edges at both. (other end, uses)
        static thread_local std::vector<std::int64_t> faces, ends;
        faces.clear();
        ends.clear();
        for (const std::int64_t c : {A, B})
            for (const std::int64_t s : mCorners[static_cast<std::size_t>(c)]) {
                const std::int64_t f = mrTop.mFaceOf[static_cast<std::size_t>(s)];
                faces.push_back(f);
                const std::int64_t next = Find(mrTop.Node(mrTop.Next(s)));
                const std::int64_t start = mrTop.mFaces.mStart[static_cast<std::size_t>(f)];
                const std::int64_t end = mrTop.mFaces.mStart[static_cast<std::size_t>(f) + 1];
                const std::int64_t prev = Find(mrTop.Node(s > start ? s - 1 : end - 1));
                if (next == A || next == B || prev == A || prev == B)
                    return false;  // the two are neighbours: an edge would vanish
                ends.push_back(next);
                ends.push_back(prev);
            }
        std::sort(faces.begin(), faces.end());
        if (std::adjacent_find(faces.begin(), faces.end()) != faces.end())
            return false;  // a face has a corner at each
        std::sort(ends.begin(), ends.end());
        bool shares = false;
        for (std::size_t i = 0; i < ends.size();) {
            std::size_t j = i;
            while (j < ends.size() && ends[j] == ends[i])
                ++j;
            if (j - i > 2)
                return false;
            shares = shares || j - i == 2;
            i = j;
        }
        return !shares || !LaysFacesOnEachOther(A, B);
    }

    bool LaysFacesOnEachOther(std::int64_t A, std::int64_t B) const {
        std::vector<std::vector<std::int64_t>> rings[2];
        for (const std::int64_t c : {A, B})
            for (const std::int64_t s : mCorners[static_cast<std::size_t>(c)]) {
                std::vector<std::int64_t> ring{A};
                for (std::int64_t t = mrTop.Next(s); t != s; t = mrTop.Next(t))
                    ring.push_back(Find(mrTop.Node(t)));
                std::sort(ring.begin(), ring.end());
                rings[c == A ? 0 : 1].push_back(std::move(ring));
            }
        for (const auto& r_a : rings[0])
            for (const auto& r_b : rings[1])
                if (r_a == r_b)
                    return true;
        return false;
    }

    const SurfaceTopology& mrTop;
    std::vector<std::int64_t> mParent;
    std::vector<std::vector<std::int64_t>> mCorners;
    std::vector<std::tuple<std::int64_t, std::int64_t, std::size_t>> mLog;
};

struct StcPair {
    double mDistance2;
    std::int64_t mLow, mHigh;  // half-edges, mLow < mHigh
    bool operator<(const StcPair& rO) const {
        if (mDistance2 != rO.mDistance2)
            return mDistance2 < rO.mDistance2;
        return mLow != rO.mLow ? mLow < rO.mLow : mHigh < rO.mHigh;
    }
};

struct StcCounts {
    std::int64_t mStitched = 0, mMerged = 0, mSplit = 0, mRefused = 0, mSameDirection = 0;
};

// Join the pairs of the current surface; whether anything was joined.
bool stc_pairs(detail::SurfaceEdit& rEdit, const SurfaceTopology& rTop,
               const std::vector<std::int64_t>& rBoundary, double Tol, bool WithinComponent,
               StcCounts& rCounts) {
    const double cell = std::max(Tol, 1e-14 * (rEdit.Diagonal() > 0.0 ? rEdit.Diagonal() : 1.0));
    detail::SpatialGrid grid(cell);
    for (const std::int64_t s : rBoundary)
        grid.Insert(grid.KeyOf(rEdit.Point(rTop.Node(s)).data()), s);
    const auto component = [&](std::int64_t Slot) {
        return rTop
            .mComponentOf[static_cast<std::size_t>(rTop.mFaceOf[static_cast<std::size_t>(Slot)])];
    };
    std::vector<std::vector<StcPair>> found(rBoundary.size());
    std::vector<std::uint8_t> same(rBoundary.size(), 0);
    parallel_for(rBoundary.size(), [&](std::size_t i) {
        const std::int64_t s = rBoundary[i];
        const Vec3& r_a = rEdit.Point(rTop.Node(s));
        const Vec3& r_b = rEdit.Point(rTop.Node(rTop.Next(s)));
        const auto each_near = [&](const Vec3& rP, auto&& visit) {
            const detail::GridKey key = grid.KeyOf(rP.data());
            grid.ForEachIn27(key, [&](const std::vector<std::int64_t>& rIds) {
                for (const std::int64_t t : rIds)
                    if (t != s && stc_distance(rP, rEdit.Point(rTop.Node(t))) <= Tol &&
                        (!WithinComponent || component(t) == component(s)))
                        visit(t);
                return true;
            });
        };
        each_near(r_b, [&](std::int64_t t) {
            if (t < s)
                return;
            const double back = stc_distance(r_a, rEdit.Point(rTop.Node(rTop.Next(t))));
            const double front = stc_distance(r_b, rEdit.Point(rTop.Node(t)));
            if (back <= Tol)
                found[i].push_back({back * back + front * front, s, t});
        });
        if (found[i].empty())
            each_near(r_a, [&](std::int64_t t) {
                if (stc_distance(r_b, rEdit.Point(rTop.Node(rTop.Next(t)))) <= Tol)
                    same[i] = 1;
            });
    });
    std::vector<StcPair> pairs;
    for (const auto& r_f : found)
        pairs.insert(pairs.end(), r_f.begin(), r_f.end());
    std::sort(pairs.begin(), pairs.end());
    StcClasses classes(rTop, rEdit.NumPoints());
    std::vector<std::uint8_t> used(rTop.mFaceOf.size(), 0);
    std::int64_t refused = 0;
    for (const StcPair& r_p : pairs) {
        if (used[static_cast<std::size_t>(r_p.mLow)] || used[static_cast<std::size_t>(r_p.mHigh)])
            continue;
        const std::size_t mark = classes.Mark();
        if (!classes.Join(rTop.Node(r_p.mLow), rTop.Node(rTop.Next(r_p.mHigh))) ||
            !classes.Join(rTop.Node(rTop.Next(r_p.mLow)), rTop.Node(r_p.mHigh))) {
            classes.Undo(mark);
            ++refused;
            continue;
        }
        used[static_cast<std::size_t>(r_p.mLow)] = used[static_cast<std::size_t>(r_p.mHigh)] = 1;
        ++rCounts.mStitched;
    }
    rCounts.mRefused = refused;
    rCounts.mSameDirection = 0;
    for (std::size_t i = 0; i < rBoundary.size(); ++i)
        rCounts.mSameDirection += same[i] && !used[static_cast<std::size_t>(rBoundary[i])] ? 1 : 0;
    if (classes.Joins().empty())
        return false;
    for (const auto& [kept, gone, size] : classes.Joins())
        rEdit.MergePoint(gone, kept);
    rCounts.mMerged += static_cast<std::int64_t>(classes.Joins().size());
    for (std::int64_t f = 0; f < static_cast<std::int64_t>(rEdit.NumFaces()); ++f)
        if (rEdit.IsAlive(f))
            for (std::size_t k = 0; k < rEdit.FaceSize(f); ++k)
                rEdit.Ring(f)[k] = classes.Find(rEdit.Ring(f)[k]);
    return true;
}

struct StcCut {
    double mAt;           // the parameter along the edge
    std::int64_t mPoint;  // the point lying there
};

// Cut boundary edges at the points of other boundary edges lying on them;
// whether anything was cut.
bool stc_t_junctions(detail::SurfaceEdit& rEdit, const SurfaceTopology& rTop,
                     const std::vector<std::int64_t>& rBoundary, double Tol, bool WithinComponent,
                     StcCounts& rCounts) {
    if (rBoundary.empty())
        return false;
    double total = 0.0;
    for (const std::int64_t s : rBoundary)
        total += stc_distance(rEdit.Point(rTop.Node(s)), rEdit.Point(rTop.Node(rTop.Next(s))));
    // Cells as wide as an average edge, so that walking every edge in steps of a
    // cell looks at a number of cells linear in the edges.
    const double cell = std::max(2.0 * Tol, total / static_cast<double>(rBoundary.size()));
    if (!(cell > 0.0))
        return false;
    detail::SpatialGrid grid(cell);
    for (const std::int64_t s : rBoundary)
        grid.Insert(grid.KeyOf(rEdit.Point(rTop.Node(s)).data()), s);
    // Per point, the boundary edge arriving at it, for the edges a point starts.
    std::vector<std::vector<std::int64_t>> arrives(rEdit.NumPoints());
    for (const std::int64_t s : rBoundary)
        arrives[static_cast<std::size_t>(rTop.Node(rTop.Next(s)))].push_back(s);
    const auto off_segment = [](const Vec3& rP, const Vec3& rA, const Vec3& rB) {
        const Vec3 d = detail::vec3_sub(rB, rA);
        const double l2 = detail::vec3_norm_sq(d);
        const double t =
            l2 > 0.0 ? std::clamp(detail::vec3_dot(detail::vec3_sub(rP, rA), d) / l2, 0.0, 1.0)
                     : 0.0;
        return stc_distance(rP, detail::vec3_add(rA, detail::vec3_scale(d, t)));
    };
    std::vector<std::vector<StcCut>> cuts(rBoundary.size());
    parallel_for(rBoundary.size(), [&](std::size_t i) {
        const std::int64_t s = rBoundary[i];
        const std::int64_t face = rTop.mFaceOf[static_cast<std::size_t>(s)];
        const Vec3& r_a = rEdit.Point(rTop.Node(s));
        const Vec3& r_b = rEdit.Point(rTop.Node(rTop.Next(s)));
        const Vec3 d = detail::vec3_sub(r_b, r_a);
        const double length = detail::vec3_norm(d);
        if (length <= 2.0 * Tol)
            return;
        // A face no higher than the tolerance would be turned over by the cut.
        double height = 0.0;
        for (std::int64_t t = rTop.Next(rTop.Next(s)); t != s; t = rTop.Next(t))
            height = std::max(height, detail::vec3_norm(detail::vec3_cross(
                                          d, detail::vec3_sub(rEdit.Point(rTop.Node(t)), r_a))) /
                                          length);
        if (height <= 2.0 * Tol)
            return;
        std::vector<std::int64_t> near;
        const auto steps = static_cast<std::int64_t>(std::ceil(length / cell));
        for (std::int64_t k = 0; k <= steps; ++k) {
            const Vec3 p = detail::vec3_add(
                r_a, detail::vec3_scale(d, static_cast<double>(k) / static_cast<double>(steps)));
            grid.ForEachIn27(grid.KeyOf(p.data()), [&](const std::vector<std::int64_t>& rIds) {
                near.insert(near.end(), rIds.begin(), rIds.end());
                return true;
            });
        }
        std::sort(near.begin(), near.end());
        near.erase(std::unique(near.begin(), near.end()), near.end());
        // Whether the edge at slot G, which has the point at P for an end, runs
        // back along this one.
        const auto overlaps = [&](std::int64_t G) {
            if (rTop.mFaceOf[static_cast<std::size_t>(G)] == face)
                return false;
            const Vec3& r_c = rEdit.Point(rTop.Node(G));
            const Vec3& r_d = rEdit.Point(rTop.Node(rTop.Next(G)));
            if (!(detail::vec3_dot(detail::vec3_sub(r_d, r_c), d) < 0.0))
                return false;
            const auto on = [&](const Vec3& rP) { return off_segment(rP, r_a, r_b) <= Tol; };
            return (on(r_c) && on(r_d)) || off_segment(r_a, r_c, r_d) <= Tol ||
                   off_segment(r_b, r_c, r_d) <= Tol;
        };
        const auto component = [&](std::int64_t Slot) {
            return rTop.mComponentOf[static_cast<std::size_t>(
                rTop.mFaceOf[static_cast<std::size_t>(Slot)])];
        };
        for (const std::int64_t t : near) {
            const std::int64_t p = rTop.Node(t);
            const Vec3& r_p = rEdit.Point(p);
            const double at = detail::vec3_dot(detail::vec3_sub(r_p, r_a), d) / (length * length);
            if (!(at > 0.0 && at < 1.0) || stc_distance(r_p, r_a) <= Tol ||
                stc_distance(r_p, r_b) <= Tol || off_segment(r_p, r_a, r_b) > Tol ||
                (WithinComponent && component(t) != component(s)))
                continue;
            const auto& r_arrives = arrives[static_cast<std::size_t>(p)];
            if (overlaps(t) || std::any_of(r_arrives.begin(), r_arrives.end(), overlaps))
                cuts[i].push_back({at, p});
        }
        std::sort(cuts[i].begin(), cuts[i].end(), [](const StcCut& rA, const StcCut& rB) {
            return rA.mAt != rB.mAt ? rA.mAt < rB.mAt : rA.mPoint < rB.mPoint;
        });
        // One cut for the points that are within the tolerance of each other.
        std::vector<StcCut> apart;
        for (const StcCut& r_c : cuts[i])
            if (apart.empty() || (r_c.mAt - apart.back().mAt) * length > Tol)
                apart.push_back(r_c);
        cuts[i] = std::move(apart);
    });
    bool any = false;
    std::int64_t last_face = -1;
    for (std::size_t i = 0; i < rBoundary.size(); ++i) {
        if (cuts[i].empty())
            continue;
        const std::int64_t s = rBoundary[i];
        const std::int64_t f = rTop.mFaceOf[static_cast<std::size_t>(s)];
        if (f == last_face)
            continue;  // one edge of a face at a time; its others in the next round
        last_face = f;
        any = true;
        rCounts.mSplit += static_cast<std::int64_t>(cuts[i].size());
        const std::int64_t face = rTop.mFaces.mCell[static_cast<std::size_t>(f)];
        // The ring from the edge's start: a, the cuts, b and the rest.
        std::vector<std::int64_t> chain{rTop.Node(s)};
        for (const StcCut& r_c : cuts[i])
            chain.push_back(rEdit.CopyPoint(r_c.mPoint));
        const std::int64_t end = rTop.Next(s);
        chain.push_back(rTop.Node(end));
        std::vector<std::int64_t> rest;
        for (std::int64_t t = rTop.Next(end); t != s; t = rTop.Next(t))
            rest.push_back(rTop.Node(t));
        if (rest.size() == 1) {
            const std::int64_t cell_id = rEdit.CellOf(face), donor = rEdit.DonorOf(face);
            rEdit.SetRing(face, {chain[0], chain[1], rest[0]});
            for (std::size_t k = 1; k + 1 < chain.size(); ++k)
                rEdit.AddTriangle(chain[k], chain[k + 1], rest[0], cell_id, donor);
        } else {
            chain.insert(chain.end(), rest.begin(), rest.end());
            rEdit.SetRing(face, chain);
        }
    }
    return any;
}

}  // namespace

RepairStepResult stitch(const Mesh& rMesh, const StitchOptions& rOptions) {
    if (!std::isfinite(rOptions.mTolerance) || rOptions.mTolerance < 0.0)
        throw std::invalid_argument(
            "meshio++: stitch: tolerance must be a finite number that is not negative");
    detail::SurfaceEdit edit(rMesh, "stitch", detail::SurfaceFaces::AsStored);
    RepairStepResult out;
    out.mSkipped = edit.PassedThrough();
    const double tol =
        rOptions.mRelative ? rOptions.mTolerance * edit.Diagonal() : rOptions.mTolerance;
    SurfaceTopology top = detail::build_surface_topology(edit.Rings(), edit.NumPoints());
    std::vector<std::int64_t> boundary = stc_boundary(top);
    const auto before = static_cast<std::int64_t>(boundary.size());
    StcCounts counts;
    std::int64_t rounds = 0;
    const std::int64_t limit = before + 1;
    bool changed = false;
    while (rounds < limit && !boundary.empty()) {
        ++rounds;
        bool again = stc_pairs(edit, top, boundary, tol, rOptions.mOnlyWithinComponent, counts);
        if (!again && rOptions.mTJunctions)
            again =
                stc_t_junctions(edit, top, boundary, tol, rOptions.mOnlyWithinComponent, counts);
        if (!again)
            break;
        changed = true;
        top = detail::build_surface_topology(edit.Rings(), edit.NumPoints());
        boundary = stc_boundary(top);
    }
    out.mCounts = {{"num_boundary_edges_before", before},
                   {"num_boundary_edges_after", static_cast<std::int64_t>(boundary.size())},
                   {"num_edges_stitched", counts.mStitched},
                   {"num_points_merged", counts.mMerged},
                   {"num_t_junctions_split", counts.mSplit},
                   {"num_pairs_refused", counts.mRefused},
                   {"num_same_direction", counts.mSameDirection},
                   {"rounds", rounds}};
    out.mDefectsRemain = counts.mRefused > 0;
    if (counts.mRefused > 0)
        out.mWarnings.push_back(std::to_string(counts.mRefused) +
                                " pairs of edges were left apart: joining them would give an edge "
                                "a third face or fold a face");
    if (counts.mSameDirection > 0)
        out.mWarnings.push_back(std::to_string(counts.mSameDirection) +
                                " boundary edges lie on one that runs the same way: orient the "
                                "surface first");
    if (!changed && !rOptions.mRecordParentIds) {
        edit.EmitUnchanged(out);
        return out;
    }
    detail::SurfaceEmitOptions emit;
    emit.mRecordParentIds = rOptions.mRecordParentIds;
    edit.Emit(emit, out);
    out.mUnchanged = !changed;
    return out;
}

}  // namespace meshioplusplus
