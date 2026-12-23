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
// Removing needles and caps. See operations/remove_degenerate_faces.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <numbers>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/surface_edit.hpp"

namespace meshioplusplus {

namespace {

using detail::SurfaceEdit;
using detail::Vec3;

enum RdfKind : std::uint8_t { kRdfGood, kRdfNeedle, kRdfCap };

constexpr std::size_t kRdfMaxListed = 100;

// The faces of a SurfaceEdit (triangles only) with the faces at every point, kept
// up to date by its two edits.
class RdfSurface {
public:
    RdfSurface(SurfaceEdit& rEdit, const RemoveDegenerateFacesOptions& rOptions)
        : mrEdit(rEdit),
          mrOptions(rOptions),
          mCosCap(std::cos(rOptions.mCapAngle * std::numbers::pi / 180.0)),
          mCosFeature(std::cos(rOptions.mFeatureAngle * std::numbers::pi / 180.0)),
          mFaces(rEdit.NumPoints()) {
        for (std::int64_t f = 0; f < static_cast<std::int64_t>(rEdit.NumFaces()); ++f) {
            const std::int64_t* t = rEdit.Ring(f);
            if (t[0] == t[1] || t[1] == t[2] || t[2] == t[0]) {
                rEdit.Drop(f);
                ++mNumDropped;
                continue;
            }
            for (int k = 0; k < 3; ++k)
                At(t[k]).push_back(f);
        }
    }

    std::int64_t mNumDropped = 0, mNumCollapsed = 0, mNumFlipped = 0, mNumMerged = 0;

    // The kind of face F, and the local index of the edge to act on: the short one
    // of a needle, the one opposite a cap's flat corner.
    std::pair<RdfKind, int> Classify(std::int64_t F) const {
        const std::int64_t* t = mrEdit.Ring(F);
        std::array<double, 3> l2{};
        for (int k = 0; k < 3; ++k)
            l2[static_cast<std::size_t>(k)] =
                detail::vec3_norm_sq(detail::vec3_sub(P(t[(k + 1) % 3]), P(t[k])));
        const auto shortest = static_cast<int>(std::min_element(l2.begin(), l2.end()) - l2.begin());
        const auto longest = static_cast<int>(std::max_element(l2.begin(), l2.end()) - l2.begin());
        const double lo = l2[static_cast<std::size_t>(shortest)];
        const double hi = l2[static_cast<std::size_t>(longest)];
        if (!(std::sqrt(lo) >= mrOptions.mNeedleRatio * std::sqrt(hi)) || !(hi > 0.0))
            return {kRdfNeedle, shortest};
        const Vec3& r_p = P(t[(longest + 2) % 3]);
        const Vec3 u = detail::vec3_sub(P(t[longest]), r_p);
        const Vec3 v = detail::vec3_sub(P(t[(longest + 1) % 3]), r_p);
        const double c = detail::vec3_dot(u, v) / (detail::vec3_norm(u) * detail::vec3_norm(v));
        return {c <= mCosCap ? kRdfCap : kRdfGood, longest};
    }

    double EdgeLength(std::int64_t F, int Edge) const {
        const std::int64_t* t = mrEdit.Ring(F);
        return detail::vec3_norm(detail::vec3_sub(P(t[(Edge + 1) % 3]), P(t[Edge])));
    }

    // Collapse the short edge of needle F; whether it was done.
    bool Collapse(std::int64_t F, int Edge) {
        const std::int64_t* t = mrEdit.Ring(F);
        const std::int64_t u = std::min(t[Edge], t[(Edge + 1) % 3]);
        const std::int64_t v = std::max(t[Edge], t[(Edge + 1) % 3]);
        const std::vector<std::int64_t> on = FacesOn(u, v);
        if (on.size() > 2 || !LinkConditionHolds(u, v, on))
            return false;
        // Where the point goes: the first of these places that is allowed.
        const bool u_rim = OnBoundary(u), v_rim = OnBoundary(v);
        bool may_u = true, may_v = true;
        if (mrOptions.mPreserveBoundary) {
            if (u_rim != v_rim)
                (u_rim ? may_v : may_u) = false;
            else if (u_rim && RimTurn(u) < mCosFeature && !(RimTurn(v) < mCosFeature))
                may_v = false;
            else if (u_rim && RimTurn(v) < mCosFeature && !(RimTurn(u) < mCosFeature))
                may_u = false;
        }
        const bool held = mrOptions.mPreserveBoundary && (u_rim || v_rim);
        bool middle = !held;
        if (mrOptions.mPreserveFeatures) {
            const bool u_flat = NormalsAgree(u, u), v_flat = NormalsAgree(v, v);
            middle = middle && u_flat && v_flat;
            // A point may only go where every plane it lies on is continued.
            may_u = may_u && NormalsAgree(v, u);
            may_v = may_v && NormalsAgree(u, v);
        }
        if (middle && Move(u, v, on, detail::vec3_scale(detail::vec3_add(P(u), P(v)), 0.5),
                           {{u, 0.5}, {v, 0.5}}))
            return true;
        if (may_u && Move(u, v, on, P(u), {}))
            return true;
        return may_v && Move(u, v, on, P(v), {{v, 1.0}});
    }

    // Flip the long edge of cap F; whether it was done.
    bool Flip(std::int64_t F, int Edge) {
        const std::int64_t* t = mrEdit.Ring(F);
        const std::int64_t a = t[Edge], b = t[(Edge + 1) % 3], p = t[(Edge + 2) % 3];
        const std::vector<std::int64_t> on = FacesOn(a, b);
        if (on.size() > 2)
            return false;
        const Vec3 along = detail::vec3_sub(P(b), P(a));
        const double s =
            detail::vec3_dot(detail::vec3_sub(P(p), P(a)), along) / detail::vec3_norm_sq(along);
        const Vec3 foot = detail::vec3_add(P(a), detail::vec3_scale(along, s));
        const bool p_free = !(mrOptions.mPreserveBoundary && OnBoundary(p)) &&
                            !(mrOptions.mPreserveFeatures && !NormalsAgree(p, p));
        if (on.size() == 1) {  // a cap on the boundary: it goes, its apex joins the boundary
            if (OnBoundary(p) || !MoveKeepsFaces(p, foot, F, -1))
                return false;
            if (mrOptions.mPreserveFeatures && !NormalsAgree(p, p))
                return false;
            mrEdit.MovePoint(p, foot, {{p, 1.0}});
            Remove(F);
            ++mNumFlipped;
            return true;
        }
        const std::int64_t g = on[0] == F ? on[1] : on[0];
        const std::int64_t* o = mrEdit.Ring(g);
        int k = 0;
        while (o[k] == a || o[k] == b)
            ++k;
        const std::int64_t q = o[k];
        if (o[(k + 1) % 3] != b || q == p || !FacesOn(p, q).empty())
            return false;  // wound against each other, or the new edge exists
        // Across a feature the apex goes onto the edge, which keeps the edge
        // straight; elsewhere only when the flip alone would turn a face.
        Vec3 across{};
        const bool known = Normal(g, across);
        bool crease = false;
        if (known && mrOptions.mPreserveFeatures)
            for (const std::int64_t f : At(p)) {
                Vec3 n{};
                if (f != F && Normal(f, n) && detail::vec3_dot(n, across) < mCosFeature)
                    crease = true;
            }
        const auto valid = [&](const Vec3& rAt) {
            // The two triangles (a, q, p) and (q, b, p).
            const Vec3 n1 = Cross(P(a), P(q), rAt), n2 = Cross(P(q), P(b), rAt);
            if (known &&
                (!(detail::vec3_dot(n1, across) > 0.0) || !(detail::vec3_dot(n2, across) > 0.0)))
                return false;
            const double before = std::min(MinAngle(P(a), P(b), P(p)), MinAngle(P(b), P(a), P(q)));
            return std::min(MinAngle(P(a), P(q), rAt), MinAngle(P(q), P(b), rAt)) > before;
        };
        const bool stays = !crease && valid(P(p));
        if (!stays) {
            if (!p_free || !valid(foot) || !MoveKeepsFaces(p, foot, F, g))
                return false;
            mrEdit.MovePoint(p, foot, {{p, 1.0}});
        }
        Remove(F);
        Remove(g);
        Put(F, {a, q, p});
        Put(g, {q, b, p});
        ++mNumFlipped;
        return true;
    }

private:
    const Vec3& P(std::int64_t I) const { return mrEdit.Point(I); }
    std::vector<std::int64_t>& At(std::int64_t I) { return mFaces[static_cast<std::size_t>(I)]; }
    const std::vector<std::int64_t>& At(std::int64_t I) const {
        return mFaces[static_cast<std::size_t>(I)];
    }
    static Vec3 Cross(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        return detail::vec3_cross(detail::vec3_sub(rB, rA), detail::vec3_sub(rC, rA));
    }
    static double MinAngle(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        const std::array<Vec3, 3> p{rA, rB, rC};
        const double twice = detail::vec3_norm(Cross(rA, rB, rC));
        double least = std::numbers::pi;
        for (std::size_t k = 0; k < 3; ++k)
            least = std::min(
                least, std::atan2(twice, detail::vec3_dot(detail::vec3_sub(p[(k + 1) % 3], p[k]),
                                                          detail::vec3_sub(p[(k + 2) % 3], p[k]))));
        return least;
    }

    // The unit normal of a face; false when it is too thin to have one.
    bool NormalOf(const Vec3& rA, const Vec3& rB, const Vec3& rC, Vec3& rOut) const {
        const Vec3 n = Cross(rA, rB, rC);
        const double twice = detail::vec3_norm(n);
        const double l2 = std::max({detail::vec3_norm_sq(detail::vec3_sub(rB, rA)),
                                    detail::vec3_norm_sq(detail::vec3_sub(rC, rB)),
                                    detail::vec3_norm_sq(detail::vec3_sub(rA, rC))});
        if (!(twice > 1e-10 * l2))
            return false;
        rOut = detail::vec3_scale(n, 1.0 / twice);
        return true;
    }
    bool Normal(std::int64_t F, Vec3& rOut) const {
        const std::int64_t* t = mrEdit.Ring(F);
        return NormalOf(P(t[0]), P(t[1]), P(t[2]), rOut);
    }

    std::vector<std::int64_t> FacesOn(std::int64_t U, std::int64_t V) const {
        std::vector<std::int64_t> out;
        for (const std::int64_t f : At(U)) {
            const std::int64_t* t = mrEdit.Ring(f);
            if (t[0] == V || t[1] == V || t[2] == V)
                out.push_back(f);
        }
        return out;
    }

    std::vector<std::int64_t> Neighbours(std::int64_t U) const {
        std::vector<std::int64_t> out;
        for (const std::int64_t f : At(U))
            for (int k = 0; k < 3; ++k)
                if (mrEdit.Ring(f)[k] != U)
                    out.push_back(mrEdit.Ring(f)[k]);
        std::sort(out.begin(), out.end());
        return out;  // twice each, but once along a boundary
    }

    bool OnBoundary(std::int64_t U) const {
        const std::vector<std::int64_t> n = Neighbours(U);
        for (std::size_t i = 0; i < n.size();) {
            std::size_t j = i;
            while (j < n.size() && n[j] == n[i])
                ++j;
            if (j - i != 2)
                return true;
            i = j;
        }
        return false;
    }

    // The cosine of the turn a boundary takes at U; -1 where it is not one line.
    double RimTurn(std::int64_t U) const {
        const std::vector<std::int64_t> n = Neighbours(U);
        std::vector<std::int64_t> ends;
        for (std::size_t i = 0; i < n.size();) {
            std::size_t j = i;
            while (j < n.size() && n[j] == n[i])
                ++j;
            if (j - i == 1)
                ends.push_back(n[i]);
            i = j;
        }
        if (ends.size() != 2)
            return -1.0;
        const Vec3 in = detail::vec3_sub(P(U), P(ends[0])),
                   out = detail::vec3_sub(P(ends[1]), P(U));
        const double l = detail::vec3_norm(in) * detail::vec3_norm(out);
        return l > 0.0 ? detail::vec3_dot(in, out) / l : 1.0;
    }

    // Whether each face at A has a face at B within the feature angle of it. With
    // A == B: whether all the faces there are within it of each other.
    bool NormalsAgree(std::int64_t A, std::int64_t B) const {
        std::vector<Vec3> at_b;
        for (const std::int64_t f : At(B)) {
            Vec3 n{};
            if (Normal(f, n))
                at_b.push_back(n);
        }
        for (const std::int64_t f : At(A)) {
            Vec3 n{};
            if (!Normal(f, n))
                continue;
            const auto close = [&](const Vec3& rM) {
                return detail::vec3_dot(n, rM) >= mCosFeature;
            };
            if (A == B ? !std::all_of(at_b.begin(), at_b.end(), close)
                       : !at_b.empty() && std::none_of(at_b.begin(), at_b.end(), close))
                return false;
        }
        return true;
    }

    // Collapsing U-V keeps the surface what it is: the points adjacent to both are
    // those the faces on the edge name, and no two faces come to lie on each other.
    bool LinkConditionHolds(std::int64_t U, std::int64_t V,
                            const std::vector<std::int64_t>& rOn) const {
        std::vector<std::int64_t> a = Neighbours(U), b = Neighbours(V), common;
        a.erase(std::unique(a.begin(), a.end()), a.end());
        b.erase(std::unique(b.begin(), b.end()), b.end());
        std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(common));
        if (common.size() != rOn.size())
            return false;
        if (rOn.size() == 2 && OnBoundary(U) && OnBoundary(V))
            return false;
        if (rOn.size() == 1 && At(U).size() == 1 && At(V).size() == 1)
            return false;  // the whole component
        for (const std::int64_t f : At(U)) {
            const std::int64_t* t = mrEdit.Ring(f);
            if (t[0] == V || t[1] == V || t[2] == V)
                continue;
            for (const std::int64_t g : At(V)) {
                const std::int64_t* s = mrEdit.Ring(g);
                int same = 0;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        same += t[i] != U && t[i] == s[j] ? 1 : 0;
                if (same == 2)
                    return false;
            }
        }
        return true;
    }

    // Whether moving point I to rAt leaves its faces (but for two) facing the way
    // they did.
    bool MoveKeepsFaces(std::int64_t I, const Vec3& rAt, std::int64_t Skip1,
                        std::int64_t Skip2) const {
        for (const std::int64_t f : At(I)) {
            if (f == Skip1 || f == Skip2)
                continue;
            Vec3 before{}, after{};
            if (!Normal(f, before))
                continue;
            const std::int64_t* t = mrEdit.Ring(f);
            const auto at = [&](int K) -> const Vec3& { return t[K] == I ? rAt : P(t[K]); };
            if (!NormalOf(at(0), at(1), at(2), after) ||
                detail::vec3_dot(before, after) < kMinTurnCosine)
                return false;
        }
        return true;
    }

    // Merge V into U at rAt when no other face turns; whether it was done.
    bool Move(std::int64_t U, std::int64_t V, const std::vector<std::int64_t>& rOn, const Vec3& rAt,
              const SurfaceEdit::Sources& rSources) {
        const std::int64_t f1 = rOn.empty() ? -1 : rOn[0], f2 = rOn.size() > 1 ? rOn[1] : -1;
        const Vec3 at = rAt;
        if (!MoveKeepsFaces(U, at, f1, f2) || !MoveKeepsFaces(V, at, f1, f2))
            return false;
        if (!rSources.empty())
            mrEdit.MovePoint(U, at, rSources);
        for (const std::int64_t f : rOn)
            Remove(f);
        for (const std::int64_t f : At(V)) {
            std::int64_t* t = mrEdit.Ring(f);
            for (int k = 0; k < 3; ++k)
                if (t[k] == V)
                    t[k] = U;
            auto& r_at = At(U);
            r_at.insert(std::lower_bound(r_at.begin(), r_at.end(), f), f);
        }
        At(V).clear();
        mrEdit.MergePoint(V, U);
        ++mNumCollapsed;
        ++mNumMerged;
        return true;
    }

    void Remove(std::int64_t F) {
        for (int k = 0; k < 3; ++k) {
            auto& r_at = At(mrEdit.Ring(F)[k]);
            r_at.erase(std::lower_bound(r_at.begin(), r_at.end(), F));
        }
        mrEdit.Drop(F);
    }
    // Bring face F, just removed, back on other corners.
    void Put(std::int64_t F, const std::array<std::int64_t, 3>& rRing) {
        mrEdit.Restore(F);
        mrEdit.SetRing(F, {rRing[0], rRing[1], rRing[2]});
        for (const std::int64_t v : rRing) {
            auto& r_at = At(v);
            r_at.insert(std::lower_bound(r_at.begin(), r_at.end(), F), F);
        }
    }

    /// A face may turn by up to about 78 degrees.
    static constexpr double kMinTurnCosine = 0.2;

    SurfaceEdit& mrEdit;
    const RemoveDegenerateFacesOptions& mrOptions;
    double mCosCap, mCosFeature;
    std::vector<std::vector<std::int64_t>> mFaces;  // per point, ascending
};

struct RdfBad {
    RdfKind mKind;
    double mSize;  // the length of the edge to act on
    std::int64_t mFace;
};

std::vector<RdfBad> rdf_find(const SurfaceEdit& rEdit, const RdfSurface& rSurface,
                             std::int64_t& rNeedles, std::int64_t& rCaps) {
    std::vector<std::uint8_t> kind(rEdit.NumFaces(), kRdfGood);
    parallel_for(rEdit.NumFaces(), [&](std::size_t f) {
        if (rEdit.IsAlive(static_cast<std::int64_t>(f)))
            kind[f] = rSurface.Classify(static_cast<std::int64_t>(f)).first;
    });
    std::vector<RdfBad> out;
    rNeedles = rCaps = 0;
    for (std::size_t f = 0; f < kind.size(); ++f) {
        if (kind[f] == kRdfGood)
            continue;
        const auto [k, edge] = rSurface.Classify(static_cast<std::int64_t>(f));
        ++(k == kRdfNeedle ? rNeedles : rCaps);
        out.push_back({k, rSurface.EdgeLength(static_cast<std::int64_t>(f), edge),
                       static_cast<std::int64_t>(f)});
    }
    // Needles first, the shortest edge first: a collapse may take a cap along.
    std::sort(out.begin(), out.end(), [](const RdfBad& rA, const RdfBad& rB) {
        return std::tie(rA.mKind, rA.mSize, rA.mFace) < std::tie(rB.mKind, rB.mSize, rB.mFace);
    });
    return out;
}

}  // namespace

RepairStepResult remove_degenerate_faces(const Mesh& rMesh,
                                         const RemoveDegenerateFacesOptions& rOptions) {
    const char* prefix = "meshio++: remove_degenerate_faces: ";
    if (!(rOptions.mNeedleRatio >= 0.0 && rOptions.mNeedleRatio < 1.0))
        throw std::invalid_argument(std::string(prefix) + "needle_ratio must be in [0, 1)");
    if (!(rOptions.mCapAngle > 90.0 && rOptions.mCapAngle <= 180.0))
        throw std::invalid_argument(std::string(prefix) + "cap_angle must be in (90, 180]");
    if (!(rOptions.mFeatureAngle > 0.0 && rOptions.mFeatureAngle <= 180.0))
        throw std::invalid_argument(std::string(prefix) + "feature_angle must be in (0, 180]");
    if (rOptions.mMaxIterations < 1)
        throw std::invalid_argument(std::string(prefix) + "max_iterations must be at least 1");
    SurfaceEdit edit(rMesh, "remove_degenerate_faces", detail::SurfaceFaces::Triangles);
    RepairStepResult out;
    out.mSkipped = edit.PassedThrough();
    const auto faces_before = static_cast<std::int64_t>(edit.NumFaces());
    RdfSurface surface(edit, rOptions);
    std::int64_t needles_before = 0, caps_before = 0, needles = 0, caps = 0;
    std::vector<RdfBad> bad = rdf_find(edit, surface, needles_before, caps_before);
    needles = needles_before;
    caps = caps_before;
    std::int64_t iterations = 0;
    while (!bad.empty() && iterations < rOptions.mMaxIterations) {
        ++iterations;
        std::int64_t done = 0;
        for (const RdfBad& r_bad : bad) {
            if (!edit.IsAlive(r_bad.mFace))
                continue;
            const auto [kind, edge] = surface.Classify(r_bad.mFace);
            if (kind == kRdfNeedle)
                done += surface.Collapse(r_bad.mFace, edge) ? 1 : 0;
            else if (kind == kRdfCap)
                done += surface.Flip(r_bad.mFace, edge) ? 1 : 0;
        }
        bad = rdf_find(edit, surface, needles, caps);
        if (done == 0)
            break;
    }
    std::int64_t faces_after = 0;
    for (std::int64_t f = 0; f < static_cast<std::int64_t>(edit.NumFaces()); ++f)
        faces_after += edit.IsAlive(f) ? 1 : 0;
    out.mCounts = {{"num_needles_before", needles_before},
                   {"num_caps_before", caps_before},
                   {"num_needles_after", needles},
                   {"num_caps_after", caps},
                   {"num_edges_collapsed", surface.mNumCollapsed},
                   {"num_edges_flipped", surface.mNumFlipped},
                   {"num_faces_removed", faces_before - faces_after},
                   {"num_points_removed", surface.mNumMerged},
                   {"iterations", iterations}};
    out.mDefectsRemain = needles + caps > 0;
    if (!bad.empty()) {
        RepairExamples left{"remaining_cells", 1, {}};
        for (const RdfBad& r_bad : bad)
            left.mIds.push_back(edit.CellOf(r_bad.mFace));
        std::sort(left.mIds.begin(), left.mIds.end());
        left.mIds.erase(std::unique(left.mIds.begin(), left.mIds.end()), left.mIds.end());
        if (left.mIds.size() > kRdfMaxListed)
            left.mIds.resize(kRdfMaxListed);
        out.mExamples.push_back(std::move(left));
        out.mWarnings.push_back(std::to_string(bad.size()) +
                                " needles or caps were left: removing them would change the "
                                "topology, turn a face over or lose a feature");
    }
    const bool changed = surface.mNumCollapsed + surface.mNumFlipped + surface.mNumDropped > 0;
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
