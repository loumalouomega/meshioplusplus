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
// mesh_cad_surface's faces: each meshed in its parameters, slivers merged with a neighbour, and
// the boundary splits their refinement asks for.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "../detail/edge_sampler.hpp"
#include "../detail/mesh_cad_reparam.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

/// A face's state before each meshing.
void McadSurfaceRun::ResetFace(std::size_t F) {
    McadFace& r_g = mFaces[F];
    r_g.mSmoothingDeferred = false;
    r_g.mRecord = MeshCadFaceRecord{};
    r_g.mRecord.mFace = static_cast<std::int64_t>(F);
    r_g.mRecord.mId = mrBrep.mFaces[F].mId;
    r_g.mInterior.clear();
    r_g.mTriangles.clear();
    r_g.mAsks.clear();
    r_g.mLopAsks.clear();
    r_g.mLopped.clear();
    r_g.mCurvedEdges.clear();
    r_g.mCurvedCentre.clear();
    r_g.mCurvedNormal.clear();
    r_g.mHighOrder.clear();
    r_g.mHighOrderUv.clear();
    r_g.mCurvedCornerUv.clear();
    r_g.mTriOwner.clear();
    r_g.mSizeSamples.clear();
    r_g.mHistogram.fill(0);
    r_g.mNumStretched = 0;
    r_g.mRefineBudgetReached = false;
    // What meshing adds to the skipped embedded edges is added
    // again by the next meshing.
    if (r_g.mSkippedBefore == std::string::npos)
        r_g.mSkippedBefore = r_g.mSkipped.size();
    r_g.mSkipped.resize(r_g.mSkippedBefore);
}

/// Every usable face, or with `Again` those whose last meshing left its
/// smoothing for the next one, meshed once more from where that one
/// started (the same boundary and refinement budget give the same mesh).
void McadSurfaceRun::MeshFaces(bool Defer, bool Again, const std::vector<char>* pOnly) {
    const std::size_t nf = mFaces.size();
    const std::vector<std::size_t> order = mcad_face_order(nf);
    McadQuality q = mQuality;
    q.mDeferSmoothing =
        Defer && (q.mMinAngleDeg > 0.0 || q.pSize || q.pMetric) && q.mSmoothIterations > 0;
    McadQuality q_finer;
    if (mpFiner) {
        q_finer = q;
        q_finer.pSize = mpFiner;
        q_finer.mDeferSmoothing = Defer && q.mSmoothIterations > 0;
    }
    parallel_for(
        nf,
        [&](std::size_t i) {
            const std::size_t f = order[i];
            McadFace& r_f = mFaces[f];
            // A merged sliver is meshed by its host's task (6.5.2).
            if (!r_f.mUsable || r_f.mMergedInto >= 0 || (Again && !r_f.mSmoothingDeferred) ||
                (pOnly && !(*pOnly)[f]))
                return;
            if (Again)
                r_f.mRefinedSoFar = r_f.mRefinedBefore;
            r_f.mRefinedBefore = r_f.mRefinedSoFar;
            const auto reset = [&]() { ResetFace(f); };
            // A flattening's coarse mesh is the uniform lattice, even in a
            // sized run: it only carries the surface's map, while a lattice
            // at the local size would let the conformal solve, whose
            // iterations grow with the mesh, outweigh the meshing it serves
            // (found by the fuzz target on a roof sized to a quarter of h).
            const auto coarse_quality = [](const McadQuality& rQq) {
                McadQuality c = rQq;
                c.pSize = nullptr;
                c.pMetric = nullptr;
                return c;
            };
            // The discrete reparametrisation (6.4.4): the face's unrefined
            // lattice is its coarse mesh, measured on its first meshing;
            // a face over the threshold is meshed in the flattening of
            // that mesh, rebuilt each meshing since splits move its
            // boundary, and in its parameters when it cannot be.
            // Virtual faces (6.5.2): a host and its sliver meshed as one,
            // in the flattening of their glued coarse meshes, the merged
            // loop leaving out the edges they share. False (the merge
            // undone, both faces meshed on their own) when they cannot be.
            const auto mesh_merged = [&](const McadQuality& rQq) {
                std::string why;
                detail::McadCoarseMesh glued;
                mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                               coarse_quality(rQq), &glued);
                reset();
                if (!glued.mFilled)
                    why = "the host has no unrefined triangulation to flatten";
                else if (!glued.mWhy.empty())
                    why = glued.mWhy;
                std::vector<const detail::BrepSurfaceEval*> surfaces{r_f.pSurface.get()};
                // Each sliver glued on in the order it joined, along the
                // edges it shares with the faces glued before it.
                for (std::size_t inner_i = 0; inner_i < r_f.mMergedSlivers.size() && why.empty();
                     ++inner_i) {
                    const std::size_t s = r_f.mMergedSlivers[inner_i];
                    McadFace& r_sl = mFaces[s];
                    detail::McadCoarseMesh cs;
                    mcad_mesh_face(r_sl, mrBrep.mFaces[s], mUses, mTraces, mBoundary, mrOptions,
                                   coarse_quality(rQq), &cs);
                    ResetFace(s);
                    if (!cs.mFilled) {
                        why = "a sliver has no unrefined triangulation to flatten";
                        break;
                    }
                    std::set<std::int64_t> shared;
                    for (const std::size_t e : r_f.mSharedEdges[inner_i])
                        for (const std::size_t u : mEdges[e].mUses)
                            shared.insert(mUses[u].mIds.begin(), mUses[u].mIds.end());
                    glued = mcad_glue(glued, cs, shared, why);
                    surfaces.push_back(r_sl.pSurface.get());
                }
                detail::McadDisc disc;
                if (why.empty())
                    why = detail::mcad_build_disc(glued, surfaces, disc);
                if (why.empty()) {
                    std::swap(r_f.mLoops, r_f.mMergedLoops);
                    std::swap(r_f.mLoopReversed, r_f.mMergedReversed);
                    mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions, rQq,
                                   nullptr, &disc);
                    std::swap(r_f.mLoops, r_f.mMergedLoops);
                    std::swap(r_f.mLoopReversed, r_f.mMergedReversed);
                    const MeshCadFaceStatus st = r_f.mRecord.mStatus;
                    if (st == MeshCadFaceStatus::Ok || r_f.mFolded ||
                        st == MeshCadFaceStatus::BudgetExceeded)
                        return true;
                    why = "meshing their flattening failed: " + r_f.mRecord.mReason;
                    reset();
                }
                // The whole group undone: every sliver meshed on its own.
                const std::vector<std::size_t> slivers = std::move(r_f.mMergedSlivers);
                r_f.mMergedSlivers.clear();
                r_f.mSharedEdges.clear();
                r_f.mMergeWhy = why;
                for (const std::size_t s : slivers) {
                    mFaces[s].mMergedInto = -1;
                    ResetFace(s);
                    mcad_mesh_face(mFaces[s], mrBrep.mFaces[s], mUses, mTraces, mBoundary,
                                   mrOptions, rQq);
                }
                return false;
            };
            const auto mesh_one = [&](const McadQuality& rQq) {
                if (!r_f.mMergedSlivers.empty() && mesh_merged(rQq))
                    return;
                const double threshold = mrOptions.mReparamConditionNumber;
                using Route = McadFace::Route;
                if (!(threshold > 0.0) || r_f.mRoute == Route::Below ||
                    r_f.mRoute == Route::Declined) {
                    mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                                   rQq);
                    return;
                }
                detail::McadCoarseMesh coarse;
                mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                               coarse_quality(rQq), &coarse);
                reset();
                const auto decline = [&](const std::string& rWhy) {
                    r_f.mRoute = Route::Declined;
                    r_f.mRouteWhy = rWhy;
                    mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                                   rQq);
                };
                if (!coarse.mFilled) {
                    // It fails, or has no lattice to flatten, either way.
                    if (r_f.mRoute == Route::Unmeasured)
                        r_f.mRoute = Route::Below;
                    mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                                   rQq);
                    return;
                }
                const std::vector<const detail::BrepSurfaceEval*> surfaces{r_f.pSurface.get()};
                if (r_f.mRoute == Route::Unmeasured) {
                    r_f.mRouteCond = detail::mcad_coarse_condition(coarse, surfaces, coarse.mL11,
                                                                   coarse.mL12, coarse.mL22);
                    if (!(r_f.mRouteCond > threshold)) {
                        r_f.mRoute = Route::Below;
                        mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions,
                                       rQq);
                        return;
                    }
                    r_f.mRoute = Route::Taken;
                }
                if (!coarse.mWhy.empty())
                    return decline(coarse.mWhy);
                detail::McadDisc disc;
                const std::string why = detail::mcad_build_disc(coarse, surfaces, disc);
                if (!why.empty())
                    return decline(why);
                const double cond_disc = detail::mcad_disc_condition(disc);
                if (r_f.mRouteMethod == 0) {
                    // The first flattening is judged against the face's
                    // own parameters; later ones only follow its
                    // boundary splits.
                    r_f.mRouteCondDisc = cond_disc;
                    if (!(cond_disc < r_f.mRouteCond))
                        return decline("its flattening is no better than its parameters");
                }
                r_f.mRouteMethod = disc.mMethod;
                mcad_mesh_face(r_f, mrBrep.mFaces[f], mUses, mTraces, mBoundary, mrOptions, rQq,
                               nullptr, &disc);
                const MeshCadFaceStatus st = r_f.mRecord.mStatus;
                const bool structural = st != MeshCadFaceStatus::Ok && !r_f.mFolded &&
                                        st != MeshCadFaceStatus::BudgetExceeded;
                if (structural) {
                    const std::string what = r_f.mRecord.mReason;
                    reset();
                    decline("meshing its flattening failed: " + what);
                }
            };
            const McadQuality& r_q = mpFiner && mpFolds->mFiner[f] ? q_finer : q;
            const auto once = [&]() {
                reset();
                try {
                    if (r_f.mUnrefined) {
                        McadQuality unrefined = mQuality;
                        unrefined.pSize = r_q.pSize;
                        unrefined.mMinAngleDeg = 0.0;
                        unrefined.mNoSizeRefine = true;
                        mesh_one(unrefined);
                    } else {
                        mesh_one(r_q);
                    }
                } catch (const std::exception& r_x) {
                    r_f.mRecord.mStatus = MeshCadFaceStatus::Other;
                    r_f.mRecord.mReason = mcad_why(r_x);
                    r_f.mTriangles.clear();
                    r_f.mInterior.clear();
                    r_f.mAsks.clear();
                    r_f.mLopAsks.clear();
                    r_f.mLopped.clear();
                    r_f.mCurvedEdges.clear();
                    r_f.mCurvedCentre.clear();
                    r_f.mCurvedNormal.clear();
                    r_f.mHighOrder.clear();
                    r_f.mHighOrderUv.clear();
                    r_f.mCurvedCornerUv.clear();
                }
            };
            once();
            r_f.mFoldStreak = r_f.mFolded ? r_f.mFoldStreak + 1 : 0;
            // Every triangle collapsed: once more with an interior grid
            // (6.5.7), kept for every later meshing of the face.
            // Untangling (6.6.3): a curved element with two sides along
            // one edge folds at their corner whatever its nodes do, so
            // the face takes the interior grid too, which gives every
            // element a corner inside it.
            if ((r_f.mCollapsed || (mQuality.mUntangle && r_f.mStraightCorner)) &&
                !r_f.mForceInterior) {
                r_f.mForceInterior = true;
                r_f.mRefinedSoFar = r_f.mRefinedBefore;
                once();
            }
        },
        1);
    // The balls the faces left, after them all (the smallest, so the
    // order does not matter), for the next meshing.
    for (const McadFace& r_f : mFaces)
        for (const auto& [x, r_c] : r_f.mLopped) {
            auto [it, fresh] = mLopRadius.emplace(x, r_c.mLopRadius);
            if (!fresh)
                it->second = std::min(it->second, r_c.mLopRadius);
        }
}

/// Faces, each in its own parameters.
void McadSurfaceRun::SetQuality() {
    mQuality.mMinAngleDeg = mrOptions.mMinAngleDeg;
    mQuality.mSmoothIterations = mrOptions.mSmoothIterations;
    mQuality.mSmoothMethod = mrOptions.mSmoothMethod;
    mQuality.pSize = mpSize;
    mQuality.pMetric = mpMetric;
    mQuality.mCollectSizes = mpSamples != nullptr;
    // Corner lopping (6.2.3): each corner's ball, the smallest radius any
    // face's meshing or any split left, by the corner's position (its id
    // stays, but the position names it whatever is renumbered).
    mQuality.mLopCorners = mExtras.mLopCorners;
    mQuality.mUntangle = mExtras.mUntangle && mrOptions.mOrder > 1;
    mQuality.pLopRadius = &mLopRadius;
    // A pole is the corner of a degenerate edge; corner ids come first, so
    // they do not move when edges are split.
    mQuality.mNumFaces = static_cast<std::int64_t>(
        std::count_if(mFaces.begin(), mFaces.end(), [](const McadFace& rF) { return rF.mUsable; }));
    mQuality.mPole.assign(mNumCorners, 0);
    for (const McadEdge& r_e : mEdges)
        if (r_e.mFail == MeshCadFaceStatus::Ok && r_e.mSamples.mDegenerate)
            for (const std::size_t u : r_e.mUses)
                if (!mUses[u].mIds.empty() && mUses[u].mIds.front() >= 0 &&
                    static_cast<std::size_t>(mUses[u].mIds.front()) < mNumCorners)
                    mQuality.mPole[static_cast<std::size_t>(mUses[u].mIds.front())] = 1;
}

/// Virtual faces (6.5.2): a face narrower than h (twice its area over its
/// perimeter, on its first meshing), which then has no interior point and
/// forces triangles as thin as itself, is meshed with the neighbour it
/// shares the most edge length with, along manifold edges only, when the
/// two meet tangentially there (their normals within 30 degrees at every
/// shared sample, the virtual edges' turn) and the shared edges are one
/// run of each loop. Their glued coarse meshes are flattened as one
/// (6.4.4), so the host's triangulation spans both; each triangle keeps
/// the face its centroid lies in. The model is not changed (Sheffer et
/// al. 2000 build the same virtual topology).
void McadSurfaceRun::MergeSlivers() {
    const std::size_t nf = mFaces.size();
    if (!mExtras.mVirtualFaces)
        return;
    const auto point_of = [&](const McadFace& rF, std::int64_t Id) -> const Vec3& {
        return Id >= 0 ? mBoundary[static_cast<std::size_t>(Id)]
                       : rF.mInterior[static_cast<std::size_t>(-Id - 1)];
    };
    std::vector<double> width(nf, std::numeric_limits<double>::infinity());
    std::vector<char> sliver(nf, 0);
    for (std::size_t f = 0; f < nf; ++f) {
        const McadFace& r_f = mFaces[f];
        if (!r_f.mUsable || r_f.mRecord.mStatus != MeshCadFaceStatus::Ok || r_f.mTriangles.empty())
            continue;
        double area = 0.0;
        Vec3 centre{0.0, 0.0, 0.0};
        for (const auto& r_t : r_f.mTriangles) {
            const Vec3& a = point_of(r_f, r_t[0]);
            const Vec3& b = point_of(r_f, r_t[1]);
            const Vec3& c = point_of(r_f, r_t[2]);
            const Vec3 e1{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const Vec3 e2{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
            const Vec3 n = detail::vec3_cross(e1, e2);
            area += 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            for (std::size_t k = 0; k < 3; ++k)
                centre[k] += (a[k] + b[k] + c[k]) / (3.0 * double(r_f.mTriangles.size()));
        }
        double perimeter = 0.0;
        for (const auto& r_loop : r_f.mLoops)
            for (const std::size_t u : r_loop)
                for (std::size_t k = 0; k + 1 < mUses[u].mIds.size(); ++k)
                    perimeter += detail::vec3_norm(detail::vec3_sub(
                        mBoundary[static_cast<std::size_t>(mUses[u].mIds[k])],
                        mBoundary[static_cast<std::size_t>(mUses[u].mIds[k + 1])]));
        if (!(perimeter > 0.0))
            continue;
        width[f] = 2.0 * area / perimeter;
        const double hf = mpSize ? mpSize->At(centre) : mTargetSize;
        sliver[f] = width[f] < hf ? 1 : 0;
    }
    // The outward normal of face F at the parameters of use U's sample K.
    const auto normal_at = [&](std::size_t F, std::size_t U, std::size_t K) {
        const Vec2 uv = Trace(U).Uv(mUses[U].mParams[K]);
        Vec3 x{}, su{}, sv{};
        mFaces[F].pSurface->Eval(uv[0], uv[1], x.data(), su.data(), sv.data());
        Vec3 n = detail::vec3_cross(su, sv);
        if (mrBrep.mFaces[F].mSwappedNormal)
            n = {-n[0], -n[1], -n[2]};
        return n;
    };
    std::vector<char> hosting(nf, 0);
    // A group (a host and the slivers that joined it) is capped, so a
    // flattening never spans more of the model than a fillet's strips.
    constexpr std::size_t max_group = 8;
    // The group a face is in: its host, or -1.
    const auto group_of = [&](std::size_t G) -> std::int64_t {
        if (hosting[G])
            return static_cast<std::int64_t>(G);
        return mFaces[G].mMergedInto;
    };
    // Whether use U's edge is a manifold edge whose other use lies in a
    // face `rIn` accepts.
    const auto shares = [&](std::size_t U, const auto& rIn) {
        const std::int64_t e = mUses[U].mEdge;
        if (e < 0 || mUses[U].mEmbedded)
            return false;
        const McadEdge& r_e = mEdges[static_cast<std::size_t>(e)];
        if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate)
            return false;
        const std::size_t o = r_e.mUses[0] == U ? r_e.mUses[1] : r_e.mUses[0];
        return rIn(mUses[o].mFace);
    };
    // The first position of a cyclic run of the uses `rIn` accepts in
    // `rLoop`, and its length; false when they are not one run (or are
    // the whole loop).
    const auto run_of = [&](const std::vector<std::size_t>& rLoop, const auto& rIn,
                            std::size_t& rFirst, std::size_t& rLen) {
        const std::size_t n = rLoop.size();
        std::size_t count = 0, starts = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const bool in = shares(rLoop[i], rIn);
            count += in ? 1 : 0;
            if (in && !shares(rLoop[(i + n - 1) % n], rIn)) {
                ++starts;
                rFirst = i;
            }
        }
        rLen = count;
        return starts == 1 && count > 0 && count < n;
    };
    // The widest face of a chain no face but a sliver borders, which
    // hosts the rest (below).
    std::vector<char> seed(nf, 0);
    // One sliver's record, and the slivers declined so far with it; a
    // sliver declined in one round is tried again in the next.
    std::vector<std::int64_t> record_of(nf, -1);
    const auto attempt = [&](std::size_t s, bool First) {
        MeshCadMergedFace rec;
        rec.mSliver = static_cast<std::int64_t>(s);
        rec.mWidth = width[s];
        const McadFace& r_s = mFaces[s];
        const auto keep = [&]() {
            if (record_of[s] < 0) {
                record_of[s] = static_cast<std::int64_t>(mMergedFound.size());
                mMergedFound.push_back(rec);
            } else {
                mMergedFound[static_cast<std::size_t>(record_of[s])] = rec;
            }
        };
        const auto decline = [&](const std::string& rWhy) {
            if (!First)
                return;  // the first round's reason stands
            rec.mReason = rWhy;
            keep();
        };
        if (r_s.mLoops.size() != 1 || !r_s.mEmbedded.empty()) {
            decline("it has holes or embedded edges");
            return false;
        }
        // The neighbours across the most edge length: on the first
        // round faces that are neither slivers nor hosts, then the
        // groups formed so far (by their host).
        std::map<std::size_t, double> along;
        for (const std::size_t u : r_s.mLoops[0]) {
            const std::int64_t e = mUses[u].mEdge;
            if (e < 0)
                continue;
            const McadEdge& r_e = mEdges[static_cast<std::size_t>(e)];
            if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok ||
                r_e.mSamples.mDegenerate)
                continue;
            const std::size_t o = r_e.mUses[0] == u ? r_e.mUses[1] : r_e.mUses[0];
            const std::size_t g = mUses[o].mFace;
            if (g == s || mUses[o].mEmbedded)
                continue;
            if (First) {
                along[g] += r_e.mSamples.mLength;
            } else {
                const std::int64_t root = group_of(g);
                if (root >= 0)
                    along[static_cast<std::size_t>(root)] += r_e.mSamples.mLength;
            }
        }
        // The neighbours by the edge length they share, most first (ties
        // to the lower index), each tried until one meets the sliver
        // tangentially along one run of both loops.
        std::vector<std::pair<double, std::size_t>> order;
        for (const auto& [g, len] : along) {
            if (!mFaces[g].mUsable || mFaces[g].mRecord.mStatus != MeshCadFaceStatus::Ok)
                continue;
            if (First ? ((!sliver[g] || seed[g]) && !hosting[g])
                      : mFaces[g].mMergedSlivers.size() + 1 < max_group)
                order.emplace_back(-len, g);
        }
        std::sort(order.begin(), order.end());
        if (order.empty()) {
            decline("no neighbour that is not itself a sliver or a host");
            return false;
        }
        // Merge into the group hosted by `G` (G alone when it hosts none)
        // when it can be; otherwise why not.
        const auto try_host = [&](std::size_t G) -> std::string {
            McadFace& r_h = mFaces[G];
            const bool grouped = !r_h.mMergedSlivers.empty();
            const auto in_group = [&](std::size_t F) {
                return F == G || (mFaces[F].mMergedInto == static_cast<std::int64_t>(G));
            };
            const auto is_s = [&](std::size_t F) { return F == s; };
            std::size_t ps = 0, ns = 0;
            if (!run_of(r_s.mLoops[0], in_group, ps, ns))
                return "the edges it shares with its neighbour are not one run of its loop";
            const auto& r_loops = grouped ? r_h.mMergedLoops : r_h.mLoops;
            std::size_t lh = r_loops.size(), ph = 0, nh = 0;
            for (std::size_t l = 0; l < r_loops.size(); ++l) {
                std::size_t first = 0, len = 0;
                if (run_of(r_loops[l], is_s, first, len)) {
                    lh = l;
                    ph = first;
                    nh = len;
                }
            }
            if (lh == r_loops.size() || nh != ns)
                return "the edges it shares are not one run of its neighbour's loop";
            const auto reversed = [&](std::size_t L, std::size_t I) {
                return grouped && r_h.mMergedReversed[L][I] != 0;
            };
            // Tangency at every shared sample.
            std::vector<std::size_t> shared;
            for (std::size_t i = 0; i < ns; ++i) {
                const std::size_t u = r_s.mLoops[0][(ps + i) % r_s.mLoops[0].size()];
                const McadEdge& r_e = mEdges[static_cast<std::size_t>(mUses[u].mEdge)];
                shared.push_back(static_cast<std::size_t>(mUses[u].mEdge));
                const std::size_t o = r_e.mUses[0] == u ? r_e.mUses[1] : r_e.mUses[0];
                const std::size_t n = mUses[u].mIds.size();
                for (std::size_t k = 0; k < n; ++k) {
                    const std::size_t ko = mUses[o].mIds[k] == mUses[u].mIds[k] ? k : n - 1 - k;
                    const Vec3 a = normal_at(s, u, k);
                    const Vec3 b = normal_at(mUses[o].mFace, o, ko);
                    const double la = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
                    const double lb = std::sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
                    if (!(la > 0.0) || !(lb > 0.0))
                        continue;
                    if (!((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (la * lb) >
                          std::cos(30.0 * kMcadPi / 180.0)))
                        return "it does not meet its neighbour tangentially (the normals "
                               "turn 30 degrees or more)";
                }
            }
            // The merged loop: the host's (or group's) from after the
            // run round to its start (corner B to corner A), then the
            // sliver's other uses from A to B, forwards or backwards.
            const auto& r_hl = r_loops[lh];
            const std::size_t ua = r_hl[ph];
            const std::int64_t corner_a =
                reversed(lh, ph) ? mUses[ua].mIds.back() : mUses[ua].mIds.front();
            std::vector<std::size_t> loop;
            std::vector<char> back;
            for (std::size_t i = nh; i < r_hl.size(); ++i) {
                const std::size_t k = (ph + i) % r_hl.size();
                loop.push_back(r_hl[k]);
                back.push_back(reversed(lh, k) ? 1 : 0);
            }
            const auto& r_sl = r_s.mLoops[0];
            const std::size_t rest = r_sl.size() - ns;
            const std::size_t after = (ps + ns) % r_sl.size();
            const std::size_t before = (ps + r_sl.size() - 1) % r_sl.size();
            if (mUses[r_sl[after]].mIds.front() == corner_a) {
                for (std::size_t i = 0; i < rest; ++i) {
                    loop.push_back(r_sl[(after + i) % r_sl.size()]);
                    back.push_back(0);
                }
            } else if (mUses[r_sl[before]].mIds.back() == corner_a) {
                for (std::size_t i = 0; i < rest; ++i) {
                    loop.push_back(r_sl[(before + r_sl.size() - i) % r_sl.size()]);
                    back.push_back(1);
                }
            } else {
                return "the edges it shares do not end at its neighbour's corners";
            }
            if (!grouped) {
                r_h.mMergedLoops = r_h.mLoops;
                r_h.mMergedReversed.assign(r_h.mLoops.size(), {});
                for (std::size_t l = 0; l < r_h.mLoops.size(); ++l)
                    r_h.mMergedReversed[l].assign(r_h.mLoops[l].size(), 0);
            }
            r_h.mMergedLoops[lh] = std::move(loop);
            r_h.mMergedReversed[lh] = std::move(back);
            r_h.mMergedSlivers.push_back(s);
            r_h.mSharedEdges.push_back(shared);
            mFaces[s].mMergedInto = static_cast<std::int64_t>(G);
            hosting[G] = 1;
            rec.mHost = static_cast<std::int64_t>(G);
            for (const std::size_t e : shared)
                rec.mEdges.push_back(mEdges[e].mBrepEdge);
            return {};
        };
        std::string why;
        for (const auto& r_o : order) {
            why = try_host(r_o.second);
            if (why.empty())
                break;
        }
        if (!why.empty()) {
            decline(why);
            return false;
        }
        rec.mMerged = true;
        keep();
        return true;
    };
    for (std::size_t s = 0; s < nf; ++s)
        if (sliver[s])
            attempt(s, true);
    // Chains (a fillet split into strips) and slivers between two faces
    // already merged: a sliver left over joins a group it borders, in
    // rounds until none joins.
    const auto free_sliver = [&](std::size_t F) {
        return sliver[F] && !hosting[F] && mFaces[F].mMergedInto < 0 &&
               mFaces[F].mLoops.size() == 1 && mFaces[F].mEmbedded.empty();
    };
    const auto chain_rounds = [&]() {
        for (bool joined = true; joined;) {
            joined = false;
            for (std::size_t s = 0; s < nf; ++s)
                if (free_sliver(s))
                    joined = attempt(s, false) || joined;
        }
    };
    chain_rounds();
    // A chain all of whose faces are slivers (a fillet narrower than h
    // split into strips, with nothing wider beside it along an edge): no
    // round above finds it a host. Its widest face hosts it (ties to the
    // lower index), and the rest join in the same rounds, so the strips
    // are meshed as one face where the model has them, up to the cap.
    {
        // The faces across use U's manifold edge.
        const auto across = [&](std::size_t U) -> std::int64_t {
            const std::int64_t e = mUses[U].mEdge;
            if (e < 0 || mUses[U].mEmbedded)
                return -1;
            const McadEdge& r_e = mEdges[static_cast<std::size_t>(e)];
            if (r_e.mUses.size() != 2 || r_e.mFail != MeshCadFaceStatus::Ok ||
                r_e.mSamples.mDegenerate)
                return -1;
            const std::size_t o = r_e.mUses[0] == U ? r_e.mUses[1] : r_e.mUses[0];
            if (mUses[o].mEmbedded || mUses[o].mFace == mUses[U].mFace)
                return -1;
            return static_cast<std::int64_t>(mUses[o].mFace);
        };
        std::vector<char> seen(nf, 0);
        std::vector<std::size_t> seeds;
        for (std::size_t s = 0; s < nf; ++s) {
            if (seen[s] || !free_sliver(s))
                continue;
            std::vector<std::size_t> chain{s};
            seen[s] = 1;
            bool bordered = false;
            for (std::size_t i = 0; i < chain.size(); ++i)
                for (const std::size_t u : mFaces[chain[i]].mLoops[0]) {
                    const std::int64_t g = across(u);
                    if (g < 0)
                        continue;
                    const auto gg = static_cast<std::size_t>(g);
                    if (!mFaces[gg].mUsable || mFaces[gg].mRecord.mStatus != MeshCadFaceStatus::Ok)
                        continue;
                    if (!free_sliver(gg)) {
                        bordered = true;
                    } else if (!seen[gg]) {
                        seen[gg] = 1;
                        chain.push_back(gg);
                    }
                }
            if (bordered || chain.size() < 2)
                continue;
            // Widths within round-off of each other tie.
            std::size_t w = chain.front();
            for (const std::size_t f : chain) {
                const double tie = 1e-9 * std::max(width[f], width[w]);
                if (width[f] > width[w] + tie || (width[f] >= width[w] - tie && f < w))
                    w = f;
            }
            seed[w] = 1;
            seeds.push_back(w);
        }
        if (!seeds.empty()) {
            for (std::size_t s = 0; s < nf; ++s)
                if (free_sliver(s) && !seed[s])
                    attempt(s, true);
            chain_rounds();
            for (const std::size_t w : seeds) {
                if (!hosting[w] || record_of[w] < 0)
                    continue;
                MeshCadMergedFace& r_rec = mMergedFound[static_cast<std::size_t>(record_of[w])];
                r_rec.mHost = static_cast<std::int64_t>(w);
                r_rec.mMerged = true;
                r_rec.mReason.clear();
            }
        }
    }
    std::vector<char> again(nf, 0);
    bool any = false;
    for (std::size_t f = 0; f < nf; ++f)
        if (!mFaces[f].mMergedSlivers.empty()) {
            again[f] = 1;
            any = true;
        }
    if (any)
        MeshFaces(true, false, &again);
}

/// Boundary splits refinement asks for (6.2.2): a boundary piece is an
/// edge's, shared with its neighbours, so it is halved by arc length in
/// every use (at a power-of-two distance from a sharp corner: concentric
/// shells), the crossings are searched again, and every face is meshed
/// again, until none asks. The requests of all faces are merged in
/// (edge, piece) order, so the result does not depend on the thread
/// count. A piece within the tolerance, or a degenerate edge, is not
/// split: its face keeps the triangles it has and reports them.
/// A face that folds asks for splits as refinement does (6.4.3).
void McadSurfaceRun::RefineBoundary() {
    const std::size_t nf = mFaces.size();
    const bool any_fold = std::any_of(mFaces.begin(), mFaces.end(),
                                      [](const McadFace& rF) { return rF.mNeedsRounds; });
    if (!(mrOptions.mMinAngleDeg > 0.0 || mpSize || mpFiner || mpMetric || any_fold))
        return;
    constexpr int max_refine_rounds = 16;
    // Folded in the varying metric (6.4.1) for `Streak` meshings in a
    // row, or when no split is left to make: the metric at an edge's
    // midpoint is the surface's to first order only, and on a small,
    // strongly curved face it can keep a diagonal that lifts backwards
    // whatever the boundary. Such a face is meshed again in its mean
    // metric, kept for every later meshing of it, and the rounds go on.
    const auto to_mean = [&](int Streak) {
        if (mrOptions.mMetric != MeshCadMetric::Varying && !mpMetric)
            return false;
        std::vector<char> again(nf, 0);
        bool any = false;
        for (std::size_t f = 0; f < nf; ++f)
            if (mFaces[f].mFolded && !mFaces[f].mMeanMetric && mFaces[f].mFoldStreak >= Streak) {
                mFaces[f].mMeanMetric = true;
                again[f] = 1;
                any = true;
            }
        if (any)
            MeshFaces(true, false, &again);
        return any;
    };
    // A host and its sliver (6.5.2) folded in their flattening for
    // `Streak` meshings in a row, or when no split is left: the merge is
    // undone, both faces are meshed on their own from then on, and the
    // rounds go on, so a pair is not failed that apart would mesh.
    const auto unmerge = [&](int Streak) {
        std::vector<char> again(nf, 0);
        bool any = false;
        for (std::size_t f = 0; f < nf; ++f) {
            McadFace& r_h = mFaces[f];
            if (r_h.mMergedSlivers.empty() || !r_h.mFolded || r_h.mFoldStreak < Streak)
                continue;
            for (const std::size_t s : r_h.mMergedSlivers) {
                mFaces[s].mMergedInto = -1;
                again[s] = 1;
            }
            r_h.mMergedSlivers.clear();
            r_h.mSharedEdges.clear();
            r_h.mMergeWhy = "their flattening kept a triangle folded";
            again[f] = 1;
            any = true;
        }
        if (any)
            MeshFaces(true, false, &again);
        return any;
    };
    for (int round = 0;; ++round) {
        // A face whose refinement spent its points is not refined
        // further, since every round would spend them again: it is
        // meshed unrefined on its current boundary, which stays shared,
        // and warned; the rounds go on for the others, whose asks are
        // still to be split (a fold's among them).
        bool spent = false;
        for (std::size_t f = 0; f < nf; ++f)
            if (mFaces[f].mRefineBudgetReached && !mFaces[f].mUnrefined) {
                mFaces[f].mUnrefined = true;
                spent = true;
                Warn("face " + std::to_string(f) +
                     ": refinement did not finish within its points (its share of "
                     "max_points, at most twice its unrefined ones); the face is "
                     "meshed unrefined");
            }
        if (spent) {
            MeshFaces(true, false);
            continue;
        }
        if (to_mean(3) || unmerge(3))
            continue;
        std::map<std::size_t, std::map<std::size_t, std::size_t>> split;
        for (std::size_t f = 0; f < nf; ++f)
            for (const auto& r_a : mFaces[f].mAsks) {
                const McadEdge& r_e = mEdges[r_a[0]];
                if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                    !(detail::vec3_norm(detail::vec3_sub(r_e.mSamples.mPoints[r_a[1]],
                                                         r_e.mSamples.mPoints[r_a[1] + 1])) > mTol))
                    continue;
                split[r_a[0]][r_a[1]] |= r_a[2];
            }
        // Corner lopping (6.2.3): a piece is split where it leaves a
        // corner's ball (the smallest radius asked at the start's end,
        // else at the end's), and a piece turning more than pi / 3, past
        // what Pav and Walkington assume of a curve, at its midpoint.
        std::map<std::size_t, std::map<std::size_t, McadLopAsk>> lop_split;
        if (mExtras.mLopCorners) {
            for (std::size_t f = 0; f < nf; ++f)
                for (const McadLopAsk& r_a : mFaces[f].mLopAsks) {
                    const McadEdge& r_e = mEdges[r_a.mEdge];
                    if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                        r_a.mPiece + 1 >= r_e.mSamples.mPoints.size() ||
                        (r_a.mEnd != 1 && r_a.mEnd != 2))
                        continue;
                    split[r_a.mEdge][r_a.mPiece] |= 0;
                    auto [it, fresh] = lop_split[r_a.mEdge].emplace(r_a.mPiece, r_a);
                    if (!fresh &&
                        (r_a.mEnd < it->second.mEnd ||
                         (r_a.mEnd == it->second.mEnd && r_a.mDistance < it->second.mDistance)))
                        it->second = r_a;
                }
            for (std::size_t e = 0; e < mEdges.size(); ++e) {
                const McadEdge& r_e = mEdges[e];
                if (r_e.mFail != MeshCadFaceStatus::Ok || r_e.mSamples.mDegenerate ||
                    !mTraces[r_e.mMaster])
                    continue;
                const auto& r_p = r_e.mSamples.mParams;
                for (std::size_t k = 0; k + 1 < r_p.size(); ++k)
                    if (mcad_piece_turning(Trace(r_e.mMaster), r_p[k], r_p[k + 1]) >
                            kMcadPi / 3.0 &&
                        detail::vec3_norm(detail::vec3_sub(r_e.mSamples.mPoints[k],
                                                           r_e.mSamples.mPoints[k + 1])) > mTol)
                        split[e][k] |= 0;
            }
        }
        if (split.empty()) {
            if (!to_mean(1) && !unmerge(1))
                break;
            continue;
        }
        std::size_t added = 0;
        for (const auto& [e, r_pieces] : split)
            added += r_pieces.size();
        if (round >= max_refine_rounds) {
            Warn("refinement stopped after " + std::to_string(max_refine_rounds) +
                 " rounds of boundary splits");
            unmerge(1);
            break;
        }
        if (static_cast<std::int64_t>(mBoundary.size() + added) > mrOptions.mMaxPoints) {
            Warn("refinement stopped: its boundary splits would exceed max_points");
            unmerge(1);
            break;
        }
        for (const auto& [e, r_pieces] : split) {
            McadEdge& r_e = mEdges[e];
            std::vector<std::size_t> pieces;
            std::vector<double> at;
            const auto lop_it = lop_split.find(e);
            for (const auto& [piece, end] : r_pieces) {
                double a = 0.5;
                const McadLopAsk* p_lop = nullptr;
                if (lop_it != lop_split.end()) {
                    const auto it = lop_it->second.find(piece);
                    if (it != lop_it->second.end())
                        p_lop = &it->second;
                }
                if (p_lop) {
                    // Where the 3-D distance from the corner is the
                    // ball's radius: bisected along the trace, then the
                    // corner's radius is that split's own distance.
                    const detail::TrimTrace& r_tr = Trace(r_e.mMaster);
                    const auto& r_fr = r_e.mSamples.mFractions;
                    const std::int64_t inner_corner_id =
                        mUses[r_e.mMaster].mIds[p_lop->mEnd == 1 ? piece : piece + 1];
                    const Vec3 corner = mBoundary[static_cast<std::size_t>(inner_corner_id)];
                    const auto at_fraction = [&, index = piece](double A) {
                        const double f = (1.0 - A) * r_fr[index] + A * r_fr[index + 1];
                        return r_tr.Point(r_tr.ParamAtLength(f * r_e.mSamples.mLength));
                    };
                    const auto from_corner = [&](double A) {
                        return detail::vec3_norm(
                            detail::vec3_sub(corner, at_fraction(p_lop->mEnd == 1 ? A : 1.0 - A)));
                    };
                    // A piece that ends inside the ball is the shrink
                    // rule's, not split here.
                    if (!(from_corner(1.0) > p_lop->mDistance))
                        continue;
                    double inner_lo = 0.0;
                    double inner_hi = 1.0;
                    for (int k = 0; k < 64 && inner_hi - inner_lo > 1e-15; ++k) {
                        const double mid = 0.5 * (inner_lo + inner_hi);
                        (from_corner(mid) < p_lop->mDistance ? inner_lo : inner_hi) = mid;
                    }
                    const double b = 0.5 * (inner_lo + inner_hi);
                    a = p_lop->mEnd == 1 ? b : 1.0 - b;
                    const double d = from_corner(b);
                    auto [it, fresh] = mLopRadius.emplace(corner, d);
                    if (!fresh)
                        it->second = std::min(it->second, d);
                    pieces.push_back(piece);
                    at.push_back(a);
                    continue;
                }
                if (end == 1 || end == 2) {
                    // A power of two in (L / 3, 2 L / 3] from the corner.
                    const double len =
                        (r_e.mSamples.mFractions[piece + 1] - r_e.mSamples.mFractions[piece]) *
                        r_e.mSamples.mLength;
                    int ex = 0;
                    std::frexp(2.0 * len / 3.0, &ex);
                    const double r = std::ldexp(1.0, ex - 1);
                    if (len > 0.0 && r > len / 3.0 && r <= 2.0 * len / 3.0)
                        a = end == 1 ? r / len : 1.0 - r / len;
                }
                pieces.push_back(piece);
                at.push_back(a);
            }
            detail::edge_refine(Trace(r_e.mMaster), r_e.mSamples, pieces, at);
            Carry(e);
        }
        mBoundaryRefinement += static_cast<std::int64_t>(added);
        AssignIds();
        std::vector<char> check(nf, 0);
        for (const auto& [e, r_pieces] : split)
            for (const std::size_t u : mEdges[e].mUses)
                check[mUses[u].mFace] = 1;
        Separate(check);
        MeshFaces(true, false);
    }
    // The rounds stopped: a face that asked for splits none made (or
    // after the last round) is meshed again, smoothed.
    MeshFaces(false, true);
}

}  // namespace meshioplusplus::detail::mcad_detail
