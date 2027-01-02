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
// octree_mesh, tetrahedral output: the graded BCC lattice of the balanced
// octree, stuffed (or cleaved, one winding-number level at a time) to the
// skin. Anonymous-namespace helpers are prefixed `octmt_` (the amalgamation
// concatenates every translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/flat_rows.hpp"
#include "../detail/hausdorff_samples.hpp"
#include "../detail/tet_facets.hpp"
#include "../detail/bcc_octree_tets.hpp"
#include "../detail/buried_shells.hpp"
#include "../detail/feature_snap.hpp"
#include "../detail/isosurface_stuffing.hpp"
#include "../detail/lost_detail.hpp"
#include "../detail/mesh_from_soup.hpp"
#include "../detail/surface_distance_internal.hpp"
#include "../detail/tet_checks.hpp"
#include "octree_mesh_internal.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus::detail {

namespace {

NDArray octmt_ids(const std::vector<std::int64_t>& rIds, std::size_t Stride) {
    NDArray a = Stride == 1 ? NDArray::Uninit(DType::Int64, {rIds.size()})
                            : NDArray::Uninit(DType::Int64, {rIds.size() / Stride, Stride});
    std::copy(rIds.begin(), rIds.end(), a.As<std::int64_t>());
    return a;
}

}  // namespace

void octree_mesh_stuffed_lattice(OctreeMeshSetup& rS, const OctreeMeshOptions& rO,
                                 OctreeMeshResult& rR, OctreeMeshTets& rOut) {
    const LinearOctree& tree = rS.mOctree.mTree;
    octree_mesh_report_tree(tree, rR);
    BccLattice lattice = bcc_octree_lattice(tree, rO.mMaxTets);
    const double half_fine = 0.5 * rS.mFrame.Fine();
    StuffMesh mesh;
    const std::size_t nv = lattice.mKey.size();
    mesh.mPoints.resize(nv);
    mesh.mCentre.resize(nv);
    mesh.mPinned.assign(nv, 0);
    for (std::size_t p = 0; p < nv; ++p) {
        for (std::size_t k = 0; k < 3; ++k)
            mesh.mPoints[p][k] =
                rS.mFrame.mOrigin[k] + static_cast<double>(lattice.mIjk2[p][k]) * half_fine;
        mesh.mCentre[p] = lattice.mType[p] == BccVertexType::Centre;
        // The forest's boundary stays where it is: a warp would move it off
        // its box.
        for (std::size_t k = 0; k < 3; ++k)
            if (lattice.mIjk2[p][k] == 0 || lattice.mIjk2[p][k] == 2 * tree.Extent(k))
                mesh.mPinned[p] = 1;
    }
    // Release key and integer-coordinate tables once points are built (roadmap 5.48.2).
    std::vector<std::uint64_t>().swap(lattice.mKey);
    std::vector<std::array<std::int64_t, 3>>().swap(lattice.mIjk2);
    mesh.mTets = std::move(lattice.mTets);
    mesh.mMaterial.assign(mesh.mTets.size(), 0);
    mesh.mParent.resize(mesh.mTets.size());
    for (std::size_t t = 0; t < mesh.mTets.size(); ++t)
        mesh.mParent[t] = static_cast<std::int64_t>(t);
    mesh.mCut.assign(mesh.mTets.size(), 0);

    // The winding number at every lattice vertex; a vertex on the skin is 0.
    std::vector<double> w = octree_mesh_winding(rS, mesh.mPoints, rO, rR);
    std::vector<std::uint8_t> on_skin(nv, 0);
    {
        std::vector<std::size_t> near;
        for (std::size_t p = 0; p < nv; ++p)
            if (std::abs(w[p] - std::round(w[p])) > 0.25)
                near.push_back(p);
        std::vector<Vec3> pts(near.size());
        for (std::size_t k = 0; k < near.size(); ++k)
            pts[k] = mesh.mPoints[near[k]];
        const double on_skin2 = rS.mOnSkin * rS.mOnSkin;
        std::vector<double> limits(near.size(), on_skin2);
        std::vector<ClosestPointHit> hits(near.size());
        query_closest_points_within(rS.mQuery, pts.data(), limits.data(), near.size(), hits.data());
        for (std::size_t k = 0; k < near.size(); ++k)
            on_skin[near[k]] = hits[k].mFound && hits[k].mDistance <= rS.mOnSkin;
    }
    // The levels to stuff: the threshold, and with cleaving every level above
    // it some vertex reaches (nested shells).
    std::int32_t levels = 1;
    if (rO.mConformity == OctreeMeshConformity::Cleaving) {
        double wmax = 0.0;
        for (double v : w)
            wmax = std::max(wmax, v);
        levels = std::max<std::int32_t>(
            1, static_cast<std::int32_t>(std::floor(wmax - rO.mWindingThreshold)) + 1);
        levels = std::min<std::int32_t>(levels, 16);
    }
    const double step = 1e-12 * rS.mDiagonal;
    std::vector<std::uint8_t> on_interface(nv, 0);
    for (std::int32_t level = 0; level < levels; ++level) {
        const double thr = rO.mWindingThreshold + static_cast<double>(level);
        std::vector<std::int8_t> sign(mesh.mPoints.size(), 1);
        for (std::size_t p = 0; p < nv; ++p) {
            if (on_interface[p])
                continue;  // on an earlier interface: below this one
            sign[p] = static_cast<std::int8_t>(
                (on_skin[p] && std::abs(w[p] - thr) < 0.25) ? 0 : (w[p] > thr ? -1 : 1));
            if (sign[p] == 0) {
                mesh.mPinned[p] = 1;
                on_interface[p] = 1;
            }
        }
        // The interface on an edge: the first skin crossing from the inside
        // end that takes the winding number below the threshold, else (a hole)
        // bisection on the winding number.
        const std::vector<double>* p_w = &w;
        StuffCut cut = [&, p_w, thr](std::int64_t A, std::int64_t B) {
            const Vec3& a = mesh.mPoints[static_cast<std::size_t>(A)];
            const Vec3& b = mesh.mPoints[static_cast<std::size_t>(B)];
            const Vec3 ab = vec3_sub(b, a);
            double wa = static_cast<std::size_t>(A) < p_w->size()
                            ? (*p_w)[static_cast<std::size_t>(A)]
                            : thr + 0.5;
            thread_local std::vector<TriSegmentHit> hits;
            tri_bvh_segment_hits_into(rS.mBvh, a, b, hits);
            for (const TriSegmentHit& h : hits) {
                wa -= h.mSide * rS.mWindingSign;
                if (wa <= thr)
                    return vec3_add(a, vec3_scale(ab, h.mT));
            }
            // Both ends on the skin and no crossing: the edge lies in the skin
            // (coplanar with its triangles, which the segment test skips), so
            // every point of it is on the interface. Take the middle, where
            // bisection would chase the noise of the winding number on the
            // plane with 40 evaluations of it (benchmarks: "Octree cut points on the skin").
            if (hits.empty()) {
                const double on_skin2 = rS.mOnSkin * rS.mOnSkin;
                ClosestPointHit h0, h1;
                if (query_closest_point_within(rS.mQuery, a, on_skin2, h0) &&
                    h0.mDistance <= rS.mOnSkin &&
                    query_closest_point_within(rS.mQuery, b, on_skin2, h1) &&
                    h1.mDistance <= rS.mOnSkin)
                    return vec3_add(a, vec3_scale(ab, 0.5));
            }
            double lo = 0.0, hi = 1.0;
            for (int it = 0; it < 40 && (hi - lo) * vec3_norm(ab) > step; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double wm =
                    rS.mWindingSign * fast_winding(rS.mBvh, vec3_add(a, vec3_scale(ab, mid)), 0.0);
                (wm > thr ? lo : hi) = mid;
            }
            return vec3_add(a, vec3_scale(ab, 0.5 * (lo + hi)));
        };
        StuffOptions so;
        so.mAlphaLong = rO.mAlphaLong;
        so.mAlphaShort = rO.mAlphaShort;
        so.mMaterial = level;
        so.mMinVolume = 1e-12 * std::pow(rS.mFrame.mMinSize, 3.0);
        const StuffReport rep = isosurface_stuff(mesh, sign, cut, so);
        rR.mNumCutPoints += rep.mNumCutPoints;
        rR.mNumWarped += rep.mNumWarped;
        rR.mNumWarpRefused += rep.mNumWarpRefused;
        if (rep.mNumDegenerate > 0)
            octree_mesh_warn(
                rR, std::string(kOctreeMeshPrefix) + std::to_string(rep.mNumDegenerate) +
                        " stuffed tetrahedra are flat at interface " + std::to_string(level));
        // Uniform grading promises the paper's bound, which does not speak of a
        // tetrahedron lying along the skin: one that misses it goes outside. With
        // both sides kept there is no side to move it to.
        if (rO.mSkinGrading == OctreeMeshSkinGrading::Uniform && levels == 1 && !rO.mKeepOutside) {
            std::vector<std::size_t> of;
            std::vector<std::array<std::int64_t, 4>> inside;
            for (std::size_t t = 0; t < mesh.mTets.size(); ++t)
                if (mesh.mMaterial[t] == 1) {
                    of.push_back(t);
                    inside.push_back(mesh.mTets[t]);
                }
            const std::vector<std::size_t> flat = stuff_flat_on_surface(mesh.mPoints, sign, inside);
            for (const std::size_t t : flat)
                mesh.mMaterial[of[t]] = 0;
            if (!flat.empty())
                log::debug("{}{} tetrahedra along the skin miss the angle bound and are left out",
                           kOctreeMeshPrefix, flat.size());
        }
        // Warped vertices and cut points now lie on this interface.
        on_interface.resize(mesh.mPoints.size(), 1);
        for (std::size_t p = 0; p < nv; ++p)
            if (sign[p] == 0)
                on_interface[p] = 1;
        w.resize(mesh.mPoints.size(), rO.mWindingThreshold + static_cast<double>(level));
        on_skin.resize(mesh.mPoints.size(), 1);
    }
    if (rR.mNumWarpRefused > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumWarpRefused) +
                                 " warps were refused to keep the tetrahedra positive");
    if (rO.mSkinGrading == OctreeMeshSkinGrading::Uniform && (levels > 1 || rO.mKeepOutside)) {
        const auto flat = stuff_repair_bound(
            mesh.mPoints, on_interface, mesh.mPinned, mesh.mTets,
            [&](const Vec3& rP, Vec3& rNearest) {
                ClosestPointHit hit;
                if (!query_closest_point_within(
                        rS.mQuery, rP, 0.25 * rS.mFrame.mMinSize * rS.mFrame.mMinSize, hit))
                    return false;
                rNearest = hit.mPoint;
                return true;
            });
        if (flat[0] > 0)
            log::debug("{}{} tetrahedra at the skin missed the angle bound, {} there still do",
                       kOctreeMeshPrefix, flat[0], flat[1]);
    }
    rOut.mPoints = std::move(mesh.mPoints);
    rOut.mTets = std::move(mesh.mTets);
    rOut.mMaterial = std::move(mesh.mMaterial);
    rOut.mCut = std::move(mesh.mCut);
    rOut.mLevel.resize(rOut.mTets.size());
    rOut.mShape.resize(rOut.mTets.size());
    for (std::size_t t = 0; t < rOut.mTets.size(); ++t) {
        const auto parent = static_cast<std::size_t>(mesh.mParent[t]);
        rOut.mLevel[t] = tree.mLevel[static_cast<std::size_t>(lattice.mLeaf[parent])];
        rOut.mShape[t] = rOut.mCut[t] ? 0 : lattice.mShape[parent];
    }
    rOut.mOnSkin = std::move(on_interface);
    rOut.mNumMaterials = levels + 1;
}

// The point at arc length @p At along the polyline through the skin points
// @p rChain (clamped to its ends).
Vec3 octree_mesh_along_chain(const std::vector<Vec3>& rSkin,
                             const std::vector<std::int64_t>& rChain, double At) {
    for (std::size_t s = 0; s + 1 < rChain.size(); ++s) {
        const Vec3& a = rSkin[static_cast<std::size_t>(rChain[s])];
        const Vec3& b = rSkin[static_cast<std::size_t>(rChain[s + 1])];
        const double l = vec3_norm(vec3_sub(b, a));
        if (At <= l || s + 2 == rChain.size())
            return l > 0.0 ? vec3_add(a, vec3_scale(vec3_sub(b, a), std::clamp(At / l, 0.0, 1.0)))
                           : a;
        At -= l;
    }
    return rSkin[static_cast<std::size_t>(rChain.front())];
}

// The feature graph without the chains shorter than a cell: on a scanned skin
// a short crease is noise the boundary cannot follow, and pinning it holds
// the hexahedra around it flat or inverted. A corner is kept when a kept chain
// ends at it. @p Uniform is the uniform grid's edge (0: graded, where the
// cell is the leaf's at the chain's midpoint). @p rDropped counts the chains
// dropped.
FeatureGraph octree_mesh_drop_short_chains(const OctreeMeshSetup& rS, const FeatureGraph& rGraph,
                                           double Uniform, std::int64_t& rDropped) {
    const std::vector<Vec3>& skin = rS.mSkin.mPoints;
    FeatureGraph out;
    rDropped = 0;
    std::vector<std::int64_t> ends;
    for (const auto& chain : rGraph.mChains) {
        double length = 0.0;
        for (std::size_t i = 0; i + 1 < chain.size(); ++i)
            length += vec3_norm(vec3_sub(skin[static_cast<std::size_t>(chain[i + 1])],
                                         skin[static_cast<std::size_t>(chain[i])]));
        const double cell =
            Uniform > 0.0
                ? Uniform
                : octree_mesh_local_size(rS, octree_mesh_along_chain(skin, chain, 0.5 * length));
        if (length < cell) {
            ++rDropped;
            continue;
        }
        out.mChains.push_back(chain);
        ends.push_back(chain.front());
        ends.push_back(chain.back());
    }
    std::sort(ends.begin(), ends.end());
    for (std::int64_t c : rGraph.mCorners)
        if (std::binary_search(ends.begin(), ends.end(), c))
            out.mCorners.push_back(c);
    return out;
}

std::int32_t octree_mesh_material(double W, double Threshold, std::int32_t Levels) {
    return std::clamp<std::int32_t>(static_cast<std::int32_t>(std::floor(W - Threshold)) + 1, 1,
                                    Levels);
}

Vec3 octree_mesh_beside(const OctreeMeshSetup& rS, std::size_t Triangle, double Inward) {
    BuriedShellsSpec spec;
    spec.mWindingSign = rS.mWindingSign;
    spec.mDiagonal = rS.mDiagonal;
    return soup_beside(rS.mSkin.mSoup, Triangle, Inward, spec);
}

std::vector<std::int32_t> octree_mesh_triangle_shells(const OctreeMeshSetup& rS,
                                                      const OctreeMeshOptions& rO,
                                                      std::int32_t Levels) {
    const TriangleSoup& soup = rS.mSkin.mSoup;
    const std::size_t nt = soup.NumTriangles();
    std::vector<Vec3> probe(nt);
    for (std::size_t t = 0; t < nt; ++t)
        probe[t] = octree_mesh_beside(rS, t, 1.0);
    const std::vector<double> w = fast_windings(rS.mBvh, probe, rO.mWindingBeta);
    std::vector<std::int32_t> shell(nt);
    for (std::size_t t = 0; t < nt; ++t)
        shell[t] = octree_mesh_material(rS.mWindingSign * w[t], rO.mWindingThreshold, Levels);
    return shell;
}

std::vector<std::int32_t> octree_mesh_point_shells(const OctreeMeshSetup& rS,
                                                   const std::vector<std::int32_t>& rTriShell) {
    std::vector<std::int32_t> shell(rS.mSkin.mPoints.size(), 0);
    for (std::size_t t = 0; t < rS.mSkin.mTris.size(); ++t)
        for (std::int64_t v : rS.mSkin.mTris[t])
            shell[static_cast<std::size_t>(v)] = rTriShell[t];
    return shell;
}

double octree_mesh_local_size(const OctreeMeshSetup& rS, const Vec3& rP) {
    const LinearOctree& tree = rS.mOctree.mTree;
    const double fine = rS.mFrame.Fine();
    std::int64_t x[3];
    for (std::size_t k = 0; k < 3; ++k)
        x[k] = std::clamp<std::int64_t>(
            static_cast<std::int64_t>(std::floor((rP[k] - rS.mFrame.mOrigin[k]) / fine)), 0,
            tree.Extent(k) - 1);
    const std::int64_t j = tree.Locate(x[0], x[1], x[2]);
    return j < 0 ? rS.mFrame.mMinSize
                 : static_cast<double>(tree.Span(static_cast<std::size_t>(j))) * fine;
}

void octree_mesh_snap_features(OctreeMeshSetup& rS, const OctreeMeshOptions& rO,
                               OctreeMeshResult& rR, OctreeMeshTets& rTets) {
    rTets.mFeature.assign(rTets.mPoints.size(), 0);
    if (!rO.mPreserveFeatures || rS.mFeatures.empty())
        return;
    // With cleaving, the features of each shell belong to the surface between two
    // materials: a corner of an inner shell must not take a vertex of the outer skin.
    const std::int32_t levels = std::max(1, rTets.mNumMaterials - 1);
    std::vector<std::int32_t> shell_of;
    // Per point, the least and the greatest material around it.
    std::vector<std::array<std::int32_t, 2>> around;
    // A shell the lattice did not reach bounds nothing: its features stay out too.
    if (rO.mConformity == OctreeMeshConformity::Cleaving)
        shell_of =
            octree_mesh_point_shells(rS, octree_mesh_triangle_shells(rS, rO, std::max(levels, 2)));
    if (levels > 1) {
        around.assign(rTets.mPoints.size(), {std::numeric_limits<std::int32_t>::max(), 0});
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t)
            for (const std::int64_t v : rTets.mTets[t]) {
                auto& r_around = around[static_cast<std::size_t>(v)];
                r_around[0] = std::min(r_around[0], rTets.mMaterial[t]);
                r_around[1] = std::max(r_around[1], rTets.mMaterial[t]);
            }
    }
    // The chains shorter than the local leaf are noise the lattice cannot follow (a scan's
    // creases); snapping them leaves slivers, so they are left out, as the hexahedral output
    // does (roadmap 7.9.4).
    std::int64_t short_chains = 0;
    FeatureSnapReport rep;
    std::vector<std::uint8_t> claimed(rTets.mPoints.size(), 0);
    std::vector<std::uint8_t> inside(rTets.mTets.size()), guarded(rTets.mTets.size());
    for (std::int32_t level = 1; level <= levels; ++level) {
        std::vector<std::array<std::int64_t, 2>> edges;
        for (const OctreeFeatureEdge& e : rS.mFeatures)
            if (shell_of.empty() || (shell_of[static_cast<std::size_t>(e.mA)] == level &&
                                     shell_of[static_cast<std::size_t>(e.mB)] == level))
                edges.push_back({e.mA, e.mB});
        std::int64_t dropped = 0;
        const FeatureGraph graph = octree_mesh_drop_short_chains(
            rS, feature_graph(rS.mSkin.mPoints, edges, rO.mCornerAngle), 0.0, dropped);
        short_chains += dropped;
        for (std::size_t t = 0; t < inside.size(); ++t) {
            inside[t] = rTets.mMaterial[t] >= level;
            // The tetrahedra the output keeps; the others are about to be dropped.
            guarded[t] = rTets.mMaterial[t] > 0 || rO.mKeepOutside;
        }
        // An interface's vertex that also lies on another surface stays there.
        std::vector<std::uint8_t> pinned = claimed;
        if (level > 1)
            for (std::size_t p = 0; p < pinned.size(); ++p)
                if (around[p][1] - around[p][0] > 1)
                    pinned[p] = 1;
        const std::vector<std::uint8_t> before = pinned;
        const FeatureSnapReport one = feature_snap(
            rTets.mPoints, rTets.mTets, inside, guarded, graph, rS.mSkin.mPoints,
            [&](const Vec3& rP) { return octree_mesh_local_size(rS, rP); },
            1e-12 * std::pow(rS.mFrame.mMinSize, 3.0), pinned, rTets.mFeature);
        for (std::size_t p = 0; p < pinned.size(); ++p)
            if (pinned[p] && !before[p])
                claimed[p] = 1;
        rep.mNumCorners += one.mNumCorners;
        rep.mNumCornersSnapped += one.mNumCornersSnapped;
        rep.mNumChains += one.mNumChains;
        rep.mNumChainsMissed += one.mNumChainsMissed;
        rep.mNumMoved += one.mNumMoved;
        // Only the outer boundary's gaps are filled.
        if (level == 1)
            rep.mGaps = one.mGaps;
    }
    rR.mNumCorners = rep.mNumCorners;
    rR.mNumCornersSnapped = rep.mNumCornersSnapped;
    rR.mNumFeatureChains = rep.mNumChains + short_chains;
    rR.mNumFeatureChainsMissed = rep.mNumChainsMissed + short_chains;
    rR.mNumFeatureMoves = rep.mNumMoved;
    rTets.mChainGaps = rep.mGaps;
    for (std::size_t p = 0; p < claimed.size(); ++p)
        if (claimed[p])
            rTets.mOnSkin[p] = 1;
    if (rep.mNumCornersSnapped < rep.mNumCorners)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) +
                                 std::to_string(rep.mNumCorners - rep.mNumCornersSnapped) + " of " +
                                 std::to_string(rep.mNumCorners) +
                                 " feature corners not recovered");
    if (rep.mNumChainsMissed > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rep.mNumChainsMissed) +
                                 " of " + std::to_string(rR.mNumFeatureChains) +
                                 " feature chains not recovered");
    if (short_chains > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(short_chains) +
                                 " of " + std::to_string(rR.mNumFeatureChains) +
                                 " feature chains are shorter than a cell and were not "
                                 "snapped, nor the corners only they end at");
}

std::int64_t octree_mesh_release_features(OctreeMeshSetup& rS, const OctreeMeshOptions& rO,
                                          OctreeMeshResult& rR, OctreeMeshTets& rTets) {
    // The slivers' bound of the comparison notebooks; a higher one released the
    // nodes of real creases too (the bunny's distance to its skin grew by a fifth
    // at 20 degrees, and not at 15).
    constexpr double kReleaseBelowDeg = 15.0;
    // A release frees the nodes beside the worst cells; the next optimisation
    // can leave a neighbour under the bound in turn, so a second round (a third
    // moved the bunny's boundary a tenth further from its skin).
    constexpr int kReleaseRounds = 2;
    // `OctreeMeshTets::mFeature`: 1 a corner, 2 a chain node.
    constexpr std::uint8_t kFeatureCorner = 1;
    if (rTets.mFeature.empty())
        return 0;
    // Internal test hook: "0" switches the release off, so a test can compare.
    if (const char* p_off = std::getenv("MESHIOPLUSPLUS_OCTREE_MESH_RELEASE");
        p_off != nullptr && std::string(p_off) == "0")
        return 0;
    std::int64_t released = 0;
    for (int round = 0; round < kReleaseRounds; ++round) {
        std::int64_t now = 0;
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
            if (rTets.mMaterial[t] <= 0 && !rO.mKeepOutside)
                continue;
            const auto& q = rTets.mTets[t];
            const auto a = tet_dihedral_angles(rTets.mPoints[static_cast<std::size_t>(q[0])],
                                               rTets.mPoints[static_cast<std::size_t>(q[1])],
                                               rTets.mPoints[static_cast<std::size_t>(q[2])],
                                               rTets.mPoints[static_cast<std::size_t>(q[3])]);
            if (!(a[0] < kReleaseBelowDeg))
                continue;
            for (const std::int64_t v : q) {
                const auto i = static_cast<std::size_t>(v);
                // Corners only: a chain node released slides off a real edge
                // and rounds it (a skew box's distance to its skin tripled),
                // where a corner snapped onto a scan's noise is what pins the
                // flat cells beside it.
                if (i < rTets.mFeature.size() && rTets.mFeature[i] == kFeatureCorner) {
                    rTets.mFeature[i] = 0;
                    ++now;
                }
            }
        }
        if (now == 0)
            break;
        released += now;
        octree_mesh_optimize(rS, rO, rR, rTets);
    }
    if (released > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(released) +
                                 " feature corners beside tetrahedra under " +
                                 std::to_string(static_cast<int>(kReleaseBelowDeg)) +
                                 " degrees were released to optimise them");
    return released;
}

void octree_mesh_fill_chain_gaps(OctreeMeshSetup& rS, const OctreeMeshOptions& rO,
                                 OctreeMeshResult& rR, OctreeMeshTets& rTets) {
    // The pocket of a notch holds outside tetrahedra, which would overlap the
    // filling if they were kept.
    if (rTets.mChainGaps.empty() || rO.mKeepOutside)
        return;
    using Index = std::int64_t;
    // The boundary triangles of the inside: the owner tetrahedron and the
    // point opposite the face.
    struct BoundaryTriangle {
        std::array<Index, 3> mNodes;
        std::size_t mTet;
        Index mOpposite;
    };
    std::vector<BoundaryTriangle> triangles;
    std::unordered_map<Index, std::vector<std::size_t>> incident;
    const std::size_t num_tets = rTets.mTets.size();
    {
        const std::vector<Index> mates = tet_facet_mates(rTets.mTets, rTets.mPoints.size());
        for (std::size_t s = 0; s < mates.size(); ++s) {
            const std::size_t t = s / 4;
            if (rTets.mMaterial[t] > 0 &&
                (mates[s] < 0 || rTets.mMaterial[static_cast<std::size_t>(mates[s]) / 4] <= 0))
                triangles.push_back({tet_facet_key(rTets.mTets, s), t, rTets.mTets[t][s % 4]});
        }
        std::sort(triangles.begin(), triangles.end(),
                  [](const BoundaryTriangle& rA, const BoundaryTriangle& rB) {
                      return rA.mNodes < rB.mNodes;
                  });
        for (std::size_t i = 0; i < triangles.size(); ++i)
            for (const Index v : triangles[i].mNodes)
                incident[v].push_back(i);
    }
    // The tetrahedra around each node, for the facets a filling touches: the
    // ones there at the start, then those added since (few, all listed).
    FlatRows<Index> around;
    around.Build(rTets.mPoints.size(), [&](auto&& rPut) {
        for (std::size_t t = 0; t < num_tets; ++t)
            if (rTets.mMaterial[t] > 0)
                for (const Index v : rTets.mTets[t])
                    rPut(static_cast<std::size_t>(v), static_cast<Index>(t));
    });
    // Updates the boundary after tetrahedra `First` on were added: only their
    // own facets can have changed. A node's triangles stay in the order of their
    // sorted nodes, as one pass over the whole boundary would list them.
    const auto update_boundary = [&](const std::size_t First) {
        for (std::size_t s = 4 * First; s < 4 * rTets.mTets.size(); ++s) {
            const std::array<Index, 3> key = tet_facet_key(rTets.mTets, s);
            int uses = 0;
            const auto count = [&](const std::size_t T) {
                const auto& tet = rTets.mTets[T];
                uses += std::all_of(key.begin(), key.end(), [&](const Index V) {
                    return std::find(tet.begin(), tet.end(), V) != tet.end();
                });
            };
            for (const Index t : around[static_cast<std::size_t>(key[0])])
                count(static_cast<std::size_t>(t));
            for (std::size_t t = num_tets; t < rTets.mTets.size(); ++t)
                count(t);
            const auto before = [&](const std::size_t I, const std::array<Index, 3>& rKey) {
                return triangles[I].mNodes < rKey;
            };
            const std::vector<std::size_t>& of_first = incident[key[0]];
            const auto at = std::lower_bound(of_first.begin(), of_first.end(), key, before);
            const bool listed = at != of_first.end() && triangles[*at].mNodes == key;
            if (listed == (uses == 1))
                continue;
            const std::size_t id = listed ? *at : triangles.size();
            if (!listed)
                triangles.push_back({key, s / 4, rTets.mTets[s / 4][s % 4]});
            for (const Index v : key) {
                std::vector<std::size_t>& r_list = incident[v];
                const auto where = std::lower_bound(r_list.begin(), r_list.end(), key, before);
                if (listed)
                    r_list.erase(where);
                else
                    r_list.insert(where, id);
            }
        }
    };
    const double volume_floor = 1e-12 * std::pow(rS.mFrame.mMinSize, 3.0);
    const auto point = [&](const Index I) -> const Vec3& {
        return rTets.mPoints[static_cast<std::size_t>(I)];
    };
    const auto volume = [&](const Index A, const Index B, const Index C, const Index D) {
        return vec3_dot(vec3_cross(vec3_sub(point(B), point(A)), vec3_sub(point(C), point(A))),
                        vec3_sub(point(D), point(A))) /
               6.0;
    };
    const auto is_chain = [&](const Index I) {
        return static_cast<std::size_t>(I) < rTets.mFeature.size() &&
               rTets.mFeature[static_cast<std::size_t>(I)] != 0;
    };
    // The tetrahedra filling the pyramid over the path from the apex, or none
    // when the fan does not make a valid pocket.
    const auto fill = [&](const Index C, const std::vector<Index>& rPath,
                          const std::vector<std::size_t>& rFan) {
        std::vector<std::array<Index, 4>> tets;
        const std::size_t k = rPath.size() - 1;
        const Index a = rPath.front();
        const Index b = rPath.back();
        // The polygon is planar: its points lie on the plane through the chain
        // line and the point furthest from it.
        const Vec3 line = vec3_sub(point(b), point(a));
        Vec3 normal{0.0, 0.0, 0.0};
        for (const Index p : rPath) {
            const Vec3 n = vec3_cross(line, vec3_sub(point(p), point(a)));
            if (vec3_norm(n) > vec3_norm(normal))
                normal = n;
        }
        const double normal_norm = vec3_norm(normal);
        const double tolerance = 1e-6 * octree_mesh_local_size(rS, point(a));
        if (normal_norm <= 0.0)
            return tets;
        for (const Index p : rPath)
            if (std::abs(vec3_dot(normal, vec3_sub(point(p), point(a)))) / normal_norm > tolerance)
                return tets;
        // One material over the patch.
        for (const std::size_t tri : rFan)
            if (rTets.mMaterial[triangles[tri].mTet] !=
                rTets.mMaterial[triangles[rFan.front()].mTet])
                return tets;
        // Fan of the cap from the chain node a: all tetrahedra on one side,
        // none flat.
        double sign = 0.0;
        for (std::size_t i = 1; i < k; ++i) {
            const double v = volume(C, a, rPath[i], rPath[i + 1]);
            if (std::abs(v) <= volume_floor || (sign != 0.0 && v * sign < 0.0))
                return std::vector<std::array<Index, 4>>{};
            sign = v;
            tets.push_back(v > 0.0 ? std::array<Index, 4>{C, a, rPath[i], rPath[i + 1]}
                                   : std::array<Index, 4>{C, a, rPath[i + 1], rPath[i]});
        }
        // Each patch triangle must border a new tetrahedron on the opposite
        // side from its owner.
        for (std::size_t j = 0; j < k; ++j) {
            const std::size_t i = std::min(std::max<std::size_t>(j, 1), k - 1);
            Index off = -1;
            for (const Index v : {a, rPath[i], rPath[i + 1]})
                if (v != rPath[j] && v != rPath[j + 1])
                    off = v;
            const double owner = volume(C, rPath[j], rPath[j + 1], triangles[rFan[j]].mOpposite);
            const double added = volume(C, rPath[j], rPath[j + 1], off);
            if (owner * added >= 0.0)
                return std::vector<std::array<Index, 4>>{};
        }
        return tets;
    };
    for (const auto& gap : rTets.mChainGaps) {
        const Index a = gap[0];
        const Index b = gap[1];
        // Nodes joined to a node by a boundary edge.
        const auto neighbours = [&](const Index I) {
            std::vector<Index> result;
            const auto it = incident.find(I);
            if (it != incident.end())
                for (const std::size_t tri : it->second)
                    for (const Index v : triangles[tri].mNodes)
                        if (v != I)
                            result.push_back(v);
            std::sort(result.begin(), result.end());
            result.erase(std::unique(result.begin(), result.end()), result.end());
            return result;
        };
        const std::vector<Index> near_a = neighbours(a);
        const std::vector<Index> near_b = neighbours(b);
        // A gap closed by an earlier fill has a boundary edge now.
        bool filled = std::binary_search(near_a.begin(), near_a.end(), b);
        std::vector<Index> apexes;
        std::set_intersection(near_a.begin(), near_a.end(), near_b.begin(), near_b.end(),
                              std::back_inserter(apexes));
        for (std::size_t n = 0; n < apexes.size() && !filled; ++n) {
            const Index c = apexes[n];
            // The link of the apex: per node, the nodes beside it on the fan,
            // with the triangle of each step.
            std::unordered_map<Index, std::vector<std::pair<Index, std::size_t>>> link;
            for (const std::size_t tri : incident[c]) {
                std::array<Index, 2> others{};
                std::size_t m = 0;
                for (const Index v : triangles[tri].mNodes)
                    if (v != c)
                        others[m++] = v;
                link[others[0]].emplace_back(others[1], tri);
                link[others[1]].emplace_back(others[0], tri);
            }
            // The two arcs of the fan from a to b, the shorter first.
            std::vector<std::pair<std::vector<Index>, std::vector<std::size_t>>> arcs;
            const auto la = link.find(a);
            if (la == link.end() || la->second.size() != 2)
                continue;
            for (const auto& [first, first_tri] : la->second) {
                std::vector<Index> path{a};
                std::vector<std::size_t> fan;
                Index previous = a;
                Index current = first;
                std::size_t tri = first_tri;
                bool closed = false;
                for (std::size_t step = 0; step < 64; ++step) {
                    path.push_back(current);
                    fan.push_back(tri);
                    if (current == b) {
                        closed = true;
                        break;
                    }
                    const auto lc = link.find(current);
                    if (current == a || is_chain(current) || lc == link.end() ||
                        lc->second.size() != 2)
                        break;
                    const auto& next =
                        lc->second[0].first == previous ? lc->second[1] : lc->second[0];
                    previous = current;
                    current = next.first;
                    tri = next.second;
                }
                if (closed)
                    arcs.emplace_back(path, fan);
            }
            std::sort(arcs.begin(), arcs.end(), [](const auto& rA, const auto& rB) {
                return rA.first.size() < rB.first.size();
            });
            for (const auto& [path, fan] : arcs) {
                std::vector<std::array<Index, 4>> tets = fill(c, path, fan);
                if (tets.empty()) {
                    // The fan from the other chain node may avoid a flat tetrahedron.
                    const std::vector<Index> reversed(path.rbegin(), path.rend());
                    const std::vector<std::size_t> reversed_fan(fan.rbegin(), fan.rend());
                    tets = fill(c, reversed, reversed_fan);
                }
                if (tets.empty())
                    continue;
                const std::size_t owner = triangles[fan.front()].mTet;
                const std::size_t first_new = rTets.mTets.size();
                for (const auto& tet : tets) {
                    rTets.mTets.push_back(tet);
                    rTets.mMaterial.push_back(rTets.mMaterial[owner]);
                    rTets.mCut.push_back(1);
                    rTets.mLevel.push_back(rTets.mLevel[owner]);
                    rTets.mShape.push_back(0);
                }
                filled = true;
                update_boundary(first_new);
                break;
            }
        }
        if (filled)
            ++rR.mNumGapsFilled;
        else
            ++rR.mNumGapsSkipped;
    }
    if (rR.mNumGapsSkipped > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumGapsSkipped) +
                                 " gaps along feature chains not filled");
}

std::pair<double, double> octree_mesh_volume_and_tolerance(const std::vector<Vec3>& rPoints,
                                                           const std::array<std::int64_t, 4>& rTet,
                                                           const double ZeroVolumeFactor) {
    return tet_volume_and_tolerance(rPoints, rTet, ZeroVolumeFactor);
}

void octree_mesh_fix_volumes(OctreeMeshSetup& /*rS*/, const OctreeMeshOptions& rO,
                             OctreeMeshResult& rR, OctreeMeshTets& rTets) {
    using Index = std::int64_t;
    constexpr int kMaxCollapsePasses = 10;
    // Rank from which a node is a feature corner or chain node, which a collapse never moves.
    constexpr int kFeatureRank = 4;
    const auto point = [&](const Index I) -> const Vec3& {
        return rTets.mPoints[static_cast<std::size_t>(I)];
    };
    const auto volume_and_tolerance = [&](const std::array<Index, 4>& rT) {
        return octree_mesh_volume_and_tolerance(rTets.mPoints, rT, rO.mZeroVolumeFactor);
    };
    // Higher is preferred as the node a collapse keeps.
    const auto rank = [&](const Index I) {
        const std::size_t i = static_cast<std::size_t>(I);
        const int feature = i < rTets.mFeature.size() ? rTets.mFeature[i] : 0;
        const int on_skin = i < rTets.mOnSkin.size() ? rTets.mOnSkin[i] : 0;
        return (feature == 1 ? 3 : (feature == 2 ? 2 : 0)) * 2 + on_skin;
    };
    const auto considered = [&](const std::size_t T) {
        return rTets.mMaterial[T] > 0 || rO.mKeepOutside;
    };

    // Node-to-tetrahedron incidence in compressed form, rebuilt when needed: the tetrahedra of
    // node i are star[start[i]..start[i + 1]).
    std::vector<std::size_t> start;
    std::vector<std::size_t> star;
    const auto build_star = [&]() {
        start.assign(rTets.mPoints.size() + 1, 0);
        for (const auto& tet : rTets.mTets)
            for (const Index v : tet)
                ++start[static_cast<std::size_t>(v) + 1];
        for (std::size_t i = 0; i < rTets.mPoints.size(); ++i)
            start[i + 1] += start[i];
        star.resize(start.back());
        std::vector<std::size_t> fill(start.begin(), start.end() - 1);
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t)
            for (const Index v : rTets.mTets[t])
                star[fill[static_cast<std::size_t>(v)]++] = t;
    };
    // Whether some examined tetrahedron has a volume that @p rIsBad (given the volume and its
    // tolerance) accepts. A mesh with none skips the repair that follows, and the incidence
    // tables and face maps it would have built for nothing.
    const auto any_tet = [&](const auto& rIsBad) {
        const int found = parallel_reduce(
            rTets.mTets.size(), std::size_t{256}, 0,
            [&](std::size_t begin, std::size_t end) {
                for (std::size_t t = begin; t < end; ++t) {
                    if (!considered(t))
                        continue;
                    const auto [volume, tolerance] = volume_and_tolerance(rTets.mTets[t]);
                    if (rIsBad(volume, tolerance))
                        return 1;
                }
                return 0;
            },
            [](int a, int b) { return a | b; });
        return found != 0;
    };
    // The conditions the passes below select a tetrahedron by.
    const auto is_zero = [](const double Volume, const double Tolerance) {
        return !(std::abs(Volume) > Tolerance);
    };
    const auto is_flat = [](const double Volume, const double Tolerance) {
        return !(Volume > Tolerance);
    };
    const auto is_inverted = [](const double Volume, const double) { return !(Volume >= 0.0); };

    std::vector<Index> around_edge;  // scratch
    std::vector<Index> merge(rTets.mPoints.size());
    std::vector<std::uint8_t> touched(rTets.mPoints.size());
    for (int pass = 0; pass < kMaxCollapsePasses; ++pass) {
        if (!any_tet(is_zero))
            break;
        std::fill(touched.begin(), touched.end(), std::uint8_t{0});
        bool any = false;
        for (std::size_t i = 0; i < merge.size(); ++i)
            merge[i] = static_cast<Index>(i);
        build_star();
        // The collapse of node A onto node B is valid when no tetrahedron around A, other than
        // those that contain B, ends up inverted or degenerate.
        const auto valid = [&](const Index A, const Index B) {
            // A skin node only moves along a skin edge, otherwise the collapse pinches the skin:
            // AB is a skin edge when a face ABC belongs to a single tetrahedron.
            if (rTets.mOnSkin[static_cast<std::size_t>(A)]) {
                around_edge.clear();
                for (std::size_t k = start[static_cast<std::size_t>(A)];
                     k < start[static_cast<std::size_t>(A) + 1]; ++k) {
                    const auto& tet = rTets.mTets[star[k]];
                    if (tet[0] == B || tet[1] == B || tet[2] == B || tet[3] == B)
                        for (const Index v : tet)
                            if (v != A && v != B)
                                around_edge.push_back(v);
                }
                std::sort(around_edge.begin(), around_edge.end());
                bool skin_edge = false;
                for (std::size_t i = 0, j = 0; i < around_edge.size() && !skin_edge; i = j) {
                    while (j < around_edge.size() && around_edge[j] == around_edge[i])
                        ++j;
                    skin_edge = j - i == 1;
                }
                if (!skin_edge)
                    return false;
            }
            for (std::size_t k = start[static_cast<std::size_t>(A)];
                 k < start[static_cast<std::size_t>(A) + 1]; ++k) {
                const auto& tet = rTets.mTets[star[k]];
                if (!considered(star[k]) || tet[0] == B || tet[1] == B || tet[2] == B ||
                    tet[3] == B)
                    continue;
                auto moved = tet;
                for (Index& v : moved)
                    v = v == A ? B : v;
                const auto [volume_before, tolerance_before] = volume_and_tolerance(tet);
                const auto [volume_after, tolerance_after] = volume_and_tolerance(moved);
                // A tetrahedron that was already bad only has to not get worse.
                if (volume_after <= tolerance_after && volume_after < volume_before)
                    return false;
            }
            return true;
        };
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
            const auto& tet = rTets.mTets[t];
            if (!considered(t) || touched[static_cast<std::size_t>(tet[0])] ||
                touched[static_cast<std::size_t>(tet[1])] ||
                touched[static_cast<std::size_t>(tet[2])] ||
                touched[static_cast<std::size_t>(tet[3])])
                continue;
            const auto [volume, tolerance] = volume_and_tolerance(tet);
            if (std::abs(volume) > tolerance)
                continue;
            // The edges as (length, A, B), with A the node that moves onto B: A never outranks
            // B and is never a feature corner or chain node.
            std::array<std::tuple<double, Index, Index>, 12> edges{};
            std::size_t n_edges = 0;
            for (int i = 0; i < 4; ++i)
                for (int j = i + 1; j < 4; ++j) {
                    const double length =
                        vec3_norm(vec3_sub(point(tet[static_cast<std::size_t>(j)]),
                                           point(tet[static_cast<std::size_t>(i)])));
                    if (rank(tet[static_cast<std::size_t>(i)]) < kFeatureRank &&
                        rank(tet[static_cast<std::size_t>(i)]) <=
                            rank(tet[static_cast<std::size_t>(j)]))
                        edges[n_edges++] = {length, tet[static_cast<std::size_t>(i)],
                                            tet[static_cast<std::size_t>(j)]};
                    if (rank(tet[static_cast<std::size_t>(j)]) < kFeatureRank &&
                        rank(tet[static_cast<std::size_t>(j)]) <=
                            rank(tet[static_cast<std::size_t>(i)]))
                        edges[n_edges++] = {length, tet[static_cast<std::size_t>(j)],
                                            tet[static_cast<std::size_t>(i)]};
                }
            std::sort(edges.begin(), edges.begin() + static_cast<std::ptrdiff_t>(n_edges));
            for (std::size_t ei = 0; ei < n_edges; ++ei) {
                const auto& [length, a, b] = edges[ei];
                if (!valid(a, b))
                    continue;
                // The nodes of every tetrahedron around A and B are frozen for this pass, as
                // their volumes were checked as they are.
                for (const Index n : {a, b})
                    for (std::size_t k = start[static_cast<std::size_t>(n)];
                         k < start[static_cast<std::size_t>(n) + 1]; ++k)
                        for (const Index v : rTets.mTets[star[k]])
                            touched[static_cast<std::size_t>(v)] = 1;
                merge[static_cast<std::size_t>(a)] = b;
                any = true;
                break;
            }
        }
        if (!any)
            break;
        // Remap every tetrahedron and drop those with a repeated node.
        std::size_t out = 0;
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
            std::array<Index, 4> tet{};
            for (int k = 0; k < 4; ++k)
                tet[static_cast<std::size_t>(k)] =
                    merge[static_cast<std::size_t>(rTets.mTets[t][static_cast<std::size_t>(k)])];
            if (tet[0] == tet[1] || tet[0] == tet[2] || tet[0] == tet[3] || tet[1] == tet[2] ||
                tet[1] == tet[3] || tet[2] == tet[3]) {
                ++rR.mNumCollapsed;
                continue;
            }
            rTets.mTets[out] = tet;
            rTets.mMaterial[out] = rTets.mMaterial[t];
            rTets.mCut[out] = rTets.mCut[t];
            rTets.mLevel[out] = rTets.mLevel[t];
            rTets.mShape[out] = rTets.mShape[t];
            ++out;
        }
        rTets.mTets.resize(out);
        rTets.mMaterial.resize(out);
        rTets.mCut.resize(out);
        rTets.mLevel.resize(out);
        rTets.mShape.resize(out);
    }

    // A cap is a flat tetrahedron (degenerate or slightly inverted) whose apex A lies over the
    // inside of the opposite face BCD. Swapping two of its nodes would turn it into a positive
    // tetrahedron outside the domain, so it is repaired instead: dropped when BCD is on the skin
    // or an interface, or else its neighbour across BCD is split at A.
    const auto compact = [&](const std::vector<std::uint8_t>& rDead) {
        std::size_t out = 0;
        for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
            if (rDead[t])
                continue;
            rTets.mTets[out] = rTets.mTets[t];
            rTets.mMaterial[out] = rTets.mMaterial[t];
            rTets.mCut[out] = rTets.mCut[t];
            rTets.mLevel[out] = rTets.mLevel[t];
            rTets.mShape[out] = rTets.mShape[t];
            ++out;
        }
        rTets.mTets.resize(out);
        rTets.mMaterial.resize(out);
        rTets.mCut.resize(out);
        rTets.mLevel.resize(out);
        rTets.mShape.resize(out);
    };
    constexpr int kMaxCapPasses = 3;
    for (int pass = 0; pass < kMaxCapPasses; ++pass) {
        if (!any_tet(is_flat))
            break;
        build_star();
        std::vector<std::uint8_t> dead(rTets.mTets.size(), 0);
        const std::size_t num_tets = rTets.mTets.size();
        std::size_t num_repaired = 0;
        for (std::size_t t = 0; t < num_tets; ++t) {
            if (dead[t] || !considered(t))
                continue;
            const auto [volume, tolerance] = volume_and_tolerance(rTets.mTets[t]);
            if (volume > tolerance)
                continue;
            const auto tet = rTets.mTets[t];
            for (int i = 0; i < 4; ++i) {
                const Index apex = tet[static_cast<std::size_t>(i)];
                std::array<Index, 3> key{tet[static_cast<std::size_t>((i + 1) % 4)],
                                         tet[static_cast<std::size_t>((i + 2) % 4)],
                                         tet[static_cast<std::size_t>((i + 3) % 4)]};
                const Vec3& b = point(key[0]);
                const Vec3 edge_c = vec3_sub(point(key[1]), b);
                const Vec3 edge_d = vec3_sub(point(key[2]), b);
                const Vec3 normal = vec3_cross(edge_c, edge_d);
                const double area_2 = vec3_dot(normal, normal);
                if (area_2 <= 0.0)
                    continue;
                // Only flat tetrahedra: the height of the apex over the face is small against
                // the face size, otherwise it is a fold, not a cap.
                const Vec3 to_apex = vec3_sub(point(apex), b);
                const double height = vec3_dot(normal, to_apex);
                if (height * height > rO.mCapFlatness * 0.5 * area_2 * std::sqrt(area_2))
                    continue;
                // Barycentric coordinates of the projection of the apex on the face.
                const double lambda_c = vec3_dot(vec3_cross(to_apex, edge_d), normal) / area_2;
                const double lambda_d = vec3_dot(vec3_cross(edge_c, to_apex), normal) / area_2;
                if (lambda_c <= 0.0 || lambda_d <= 0.0 || lambda_c + lambda_d >= 1.0)
                    continue;
                std::sort(key.begin(), key.end());
                // The last other tetrahedron on the face, of those the pass began with.
                std::size_t neighbour = t;
                for (std::size_t k = start[static_cast<std::size_t>(key[0])];
                     k < start[static_cast<std::size_t>(key[0]) + 1]; ++k) {
                    const auto& other = rTets.mTets[star[k]];
                    if (star[k] != t &&
                        std::find(other.begin(), other.end(), key[1]) != other.end() &&
                        std::find(other.begin(), other.end(), key[2]) != other.end())
                        neighbour = star[k];
                }
                if (neighbour == t || rTets.mMaterial[neighbour] != rTets.mMaterial[t]) {
                    // Skin or interface face.
                    dead[t] = 1;
                    rTets.mOnSkin[static_cast<std::size_t>(apex)] = 1;
                    ++rR.mNumCapsRemoved;
                    ++num_repaired;
                    break;
                }
                if (dead[neighbour])
                    continue;
                // Replacing each node of the shared face by the apex splits the neighbour in
                // three, with the orientation kept.
                std::array<std::array<Index, 4>, 3> children{};
                bool positive = true;
                int child = 0;
                for (const Index face_node : key) {
                    children[static_cast<std::size_t>(child)] = rTets.mTets[neighbour];
                    for (Index& v : children[static_cast<std::size_t>(child)])
                        v = v == face_node ? apex : v;
                    positive =
                        positive &&
                        volume_and_tolerance(children[static_cast<std::size_t>(child)]).first > 0.0;
                    ++child;
                }
                if (!positive)
                    continue;
                dead[t] = 1;
                dead[neighbour] = 1;
                for (const auto& r_child : children) {
                    rTets.mTets.push_back(r_child);
                    rTets.mMaterial.push_back(rTets.mMaterial[neighbour]);
                    rTets.mCut.push_back(1);
                    rTets.mLevel.push_back(rTets.mLevel[neighbour]);
                    rTets.mShape.push_back(0);
                }
                dead.resize(rTets.mTets.size(), 0);
                ++rR.mNumSplit;
                ++num_repaired;
                break;
            }
        }
        if (num_repaired == 0)
            break;
        compact(dead);
    }

    // A sliver is a flat tetrahedron whose opposite edges AB and CD cross. A node P is inserted
    // at the crossing and the shells of both edges are split at it, so the neighbours stay
    // conforming and the sliver, whose four children have no volume, disappears.
    constexpr int kMaxSliverPasses = 3;
    // The crossing has to lie inside both edges, and the edges have to be this close, relative
    // to the shorter one, to count as crossing.
    for (int pass = 0; pass < kMaxSliverPasses; ++pass) {
        if (!any_tet(is_flat))
            break;
        build_star();
        std::fill(touched.begin(), touched.end(), std::uint8_t{0});
        touched.resize(rTets.mPoints.size(), 0);
        std::vector<std::uint8_t> dead(rTets.mTets.size(), 0);
        const std::size_t num_tets = rTets.mTets.size();
        std::size_t num_repaired = 0;
        const auto shell = [&](const Index A, const Index B) {
            std::vector<std::size_t> tets;
            for (std::size_t k = start[static_cast<std::size_t>(A)];
                 k < start[static_cast<std::size_t>(A) + 1]; ++k) {
                const auto& tet = rTets.mTets[star[k]];
                if (tet[0] == B || tet[1] == B || tet[2] == B || tet[3] == B)
                    tets.push_back(star[k]);
            }
            return tets;
        };
        for (std::size_t t = 0; t < num_tets; ++t) {
            const auto tet = rTets.mTets[t];
            if (dead[t] || !considered(t) || touched[static_cast<std::size_t>(tet[0])] ||
                touched[static_cast<std::size_t>(tet[1])] ||
                touched[static_cast<std::size_t>(tet[2])] ||
                touched[static_cast<std::size_t>(tet[3])])
                continue;
            const auto [volume, tolerance] = volume_and_tolerance(tet);
            if (volume > tolerance)
                continue;
            // The three pairs of opposite edges.
            for (const auto& [i, j, k, l] :
                 {std::array<int, 4>{0, 1, 2, 3}, std::array<int, 4>{0, 2, 1, 3},
                  std::array<int, 4>{0, 3, 1, 2}}) {
                const Vec3 u = vec3_sub(point(tet[static_cast<std::size_t>(j)]),
                                        point(tet[static_cast<std::size_t>(i)]));
                const Vec3 v = vec3_sub(point(tet[static_cast<std::size_t>(l)]),
                                        point(tet[static_cast<std::size_t>(k)]));
                const Vec3 w = vec3_sub(point(tet[static_cast<std::size_t>(i)]),
                                        point(tet[static_cast<std::size_t>(k)]));
                const double uu = vec3_dot(u, u);
                const double uv = vec3_dot(u, v);
                const double vv = vec3_dot(v, v);
                const double denominator = uu * vv - uv * uv;
                if (denominator <= 1.0e-12 * uu * vv)
                    continue;
                const double s = (uv * vec3_dot(v, w) - vv * vec3_dot(u, w)) / denominator;
                const double r = (uu * vec3_dot(v, w) - uv * vec3_dot(u, w)) / denominator;
                if (s <= rO.mCrossingMargin || s >= 1.0 - rO.mCrossingMargin ||
                    r <= rO.mCrossingMargin || r >= 1.0 - rO.mCrossingMargin)
                    continue;
                const Vec3 on_ab =
                    vec3_add(point(tet[static_cast<std::size_t>(i)]), vec3_scale(u, s));
                const Vec3 on_cd =
                    vec3_add(point(tet[static_cast<std::size_t>(k)]), vec3_scale(v, r));
                if (vec3_norm(vec3_sub(on_ab, on_cd)) >
                    rO.mCrossingGap * std::sqrt(std::min(uu, vv)))
                    continue;
                // Split each other tetrahedron of the two shells: replacing one end of the edge
                // by P keeps the orientation.
                const Index p = static_cast<Index>(rTets.mPoints.size());
                std::vector<std::pair<std::size_t, std::array<std::array<Index, 4>, 2>>> splits;
                for (const auto& [e0, e1] :
                     {std::pair<Index, Index>{tet[static_cast<std::size_t>(i)],
                                              tet[static_cast<std::size_t>(j)]},
                      std::pair<Index, Index>{tet[static_cast<std::size_t>(k)],
                                              tet[static_cast<std::size_t>(l)]}})
                    for (const std::size_t other : shell(e0, e1)) {
                        if (other == t)
                            continue;
                        std::array<std::array<Index, 4>, 2> children{rTets.mTets[other],
                                                                     rTets.mTets[other]};
                        for (Index& n : children[0])
                            n = n == e1 ? p : n;
                        for (Index& n : children[1])
                            n = n == e0 ? p : n;
                        splits.emplace_back(other, children);
                    }
                rTets.mPoints.push_back(vec3_scale(vec3_add(on_ab, on_cd), 0.5));
                bool splittable = true;
                for (const auto& [other, children] : splits)
                    for (const auto& r_child : children)
                        splittable = splittable && (!considered(other) ||
                                                    volume_and_tolerance(r_child).first > 0.0);
                if (!splittable) {
                    rTets.mPoints.pop_back();
                    continue;
                }
                const auto on_skin = [&](const Index I) {
                    return rTets.mOnSkin[static_cast<std::size_t>(I)] != 0;
                };
                rTets.mOnSkin.push_back((on_skin(tet[static_cast<std::size_t>(i)]) &&
                                         on_skin(tet[static_cast<std::size_t>(j)])) ||
                                        (on_skin(tet[static_cast<std::size_t>(k)]) &&
                                         on_skin(tet[static_cast<std::size_t>(l)])));
                rTets.mFeature.push_back(0);
                touched.push_back(1);
                dead[t] = 1;
                for (const auto& [other, children] : splits) {
                    dead[other] = 1;
                    for (const Index n : rTets.mTets[other])
                        touched[static_cast<std::size_t>(n)] = 1;
                    for (const auto& r_child : children) {
                        rTets.mTets.push_back(r_child);
                        rTets.mMaterial.push_back(rTets.mMaterial[other]);
                        rTets.mCut.push_back(1);
                        rTets.mLevel.push_back(rTets.mLevel[other]);
                        rTets.mShape.push_back(0);
                    }
                }
                dead.resize(rTets.mTets.size(), 0);
                for (const Index n : tet)
                    touched[static_cast<std::size_t>(n)] = 1;
                ++rR.mNumSlivers;
                ++num_repaired;
                break;
            }
        }
        if (num_repaired == 0)
            break;
        compact(dead);
    }

    // An inverted tetrahedron is untangled by moving a free node (neither on the skin nor on a
    // feature) to the centroid of the nodes around it, when this leaves its whole star positive.
    if (any_tet(is_inverted))
        build_star();
    for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
        if (!considered(t) || volume_and_tolerance(rTets.mTets[t]).first >= 0.0)
            continue;
        for (const Index node : rTets.mTets[t]) {
            if (rank(node) != 0)
                continue;
            const std::size_t n = static_cast<std::size_t>(node);
            Vec3 centroid{0.0, 0.0, 0.0};
            double count = 0.0;
            for (std::size_t k = start[n]; k < start[n + 1]; ++k)
                for (const Index v : rTets.mTets[star[k]])
                    if (v != node) {
                        centroid = vec3_add(centroid, point(v));
                        count += 1.0;
                    }
            const Vec3 previous = rTets.mPoints[n];
            rTets.mPoints[n] = vec3_scale(centroid, 1.0 / count);
            bool positive = true;
            for (std::size_t k = start[n]; k < start[n + 1] && positive; ++k)
                if (considered(star[k])) {
                    const auto [volume, tolerance] = volume_and_tolerance(rTets.mTets[star[k]]);
                    positive = volume > tolerance;
                }
            if (positive) {
                ++rR.mNumUntangled;
                break;
            }
            rTets.mPoints[n] = previous;
        }
    }

    // The remaining negative tetrahedra (including those the collapse left within the
    // tolerance) get two nodes swapped.
    for (std::size_t t = 0; t < rTets.mTets.size(); ++t) {
        if (!considered(t))
            continue;
        if (volume_and_tolerance(rTets.mTets[t]).first < 0.0) {
            std::swap(rTets.mTets[t][1], rTets.mTets[t][2]);
            rTets.mCut[t] = 1;
            ++rR.mNumReordered;
        }
    }

    // Two tetrahedra that share a face overlap when their opposite nodes lie on the same side
    // of it.
    std::vector<std::uint8_t> skipped(rTets.mTets.size());
    for (std::size_t t = 0; t < skipped.size(); ++t)
        skipped[t] = considered(t) ? 0 : 1;
    rR.mNumOverlaps += count_tet_overlaps(rTets.mPoints, rTets.mTets, &skipped);

    if (rR.mNumCollapsed > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumCollapsed) +
                                 " degenerate tetrahedra collapsed");
    if (rR.mNumCapsRemoved > 0 || rR.mNumSplit > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumCapsRemoved) +
                                 " flat caps dropped and " + std::to_string(rR.mNumSplit) +
                                 " tetrahedra split to repair flat caps");
    if (rR.mNumSlivers > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumSlivers) +
                                 " flat slivers removed by inserting a node at the crossing of "
                                 "their opposite edges");
    if (rR.mNumUntangled > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumUntangled) +
                                 " inverted tetrahedra untangled by moving a free node");
    if (rR.mNumReordered > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumReordered) +
                                 " inverted tetrahedra reordered");
    if (rR.mNumOverlaps > 0)
        octree_mesh_warn(rR, std::string(kOctreeMeshPrefix) + std::to_string(rR.mNumOverlaps) +
                                 " overlapping tetrahedra pairs");
}

void octree_mesh_measure_skin(const OctreeMeshSetup& rS, const std::vector<Vec3>& rPoints,
                              const std::vector<std::array<std::int64_t, 3>>& rFaces,
                              const std::vector<std::array<std::int64_t, 3>>* pBetween,
                              OctreeMeshResult& rR) {
    if (!rFaces.empty())
        rR.mHausdorffToSkin = hausdorff_max_distance(
            mesh_from_soup(rPoints, rFaces, "triangle"),
            mesh_from_soup(rS.mSkin.mPoints, rS.mSkin.mTris, "triangle"), /*FaceSamples=*/2);
    if (pBetween == nullptr)
        return;
    std::vector<std::array<std::int64_t, 3>> faces = rFaces;
    faces.insert(faces.end(), pBetween->begin(), pBetween->end());
    // The largest cell that the skin cuts.
    std::int64_t span = 1;
    for (std::size_t i = 0; i < rS.mOctree.mCut.size(); ++i)
        if (rS.mOctree.mCut[i] != 0)
            span = std::max(span, rS.mOctree.mTree.Span(i));
    const double cell = static_cast<double>(span) * rS.mFrame.Fine();
    const LostDetail lost = lost_detail({rS.mSkin.mPoints, rS.mSkin.mTris}, {rPoints, faces}, cell);
    for (const std::string& r_w : lost_detail_warnings(lost, cell))
        octree_mesh_warn(rR, kOctreeMeshPrefix + r_w);
}

void octree_mesh_emit_tets(OctreeMeshSetup& rS, const OctreeMeshOptions& rO, OctreeMeshResult& rR,
                           const OctreeMeshTets& rIn) {
    // Keep the inside materials (and the outside on request), compact the points.
    std::vector<std::size_t> kept;
    for (std::size_t t = 0; t < rIn.mTets.size(); ++t)
        if (rIn.mMaterial[t] > 0 || rO.mKeepOutside)
            kept.push_back(t);
    std::vector<std::int64_t> remap(rIn.mPoints.size(), -1);
    for (std::size_t t : kept)
        for (std::int64_t v : rIn.mTets[t])
            remap[static_cast<std::size_t>(v)] = 0;
    std::int64_t np = 0;
    for (std::int64_t& r : remap)
        if (r == 0)
            r = np++;
    NDArray points =
        NDArray::Uninit(DType::Float64, {static_cast<std::size_t>(np), std::size_t{3}});
    std::vector<Vec3> pts(static_cast<std::size_t>(np));
    for (std::size_t p = 0; p < rIn.mPoints.size(); ++p)
        if (remap[p] >= 0) {
            pts[static_cast<std::size_t>(remap[p])] = rIn.mPoints[p];
            for (std::size_t k = 0; k < 3; ++k)
                points.As<double>()[static_cast<std::size_t>(remap[p]) * 3 + k] = rIn.mPoints[p][k];
        }
    NDArray conn = NDArray::Uninit(DType::Int64, {kept.size(), std::size_t{4}});
    NDArray level = NDArray::Uninit(DType::Int64, {kept.size()});
    NDArray shape = NDArray::Uninit(DType::Int64, {kept.size()});
    NDArray material = NDArray::Uninit(DType::Int64, {kept.size()});
    std::vector<std::vector<std::int64_t>> by_material(static_cast<std::size_t>(rIn.mNumMaterials));
    for (std::size_t n = 0; n < kept.size(); ++n) {
        const std::size_t t = kept[n];
        for (std::size_t c = 0; c < 4; ++c)
            conn.As<std::int64_t>()[n * 4 + c] = remap[static_cast<std::size_t>(rIn.mTets[t][c])];
        level.As<std::int64_t>()[n] = rIn.mLevel[t];
        shape.As<std::int64_t>()[n] = rIn.mShape[t];
        material.As<std::int64_t>()[n] = rIn.mMaterial[t];
        by_material[static_cast<std::size_t>(rIn.mMaterial[t])].push_back(
            static_cast<std::int64_t>(n));
    }
    Mesh& m = rR.mMesh;
    m.AssignPoints(std::move(points));
    m.AddCellBlock("tetra", std::move(conn));
    {
        std::vector<NDArray> lv, sh, mt;
        lv.push_back(std::move(level));
        sh.push_back(std::move(shape));
        mt.push_back(std::move(material));
        m.AddCellData(kOctreeLevelName, std::move(lv));
        m.AddCellData(kOctreeMeshShapeName, std::move(sh));
        if (rIn.mNumMaterials > 2 || rO.mKeepOutside)
            m.AddCellData(kOctreeMeshMaterialName, std::move(mt));
    }
    // Regions: inside (every material above 0), outside, each material, and
    // the boundary faces.
    std::vector<std::int64_t> inside;
    for (std::size_t mat = 1; mat < by_material.size(); ++mat)
        inside.insert(inside.end(), by_material[mat].begin(), by_material[mat].end());
    std::sort(inside.begin(), inside.end());
    rR.mNumInside = static_cast<std::int64_t>(inside.size());
    m.AddRegion(Region(kOctreeMeshInsideRegion, RegionKind::Cell, 3, -1, octmt_ids(inside, 1)));
    if (rO.mKeepOutside)
        m.AddRegion(Region(kOctreeMeshOutsideRegion, RegionKind::Cell, 3, -1,
                           octmt_ids(by_material[0], 1)));
    if (rIn.mNumMaterials > 2)
        for (std::size_t mat = 0; mat < by_material.size(); ++mat)
            if (mat > 0 || rO.mKeepOutside)
                m.AddRegion(Region("material_" + std::to_string(mat), RegionKind::Cell, 3,
                                   static_cast<std::int64_t>(mat), octmt_ids(by_material[mat], 1)));
    // Boundary faces: used once.
    std::vector<std::pair<std::array<std::int64_t, 3>, std::int64_t>> faces;
    const std::int64_t* cp = m.Cells(0).Conn().As<std::int64_t>();
    faces.reserve(kept.size() * 4);
    const auto& tet_faces = cell_faces(CellType::Tetra);
    for (std::size_t n = 0; n < kept.size(); ++n)
        for (std::int64_t f = 0; f < 4; ++f) {
            const auto& fn = tet_faces[static_cast<std::size_t>(f)].mNodes;
            std::array<std::int64_t, 3> key{cp[n * 4 + fn[0]], cp[n * 4 + fn[1]],
                                            cp[n * 4 + fn[2]]};
            std::sort(key.begin(), key.end());
            faces.emplace_back(key, static_cast<std::int64_t>(n) * 4 + f);
        }
    parallel_sort(faces.begin(), faces.end());
    std::vector<std::int64_t> sides;
    for (std::size_t i = 0; i < faces.size();) {
        std::size_t j = i;
        while (j < faces.size() && faces[j].first == faces[i].first)
            ++j;
        if (j - i == 1) {
            sides.push_back(faces[i].second / 4);
            sides.push_back(faces[i].second % 4);
        }
        i = j;
    }
    {
        // Ascending (cell, facet).
        std::vector<std::pair<std::int64_t, std::int64_t>> pairs;
        for (std::size_t s = 0; s < sides.size(); s += 2)
            pairs.emplace_back(sides[s], sides[s + 1]);
        std::sort(pairs.begin(), pairs.end());
        sides.clear();
        for (const auto& [c, f] : pairs) {
            sides.push_back(c);
            sides.push_back(f);
        }
    }
    m.AddRegion(Region(kOctreeMeshBoundaryRegion, RegionKind::Side, 2, -1, octmt_ids(sides, 2)));
    // The skin of the inside: its faces that no other inside tetrahedron
    // shares. Its edges must each lie on two of its faces, and its distance
    // to the input skin is the report's Hausdorff distance.
    {
        std::vector<std::array<std::int64_t, 3>> skin_faces, between;
        for (std::size_t i = 0; i < faces.size();) {
            std::size_t j = i;
            std::int64_t inside_uses = 0, last = -1;
            bool changes = false;  // the material, from one side to the other
            while (j < faces.size() && faces[j].first == faces[i].first) {
                const auto n = static_cast<std::size_t>(faces[j].second / 4);
                if (rIn.mMaterial[kept[n]] > 0) {
                    ++inside_uses;
                    changes =
                        last >= 0 && rIn.mMaterial[kept[static_cast<std::size_t>(last / 4)]] !=
                                         rIn.mMaterial[kept[n]];
                    last = faces[j].second;
                }
                ++j;
            }
            if (inside_uses == 1 || changes) {
                const auto n = static_cast<std::size_t>(last / 4);
                const auto f = static_cast<std::size_t>(last % 4);
                const auto& fn = tet_faces[f].mNodes;
                (changes ? between : skin_faces)
                    .push_back({cp[n * 4 + fn[0]], cp[n * 4 + fn[1]], cp[n * 4 + fn[2]]});
            }
            i = j;
        }
        std::vector<std::array<std::int64_t, 2>> edges;
        for (const auto& f : skin_faces)
            for (int e = 0; e < 3; ++e)
                edges.push_back({std::min(f[static_cast<std::size_t>(e)],
                                          f[static_cast<std::size_t>((e + 1) % 3)]),
                                 std::max(f[static_cast<std::size_t>(e)],
                                          f[static_cast<std::size_t>((e + 1) % 3)])});
        std::sort(edges.begin(), edges.end());
        for (std::size_t i = 0; i < edges.size();) {
            std::size_t j = i;
            while (j < edges.size() && edges[j] == edges[i])
                ++j;
            if (j - i == 1)
                ++rR.mNumBoundaryEdgesOpen;
            else if (j - i > 2)
                ++rR.mNumNonManifoldBoundaryEdges;
            i = j;
        }
        if (!rO.mPostAdapt)  // which moves the boundary first
            octree_mesh_measure_skin(rS, pts, skin_faces, &between, rR);
    }
    if (std::any_of(rIn.mFeature.begin(), rIn.mFeature.end(),
                    [](std::uint8_t f) { return f != 0; })) {
        std::vector<std::int64_t> corners, chains;
        for (std::size_t p = 0; p < rIn.mPoints.size(); ++p)
            if (remap[p] >= 0 && rIn.mFeature[p])
                (rIn.mFeature[p] == 1 ? corners : chains).push_back(remap[p]);
        std::sort(corners.begin(), corners.end());
        std::sort(chains.begin(), chains.end());
        m.AddRegion(
            Region(kOctreeMeshCornersRegion, RegionKind::Point, 0, -1, octmt_ids(corners, 1)));
        chains.insert(chains.end(), corners.begin(), corners.end());
        std::sort(chains.begin(), chains.end());
        m.AddRegion(
            Region(kOctreeMeshFeatureEdgesRegion, RegionKind::Point, 1, -1, octmt_ids(chains, 1)));
    }
    if (rO.mAttachDistance) {
        std::vector<double> dist;
        std::vector<Vec3> closest;
        octree_mesh_signed_distance(rS, pts, rO, rR, dist, closest);
        NDArray d = NDArray::Uninit(DType::Float64, {pts.size()});
        std::copy(dist.begin(), dist.end(), d.As<double>());
        m.AddPointData(kOctreeMeshDistanceName, std::move(d));
    }
}

}  // namespace meshioplusplus::detail
