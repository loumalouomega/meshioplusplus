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

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

// Project includes (private, not installed)
#include "feature_snap.hpp"
#include "surface_classify.hpp"
#include "union_find.hpp"

namespace meshioplusplus {
namespace detail {

SurfaceClassification classify_surface(const SurfaceClassifyInput& rInput) {
    SurfaceClassification out;
    const std::vector<Vec3>& rPoints = rInput.mPoints;
    const std::vector<std::array<std::int64_t, 3>>& rFaces = rInput.mFaces;
    const std::size_t n = rPoints.size(), nf = rFaces.size();
    std::vector<Vec3> normal(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const Vec3& a = rPoints[static_cast<std::size_t>(rFaces[f][0])];
        const Vec3& b = rPoints[static_cast<std::size_t>(rFaces[f][1])];
        const Vec3& c = rPoints[static_cast<std::size_t>(rFaces[f][2])];
        normal[f] = vec3_normalize(vec3_cross(vec3_sub(b, a), vec3_sub(c, a)));
    }

    // Boundary edges and their faces.
    struct EdgeRec {
        std::uint64_t mKey;
        std::int64_t mFace;
    };
    std::vector<EdgeRec> erecs;
    erecs.reserve(nf * 3);
    for (std::size_t f = 0; f < nf; ++f)
        for (int e = 0; e < 3; ++e)
            erecs.push_back({edge_key64(rFaces[f][static_cast<std::size_t>(e)],
                                        rFaces[f][static_cast<std::size_t>((e + 1) % 3)]),
                             static_cast<std::int64_t>(f)});
    std::sort(erecs.begin(), erecs.end(), [](const EdgeRec& rA, const EdgeRec& rB) {
        return rA.mKey != rB.mKey ? rA.mKey < rB.mKey : rA.mFace < rB.mFace;
    });

    const double cos_feature = std::cos(rInput.mFeatureAngleDeg * 3.14159265358979323846 / 180.0);

    // A thin face takes the normal of a thicker one. Edges without a fold are
    // joined first, so a thin triangle of a flat cap stays with the cap, then
    // the rest, each from the longest: a cap's or a needle's fold then lies on
    // its shorter sides, where the thicker faces differ.
    if (rInput.mThinHeight > 0.0) {
        std::vector<std::uint8_t> thin(nf, 0);
        for (std::size_t f = 0; f < nf; ++f) {
            std::array<Vec3, 3> p{};
            double longest = 0.0;
            for (std::size_t k = 0; k < 3; ++k)
                p[k] = rPoints[static_cast<std::size_t>(rFaces[f][k])];
            for (std::size_t k = 0; k < 3; ++k)
                longest = std::max(longest, vec3_norm(vec3_sub(p[(k + 1) % 3], p[k])));
            const double twice = vec3_norm(vec3_cross(vec3_sub(p[1], p[0]), vec3_sub(p[2], p[0])));
            thin[f] = !(twice > rInput.mThinHeight * longest);
        }
        struct Join {
            bool mFold;
            double mLength;
            std::uint64_t mKey;
            std::int64_t mA, mB;
        };
        std::vector<Join> joins;
        for (std::size_t i = 0; i + 1 < erecs.size(); ++i) {
            const std::int64_t a = erecs[i].mFace, b = erecs[i + 1].mFace;
            if (erecs[i].mKey != erecs[i + 1].mKey ||
                (thin[static_cast<std::size_t>(a)] | thin[static_cast<std::size_t>(b)]) == 0 ||
                rInput.mLabel[static_cast<std::size_t>(a)] !=
                    rInput.mLabel[static_cast<std::size_t>(b)])
                continue;
            const auto lo = static_cast<std::size_t>(erecs[i].mKey >> 32);
            const auto hi = static_cast<std::size_t>(erecs[i].mKey & 0xFFFFFFFFull);
            const bool folded = !(vec3_dot(normal[static_cast<std::size_t>(a)],
                                           normal[static_cast<std::size_t>(b)]) >= cos_feature);
            joins.push_back(
                {folded, vec3_norm(vec3_sub(rPoints[hi], rPoints[lo])), erecs[i].mKey, a, b});
        }
        std::sort(joins.begin(), joins.end(), [](const Join& rA, const Join& rB) {
            if (rA.mFold != rB.mFold)
                return rB.mFold;
            return rA.mLength != rB.mLength ? rA.mLength > rB.mLength : rA.mKey < rB.mKey;
        });
        // Per set, the thicker face in it, or -1.
        UnionFind<std::int64_t> sets(nf);
        std::vector<std::int64_t> thick(nf, -1);
        for (std::size_t f = 0; f < nf; ++f)
            if (!thin[f])
                thick[f] = static_cast<std::int64_t>(f);
        for (const Join& r_j : joins) {
            const auto a = static_cast<std::size_t>(sets.Find(r_j.mA));
            const auto b = static_cast<std::size_t>(sets.Find(r_j.mB));
            if (a == b || (thick[a] >= 0 && thick[b] >= 0))
                continue;
            const std::int64_t of = std::max(thick[a], thick[b]);
            sets.Unite(r_j.mA, r_j.mB);
            thick[static_cast<std::size_t>(sets.Find(r_j.mA))] = of;
        }
        const std::vector<Vec3> own = normal;
        for (std::size_t f = 0; f < nf; ++f)
            if (const std::int64_t of =
                    thick[static_cast<std::size_t>(sets.Find(static_cast<std::int64_t>(f)))];
                of >= 0)
                normal[f] = own[static_cast<std::size_t>(of)];
    }

    // The unforced ridge edges in connected runs shorter than mLeastFeature.
    std::vector<std::uint64_t> dropped;
    const auto fold = [&](std::size_t I) {
        const Vec3& n1 = normal[static_cast<std::size_t>(erecs[I].mFace)];
        const Vec3& n2 = normal[static_cast<std::size_t>(erecs[I + 1].mFace)];
        const bool valid = vec3_norm_sq(n1) > 0.5 && vec3_norm_sq(n2) > 0.5;
        return valid && vec3_dot(n1, n2) < cos_feature;
    };
    const auto forced = [&](std::size_t I, std::size_t J) {
        return J - I != 2 ||
               rInput.mLabel[static_cast<std::size_t>(erecs[I].mFace)] !=
                   rInput.mLabel[static_cast<std::size_t>(erecs[I + 1].mFace)] ||
               std::binary_search(rInput.mForcedRidges.begin(), rInput.mForcedRidges.end(),
                                  erecs[I].mKey);
    };
    const auto run_end = [&](std::size_t I) {
        std::size_t j = I + 1;
        while (j < erecs.size() && erecs[j].mKey == erecs[I].mKey)
            ++j;
        return j;
    };
    if (rInput.mLeastFeature > 0.0 && rInput.mPreserveFeatures) {
        UnionFind<std::int64_t> runs(n);
        std::vector<std::pair<std::uint64_t, bool>> ridges;
        for (std::size_t i = 0, j = 0; i < erecs.size(); i = j) {
            j = run_end(i);
            const bool held = forced(i, j);
            if (!held && !fold(i))
                continue;
            ridges.emplace_back(erecs[i].mKey, held);
            runs.Unite(static_cast<std::int64_t>(erecs[i].mKey >> 32),
                       static_cast<std::int64_t>(erecs[i].mKey & 0xFFFFFFFFull));
        }
        std::vector<double> length(n, 0.0);
        const auto root = [&](std::uint64_t Key) {
            return static_cast<std::size_t>(runs.Find(static_cast<std::int64_t>(Key >> 32)));
        };
        for (const auto& [key, held] : ridges)
            length[root(key)] +=
                held ? rInput.mLeastFeature
                     : vec3_norm(vec3_sub(rPoints[static_cast<std::size_t>(key & 0xFFFFFFFFull)],
                                          rPoints[static_cast<std::size_t>(key >> 32)]));
        for (const auto& [key, held] : ridges)
            if (length[root(key)] < rInput.mLeastFeature)
                dropped.push_back(key);
    }
    UnionFind<std::int64_t> patches(nf);
    std::vector<std::array<std::int64_t, 2>> ridge_edges;
    std::vector<std::vector<std::int64_t>> ridge_faces;  // the faces of each ridge edge
    for (std::size_t i = 0; i < erecs.size();) {
        const std::size_t j = run_end(i);
        const bool ridge =
            forced(i, j) || (rInput.mPreserveFeatures && fold(i) &&
                             !std::binary_search(dropped.begin(), dropped.end(), erecs[i].mKey));
        if (ridge) {
            const std::int64_t lo = static_cast<std::int64_t>(erecs[i].mKey >> 32);
            const std::int64_t hi = static_cast<std::int64_t>(erecs[i].mKey & 0xFFFFFFFFull);
            ridge_edges.push_back({lo, hi});
            std::vector<std::int64_t> fs;
            for (std::size_t k = i; k < j; ++k)
                fs.push_back(erecs[k].mFace);
            ridge_faces.push_back(std::move(fs));
        } else {
            patches.Unite(erecs[i].mFace, erecs[i + 1].mFace);
        }
        i = j;
    }

    // Patches, numbered by their first face in key order.
    std::vector<std::int32_t> patch_of_root(nf, -1);
    std::vector<std::int32_t>& patch = out.mPatch;
    patch.assign(nf, -1);
    std::int32_t num_patches = 0;
    for (std::size_t f = 0; f < nf; ++f) {
        const std::size_t r = static_cast<std::size_t>(patches.Find(static_cast<std::int64_t>(f)));
        if (patch_of_root[r] < 0)
            patch_of_root[r] = num_patches++;
        patch[f] = patch_of_root[r];
    }
    out.mNumPatches = num_patches;

    // Per vertex: the patches of its boundary faces, and its first one.
    std::vector<std::int32_t> first_patch(n, -1);
    std::vector<std::uint8_t> multi_patch(n, 0);
    for (std::size_t f = 0; f < nf; ++f)
        for (const std::int64_t v : rFaces[f]) {
            std::int32_t& fp = first_patch[static_cast<std::size_t>(v)];
            if (fp < 0)
                fp = patch[f];
            else if (fp != patch[f])
                multi_patch[static_cast<std::size_t>(v)] = 1;
        }

    // The ridge graph: corners and chains, then extra corners where two
    // ridges separating different patches meet at a degree-2 vertex.
    const FeatureGraph graph = feature_graph(rPoints, ridge_edges, rInput.mCornerAngleDeg);
    std::vector<std::uint8_t> corner(n, 0);
    for (const std::int64_t c : graph.mCorners)
        corner[static_cast<std::size_t>(c)] = 1;
    {
        std::unordered_map<std::uint64_t, std::vector<std::int32_t>> signature;
        signature.reserve(ridge_edges.size() * 2 + 1);
        for (std::size_t e = 0; e < ridge_edges.size(); ++e) {
            std::vector<std::int32_t> sig;
            for (const std::int64_t f : ridge_faces[e])
                sig.push_back(patch[static_cast<std::size_t>(f)]);
            std::sort(sig.begin(), sig.end());
            sig.erase(std::unique(sig.begin(), sig.end()), sig.end());
            signature[edge_key64(ridge_edges[e][0], ridge_edges[e][1])] = std::move(sig);
        }
        for (const auto& chain : graph.mChains)
            for (std::size_t i = 1; i + 1 < chain.size(); ++i)
                if (signature[edge_key64(chain[i - 1], chain[i])] !=
                    signature[edge_key64(chain[i], chain[i + 1])])
                    corner[static_cast<std::size_t>(chain[i])] = 1;
    }
    // A vertex where patches meet without a ridge (a pinch) is a corner too.
    std::vector<std::uint8_t> on_ridge(n, 0);
    for (const auto& e : ridge_edges) {
        on_ridge[static_cast<std::size_t>(e[0])] = 1;
        on_ridge[static_cast<std::size_t>(e[1])] = 1;
    }
    for (std::size_t v = 0; v < n; ++v)
        if ((multi_patch[v] && !on_ridge[v]) ||
            (!rInput.mForcedCorners.empty() && rInput.mForcedCorners[v] && first_patch[v] >= 0))
            corner[v] = 1;

    // Chains, split at every corner.
    out.mKind.resize(n);
    out.mFeature = first_patch;
    out.mChainParam.assign(n, 0.0);
    for (std::size_t v = 0; v < n; ++v)
        out.mKind[v] = static_cast<std::uint8_t>(first_patch[v] >= 0 ? TetVertexKind::Surface
                                                                     : TetVertexKind::Interior);
    for (const auto& chain : graph.mChains) {
        std::size_t start = 0;
        for (std::size_t i = 1; i < chain.size(); ++i) {
            if (!corner[static_cast<std::size_t>(chain[i])] && i + 1 < chain.size())
                continue;
            TetRidgeChain rc;
            rc.mFront = chain[start];
            rc.mBack = chain[i];
            corner[static_cast<std::size_t>(rc.mFront)] = 1;  // every chain ends at corners
            corner[static_cast<std::size_t>(rc.mBack)] = 1;
            const std::int32_t id = static_cast<std::int32_t>(out.mChains.size());
            double arc = 0.0;
            for (std::size_t k = start; k <= i; ++k) {
                const Vec3 p = rPoints[static_cast<std::size_t>(chain[k])];
                if (k > start)
                    arc += vec3_norm(vec3_sub(p, rc.mPoints.back()));
                rc.mPoints.push_back(p);
                rc.mArc.push_back(arc);
                rc.mVertices.push_back(chain[k]);
                if (k > start)
                    out.mRidgeEdges[edge_key64(chain[k - 1], chain[k])] = id;
                if (k > start && k < i) {
                    const std::size_t v = static_cast<std::size_t>(chain[k]);
                    out.mKind[v] = static_cast<std::uint8_t>(TetVertexKind::Ridge);
                    out.mFeature[v] = id;
                    out.mChainParam[v] = arc;
                }
            }
            out.mChains.push_back(std::move(rc));
            start = i;
        }
    }
    for (std::size_t v = 0; v < n; ++v)
        if (corner[v]) {
            out.mKind[v] = static_cast<std::uint8_t>(TetVertexKind::Corner);
            out.mFeature[v] = -1;
        }
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
