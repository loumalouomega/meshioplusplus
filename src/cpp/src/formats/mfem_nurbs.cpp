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
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"

#include "mfem_internal.hpp"

namespace meshioplusplus::detail::mfem_detail {

// --- NURBS meshes ----------------------------------------------------------------
//
// `MFEM NURBS mesh v1.0`/`v1.1`: the patch topology, its knot vectors and
// control points, numbered the way MFEM's NURBSExtension numbers them
// (mesh/nurbs.cpp, BSD-3-Clause), so the knot-span elements, their vertices
// and every patch's control points are MFEM's. The global form keeps every
// control point once: the topological vertices, then the interior points of
// every edge, face and patch; each patch reaches its own through
// NURBSPatchMap (the patch's vertices, its edges and faces with their
// orientations, its interior block). The `patches` form lists each patch's
// control points itself, merged into the same numbering. Twin of _nurbs.py.

constexpr int kMfQuadEdges[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
constexpr int kMfHexEdges[12][2] = {{0, 1}, {1, 2}, {3, 2}, {0, 3}, {4, 5}, {5, 6},
                                    {7, 6}, {4, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
constexpr int kMfHexFaces[6][4] = {{3, 2, 1, 0}, {0, 1, 5, 4}, {1, 2, 6, 5},
                                   {2, 3, 7, 6}, {3, 0, 4, 7}, {4, 5, 6, 7}};

int mf_nurbs_geom(int Dim) {
    return Dim == 1 ? 1 : (Dim == 2 ? 3 : 5);
}
int mf_nurbs_bdr_geom(int Dim) {
    return Dim == 1 ? 0 : (Dim == 2 ? 1 : 3);
}
std::int64_t mf_flip_sign(std::int64_t K) {
    return -1 - K;
}
std::int64_t mf_unsign(std::int64_t K) {
    return K >= 0 ? K : -1 - K;
}

MfKnotVector mf_read_knot(MfLexer& rLex) {
    const std::size_t line = rLex.Line();
    MfKnotVector k;
    const std::int64_t order = rLex.Int("a knot vector order");
    const std::int64_t ncp = rLex.Int("a control point count");
    if (order < 0 || ncp < order + 1)
        rLex.Fail("knot vector of order " + std::to_string(order) + " with " + std::to_string(ncp) +
                      " control points",
                  line);
    k.mOrder = static_cast<int>(order);
    for (std::int64_t i = 0; i < ncp + order + 1; ++i)
        k.mKnots.push_back(rLex.Real("a knot"));
    for (std::size_t i = 1; i < k.mKnots.size(); ++i)
        if (k.mKnots[i] < k.mKnots[i - 1])
            rLex.Fail("knots out of order", line);
    k.Finish();
    return k;
}

// Mesh::GetQuadOrientation.
int mf_quad_orientation(const std::int64_t* pBase, const std::int64_t* pTest) {
    int i = 0;
    while (i < 3 && pTest[i] != pBase[0])
        ++i;
    return pTest[(i + 1) % 4] == pBase[1] ? 2 * i : 2 * i + 1;
}

std::int64_t mf_or1d(std::int64_t N, std::int64_t BigN, int Or) {
    return Or > 0 ? N : BigN - 1 - N;
}

std::int64_t mf_or2d(std::int64_t N1, std::int64_t N2, std::int64_t B1, std::int64_t B2, int Or) {
    switch (Or) {
        case 0:
            return N1 + N2 * B1;
        case 1:
            return N2 + N1 * B2;
        case 2:
            return N2 + (B1 - 1 - N1) * B2;
        case 3:
            return (B1 - 1 - N1) + N2 * B1;
        case 4:
            return (B1 - 1 - N1) + (B2 - 1 - N2) * B1;
        case 5:
            return (B2 - 1 - N2) + (B1 - 1 - N1) * B2;
        case 6:
            return (B2 - 1 - N2) + N1 * B2;
        default:
            return N1 + (B2 - 1 - N2) * B1;
    }
}

int mf_f(std::int64_t N, std::int64_t BigN) {
    return N < 0 ? 0 : (N >= BigN ? 2 : 1);
}

// NURBSPatchMap: patch lattice index -> global number, of the mesh vertices or
// of the control points.

// A knot-span element: its patch and span indices.

void MfNurbs::Topology() {
    const std::size_t np = mPatches.size();
    if (mDim == 1) {
        if (mEdgeRows.size() != np)
            Fail(std::to_string(mEdgeRows.size()) + " edges for " + std::to_string(np) +
                 " patches");
        for (const auto& r : mEdgeRows)
            mEdgeToUkv.push_back(r[1] <= r[2] ? r[0] : mf_flip_sign(r[0]));
    } else {
        for (std::size_t e = 0; e < mEdgeRows.size(); ++e) {
            const auto& r = mEdgeRows[e];
            mEdgeOf[{std::min(r[1], r[2]), std::max(r[1], r[2])}] = e;
            mEdgeToUkv.push_back(r[1] <= r[2] ? r[0] : mf_flip_sign(r[0]));
        }
    }
    mPEdges.assign(np, {});
    mPEdgeOr.assign(np, {});
    if (mDim > 1) {
        for (std::size_t p = 0; p < np; ++p) {
            const auto& v = mPatches[p].mVertices;
            const std::size_t ne = mDim == 2 ? 4 : 12;
            for (std::size_t j = 0; j < ne; ++j) {
                const int a = mDim == 2 ? kMfQuadEdges[j][0] : kMfHexEdges[j][0];
                const int b = mDim == 2 ? kMfQuadEdges[j][1] : kMfHexEdges[j][1];
                const std::int64_t va = v[static_cast<std::size_t>(a)];
                const std::int64_t vb = v[static_cast<std::size_t>(b)];
                mPEdges[p].push_back(EdgeOf(va, vb));
                mPEdgeOr[p].push_back(va < vb ? 1 : -1);
            }
        }
    }
    mPFaces.assign(np, {});
    mPFaceOr.assign(np, {});
    if (mDim == 3) {
        for (std::size_t p = 0; p < np; ++p) {
            const auto& v = mPatches[p].mVertices;
            for (const auto& fv : kMfHexFaces) {
                std::array<std::int64_t, 4> verts{};
                for (std::size_t c = 0; c < 4; ++c)
                    verts[c] = v[static_cast<std::size_t>(fv[c])];
                std::array<std::int64_t, 4> key = verts;
                std::sort(key.begin(), key.end());
                const auto [it, fresh] = mFaceIndex.emplace(key, mFaceVerts.size());
                if (fresh) {
                    mFaceVerts.push_back(verts);
                    mPFaceOr[p].push_back(0);
                } else {
                    mPFaceOr[p].push_back(
                        mf_quad_orientation(mFaceVerts[it->second].data(), verts.data()));
                }
                mPFaces[p].push_back(it->second);
            }
        }
    }
    BoundaryPatches();
    KnotVectors();
}

// FinalizeTopology and CheckBdrElementOrientation: without a boundary
// section, the faces of one patch become the boundary (attribute 1); a
// boundary patch is turned to run as the face does in the first patch holding
// it.
void MfNurbs::BoundaryPatches() {
    using Face = std::vector<std::int64_t>;
    std::map<Face, std::pair<Face, int>> stored;  // sorted -> (first patch's order, count)
    std::vector<Face> order;
    for (const MfElement& el : mPatches) {
        const auto& v = el.mVertices;
        std::vector<Face> faces;
        if (mDim == 1) {
            faces = {{v[0]}, {v[1]}};
        } else if (mDim == 2) {
            for (const auto& e : kMfQuadEdges)
                faces.push_back(
                    {v[static_cast<std::size_t>(e[0])], v[static_cast<std::size_t>(e[1])]});
        } else {
            for (const auto& fv : kMfHexFaces) {
                Face f;
                for (int c : fv)
                    f.push_back(v[static_cast<std::size_t>(c)]);
                faces.push_back(f);
            }
        }
        for (const Face& f : faces) {
            Face key = f;
            std::sort(key.begin(), key.end());
            const auto [it, fresh] = stored.emplace(key, std::make_pair(f, 0));
            if (fresh)
                order.push_back(key);
            ++it->second.second;
        }
    }
    if (mBPatches.empty()) {
        if (mDim == 1)
            std::sort(order.begin(), order.end());  // 1-D faces are the vertices
        else if (mDim == 2)
            std::sort(order.begin(), order.end(), [&](const Face& rA, const Face& rB) {
                return EdgeOf(rA[0], rA[1]) < EdgeOf(rB[0], rB[1]);
            });
        for (const Face& k : order) {
            const auto& [verts, count] = stored.at(k);
            if (count != 1)
                continue;
            MfElement b;
            b.mAttribute = 1;
            b.mGeom = mf_nurbs_bdr_geom(mDim);
            b.mVertices = verts;
            b.mLine = 0;
            mBPatches.push_back(std::move(b));
        }
        return;
    }
    for (MfElement& b : mBPatches) {
        Face key = b.mVertices;
        std::sort(key.begin(), key.end());
        const auto it = stored.find(key);
        if (it == stored.end() || it->second.second != 1)
            continue;
        const Face& fv = it->second.first;
        auto& bv = b.mVertices;
        if (mDim == 2 && bv[0] != fv[0])
            std::swap(bv[0], bv[1]);
        else if (mDim == 3 && mf_quad_orientation(fv.data(), bv.data()) % 2)
            std::swap(bv[0], bv[2]);
    }
}

void MfNurbs::KnotVectors() {
    const std::size_t np = mPatches.size();
    if (mPatchForm) {
        std::int64_t nkv = 0;
        for (std::int64_t k : mEdgeToUkv)
            nkv = std::max(nkv, mf_unsign(k) + 1);
        std::vector<bool> have(static_cast<std::size_t>(nkv), false);
        mKvs.assign(static_cast<std::size_t>(nkv), MfKnotVector{});
        for (std::size_t p = 0; p < np; ++p) {
            const std::vector<int> kvdir = KvDir(p);
            const std::vector<std::size_t> dirs = DirEdges(p);
            for (std::size_t d = 0; d < dirs.size(); ++d) {
                const auto k = static_cast<std::size_t>(mf_unsign(mEdgeToUkv[dirs[d]]));
                if (have[k])
                    continue;
                const MfKnotVector& kv = mPatchData[p].mKvs[d];
                mKvs[k] = kvdir[d] == -1 ? kv.Flipped() : kv;
                have[k] = true;
            }
        }
        for (bool h : have)
            if (!h)
                Fail("a knot vector no patch defines");
    }
    for (std::int64_t k : mEdgeToUkv)
        if (static_cast<std::size_t>(mf_unsign(k)) >= mKvs.size())
            Fail("knot vector " + std::to_string(mf_unsign(k)) + " is not defined");
    mCompr.assign(np, {});
    for (std::size_t p = 0; p < np; ++p) {
        const std::vector<int> kvdir = KvDir(p);
        const std::vector<std::size_t> dirs = DirEdges(p);
        for (std::size_t d = 0; d < dirs.size(); ++d) {
            const MfKnotVector& kv = KvOfEdge(dirs[d]);
            mCompr[p].push_back(kvdir[d] == -1 ? kv.Flipped() : kv);
        }
    }
}

// Identify master edges and master faces from `vertex_to_knotspan`.
void MfNurbs::BuildNcMasters() {
    if (!mNcPatch || mVertexToKnotSpan.empty())
        return;
    const auto add_edge_vert = [&](std::int64_t A, std::int64_t B, std::int64_t Ks,
                                   std::int64_t Vert) {
        const std::size_t e = EdgeOf(A, B);
        const auto ne = static_cast<std::int64_t>(KvOfEdge(e).NumElements());
        const std::int64_t ks_canon = A < B ? Ks : ne - Ks;
        if (ks_canon <= 0 || ks_canon >= ne)
            Fail("vertex_to_knotspan knot span " + std::to_string(Ks) + " out of range for edge " +
                 std::to_string(A) + "-" + std::to_string(B));
        mMasterEdges.insert(e);
        mMasterEdgeVerts[e].emplace_back(ks_canon, Vert);
        mHangingVertices.insert(Vert);
    };
    if (mDim == 2) {
        for (const auto& row : mVertexToKnotSpan)
            add_edge_vert(row[2], row[3], row[1], row[0]);
    } else if (mDim == 3) {
        for (const auto& row : mVertexToKnotSpan) {
            const std::int64_t vert = row[0];
            const std::int64_t ks0 = row[1];
            const std::int64_t ks1 = row[2];
            std::array<std::int64_t, 4> pv = {row[3], row[4], row[5], row[6]};
            std::array<std::int64_t, 4> key = pv;
            std::sort(key.begin(), key.end());
            const auto it = mFaceIndex.find(key);
            if (it == mFaceIndex.end())
                Fail("vertex_to_knotspan parent face is not a face of the mesh");
            const std::size_t f = it->second;
            const auto& fv = mFaceVerts[f];
            const auto ne0 =
                static_cast<std::int64_t>(KvOfEdge(EdgeOf(fv[0], fv[1])).NumElements());
            const auto ne1 =
                static_cast<std::int64_t>(KvOfEdge(EdgeOf(fv[1], fv[2])).NumElements());
            const std::array<std::pair<std::int64_t, std::int64_t>, 4> corner_uv = {
                {{0, 0}, {ne0, 0}, {ne0, ne1}, {0, ne1}}};
            auto find_c = [&](std::int64_t V) -> std::size_t {
                for (std::size_t c = 0; c < 4; ++c)
                    if (fv[c] == V)
                        return c;
                Fail("vertex_to_knotspan parent face vertex mismatch");
            };
            const std::size_t c0 = find_c(pv[0]);
            const std::size_t c1 = find_c(pv[1]);
            const std::size_t c3 = find_c(pv[3]);
            const auto ne_pv0 =
                static_cast<std::int64_t>(KvOfEdge(EdgeOf(pv[0], pv[1])).NumElements());
            const auto ne_pv1 =
                static_cast<std::int64_t>(KvOfEdge(EdgeOf(pv[0], pv[3])).NumElements());
            const std::int64_t du0 = (corner_uv[c1].first - corner_uv[c0].first) / ne_pv0;
            const std::int64_t dw0 = (corner_uv[c1].second - corner_uv[c0].second) / ne_pv0;
            const std::int64_t du1 = (corner_uv[c3].first - corner_uv[c0].first) / ne_pv1;
            const std::int64_t dw1 = (corner_uv[c3].second - corner_uv[c0].second) / ne_pv1;
            const std::int64_t u = corner_uv[c0].first + ks0 * du0 + ks1 * du1;
            const std::int64_t w = corner_uv[c0].second + ks0 * dw0 + ks1 * dw1;
            if (u < 0 || u > ne0 || w < 0 || w > ne1)
                Fail("vertex_to_knotspan 3D knot span out of range");
            mMasterFaces.insert(f);
            mMasterFaceVerts[f][{u, w}] = vert;
            mHangingVertices.insert(vert);
            if (w == 0 && u > 0 && u < ne0)
                add_edge_vert(fv[0], fv[1], u, vert);
            else if (w == ne1 && u > 0 && u < ne0)
                add_edge_vert(fv[3], fv[2], u, vert);
            else if (u == 0 && w > 0 && w < ne1)
                add_edge_vert(fv[0], fv[3], w, vert);
            else if (u == ne0 && w > 0 && w < ne1)
                add_edge_vert(fv[1], fv[2], w, vert);
        }
    }
    for (auto& [e, vec] : mMasterEdgeVerts) {
        std::sort(vec.begin(), vec.end());
        vec.erase(std::unique(vec.begin(), vec.end()), vec.end());
    }
}

// NURBSExtension::GenerateOffsets (skipping master edges and master faces on NC-patch meshes).
void MfNurbs::Offsets() {
    for (int kind = 0; kind < 2; ++kind) {
        const auto count = [kind](const MfKnotVector& rKv) {
            return kind == 0 ? static_cast<std::int64_t>(rKv.NumElements()) - 1
                             : static_cast<std::int64_t>(rKv.mNumCp) - 2;
        };
        std::int64_t n = static_cast<std::int64_t>(mNumTopoVertices);
        mEOff[kind].clear();
        mFOff[kind].clear();
        mPOff[kind].clear();
        if (mDim > 1)
            for (std::size_t e = 0; e < mEdgeRows.size(); ++e) {
                mEOff[kind].push_back(n);
                if (mMasterEdges.count(e) == 0)
                    n += count(KvOfEdge(e));
            }
        for (std::size_t f = 0; f < mFaceVerts.size(); ++f) {
            mFOff[kind].push_back(n);
            if (mMasterFaces.count(f) == 0) {
                const auto& fv = mFaceVerts[f];
                n += count(KvOfEdge(EdgeOf(fv[0], fv[1]))) * count(KvOfEdge(EdgeOf(fv[1], fv[2])));
            }
        }
        for (std::size_t p = 0; p < mPatches.size(); ++p) {
            mPOff[kind].push_back(n);
            std::int64_t size = 1;
            for (std::size_t e : DirEdges(p))
                size *= count(KvOfEdge(e));
            n += size;
        }
        mTotal[kind] = n;
    }
}

// Resolve every interior mesh/space slot on master edges and master faces onto
// the hanging vertices, slave edges and slave faces that own them.
void MfNurbs::BuildNcSlots() {
    if (!mNcPatch || (mMasterEdges.empty() && mMasterFaces.empty()))
        return;
    const auto slot_count = [](const MfKnotVector& rKv, int Kind) {
        return Kind == 0 ? static_cast<std::int64_t>(rKv.NumElements()) - 1
                         : static_cast<std::int64_t>(rKv.mNumCp) - 2;
    };
    for (int kind = 0; kind < 2; ++kind) {
        mMasterEdgeSlots[kind].clear();
        mMasterFaceSlots[kind].clear();
        // 1. Master edges: concatenate [slave_0 interior, v_1, slave_1 interior, ...].
        for (std::size_t e : mMasterEdges) {
            const std::int64_t ev0 = std::min(mEdgeRows[e][1], mEdgeRows[e][2]);
            const std::int64_t ev1 = std::max(mEdgeRows[e][1], mEdgeRows[e][2]);
            const std::int64_t ne = static_cast<std::int64_t>(KvOfEdge(e).NumElements());
            const auto expected = static_cast<std::size_t>(slot_count(KvOfEdge(e), kind));
            std::vector<std::pair<std::int64_t, std::int64_t>> chain;
            chain.emplace_back(0, ev0);
            for (const auto& kv : mMasterEdgeVerts.at(e))
                chain.push_back(kv);
            chain.emplace_back(ne, ev1);
            std::vector<std::int64_t> slots;
            slots.reserve(expected);
            for (std::size_t s = 0; s + 1 < chain.size(); ++s) {
                const std::int64_t u = chain[s].second;
                const std::int64_t w = chain[s + 1].second;
                const auto it = mEdgeOf.find({std::min(u, w), std::max(u, w)});
                if (it == mEdgeOf.end())
                    Fail("missing slave edge " + std::to_string(u) + "-" + std::to_string(w) +
                         " on master edge " + std::to_string(ev0) + "-" + std::to_string(ev1));
                const std::size_t se = it->second;
                const int orient = u < w ? 1 : -1;
                const std::int64_t sc = slot_count(KvOfEdge(se), kind);
                for (std::int64_t i = 0; i < sc; ++i) {
                    const std::int64_t id = mEOff[kind][se] + mf_or1d(i, sc, orient);
                    slots.push_back(id);
                    if (kind == 0)
                        mHangingVertices.insert(id);
                }
                if (s + 2 < chain.size())
                    slots.push_back(w);
            }
            if (slots.size() != expected)
                Fail("master edge " + std::to_string(ev0) + "-" + std::to_string(ev1) +
                     " slot count mismatch (" + std::to_string(slots.size()) + " vs " +
                     std::to_string(expected) + ")");
            mMasterEdgeSlots[kind][e] = std::move(slots);
        }
        // 2. Master faces (3D): map (i, j) onto interior hanging vertices, interior
        //    slave edges and slave faces.
        for (std::size_t f : mMasterFaces) {
            const auto& fv = mFaceVerts[f];
            const std::size_t e0 = EdgeOf(fv[0], fv[1]);
            const std::size_t e1 = EdgeOf(fv[1], fv[2]);
            const auto ne0 = static_cast<std::int64_t>(KvOfEdge(e0).NumElements());
            const auto ne1 = static_cast<std::int64_t>(KvOfEdge(e1).NumElements());
            const std::int64_t b1 = slot_count(KvOfEdge(e0), kind);
            const std::int64_t b2 = slot_count(KvOfEdge(e1), kind);
            std::vector<std::int64_t> slots(static_cast<std::size_t>(b1 * b2), -1);

            // Grid of known topological vertices on face f, including its 4 corners.
            std::map<std::pair<std::int64_t, std::int64_t>, std::int64_t> grid =
                mMasterFaceVerts.at(f);
            grid[{0, 0}] = fv[0];
            grid[{ne0, 0}] = fv[1];
            grid[{ne0, ne1}] = fv[2];
            grid[{0, ne1}] = fv[3];

            // Compute cumulative slot coordinate for each knot-span index along u and w
            // (for mesh vertices, coord == ks; for higher-order space DOFs, use uniform
            // per-span CP spacing when order > 1).
            const std::int64_t step0 = (b1 + 1) / ne0;
            const std::int64_t step1 = (b2 + 1) / ne1;
            const auto to_slot0 = [step0](std::int64_t U) { return U * step0 - 1; };
            const auto to_slot1 = [step1](std::int64_t W) { return W * step1 - 1; };

            // Collect sorted unique u and w coordinates present on the face.
            std::vector<std::int64_t> us, ws;
            for (const auto& [uw, v] : grid) {
                us.push_back(uw.first);
                ws.push_back(uw.second);
            }
            std::sort(us.begin(), us.end());
            us.erase(std::unique(us.begin(), us.end()), us.end());
            std::sort(ws.begin(), ws.end());
            ws.erase(std::unique(ws.begin(), ws.end()), ws.end());

            // Place interior hanging vertices.
            for (const auto& [uw, v] : grid) {
                if (uw.first > 0 && uw.first < ne0 && uw.second > 0 && uw.second < ne1) {
                    const std::int64_t si = to_slot0(uw.first);
                    const std::int64_t sj = to_slot1(uw.second);
                    slots[static_cast<std::size_t>(si + sj * b1)] = v;
                }
            }
            // Place interior horizontal slave edges.
            for (std::int64_t w : ws) {
                if (w <= 0 || w >= ne1)
                    continue;
                const std::int64_t sj = to_slot1(w);
                std::vector<std::pair<std::int64_t, std::int64_t>> row;
                for (std::int64_t u : us) {
                    const auto it = grid.find({u, w});
                    if (it != grid.end())
                        row.emplace_back(u, it->second);
                }
                for (std::size_t s = 0; s + 1 < row.size(); ++s) {
                    const std::int64_t va = row[s].second, vb = row[s + 1].second;
                    const auto eit = mEdgeOf.find({std::min(va, vb), std::max(va, vb)});
                    if (eit == mEdgeOf.end() || mMasterEdges.count(eit->second) != 0)
                        continue;
                    const std::size_t se = eit->second;
                    const int orient = va < vb ? 1 : -1;
                    const std::int64_t sc = slot_count(KvOfEdge(se), kind);
                    const std::int64_t s0 = to_slot0(row[s].first) + 1;
                    for (std::int64_t i = 0; i < sc; ++i) {
                        const std::int64_t id = mEOff[kind][se] + mf_or1d(i, sc, orient);
                        slots[static_cast<std::size_t>((s0 + i) + sj * b1)] = id;
                        if (kind == 0)
                            mHangingVertices.insert(id);
                    }
                }
            }
            // Place interior vertical slave edges.
            for (std::int64_t u : us) {
                if (u <= 0 || u >= ne0)
                    continue;
                const std::int64_t si = to_slot0(u);
                std::vector<std::pair<std::int64_t, std::int64_t>> col;
                for (std::int64_t w : ws) {
                    const auto it = grid.find({u, w});
                    if (it != grid.end())
                        col.emplace_back(w, it->second);
                }
                for (std::size_t s = 0; s + 1 < col.size(); ++s) {
                    const std::int64_t va = col[s].second, vb = col[s + 1].second;
                    const auto eit = mEdgeOf.find({std::min(va, vb), std::max(va, vb)});
                    if (eit == mEdgeOf.end() || mMasterEdges.count(eit->second) != 0)
                        continue;
                    const std::size_t se = eit->second;
                    const int orient = va < vb ? 1 : -1;
                    const std::int64_t sc = slot_count(KvOfEdge(se), kind);
                    const std::int64_t s0 = to_slot1(col[s].first) + 1;
                    for (std::int64_t j = 0; j < sc; ++j) {
                        const std::int64_t id = mEOff[kind][se] + mf_or1d(j, sc, orient);
                        slots[static_cast<std::size_t>(si + (s0 + j) * b1)] = id;
                        if (kind == 0)
                            mHangingVertices.insert(id);
                    }
                }
            }
            // Place slave faces whose 4 corners lie on the grid.
            for (std::size_t i0 = 0; i0 + 1 < us.size(); ++i0)
                for (std::size_t j0 = 0; j0 + 1 < ws.size(); ++j0) {
                    const std::int64_t u0 = us[i0], u1 = us[i0 + 1];
                    const std::int64_t w0 = ws[j0], w1 = ws[j0 + 1];
                    const auto i00 = grid.find({u0, w0});
                    const auto i10 = grid.find({u1, w0});
                    const auto i11 = grid.find({u1, w1});
                    const auto i01 = grid.find({u0, w1});
                    if (i00 == grid.end() || i10 == grid.end() || i11 == grid.end() ||
                        i01 == grid.end())
                        continue;
                    std::array<std::int64_t, 4> sv = {i00->second, i10->second, i11->second,
                                                      i01->second};
                    std::array<std::int64_t, 4> skey = sv;
                    std::sort(skey.begin(), skey.end());
                    const auto fit = mFaceIndex.find(skey);
                    if (fit == mFaceIndex.end() || mMasterFaces.count(fit->second) != 0)
                        continue;
                    const std::size_t sf = fit->second;
                    const int ori = mf_quad_orientation(mFaceVerts[sf].data(), sv.data());
                    const std::int64_t sb1 = slot_count(KvOfEdge(EdgeOf(sv[0], sv[1])), kind);
                    const std::int64_t sb2 = slot_count(KvOfEdge(EdgeOf(sv[1], sv[2])), kind);
                    const std::int64_t s0 = to_slot0(u0) + 1;
                    const std::int64_t t0 = to_slot1(w0) + 1;
                    for (std::int64_t jj = 0; jj < sb2; ++jj)
                        for (std::int64_t ii = 0; ii < sb1; ++ii) {
                            const std::int64_t id =
                                mFOff[kind][sf] + mf_or2d(ii, jj, sb1, sb2, ori);
                            slots[static_cast<std::size_t>((s0 + ii) + (t0 + jj) * b1)] = id;
                            if (kind == 0)
                                mHangingVertices.insert(id);
                        }
                }
            for (std::int64_t id : slots)
                if (id < 0)
                    Fail("unresolved slot on 3D master face " + std::to_string(f));
            mMasterFaceSlots[kind][f] = std::move(slots);
        }
    }
}

MfPatchMap MfNurbs::PatchMap(std::size_t P, bool Space) const {
    const int kind = Space ? 1 : 0;
    MfPatchMap m;
    m.mVerts = mPatches[P].mVertices;
    for (std::size_t d = 0; d < mCompr[P].size(); ++d) {
        const MfKnotVector& kv = mCompr[P][d];
        m.mN[d] = Space ? static_cast<std::int64_t>(kv.mNumCp) - 2
                        : static_cast<std::int64_t>(kv.NumElements()) - 1;
    }
    if (mDim > 1) {
        for (std::size_t e : mPEdges[P]) {
            m.mEdges.push_back(mEOff[kind][e]);
            const auto it = mMasterEdgeSlots[kind].find(e);
            m.mEdgeMaps.push_back(it != mMasterEdgeSlots[kind].end() ? &it->second : nullptr);
        }
        m.mOEdge = mPEdgeOr[P];
    }
    if (mDim == 3) {
        for (std::size_t f : mPFaces[P]) {
            m.mFaces.push_back(mFOff[kind][f]);
            const auto it = mMasterFaceSlots[kind].find(f);
            m.mFaceMaps.push_back(it != mMasterFaceSlots[kind].end() ? &it->second : nullptr);
        }
        m.mOFace = mPFaceOr[P];
    }
    m.mPOffset = mPOff[kind][P];
    m.mOPatch = 0;
    return m;
}

// SetBdrPatchVertexMap: the map, the knot-vector orientations and the knot
// vectors of boundary patch B.
MfPatchMap MfNurbs::BdrPatchMap(std::size_t B, std::vector<int>& rOkv,
                                std::vector<const MfKnotVector*>& rKvs) const {
    MfPatchMap m;
    m.mVerts = mBPatches[B].mVertices;
    rOkv.clear();
    rKvs.clear();
    if (mDim == 1) {
        rOkv.push_back(1);
        return m;
    }
    const auto& v = m.mVerts;
    if (mDim == 2) {
        const std::size_t e = EdgeOf(v[0], v[1]);
        const int o = v[0] < v[1] ? 1 : -1;
        rKvs.push_back(&KvOfEdge(e));
        rOkv.push_back(mEdgeToUkv[e] >= 0 ? o : -o);
        m.mPOffset = mEOff[0][e];
        const auto it = mMasterEdgeSlots[0].find(e);
        if (it != mMasterEdgeSlots[0].end())
            m.mpPatchMap = &it->second;
        m.mN[0] = static_cast<std::int64_t>(KvOfEdge(e).NumElements()) - 1;
        m.mOPatch = o;
        return m;
    }
    std::vector<std::size_t> es;
    for (const auto& ed : kMfQuadEdges) {
        const std::int64_t a = v[static_cast<std::size_t>(ed[0])];
        const std::int64_t c = v[static_cast<std::size_t>(ed[1])];
        const std::size_t e = EdgeOf(a, c);
        es.push_back(e);
        m.mOEdge.push_back(a < c ? 1 : -1);
        m.mEdges.push_back(mEOff[0][e]);
        const auto eit = mMasterEdgeSlots[0].find(e);
        m.mEdgeMaps.push_back(eit != mMasterEdgeSlots[0].end() ? &eit->second : nullptr);
    }
    for (std::size_t d = 0; d < 2; ++d) {
        rKvs.push_back(&KvOfEdge(es[d]));
        rOkv.push_back(mEdgeToUkv[es[d]] >= 0 ? m.mOEdge[d] : -m.mOEdge[d]);
        m.mN[d] = static_cast<std::int64_t>(rKvs.back()->NumElements()) - 1;
    }
    std::array<std::int64_t, 4> key = {v[0], v[1], v[2], v[3]};
    std::sort(key.begin(), key.end());
    const auto it = mFaceIndex.find(key);
    if (it == mFaceIndex.end())
        Fail("a boundary patch is not a face of the mesh");
    m.mOPatch = mf_quad_orientation(mFaceVerts[it->second].data(), v.data());
    m.mPOffset = mFOff[0][it->second];
    const auto fit = mMasterFaceSlots[0].find(it->second);
    if (fit != mMasterFaceSlots[0].end())
        m.mpPatchMap = &fit->second;
    return m;
}

std::vector<MfNurbsElement> MfNurbs::Elements() const {
    std::vector<MfNurbsElement> out;
    const int geom = mf_nurbs_geom(mDim);
    for (std::size_t p = 0; p < mPatches.size(); ++p) {
        const MfPatchMap m = PatchMap(p, false);
        const auto& kvs = mCompr[p];
        const std::int64_t nx = static_cast<std::int64_t>(kvs[0].NumElements());
        const std::int64_t ny = mDim > 1 ? static_cast<std::int64_t>(kvs[1].NumElements()) : 1;
        const std::int64_t nz = mDim > 2 ? static_cast<std::int64_t>(kvs[2].NumElements()) : 1;
        for (std::int64_t k = 0; k < nz; ++k)
            for (std::int64_t j = 0; j < ny; ++j)
                for (std::int64_t i = 0; i < nx; ++i) {
                    MfNurbsElement el;
                    el.mPatch = p;
                    el.mSpan[0] = i;
                    el.mSpan[1] = j;
                    el.mSpan[2] = k;
                    el.mElement.mAttribute = mPatches[p].mAttribute;
                    el.mElement.mGeom = geom;
                    el.mElement.mLine = mPatches[p].mLine;
                    auto& v = el.mElement.mVertices;
                    if (mDim == 1) {
                        v = {m(i), m(i + 1)};
                    } else if (mDim == 2) {
                        v = {m(i, j), m(i + 1, j), m(i + 1, j + 1), m(i, j + 1)};
                    } else {
                        v = {m(i, j, k),
                             m(i + 1, j, k),
                             m(i + 1, j + 1, k),
                             m(i, j + 1, k),
                             m(i, j, k + 1),
                             m(i + 1, j, k + 1),
                             m(i + 1, j + 1, k + 1),
                             m(i, j + 1, k + 1)};
                    }
                    out.push_back(std::move(el));
                }
    }
    return out;
}

// The boundary elements; `pPatchOf` gets each one's boundary patch.
std::vector<MfElement> MfNurbs::Boundary(std::vector<std::int64_t>* pPatchOf) const {
    std::vector<MfElement> out;
    const int geom = mf_nurbs_bdr_geom(mDim);
    std::vector<int> okv;
    std::vector<const MfKnotVector*> kvs;
    for (std::size_t b = 0; b < mBPatches.size(); ++b) {
        if (pPatchOf)
            pPatchOf->resize(out.size(), static_cast<std::int64_t>(b) - 1);
        const MfPatchMap m = BdrPatchMap(b, okv, kvs);
        MfElement el;
        el.mAttribute = mBPatches[b].mAttribute;
        el.mGeom = geom;
        el.mLine = mBPatches[b].mLine;
        if (mDim == 1) {
            el.mVertices = {m(0)};
            out.push_back(el);
        } else if (mDim == 2) {
            const std::int64_t nx = static_cast<std::int64_t>(kvs[0]->NumElements());
            for (std::int64_t i = 0; i < nx; ++i) {
                const std::int64_t ii = okv[0] >= 0 ? i : nx - 1 - i;
                el.mVertices = {m(ii), m(ii + 1)};
                out.push_back(el);
            }
        } else {
            const std::int64_t nx = static_cast<std::int64_t>(kvs[0]->NumElements());
            const std::int64_t ny = static_cast<std::int64_t>(kvs[1]->NumElements());
            for (std::int64_t j = 0; j < ny; ++j) {
                const std::int64_t jj = okv[1] >= 0 ? j : ny - 1 - j;
                for (std::int64_t i = 0; i < nx; ++i) {
                    const std::int64_t ii = okv[0] >= 0 ? i : nx - 1 - i;
                    el.mVertices = {m(ii, jj), m(ii + 1, jj), m(ii + 1, jj + 1), m(ii, jj + 1)};
                    out.push_back(el);
                }
            }
        }
    }
    if (pPatchOf)
        pPatchOf->resize(out.size(), static_cast<std::int64_t>(mBPatches.size()) - 1);
    return out;
}

// The weights and Cartesian control points (NumDofs x SpaceDim) in MFEM's
// global numbering.
void MfNurbs::ControlPoints(std::vector<double>& rWeights, std::vector<double>& rXyz,
                            int& rSpaceDim) const {
    const auto ndofs = static_cast<std::size_t>(NumDofs());
    if (mPatchForm) {
        rSpaceDim = mPatchData[0].mSpaceDim;
        const auto sd = static_cast<std::size_t>(rSpaceDim);
        rWeights.assign(ndofs, std::numeric_limits<double>::quiet_NaN());
        rXyz.assign(ndofs * sd, std::numeric_limits<double>::quiet_NaN());
        for (std::size_t p = 0; p < mPatchData.size(); ++p) {
            const MfNurbsPatchData& pd = mPatchData[p];
            if (pd.mSpaceDim != rSpaceDim)
                Fail("patches of different dimensions");
            std::int64_t n[3] = {1, 1, 1};
            for (std::size_t d = 0; d < pd.mKvs.size(); ++d) {
                if (pd.mKvs[d].mNumCp != mCompr[p][d].mNumCp)
                    Fail("a patch disagrees with its knot vectors");
                n[d] = static_cast<std::int64_t>(pd.mKvs[d].mNumCp);
            }
            const MfPatchMap m = PatchMap(p, true);
            std::size_t t = 0;
            for (std::int64_t k = 0; k < n[2]; ++k)
                for (std::int64_t j = 0; j < n[1]; ++j)
                    for (std::int64_t i = 0; i < n[0]; ++i, ++t) {
                        const std::int64_t idx[3] = {i, j, k};
                        const auto g = static_cast<std::size_t>(m.At(idx, mDim));
                        const double* cp = pd.mCps.data() + t * (sd + 1);
                        rWeights[g] = cp[sd];
                        for (std::size_t c = 0; c < sd; ++c)
                            rXyz[g * sd + c] = cp[c] / cp[sd];
                    }
        }
        return;
    }
    if (!mHasNodes)
        Fail("no control points");
    const auto vdim = static_cast<std::size_t>(mSpace.mVDim);
    if (mNodes.size() != ndofs * vdim)
        Fail(std::to_string(mNodes.size()) + " node values for " + std::to_string(ndofs) +
             " control points of dimension " + std::to_string(vdim));
    rSpaceDim = mSpace.mVDim;
    rXyz.resize(ndofs * vdim);
    for (std::size_t g = 0; g < ndofs; ++g)
        for (std::size_t c = 0; c < vdim; ++c)
            rXyz[g * vdim + c] = mf_value(mNodes, mSpace, ndofs, g, c);
    rWeights = mWeights.empty() ? std::vector<double>(ndofs, 1.0) : mWeights;
}

// rTable (NumDofs x NumComp) at the reference points of a knot-span element:
// the rational (NURBS) interpolant, NumComp values per point into rOut.
void MfNurbs::Evaluate(const std::vector<double>& rWeights, const std::vector<double>& rTable,
                       std::size_t NumComp, const MfNurbsElement& rEl,
                       const std::vector<std::array<double, 3>>& rRefs,
                       std::vector<double>& rOut) const {
    const auto& kvs = mCompr[rEl.mPatch];
    const MfPatchMap m = PatchMap(rEl.mPatch, true);
    const std::size_t dim = kvs.size();
    rOut.assign(rRefs.size() * NumComp, 0.0);
    std::vector<double> basis[3];
    std::int64_t first[3] = {0, 0, 0};
    std::int64_t n[3] = {1, 1, 1};
    std::vector<double> num(NumComp);
    for (std::size_t t = 0; t < rRefs.size(); ++t) {
        for (std::size_t d = 0; d < dim; ++d) {
            const std::size_t s = kvs[d].mSpans[static_cast<std::size_t>(rEl.mSpan[d])];
            first[d] = static_cast<std::int64_t>(s) - kvs[d].mOrder;
            n[d] = kvs[d].mOrder + 1;
            kvs[d].Basis(s, rRefs[t][d], basis[d]);
        }
        std::fill(num.begin(), num.end(), 0.0);
        double den = 0.0;
        for (std::int64_t c = 0; c < n[2]; ++c)
            for (std::int64_t b = 0; b < n[1]; ++b)
                for (std::int64_t a = 0; a < n[0]; ++a) {
                    const std::int64_t ab[3] = {a, b, c};
                    double w = 1.0;
                    std::int64_t cp[3] = {0, 0, 0};
                    for (std::size_t d = 0; d < dim; ++d) {
                        w *= basis[d][static_cast<std::size_t>(ab[d])];
                        cp[d] = first[d] + ab[d];
                    }
                    const auto g = static_cast<std::size_t>(m.At(cp, static_cast<int>(dim)));
                    const double nw = w * rWeights[g];
                    for (std::size_t k = 0; k < NumComp; ++k)
                        num[k] += nw * rTable[g * NumComp + k];
                    den += nw;
                }
        for (std::size_t k = 0; k < NumComp; ++k)
            rOut[t * NumComp + k] = num[k] / den;
    }
}

// Skips v1.1's refinement and spacing sections after the knot vectors.
void mf_nurbs_skip_spacing(MfLexer& rLex) {
    if (!rLex.AtEnd() && rLex.Peek().mText == "refinements") {
        rLex.Next("refinements");
        rLex.Reals();
    }
    if (!rLex.AtEnd() && rLex.Peek().mText == "knotvector_refinements") {
        rLex.Next("knotvector_refinements");
        rLex.Reals();
    }
    if (rLex.AtEnd() || rLex.Peek().mText != "spacing")
        return;
    rLex.Next("spacing");
    const std::int64_t n = rLex.Int("a spacing count");
    for (std::int64_t k = 0; k < n; ++k) {
        rLex.Int("a knot vector");
        rLex.Int("a spacing type");
        const std::int64_t ni = rLex.Int("a parameter count");
        const std::int64_t nr = rLex.Int("a parameter count");
        for (std::int64_t i = 0; i < ni; ++i)
            rLex.Int("a parameter");
        for (std::int64_t i = 0; i < nr; ++i)
            rLex.Real("a parameter");
    }
}

MfNurbs mf_parse_nurbs(MfLexer& rLex, const std::string& rPath, bool V11, bool NcPatch = false) {
    MfNurbs n;
    n.mPath = rPath;
    n.mNcPatch = NcPatch;
    const auto section = [&](const char* pName) {
        const MfToken& t = rLex.Next(pName);
        if (t.mText != pName)
            rLex.Fail(std::string("expected '") + pName + "', found '" + t.mText + "'", t.mLine);
    };
    section("dimension");
    const std::int64_t d = rLex.Int("a dimension");
    if (d < 1 || d > 3)
        rLex.Fail("dimension " + std::to_string(d) + " (1, 2 or 3)", rLex.Line());
    n.mDim = static_cast<int>(d);
    section("elements");
    if (NcPatch) {
        const std::int64_t nel = rLex.Int("a patch count");
        if (nel < 0)
            rLex.Fail("negative patch count", rLex.Line());
        const auto nvert = std::size_t{1} << static_cast<std::size_t>(n.mDim);
        for (std::int64_t e = 0; e < nel; ++e) {
            const std::size_t line = rLex.Line();
            (void)rLex.Int("a patch rank");
            MfElement el;
            el.mLine = line;
            el.mAttribute = rLex.Int("a patch attribute");
            el.mGeom = static_cast<int>(rLex.Int("a patch geometry"));
            const std::int64_t ref_type = rLex.Int("a refinement type");
            if (ref_type != 0)
                rLex.Fail("refined NC-patch element trees (ref_type=" + std::to_string(ref_type) +
                              ") are not supported",
                          line);
            el.mVertices.reserve(nvert);
            for (std::size_t v = 0; v < nvert; ++v)
                el.mVertices.push_back(rLex.Int("a vertex"));
            n.mPatches.push_back(std::move(el));
        }
    } else {
        n.mPatches = mf_read_elements(rLex, "patch");
    }
    section("boundary");
    n.mBPatches = mf_read_elements(rLex, "boundary patch");
    for (const MfElement& el : n.mPatches)
        if (el.mGeom != mf_nurbs_geom(n.mDim))
            rLex.Fail("a patch of geometry " + std::to_string(el.mGeom) + " in a " +
                          std::to_string(n.mDim) + "-D mesh",
                      el.mLine);
    for (const MfElement& el : n.mBPatches)
        if (el.mGeom != mf_nurbs_bdr_geom(n.mDim))
            rLex.Fail("a boundary patch of geometry " + std::to_string(el.mGeom), el.mLine);
    if (NcPatch) {
        if (!rLex.AtEnd() && rLex.Peek().mText == "vertex_to_knotspan") {
            rLex.Next("vertex_to_knotspan");
            const std::int64_t nvk = rLex.Int("a vertex_to_knotspan count");
            if (nvk < 0)
                rLex.Fail("negative vertex_to_knotspan count", rLex.Line());
            const std::size_t cols = n.mDim == 3 ? 7 : 4;
            n.mVertexToKnotSpan.reserve(static_cast<std::size_t>(nvk));
            for (std::int64_t i = 0; i < nvk; ++i) {
                std::vector<std::int64_t> row(cols);
                for (std::size_t c = 0; c < cols; ++c)
                    row[c] = rLex.Int("a vertex_to_knotspan entry");
                n.mVertexToKnotSpan.push_back(std::move(row));
            }
        }
        const MfToken& vt = rLex.Next("'coordinates' or 'vertices'");
        if (vt.mText == "coordinates") {
            const std::int64_t nv = rLex.Int("a vertex count");
            const std::int64_t sd = rLex.Int("a space dimension");
            if (nv < 0 || sd < 1 || sd > 3)
                rLex.Fail("bad coordinates header", vt.mLine);
            n.mNumTopoVertices = static_cast<std::size_t>(nv);
            n.mNcSpaceDim = static_cast<int>(sd);
            n.mNcCoords.reserve(std::min(static_cast<std::size_t>(nv * sd), rLex.Remaining()));
            for (std::int64_t k = 0; k < nv * sd; ++k)
                n.mNcCoords.push_back(rLex.Real("a coordinate"));
        } else if (vt.mText == "vertices") {
            const std::int64_t nv = rLex.Int("a vertex count");
            if (nv < 0)
                rLex.Fail("negative vertex count", vt.mLine);
            n.mNumTopoVertices = static_cast<std::size_t>(nv);
        } else {
            rLex.Fail("expected 'coordinates' or 'vertices', found '" + vt.mText + "'", vt.mLine);
        }
        section("edges");
        const std::int64_t ne = rLex.Int("an edge count");
        for (std::int64_t e = 0; e < ne; ++e) {
            std::array<std::int64_t, 3> row{};
            row[0] = rLex.Int("a knot vector");
            row[1] = rLex.Int("a vertex");
            row[2] = rLex.Int("a vertex");
            n.mEdgeRows.push_back(row);
        }
    } else {
        section("edges");
        const std::int64_t ne = rLex.Int("an edge count");
        for (std::int64_t e = 0; e < ne; ++e) {
            std::array<std::int64_t, 3> row{};
            row[0] = rLex.Int("a knot vector");
            row[1] = rLex.Int("a vertex");
            row[2] = rLex.Int("a vertex");
            n.mEdgeRows.push_back(row);
        }
        section("vertices");
        const std::int64_t nv = rLex.Int("a vertex count");
        if (nv < 0)
            rLex.Fail("negative vertex count", rLex.Line());
        n.mNumTopoVertices = static_cast<std::size_t>(nv);
    }
    const auto nv = static_cast<std::int64_t>(n.mNumTopoVertices);
    for (const auto* list : {&n.mPatches, &n.mBPatches})
        for (const MfElement& el : *list)
            for (std::int64_t v : el.mVertices)
                if (v < 0 || v >= nv)
                    rLex.Fail("vertex out of range (" + std::to_string(nv) + " vertices)",
                              el.mLine);
    for (const auto& r : n.mEdgeRows)
        if (r[0] < 0 || r[1] < 0 || r[2] < 0 || r[1] >= nv || r[2] >= nv)
            rLex.Fail("bad edge row", rLex.Line());
    if (n.mEdgeRows.empty() && n.mDim > 1)
        throw ReadError("MFEM NURBS mesh: " + rPath +
                        " has no edges section (edges MFEM derives itself are not supported)");
    const MfToken& t = rLex.Next("'knotvectors' or 'patches'");
    if (t.mText == "knotvectors") {
        const std::int64_t nk = rLex.Int("a count");
        for (std::int64_t k = 0; k < nk; ++k)
            n.mKvs.push_back(mf_read_knot(rLex));
        if (V11 || NcPatch)
            mf_nurbs_skip_spacing(rLex);
    } else if (t.mText == "patches") {
        n.mPatchForm = true;
        for (std::size_t p = 0; p < n.mPatches.size(); ++p) {
            MfNurbsPatchData pd;
            section("knotvectors");
            const std::int64_t nk = rLex.Int("a count");
            for (std::int64_t k = 0; k < nk; ++k)
                pd.mKvs.push_back(mf_read_knot(rLex));
            if (static_cast<int>(pd.mKvs.size()) != n.mDim)
                rLex.Fail("a patch with " + std::to_string(pd.mKvs.size()) + " knot vectors",
                          t.mLine);
            section("dimension");
            const std::int64_t sd = rLex.Int("a space dimension");
            if (sd < 1 || sd > 3)
                rLex.Fail("space dimension " + std::to_string(sd), rLex.Line());
            pd.mSpaceDim = static_cast<int>(sd);
            const MfToken& cpt = rLex.Next("control points");
            if (cpt.mText != "controlpoints" && cpt.mText != "controlpoints_homogeneous" &&
                cpt.mText != "controlpoints_cartesian")
                rLex.Fail("expected control points, found '" + cpt.mText + "'", cpt.mLine);
            const bool cartesian = cpt.mText == "controlpoints_cartesian";
            std::size_t count = 1;
            for (const MfKnotVector& kv : pd.mKvs)
                count *= kv.mNumCp;
            const auto w = static_cast<std::size_t>(sd) + 1;
            pd.mCps.reserve(std::min(count * w, rLex.Remaining()));
            for (std::size_t k = 0; k < count * w; ++k)
                pd.mCps.push_back(rLex.Real("a coordinate"));
            if (cartesian)
                for (std::size_t k = 0; k < count; ++k)
                    for (std::size_t c = 0; c + 1 < w; ++c)
                        pd.mCps[k * w + c] *= pd.mCps[k * w + w - 1];
            n.mPatchData.push_back(std::move(pd));
        }
    } else {
        rLex.Fail("expected 'knotvectors' or 'patches', found '" + t.mText + "'", t.mLine);
    }
    n.Topology();
    n.BuildNcMasters();
    n.Offsets();
    n.BuildNcSlots();
    while (!rLex.AtEnd()) {
        const MfToken& s = rLex.Next("a section");
        if (s.mText == "mesh_elements" || s.mText == "periodic") {
            throw ReadError("MFEM NURBS mesh: the '" + s.mText + "' section of " + rPath +
                            " is not supported");
        } else if (s.mText == "weights") {
            if (n.mPatchForm)
                rLex.Fail("weights in a mesh whose patches carry their own", s.mLine);
            for (std::int64_t k = 0; k < n.NumDofs(); ++k)
                n.mWeights.push_back(rLex.Real("a weight"));
        } else if (s.mText == "unitweights" || s.mText == "autoweights") {
            n.mWeights.assign(static_cast<std::size_t>(n.NumDofs()), 1.0);
        } else if (s.mText == "FiniteElementSpace" || (s.mText == "MFEM" && !rLex.AtEnd() &&
                                                       rLex.Peek().mText == "FiniteElementSpace")) {
            const bool versioned = s.mText == "MFEM";
            if (versioned) {
                rLex.Next("FiniteElementSpace");
                const MfToken& v = rLex.Next("a version");
                if (v.mText != "v1.0")
                    rLex.Fail("FiniteElementSpace version '" + v.mText + "'", v.mLine);
            }
            n.mSpace = mf_read_space_body(rLex, s.mLine);
            if (n.mSpace.mKind != MfSpace::Nurbs)
                rLex.Fail("NURBS mesh nodes outside a NURBS space", s.mLine);
            if (versioned)
                mf_read_space_end(rLex);
            n.mNodes = rLex.Reals();
            n.mHasNodes = true;
        } else if (s.mText == "mfem_mesh_end") {
            break;
        } else {
            rLex.Fail("unexpected '" + s.mText + "'", s.mLine);
        }
    }
    return n;
}

MfFile mf_parse(const std::string& rPath) {
    const std::string what = "MFEM mesh";
    MfLexer lex(what, mf_read_text(rPath, "MFEM mesh"));
    const std::string& header = lex.Header();
    if (header == "MFEM NC mesh v1.0" || header == "MFEM NC mesh v1.1")
        return mf_parse_nc(lex, rPath, header == "MFEM NC mesh v1.1");
    if (header.starts_with("MFEM NC mesh"))
        lex.Fail("non-conforming mesh version '" + header + "' is not supported", lex.HeaderLine());
    if (header == "MFEM NURBS mesh v1.0" || header == "MFEM NURBS mesh v1.1" ||
        header == "MFEM NURBS NC-patch mesh v1.0") {
        MfFile f;
        const bool nc = header == "MFEM NURBS NC-patch mesh v1.0";
        auto nurbs = std::make_shared<MfNurbs>(
            mf_parse_nurbs(lex, rPath, header == "MFEM NURBS mesh v1.1", nc));
        f.mDim = nurbs->mDim;
        f.mpNurbs = std::move(nurbs);
        return f;
    }
    if (header.starts_with("MFEM NURBS") || header.starts_with("MFEM INLINE"))
        lex.Fail("'" + header + "' meshes are not supported", lex.HeaderLine());
    if (header != "MFEM mesh v1.0" && header != "MFEM mesh v1.1" && header != "MFEM mesh v1.2" &&
        header != "MFEM mesh v1.3")
        lex.Fail("not an MFEM mesh (the first line is '" + header + "')", lex.HeaderLine());
    MfFile f;
    bool saw_vertices = false;
    while (!lex.AtEnd()) {
        const MfToken& t = lex.Next("a section");
        if (t.mText == "dimension") {
            const std::int64_t d = lex.Int("a dimension");
            if (d < 1 || d > 3)
                lex.Fail("dimension " + std::to_string(d) + " (1, 2 or 3)", t.mLine);
            f.mDim = static_cast<int>(d);
        } else if (t.mText == "elements") {
            f.mElements = mf_read_elements(lex, "element");
        } else if (t.mText == "boundary") {
            f.mBoundary = mf_read_elements(lex, "boundary element");
        } else if (t.mText == "attribute_sets") {
            f.mSets = mf_read_sets(lex);
        } else if (t.mText == "bdr_attribute_sets") {
            f.mBdrSets = mf_read_sets(lex);
        } else if (t.mText == "vertices") {
            saw_vertices = true;
            const std::int64_t nv = lex.Int("a vertex count");
            if (nv < 0)
                lex.Fail("negative vertex count", t.mLine);
            f.mNumVertices = static_cast<std::size_t>(nv);
            if (!lex.AtEnd() && lex.Peek().mText == "nodes") {
                lex.Next("nodes");
                f.mHasNodes = true;
                f.mNodesSpace = mf_read_space(lex);
                f.mNodes = lex.Reals();
                f.mSpaceDim = f.mNodesSpace.mVDim;
            } else {
                const std::int64_t sd = lex.Int("a space dimension");
                if (sd < 1 || sd > 3)
                    lex.Fail("space dimension " + std::to_string(sd) + " (1, 2 or 3)", t.mLine);
                f.mSpaceDim = static_cast<int>(sd);
                f.mCoords.reserve(
                    std::min(f.mNumVertices * static_cast<std::size_t>(sd), lex.Remaining()));
                for (std::size_t k = 0; k < f.mNumVertices * static_cast<std::size_t>(sd); ++k)
                    f.mCoords.push_back(lex.Real("a coordinate"));
            }
        } else if (t.mText == "vertex_parents" || t.mText == "coarse_elements") {
            // The legacy non-conforming layout: the leaf mesh, then how it
            // refines; read as its leaves.
            f.mNonConforming = true;
            const std::int64_t n = lex.Int("a count");
            for (std::int64_t k = 0; k < n; ++k) {
                const std::size_t line = lex.Line();
                while (!lex.AtEnd() && lex.Line() == line)
                    lex.Next("a value");
            }
        } else if (t.mText == "mfem_serial_mesh_end") {
            mf_read_groups(lex, f);
            break;
        } else if (t.mText == "mfem_mesh_end") {
            break;
        } else {
            lex.Fail("unexpected '" + t.mText + "'", t.mLine);
        }
    }
    if (f.mDim < 0)
        throw ReadError("MFEM mesh: no dimension section in " + rPath);
    if (!saw_vertices)
        throw ReadError("MFEM mesh: no vertices section in " + rPath);
    for (const auto* list : {&f.mElements, &f.mBoundary})
        for (const MfElement& el : *list)
            for (std::int64_t v : el.mVertices)
                if (static_cast<std::size_t>(v) >= f.mNumVertices)
                    lex.Fail("vertex " + std::to_string(v) + " out of range (" +
                                 std::to_string(f.mNumVertices) + " vertices)",
                             el.mLine);
    return f;
}

MfGridData mf_parse_gf(const MfemGridFunction& rGf) {
    MfLexer lex("MFEM grid function", "\n" + mf_read_text(rGf.mPath, "MFEM grid function"));
    // The lexer took the first line as a header; a grid function has none, so
    // it was prefixed with an empty line and the header is "FiniteElementSpace"
    // (or the versioned form MFEM writes for NURBS spaces).
    MfGridData g;
    g.mName = rGf.mName;
    const bool versioned = lex.Header() == "MFEM FiniteElementSpace v1.0";
    if (lex.Header() != "FiniteElementSpace" && !versioned)
        throw ReadError("MFEM grid function: '" + rGf.mPath +
                        "' does not start with FiniteElementSpace (variable-order spaces are "
                        "not supported)");
    g.mSpace = mf_read_space_body(lex, 1);
    if (versioned)
        mf_read_space_end(lex);
    g.mValues = lex.Reals();
    if (!lex.AtEnd())
        lex.Fail("unexpected '" + lex.Peek().mText + "'", lex.Line());
    return g;
}

NDArray mf_entries(const std::vector<std::int64_t>& rIds) {
    NDArray a(DType::Int64, {rIds.size()});
    std::copy(rIds.begin(), rIds.end(), a.As<std::int64_t>());
    return a;
}

// Cell regions from the element and boundary attributes and the attribute
// sets: `rCellAttr`/`rCellIsBoundary` per global cell.
void mf_add_regions(Mesh& rMesh, const MfFile& rF, const std::vector<std::int64_t>& rCellAttr,
                    const std::vector<bool>& rCellIsBoundary) {
    const int dim = rF.mDim;
    std::map<std::pair<bool, std::int64_t>, std::vector<std::int64_t>> by_attr;
    for (std::size_t g = 0; g < rCellAttr.size(); ++g)
        by_attr[{rCellIsBoundary[g], rCellAttr[g]}].push_back(static_cast<std::int64_t>(g));
    for (const auto& [key, ids] : by_attr) {
        const bool bdr = key.first;
        rMesh.AddRegion(Region((bdr ? "boundary_" : "attribute_") + std::to_string(key.second),
                               RegionKind::Cell, bdr ? dim - 1 : dim, key.second, mf_entries(ids)));
    }
    auto add_sets = [&](const std::vector<MfAttributeSet>& rSets, bool Bdr) {
        for (const MfAttributeSet& s : rSets) {
            std::vector<std::int64_t> ids;
            for (std::int64_t a : s.mAttributes) {
                const auto it = by_attr.find({Bdr, a});
                if (it != by_attr.end())
                    ids.insert(ids.end(), it->second.begin(), it->second.end());
            }
            rMesh.AddRegion(
                Region(s.mName, RegionKind::Cell, Bdr ? dim - 1 : dim, -1, mf_entries(ids)));
        }
    };
    add_sets(rF.mSets, false);
    add_sets(rF.mBdrSets, true);
}

// --- NURBS meshes read: sampled at their cells' lattices --------------------------

namespace {

// The rows of `rTable` (`Cols` per control point, MFEM's global numbering) over
// patch P's own control lattice, direction 0 fastest: what the `patches` form
// would list.
NDArray mf_nurbs_gather(const MfNurbs& rN, std::size_t P, const std::vector<double>& rTable,
                        std::size_t Cols) {
    const auto& kvs = rN.mCompr[P];
    std::int64_t n[3] = {1, 1, 1};
    for (std::size_t d = 0; d < kvs.size(); ++d)
        n[d] = static_cast<std::int64_t>(kvs[d].mNumCp);
    const MfPatchMap m = rN.PatchMap(P, true);
    NDArray out(DType::Float64, {static_cast<std::size_t>(n[0] * n[1] * n[2]), Cols});
    double* dst = out.As<double>();
    for (std::int64_t k = 0; k < n[2]; ++k)
        for (std::int64_t j = 0; j < n[1]; ++j)
            for (std::int64_t i = 0; i < n[0]; ++i, dst += Cols) {
                const std::int64_t idx[3] = {i, j, k};
                const auto g = static_cast<std::size_t>(m.At(idx, rN.mDim));
                std::copy(rTable.begin() + static_cast<std::ptrdiff_t>(g * Cols),
                          rTable.begin() + static_cast<std::ptrdiff_t>((g + 1) * Cols), dst);
            }
    return out;
}

// An Int64 `(Rows, Cols)` array from MFEM rows of vertices.
NDArray mf_nurbs_rows(const std::vector<MfElement>& rRows, std::size_t Cols) {
    NDArray out(DType::Int64, {rRows.size(), Cols});
    for (std::size_t r = 0; r < rRows.size(); ++r)
        for (std::size_t c = 0; c < Cols; ++c)
            out.As<std::int64_t>()[r * Cols + c] = rRows[r].mVertices[c];
    return out;
}

// The side channel of a sampled NURBS mesh: per patch its degrees, knot
// vectors, control net, weights and field control values; the patch topology;
// each element cell's patch and knot span, each boundary cell's patch.
NurbsInfo mf_nurbs_info(const MfNurbs& rN, const std::vector<double>& rWeights,
                        const std::vector<double>& rXyz, std::size_t SpaceDim,
                        const std::vector<std::string>& rNames,
                        const std::vector<std::vector<double>>& rTables,
                        const std::vector<std::size_t>& rComponents,
                        const std::vector<MfNurbsElement>& rElements,
                        const std::vector<std::int64_t>& rBdrPatch) {
    NurbsInfo info;
    for (std::size_t p = 0; p < rN.mPatches.size(); ++p) {
        NurbsPatch patch;
        for (const MfKnotVector& kv : rN.mCompr[p]) {
            patch.mDegrees.push_back(kv.mOrder);
            patch.mKnots.push_back(kv.mKnots);
        }
        patch.mControlPoints = mf_nurbs_gather(rN, p, rXyz, SpaceDim);
        NDArray w = mf_nurbs_gather(rN, p, rWeights, 1);
        w.Reshape({w.Size()});
        patch.mWeights = std::move(w);
        for (std::size_t k = 0; k < rTables.size(); ++k)
            patch.mFields.push_back(mf_nurbs_gather(rN, p, rTables[k], rComponents[k]));
        info.mPatches.push_back(std::move(patch));
    }
    info.mFieldNames = rNames;
    const auto d = static_cast<std::size_t>(rN.mDim);
    NurbsTopology& t = info.mTopology;
    t.mDimension = rN.mDim;
    t.mNumVertices = static_cast<std::int64_t>(rN.mNumTopoVertices);
    t.mPatchVertices = mf_nurbs_rows(rN.mPatches, std::size_t{1} << d);
    t.mBoundaryVertices = mf_nurbs_rows(rN.mBPatches, std::size_t{1} << (d - 1));
    t.mPatchAttributes = NDArray(DType::Int64, {rN.mPatches.size()});
    for (std::size_t p = 0; p < rN.mPatches.size(); ++p)
        t.mPatchAttributes.As<std::int64_t>()[p] = rN.mPatches[p].mAttribute;
    t.mBoundaryAttributes = NDArray(DType::Int64, {rN.mBPatches.size()});
    for (std::size_t b = 0; b < rN.mBPatches.size(); ++b)
        t.mBoundaryAttributes.As<std::int64_t>()[b] = rN.mBPatches[b].mAttribute;
    t.mEdges = NDArray(DType::Int64, {rN.mEdgeRows.size(), 3});
    for (std::size_t e = 0; e < rN.mEdgeRows.size(); ++e)
        for (std::size_t c = 0; c < 3; ++c)
            t.mEdges.As<std::int64_t>()[e * 3 + c] = rN.mEdgeRows[e][c];
    info.mCellPatch = NDArray(DType::Int64, {rElements.size()});
    info.mCellSpan = NDArray(DType::Int64, {rElements.size(), 3});
    for (std::size_t e = 0; e < rElements.size(); ++e) {
        info.mCellPatch.As<std::int64_t>()[e] = static_cast<std::int64_t>(rElements[e].mPatch);
        for (std::size_t c = 0; c < 3; ++c)
            info.mCellSpan.As<std::int64_t>()[e * 3 + c] = rElements[e].mSpan[c];
    }
    info.mBoundaryCellPatch = NDArray(DType::Int64, {rBdrPatch.size()});
    std::copy(rBdrPatch.begin(), rBdrPatch.end(), info.mBoundaryCellPatch.As<std::int64_t>());
    if (rN.mNcPatch) {
        NurbsPatchTopology pt;
        const std::size_t cols = rN.mDim == 3 ? 7 : 4;
        pt.mVertexToKnotSpan = NDArray(DType::Int64, {rN.mVertexToKnotSpan.size(), cols});
        for (std::size_t i = 0; i < rN.mVertexToKnotSpan.size(); ++i)
            for (std::size_t c = 0; c < cols; ++c)
                pt.mVertexToKnotSpan.As<std::int64_t>()[i * cols + c] = rN.mVertexToKnotSpan[i][c];
        if (!rN.mNcCoords.empty() && rN.mNcSpaceDim > 0) {
            const auto sd = static_cast<std::size_t>(rN.mNcSpaceDim);
            pt.mCoordinates = NDArray(DType::Float64, {rN.mNcCoords.size() / sd, sd});
            std::copy(rN.mNcCoords.begin(), rN.mNcCoords.end(), pt.mCoordinates.As<double>());
        }
        info.mPatchTopology = std::move(pt);
    }
    return info;
}

}  // namespace

// A NURBS mesh as its knot-span elements: VTK Lagrange cells (or linear and
// quadratic ones) of the highest knot-vector order, their nodes the rational
// patch geometry at the cell's lattice; NURBS grid functions on the mesh's own
// space the same way, element-wise ones as cell data. `rGfs` are parsed and
// already sorted into those two kinds; `pInfo`, when given, gets the patches.
Mesh mf_sample_nurbs(const MfNurbs& rN, const std::vector<MfGridData>& rGfs,
                     const std::string& rPath, NurbsInfo* pInfo) {
    const std::vector<MfNurbsElement> elements = rN.Elements();
    std::vector<double> weights, xyz;
    int sdim = 0;
    rN.ControlPoints(weights, xyz, sdim);
    int order = 1;
    for (const auto& row : rN.mCompr)
        for (const MfKnotVector& kv : row)
            order = std::max(order, kv.mOrder);
    std::vector<std::vector<double>> tables;  // NURBS grid functions, dof-major
    std::vector<std::string> names;
    std::vector<std::size_t> components = {static_cast<std::size_t>(sdim)};
    const auto ndofs = static_cast<std::size_t>(rN.NumDofs());
    for (const MfGridData& g : rGfs) {
        if (g.mSpace.mKind != MfSpace::Nurbs)
            continue;
        const auto vdim = static_cast<std::size_t>(g.mSpace.mVDim);
        std::vector<double> t(ndofs * vdim);
        for (std::size_t d = 0; d < ndofs; ++d)
            for (std::size_t c = 0; c < vdim; ++c)
                t[d * vdim + c] = mf_value(g.mValues, g.mSpace, ndofs, d, c);
        tables.push_back(std::move(t));
        names.push_back(g.mName);
        components.push_back(vdim);
    }
    MfFile f;
    f.mDim = rN.mDim;
    f.mSpaceDim = sdim;
    f.mNumVertices = static_cast<std::size_t>(rN.NumVertices());
    for (const MfNurbsElement& el : elements)
        f.mElements.push_back(el.mElement);
    std::vector<std::int64_t> bdr_patch;
    f.mBoundary = rN.Boundary(&bdr_patch);

    const lagrange::Shape shape = mf_shape(mf_nurbs_geom(rN.mDim));
    std::vector<std::array<double, 3>> refs;
    for (const auto& ijk : lagrange::vtk_lattice(shape, order))
        refs.push_back({static_cast<double>(ijk[0]) / order, static_cast<double>(ijk[1]) / order,
                        static_cast<double>(ijk[2]) / order});
    std::vector<const std::vector<double>*> nurbs_tables;  // the coordinates, then each field
    nurbs_tables.push_back(&xyz);
    for (const auto& t : tables)
        nurbs_tables.push_back(&t);

    MfPart part;
    part.mpF = &f;
    for (const MfGridData& g : rGfs)
        part.mGfs.push_back(&g);
    part.mGlobal.resize(f.mNumVertices);
    for (std::size_t v = 0; v < f.mNumVertices; ++v)
        part.mGlobal[v] = static_cast<std::int64_t>(v);
    part.mEvalComponents = components;
    part.mEval = [&](std::size_t E, std::vector<std::vector<double>>& rOut) {
        rOut.resize(nurbs_tables.size());
        for (std::size_t k = 0; k < nurbs_tables.size(); ++k)
            rN.Evaluate(weights, *nurbs_tables[k], components[k], elements[E], refs, rOut[k]);
    };
    Mesh mesh = mf_read_parts({part}, f.mNumVertices, order, false, rPath);
    if (!rN.mHangingVertices.empty()) {
        const std::size_t npts = mesh.NumPoints();
        NDArray flags = NDArray::Uninit(DType::Int64, {npts, std::size_t{1}});
        auto* dst = flags.As<std::int64_t>();
        std::fill(dst, dst + npts, std::int64_t{0});
        for (std::int64_t v : rN.mHangingVertices)
            if (v >= 0 && static_cast<std::size_t>(v) < npts)
                dst[static_cast<std::size_t>(v)] = 1;
        mesh.AddPointData("refine:hanging", std::move(flags));
    }
    if (pInfo)
        *pInfo = mf_nurbs_info(rN, weights, xyz, static_cast<std::size_t>(sdim), names, tables,
                               std::vector<std::size_t>(components.begin() + 1, components.end()),
                               elements, bdr_patch);
    return mesh;
}

// The grid functions a NURBS mesh reads with it: NURBS ones on its own space
// and element-wise ones; any other is skipped with a warning.
Mesh mf_read_nurbs(const MfNurbs& rN, const std::vector<MfemGridFunction>& rGridFunctions,
                   const std::string& rPath, NurbsInfo* pInfo) {
    std::vector<MfGridData> gfs;
    const auto ndofs = static_cast<std::size_t>(rN.NumDofs());
    for (const MfemGridFunction& gf : rGridFunctions) {
        MfGridData g = mf_parse_gf(gf);
        const auto vdim = static_cast<std::size_t>(g.mSpace.mVDim);
        if ((g.mSpace.mKind == MfSpace::Nurbs && g.mValues.size() == ndofs * vdim) ||
            ((g.mSpace.mKind == MfSpace::L2 || g.mSpace.mKind == MfSpace::L2T1) &&
             g.mSpace.mOrder == 0)) {
            gfs.push_back(std::move(g));
        } else {
            log::warn(
                "MFEM grid function '{}': the '{}' space is not the NURBS mesh's own nor "
                "element-wise; skipped",
                gf.mPath, g.mSpace.mCollection);
        }
    }
    return mf_sample_nurbs(rN, gfs, rPath, pInfo);
}

}  // namespace meshioplusplus::detail::mfem_detail
