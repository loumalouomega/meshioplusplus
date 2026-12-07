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
#include <filesystem>
#include <functional>
#include <initializer_list>
#include <ios>
#include <iterator>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/hash_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"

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

// NURBSExtension::GenerateOffsets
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
                n += count(KvOfEdge(e));
            }
        for (const auto& fv : mFaceVerts) {
            mFOff[kind].push_back(n);
            n += count(KvOfEdge(EdgeOf(fv[0], fv[1]))) * count(KvOfEdge(EdgeOf(fv[1], fv[2])));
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
        for (std::size_t e : mPEdges[P])
            m.mEdges.push_back(mEOff[kind][e]);
        m.mOEdge = mPEdgeOr[P];
    }
    if (mDim == 3) {
        for (std::size_t f : mPFaces[P])
            m.mFaces.push_back(mFOff[kind][f]);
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
        m.mN[0] = static_cast<std::int64_t>(KvOfEdge(e).NumElements()) - 1;
        m.mOPatch = o;
        return m;
    }
    std::vector<std::size_t> es;
    for (const auto& ed : kMfQuadEdges) {
        const std::int64_t a = v[static_cast<std::size_t>(ed[0])];
        const std::int64_t c = v[static_cast<std::size_t>(ed[1])];
        es.push_back(EdgeOf(a, c));
        m.mOEdge.push_back(a < c ? 1 : -1);
        m.mEdges.push_back(mEOff[0][es.back()]);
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

MfNurbs mf_parse_nurbs(MfLexer& rLex, const std::string& rPath, bool V11) {
    MfNurbs n;
    n.mPath = rPath;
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
    n.mPatches = mf_read_elements(rLex, "patch");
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
    for (const auto* list : {&n.mPatches, &n.mBPatches})
        for (const MfElement& el : *list)
            for (std::int64_t v : el.mVertices)
                if (v >= nv)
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
        if (V11)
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
            pd.mCps.reserve(count * w);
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
    n.Offsets();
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
    if (header == "MFEM NURBS mesh v1.0" || header == "MFEM NURBS mesh v1.1") {
        MfFile f;
        auto nurbs =
            std::make_shared<MfNurbs>(mf_parse_nurbs(lex, rPath, header == "MFEM NURBS mesh v1.1"));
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
                f.mCoords.reserve(f.mNumVertices * static_cast<std::size_t>(sd));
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


}  // namespace meshioplusplus::detail::mfem_detail
