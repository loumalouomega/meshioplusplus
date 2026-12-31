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
// Tetrahedral <-> polyhedral conversion: the median dual (`tet_to_poly`) and
// simplexify with exact-tetrahedron recognition (`poly_to_tet`) -- see
// operations/tet_poly.hpp for the contract.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/data_plumbing.hpp"
#include "../detail/simplexify.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/union_find.hpp"
#include "../detail/voronoi_clip.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/fem_kernels.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kTpPrefix = "meshio++: tet_to_poly: ";
constexpr double kTpPi = std::numbers::pi;

using TpEdge = std::pair<std::int64_t, std::int64_t>;

TpEdge tp_edge(std::int64_t a, std::int64_t b) {
    return a < b ? TpEdge{a, b} : TpEdge{b, a};
}

/// Everything the per-vertex construction reads, built once.
struct TpContext {
    const detail::GlobalFaces* mpFaces = nullptr;
    std::size_t mNumPoints = 0;
    std::vector<std::size_t> mBlockOf;                  // compact tet -> input block
    std::vector<std::int64_t> mTetNodes;                // 4 per compact tet
    std::vector<std::int64_t> mTetFaceId;               // 4 global face ids per tet
    std::vector<std::array<std::int64_t, 3>> mTetRing;  // 4 rings per tet, wound outward
    std::vector<std::int64_t> mVertTetStart;            // CSR vertex -> tets (ascending)
    std::vector<std::int64_t> mVertTets;
    std::vector<std::int64_t> mFaceTag;  // face -> input triangle block, or -1
    std::vector<TpEdge> mMidEdges;       // sorted: edges that get a midpoint
    const double* mpXyz = nullptr;       // points as float64, 3 per point
    double mCosFeature = 1.0;

    std::int64_t MidPoint(std::int64_t a, std::int64_t b) const {
        const TpEdge e = tp_edge(a, b);
        const auto it = std::lower_bound(mMidEdges.begin(), mMidEdges.end(), e);
        if (it == mMidEdges.end() || *it != e)
            throw std::logic_error(std::string(kTpPrefix) + "missing boundary edge midpoint");
        return static_cast<std::int64_t>(mNumPoints) + (it - mMidEdges.begin());
    }
    std::int64_t FacePoint(std::int64_t f) const {
        return static_cast<std::int64_t>(mNumPoints + mMidEdges.size()) + f;
    }
    std::int64_t TetPoint(std::int64_t t) const {
        return static_cast<std::int64_t>(mNumPoints + mMidEdges.size() + mpFaces->NumFaces()) + t;
    }
    /// The tet on the other side of face @p f from tet @p t; -1 on the boundary.
    std::int64_t Across(std::int64_t f, std::int64_t t) const {
        const auto uf = static_cast<std::size_t>(f);
        return mpFaces->mOwner[uf] == t ? mpFaces->mNeighbour[uf] : mpFaces->mOwner[uf];
    }
    /// True when both sides of @p f are tets of the same block.
    bool Interior(std::int64_t f) const {
        const auto uf = static_cast<std::size_t>(f);
        const std::int64_t nb = mpFaces->mNeighbour[uf];
        return nb >= 0 && mBlockOf[static_cast<std::size_t>(mpFaces->mOwner[uf])] ==
                              mBlockOf[static_cast<std::size_t>(nb)];
    }
    /// Local face @p k of tet @p t: its global id and its ring, wound outward
    /// in the mesh's one consistent orientation.
    std::int64_t FaceId(std::int64_t t, int k) const {
        return mTetFaceId[4 * static_cast<std::size_t>(t) + static_cast<std::size_t>(k)];
    }
    const std::array<std::int64_t, 3>& Ring(std::int64_t t, int k) const {
        return mTetRing[4 * static_cast<std::size_t>(t) + static_cast<std::size_t>(k)];
    }
};

bool tp_contains(const std::array<std::int64_t, 3>& rTri, std::int64_t v) {
    return rTri[0] == v || rTri[1] == v || rTri[2] == v;
}

/// True when the cyclic triangle @p rTri traverses the directed edge v -> w.
bool tp_has_directed(const std::array<std::int64_t, 3>& rTri, std::int64_t v, std::int64_t w) {
    for (int k = 0; k < 3; ++k)
        if (rTri[static_cast<std::size_t>(k)] == v &&
            rTri[static_cast<std::size_t>((k + 1) % 3)] == w)
            return true;
    return false;
}

/// A boundary triangle around the vertex, wound outward from the component's
/// side and rotated so the vertex comes first: (v, a, b).
struct TpBoundaryTri {
    std::int64_t mFace = 0;
    std::int64_t mA = 0;
    std::int64_t mB = 0;
    std::int64_t mKind = -1;  // block on the other side, or -1 = mesh boundary
    std::int64_t mTag = -1;   // input triangle block, or -1
    std::int64_t mNext = -1;  // local index of the next triangle around v
    std::int64_t mPrev = -1;
    std::array<double, 3> mNormal{0.0, 0.0, 0.0};
};

/// The dual cells and boundary polygons of one chunk of vertices, flat: every
/// array is cumulative (`*End` entries), so a record's range starts where the
/// previous record's ended and nothing is allocated per cell or polygon.
struct TpArena {
    // Cells.
    std::vector<std::size_t> mCellBlock;
    std::vector<std::int64_t> mCellNumBoundaryFaces;
    std::vector<std::int64_t> mCellFaceEnd;  // into mFaceNodeEnd
    std::vector<std::int64_t> mCellTetEnd;   // into mTets
    std::vector<std::int64_t> mFaceNodeEnd;  // into mNodes
    std::vector<std::int64_t> mNodes;
    std::vector<std::int64_t> mTets;  // compact ids, ascending per cell
    // Boundary polygons.
    std::vector<std::size_t> mPolyTag;
    std::vector<std::int64_t> mPolyRingEnd;  // into mRing
    std::vector<std::int64_t> mPolyFaceEnd;  // into mFaces
    std::vector<std::int64_t> mRing;
    std::vector<std::int64_t> mFaces;  // the input triangles each polygon covers
    // Per vertex of the chunk: cumulative cell and polygon counts.
    std::vector<std::int64_t> mVertCellEnd;
    std::vector<std::int64_t> mVertPolyEnd;
};

/// Per-chunk scratch of tp_build_vertex, cleared and reused across vertices.
struct TpScratch {
    struct Cand {
        std::int64_t mTet;
        std::int64_t mCcw;
        std::int64_t mCw;
        bool mSeen;
    };
    std::vector<std::size_t> mParent;
    std::vector<std::int64_t> mCompOfRoot;
    std::vector<std::size_t> mCompOf;
    std::vector<std::size_t> mCompStart;
    std::vector<std::size_t> mMembers;
    std::vector<std::int64_t> mCellTets;
    std::vector<TpBoundaryTri> mBts;
    std::vector<std::int64_t> mOthers;
    std::vector<Cand> mCands;
    std::vector<std::int64_t> mRing;
    std::vector<char> mVisited;
    std::vector<char> mCut;
    std::vector<std::size_t> mSeq;
    std::vector<std::size_t> mRun;
};

std::array<double, 3> tp_unit_normal(const TpContext& rCtx, std::int64_t v, std::int64_t a,
                                     std::int64_t b) {
    const double* p = rCtx.mpXyz + 3 * v;
    const double* q = rCtx.mpXyz + 3 * a;
    const double* r = rCtx.mpXyz + 3 * b;
    const double u[3] = {q[0] - p[0], q[1] - p[1], q[2] - p[2]};
    const double w[3] = {r[0] - p[0], r[1] - p[1], r[2] - p[2]};
    auto n = detail::MathUtils::Cross(u, w);
    const double len = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (len > 0.0)
        for (double& c : n)
            c /= len;
    return n;
}

/// Signed volume of the tet over the four point ids @p pN (connectivity order).
double tp_signed_volume(const double* pXyz, const std::int64_t* pN) {
    const auto point = [&](int K) {
        const double* p = pXyz + 3 * pN[K];
        return detail::Vec3{p[0], p[1], p[2]};
    };
    return detail::tet_volume(point(0), point(1), point(2), point(3));
}

/// Find-with-path-halving over a small local forest.
/// Build every dual cell (and destined boundary polygon) around vertex @p v.
void tp_build_vertex(const TpContext& rCtx, std::int64_t v, TpScratch& rS, TpArena& rOut) {
    struct Finish {
        TpArena& mOut;
        ~Finish() {
            mOut.mVertCellEnd.push_back(static_cast<std::int64_t>(mOut.mCellBlock.size()));
            mOut.mVertPolyEnd.push_back(static_cast<std::int64_t>(mOut.mPolyTag.size()));
        }
    } finish{rOut};
    const auto uv = static_cast<std::size_t>(v);
    const std::int64_t* tets = rCtx.mVertTets.data() + rCtx.mVertTetStart[uv];
    const std::size_t ntets =
        static_cast<std::size_t>(rCtx.mVertTetStart[uv + 1] - rCtx.mVertTetStart[uv]);
    if (ntets == 0)
        return;
    auto local_of = [&](std::int64_t t) -> std::size_t {
        const std::int64_t* it = std::lower_bound(tets, tets + ntets, t);
        if (it == tets + ntets || *it != t)
            throw std::logic_error(std::string(kTpPrefix) + "tet adjacency out of step");
        return static_cast<std::size_t>(it - tets);
    };

    // Components: tets around v joined through faces at v interior to a block;
    // the smaller root wins, so a root is its component's smallest local index.
    std::vector<std::size_t>& parent = rS.mParent;
    parent.resize(ntets);
    for (std::size_t i = 0; i < ntets; ++i)
        parent[i] = i;
    for (std::size_t i = 0; i < ntets; ++i) {
        const std::int64_t t = tets[i];
        for (int k = 0; k < 4; ++k) {
            const std::int64_t f = rCtx.FaceId(t, k);
            if (!tp_contains(rCtx.Ring(t, k), v) || !rCtx.Interior(f))
                continue;
            const std::size_t j = local_of(rCtx.Across(f, t));
            const std::size_t ra = detail::UnionFind<std::size_t>::FindIn(parent, i);
            const std::size_t rb = detail::UnionFind<std::size_t>::FindIn(parent, j);
            if (ra == rb)
                continue;
            if (ra < rb)
                parent[rb] = ra;
            else
                parent[ra] = rb;
        }
    }
    // Walking i upward meets the components in ascending order of their
    // smallest tet; members are scattered flat in ascending i.
    std::vector<std::int64_t>& comp_of_root = rS.mCompOfRoot;
    std::vector<std::size_t>& comp_of = rS.mCompOf;
    std::vector<std::size_t>& comp_start = rS.mCompStart;
    comp_of_root.assign(ntets, -1);
    comp_of.resize(ntets);
    comp_start.assign(1, 0);
    for (std::size_t i = 0; i < ntets; ++i) {
        const std::size_t r = detail::UnionFind<std::size_t>::FindIn(parent, i);
        if (comp_of_root[r] < 0) {
            comp_of_root[r] = static_cast<std::int64_t>(comp_start.size() - 1);
            comp_start.push_back(0);
        }
        const auto c = static_cast<std::size_t>(comp_of_root[r]);
        comp_of[i] = c;
        ++comp_start[c + 1];
    }
    for (std::size_t c = 0; c + 1 < comp_start.size(); ++c)
        comp_start[c + 1] += comp_start[c];
    std::vector<std::size_t>& members_flat = rS.mMembers;
    members_flat.resize(ntets);
    {
        std::vector<std::size_t>& fill = rS.mRun;  // borrowed as a cursor table
        fill.assign(comp_start.begin(), comp_start.end() - 1);
        for (std::size_t i = 0; i < ntets; ++i)
            members_flat[fill[comp_of[i]]++] = i;
    }

    std::vector<std::int64_t>& ring = rS.mRing;
    for (std::size_t comp = 0; comp + 1 < comp_start.size(); ++comp) {
        const std::size_t* members = members_flat.data() + comp_start[comp];
        const std::size_t nmembers = comp_start[comp + 1] - comp_start[comp];
        std::vector<std::int64_t>& cell_tets = rS.mCellTets;
        cell_tets.clear();
        const std::int64_t t0 = tets[members[0]];
        const std::size_t cell_block = rCtx.mBlockOf[static_cast<std::size_t>(t0)];
        std::int64_t num_boundary_faces = 0;
        for (std::size_t m = 0; m < nmembers; ++m)
            cell_tets.push_back(tets[members[m]]);
        auto add_face = [&](const std::vector<std::int64_t>& rRing) {
            rOut.mNodes.insert(rOut.mNodes.end(), rRing.begin(), rRing.end());
            rOut.mFaceNodeEnd.push_back(static_cast<std::int64_t>(rOut.mNodes.size()));
        };

        // The boundary triangles of this component at v.
        std::vector<TpBoundaryTri>& bts = rS.mBts;
        bts.clear();
        auto bt_of_face = [&](std::int64_t f) -> std::int64_t {
            for (std::size_t k = 0; k < bts.size(); ++k)
                if (bts[k].mFace == f)
                    return static_cast<std::int64_t>(k);
            return -1;
        };
        std::vector<std::int64_t>& others = rS.mOthers;  // the w of every edge (v, w)
        others.clear();
        for (const std::int64_t t : cell_tets) {
            for (int k = 0; k < 4; ++k) {
                const std::int64_t n =
                    rCtx.mTetNodes[4 * static_cast<std::size_t>(t) + static_cast<std::size_t>(k)];
                if (n != v)
                    others.push_back(n);
                const std::int64_t f = rCtx.FaceId(t, k);
                const std::array<std::int64_t, 3>& tri = rCtx.Ring(t, k);
                if (!tp_contains(tri, v) || rCtx.Interior(f))
                    continue;
                TpBoundaryTri bt;
                bt.mFace = f;
                const int at = tri[0] == v ? 0 : (tri[1] == v ? 1 : 2);
                bt.mA = tri[static_cast<std::size_t>((at + 1) % 3)];
                bt.mB = tri[static_cast<std::size_t>((at + 2) % 3)];
                const std::int64_t other = rCtx.Across(f, t);
                bt.mKind =
                    other < 0
                        ? -1
                        : static_cast<std::int64_t>(rCtx.mBlockOf[static_cast<std::size_t>(other)]);
                bt.mTag = rCtx.mFaceTag[static_cast<std::size_t>(f)];
                bt.mNormal = tp_unit_normal(rCtx, v, bt.mA, bt.mB);
                bts.push_back(bt);
            }
        }
        std::sort(others.begin(), others.end());
        others.erase(std::unique(others.begin(), others.end()), others.end());

        // --- interior faces: one per fan of tets around each edge (v, w) ---
        for (const std::int64_t w : others) {
            // Each candidate tet's two faces through (v, w): the one its outward
            // winding traverses v -> w (counter-clockwise about v -> w) and the
            // one traversing w -> v.
            using Cand = TpScratch::Cand;
            std::vector<Cand>& cands = rS.mCands;
            cands.clear();
            for (const std::int64_t t : cell_tets) {
                const std::int64_t* tn = rCtx.mTetNodes.data() + 4 * static_cast<std::size_t>(t);
                if (tn[0] != w && tn[1] != w && tn[2] != w && tn[3] != w)
                    continue;
                Cand c{t, -1, -1, false};
                for (int k = 0; k < 4; ++k) {
                    const std::array<std::int64_t, 3>& tri = rCtx.Ring(t, k);
                    if (tp_has_directed(tri, v, w))
                        c.mCcw = rCtx.FaceId(t, k);
                    else if (tp_has_directed(tri, w, v))
                        c.mCw = rCtx.FaceId(t, k);
                }
                if (c.mCcw < 0 || c.mCw < 0)
                    throw std::logic_error(std::string(kTpPrefix) + "tetrahedron face winding");
                cands.push_back(c);
            }
            auto cand_of = [&](std::int64_t t) -> Cand& {
                for (Cand& c : cands)
                    if (c.mTet == t)
                        return c;
                throw std::logic_error(std::string(kTpPrefix) + "fan left its component");
            };
            // Open fans first: from a tet whose clockwise face is a boundary.
            for (Cand& start : cands) {
                if (start.mSeen || rCtx.Interior(start.mCw))
                    continue;
                ring.clear();
                ring.push_back(rCtx.FacePoint(start.mCw));
                Cand* cur = &start;
                for (std::size_t guard = 0; guard <= cands.size(); ++guard) {
                    cur->mSeen = true;
                    ring.push_back(rCtx.TetPoint(cur->mTet));
                    ring.push_back(rCtx.FacePoint(cur->mCcw));
                    if (!rCtx.Interior(cur->mCcw)) {
                        const std::int64_t s = bt_of_face(start.mCw);
                        const std::int64_t e = bt_of_face(cur->mCcw);
                        if (s >= 0 && e >= 0) {
                            bts[static_cast<std::size_t>(s)].mNext = e;
                            bts[static_cast<std::size_t>(e)].mPrev = s;
                        }
                        break;
                    }
                    cur = &cand_of(rCtx.Across(cur->mCcw, cur->mTet));
                }
                ring.push_back(rCtx.MidPoint(v, w));
                add_face(ring);
            }
            // Then the closed fans that remain.
            for (Cand& start : cands) {
                if (start.mSeen)
                    continue;
                ring.clear();
                Cand* cur = &start;
                for (std::size_t guard = 0; guard <= cands.size(); ++guard) {
                    cur->mSeen = true;
                    ring.push_back(rCtx.TetPoint(cur->mTet));
                    ring.push_back(rCtx.FacePoint(cur->mCcw));
                    cur = &cand_of(rCtx.Across(cur->mCcw, cur->mTet));
                    if (cur->mSeen)
                        break;
                }
                add_face(ring);
            }
        }

        // --- boundary faces: runs of boundary quads around v ---
        std::vector<char>& visited = rS.mVisited;
        visited.assign(bts.size(), 0);
        auto brk = [&](const TpBoundaryTri& rX, const TpBoundaryTri& rY) {
            if (rX.mKind != rY.mKind || rX.mTag != rY.mTag)
                return true;
            const double d = rX.mNormal[0] * rY.mNormal[0] + rX.mNormal[1] * rY.mNormal[1] +
                             rX.mNormal[2] * rY.mNormal[2];
            return d < rCtx.mCosFeature;
        };
        auto emit_run = [&](const std::vector<std::size_t>& rRun, bool Closed) {
            ring.clear();
            if (!Closed)
                ring.push_back(v);
            for (const std::size_t k : rRun) {
                ring.push_back(rCtx.MidPoint(v, bts[k].mA));
                ring.push_back(rCtx.FacePoint(bts[k].mFace));
            }
            if (!Closed)
                ring.push_back(rCtx.MidPoint(v, bts[rRun.back()].mB));
            add_face(ring);
            ++num_boundary_faces;
            const TpBoundaryTri& first = bts[rRun.front()];
            if (first.mTag >= 0 &&
                (first.mKind < 0 || static_cast<std::int64_t>(cell_block) < first.mKind)) {
                rOut.mPolyTag.push_back(static_cast<std::size_t>(first.mTag));
                rOut.mRing.insert(rOut.mRing.end(), ring.begin(), ring.end());
                rOut.mPolyRingEnd.push_back(static_cast<std::int64_t>(rOut.mRing.size()));
                for (const std::size_t k : rRun)
                    rOut.mFaces.push_back(bts[k].mFace);
                rOut.mPolyFaceEnd.push_back(static_cast<std::int64_t>(rOut.mFaces.size()));
            }
        };
        auto emit_sequence = [&](const std::vector<std::size_t>& rSeq, bool Cyclic) {
            const std::size_t n = rSeq.size();
            std::vector<char>& cut = rS.mCut;  // cut[k]: a break after rSeq[k]
            cut.assign(n, 0);
            bool any = !Cyclic;
            for (std::size_t k = 0; k + 1 < n || (Cyclic && k < n); ++k) {
                cut[k] = brk(bts[rSeq[k]], bts[rSeq[(k + 1) % n]]) ? 1 : 0;
                any = any || cut[k];
            }
            if (!any) {
                emit_run(rSeq, /*Closed=*/true);
                return;
            }
            // Start just after a break; a chain starts at its own first element.
            std::size_t start = 0;
            if (Cyclic) {
                while (!cut[start])
                    ++start;
                start = (start + 1) % n;
            }
            std::vector<std::size_t>& run = rS.mRun;
            run.clear();
            for (std::size_t s = 0; s < n; ++s) {
                const std::size_t k = (start + s) % n;
                run.push_back(rSeq[k]);
                if (s + 1 == n || cut[k]) {
                    emit_run(run, /*Closed=*/false);
                    run.clear();
                }
            }
        };
        std::vector<std::size_t>& seq = rS.mSeq;
        // Chains (a triangle with no predecessor) first, then the cycles.
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t k0 = 0; k0 < bts.size(); ++k0) {
                if (visited[k0] || (pass == 0 && bts[k0].mPrev >= 0))
                    continue;
                seq.clear();
                std::int64_t k = static_cast<std::int64_t>(k0);
                while (k >= 0 && !visited[static_cast<std::size_t>(k)]) {
                    visited[static_cast<std::size_t>(k)] = true;
                    seq.push_back(static_cast<std::size_t>(k));
                    k = bts[static_cast<std::size_t>(k)].mNext;
                }
                const bool cyclic = pass == 1 && k == static_cast<std::int64_t>(k0);
                emit_sequence(seq, cyclic);
            }
        }
        rOut.mCellBlock.push_back(cell_block);
        rOut.mCellNumBoundaryFaces.push_back(num_boundary_faces);
        rOut.mCellFaceEnd.push_back(static_cast<std::int64_t>(rOut.mFaceNodeEnd.size()));
        rOut.mTets.insert(rOut.mTets.end(), cell_tets.begin(), cell_tets.end());
        rOut.mCellTetEnd.push_back(static_cast<std::int64_t>(rOut.mTets.size()));
    }
}

/// |volume| of compact tet @p t.
double tp_tet_volume(const TpContext& rCtx, std::size_t t) {
    return std::abs(tp_signed_volume(rCtx.mpXyz, rCtx.mTetNodes.data() + 4 * t));
}

/// Area of global face @p f.
double tp_face_area(const TpContext& rCtx, std::size_t f) {
    const std::int64_t* n = rCtx.mpFaces->Face(f);
    const std::array<double, 3> raw = [&] {
        const double* p = rCtx.mpXyz + 3 * n[0];
        const double* q = rCtx.mpXyz + 3 * n[1];
        const double* r = rCtx.mpXyz + 3 * n[2];
        const double u[3] = {q[0] - p[0], q[1] - p[1], q[2] - p[2]};
        const double w[3] = {r[0] - p[0], r[1] - p[1], r[2] - p[2]};
        return detail::MathUtils::Cross(u, w);
    }();
    return 0.5 * std::sqrt(raw[0] * raw[0] + raw[1] * raw[1] + raw[2] * raw[2]);
}

bool tp_is_float(DType Dt) {
    return Dt == DType::Float32 || Dt == DType::Float64;
}

/// Reduce @p rSrc's rows over each output cell's members: a weighted mean for a
/// floating-point array, the heaviest member's row (ties: the first) otherwise.
/// @p rMembers is CSR over output cells of source rows, @p rWeights parallel.
NDArray tp_reduce_rows(const NDArray& rSrc, const std::vector<std::int64_t>& rStart,
                       const std::vector<std::int64_t>& rRows,
                       const std::vector<double>& rWeights) {
    const std::size_t nout = rStart.empty() ? 0 : rStart.size() - 1;
    const std::size_t in_rows = detail::rows(rSrc);
    const std::size_t ncomp = in_rows == 0 ? 0 : rSrc.Size() / in_rows;
    std::vector<std::size_t> shape = rSrc.Shape();
    shape[0] = nout;
    NDArray dst = NDArray::Uninit(rSrc.Dtype(), std::move(shape));
    if (tp_is_float(rSrc.Dtype())) {
        const detail::DoubleView src(rSrc);
        detail::DoubleSink sink(dst, 0, nout * ncomp);
        double* const vals = sink.Data();
        parallel_for(nout, [&](std::size_t c) {
            const auto b = static_cast<std::size_t>(rStart[c]);
            const auto e = static_cast<std::size_t>(rStart[c + 1]);
            double wsum = 0.0;
            for (std::size_t j = b; j < e; ++j)
                wsum += rWeights[j];
            for (std::size_t k = 0; k < ncomp; ++k) {
                double acc = 0.0;
                for (std::size_t j = b; j < e; ++j) {
                    const double wj = wsum > 0.0 ? rWeights[j] : 1.0;
                    acc += wj * src[static_cast<std::size_t>(rRows[j]) * ncomp + k];
                }
                const double denom = wsum > 0.0 ? wsum : static_cast<double>(e - b);
                vals[c * ncomp + k] = denom > 0.0 ? acc / denom : 0.0;
            }
        });
        sink.Commit();
    } else {
        const std::size_t row_bytes = in_rows == 0 ? 0 : rSrc.Nbytes() / in_rows;
        const std::byte* src = rSrc.Data();
        std::byte* out = dst.Data();
        parallel_for(nout, [&](std::size_t c) {
            const auto b = static_cast<std::size_t>(rStart[c]);
            const auto e = static_cast<std::size_t>(rStart[c + 1]);
            std::size_t best = b;
            for (std::size_t j = b + 1; j < e; ++j)
                if (rWeights[j] > rWeights[best])
                    best = j;
            if (b < e)
                std::memcpy(out + c * row_bytes,
                            src + static_cast<std::size_t>(rRows[best]) * row_bytes, row_bytes);
        });
    }
    return dst;
}

/// Gather rows of @p rSrc: output row i is source row @p rRows[i].
NDArray tp_gather_rows(const NDArray& rSrc, const std::vector<std::int64_t>& rRows) {
    const std::size_t in_rows = detail::rows(rSrc);
    std::vector<std::size_t> shape = rSrc.Shape();
    shape[0] = rRows.size();
    NDArray dst = NDArray::Uninit(rSrc.Dtype(), std::move(shape));
    const std::size_t row_bytes = in_rows == 0 ? 0 : rSrc.Nbytes() / in_rows;
    const std::byte* src = rSrc.Data();
    std::byte* out = dst.Data();
    parallel_for(rRows.size(), [&](std::size_t i) {
        std::memcpy(out + i * row_bytes, src + static_cast<std::size_t>(rRows[i]) * row_bytes,
                    row_bytes);
    });
    return dst;
}

/// One staged output block, with what its cell_data reduces over.
struct TpOutBlock {
    std::size_t mInBlock = 0;
    bool mIsPolygon = false;
    std::vector<std::int64_t> mFlat;
    std::vector<std::int64_t> mFaceStart{0};  // polygon: row offsets
    std::vector<std::int64_t> mCellStart{0};  // polyhedron: cell -> face offsets
    std::vector<std::int64_t> mVertex;        // per output cell
    std::vector<std::int64_t> mMemberStart{0};
    std::vector<std::int64_t> mMemberRow;  // source row in mInBlock
    std::vector<double> mMemberWeight;
    std::size_t NumCells() const { return mVertex.size(); }
};

/// The faces between the regions (tetra blocks) and at the outside, and the
/// clipped Voronoi cells of the vertices.
detail::VoronoiClipCells tp_voronoi(const TpContext& rCtx, const TetToPolyOptions& rOptions,
                                    std::vector<std::int64_t>& rSkinFace) {
    detail::VoronoiClipInput in;
    const std::size_t nc = rCtx.mBlockOf.size();
    in.mPoints.resize(rCtx.mNumPoints);
    for (std::size_t p = 0; p < rCtx.mNumPoints; ++p)
        in.mPoints[p] = {rCtx.mpXyz[3 * p], rCtx.mpXyz[3 * p + 1], rCtx.mpXyz[3 * p + 2]};
    in.mTets.resize(nc);
    in.mRegion.resize(nc);
    in.mCosFlat = rCtx.mCosFeature;
    in.mCollapse = rOptions.mCollapseEdges;
    for (std::size_t t = 0; t < nc; ++t) {
        std::copy_n(rCtx.mTetNodes.begin() + static_cast<std::ptrdiff_t>(4 * t), 4,
                    in.mTets[t].begin());
        in.mRegion[t] = static_cast<std::int32_t>(rCtx.mBlockOf[t]);
        for (int k = 0; k < 4; ++k) {
            const auto me = static_cast<std::int64_t>(t);
            const std::int64_t f = rCtx.FaceId(me, k), other = rCtx.Across(f, me);
            if (rCtx.Interior(f) || (other >= 0 && other < me))
                continue;
            const std::int32_t before =
                other < 0
                    ? -1
                    : static_cast<std::int32_t>(rCtx.mBlockOf[static_cast<std::size_t>(other)]);
            in.mSkin.push_back({rCtx.Ring(me, k), in.mRegion[t], before,
                                rCtx.mFaceTag[static_cast<std::size_t>(f)]});
            rSkinFace.push_back(f);
        }
    }
    return detail::voronoi_clip(in);
}

}  // namespace

TetToPolyDual tet_to_poly_dual_from_name(const std::string& rName) {
    if (rName == "median")
        return TetToPolyDual::Median;
    if (rName == "voronoi")
        return TetToPolyDual::Voronoi;
    throw std::invalid_argument(std::string(kTpPrefix) + "unknown dual '" + rName +
                                "'; use 'median' or 'voronoi'");
}

// --- tet_to_poly -------------------------------------------------------------

TetToPolyResult tet_to_poly(const Mesh& rMesh, const TetToPolyOptions& rOptions) {
    if (!(rOptions.mFeatureAngleDeg >= 0.0 && rOptions.mFeatureAngleDeg < 180.0))
        throw std::invalid_argument(std::string(kTpPrefix) +
                                    "mFeatureAngleDeg must lie in [0, 180)");
    const bool voronoi = rOptions.mDual == TetToPolyDual::Voronoi;
    if (!(rOptions.mCollapseEdges >= 0.0 && rOptions.mCollapseEdges <= 0.5))
        throw std::invalid_argument(std::string(kTpPrefix) + "collapse_edges must lie in [0, 0.5]");
    if (!voronoi && rOptions.mCollapseEdges > 0.0)
        throw std::invalid_argument(std::string(kTpPrefix) + "collapse_edges needs dual 'voronoi'");

    // --- validate: every volume block linear tetra --------------------------
    const std::size_t nblocks_in = rMesh.NumCellBlocks();
    std::vector<std::uint8_t> is_tet(nblocks_in, 0);
    std::vector<std::uint8_t> is_tri(nblocks_in, 0);
    std::size_t num_tet_blocks = 0;
    {
        std::size_t bi = 0;
        for (const auto cb : rMesh.CellRange()) {
            const std::string& type(cb.Type());
            if (cb.IsPolyhedron())
                throw std::invalid_argument(
                    std::string(kTpPrefix) + "cell block '" + type +
                    "' is already polyhedral; tet_to_poly needs a tetrahedral mesh (use "
                    "poly_to_tet first)");
            if (!cb.IsRagged()) {
                const CellType ct = cell_type_from_name(type);
                if (ct == CellType::Tetra) {
                    is_tet[bi] = true;
                    ++num_tet_blocks;
                } else if (ct == CellType::Triangle) {
                    is_tri[bi] = true;
                } else if (cell_type_dimension(ct) == 3) {
                    throw std::invalid_argument(
                        std::string(kTpPrefix) + "cell block '" + type + "' is not linear tetra; " +
                        (ct == CellType::Tetra10
                             ? "convert_cells(mode='linearize') it first"
                             : "decompose it with poly_to_tet or convert_cells(mode='simplexify') "
                               "first"));
                }
            }
            ++bi;
        }
    }
    if (num_tet_blocks == 0)
        throw std::invalid_argument(std::string(kTpPrefix) + "the mesh has no tetra block");
    if (rMesh.PointDim() != 3)
        throw std::invalid_argument(std::string(kTpPrefix) + "points must be 3D, got " +
                                    std::to_string(rMesh.PointDim()) + "D");

    std::vector<std::size_t> tet_blocks;
    for (std::size_t b = 0; b < nblocks_in; ++b)
        if (is_tet[b])
            tet_blocks.push_back(b);
    const detail::GlobalFaces gf = detail::build_global_faces(rMesh, tet_blocks);
    if (gf.mNumNonManifold > 0)
        throw std::invalid_argument(std::string(kTpPrefix) + "mesh contains " +
                                    std::to_string(gf.mNumNonManifold) +
                                    " face(s) shared by three or more tetrahedra (non-manifold)");
    if (gf.mNumUnorientable > 0)
        throw std::invalid_argument(std::string(kTpPrefix) + "mesh contains " +
                                    std::to_string(gf.mNumUnorientable) +
                                    " degenerate tetrahedra (repeated nodes)");

    const std::size_t num_points = rMesh.NumPoints();
    const std::size_t nc = gf.NumCells();
    const std::size_t nf = gf.NumFaces();
    const std::vector<std::int64_t> in_bases = detail::block_bases(rMesh);

    TpContext ctx;
    ctx.mpFaces = &gf;
    ctx.mNumPoints = num_points;
    ctx.mCosFeature = std::cos(rOptions.mFeatureAngleDeg * kTpPi / 180.0) - 1e-12;
    const detail::DoubleView xyz(rMesh.Points());
    ctx.mpXyz = xyz.Data();

    // Each tet's nodes in connectivity order and its four faces as rings in
    // that order's orientation: (b, c, d), (a, d, c), (a, b, d), (a, c, b),
    // outward when (a, b, c, d) is positively oriented. build_global_faces
    // repairs each cell's winding by its own geometry, which leaves an
    // inverted tet disagreeing with its neighbours; the dual's fans need one
    // orientation consistent across shared faces instead, chosen below.
    ctx.mBlockOf.resize(nc);
    ctx.mTetNodes.resize(4 * nc);
    ctx.mTetFaceId.assign(4 * nc, -1);
    ctx.mTetRing.resize(4 * nc);
    std::vector<std::int64_t> tet_row(nc);
    std::vector<double> signed_volume(nc);
    parallel_for(nc, [&](std::size_t c) {
        const auto [blk, row] = detail::global_to_block_row(in_bases, gf.mCellToGlobal[c]);
        ctx.mBlockOf[c] = blk;
        tet_row[c] = row;
        if (gf.NumCellFaces(c) != 4)
            throw std::logic_error(std::string(kTpPrefix) + "a tetrahedron without four faces");
        const NDArray& conn = rMesh.Cells(blk).Conn();
        std::int64_t* n = ctx.mTetNodes.data() + 4 * c;
        for (std::size_t k = 0; k < 4; ++k)
            n[k] = detail::read_int(conn, 4 * static_cast<std::size_t>(row) + k);
        if (n[0] == n[1] || n[0] == n[2] || n[0] == n[3] || n[1] == n[2] || n[1] == n[3] ||
            n[2] == n[3])
            throw std::invalid_argument(std::string(kTpPrefix) +
                                        "a tetrahedron repeats a node (degenerate)");
        const std::array<std::array<std::int64_t, 3>, 4> rings{
            {{n[1], n[2], n[3]}, {n[0], n[3], n[2]}, {n[0], n[1], n[3]}, {n[0], n[2], n[1]}}};
        const std::int64_t* row_faces = gf.CellFaces(c);
        for (std::size_t k = 0; k < 4; ++k) {
            ctx.mTetRing[4 * c + k] = rings[k];
            std::array<std::int64_t, 3> key = rings[k];
            std::sort(key.begin(), key.end());
            for (std::size_t j = 0; j < 4; ++j) {
                const std::int64_t sf = row_faces[j];
                const std::size_t f = static_cast<std::size_t>((sf > 0 ? sf : -sf) - 1);
                std::array<std::int64_t, 3> fk{gf.Face(f)[0], gf.Face(f)[1], gf.Face(f)[2]};
                std::sort(fk.begin(), fk.end());
                if (fk == key)
                    ctx.mTetFaceId[4 * c + k] = static_cast<std::int64_t>(f);
            }
            if (ctx.mTetFaceId[4 * c + k] < 0)
                throw std::logic_error(std::string(kTpPrefix) + "tetrahedron faces out of step");
        }
        signed_volume[c] = tp_signed_volume(xyz.Data(), n);
    });

    // One consistent orientation: a face shared by two tets must be traversed
    // in opposite directions by them. Propagate it across shared faces from
    // the lowest tet of each connected component, then flip a component whose
    // total signed volume comes out negative.
    {
        std::vector<std::int8_t> sign(nc, 0);
        std::vector<std::size_t> queue;
        std::vector<std::size_t> members;
        auto local_face = [&](std::size_t t, std::int64_t f) {
            for (int k = 0; k < 4; ++k)
                if (ctx.mTetFaceId[4 * t + static_cast<std::size_t>(k)] == f)
                    return k;
            return -1;
        };
        for (std::size_t seed = 0; seed < nc; ++seed) {
            if (sign[seed] != 0)
                continue;
            sign[seed] = 1;
            queue.assign(1, seed);
            members.clear();
            double volume = 0.0;
            for (std::size_t head = 0; head < queue.size(); ++head) {
                const std::size_t t = queue[head];
                members.push_back(t);
                volume += sign[t] * signed_volume[t];
                for (std::size_t k = 0; k < 4; ++k) {
                    const std::int64_t f = ctx.mTetFaceId[4 * t + k];
                    const std::int64_t other = ctx.Across(f, static_cast<std::int64_t>(t));
                    if (other < 0)
                        continue;
                    const auto u = static_cast<std::size_t>(other);
                    const int ku = local_face(u, f);
                    const auto& rt = ctx.mTetRing[4 * t + k];
                    const auto& ru = ctx.mTetRing[4 * u + static_cast<std::size_t>(ku)];
                    // Same cyclic direction as stored -> the signs must differ.
                    const bool same = tp_has_directed(ru, rt[0], rt[1]);
                    const std::int8_t want = static_cast<std::int8_t>(same ? -sign[t] : sign[t]);
                    if (sign[u] == 0) {
                        sign[u] = want;
                        queue.push_back(u);
                    } else if (sign[u] != want) {
                        throw std::invalid_argument(
                            std::string(kTpPrefix) +
                            "the tetrahedra cannot be oriented consistently (a face is shared "
                            "inconsistently)");
                    }
                }
            }
            if (volume < 0.0)
                for (const std::size_t t : members)
                    sign[t] = static_cast<std::int8_t>(-sign[t]);
        }
        parallel_for(nc, [&](std::size_t t) {
            if (sign[t] < 0)
                for (std::size_t k = 0; k < 4; ++k)
                    std::swap(ctx.mTetRing[4 * t + k][1], ctx.mTetRing[4 * t + k][2]);
        });
    }

    // Vertex -> tets, ascending (a counting pass over ascending tets).
    ctx.mVertTetStart.assign(num_points + 1, 0);
    for (std::size_t i = 0; i < 4 * nc; ++i)
        ++ctx.mVertTetStart[static_cast<std::size_t>(ctx.mTetNodes[i]) + 1];
    for (std::size_t p = 0; p < num_points; ++p)
        ctx.mVertTetStart[p + 1] += ctx.mVertTetStart[p];
    ctx.mVertTets.resize(4 * nc);
    {
        std::vector<std::int64_t> fill(ctx.mVertTetStart.begin(), ctx.mVertTetStart.end() - 1);
        for (std::size_t c = 0; c < nc; ++c)
            for (int k = 0; k < 4; ++k) {
                const auto p =
                    static_cast<std::size_t>(ctx.mTetNodes[4 * c + static_cast<std::size_t>(k)]);
                ctx.mVertTets[static_cast<std::size_t>(fill[p]++)] = static_cast<std::int64_t>(c);
            }
    }

    // Input triangle blocks tag the faces they cover.
    ctx.mFaceTag.assign(nf, -1);
    std::vector<std::int64_t> face_tri_row(nf, -1);
    {
        const detail::FaceLookup lookup(gf);
        std::size_t dropped = 0;
        std::size_t bi = 0;
        for (const auto cb : rMesh.CellRange()) {
            if (is_tri[bi]) {
                const NDArray& conn = cb.Conn();
                const detail::Int64View cv(conn);
                for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                    const std::int64_t ids[3] = {cv[3 * r], cv[3 * r + 1], cv[3 * r + 2]};
                    const std::int64_t f = lookup.Find(ids, 3);
                    if (f < 0 || ctx.Interior(f)) {
                        ++dropped;
                        continue;
                    }
                    if (ctx.mFaceTag[static_cast<std::size_t>(f)] < 0) {
                        ctx.mFaceTag[static_cast<std::size_t>(f)] = static_cast<std::int64_t>(bi);
                        face_tri_row[static_cast<std::size_t>(f)] = static_cast<std::int64_t>(r);
                    }
                }
            }
            ++bi;
        }
        if (dropped > 0)
            log::warn("{}{} triangle(s) not on the boundary of a tetra block dropped", kTpPrefix,
                      dropped);
    }

    detail::VoronoiClipCells clipped;
    std::vector<std::int64_t> skin_face;
    if (voronoi)
        clipped = tp_voronoi(ctx, rOptions, skin_face);

    // Edges of every boundary or interface face get a midpoint.
    for (std::size_t f = 0; f < nf && !voronoi; ++f) {
        if (ctx.Interior(static_cast<std::int64_t>(f)))
            continue;
        const std::int64_t* n = gf.Face(f);
        for (int k = 0; k < 3; ++k)
            ctx.mMidEdges.push_back(tp_edge(n[k], n[(k + 1) % 3]));
    }
    std::sort(ctx.mMidEdges.begin(), ctx.mMidEdges.end());
    ctx.mMidEdges.erase(std::unique(ctx.mMidEdges.begin(), ctx.mMidEdges.end()),
                        ctx.mMidEdges.end());

    // --- the dual cells, vertex by vertex ------------------------------------
    // Fixed-size chunks of vertices, each built into its own flat arena: the
    // chunking does not depend on the thread count, and the arenas are read
    // back in vertex order below.
    constexpr std::size_t chunk_size = 512;
    const std::size_t num_chunks = voronoi ? 0 : (num_points + chunk_size - 1) / chunk_size;
    std::vector<TpArena> arenas(num_chunks);
    parallel_for(num_chunks, [&](std::size_t c) {
        TpScratch scratch;
        TpArena& arena = arenas[c];
        const std::size_t lo = c * chunk_size;
        const std::size_t hi = std::min(num_points, lo + chunk_size);
        // Sized from the chunk's vertex-to-tet incidence count: estimates only
        // (the vectors still grow past them), chosen to avoid regrowth on a
        // typical tetrahedral mesh.
        const auto chunk_tets =
            static_cast<std::size_t>(ctx.mVertTetStart[hi] - ctx.mVertTetStart[lo]);
        const std::size_t chunk_verts = hi - lo;
        arena.mVertCellEnd.reserve(chunk_verts);
        arena.mVertPolyEnd.reserve(chunk_verts);
        arena.mCellBlock.reserve(chunk_verts);
        arena.mCellNumBoundaryFaces.reserve(chunk_verts);
        arena.mCellFaceEnd.reserve(chunk_verts);
        arena.mCellTetEnd.reserve(chunk_verts);
        arena.mTets.reserve(chunk_tets);
        arena.mFaceNodeEnd.reserve(chunk_tets);
        arena.mNodes.reserve(4 * chunk_tets);
        for (std::size_t p = lo; p < hi; ++p)
            tp_build_vertex(ctx, static_cast<std::int64_t>(p), scratch, arena);
    });
    // Cell and polygon index ranges of vertex @p p inside its chunk's arena.
    auto vertex_range = [&](const std::vector<std::int64_t>& rEnd, std::size_t p) {
        const std::size_t l = p % chunk_size;
        return std::pair<std::size_t, std::size_t>{
            l == 0 ? 0 : static_cast<std::size_t>(rEnd[l - 1]), static_cast<std::size_t>(rEnd[l])};
    };
    auto end_before = [](const std::vector<std::int64_t>& rEnd, std::size_t i) {
        return i == 0 ? std::size_t{0} : static_cast<std::size_t>(rEnd[i - 1]);
    };

    std::vector<double> tet_volume(nc);
    parallel_for(nc, [&](std::size_t c) { tet_volume[c] = tp_tet_volume(ctx, c); });

    // --- stage the output blocks in input order ------------------------------
    std::vector<TpOutBlock> staged;
    std::vector<std::int64_t> out_of_in(nblocks_in, -1);
    std::int64_t num_boundary_faces = 0;
    std::int64_t num_split = 0;
    for (std::size_t p = 0; p < num_points && !voronoi; ++p) {
        const auto cr = vertex_range(arenas[p / chunk_size].mVertCellEnd, p);
        if (cr.second - cr.first > 1)
            ++num_split;
    }
    // The faces of each Voronoi cell, and the faces of the skin over each
    // triangle block, by the lower of the two regions.
    std::vector<std::vector<std::int64_t>> faces_of(clipped.mCellSeed.size());
    for (std::size_t f = 0; f < clipped.mFaceCell.size(); ++f)
        for (const std::int64_t c : clipped.mFaceCell[f])
            if (c >= 0) {
                faces_of[static_cast<std::size_t>(c)].push_back(static_cast<std::int64_t>(f));
                num_boundary_faces += clipped.mFaceSkin[f] >= 0;
            }
    const auto stage_voronoi = [&](TpOutBlock& rBlock, std::size_t Block) {
        const auto ring = [&](std::size_t F, bool Reverse) {
            const auto lo = clipped.mFaceNodes.begin() + clipped.mFaceStart[F];
            const auto hi = clipped.mFaceNodes.begin() + clipped.mFaceStart[F + 1];
            if (Reverse)
                rBlock.mFlat.insert(rBlock.mFlat.end(), std::make_reverse_iterator(hi),
                                    std::make_reverse_iterator(lo));
            else
                rBlock.mFlat.insert(rBlock.mFlat.end(), lo, hi);
            rBlock.mFaceStart.push_back(static_cast<std::int64_t>(rBlock.mFlat.size()));
        };
        if (!rBlock.mIsPolygon) {
            for (std::size_t c = 0; c < faces_of.size(); ++c) {
                if (static_cast<std::size_t>(clipped.mCellRegion[c]) != Block)
                    continue;
                for (const std::int64_t f : faces_of[c])
                    ring(static_cast<std::size_t>(f),
                         clipped.mFaceCell[static_cast<std::size_t>(f)][0] !=
                             static_cast<std::int64_t>(c));
                rBlock.mCellStart.push_back(static_cast<std::int64_t>(rBlock.mFaceStart.size()) -
                                            1);
                const std::int64_t seed = clipped.mCellSeed[c];
                rBlock.mVertex.push_back(seed);
                for (std::int64_t k = ctx.mVertTetStart[static_cast<std::size_t>(seed)];
                     k < ctx.mVertTetStart[static_cast<std::size_t>(seed) + 1]; ++k) {
                    const auto t =
                        static_cast<std::size_t>(ctx.mVertTets[static_cast<std::size_t>(k)]);
                    if (ctx.mBlockOf[t] != Block)
                        continue;
                    rBlock.mMemberRow.push_back(tet_row[t]);
                    rBlock.mMemberWeight.push_back(tet_volume[t]);
                }
                // A part cut off its seed has no tetrahedron of the block at it.
                if (static_cast<std::int64_t>(rBlock.mMemberRow.size()) ==
                    rBlock.mMemberStart.back()) {
                    const auto near = std::find(ctx.mBlockOf.begin(), ctx.mBlockOf.end(), Block);
                    const auto t = static_cast<std::size_t>(near - ctx.mBlockOf.begin());
                    rBlock.mMemberRow.push_back(tet_row[t]);
                    rBlock.mMemberWeight.push_back(tet_volume[t]);
                }
                rBlock.mMemberStart.push_back(static_cast<std::int64_t>(rBlock.mMemberRow.size()));
            }
            return;
        }
        for (std::size_t f = 0; f < clipped.mFaceCell.size(); ++f) {
            if (clipped.mFaceSkin[f] < 0 ||
                ctx.mFaceTag[static_cast<std::size_t>(
                    skin_face[static_cast<std::size_t>(clipped.mFaceSkin[f])])] !=
                    static_cast<std::int64_t>(Block))
                continue;
            const auto [a, b] = clipped.mFaceCell[f];
            const bool reverse = b >= 0 && clipped.mCellRegion[static_cast<std::size_t>(b)] <
                                               clipped.mCellRegion[static_cast<std::size_t>(a)];
            ring(f, reverse);
            rBlock.mVertex.push_back(clipped.mCellSeed[static_cast<std::size_t>(a)]);
            for (std::int64_t k = clipped.mSkinStart[f]; k < clipped.mSkinStart[f + 1]; ++k) {
                const auto g = static_cast<std::size_t>(skin_face[static_cast<std::size_t>(
                    clipped.mSkinOf[static_cast<std::size_t>(k)])]);
                rBlock.mMemberRow.push_back(face_tri_row[g]);
                rBlock.mMemberWeight.push_back(tp_face_area(ctx, g));
            }
            rBlock.mMemberStart.push_back(static_cast<std::int64_t>(rBlock.mMemberRow.size()));
        }
    };
    {
        std::size_t bi = 0;
        for (const auto cb : rMesh.CellRange()) {
            if (!is_tet[bi] && !is_tri[bi]) {
                log::warn(
                    "{}cell block '{}' is neither tetra nor a boundary triangle block; "
                    "dropped",
                    kTpPrefix, cb.Type());
                ++bi;
                continue;
            }
            TpOutBlock ob;
            ob.mInBlock = bi;
            ob.mIsPolygon = is_tri[bi];
            if (voronoi)
                stage_voronoi(ob, bi);
            for (std::size_t p = 0; p < num_points && !voronoi; ++p) {
                const TpArena& ar = arenas[p / chunk_size];
                if (!ob.mIsPolygon) {
                    const auto cr = vertex_range(ar.mVertCellEnd, p);
                    for (std::size_t c = cr.first; c < cr.second; ++c) {
                        if (ar.mCellBlock[c] != bi)
                            continue;
                        const std::size_t fb = end_before(ar.mCellFaceEnd, c);
                        const std::size_t fe = static_cast<std::size_t>(ar.mCellFaceEnd[c]);
                        const std::size_t ns = end_before(ar.mFaceNodeEnd, fb);
                        const std::size_t ne = end_before(ar.mFaceNodeEnd, fe);
                        const auto face_base = static_cast<std::int64_t>(ob.mFlat.size());
                        ob.mFlat.insert(ob.mFlat.end(),
                                        ar.mNodes.begin() + static_cast<std::ptrdiff_t>(ns),
                                        ar.mNodes.begin() + static_cast<std::ptrdiff_t>(ne));
                        for (std::size_t f = fb; f < fe; ++f)
                            ob.mFaceStart.push_back(face_base + ar.mFaceNodeEnd[f] -
                                                    static_cast<std::int64_t>(ns));
                        ob.mCellStart.push_back(static_cast<std::int64_t>(ob.mFaceStart.size()) -
                                                1);
                        ob.mVertex.push_back(static_cast<std::int64_t>(p));
                        for (std::size_t k = end_before(ar.mCellTetEnd, c);
                             k < static_cast<std::size_t>(ar.mCellTetEnd[c]); ++k) {
                            const std::int64_t t = ar.mTets[k];
                            ob.mMemberRow.push_back(tet_row[static_cast<std::size_t>(t)]);
                            ob.mMemberWeight.push_back(tet_volume[static_cast<std::size_t>(t)]);
                        }
                        ob.mMemberStart.push_back(static_cast<std::int64_t>(ob.mMemberRow.size()));
                        num_boundary_faces += ar.mCellNumBoundaryFaces[c];
                    }
                } else {
                    const auto pr = vertex_range(ar.mVertPolyEnd, p);
                    for (std::size_t q = pr.first; q < pr.second; ++q) {
                        if (ar.mPolyTag[q] != bi)
                            continue;
                        ob.mFlat.insert(
                            ob.mFlat.end(),
                            ar.mRing.begin() +
                                static_cast<std::ptrdiff_t>(end_before(ar.mPolyRingEnd, q)),
                            ar.mRing.begin() + static_cast<std::ptrdiff_t>(ar.mPolyRingEnd[q]));
                        ob.mFaceStart.push_back(static_cast<std::int64_t>(ob.mFlat.size()));
                        ob.mVertex.push_back(static_cast<std::int64_t>(p));
                        for (std::size_t k = end_before(ar.mPolyFaceEnd, q);
                             k < static_cast<std::size_t>(ar.mPolyFaceEnd[q]); ++k) {
                            const std::int64_t f = ar.mFaces[k];
                            ob.mMemberRow.push_back(face_tri_row[static_cast<std::size_t>(f)]);
                            ob.mMemberWeight.push_back(
                                tp_face_area(ctx, static_cast<std::size_t>(f)));
                        }
                        ob.mMemberStart.push_back(static_cast<std::int64_t>(ob.mMemberRow.size()));
                    }
                }
            }
            out_of_in[bi] = static_cast<std::int64_t>(staged.size());
            staged.push_back(std::move(ob));
            ++bi;
        }
    }
    std::vector<TpArena>().swap(arenas);

    // --- points: originals, then edge midpoints, face and tet centroids ------
    const std::size_t n_mid = ctx.mMidEdges.size();
    const std::size_t num_new = voronoi ? clipped.mNewPoints.size() : n_mid + nf + nc;
    auto sources = [&](std::size_t i, std::int64_t* pOut) -> std::size_t {
        if (i < n_mid) {
            pOut[0] = ctx.mMidEdges[i].first;
            pOut[1] = ctx.mMidEdges[i].second;
            return 2;
        }
        i -= n_mid;
        if (i < nf) {
            const std::int64_t* n = gf.Face(i);
            std::copy(n, n + 3, pOut);
            return 3;
        }
        i -= nf;
        std::copy(ctx.mTetNodes.data() + 4 * i, ctx.mTetNodes.data() + 4 * i + 4, pOut);
        return 4;
    };
    // Append the source-node mean of every new point to a per-point array.
    auto extend = [&](const NDArray& rA) {
        const std::size_t ncomp = num_points == 0 ? 0 : rA.Size() / num_points;
        const detail::DoubleView av(rA);
        return detail::append_rows(rA, num_points, num_new, ncomp, [&](double* const pVals) {
            parallel_for(num_new, [&](std::size_t i) {
                if (voronoi) {
                    for (std::size_t k = 0; k < ncomp; ++k) {
                        double sum = 0.0;
                        for (std::size_t j = 0; j < 4; ++j)
                            if (const std::int64_t s = clipped.mSource[i][j]; s >= 0)
                                sum += clipped.mWeight[i][j] *
                                       av[static_cast<std::size_t>(s) * ncomp + k];
                        pVals[i * ncomp + k] = sum;
                    }
                    return;
                }
                std::int64_t src[4];
                const std::size_t count = sources(i, src);
                for (std::size_t k = 0; k < ncomp; ++k) {
                    double sum = 0.0;
                    for (std::size_t j = 0; j < count; ++j)
                        sum += av[static_cast<std::size_t>(src[j]) * ncomp + k];
                    pVals[i * ncomp + k] = sum / static_cast<double>(count);
                }
            });
        });
    };

    Mesh out;
    if (voronoi)
        out.AssignPoints(
            detail::append_rows(rMesh.Points(), num_points, num_new, 3, [&](double* const pVals) {
                for (std::size_t i = 0; i < num_new; ++i)
                    std::copy_n(clipped.mNewPoints[i].begin(), 3, pVals + 3 * i);
            }));
    else
        out.AssignPoints(extend(rMesh.Points()));
    for (TpOutBlock& ob : staged) {
        if (ob.mIsPolygon)
            out.AddPolygonBlock("polygon", ob.mFlat, ob.mFaceStart);
        else
            out.AddPolyhedronBlock("polyhedron", ob.mFlat, ob.mFaceStart, ob.mCellStart);
        std::vector<std::int64_t>().swap(ob.mFlat);
        std::vector<std::int64_t>().swap(ob.mFaceStart);
        std::vector<std::int64_t>().swap(ob.mCellStart);
    }

    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        if (detail::rows(a) != num_points) {
            out.AddPointData(name, detail::data_owned_copy(a));
            continue;
        }
        out.AddPointData(name, extend(a));
    }
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(rMesh.FieldData(name)));

    // --- cell_data -----------------------------------------------------------
    std::vector<std::string> cell_names = rMesh.CellDataNames();
    for (const std::string& name : cell_names) {
        bool ok = rMesh.CellDataNumBlocks(name) == nblocks_in;
        for (std::size_t b = 0; ok && b < nblocks_in; ++b)
            if (out_of_in[b] >= 0 &&
                detail::rows(rMesh.CellData(name, b)) != rMesh.Cells(b).NumCells())
                ok = false;
        if (!ok) {
            log::warn("{}cell_data '{}' does not have one row per cell of every block; dropped",
                      kTpPrefix, name);
            continue;
        }
        std::vector<NDArray> blocks;
        blocks.reserve(staged.size());
        for (const TpOutBlock& ob : staged)
            blocks.push_back(tp_reduce_rows(rMesh.CellData(name, ob.mInBlock), ob.mMemberStart,
                                            ob.mMemberRow, ob.mMemberWeight));
        if (!blocks.empty())
            out.AddCellData(name, std::move(blocks));
    }
    if (rOptions.mPointDataToCellData) {
        for (const std::string& name : rMesh.PointDataNames()) {
            const NDArray& a = rMesh.PointData(name);
            if (detail::rows(a) != num_points)
                continue;
            if (std::find(cell_names.begin(), cell_names.end(), name) != cell_names.end()) {
                log::warn("{}point_data '{}' not copied to cell_data: the name is taken", kTpPrefix,
                          name);
                continue;
            }
            std::vector<NDArray> blocks;
            blocks.reserve(staged.size());
            for (const TpOutBlock& ob : staged)
                blocks.push_back(tp_gather_rows(a, ob.mVertex));
            if (!blocks.empty())
                out.AddCellData(name, std::move(blocks));
        }
    }
    if (rOptions.mRecordVertexIds) {
        std::vector<NDArray> blocks;
        for (const TpOutBlock& ob : staged) {
            NDArray ids = NDArray::Uninit(DType::Int64, {ob.NumCells()});
            if (ob.NumCells() != 0)
                std::memcpy(ids.Data(), ob.mVertex.data(), ob.NumCells() * sizeof(std::int64_t));
            blocks.push_back(std::move(ids));
        }
        if (!blocks.empty())
            out.AddCellData("dual:vertex", std::move(blocks));
    }

    TetToPolyResult res;
    {
        std::size_t total = 0;
        for (const TpOutBlock& ob : staged)
            total += ob.NumCells();
        res.mVertexMap = NDArray::Uninit(DType::Int64, {total});
        std::int64_t* vm = res.mVertexMap.As<std::int64_t>();
        for (const TpOutBlock& ob : staged)
            for (const std::int64_t v : ob.mVertex)
                *vm++ = v;
    }
    res.mMesh = std::move(out);
    res.mNumNewPoints = static_cast<std::int64_t>(num_new);
    res.mNumBoundaryFaces = num_boundary_faces;
    res.mNumSplitVertices = voronoi ? clipped.mNumSplit : num_split;
    res.mNumParts = clipped.mNumParts;
    res.mNumNonConvex = clipped.mNumNonConvex;
    res.mNumCollapsedEdges = clipped.mNumCollapsed;
    res.mMaxTiltDeg = clipped.mMaxTiltDeg;

    // Point regions keep their ids; a cell or side region has no counterpart.
    NDArray none =
        NDArray::Uninit(DType::Int64, {static_cast<std::size_t>(detail::total_cells(in_bases))});
    std::fill(none.As<std::int64_t>(), none.As<std::int64_t>() + none.Size(), std::int64_t{-1});
    detail::RegionRemap rmap;
    rmap.mCellMapKind = detail::CellMapKind::Global;
    rmap.pGlobalCellMap = &none;
    rmap.mOpName = "tet_to_poly";
    detail::remap_regions(rMesh, res.mMesh, rmap);
    return res;
}

// --- poly_to_tet -------------------------------------------------------------

PolyToTetResult poly_to_tet(const Mesh& rMesh, const PolyToTetOptions& rOptions) {
    detail::SimplexifyCounts counts;
    ConvertCellsResult cc =
        detail::simplexify_ex(rMesh, rOptions.mRecordParentIds, /*ExactTets=*/true, &counts);
    PolyToTetResult res;
    res.mMesh = std::move(cc.mMesh);
    res.mPointMap = std::move(cc.mPointMap);
    res.mCellMaps = std::move(cc.mCellMaps);
    res.mNumExactTets = counts.mNumExactTets;
    res.mNumFannedCells = counts.mNumFannedCells;
    return res;
}

}  // namespace meshioplusplus
