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
// Mass-preserving cross-mesh field transfer: both meshes are simplexified,
// overlapping simplex pairs are found via a spatial hash and measured with an
// exact triangle-triangle (2D) or tetra-tetra (3D) clip, and every target
// cell's value is the overlap-measure-weighted mean of the source cells it
// intersects. See operations/conservative_interpolate.hpp for the contract.
// There is no pure-numpy fallback (see the header doc for why); this file is
// therefore the sole reference implementation.

// System includes
#include <algorithm>
#include <memory>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/bucket_table.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

#include "../detail/typed_view.hpp"
#include "../detail/bucket_build.hpp"
#include "../detail/fem_kernels.hpp"
#include "../detail/transfer_names.hpp"
#include "../detail/geometry_utils.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kProxySuffix = "__cons_interp_proxy__";

// Effective topological dimension of a block, matching surface.cpp's
// surface_effective_dim: a polyhedron's type name may be parameterized (e.g.
// "polyhedron12") and so miss the cell_type_from_name table.
int cons_effective_dim(const Mesh::CellView& rBlock) {
    if (rBlock.IsPolyhedron())
        return 3;
    return cell_type_dimension(cell_type_from_name(rBlock.Type()));
}

// The mesh's maximum effective cell-block dimension, or -1 if it has none.
int cons_max_dim(const Mesh& rMesh) {
    int max_dim = -1;
    for (const auto cb : rMesh.CellRange()) {
        if (cb.NumCells() == 0)
            continue;
        max_dim = std::max(max_dim, cons_effective_dim(cb));
    }
    return max_dim;
}

// -------------------------------------------------------------------------
// Simplex extraction: flatten every "want"-typed (triangle/tetra) block of a
// simplexified mesh into one flat connectivity array, plus each simplex's
// GLOBAL parent-cell index in the *original* (pre-simplexify) mesh, resolved
// via that mesh's own block_bases + the simplexified mesh's own
// "convert:parent_cell" cell_data (per-output-cell, index within its own
// block -- valid here because convert_cells preserves block structure 1:1).
// -------------------------------------------------------------------------
struct ConsSimplices {
    std::vector<std::int64_t> mConn;    ///< nv per simplex, ascending block-then-cell order
    std::vector<std::int64_t> mParent;  ///< one per simplex: global cell index in the original mesh
    std::size_t mNv = 0;                ///< 3 (triangle) or 4 (tetra)
};

ConsSimplices cons_extract_simplices(const Mesh& rOriginal, const Mesh& rSimplexMesh,
                                     bool wantTet) {
    ConsSimplices out;
    out.mNv = wantTet ? 4 : 3;
    const std::string want = wantTet ? "tetra" : "triangle";
    const std::vector<std::int64_t> bases = detail::block_bases(rOriginal);
    const bool has_parent = rSimplexMesh.HasCellData("convert:parent_cell");

    std::size_t block_idx = 0;
    for (const auto cb : rSimplexMesh.CellRange()) {
        if (cb.Type() == want && cb.NumCells() > 0) {
            const NDArray& conn = cb.Conn();
            const std::size_t n = cb.NumCells() * out.mNv;
            const std::size_t base = out.mConn.size();
            out.mConn.resize(base + n);
            const detail::Int64View conn_view(conn);
            std::copy_n(conn_view.Data(), n, out.mConn.begin() + static_cast<std::ptrdiff_t>(base));

            const std::size_t pbase = out.mParent.size();
            out.mParent.resize(pbase + cb.NumCells());
            if (has_parent) {
                const NDArray& pc = rSimplexMesh.CellData("convert:parent_cell", block_idx);
                const detail::Int64View parent_view(pc);
                for (std::size_t c = 0; c < cb.NumCells(); ++c)
                    out.mParent[pbase + c] = bases[block_idx] + parent_view[c];
            } else {
                // 1:1 pass-through block (no children were ever created for
                // it) -- the local row index is already the parent's own.
                for (std::size_t c = 0; c < cb.NumCells(); ++c)
                    out.mParent[pbase + c] = bases[block_idx] + static_cast<std::int64_t>(c);
            }
        }
        ++block_idx;
    }
    return out;
}

// -------------------------------------------------------------------------
// Small vector helpers on top of detail::Vec3 -- plain doubles, since the
// clip kernel never needs anything the mesh's own dtype provides.
// -------------------------------------------------------------------------

// Positively-oriented copy of a tetra's 4 corners (swap the first two if the
// signed volume came out negative). The clip kernel's face table assumes
// this orientation, so this removes any dependence on convert_cells'
// simplexification always producing positive volumes.
std::array<detail::Vec3, 4> cons_oriented_tet(const detail::Vec3 v[4]) {
    if (detail::tet_volume(v[0], v[1], v[2], v[3]) < 0.0)
        return {v[1], v[0], v[2], v[3]};
    return {v[0], v[1], v[2], v[3]};
}

// Sutherland-Hodgman clip of a (planar or non-planar-but-convex) vertex ring
// against the half-space {p : dot(p - planePoint, planeNormal) <= 0}, i.e.
// "inside" is the non-positive side. Every newly interpolated (on-plane)
// vertex is additionally appended to *pNewPts when it is not null -- the
// mechanism the 3D tetra-tetra clip uses to collect the chord bounding its
// new capping face. Works unmodified for the 2D triangle-triangle clip too
// (called with pNewPts == nullptr there, since a planar 2D clip needs no
// capping step).
//
// The ring `pPoly[0, n)` is clipped into `rOut` (cleared first, never aliasing
// the input), so a caller reuses its buffers across clips.
void cons_clip_ring(const detail::Vec3* pPoly, std::size_t n, const detail::Vec3& rPlanePoint,
                    const detail::Vec3& rPlaneNormal, std::vector<detail::Vec3>& rOut,
                    std::vector<detail::Vec3>* pNewPts, double EpsSide = 0.0) {
    rOut.clear();
    if (n == 0)
        return;
    const detail::Vec3* rPoly = pPoly;
    std::vector<detail::Vec3>& out = rOut;
    auto s = [&](const detail::Vec3& p) {
        return detail::vec3_dot(detail::vec3_sub(p, rPlanePoint), rPlaneNormal);
    };
    // A vertex within EpsSide of the plane is ON it, and on-plane counts as
    // inside. The 3D clip's capping step classifies with the same tolerance;
    // a vertex that is on the plane up to rounding (a coordinate like 1/3)
    // but clipped here as outside left a sliver with no cap over it.
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Vec3& cur = rPoly[i];
        const detail::Vec3& prev = rPoly[(i + n - 1) % n];
        const double s_cur = s(cur);
        const double s_prev = s(prev);
        const bool cur_in = s_cur <= EpsSide;
        const bool prev_in = s_prev <= EpsSide;
        if (cur_in != prev_in) {
            // The inside end of the crossing edge: when it lies on the plane
            // it IS the crossing point (interpolating would overshoot it).
            const detail::Vec3& in_end = cur_in ? cur : prev;
            const double s_in = cur_in ? s_cur : s_prev;
            const detail::Vec3 ip =
                std::abs(s_in) <= EpsSide
                    ? in_end
                    : detail::vec3_add(prev, detail::vec3_scale(detail::vec3_sub(cur, prev),
                                                                s_prev / (s_prev - s_cur)));
            out.push_back(ip);
            if (pNewPts != nullptr)
                pNewPts->push_back(ip);
        }
        if (cur_in)
            out.push_back(cur);
    }
}

// Exact overlap area of two triangles, in the xy-plane (z ignored) -- the
// same planar assumption interpolate.cpp's Barycentric triangle path already
// documents. Both inputs are first made CCW so the source triangle's three
// edges define three consistent "inside" half-planes.
double cons_clip_triangle_triangle_area(const detail::Vec3 tgtIn[3], const detail::Vec3 srcIn[3]) {
    auto ccw = [](const detail::Vec3 t[3]) -> std::array<detail::Vec3, 3> {
        const double a2 =
            (t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0]);
        const detail::Vec3 p0{t[0][0], t[0][1], 0.0};
        const detail::Vec3 p1{t[1][0], t[1][1], 0.0};
        const detail::Vec3 p2{t[2][0], t[2][1], 0.0};
        if (a2 < 0.0)
            return {p0, p2, p1};
        return {p0, p1, p2};
    };
    const std::array<detail::Vec3, 3> tgt = ccw(tgtIn);
    const std::array<detail::Vec3, 3> src = ccw(srcIn);

    std::vector<detail::Vec3> poly{tgt[0], tgt[1], tgt[2]};
    std::vector<detail::Vec3> clipped;
    for (int e = 0; e < 3 && !poly.empty(); ++e) {
        const detail::Vec3& a = src[static_cast<std::size_t>(e)];
        const detail::Vec3& b = src[static_cast<std::size_t>((e + 1) % 3)];
        // Left of a->b (CCW inside) written as a plane test: s <= 0 iff
        // cross_z(b - a, p - a) >= 0.
        const detail::Vec3 normal{b[1] - a[1], a[0] - b[0], 0.0};
        cons_clip_ring(poly.data(), poly.size(), a, normal, clipped, nullptr);
        poly.swap(clipped);
    }
    if (poly.size() < 3)
        return 0.0;
    return detail::polygon_area(poly.data(), poly.size());
}

// Exact overlap volume of two tetrahedra. Both operands are always
// tetrahedra (guaranteed by convert_cells(Simplexify)), which bounds this to
// a genuine but tractable 3D convex-polytope clip: the source tet's own 4
// faces are clipped against the target tet's 4 half-spaces in turn, and each
// clip's new boundary chord is capped with a fan-triangulated, angle-sorted
// polygon -- never a general polyhedron-polyhedron clipper. See the header
// doc comment for the full algorithm description.
// The buffers of one thread's tetra-tetra clips.
struct ConsClipScratch {
    std::vector<std::array<detail::Vec3, 3>> mTris;
    std::vector<std::array<detail::Vec3, 3>> mKept;
    std::vector<detail::Vec3> mChord;
    std::vector<detail::Vec3> mNewPts;
    std::vector<detail::Vec3> mRing;
    std::vector<detail::Vec3> mUniq;
    std::vector<std::pair<double, std::size_t>> mOrder;
};

double cons_clip_tetra_tetra_volume(const detail::Vec3 tgtIn[4], const detail::Vec3 srcIn[4]) {
    // Recentre on the source tet's own corner average before any arithmetic
    // -- poly_measure's own numerical-stability lesson: this keeps the final
    // divergence-theorem sum (and every plane-classification dot product
    // along the way) accurate for a mesh far from the origin.
    detail::Vec3 c{0.0, 0.0, 0.0};
    for (int i = 0; i < 4; ++i)
        c = detail::vec3_add(c, srcIn[i]);
    c = detail::vec3_scale(c, 0.25);

    detail::Vec3 src_raw[4];
    detail::Vec3 tgt_raw[4];
    for (int i = 0; i < 4; ++i) {
        src_raw[i] = detail::vec3_sub(srcIn[i], c);
        tgt_raw[i] = detail::vec3_sub(tgtIn[i], c);
    }
    const std::array<detail::Vec3, 4> src = cons_oriented_tet(src_raw);
    const std::array<detail::Vec3, 4> tgt = cons_oriented_tet(tgt_raw);

    // Dedup tolerance for chord endpoints, scaled to the source tet's own
    // size (recentring only shifted the origin, not the physical scale).
    double scale_sq = 0.0;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            scale_sq = std::max(
                scale_sq, detail::vec3_norm_sq(detail::vec3_sub(src[static_cast<std::size_t>(i)],
                                                                src[static_cast<std::size_t>(j)])));
    const double scale = std::sqrt(scale_sq);
    const double eps_abs = 1e-9 * scale;
    const double eps_abs2 = eps_abs * eps_abs;

    // Separating-plane reject: when every source corner lies beyond one target
    // face plane (or every target corner beyond one source face plane) by a
    // wide margin (twice the clip's own on-plane tolerance), that half-space
    // removes the whole polytope, so the overlap is exactly 0.
    detail::Vec3 tgt_nrm[4];
    double tgt_nrm_len[4];
    for (std::size_t fi = 0; fi < 4; ++fi) {
        const auto& f = detail::kTetOutwardFaces[fi];
        const detail::Vec3& q0 = tgt[static_cast<std::size_t>(f[0])];
        const detail::Vec3 nrm =
            detail::vec3_cross(detail::vec3_sub(tgt[static_cast<std::size_t>(f[1])], q0),
                               detail::vec3_sub(tgt[static_cast<std::size_t>(f[2])], q0));
        const double nlen = detail::vec3_norm(nrm);
        tgt_nrm[fi] = nrm;
        tgt_nrm_len[fi] = nlen;
        const double margin = 2e-12 * scale * nlen;
        bool all_out = true;
        for (const detail::Vec3& p : src) {
            if (detail::vec3_dot(detail::vec3_sub(p, q0), nrm) <= margin) {
                all_out = false;
                break;
            }
        }
        if (all_out)
            return 0.0;
    }
    for (const auto& f : detail::kTetOutwardFaces) {
        const detail::Vec3& q0 = src[static_cast<std::size_t>(f[0])];
        const detail::Vec3 nrm =
            detail::vec3_cross(detail::vec3_sub(src[static_cast<std::size_t>(f[1])], q0),
                               detail::vec3_sub(src[static_cast<std::size_t>(f[2])], q0));
        double margin = -1.0;
        bool all_out = true;
        for (const detail::Vec3& p : tgt) {
            const double d = detail::vec3_dot(detail::vec3_sub(p, q0), nrm);
            if (d <= 0.0) {
                all_out = false;
                break;
            }
            if (margin < 0.0)
                margin = 2e-12 * scale * detail::vec3_norm(nrm);
            if (d <= margin) {
                all_out = false;
                break;
            }
        }
        if (all_out)
            return 0.0;
    }

    // Scratch reused across the calls of a thread (the clip runs once per
    // candidate pair): only the allocations go, every value is computed as
    // before.
    thread_local ConsClipScratch tScratch;
    auto& tris = tScratch.mTris;
    auto& kept = tScratch.mKept;
    auto& chord = tScratch.mChord;
    auto& new_pts = tScratch.mNewPts;
    auto& ring = tScratch.mRing;
    auto& uniq = tScratch.mUniq;
    auto& order = tScratch.mOrder;
    tris.clear();
    for (const auto& f : detail::kTetOutwardFaces)
        tris.push_back({src[static_cast<std::size_t>(f[0])], src[static_cast<std::size_t>(f[1])],
                        src[static_cast<std::size_t>(f[2])]});

    for (std::size_t fi = 0; fi < 4; ++fi) {
        if (tris.empty())
            break;
        const auto& f = detail::kTetOutwardFaces[fi];
        const detail::Vec3& p0 = tgt[static_cast<std::size_t>(f[0])];
        const detail::Vec3& normal = tgt_nrm[fi];

        // Distance-like test value of a point against this plane, and the
        // tolerance under which a point counts as lying ON it.
        auto side = [&](const detail::Vec3& rP) {
            return detail::vec3_dot(detail::vec3_sub(rP, p0), normal);
        };
        const double eps_side = 1e-12 * scale * tgt_nrm_len[fi];
        bool cuts = false;
        for (const auto& t : tris)
            for (const detail::Vec3& p : t)
                if (side(p) > eps_side) {
                    cuts = true;
                    break;
                }
        if (!cuts)
            continue;  // nothing removed: no hole, and capping would double a face

        kept.clear();
        chord.clear();
        for (const auto& t : tris) {
            new_pts.clear();
            cons_clip_ring(t.data(), 3, p0, normal, ring, &new_pts, eps_side);
            for (const detail::Vec3& p : new_pts)
                chord.push_back(p);
            for (std::size_t i = 1; i + 1 < ring.size(); ++i)
                kept.push_back({ring[0], ring[i], ring[i + 1]});
        }
        tris.swap(kept);
        // The hole's boundary also runs through every kept vertex that lies ON
        // the plane -- a corner the clip kept rather than interpolated (s == 0
        // is "inside"), which aligned meshes produce all the time. Leaving it
        // out of the cap shrank the cap and under-measured the overlap.
        for (const auto& t : tris)
            for (const detail::Vec3& p : t)
                if (std::abs(side(p)) <= eps_side)
                    chord.push_back(p);

        // Cap the new hole (if this half-space actually cut anything) with
        // the dedup'd chord, angle-sorted around the cutting plane's own 2D
        // basis and fan-triangulated -- always valid, since the cap of a
        // convex polytope clipped by one more plane is itself convex.
        uniq.clear();
        for (const detail::Vec3& p : chord) {
            bool dup = false;
            for (const detail::Vec3& q : uniq) {
                if (detail::vec3_norm_sq(detail::vec3_sub(p, q)) < eps_abs2) {
                    dup = true;
                    break;
                }
            }
            if (!dup)
                uniq.push_back(p);
        }
        if (uniq.size() >= 3) {
            detail::Vec3 cc{0.0, 0.0, 0.0};
            for (const detail::Vec3& p : uniq)
                cc = detail::vec3_add(cc, p);
            cc = detail::vec3_scale(cc, 1.0 / static_cast<double>(uniq.size()));

            const detail::Vec3 w = detail::vec3_normalize(normal);
            const detail::Vec3 arbitrary =
                std::abs(w[0]) < 0.9 ? detail::Vec3{1.0, 0.0, 0.0} : detail::Vec3{0.0, 1.0, 0.0};
            const detail::Vec3 u = detail::vec3_normalize(
                detail::vec3_sub(arbitrary, detail::vec3_scale(w, detail::vec3_dot(arbitrary, w))));
            const detail::Vec3 v = detail::vec3_cross(w, u);

            order.resize(uniq.size());
            for (std::size_t i = 0; i < uniq.size(); ++i) {
                const detail::Vec3 d = detail::vec3_sub(uniq[i], cc);
                order[i] = {std::atan2(detail::vec3_dot(d, v), detail::vec3_dot(d, u)), i};
            }
            // Explicit, order-independent tie-break: ascending build index on
            // an exact angle tie (near-coplanar chord points), never
            // insertion order from an unordered container.
            std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first)
                    return a.first < b.first;
                return a.second < b.second;
            });
            for (std::size_t i = 1; i + 1 < order.size(); ++i)
                tris.push_back(
                    {uniq[order[0].second], uniq[order[i].second], uniq[order[i + 1].second]});
        }
    }

    const double vol = detail::GeometryUtils::ClosedSurfaceVolume(
        tris.size(), [&](std::size_t T) { return tris[T]; }, detail::Vec3{0.0, 0.0, 0.0}, false);
    return vol > 0.0 ? vol : 0.0;
}

// -------------------------------------------------------------------------
// The shared geometric overlap structure -- purely a function of the two
// meshes' geometry, independent of every array. Built once per call and
// reused for every requested array (direct cell_data and point-composed
// proxies alike).
// -------------------------------------------------------------------------
struct ConsOverlap {
    // Per target simplex: (source simplex id, overlap measure), deduplicated
    // and sorted ascending by source simplex id (broad-phase determinism), stored
    // as CSR (mOffsets[t]..mOffsets[t+1]).
    std::vector<std::size_t> mOffsets;
    std::vector<std::pair<std::int64_t, double>> mEntries;
    ConsSimplices mSrc;
    ConsSimplices mTgt;
};

// A simplex's own (unclipped) measure, from its own corner coordinates.
double cons_own_measure(const detail::Vec3* pCorners, std::size_t nv) {
    if (nv == 3)
        return detail::polygon_area(pCorners, 3);
    detail::Vec3 v[4] = {pCorners[0], pCorners[1], pCorners[2], pCorners[3]};
    const double vol = detail::cell_volume_from_corners(v, CellType::Tetra);
    return std::abs(vol);
}

ConsOverlap cons_build_overlap(const Mesh& rSource, const Mesh& rTarget, const Mesh& rSourceSimp,
                               const Mesh& rTargetSimp, bool wantTet) {
    ConsOverlap out;
    out.mSrc = cons_extract_simplices(rSource, rSourceSimp, wantTet);
    out.mTgt = cons_extract_simplices(rTarget, rTargetSimp, wantTet);
    const std::size_t nv = out.mSrc.mNv;
    const std::size_t nsrc = out.mSrc.mParent.size();
    const std::size_t ntgt = out.mTgt.mParent.size();
    out.mOffsets.assign(ntgt + 1, 0);
    if (nsrc == 0 || ntgt == 0)
        return out;

    const NDArray& spts = rSourceSimp.Points();
    const std::size_t sdim = rSourceSimp.PointDim();
    const NDArray& tpts = rTargetSimp.Points();
    const std::size_t tdim = rTargetSimp.PointDim();

    // Typed views hoisted once: no per-element dtype dispatch in the loops.
    const detail::DoubleView sview(spts);
    const detail::DoubleView tview(tpts);
    auto point_at = [](const detail::DoubleView& rView, std::size_t dim, std::int64_t i) {
        const std::size_t o = static_cast<std::size_t>(i) * dim;
        return detail::Vec3{rView[o], dim > 1 ? rView[o + 1] : 0.0, dim > 2 ? rView[o + 2] : 0.0};
    };
    auto scoord = [&](std::size_t simp, std::size_t corner) {
        return point_at(sview, sdim, out.mSrc.mConn[simp * nv + corner]);
    };
    auto tcoord = [&](std::size_t simp, std::size_t corner) {
        return point_at(tview, tdim, out.mTgt.mConn[simp * nv + corner]);
    };

    // Broad phase: quantize every source simplex's own bounding box into a
    // shared grid (interp_cell_size's cbrt-free sizing rule, kept local since
    // anon-namespace helpers cannot be shared across files).
    double lo[3], hi[3];
    {
        const detail::Vec3 first = scoord(0, 0);
        for (int d = 0; d < 3; ++d)
            lo[d] = hi[d] = first[static_cast<std::size_t>(d)];
        for (std::size_t s = 0; s < nsrc; ++s)
            for (std::size_t k = 0; k < nv; ++k) {
                const detail::Vec3 p = scoord(s, k);
                for (int d = 0; d < 3; ++d) {
                    if (p[static_cast<std::size_t>(d)] < lo[d])
                        lo[d] = p[static_cast<std::size_t>(d)];
                    if (p[static_cast<std::size_t>(d)] > hi[d])
                        hi[d] = p[static_cast<std::size_t>(d)];
                }
            }
    }
    double max_extent = 0.0;
    for (int d = 0; d < 3; ++d)
        max_extent = std::max(max_extent, hi[d] - lo[d]);
    std::int64_t r = 1;
    while (r * r * r < static_cast<std::int64_t>(nsrc))
        ++r;
    const double cell = max_extent > 0.0 ? max_extent / static_cast<double>(r) : 1.0;

    // The source boxes, grouped into a frozen grid whose buckets list their
    // simplices ascending, as serial inserts in source order did (roadmap 5.4.1).
    std::vector<double> src_aabb(nsrc * 6);
    std::vector<detail::GridKey> box_lo(nsrc);
    std::vector<detail::GridKey> box_hi(nsrc);
    parallel_for(nsrc, [&](std::size_t s) {
        detail::Vec3 blo = scoord(s, 0);
        detail::Vec3 bhi = blo;
        for (std::size_t k = 1; k < nv; ++k) {
            const detail::Vec3 p = scoord(s, k);
            for (int d = 0; d < 3; ++d) {
                if (p[static_cast<std::size_t>(d)] < blo[static_cast<std::size_t>(d)])
                    blo[static_cast<std::size_t>(d)] = p[static_cast<std::size_t>(d)];
                if (p[static_cast<std::size_t>(d)] > bhi[static_cast<std::size_t>(d)])
                    bhi[static_cast<std::size_t>(d)] = p[static_cast<std::size_t>(d)];
            }
        }
        for (std::size_t d = 0; d < 3; ++d) {
            src_aabb[6 * s + d] = blo[d];
            src_aabb[6 * s + 3 + d] = bhi[d];
        }
        box_lo[s] = detail::bucket_key(blo.data(), cell);
        box_hi[s] = detail::bucket_key(bhi.data(), cell);
    });
    const detail::BucketTable grid = detail::build_bucket_table(cell, box_lo, box_hi);

    // Narrow phase in chunked flat buffers -> parallel-safe with O(chunks) allocations.
    const std::size_t nchunks = std::min<std::size_t>(ntgt, 8);
    const std::size_t chunk_sz = (ntgt + nchunks - 1) / nchunks;
    std::vector<std::vector<std::pair<std::int64_t, double>>> chunk_entries(nchunks);
    parallel_for(nchunks, [&](std::size_t c) {
        const std::size_t b = c * chunk_sz;
        if (b >= ntgt)
            return;
        const std::size_t e = std::min(ntgt, b + chunk_sz);
        auto& out_buf = chunk_entries[c];
        out_buf.reserve((e - b) * 8);
        std::vector<std::int64_t> cand;
        cand.reserve(128);
        for (std::size_t t = b; t < e; ++t) {
            detail::Vec3 t_corners[4] = {};
            for (std::size_t k = 0; k < nv; ++k)
                t_corners[k] = tcoord(t, k);
            detail::Vec3 tblo = t_corners[0];
            detail::Vec3 tbhi = t_corners[0];
            for (std::size_t k = 1; k < nv; ++k)
                for (int d = 0; d < 3; ++d) {
                    if (t_corners[k][static_cast<std::size_t>(d)] <
                        tblo[static_cast<std::size_t>(d)])
                        tblo[static_cast<std::size_t>(d)] =
                            t_corners[k][static_cast<std::size_t>(d)];
                    if (t_corners[k][static_cast<std::size_t>(d)] >
                        tbhi[static_cast<std::size_t>(d)])
                        tbhi[static_cast<std::size_t>(d)] =
                            t_corners[k][static_cast<std::size_t>(d)];
                }

            cand.clear();
            grid.ForEachInBox(grid.KeyOf(tblo.data()), grid.KeyOf(tbhi.data()),
                              [&](const detail::BucketView& rIds) {
                                  cand.insert(cand.end(), rIds.begin(), rIds.end());
                              });
            std::sort(cand.begin(), cand.end());
            cand.erase(std::unique(cand.begin(), cand.end()), cand.end());

            const std::size_t start_sz = out_buf.size();
            for (std::int64_t s : cand) {
                // Continuously disjoint boxes cannot overlap: measure is exactly 0.
                const double* sb = &src_aabb[6 * static_cast<std::size_t>(s)];
                if (sb[3] < tblo[0] || sb[0] > tbhi[0] || sb[4] < tblo[1] || sb[1] > tbhi[1] ||
                    sb[5] < tblo[2] || sb[2] > tbhi[2])
                    continue;
                detail::Vec3 s_corners[4];
                for (std::size_t k = 0; k < nv; ++k)
                    s_corners[k] = scoord(static_cast<std::size_t>(s), k);
                const double measure = nv == 3
                                           ? cons_clip_triangle_triangle_area(t_corners, s_corners)
                                           : cons_clip_tetra_tetra_volume(t_corners, s_corners);
                if (measure > 0.0)
                    out_buf.emplace_back(s, measure);
            }
            out.mOffsets[t + 1] = out_buf.size() - start_sz;
        }
    });

    for (std::size_t t = 0; t < ntgt; ++t)
        out.mOffsets[t + 1] += out.mOffsets[t];
    out.mEntries.resize(out.mOffsets[ntgt]);
    for (std::size_t c = 0; c < nchunks; ++c) {
        const std::size_t b = c * chunk_sz;
        if (b < ntgt && !chunk_entries[c].empty())
            std::copy(chunk_entries[c].begin(), chunk_entries[c].end(),
                      out.mEntries.begin() + static_cast<std::ptrdiff_t>(out.mOffsets[b]));
    }

    return out;
}

// -------------------------------------------------------------------------
// Accumulate one requested array's conservative remap: reads component
// values from `rValueSource.CellData(rSourceName, block)` (resolved through
// the source simplex's own global-parent index, indexing the block the
// *original* source mesh assigns that parent to), scatters
// `value * measure` into per-target-cell accumulators using `rOverlap`, and
// returns one Float64 NDArray per target cell block.
// -------------------------------------------------------------------------
std::vector<NDArray> cons_accumulate_array(const Mesh& rTarget, const ConsOverlap& rOverlap,
                                           const Mesh& rValueSource, const std::string& rSourceName,
                                           const std::vector<double>& rCoveredMeasure,
                                           const std::vector<double>& rOwnMeasure, double eps_rel,
                                           double defaultValue, std::vector<char>& rUncovered) {
    const std::size_t comps = data_num_components(rValueSource.CellData(rSourceName, 0));
    const std::vector<std::int64_t> src_bases = detail::block_bases(rValueSource);
    const std::size_t total_tgt =
        static_cast<std::size_t>(detail::total_cells(detail::block_bases(rTarget)));

    std::vector<double> numerator(total_tgt * comps, 0.0);

    // Serial scatter (target simplex -> its original target cell), ascending
    // target-simplex index -- floating-point addition is not associative, so
    // this many-to-few fold must not be parallelised (data_average.cpp's
    // cell-to-point averaging documents the identical rule).
    std::vector<const NDArray*> src_blocks(src_bases.size() > 0 ? src_bases.size() - 1 : 0);
    std::vector<std::unique_ptr<detail::DoubleView>> src_views(src_blocks.size());
    for (std::size_t b = 0; b < src_blocks.size(); ++b) {
        src_blocks[b] = &rValueSource.CellData(rSourceName, b);
        src_views[b] = std::make_unique<detail::DoubleView>(*src_blocks[b]);
    }
    const std::size_t ntgt = rOverlap.mTgt.mParent.size();
    for (std::size_t t = 0; t < ntgt; ++t) {
        const std::int64_t parent = rOverlap.mTgt.mParent[t];
        double* out_row = numerator.data() + static_cast<std::size_t>(parent) * comps;
        for (std::size_t ei = rOverlap.mOffsets[t]; ei < rOverlap.mOffsets[t + 1]; ++ei) {
            const auto& sm = rOverlap.mEntries[ei];
            const std::int64_t src_parent =
                rOverlap.mSrc.mParent[static_cast<std::size_t>(sm.first)];
            const auto br = detail::global_to_block_row(src_bases, src_parent);
            const detail::DoubleView& src_arr = *src_views[br.first];
            for (std::size_t c = 0; c < comps; ++c)
                out_row[c] += sm.second * src_arr[static_cast<std::size_t>(br.second) * comps + c];
        }
    }

    if (rUncovered.empty())
        rUncovered.assign(total_tgt, 0);
    for (std::size_t g = 0; g < total_tgt; ++g) {
        const bool covered = rOwnMeasure[g] > 0.0 && rCoveredMeasure[g] / rOwnMeasure[g] >= eps_rel;
        if (!covered) {
            rUncovered[g] = 1;
            for (std::size_t c = 0; c < comps; ++c)
                numerator[g * comps + c] = defaultValue;
        } else {
            for (std::size_t c = 0; c < comps; ++c)
                numerator[g * comps + c] /= rCoveredMeasure[g];
        }
    }

    std::vector<NDArray> out_blocks;
    out_blocks.reserve(rTarget.NumCellBlocks());
    std::size_t base = 0;
    const NDArray& sample = rValueSource.CellData(rSourceName, 0);
    std::vector<std::size_t> shape = sample.Shape();
    for (const auto cb : rTarget.CellRange()) {
        const std::size_t ncells = cb.NumCells();
        std::vector<std::size_t> block_shape = shape;
        if (block_shape.empty())
            block_shape = {ncells};
        else
            block_shape[0] = ncells;
        NDArray arr = NDArray::Uninit(DType::Float64, block_shape);
        double* o = arr.As<double>();
        for (std::size_t c = 0; c < ncells * comps; ++c)
            o[c] = numerator[base * comps + c];
        out_blocks.push_back(std::move(arr));
        base += ncells;
    }
    return out_blocks;
}

}  // namespace

ConservativeInterpolateConflict conservative_interpolate_conflict_from_name(
    const std::string& rName) {
    return detail::transfer_conflict_from_name<ConservativeInterpolateConflict>(
        "conservative_interpolate", rName);
}

Mesh conservative_interpolate(const Mesh& rSource, const Mesh& rTarget,
                              const ConservativeInterpolateOptions& rOptions) {
    if (rSource.NumPoints() == 0)
        throw std::invalid_argument(
            "meshio++: conservative_interpolate: the source mesh has no points");

    const int src_dim = cons_max_dim(rSource);
    const int tgt_dim = cons_max_dim(rTarget);
    if (src_dim != tgt_dim || (src_dim != 2 && src_dim != 3))
        throw std::invalid_argument(
            "meshio++: conservative_interpolate: source and target must share the same maximum "
            "topological dimension (2 or 3); got source=" +
            std::to_string(src_dim) + ", target=" + std::to_string(tgt_dim));
    const bool want_tet = src_dim == 3;

    // --- resolve which arrays transfer (validation before any work) --------
    std::vector<std::string> point_names;
    std::vector<std::string> cell_names;
    if (rOptions.mArrays.empty()) {
        point_names = rSource.PointDataNames();
        cell_names = rSource.CellDataNames();
    } else {
        for (const std::string& name : rOptions.mArrays) {
            bool any = false;
            if (rSource.HasPointData(name)) {
                point_names.push_back(name);
                any = true;
            }
            if (rSource.HasCellData(name)) {
                cell_names.push_back(name);
                any = true;
            }
            if (!any)
                throw std::invalid_argument(detail::transfer_unknown_array_message(
                    "conservative_interpolate", rSource, name));
        }
    }
    for (const std::string& name : cell_names) {
        if (rSource.CellDataNumBlocks(name) != rSource.NumCellBlocks())
            throw std::invalid_argument("meshio++: conservative_interpolate: source cell_data '" +
                                        name + "' does not have one array per cell block");
    }

    std::vector<std::string> point_out(point_names.size());
    for (std::size_t i = 0; i < point_names.size(); ++i)
        point_out[i] = detail::transfer_resolve_name("conservative_interpolate", rTarget, true,
                                                     point_names[i], rOptions.mOnConflict);
    std::vector<std::string> cell_out(cell_names.size());
    for (std::size_t i = 0; i < cell_names.size(); ++i)
        cell_out[i] = detail::transfer_resolve_name("conservative_interpolate", rTarget, false,
                                                    cell_names[i], rOptions.mOnConflict);

    if (point_names.empty() && cell_names.empty())
        return detail::clone_mesh(rTarget);

    // --- simplexify both meshes once -----------------------------------------
    ConvertCellsOptions cco;
    cco.mMode = ConvertCellsMode::Simplexify;
    cco.mRecordParentIds = true;
    const ConvertCellsResult src_simp = convert_cells(rSource, cco);
    const ConvertCellsResult tgt_simp = convert_cells(rTarget, cco);
    const std::string want = want_tet ? "tetra" : "triangle";
    auto has_simplex = [&](const Mesh& rMesh) {
        for (const auto cb : rMesh.CellRange())
            if (cb.Type() == want && cb.NumCells() > 0)
                return true;
        return false;
    };
    if (!has_simplex(src_simp.mMesh) || !has_simplex(tgt_simp.mMesh))
        throw std::invalid_argument(
            "meshio++: conservative_interpolate: source and target both need at least one " + want +
            " cell after simplexification");

    // --- build the shared geometric overlap structure once ------------------
    const ConsOverlap overlap =
        cons_build_overlap(rSource, rTarget, src_simp.mMesh, tgt_simp.mMesh, want_tet);

    const std::size_t total_tgt =
        static_cast<std::size_t>(detail::total_cells(detail::block_bases(rTarget)));
    std::vector<double> covered_measure(total_tgt, 0.0);
    std::vector<double> own_measure(total_tgt, 0.0);
    {
        const NDArray& tpts = tgt_simp.mMesh.Points();
        const detail::DoubleView tview(tpts);
        const std::size_t tdim = tgt_simp.mMesh.PointDim();
        const std::size_t nv = overlap.mTgt.mNv;
        for (std::size_t t = 0; t < overlap.mTgt.mParent.size(); ++t) {
            const std::int64_t parent = overlap.mTgt.mParent[t];
            detail::Vec3 corners[4];
            for (std::size_t k = 0; k < nv; ++k) {
                const std::size_t o =
                    static_cast<std::size_t>(overlap.mTgt.mConn[t * nv + k]) * tdim;
                corners[k] = detail::Vec3{tview[o], tdim > 1 ? tview[o + 1] : 0.0,
                                          tdim > 2 ? tview[o + 2] : 0.0};
            }
            own_measure[static_cast<std::size_t>(parent)] += cons_own_measure(corners, nv);
            double m = 0.0;
            for (std::size_t ei = overlap.mOffsets[t]; ei < overlap.mOffsets[t + 1]; ++ei)
                m += overlap.mEntries[ei].second;
            covered_measure[static_cast<std::size_t>(parent)] += m;
        }
    }
    constexpr double kCoverageEpsRel = 1e-9;

    Mesh out = detail::clone_mesh(rTarget);

    // --- cell_data: direct -----------------------------------------------
    std::vector<char> uncovered;
    for (std::size_t i = 0; i < cell_names.size(); ++i) {
        std::vector<NDArray> blocks =
            cons_accumulate_array(rTarget, overlap, rSource, cell_names[i], covered_measure,
                                  own_measure, kCoverageEpsRel, rOptions.mDefaultValue, uncovered);
        out.AddCellData(cell_out[i], std::move(blocks));
    }

    // --- point_data: composed via a lumped cell proxy -----------------------
    if (!point_names.empty()) {
        DataAverageOptions pd2c;
        pd2c.names = point_names;
        pd2c.suffix = kProxySuffix;
        pd2c.overwrite = true;
        const Mesh src_proxy = point_data_to_cell_data(rSource, pd2c);

        Mesh tgt_proxy_scratch = detail::clone_geometry(rTarget);
        for (std::size_t i = 0; i < point_names.size(); ++i) {
            const std::string proxy_name = point_names[i] + kProxySuffix;
            std::vector<NDArray> blocks = cons_accumulate_array(
                rTarget, overlap, src_proxy, proxy_name, covered_measure, own_measure,
                kCoverageEpsRel, rOptions.mDefaultValue, uncovered);
            tgt_proxy_scratch.AddCellData(proxy_name, std::move(blocks));
        }

        DataAverageOptions c2pd;
        for (const std::string& name : point_names)
            c2pd.names.push_back(name + kProxySuffix);
        c2pd.weight = CellPointWeight::Measure;
        c2pd.suffix = "";
        c2pd.overwrite = true;
        const Mesh tgt_points = cell_data_to_point_data(tgt_proxy_scratch, c2pd);
        for (std::size_t i = 0; i < point_names.size(); ++i)
            out.AddPointData(
                point_out[i],
                detail::data_owned_copy(tgt_points.PointData(point_names[i] + kProxySuffix)));
    }

    const std::size_t n_uncovered =
        static_cast<std::size_t>(std::count(uncovered.begin(), uncovered.end(), char{1}));
    if (n_uncovered > 0)
        log::warn(
            "meshio++: conservative_interpolate: {} of {} target cells had no source overlap; "
            "filled with default_value = {}",
            n_uncovered, total_tgt, rOptions.mDefaultValue);

    return out;
}

}  // namespace meshioplusplus
