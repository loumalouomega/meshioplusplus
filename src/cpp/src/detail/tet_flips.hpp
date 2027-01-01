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

#pragma once

/**
 * @file detail/tet_flips.hpp
 * @brief The topological moves and guarded smoothing of `optimize_volume`,
 * shared with `adapt_volume`: the 2-3 and 3-2 flips, edge removal and
 * multi-face removal (Shewchuk 2002; Klingner and Shewchuk 2007), the guarded
 * ODT relocation and the worst-cell smoothing (Freitag and Ollivier-Gooch
 * 1997), over a flat xyz buffer and a vector of tetrahedra.
 *
 * Moved verbatim from `optimize_volume.cpp` (only the names changed: the
 * `optvol_` prefix is `tet_flip_`), so `optimize_volume`'s golden digests and
 * the determinism baselines pin it. A move touches interior faces and edges
 * only: a face with one tetrahedron in the vector given is never flipped, so a
 * caller keeps a face fixed by leaving one side of it out of the vector.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "fem_kernels.hpp"
#include "ordered_blocks.hpp"
#include "predicates.hpp"
#include "slot_runs.hpp"

namespace meshioplusplus {
namespace detail {

// True when no parallel backend is compiled in (`parallel_for` is a plain
// loop). The flip passes then skip their speculative parallel phase, which
// only costs there, and run the lazy serial loop (the same commits).
inline constexpr bool kTetFlipSerialBackend =
#if defined(MESHIOPLUSPLUS_PARALLEL_STL) || defined(MESHIOPLUSPLUS_PARALLEL_THREADS) || \
    defined(MESHIOPLUSPLUS_PARALLEL_OPENMP) || defined(MESHIOPLUSPLUS_PARALLEL_TBB) ||  \
    defined(MESHIOPLUSPLUS_PARALLEL_KOKKOS)
    false;
#else
    true;
#endif

// Of entries that are only set to a number: under it a thread takes longer to start than
// to set them all.
inline constexpr std::size_t kTetFlipFillGrain = 1 << 15;

// --- tiny geometry over a flat xyz buffer ------------------------------------

inline Vec3 tet_flip_point(const std::vector<double>& rXyz, std::int64_t v) {
    const std::size_t o = static_cast<std::size_t>(v) * 3;
    return {rXyz[o], rXyz[o + 1], rXyz[o + 2]};
}

// Six times the signed volume of a tetra (`detail::tet_volume6`) is the sign
// of its orientation and 6*|volume|; it serves both the convexity/validity
// tests and the tiling checks (no division, no in-sphere test anywhere). The
// per-corner factor of the scaled Jacobian is `detail::det_unit3`, the kernel
// `quality` reports with.

// Orientation-normalised scaled Jacobian in [0, 1]: the tet is measured on its
// positively-oriented reordering, so a negatively-stored but well-shaped tet
// reads as good and a degenerate one as 0. This is exactly the metric
// `compute_quality`/`quality` reports for a tetra (`sqrt(2) * min corner det of
// unit outgoing edges`), so the before/after numbers this operation reports
// line up with what a user sees from `quality`.
inline double tet_flip_quality(const Vec3& q0, const Vec3& q1, const Vec3& q2, const Vec3& q3,
                               double eps_len) {
    Vec3 p0 = q0, p1 = q1, p2 = q2, p3 = q3;
    if (detail::tet_volume6(p0, p1, p2, p3) < 0.0)
        std::swap(p2, p3);  // reorder to positive orientation
    const double j0 = detail::det_unit3(detail::vec3_sub(p1, p0), detail::vec3_sub(p2, p0),
                                        detail::vec3_sub(p3, p0), eps_len);
    const double j1 = detail::det_unit3(detail::vec3_sub(p2, p1), detail::vec3_sub(p0, p1),
                                        detail::vec3_sub(p3, p1), eps_len);
    const double j2 = detail::det_unit3(detail::vec3_sub(p0, p2), detail::vec3_sub(p1, p2),
                                        detail::vec3_sub(p3, p2), eps_len);
    const double j3 = detail::det_unit3(detail::vec3_sub(p0, p3), detail::vec3_sub(p2, p3),
                                        detail::vec3_sub(p1, p3), eps_len);
    if (!(std::isfinite(j0) && std::isfinite(j1) && std::isfinite(j2) && std::isfinite(j3)))
        return 0.0;
    const double sj = std::sqrt(2.0) * std::min({j0, j1, j2, j3});
    return std::isfinite(sj) && sj > 0.0 ? sj : 0.0;
}

/// A tetrahedron as its four point ids (the same layout as `TetCorners`).
using TetFlipTet = std::array<std::int64_t, 4>;

inline double tet_flip_quality_tet(const std::vector<double>& rXyz, const TetFlipTet& t,
                                   double eps_len) {
    return tet_flip_quality(tet_flip_point(rXyz, t[0]), tet_flip_point(rXyz, t[1]),
                            tet_flip_point(rXyz, t[2]), tet_flip_point(rXyz, t[3]), eps_len);
}

// Store a tet in positive orientation (swap the last two corners if needed).
// Exact: the rounded volume of a nearly flat tet can have the wrong sign, and
// a tet stored inside out overlaps its neighbours as soon as a vertex moves.
inline TetFlipTet tet_flip_orient_positive(const std::vector<double>& rXyz, TetFlipTet t) {
    const auto at = [&](std::size_t K) { return rXyz.data() + 3 * static_cast<std::size_t>(t[K]); };
    // `orient3d` is positive when the last point lies below the first three.
    if (orient3d(at(0), at(1), at(2), at(3)) > 0.0)
        std::swap(t[2], t[3]);
    return t;
}

inline std::array<std::int64_t, 3> tet_flip_face_key(std::int64_t a, std::int64_t b,
                                                     std::int64_t c) {
    std::array<std::int64_t, 3> f{a, b, c};
    std::sort(f.begin(), f.end());
    return f;
}
inline std::array<std::int64_t, 2> tet_flip_edge_key(std::int64_t a, std::int64_t b) {
    return a < b ? std::array<std::int64_t, 2>{a, b} : std::array<std::int64_t, 2>{b, a};
}

// The three corners of tet `t` other than local corner `lf`, IN t's own order
// (so their winding relative to the apex t[lf] is preserved).
inline std::array<std::int64_t, 3> tet_flip_face_ordered(const TetFlipTet& t, int lf) {
    std::array<std::int64_t, 3> f{};
    int w = 0;
    for (int k = 0; k < 4; ++k)
        if (k != lf)
            f[static_cast<std::size_t>(w++)] = t[static_cast<std::size_t>(k)];
    return f;
}

// --- the quality cache (roadmap 5.53.1) ----------------------------------------
// The flip passes and the relocations of the worst-cell schedule all measure
// tets with `tet_flip_worst_q`, a pure function of the coordinates of four
// points. A caller that runs several of them on one tet vector passes the same
// `TetFlipQ`: entry t is the quality of tet t, NaN when it is not known. A pass
// compacts it with the tets it compacts (a new tet's entry is NaN), and a pass
// that moves points forgets the tets around them.
using TetFlipQ = std::vector<double>;

// Sizes `rQ` for `rTets` and computes the entries that are not known.
void tet_flip_fill_q(const std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                     double eps_vol6, TetFlipQ& rQ);

// Ends a flip pass: the surviving tets in ascending order, then the new ones,
// with `pQ` (when given, one entry per tet of `rTets`) following them.
void tet_flip_compact(std::vector<TetFlipTet>& rTets, const std::vector<std::uint8_t>& rAlive,
                      const std::vector<TetFlipTet>& rNew, TetFlipQ* pQ);

/// Tets to a block of the passes' record lists (`gather_ordered`).
inline constexpr std::size_t kTetFlipGatherBlock = 4096;

// The vertices of the tets whose quality is below `SkipAbove` (all of them when
// it is infinite): a face or edge none of whose tets is below it has a vertex
// without the mark only if no such tet holds it, so a pass whose moves need
// one bad tet tabulates only the faces and edges with every vertex marked.
std::vector<std::uint8_t> tet_flip_bad_vertices(std::size_t N, const std::vector<TetFlipTet>& rTets,
                                                const TetFlipQ& rQ, double SkipAbove);

// --- 2-3 sub-pass ------------------------------------------------------------
// Every interior triangular face shared by two tets is a candidate: replace the
// two tets with three around the segment joining their apexes, iff the segment
// lies inside the (convex) union -- a pure signed-volume test -- and the worst
// of the three new tets is strictly better than the worst of the two old ones.
/// One face of one tet: its points in ascending order, and 4 t + local face.
struct TetFlipFaceRec {
    std::array<std::uint32_t, 3> mKey;
    std::uint32_t mSlot;
};

inline TetFlipFaceRec tet_flip_face_rec(const TetFlipTet& rTet, std::size_t Tet, int Face) {
    const auto fo = tet_flip_face_ordered(rTet, Face);
    const auto key = tet_flip_face_key(fo[0], fo[1], fo[2]);
    return {{static_cast<std::uint32_t>(key[0]), static_cast<std::uint32_t>(key[1]),
             static_cast<std::uint32_t>(key[2])},
            static_cast<std::uint32_t>(Tet * 4 + static_cast<std::size_t>(Face))};
}

/// Sorts by key, then slot.
inline void tet_flip_sort_faces(std::vector<TetFlipFaceRec>& rRecords, std::size_t NumPoints) {
    sort_by_bucket(
        rRecords, NumPoints, [](const TetFlipFaceRec& rR) { return rR.mKey[0]; },
        [](const TetFlipFaceRec& a, const TetFlipFaceRec& b) {
            return a.mKey != b.mKey ? a.mKey < b.mKey : a.mSlot < b.mSlot;
        },
        [](const TetFlipFaceRec& a, const TetFlipFaceRec& b) {
            const auto rest = [](const TetFlipFaceRec& rR) {
                return std::uint64_t{rR.mKey[1]} << 32 | rR.mKey[2];
            };
            const std::uint64_t x = rest(a), y = rest(b);
            return x != y ? x < y : a.mSlot < b.mSlot;
        });
}

/// One edge of one tet: its points in ascending order, and the tet.
struct TetFlipEdgeRec {
    std::array<std::uint32_t, 2> mKey;
    std::uint32_t mTet;
};

/// Sorts by key, then tet.
inline void tet_flip_sort_edges(std::vector<TetFlipEdgeRec>& rRecords, std::size_t NumPoints) {
    sort_by_bucket(
        rRecords, NumPoints, [](const TetFlipEdgeRec& rR) { return rR.mKey[0]; },
        [](const TetFlipEdgeRec& a, const TetFlipEdgeRec& b) {
            return a.mKey != b.mKey ? a.mKey < b.mKey : a.mTet < b.mTet;
        },
        [](const TetFlipEdgeRec& a, const TetFlipEdgeRec& b) {
            return (std::uint64_t{a.mKey[1]} << 32 | a.mTet) <
                   (std::uint64_t{b.mKey[1]} << 32 | b.mTet);
        });
}

// `tet_flip_worst_q(rXyz, t, eps_vol6) > Bar`, with `rMark` made for `Bar`.
inline bool tet_flip_worst_q_passes(const std::vector<double>& rXyz, const TetFlipTet& t,
                                    double eps_vol6, double Bar, const TetDihedralBar& rMark) {
    const Vec3 a = tet_flip_point(rXyz, t[0]), b = tet_flip_point(rXyz, t[1]),
               c = tet_flip_point(rXyz, t[2]), d = tet_flip_point(rXyz, t[3]);
    return tet_volume6(a, b, c, d) <= eps_vol6 ? -1.0 > Bar : rMark.Passed(a, b, c, d);
}

// `pQ` is the quality cache; `rQuality` must then be `tet_flip_worst_q`.
template <class TQuality>
std::int64_t tet_flip_pass_23(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                              double min_improve, double eps_vol6, TQuality&& rQuality,
                              double SkipAbove = std::numeric_limits<double>::infinity(),
                              TetFlipQ* pQ = nullptr) {
    const std::size_t nt = rTets.size();
    std::vector<std::uint8_t> alive(nt, 1);

    // Every (face key, slot) of every tet, slot = 4 t + local face, sorted (a
    // total order, so there is one sequence on every backend):
    // equal faces form runs in slot order, so a run gives each face's count
    // and its tets with no hashing.
    if (static_cast<std::uint64_t>(rXyz.size() / 3) >= (std::uint64_t{1} << 32) ||
        static_cast<std::uint64_t>(nt) * 4 >= (std::uint64_t{1} << 32))
        throw std::invalid_argument("tet_flip_pass_23: at most 2^32 points and 2^30 tets");
    // With a quality cache the qualities are known up front, and only a face
    // with a tet below `SkipAbove` can win: the others are not tabulated.
    std::vector<std::uint8_t> bad;
    if (pQ != nullptr) {
        tet_flip_fill_q(rXyz, rTets, eps_vol6, *pQ);
        bad = tet_flip_bad_vertices(rXyz.size() / 3, rTets, *pQ, SkipAbove);
    }
    std::vector<TetFlipFaceRec> recs;
    if (pQ == nullptr) {
        recs.resize(nt * 4);
        parallel_for(nt, [&](std::size_t t) {
            for (int lf = 0; lf < 4; ++lf)
                recs[t * 4 + static_cast<std::size_t>(lf)] = tet_flip_face_rec(rTets[t], t, lf);
        });
    } else {
        recs = gather_ordered<TetFlipFaceRec>(
            nt, kTetFlipGatherBlock, [&](std::size_t t, std::vector<TetFlipFaceRec>& rItems) {
                for (int lf = 0; lf < 4; ++lf) {
                    const auto fo = tet_flip_face_ordered(rTets[t], lf);
                    if (bad[static_cast<std::size_t>(fo[0])] &&
                        bad[static_cast<std::size_t>(fo[1])] &&
                        bad[static_cast<std::size_t>(fo[2])])
                        rItems.push_back(tet_flip_face_rec(rTets[t], t, lf));
                }
            });
    }
    tet_flip_sort_faces(recs, rXyz.size() / 3);
    // The slot across each face that two tets share; the slot itself for a
    // boundary, non-manifold or untabulated face. The count of a face's slots
    // is kept modulo 256, as the former `std::uint8_t` counter kept it.
    std::vector<std::uint32_t> across(nt * 4);
    parallel_for(
        across.size(), [&](std::size_t s) { across[s] = static_cast<std::uint32_t>(s); },
        kTetFlipFillGrain);
    for (std::size_t i = 0; i < recs.size();) {
        std::size_t j = i + 1;
        while (j < recs.size() && recs[j].mKey == recs[i].mKey)
            ++j;
        if (((j - i) & 255U) == 2U)
            for (std::size_t r = i; r < j; ++r)
                across[recs[r].mSlot] = recs[r].mSlot / 4 == recs[j - 2].mSlot / 4
                                            ? recs[j - 1].mSlot
                                            : recs[j - 2].mSlot;
        i = j;
    }
    std::vector<TetFlipFaceRec>().swap(recs);

    // The quality of an original tet is a pure function of the (unchanged)
    // coordinates; it is computed (in `parallel_for`, `rQuality` must be safe
    // to call concurrently) only for the tets of a face that passes the
    // geometric tests below, as the serial pass always did -- most faces
    // fail them, and a quality is the expensive part.
    // A quality cache holds them all already.
    std::vector<double> own_q;
    if (pQ == nullptr)
        own_q.assign(nt, std::numeric_limits<double>::quiet_NaN());
    std::vector<double>& tet_q = pQ != nullptr ? *pQ : own_q;

    // The flip across the face of slot (t, lf), judged as if every tet were
    // alive: the other tet `rU`, and the three new tets when it wins. It reads
    // the coordinates and the original tets only, so every slot is judged
    // ahead of the sweep, in parallel (roadmap 5.35.2), and the sweep -- which
    // skips a face whose other tet died, as it always did -- commits exactly
    // what the serial one did.
    const auto shape = [&](std::size_t t, int lf, std::size_t& rU, TetFlipTet& rA, TetFlipTet& rB,
                           TetFlipTet& rC) {
        const std::size_t other = across[t * 4 + static_cast<std::size_t>(lf)];
        const std::size_t u = other / 4;
        rU = u;
        if (u <= t)
            return false;  // no such face, or it is processed from its lower-id tet
        if (pQ != nullptr && std::min((*pQ)[t], (*pQ)[u]) >= SkipAbove)
            return false;  // both tets already good enough: not a worst cell
        const std::int64_t e = rTets[u][other % 4];
        const auto fo = tet_flip_face_ordered(rTets[t], lf);
        const std::int64_t d = rTets[t][static_cast<std::size_t>(lf)];

        // Orient the face so (f0,f1,f2,d) is positive; then a valid flip
        // needs e strictly on the far side (svol6 negative). The three new
        // tets are (f0,f1,e,d), (f1,f2,e,d), (f2,f0,e,d) -- positively
        // oriented in a convex union, and at least one non-positive in a
        // non-convex one (the predicate-free convexity test). Winding pinned
        // by OptimizeVolume.TwentyThreeFlipWindingIsPositiveOnAConvexUnion.
        std::int64_t f0 = fo[0], f1 = fo[1], f2 = fo[2];
        const Vec3 pf0 = tet_flip_point(rXyz, f0), pf1 = tet_flip_point(rXyz, f1),
                   pf2 = tet_flip_point(rXyz, f2), pd = tet_flip_point(rXyz, d),
                   pe = tet_flip_point(rXyz, e);
        if (detail::tet_volume6(pf0, pf1, pf2, pd) < 0.0) {
            std::swap(f1, f2);
        }
        const Vec3 g0 = tet_flip_point(rXyz, f0), g1 = tet_flip_point(rXyz, f1),
                   g2 = tet_flip_point(rXyz, f2);
        if (detail::tet_volume6(g0, g1, g2, pe) >= -eps_vol6)
            return false;  // apex e not strictly on the opposite side
        rA = {f0, f1, e, d};
        rB = {f1, f2, e, d};
        rC = {f2, f0, e, d};
        const double v_a = detail::tet_volume6(g0, g1, pe, pd);
        const double v_b = detail::tet_volume6(g1, g2, pe, pd);
        const double v_c = detail::tet_volume6(g2, g0, pe, pd);
        if (v_a <= eps_vol6 || v_b <= eps_vol6 || v_c <= eps_vol6)
            return false;  // non-convex union -> invalid flip
        return true;       // a valid flip geometrically; its quality decides
    };
    // The quality test of a face `shape` accepted (needs `tet_q` of t and u).
    const auto better = [&](std::size_t t, std::size_t u, const TetFlipTet& rA,
                            const TetFlipTet& rB, const TetFlipTet& rC) {
        const double q_old = std::min(tet_q[t], tet_q[u]);
        if (q_old >= SkipAbove)
            return false;  // both tets already good enough: not a worst cell
        const double bar = q_old + min_improve;
        if (pQ != nullptr) {
            const TetDihedralBar mark(bar);
            return tet_flip_worst_q_passes(rXyz, rA, eps_vol6, bar, mark) &&
                   tet_flip_worst_q_passes(rXyz, rB, eps_vol6, bar, mark) &&
                   tet_flip_worst_q_passes(rXyz, rC, eps_vol6, bar, mark);
        }
        return rQuality(rA) > bar && rQuality(rB) > bar && rQuality(rC) > bar;
    };
    // On a threaded backend: pass 1 finds the faces that pass the geometric
    // tests, pass 2 computes the quality of their tets, pass 3 keeps the faces
    // whose flip wins. On the serial backend all of it happens lazily in the
    // sweep below, as it always did.
    std::vector<std::uint8_t> wins;
    if constexpr (!kTetFlipSerialBackend) {
        wins.assign(nt * 4, 0);
        parallel_for(nt, [&](std::size_t t) {
            std::size_t u = 0;
            TetFlipTet a{}, b{}, c{};
            for (int lf = 0; lf < 4; ++lf)
                wins[t * 4 + static_cast<std::size_t>(lf)] =
                    static_cast<std::uint8_t>(shape(t, lf, u, a, b, c));
        });
        if (pQ == nullptr) {
            std::vector<std::uint8_t> need(nt, 0);
            for (std::size_t t = 0; t < nt; ++t)
                for (int lf = 0; lf < 4; ++lf)
                    if (wins[t * 4 + static_cast<std::size_t>(lf)]) {
                        need[t] = 1;
                        need[across[t * 4 + static_cast<std::size_t>(lf)] / 4] = 1;
                    }
            parallel_for(nt, [&](std::size_t x) {
                if (need[x] && std::isnan(tet_q[x]))
                    tet_q[x] = rQuality(rTets[x]);
            });
        }
        parallel_for(nt, [&](std::size_t t) {
            std::size_t u = 0;
            TetFlipTet a{}, b{}, c{};
            for (int lf = 0; lf < 4; ++lf) {
                std::uint8_t& w = wins[t * 4 + static_cast<std::size_t>(lf)];
                if (w) {
                    shape(t, lf, u, a, b, c);
                    w = static_cast<std::uint8_t>(better(t, u, a, b, c));
                }
            }
        });
    }
    [[maybe_unused]] const auto q_of = [&](std::size_t x) {
        if (std::isnan(tet_q[x]))
            tet_q[x] = rQuality(rTets[x]);
    };

    std::vector<TetFlipTet> new_tets;
    std::int64_t applied = 0;
    for (std::size_t t = 0; t < nt; ++t) {
        if (!alive[t])
            continue;
        for (int lf = 0; lf < 4; ++lf) {
            std::size_t u = 0;
            TetFlipTet ta{}, tb{}, tc{};
            if constexpr (kTetFlipSerialBackend) {
                if (!shape(t, lf, u, ta, tb, tc) || !alive[u])
                    continue;
                q_of(t);
                q_of(u);
                if (!better(t, u, ta, tb, tc))
                    continue;
            } else {
                if (!wins[t * 4 + static_cast<std::size_t>(lf)])
                    continue;
                shape(t, lf, u, ta, tb, tc);
                if (!alive[u])
                    continue;
            }
            alive[t] = 0;
            alive[u] = 0;
            new_tets.push_back(ta);
            new_tets.push_back(tb);
            new_tets.push_back(tc);
            ++applied;
            break;  // t is now dead
        }
    }

    tet_flip_compact(rTets, alive, new_tets, pQ);
    return applied;
}

std::int64_t tet_flip_pass_32(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                              double min_improve, double eps_len, double eps_vol6);

double tet_flip_min_dihedral_tet(const std::vector<double>& rXyz, const TetFlipTet& t);

double tet_flip_worst_q(const std::vector<double>& rXyz, const TetFlipTet& t, double eps_vol6);

struct TetFlipStar {
    std::vector<std::int64_t> mStart;
    std::vector<std::int64_t> mTets;
};

TetFlipStar tet_flip_star(std::size_t N, const std::vector<TetFlipTet>& rTets);

// `pQ`, here and in the passes below, is the optional quality cache.
std::int64_t tet_flip_guarded_odt(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                                  const std::vector<std::uint8_t>& rPinned,
                                  const SmoothOptions& rOdt, double eps_vol6,
                                  TetFlipQ* pQ = nullptr);

std::int64_t tet_flip_pass_edge_removal(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                        double min_improve, double eps_vol6, int max_ring,
                                        double SkipAbove, std::int64_t& rNum32,
                                        TetFlipQ* pQ = nullptr);

std::int64_t tet_flip_pass_multi_face(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                      double min_improve, double eps_vol6, int max_ring,
                                      double SkipAbove, TetFlipQ* pQ = nullptr);

std::int64_t tet_flip_smooth_worst(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                                   const std::vector<std::uint8_t>& rFixed, double eps_vol6,
                                   double Threshold, TetFlipQ* pQ = nullptr);

// The same climb for the one vertex V.
bool tet_flip_smooth_one(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                         const TetFlipStar& rStar, std::size_t V, double eps_vol6);

std::vector<std::uint8_t> tet_flip_boundary_mask(std::size_t N,
                                                 const std::vector<TetFlipTet>& rTets);

}  // namespace detail
}  // namespace meshioplusplus
