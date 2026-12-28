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

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <utility>
#include <vector>

// Project includes
#include "tet_flips.hpp"
#include "geometry_utils.hpp"

// Project includes (private, not installed)
#include "../operations/smooth_odt.hpp"
#include "fem_kernels.hpp"
#include "slot_runs.hpp"
#include "vertex_cell_csr.hpp"
#include "visit_levels.hpp"

namespace meshioplusplus {
namespace detail {

void tet_flip_fill_q(const std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                     double eps_vol6, TetFlipQ& rQ) {
    if (rQ.size() != rTets.size())
        rQ.assign(rTets.size(), std::numeric_limits<double>::quiet_NaN());
    parallel_for(rTets.size(), [&](std::size_t t) {
        if (std::isnan(rQ[t]))
            rQ[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6);
    });
}

void tet_flip_compact(std::vector<TetFlipTet>& rTets, const std::vector<std::uint8_t>& rAlive,
                      const std::vector<TetFlipTet>& rNew, TetFlipQ* pQ) {
    std::size_t w = 0;
    for (std::size_t t = 0; t < rAlive.size(); ++t) {
        if (!rAlive[t])
            continue;
        if (w != t) {
            rTets[w] = rTets[t];
            if (pQ != nullptr)
                (*pQ)[w] = (*pQ)[t];
        }
        ++w;
    }
    rTets.resize(w);
    rTets.insert(rTets.end(), rNew.begin(), rNew.end());
    if (pQ != nullptr) {
        pQ->resize(w);
        pQ->resize(rTets.size(), std::numeric_limits<double>::quiet_NaN());
    }
}

std::vector<std::uint8_t> tet_flip_bad_vertices(std::size_t N, const std::vector<TetFlipTet>& rTets,
                                                const TetFlipQ& rQ, double SkipAbove) {
    std::vector<std::uint8_t> bad(N, 0);
    for (std::size_t t = 0; t < rTets.size(); ++t)
        if (!(rQ[t] >= SkipAbove))
            for (const std::int64_t v : rTets[t])
                bad[static_cast<std::size_t>(v)] = 1;
    return bad;
}

// --- 3-2 sub-pass ------------------------------------------------------------
// Every interior edge shared by exactly three tets forming a ring is a
// candidate: replace the three tets with two capping the ring triangle, iff the
// two caps tile the same trigonal bipyramid (a signed-volume tiling test) and
// the worse cap beats the worst of the three old tets.
std::int64_t tet_flip_pass_32(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                              double min_improve, double eps_len, double eps_vol6) {
    const std::size_t nt = rTets.size();
    std::vector<std::uint8_t> alive(nt, 1);

    // Every (edge key, tet) sorted (a total order: `sort_by_bucket` gives one
    // sequence on every backend): each run is one edge's tets in ascending
    // tet order -- what the former hash map's per-edge vector held -- and the
    // runs come in ascending key order, the order that map's keys were
    // sorted into for a deterministic sweep.
    const auto& kEdges = kTetEdgesLexicographic;
    if (static_cast<std::uint64_t>(rXyz.size() / 3) >= (std::uint64_t{1} << 32) ||
        static_cast<std::uint64_t>(nt) >= (std::uint64_t{1} << 32))
        throw std::invalid_argument("tet_flip_pass_32: at most 2^32 points and tets");
    struct EdgeRec {
        std::array<std::uint32_t, 2> mKey;
        std::uint32_t mTet;
    };
    std::vector<EdgeRec> recs;
    recs.reserve(nt * 6);
    for (std::size_t t = 0; t < nt; ++t)
        for (auto& ev : kEdges) {
            const auto key = tet_flip_edge_key(rTets[t][static_cast<std::size_t>(ev[0])],
                                               rTets[t][static_cast<std::size_t>(ev[1])]);
            recs.push_back(
                {{static_cast<std::uint32_t>(key[0]), static_cast<std::uint32_t>(key[1])},
                 static_cast<std::uint32_t>(t)});
        }
    detail::sort_by_bucket(
        recs, rXyz.size() / 3, [](const EdgeRec& rR) { return rR.mKey[0]; },
        [](const EdgeRec& a, const EdgeRec& b) {
            return a.mKey != b.mKey ? a.mKey < b.mKey : a.mTet < b.mTet;
        });

    std::vector<TetFlipTet> new_tets;
    std::int64_t applied = 0;
    for (std::size_t r0 = 0, r1 = 0; r0 < recs.size(); r0 = r1) {
        for (r1 = r0 + 1; r1 < recs.size() && recs[r1].mKey == recs[r0].mKey; ++r1) {
        }
        const std::int64_t uu = recs[r0].mKey[0], vv = recs[r0].mKey[1];
        // the alive tets on this edge
        std::array<std::size_t, 3> ring_tets{};
        int nr = 0;
        bool too_many = false;
        for (std::size_t r = r0; r < r1; ++r) {
            const std::size_t t = recs[r].mTet;
            if (!alive[t])
                continue;
            if (nr >= 3) {
                too_many = true;
                break;
            }
            ring_tets[static_cast<std::size_t>(nr++)] = t;
        }
        if (too_many || nr != 3)
            continue;
        // ring vertices: nodes != u,v across the three tets; must be exactly
        // three distinct, each appearing in exactly two tets.
        std::array<std::int64_t, 3> others{};
        std::array<int, 3> ocount{0, 0, 0};
        int no = 0;
        bool bad = false;
        for (int r = 0; r < 3 && !bad; ++r)
            for (int k = 0; k < 4; ++k) {
                const std::int64_t nd =
                    rTets[ring_tets[static_cast<std::size_t>(r)]][static_cast<std::size_t>(k)];
                if (nd == uu || nd == vv)
                    continue;
                int idx = -1;
                for (int o = 0; o < no; ++o)
                    if (others[static_cast<std::size_t>(o)] == nd)
                        idx = o;
                if (idx < 0) {
                    if (no >= 3) {
                        bad = true;
                        break;
                    }
                    others[static_cast<std::size_t>(no)] = nd;
                    ocount[static_cast<std::size_t>(no)] = 1;
                    ++no;
                } else {
                    ++ocount[static_cast<std::size_t>(idx)];
                }
            }
        if (bad || no != 3 || ocount[0] != 2 || ocount[1] != 2 || ocount[2] != 2)
            continue;

        std::int64_t a = others[0], b = others[1], c = others[2];
        const Vec3 pu = tet_flip_point(rXyz, uu), pv = tet_flip_point(rXyz, vv);
        Vec3 pa = tet_flip_point(rXyz, a), pb = tet_flip_point(rXyz, b),
             pc = tet_flip_point(rXyz, c);
        if (detail::tet_volume6(pa, pb, pc, pu) < 0.0) {
            std::swap(b, c);
            std::swap(pb, pc);
        }
        // u on the positive side of (a,b,c); a valid removal needs v strictly on
        // the far side, and the two caps must tile the three old tets.
        if (detail::tet_volume6(pa, pb, pc, pv) >= -eps_vol6)
            continue;
        const double vcap1 = detail::tet_volume6(pa, pb, pc, pu);  // > 0
        const double vcap2 =
            detail::tet_volume6(pa, pc, pb, pv);  // stored orientation, should be > 0
        if (vcap1 <= eps_vol6 || vcap2 <= eps_vol6)
            continue;
        double old_sum = 0.0;
        for (int r = 0; r < 3; ++r)
            old_sum += std::fabs(detail::tet_volume6(
                tet_flip_point(rXyz, rTets[ring_tets[static_cast<std::size_t>(r)]][0]),
                tet_flip_point(rXyz, rTets[ring_tets[static_cast<std::size_t>(r)]][1]),
                tet_flip_point(rXyz, rTets[ring_tets[static_cast<std::size_t>(r)]][2]),
                tet_flip_point(rXyz, rTets[ring_tets[static_cast<std::size_t>(r)]][3])));
        const double new_sum = vcap1 + vcap2;
        if (std::fabs(new_sum - old_sum) > 1e-9 * old_sum + eps_vol6)
            continue;  // not a clean tiling -> non-convex / invalid
        const TetFlipTet cap1{a, b, c, uu}, cap2{a, c, b, vv};
        const double q_new = std::min(tet_flip_quality_tet(rXyz, cap1, eps_len),
                                      tet_flip_quality_tet(rXyz, cap2, eps_len));
        double q_old = 1.0;
        for (int r = 0; r < 3; ++r)
            q_old = std::min(
                q_old,
                tet_flip_quality_tet(rXyz, rTets[ring_tets[static_cast<std::size_t>(r)]], eps_len));
        if (q_new <= q_old + min_improve)
            continue;
        for (int r = 0; r < 3; ++r)
            alive[ring_tets[static_cast<std::size_t>(r)]] = 0;
        new_tets.push_back(cap1);
        new_tets.push_back(cap2);
        ++applied;
    }

    tet_flip_compact(rTets, alive, new_tets, nullptr);
    return applied;
}

// --- the worst-cell objective (OptimizeVolumeObjective::Worst) ---------------
// The objective is the least dihedral angle. Every move below is accepted only
// when it raises the least angle of the tets it touches, so the least angle of
// the mesh never drops: the relocation pass is guarded vertex by vertex, the
// topological moves compare the worst new tet with the worst old one, and the
// worst-cell smoothing accepts a step only when its vertex's star improves.

// The least dihedral angle of a tet, in degrees, whatever its orientation; 0
// for a degenerate tet. The shared kernel (detail/fem_kernels.hpp), moved
// there verbatim so adapt_volume measures exactly what this operation does.
inline double tet_flip_min_dihedral(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                    const Vec3& rD) {
    return detail::tet_min_dihedral(rA, rB, rC, rD);
}

double tet_flip_min_dihedral_tet(const std::vector<double>& rXyz, const TetFlipTet& t) {
    return tet_flip_min_dihedral(tet_flip_point(rXyz, t[0]), tet_flip_point(rXyz, t[1]),
                                 tet_flip_point(rXyz, t[2]), tet_flip_point(rXyz, t[3]));
}

// The worst-cell quality of a tet as stored: its least dihedral angle when it
// is positively oriented by more than the volume tolerance, else -1, so an
// inverted or flat tet is never accepted and never mistaken for a good one.
double tet_flip_worst_q(const std::vector<double>& rXyz, const TetFlipTet& t, double eps_vol6) {
    const Vec3 a = tet_flip_point(rXyz, t[0]), b = tet_flip_point(rXyz, t[1]),
               c = tet_flip_point(rXyz, t[2]), d = tet_flip_point(rXyz, t[3]);
    if (detail::tet_volume6(a, b, c, d) <= eps_vol6)
        return -1.0;
    return tet_flip_min_dihedral(a, b, c, d);
}

// The tets around each vertex (CSR, ascending tet order).
TetFlipStar tet_flip_star(std::size_t N, const std::vector<TetFlipTet>& rTets) {
    TetFlipStar s;
    vertex_cell_csr(rTets, N, s.mStart, s.mTets);
    return s;
}

/// Below it a level of a wavefront over the vertices runs serially.
constexpr std::size_t kTetFlipLevelGrain = 16;

// The levels of vertex visits that read and write only the vertex's star.
template <class VisitsT, class VertexOfT>
VisitLevels tet_flip_levels(std::size_t N, const VisitsT& rVisits, VertexOfT VertexOf,
                            const std::vector<TetFlipTet>& rTets, const TetFlipStar& rStar) {
    return visit_levels(N, rVisits, VertexOf, [&](std::size_t V, auto Conflict) {
        for (std::int64_t k = rStar.mStart[V]; k < rStar.mStart[V + 1]; ++k)
            for (const std::int64_t w :
                 rTets[static_cast<std::size_t>(rStar.mTets[static_cast<std::size_t>(k)])])
                Conflict(w);
    });
}

// One ODT pass, then the guard: a vertex whose star's least angle fell below
// what it was before the pass goes back, in ascending order, until no moved
// vertex's star is worse than before. Every tet that changed has a moved
// vertex, so no tet ends below the least angle the pass started from.
//
// A tet's quality changes only when one of its vertices goes back, so each is
// computed ahead of the walk, in `parallel_for`. The walk runs level by level
// (`tet_flip_levels`): the step back of a vertex drops the qualities of its
// star, which are computed again when a vertex asks for them. Most steps back
// are decided before that, by a tet whose quality is known, and a tet with
// every vertex back has the quality it had before the pass.
std::int64_t tet_flip_guarded_odt(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                                  const std::vector<std::uint8_t>& rPinned,
                                  const SmoothOptions& rOdt, double eps_vol6, TetFlipQ* pQ) {
    const std::size_t n = rXyz.size() / 3;
    const std::vector<double> before = rXyz;
    const TetFlipStar star = tet_flip_star(n, rTets);
    detail::smooth_odt_pass(rXyz, rTets, rPinned, rOdt, star.mStart, star.mTets);
    std::vector<std::uint8_t> moved(n, 0);
    std::vector<std::int64_t> work;
    for (std::size_t i = 0; i < n; ++i)
        if (rXyz[3 * i] != before[3 * i] || rXyz[3 * i + 1] != before[3 * i + 1] ||
            rXyz[3 * i + 2] != before[3 * i + 2]) {
            moved[i] = 1;
            work.push_back(static_cast<std::int64_t>(i));
        }
    if (work.empty())
        return 0;
    const std::size_t nt = rTets.size();
    TetFlipQ own_q;
    TetFlipQ& q = pQ != nullptr ? *pQ : own_q;
    if (q.size() != nt)
        q.assign(nt, std::numeric_limits<double>::quiet_NaN());
    const auto touched = [&](std::size_t t) {
        return moved[static_cast<std::size_t>(rTets[t][0])] ||
               moved[static_cast<std::size_t>(rTets[t][1])] ||
               moved[static_cast<std::size_t>(rTets[t][2])] ||
               moved[static_cast<std::size_t>(rTets[t][3])];
    };
    parallel_for(nt, [&](std::size_t t) {
        if (std::isnan(q[t]) && touched(t))
            q[t] = tet_flip_worst_q(before, rTets[t], eps_vol6);
    });
    std::vector<double> floor(n, 0.0);
    parallel_for(work.size(), [&](std::size_t k) {
        const auto v = static_cast<std::size_t>(work[k]);
        double m = 180.0;
        for (std::int64_t i = star.mStart[v]; i < star.mStart[v + 1]; ++i)
            m = std::min(m, q[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(i)])]);
        floor[v] = m;
    });
    const TetFlipQ q_before = q;
    parallel_for(nt, [&](std::size_t t) {
        if (touched(t))
            q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6);
    });
    // Whether a tet of `v`'s star is below the floor of `v`: first among the
    // qualities that are known.
    const auto worse = [&](std::size_t v) {
        bool dropped = false;
        for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k) {
            const auto t = static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)]);
            if (q[t] < floor[v])
                return true;
            dropped = dropped || std::isnan(q[t]);
        }
        for (std::int64_t k = star.mStart[v]; dropped && k < star.mStart[v + 1]; ++k) {
            const auto t = static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)]);
            if (!std::isnan(q[t]))
                continue;
            q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6);
            if (q[t] < floor[v])
                return true;
        }
        return false;
    };
    const VisitLevels levels =
        tet_flip_levels(n, work, [](std::int64_t v) { return v; }, rTets, star);
    std::vector<std::uint8_t> asked(moved);
    std::vector<std::uint8_t> back(work.size());
    for (bool again = true; again;) {
        std::fill(back.begin(), back.end(), 0);
        levels.ForEach(
            [&](std::size_t i, std::size_t v) {
                if (!asked[v] || !moved[v] || !worse(v))
                    return;
                back[i] = 1;
                for (std::size_t d = 0; d < 3; ++d)
                    rXyz[3 * v + d] = before[3 * v + d];
                moved[v] = 0;
                for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k) {
                    const auto t =
                        static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)]);
                    q[t] = touched(t) ? std::numeric_limits<double>::quiet_NaN() : q_before[t];
                }
            },
            kTetFlipLevelGrain);
        // The next round asks the vertices around the ones that went back.
        std::fill(asked.begin(), asked.end(), 0);
        again = false;
        for (std::size_t i = 0; i < back.size(); ++i) {
            if (!back[i])
                continue;
            const std::size_t v = levels.mItems[i];
            for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k)
                for (const std::int64_t w :
                     rTets[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)])]) {
                    asked[static_cast<std::size_t>(w)] = 1;
                    again = true;
                }
        }
    }
    parallel_for(nt, [&](std::size_t t) {
        if (std::isnan(q[t]) && touched(t))
            q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6);
    });
    std::int64_t count = 0;
    for (std::size_t i = 0; i < n; ++i)
        count += moved[i];
    return count;
}

namespace {

// `tet_flip_worst_q` when that is above the bar, else a number that is not.
double tet_flip_worst_q_over(const std::vector<double>& rXyz, const TetFlipTet& t, double eps_vol6,
                             const detail::TetDihedralBar& rBar) {
    const Vec3 a = tet_flip_point(rXyz, t[0]), b = tet_flip_point(rXyz, t[1]),
               c = tet_flip_point(rXyz, t[2]), d = tet_flip_point(rXyz, t[3]);
    if (detail::tet_volume6(a, b, c, d) <= eps_vol6)
        return -1.0;
    return rBar.Over(a, b, c, d);
}

// One edge's scratch for `tet_flip_edge_removal_eval`; capacity is kept
// across the edges one thread evaluates.
struct TetFlipEdgeScratch {
    std::vector<std::size_t> mRingTets;
    std::vector<std::int64_t> mRing;
    std::vector<std::array<std::int64_t, 2>> mLink;
    std::vector<double> mBest;
    std::vector<int> mPick;
    std::vector<TetFlipTet> mMade;
    std::vector<std::array<int, 2>> mTodo;
};

// The edge removal of the edge (uu, vv) whose tets are `rS.mRingTets`, judged
// against the pass's original tets and their qualities `rTetQ`: true, with the
// new tets in `rS.mMade`, when the best triangulation of the ring beats the
// worst old tet and tiles the ring. A pure function of its inputs (the
// coordinates do not change during a flip pass), so a verdict computed ahead
// of the sweep is the one the sweep would compute.
bool tet_flip_edge_removal_eval(const std::vector<double>& rXyz,
                                const std::vector<TetFlipTet>& rTets,
                                const std::vector<double>& rTetQ, std::int64_t uu, std::int64_t vv,
                                double min_improve, double eps_vol6, int max_ring, double SkipAbove,
                                TetFlipEdgeScratch& rS) {
    const std::vector<std::size_t>& ring_tets = rS.mRingTets;
    std::vector<std::int64_t>& ring = rS.mRing;
    std::vector<std::array<std::int64_t, 2>>& link = rS.mLink;
    std::vector<double>& best = rS.mBest;
    std::vector<int>& pick = rS.mPick;
    std::vector<TetFlipTet>& made = rS.mMade;
    std::vector<std::array<int, 2>>& todo = rS.mTodo;
    const int k = static_cast<int>(ring_tets.size());
    if (k < 3 || k > max_ring)
        return false;
    double q_old = 180.0;
    for (const std::size_t t : ring_tets)
        q_old = std::min(q_old, rTetQ[t]);
    if (q_old >= SkipAbove)
        return false;  // every tet around the edge is already good enough
    // Each tet holds one ring edge (a, b); chain them into a closed cycle.
    link.assign(static_cast<std::size_t>(k), std::array<std::int64_t, 2>{});
    for (int i = 0; i < k; ++i) {
        int w = 0;
        for (std::int64_t nd : rTets[ring_tets[static_cast<std::size_t>(i)]])
            if (nd != uu && nd != vv && w < 2)
                link[static_cast<std::size_t>(i)][static_cast<std::size_t>(w++)] = nd;
    }
    ring.assign(1, link[0][0]);
    std::int64_t prev_tet = 0, cur = link[0][1];
    bool closed = false;
    for (int step = 1; step <= k; ++step) {
        if (cur == ring[0]) {
            closed = step == k;
            break;
        }
        ring.push_back(cur);
        int found = -1;
        for (int i = 0; i < k; ++i)
            if (i != prev_tet && (link[static_cast<std::size_t>(i)][0] == cur ||
                                  link[static_cast<std::size_t>(i)][1] == cur)) {
                if (found >= 0) {
                    found = -2;  // a ring vertex on three tets: not a simple ring
                    break;
                }
                found = i;
            }
        if (found < 0)
            break;
        prev_tet = found;
        const auto& l = link[static_cast<std::size_t>(found)];
        cur = l[0] == cur ? l[1] : l[0];
    }
    if (!closed || static_cast<int>(ring.size()) != k)
        return false;  // a boundary edge (open fan) or a non-manifold one
    // Orient the ring so that (r_i, r_j, r_l, u) is positive for i < j < l.
    const Vec3 pu = tet_flip_point(rXyz, uu), pv = tet_flip_point(rXyz, vv);
    double turn =
        detail::tet_volume6(pu, pv, tet_flip_point(rXyz, ring[0]), tet_flip_point(rXyz, ring[1]));
    // The sign of a flat tet says nothing: that of another then.
    for (std::size_t i = 1; std::fabs(turn) <= eps_vol6 && i < ring.size(); ++i)
        turn = detail::tet_volume6(pu, pv, tet_flip_point(rXyz, ring[i]),
                                   tet_flip_point(rXyz, ring[(i + 1) % ring.size()]));
    if (turn > 0.0)
        std::reverse(ring.begin() + 1, ring.end());

    double old_sum = 0.0;
    for (const std::size_t t : ring_tets) {
        const TetFlipTet& o = rTets[t];
        old_sum +=
            std::fabs(detail::tet_volume6(tet_flip_point(rXyz, o[0]), tet_flip_point(rXyz, o[1]),
                                          tet_flip_point(rXyz, o[2]), tet_flip_point(rXyz, o[3])));
    }
    // best[i][l]: the best least angle over triangulations of r_i .. r_l.
    const auto kk = static_cast<std::size_t>(k);
    constexpr double none = -std::numeric_limits<double>::infinity();
    best.assign(kk * kk, std::numeric_limits<double>::infinity());
    pick.assign(kk * kk, -1);
    // A triangulation counts only when all of it is above `bar`, so a part at
    // or below it is as good as none, and what cannot beat `b` is not measured.
    const double bar = q_old + min_improve;
    const detail::TetDihedralBar mark(bar);
    const auto tri_q = [&](int i, int j, int l, double Beat) {
        const TetFlipTet a{ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(j)],
                           ring[static_cast<std::size_t>(l)], uu};
        const TetFlipTet b{ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(l)],
                           ring[static_cast<std::size_t>(j)], vv};
        const double qa = tet_flip_worst_q_over(rXyz, a, eps_vol6, mark);
        if (qa < 0.0 || !(qa > bar) || !(qa > Beat))
            return none;
        const double qb = tet_flip_worst_q(rXyz, b, eps_vol6);
        return qb < 0.0 ? none : std::min(qa, qb);
    };
    for (int len = 2; len < k; ++len)
        for (int i = 0; i + len < k; ++i) {
            const int l = i + len;
            double b = none;
            int arg = -1;
            for (int j = i + 1; j < l; ++j) {
                const double sides =
                    std::min(best[static_cast<std::size_t>(i) * kk + static_cast<std::size_t>(j)],
                             best[static_cast<std::size_t>(j) * kk + static_cast<std::size_t>(l)]);
                if (!(sides > b) || !(sides > bar))
                    continue;
                const double q = std::min(sides, tri_q(i, j, l, b));
                if (q > b) {
                    b = q;
                    arg = j;
                }
            }
            best[static_cast<std::size_t>(i) * kk + static_cast<std::size_t>(l)] = b;
            pick[static_cast<std::size_t>(i) * kk + static_cast<std::size_t>(l)] = arg;
        }
    const double q_new = best[kk - 1];
    if (!(q_new > bar))
        return false;
    made.clear();
    todo.assign(1, std::array<int, 2>{0, k - 1});
    while (!todo.empty()) {
        const auto [i, l] = todo.back();
        todo.pop_back();
        if (l - i < 2)
            continue;
        const int j = pick[static_cast<std::size_t>(i) * kk + static_cast<std::size_t>(l)];
        made.push_back({ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(j)],
                        ring[static_cast<std::size_t>(l)], uu});
        made.push_back({ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(l)],
                        ring[static_cast<std::size_t>(j)], vv});
        todo.push_back({i, j});
        todo.push_back({j, l});
    }
    double new_sum = 0.0;
    for (const TetFlipTet& o : made)
        new_sum += detail::tet_volume6(tet_flip_point(rXyz, o[0]), tet_flip_point(rXyz, o[1]),
                                       tet_flip_point(rXyz, o[2]), tet_flip_point(rXyz, o[3]));
    return !(std::fabs(new_sum - old_sum) > 1e-9 * old_sum + eps_vol6);  // a clean tiling
}

}  // namespace

// Edge removal (Klingner and Shewchuk 2007): an interior edge (u, v) whose k
// tets form a closed ring r_0 .. r_{k-1} is replaced by the 2 (k - 2) tets
// over the triangulation of the ring that maximises their least angle, found
// by the dynamic program over the triangulations of a polygon. Each triangle
// (r_i, r_j, r_l) gives the tets (r_i, r_j, r_l, u) and (r_i, r_l, r_j, v),
// both of which must be positively oriented. k = 3 is the 3-2 flip.
//
// The edges are judged first, all at once in `parallel_for`, as if every tet
// were alive (roadmap 5.35.2); the sweep then walks them in order, skipping an
// edge with a dead tet -- as it always did -- and committing a winner. An
// edge's verdict reads only the coordinates and the original tets, never which
// tets are alive, so the sweep commits exactly what the serial one did.
std::int64_t tet_flip_pass_edge_removal(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                        double min_improve, double eps_vol6, int max_ring,
                                        double SkipAbove, std::int64_t& rNum32, TetFlipQ* pQ) {
    const std::size_t nt = rTets.size();
    std::vector<std::uint8_t> alive(nt, 1);
    const auto& kEdges = kTetEdgesLexicographic;
    if (static_cast<std::uint64_t>(rXyz.size() / 3) >= (std::uint64_t{1} << 32) ||
        static_cast<std::uint64_t>(nt) >= (std::uint64_t{1} << 32))
        throw std::invalid_argument("tet_flip_pass_edge_removal: at most 2^32 points and tets");
    struct EdgeRec {
        std::array<std::uint32_t, 2> mKey;
        std::uint32_t mTet;
    };
    // Worst-cell quality of every original tet, once: an edge pass otherwise
    // recomputes it for each of the tet's six edges.
    TetFlipQ own_q;
    TetFlipQ& tet_q = pQ != nullptr ? *pQ : own_q;
    tet_flip_fill_q(rXyz, rTets, eps_vol6, tet_q);
    // Only an edge with a tet below `SkipAbove` can win.
    const std::vector<std::uint8_t> bad =
        tet_flip_bad_vertices(rXyz.size() / 3, rTets, tet_q, SkipAbove);
    std::vector<EdgeRec> recs = gather_ordered<EdgeRec>(
        nt, kTetFlipGatherBlock, [&](std::size_t t, std::vector<EdgeRec>& rItems) {
            for (auto& ev : kEdges) {
                const auto key = tet_flip_edge_key(rTets[t][static_cast<std::size_t>(ev[0])],
                                                   rTets[t][static_cast<std::size_t>(ev[1])]);
                if (!bad[static_cast<std::size_t>(key[0])] ||
                    !bad[static_cast<std::size_t>(key[1])])
                    continue;
                rItems.push_back(
                    {{static_cast<std::uint32_t>(key[0]), static_cast<std::uint32_t>(key[1])},
                     static_cast<std::uint32_t>(t)});
            }
        });
    detail::sort_by_bucket(
        recs, rXyz.size() / 3, [](const EdgeRec& rR) { return rR.mKey[0]; },
        [](const EdgeRec& a, const EdgeRec& b) {
            return a.mKey != b.mKey ? a.mKey < b.mKey : a.mTet < b.mTet;
        });

    // The edges (runs of equal keys), then each one's verdict.
    std::vector<std::size_t> run_start;
    for (std::size_t r = 0; r < recs.size(); ++r)
        if (r == 0 || recs[r].mKey != recs[r - 1].mKey)
            run_start.push_back(r);
    run_start.push_back(recs.size());
    const std::size_t num_runs = run_start.size() - 1;
    const auto fill_ring = [&](std::size_t i, TetFlipEdgeScratch& rS) {
        rS.mRingTets.clear();
        for (std::size_t r = run_start[i]; r < run_start[i + 1]; ++r)
            rS.mRingTets.push_back(recs[r].mTet);
    };
    std::vector<std::uint8_t> wins(num_runs, 0);
    parallel_for(num_runs, [&](std::size_t i) {
        const std::size_t len = run_start[i + 1] - run_start[i];
        if (len < 3 || len > static_cast<std::size_t>(std::max(max_ring, 0)))
            return;
        static thread_local TetFlipEdgeScratch scratch;
        fill_ring(i, scratch);
        if (tet_flip_edge_removal_eval(rXyz, rTets, tet_q, recs[run_start[i]].mKey[0],
                                       recs[run_start[i]].mKey[1], min_improve, eps_vol6, max_ring,
                                       SkipAbove, scratch))
            wins[i] = 1;
    });

    std::vector<TetFlipTet> new_tets;
    std::int64_t applied = 0;
    TetFlipEdgeScratch scratch;
    for (std::size_t i = 0; i < num_runs; ++i) {
        if (!wins[i])
            continue;
        bool dead = false;
        for (std::size_t r = run_start[i]; r < run_start[i + 1] && !dead; ++r)
            dead = !alive[recs[r].mTet];
        if (dead)
            continue;
        fill_ring(i, scratch);
        tet_flip_edge_removal_eval(rXyz, rTets, tet_q, recs[run_start[i]].mKey[0],
                                   recs[run_start[i]].mKey[1], min_improve, eps_vol6, max_ring,
                                   SkipAbove, scratch);
        for (std::size_t r = run_start[i]; r < run_start[i + 1]; ++r)
            alive[recs[r].mTet] = 0;
        new_tets.insert(new_tets.end(), scratch.mMade.begin(), scratch.mMade.end());
        ++applied;
        if (run_start[i + 1] - run_start[i] == 3)
            ++rNum32;
    }

    tet_flip_compact(rTets, alive, new_tets, pQ);
    return applied;
}

// Multi-face removal (Klingner and Shewchuk 2007), the inverse of edge
// removal: the faces sandwiched between two vertices a and b -- each face f
// with the tets (f, a) and (f, b) -- that form a disc bounded by a ring of
// k <= max_ring vertices are replaced by the k tets around the new edge (a, b).
// The disc is grown from an interior face across its edges as long as the
// neighbouring face is sandwiched by the same two vertices; one face alone is
// the 2-3 flip, which its own pass handles.
std::int64_t tet_flip_pass_multi_face(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                                      double min_improve, double eps_vol6, int max_ring,
                                      double SkipAbove, TetFlipQ* pQ) {
    const std::size_t nt = rTets.size();
    if (static_cast<std::uint64_t>(rXyz.size() / 3) >= (std::uint64_t{1} << 32) ||
        static_cast<std::uint64_t>(nt) * 4 >= (std::uint64_t{1} << 32))
        throw std::invalid_argument("tet_flip_pass_multi_face: at most 2^32 points and 2^30 tets");
    std::vector<std::uint8_t> alive(nt, 1);
    // Worst-cell quality of every original tet, once (each is met by up to
    // four faces here, and again by the disc's old-quality minimum).
    TetFlipQ own_q;
    TetFlipQ& tet_q = pQ != nullptr ? *pQ : own_q;
    tet_flip_fill_q(rXyz, rTets, eps_vol6, tet_q);

    // Slot 4 t + lf is the face of tet t opposite its corner lf. `link` holds
    // the slot of the same face in the other tet, or the slot itself for a
    // boundary or non-manifold face; `cands` the interior faces, in ascending
    // key order, that hold a tet below `SkipAbove`, as the slots of their two
    // tets in ascending tet order.
    std::vector<std::uint32_t> link(nt * 4);
    parallel_for(link.size(), [&](std::size_t s) { link[s] = static_cast<std::uint32_t>(s); });
    struct Cand {
        std::uint32_t mA;
        std::uint32_t mB;
    };
    std::vector<Cand> cands;
    const auto apex = [&](std::size_t Slot) { return rTets[Slot / 4][Slot % 4]; };
    {
        struct FaceRec {
            std::array<std::uint32_t, 3> mKey;
            std::uint32_t mSlot;
        };
        std::vector<FaceRec> recs(nt * 4);
        parallel_for(nt, [&](std::size_t t) {
            for (int lf = 0; lf < 4; ++lf) {
                const auto fo = tet_flip_face_ordered(rTets[t], lf);
                const auto key = tet_flip_face_key(fo[0], fo[1], fo[2]);
                const std::size_t slot = t * 4 + static_cast<std::size_t>(lf);
                recs[slot] = {
                    {static_cast<std::uint32_t>(key[0]), static_cast<std::uint32_t>(key[1]),
                     static_cast<std::uint32_t>(key[2])},
                    static_cast<std::uint32_t>(slot)};
            }
        });
        detail::sort_by_bucket(
            recs, rXyz.size() / 3, [](const FaceRec& rR) { return rR.mKey[0]; },
            [](const FaceRec& a, const FaceRec& b) {
                return a.mKey != b.mKey ? a.mKey < b.mKey : a.mSlot < b.mSlot;
            });
        for (std::size_t i = 0; i < recs.size();) {
            std::size_t j = i + 1;
            while (j < recs.size() && recs[j].mKey == recs[i].mKey)
                ++j;
            const std::uint32_t sa = recs[i].mSlot;
            const std::uint32_t sb = recs[j - 1].mSlot;
            if (j - i == 2) {
                link[sa] = sb;
                link[sb] = sa;
                if (apex(sa) != apex(sb) && !(std::min(tet_q[sa / 4], tet_q[sb / 4]) >= SkipAbove))
                    cands.push_back({sa, sb});
            }
            i = j;
        }
    }
    // A candidate whose two apexes an edge joins already is none: the edges of
    // the tets are looked up in the sorted apex pairs of the candidates, which
    // are few, rather than the other way round.
    if (!cands.empty()) {
        const auto pair_of = [&](const Cand& rC) {
            const auto key = tet_flip_edge_key(apex(rC.mA), apex(rC.mB));
            return std::array<std::uint32_t, 2>{static_cast<std::uint32_t>(key[0]),
                                                static_cast<std::uint32_t>(key[1])};
        };
        std::vector<std::array<std::uint32_t, 2>> pairs(cands.size());
        parallel_for(cands.size(), [&](std::size_t c) { pairs[c] = pair_of(cands[c]); });
        parallel_sort(pairs.begin(), pairs.end());
        pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
        // The pairs of each lower vertex.
        const std::size_t n = rXyz.size() / 3;
        std::vector<std::uint32_t> first(n + 1, 0);
        for (const auto& p : pairs)
            ++first[p[0] + std::size_t{1}];
        for (std::size_t v = 0; v < n; ++v)
            first[v + 1] += first[v];
        // Atomics as in octree_mesh.cpp: several tets may hold one pair.
        std::vector<std::atomic<std::uint8_t>> joined(pairs.size());
        parallel_for(nt, [&](std::size_t ti) {
            const TetFlipTet& t = rTets[ti];
            for (std::size_t i = 0; i < 4; ++i) {
                const auto v = static_cast<std::size_t>(t[i]);
                for (std::uint32_t p = first[v]; p < first[v + 1]; ++p)
                    for (const std::int64_t w : t)
                        if (w == static_cast<std::int64_t>(pairs[p][1]))
                            joined[p].store(1, std::memory_order_relaxed);
            }
        });
        std::vector<std::uint8_t> open(cands.size());
        parallel_for(cands.size(), [&](std::size_t c) {
            const auto it = std::lower_bound(pairs.begin(), pairs.end(), pair_of(cands[c]));
            open[c] = joined[static_cast<std::size_t>(it - pairs.begin())].load(
                          std::memory_order_relaxed) == 0;
        });
        std::size_t kept = 0;
        for (std::size_t c = 0; c < cands.size(); ++c)
            if (open[c])
                cands[kept++] = cands[c];
        cands.resize(kept);
    }
    // The apex across the face (x, y, apex) from the tet `from`, or -1.
    const auto across = [&](std::int64_t x, std::int64_t y, std::int64_t a,
                            std::size_t from) -> std::pair<std::int64_t, std::size_t> {
        const TetFlipTet& t = rTets[from];
        std::size_t lf = 0;
        while (lf < 3 && (t[lf] == x || t[lf] == y || t[lf] == a))
            ++lf;
        const std::size_t other = link[from * 4 + lf];
        if (other / 4 == from)
            return {-1, 0};
        return {apex(other), other / 4};
    };

    struct SFace {
        std::array<std::int64_t, 3> mV;
        std::size_t mTa, mTb;
    };
    struct MultiScratch {
        std::vector<SFace> mDisc;
        std::vector<std::array<std::int64_t, 3>> mSeen;
        std::vector<std::array<std::int64_t, 2>> mBnd;
        std::vector<std::array<std::int64_t, 2>> mOnce;
        std::vector<std::int64_t> mRing;
        std::vector<std::uint8_t> mUsed;
        std::vector<TetFlipTet> mMade;
    };

    // Judges a candidate among the tets of `pAlive`, or, when it is null, as if
    // every tet were alive, appending the tets whose life the verdict depends on
    // to `pConsulted` (its own two apart).
    const auto eval_cand = [&](const Cand& rC, const std::vector<std::uint8_t>* pAlive,
                               MultiScratch& rS, std::vector<std::uint32_t>* pConsulted) -> bool {
        const std::size_t ta = rC.mA / 4, tb = rC.mB / 4;
        const std::int64_t a = apex(rC.mA), b = apex(rC.mB);
        const auto fo = tet_flip_face_ordered(rTets[ta], static_cast<int>(rC.mA % 4));
        const auto seed = tet_flip_face_key(fo[0], fo[1], fo[2]);
        rS.mDisc.clear();
        rS.mDisc.push_back({seed, ta, tb});
        rS.mSeen.clear();
        rS.mSeen.push_back(seed);
        bool too_big = false;
        for (std::size_t q = 0; q < rS.mDisc.size() && !too_big; ++q) {
            const SFace f = rS.mDisc[q];
            for (int e = 0; e < 3 && !too_big; ++e) {
                const std::int64_t x = f.mV[static_cast<std::size_t>(e)];
                const std::int64_t y = f.mV[static_cast<std::size_t>((e + 1) % 3)];
                const auto [wa, na] = across(x, y, a, f.mTa);
                const auto [wb, nb] = across(x, y, b, f.mTb);
                if (wa < 0 || wa != wb || wa == a || wa == b)
                    continue;
                if (pAlive == nullptr) {
                    pConsulted->push_back(static_cast<std::uint32_t>(na));
                    pConsulted->push_back(static_cast<std::uint32_t>(nb));
                } else if (!(*pAlive)[na] || !(*pAlive)[nb]) {
                    continue;
                }
                const auto key = tet_flip_face_key(x, y, wa);
                if (std::find(rS.mSeen.begin(), rS.mSeen.end(), key) != rS.mSeen.end())
                    continue;
                rS.mSeen.push_back(key);
                rS.mDisc.push_back({key, na, nb});
                if (static_cast<int>(rS.mDisc.size()) + 2 > max_ring)
                    too_big = true;
            }
        }
        if (too_big || rS.mDisc.size() < 2)
            return false;
        // The disc's boundary: the edges one face of it uses, chained into a ring.
        rS.mBnd.clear();
        for (const SFace& f : rS.mDisc)
            for (int e = 0; e < 3; ++e)
                rS.mBnd.push_back(tet_flip_edge_key(f.mV[static_cast<std::size_t>(e)],
                                                    f.mV[static_cast<std::size_t>((e + 1) % 3)]));
        std::sort(rS.mBnd.begin(), rS.mBnd.end());
        rS.mOnce.clear();
        for (std::size_t i = 0; i < rS.mBnd.size();) {
            std::size_t j = i + 1;
            while (j < rS.mBnd.size() && rS.mBnd[j] == rS.mBnd[i])
                ++j;
            if (j - i == 1)
                rS.mOnce.push_back(rS.mBnd[i]);
            i = j;
        }
        const std::size_t k = rS.mOnce.size();
        if (k != rS.mDisc.size() + 2)
            return false;  // not a disc
        rS.mRing.assign({rS.mOnce[0][0], rS.mOnce[0][1]});
        rS.mUsed.assign(k, 0);
        rS.mUsed[0] = 1;
        bool ok = true;
        while (rS.mRing.size() < k && ok) {
            ok = false;
            for (std::size_t i = 0; i < k; ++i)
                if (!rS.mUsed[i] &&
                    (rS.mOnce[i][0] == rS.mRing.back() || rS.mOnce[i][1] == rS.mRing.back())) {
                    const std::int64_t nxt =
                        rS.mOnce[i][0] == rS.mRing.back() ? rS.mOnce[i][1] : rS.mOnce[i][0];
                    if (std::find(rS.mRing.begin(), rS.mRing.end(), nxt) != rS.mRing.end())
                        break;
                    rS.mUsed[i] = 1;
                    rS.mRing.push_back(nxt);
                    ok = true;
                    break;
                }
        }
        if (rS.mRing.size() != k)
            return false;
        const Vec3 pa = tet_flip_point(rXyz, a), pb = tet_flip_point(rXyz, b);
        const double sign = detail::tet_volume6(pa, pb, tet_flip_point(rXyz, rS.mRing[0]),
                                                tet_flip_point(rXyz, rS.mRing[1])) > 0.0
                                ? 1.0
                                : -1.0;
        rS.mMade.clear();
        double new_sum = 0.0;
        bool valid = true;
        for (std::size_t i = 0; i < k && valid; ++i) {
            TetFlipTet t{a, b, rS.mRing[i], rS.mRing[(i + 1) % k]};
            const double s6 =
                detail::tet_volume6(pa, pb, tet_flip_point(rXyz, t[2]), tet_flip_point(rXyz, t[3]));
            if (s6 * sign <= eps_vol6)
                valid = false;
            if (sign < 0.0)
                std::swap(t[2], t[3]);
            new_sum += std::fabs(s6);
            rS.mMade.push_back(t);
        }
        if (!valid)
            return false;
        double q_old = 180.0, old_sum = 0.0;
        for (const SFace& f : rS.mDisc)
            for (const std::size_t t : {f.mTa, f.mTb}) {
                q_old = std::min(q_old, tet_q[t]);
                const TetFlipTet& o = rTets[t];
                old_sum += std::fabs(
                    detail::tet_volume6(tet_flip_point(rXyz, o[0]), tet_flip_point(rXyz, o[1]),
                                        tet_flip_point(rXyz, o[2]), tet_flip_point(rXyz, o[3])));
            }
        if (std::fabs(new_sum - old_sum) > 1e-9 * old_sum + eps_vol6)
            return false;
        const double bar = q_old + min_improve;
        const detail::TetDihedralBar mark(bar);
        return std::all_of(rS.mMade.begin(), rS.mMade.end(), [&](const TetFlipTet& rT) {
            return tet_flip_worst_q_over(rXyz, rT, eps_vol6, mark) > bar;
        });
    };

    std::vector<TetFlipTet> new_tets;
    std::int64_t applied = 0;
    // On a threaded backend the candidates are judged first, all at once, as if
    // every tet were alive (roadmap 5.35.2); such a verdict stands as long as
    // every tet it consulted still is, which the serial sweep below checks. The
    // consulted tets go to one list per block of candidates.
    constexpr std::size_t block_size = 64;
    struct SpecBlock {
        std::vector<std::uint32_t> mConsulted;
        std::array<std::uint32_t, block_size + 1> mStart{};
        std::array<std::uint8_t, block_size> mWins{};
    };
    std::vector<SpecBlock> blocks;
    if constexpr (!kTetFlipSerialBackend) {
        if (cands.size() >= block_size)
            blocks.resize((cands.size() + block_size - 1) / block_size);
        parallel_for(
            blocks.size(),
            [&](std::size_t b) {
                static thread_local MultiScratch scratch;
                SpecBlock& r_block = blocks[b];
                const std::size_t first = b * block_size;
                const std::size_t count = std::min(block_size, cands.size() - first);
                for (std::size_t i = 0; i < count; ++i) {
                    r_block.mWins[i] = static_cast<std::uint8_t>(
                        eval_cand(cands[first + i], nullptr, scratch, &r_block.mConsulted));
                    r_block.mStart[i + 1] = static_cast<std::uint32_t>(r_block.mConsulted.size());
                }
            },
            1);
    }
    MultiScratch scratch;
    for (std::size_t c = 0; c < cands.size(); ++c) {
        const Cand& r_cand = cands[c];
        if (!alive[r_cand.mA / 4] || !alive[r_cand.mB / 4])
            continue;
        if (!blocks.empty()) {
            const SpecBlock& r_block = blocks[c / block_size];
            const std::size_t i = c % block_size;
            if (!r_block.mWins[i]) {
                bool stands = true;
                for (std::uint32_t k = r_block.mStart[i]; k < r_block.mStart[i + 1] && stands; ++k)
                    stands = alive[r_block.mConsulted[k]] != 0;
                if (stands)
                    continue;
            }
        }
        // A winner is judged again for its tets; it is rare.
        if (!eval_cand(r_cand, &alive, scratch, nullptr))
            continue;
        for (const SFace& f : scratch.mDisc) {
            alive[f.mTa] = 0;
            alive[f.mTb] = 0;
        }
        new_tets.insert(new_tets.end(), scratch.mMade.begin(), scratch.mMade.end());
        ++applied;
    }

    tet_flip_compact(rTets, alive, new_tets, pQ);
    return applied;
}

// Worst-cell smoothing (Freitag and Ollivier-Gooch 1997): a non-smooth ascent
// on the least dihedral angle of one vertex's star. The search direction is
// the shortest vector in the convex hull of the gradients of the angles within
// a small band of the least one (central differences); a backtracking line
// search accepts a step only when the star's least angle rises. Vertices of
// tets below `Threshold` degrees are visited worst first.

namespace {

// One thread's scratch for `tet_flip_smooth_vertex`: capacity is kept across
// the vertices a thread smooths, so a sweep allocates once per thread.
struct TetFlipSmoothScratch {
    std::vector<TetFlipTet> mLocal;
    std::vector<detail::TetApexDihedrals> mFacet;
    std::vector<std::size_t> mProbe;
    std::vector<double> mBase;
    std::vector<double> mTrial;
    std::vector<std::array<double, 3>> mAct;
    std::vector<double> mNear;
};

// Degrees per radian as `GeometryUtils::TetDihedralAnglesDeg` spells it (the
// active-set test reads its angles).
constexpr double kTetFlipGuRadToDeg = 180.0 / MathUtils::kPi;

// A cosine margin far above the error of `std::cos`/`std::acos` (an ulp or
// so) and far below any gap the decisions below care about: a cosine that
// clears a threshold's cosine by more than this decides the comparison of
// the angles without an `acos` (acos is decreasing with slope at least 1).
constexpr double kTetFlipCosMargin = 1e-9;

// Smooth vertex `v` of `rStar` once (the body of the worst-first sweep):
// reads the coordinates of v and of its star's vertices, writes only v's.
// Returns whether v moved.
bool tet_flip_smooth_vertex(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                            const TetFlipStar& rStar, std::size_t v, double eps_vol6,
                            TetFlipSmoothScratch& rS) {
    const auto v64 = static_cast<std::int64_t>(v);
    std::vector<TetFlipTet>& local = rS.mLocal;
    std::vector<detail::TetApexDihedrals>& facet = rS.mFacet;
    std::vector<std::size_t>& probe = rS.mProbe;
    std::vector<double>& base = rS.mBase;
    std::vector<double>& trial = rS.mTrial;
    std::vector<std::array<double, 3>>& act = rS.mAct;
    std::vector<double>& near = rS.mNear;
    // The star's tets with v as corner 0, so a move of v moves corner 0.
    local.clear();
    facet.clear();
    double shortest = std::numeric_limits<double>::infinity();
    for (std::int64_t k = rStar.mStart[v]; k < rStar.mStart[v + 1]; ++k) {
        const TetFlipTet& t =
            rTets[static_cast<std::size_t>(rStar.mTets[static_cast<std::size_t>(k)])];
        local.push_back(t);
        std::array<Vec3, 3> others{};
        std::size_t corner = 0, i = 0;
        for (std::size_t c = 0; c < 4; ++c)
            if (t[c] == v64)
                corner = c;
            else
                others[i++] = tet_flip_point(rXyz, t[c]);
        facet.emplace_back(others, corner);
        for (std::int64_t w : t)
            if (w != v64) {
                const Vec3 d = detail::vec3_sub(tet_flip_point(rXyz, w), tet_flip_point(rXyz, v64));
                shortest = std::min(shortest, std::sqrt(detail::vec3_dot(d, d)));
            }
    }
    // The star's least dihedral angle at x, or -1 when a tet is no longer
    // positively oriented. A line-search probe is only compared with
    // `fx + 1e-9`, so it passes that as `Floor`: the least angle of the star
    // can only fall as more tets are looked at, so once one tet is at or below
    // `Floor` the probe is rejected whatever the others hold, and the walk
    // stops. The value then returned is not the star's least angle, only a
    // number at or below `Floor`: a caller that passes a `Floor` reads the
    // comparison and nothing else. The walk starts with the tet that stopped
    // the last one (`probe` is its own order: `local` keeps its order, which
    // the gradient's active set and the Frank-Wolfe step depend on, bit for
    // bit).
    //
    // The least angle is taken over cosines (roadmap 5.29): an angle whose
    // cosine is more than `kTetAcosSkip` below the largest cosine whose acos
    // was taken -- in any tet walked so far -- cannot be the least, so after
    // every tet `m` is exactly the least angle of the tets walked, as the
    // former per-tet `tet_min_dihedral` minimum was, and the walk stops at
    // the same tet. A cosine above `Floor`'s by `kTetFlipCosMargin` is an
    // angle below `Floor` with no acos taken.
    //
    // Most cosines need not be known that well: `TetApexDihedrals::Squares`
    // tells to `kOff` which of them can be the largest or pass `Floor`'s, and
    // only those are taken as `tet_dihedral_cosine` rounds them. A walk that
    // reaches the end writes the squares of the star at x to `pSq` (by `local`
    // index): an accepted probe's tell which angles can be in the next
    // iteration's active set. An infinite one tells nothing.
    probe.resize(local.size());
    for (std::size_t i = 0; i < probe.size(); ++i)
        probe[i] = i;
    constexpr double off = detail::TetApexDihedrals::kOff;
    const auto corners = [&](std::size_t I, const Vec3& rAt, Vec3(&rP)[4]) {
        const TetFlipTet& t = local[I];
        for (std::size_t c = 0, k = 0; c < 4; ++c)
            rP[c] = t[c] == v64 ? rAt : facet[I].mP[k++];
    };
    // `Floor`, and what a cosine and a square have to pass to be below it.
    struct Bar {
        double mFloor;
        double mCos = std::numeric_limits<double>::infinity();
        double mNear = -std::numeric_limits<double>::infinity();  // below: surely above `Floor`
        double mSquare = std::numeric_limits<double>::infinity();
        explicit Bar(double Floor) : mFloor(Floor) {
            if (Floor >= 0.0 && Floor <= 180.0) {
                const double c = std::cos(Floor / kTetRadToDeg);
                mCos = c + kTetFlipCosMargin;
                mNear = c - kTetFlipCosMargin;
                if (mCos > 0.0)
                    mSquare = (mCos + off) * (mCos + off);
            } else if (Floor < 0.0) {
                mNear = 2.0;
            }
        }
    };
    const auto f_at = [&](const Vec3& x, const Bar& rBar, double* pSq) {
        const double floor = rBar.mFloor, c_floor = rBar.mCos, sq_floor = rBar.mSquare;
        double m = 180.0;
        double c_most = -2.0;
        // The cosines whose acos may be the least, taken at the end; one that may
        // stop the walk is taken there.
        near.clear();
        for (std::size_t k = 0; k < probe.size(); ++k) {
            const std::size_t i = probe[k];
            double* sq = pSq + 6 * i;
            // The angles that can be the least: of a tetrahedron, one is under
            // 71 degrees, so their cosines are over 0.3.
            unsigned ask = 63;
            const bool wide = facet[i].Squares(x, sq);
            if (wide) {
                const double most = std::max({sq[0], sq[1], sq[2], sq[3], sq[4], sq[5]});
                if (most > sq_floor) {
                    std::swap(probe[0], probe[k]);
                    return floor;
                }
                const double least = std::max(most, c_most > 0.0 ? c_most * c_most : 0.0);
                ask = 0;
                for (std::size_t e = 0; e < 6; ++e)
                    ask |= sq[e] > least - 4.0 * off ? 1U << e : 0U;
            } else {
                std::fill(sq, sq + 6, std::numeric_limits<double>::infinity());
            }
            const bool positive = wide && facet[i].VolumeAbove(x, eps_vol6);
            if (positive && ask == 0)
                continue;
            Vec3 p[4];
            corners(i, x, p);
            if (!positive && detail::tet_volume6_inlined(p[0], p[1], p[2], p[3]) <= eps_vol6)
                return -1.0;
            double cs[6];
            bool degenerate = false;
            for (std::size_t e = 0; e < 6; ++e) {
                if ((ask >> e & 1U) == 0)
                    continue;
                const double c = detail::tet_dihedral_cosine(p, e);
                cs[e] = c;
                if (c > c_floor) {
                    // An angle below Floor (or a degenerate face pair, a 0
                    // angle): the probe is rejected here, as it was.
                    std::swap(probe[0], probe[k]);
                    return floor;
                }
                degenerate = degenerate || c > 1.0;
            }
            if (degenerate) {
                m = std::min(m, 0.0);  // tet_min_dihedral's 0
            } else {
                for (std::size_t e = 0; e < 6; ++e) {
                    if ((ask >> e & 1U) == 0)
                        continue;
                    const double c = cs[e];
                    if (!(c > c_most - kTetAcosSkip))
                        continue;
                    if (c < rBar.mNear)
                        near.push_back(c);
                    else
                        m = std::min(m, std::acos(c) * kTetRadToDeg);
                    c_most = std::max(c_most, c);
                }
            }
            if (m <= floor) {
                std::swap(probe[0], probe[k]);
                return m;
            }
        }
        for (const double c : near)
            if (c > c_most - kTetAcosSkip)
                m = std::min(m, std::acos(c) * kTetRadToDeg);
        return m;
    };
    Vec3 x = tet_flip_point(rXyz, v64);
    const Vec3 x0 = x;
    base.resize(6 * local.size());
    trial.resize(6 * local.size());
    double fx = f_at(x, Bar(-std::numeric_limits<double>::infinity()), base.data());
    if (fx < 0.0 || !std::isfinite(shortest) || !(shortest > 0.0))
        return false;
    const double h = 1e-6 * shortest;
    for (int iter = 0; iter < 8; ++iter) {
        // The active set: angles within a band of the least; only they are
        // differentiated (central differences). An angle is inactive when it
        // is above `fx + band`, decided on its cosine unless the cosine is
        // within `kTetFlipCosMargin` of the band's (then on its angle,
        // exactly as before). A NaN cosine is a 0 angle, or a NaN one: never
        // above the band, so active.
        const double band = 1e-3 + 1e-6 * fx;
        const double top = fx + band;
        const bool cos_ok = top >= 0.0 && top <= 180.0;
        const double c_top = cos_ok ? std::cos(top / kTetFlipGuRadToDeg) : 0.0;
        const auto inactive = [&](double c) {
            if (std::isnan(c) || c > 1.0)
                return false;  // NaN, or a degenerate pair's 0 angle
            if (cos_ok) {
                if (c < c_top - kTetFlipCosMargin)
                    return true;
                if (c > c_top + kTetFlipCosMargin)
                    return false;
            }
            return std::acos(c) * kTetFlipGuRadToDeg > top;
        };
        const double sq_top =
            cos_ok && c_top > 2.0 * kTetFlipCosMargin
                ? (c_top - 2.0 * kTetFlipCosMargin) * (c_top - 2.0 * kTetFlipCosMargin)
                : -std::numeric_limits<double>::infinity();
        act.clear();
        // Per tet, the central differences of each active angle; `act` keeps
        // ascending angle order, and each difference is the same pure function
        // of the same inputs as before (`TetDihedralAngleDeg` is entry `j` of
        // `TetDihedralAnglesDeg`, bit for bit).
        for (std::size_t ti = 0; ti < local.size(); ++ti) {
            unsigned active = 0;
            Vec3 at[4];
            bool known = false;
            for (std::size_t j = 0; j < 6; ++j) {
                if (base[6 * ti + j] < sq_top)
                    continue;
                if (!known)
                    corners(ti, x, at);
                known = true;
                if (!inactive(detail::tet_dihedral_cosine(at, j)))
                    active |= 1U << j;
            }
            if (active == 0)
                continue;
            Vec3 pp[3][4], pm[3][4];
            for (int d = 0; d < 3; ++d) {
                Vec3 xp = x, xm = x;
                xp[static_cast<std::size_t>(d)] += h;
                xm[static_cast<std::size_t>(d)] -= h;
                corners(ti, xp, pp[d]);
                corners(ti, xm, pm[d]);
            }
            for (std::size_t j = 0; j < 6; ++j) {
                if ((active & (1U << j)) == 0)
                    continue;
                std::array<double, 3> g{};
                for (std::size_t d = 0; d < 3; ++d) {
                    const double ap = GeometryUtils::TetDihedralAngleDeg(
                        pp[d][0], pp[d][1], pp[d][2], pp[d][3], j, /*GuardZero=*/true);
                    const double am = GeometryUtils::TetDihedralAngleDeg(
                        pm[d][0], pm[d][1], pm[d][2], pm[d][3], j, /*GuardZero=*/true);
                    g[d] = (ap - am) / (2.0 * h);
                }
                act.push_back(g);
            }
        }
        if (act.empty())
            break;
        // The shortest vector in their convex hull (Frank-Wolfe).
        std::array<double, 3> g = act[0];
        for (int it = 0; it < 64 && act.size() > 1; ++it) {
            std::size_t best_i = 0;
            double best_dot = std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < act.size(); ++i) {
                const double dt = g[0] * act[i][0] + g[1] * act[i][1] + g[2] * act[i][2];
                if (dt < best_dot) {
                    best_dot = dt;
                    best_i = i;
                }
            }
            const std::array<double, 3> s{act[best_i][0] - g[0], act[best_i][1] - g[1],
                                          act[best_i][2] - g[2]};
            const double ss = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
            const double gs = -(g[0] * s[0] + g[1] * s[1] + g[2] * s[2]);
            if (ss <= 0.0 || gs <= 1e-15 * ss)
                break;
            const double lam = std::min(1.0, gs / ss);
            for (int c = 0; c < 3; ++c)
                g[static_cast<std::size_t>(c)] += lam * s[static_cast<std::size_t>(c)];
        }
        const double gn = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 0.0) || !std::isfinite(gn))
            break;  // stationary: no direction raises every active angle
        bool stepped = false;
        const Bar bar(fx + 1e-9);
        double alpha = 0.2 * shortest;
        for (int k = 0; k < 14; ++k) {
            const Vec3 y{x[0] + alpha * g[0] / gn, x[1] + alpha * g[1] / gn,
                         x[2] + alpha * g[2] / gn};
            const double fy = f_at(y, bar, trial.data());
            if (fy > fx + 1e-9) {
                x = y;
                fx = fy;
                base.swap(trial);  // the walk reached the end: every square at y
                stepped = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!stepped)
            break;
    }
    if (x == x0)
        return false;
    for (int d = 0; d < 3; ++d)
        rXyz[3 * v + static_cast<std::size_t>(d)] = x[static_cast<std::size_t>(d)];
    return true;
}

}  // namespace

// The sweep visits the vertices worst first, each seeing the coordinates its
// predecessors left (Gauss-Seidel). It runs as a wavefront (roadmap 5.35.1):
// a vertex's level is one more than the highest level of its star's vertices
// visited before it, so the vertices of one level share no star -- none reads
// a coordinate another writes -- and every star vertex visited before (after)
// a vertex is on a lower (higher) level. Running the levels in turn, each in
// `parallel_for`, therefore gives every vertex exactly the coordinates the
// serial sweep gave it: the result is the serial one, bit for bit, on every
// backend and at every thread count.
std::int64_t tet_flip_smooth_worst(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                                   const std::vector<std::uint8_t>& rFixed, double eps_vol6,
                                   double Threshold, TetFlipQ* pQ) {
    const std::size_t n = rXyz.size() / 3;
    TetFlipQ own_q;
    TetFlipQ& q = pQ != nullptr ? *pQ : own_q;
    tet_flip_fill_q(rXyz, rTets, eps_vol6, q);
    const TetFlipStar star = tet_flip_star(n, rTets);
    std::vector<std::pair<double, std::int64_t>> order;
    for (std::size_t v = 0; v < n; ++v) {
        if (rFixed[v] || star.mStart[v] == star.mStart[v + 1])
            continue;
        double m = 180.0;
        for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k)
            m = std::min(m, q[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)])]);
        if (m < Threshold && m >= 0.0)
            order.push_back({m, static_cast<std::int64_t>(v)});
    }
    std::sort(order.begin(), order.end());
    if (order.empty())
        return 0;

    const VisitLevels levels = tet_flip_levels(
        n, order, [](const std::pair<double, std::int64_t>& rEntry) { return rEntry.second; },
        rTets, star);
    std::vector<std::uint8_t> moved(order.size(), 0);
    levels.ForEach(
        [&](std::size_t i, std::size_t v) {
            static thread_local TetFlipSmoothScratch scratch;
            moved[i] = tet_flip_smooth_vertex(rXyz, rTets, star, v, eps_vol6, scratch);
        },
        1);
    std::int64_t improved = 0;
    for (std::size_t i = 0; i < moved.size(); ++i) {
        if (!moved[i])
            continue;
        ++improved;
        if (pQ != nullptr)
            for (std::int64_t k = star.mStart[levels.mItems[i]];
                 k < star.mStart[levels.mItems[i] + 1]; ++k)
                q[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)])] =
                    std::numeric_limits<double>::quiet_NaN();
    }
    return improved;
}

bool tet_flip_smooth_one(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                         const TetFlipStar& rStar, std::size_t V, double eps_vol6) {
    static thread_local TetFlipSmoothScratch scratch;
    return tet_flip_smooth_vertex(rXyz, rTets, rStar, V, eps_vol6, scratch);
}

// The boundary vertices: those on a face only one tet has.
std::vector<std::uint8_t> tet_flip_boundary_mask(std::size_t N,
                                                 const std::vector<TetFlipTet>& rTets) {
    std::vector<std::array<std::int64_t, 3>> faces;
    faces.reserve(rTets.size() * 4);
    for (const TetFlipTet& t : rTets)
        for (int lf = 0; lf < 4; ++lf) {
            const auto fo = tet_flip_face_ordered(t, lf);
            faces.push_back(tet_flip_face_key(fo[0], fo[1], fo[2]));
        }
    detail::sort_by_bucket(
        faces, N, [](const std::array<std::int64_t, 3>& rF) { return rF[0]; }, std::less<>());
    std::vector<std::uint8_t> on(N, 0);
    for (std::size_t i = 0; i < faces.size();) {
        std::size_t j = i + 1;
        while (j < faces.size() && faces[j] == faces[i])
            ++j;
        if (j - i == 1)
            for (std::int64_t v : faces[i])
                on[static_cast<std::size_t>(v)] = 1;
        i = j;
    }
    return on;
}

}  // namespace detail
}  // namespace meshioplusplus
