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
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

// Project includes
#include "tet_flips.hpp"
#include "geometry_utils.hpp"

// Project includes (private, not installed)
#include "../operations/smooth_odt.hpp"
#include "fem_kernels.hpp"

namespace meshioplusplus {
namespace detail {

// --- 3-2 sub-pass ------------------------------------------------------------
// Every interior edge shared by exactly three tets forming a ring is a
// candidate: replace the three tets with two capping the ring triangle, iff the
// two caps tile the same trigonal bipyramid (a signed-volume tiling test) and
// the worse cap beats the worst of the three old tets.
std::int64_t tet_flip_pass_32(std::vector<double>& rXyz, std::vector<TetFlipTet>& rTets,
                              double min_improve, double eps_len, double eps_vol6) {
    const std::size_t nt = rTets.size();
    std::vector<std::uint8_t> alive(nt, 1);

    // Every (edge key, tet) sorted (a total order: parallel_sort gives one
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
    parallel_sort(recs.begin(), recs.end(), [](const EdgeRec& a, const EdgeRec& b) {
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

    std::vector<TetFlipTet> out;
    out.reserve(nt);
    for (std::size_t t = 0; t < nt; ++t)
        if (alive[t])
            out.push_back(rTets[t]);
    for (const TetFlipTet& t : new_tets)
        out.push_back(t);
    rTets.swap(out);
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
    s.mStart.assign(N + 1, 0);
    for (const TetFlipTet& t : rTets)
        for (std::int64_t v : t)
            ++s.mStart[static_cast<std::size_t>(v) + 1];
    for (std::size_t i = 0; i < N; ++i)
        s.mStart[i + 1] += s.mStart[i];
    s.mTets.resize(static_cast<std::size_t>(s.mStart[N]));
    std::vector<std::int64_t> fill(s.mStart.begin(), s.mStart.end() - 1);
    for (std::size_t t = 0; t < rTets.size(); ++t)
        for (std::int64_t v : rTets[t])
            s.mTets[static_cast<std::size_t>(fill[static_cast<std::size_t>(v)]++)] =
                static_cast<std::int64_t>(t);
    return s;
}

double tet_flip_star_min(const std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                         const TetFlipStar& rStar, std::size_t V, double eps_vol6) {
    double m = 180.0;
    for (std::int64_t k = rStar.mStart[V]; k < rStar.mStart[V + 1]; ++k)
        m = std::min(
            m, tet_flip_worst_q(
                   rXyz, rTets[static_cast<std::size_t>(rStar.mTets[static_cast<std::size_t>(k)])],
                   eps_vol6));
    return m;
}

// One ODT pass, then the guard: a vertex whose star's least angle fell below
// what it was before the pass goes back, in ascending order, until no moved
// vertex's star is worse than before. Every tet that changed has a moved
// vertex, so no tet ends below the least angle the pass started from.
std::int64_t tet_flip_guarded_odt(std::vector<double>& rXyz, const std::vector<TetFlipTet>& rTets,
                                  const std::vector<std::uint8_t>& rPinned,
                                  const SmoothOptions& rOdt, double eps_vol6) {
    const std::size_t n = rXyz.size() / 3;
    const std::vector<double> before = rXyz;
    detail::smooth_odt_pass(rXyz, rTets, rPinned, rOdt);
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
    const TetFlipStar star = tet_flip_star(n, rTets);
    const std::size_t nt = rTets.size();
    std::vector<double> before_q(nt, std::numeric_limits<double>::quiet_NaN());
    std::vector<std::size_t> touched_tets;
    touched_tets.reserve(work.size() * 6);
    for (const std::int64_t v64 : work) {
        const auto v = static_cast<std::size_t>(v64);
        for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k)
            touched_tets.push_back(
                static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)]));
    }
    std::sort(touched_tets.begin(), touched_tets.end());
    touched_tets.erase(std::unique(touched_tets.begin(), touched_tets.end()), touched_tets.end());
    parallel_for(touched_tets.size(), [&](std::size_t i) {
        const std::size_t t = touched_tets[i];
        before_q[t] = tet_flip_worst_q(before, rTets[t], eps_vol6);
    });
    std::vector<double> floor(n, 0.0);
    parallel_for(work.size(), [&](std::size_t k) {
        const auto v = static_cast<std::size_t>(work[k]);
        double m = 180.0;
        for (std::int64_t j = star.mStart[v]; j < star.mStart[v + 1]; ++j)
            m = std::min(
                m, before_q[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(j)])]);
        floor[v] = m;
    });
    while (!work.empty()) {
        std::vector<std::int64_t> next;
        for (const std::int64_t v64 : work) {
            const auto v = static_cast<std::size_t>(v64);
            if (!moved[v] || tet_flip_star_min(rXyz, rTets, star, v, eps_vol6) >= floor[v])
                continue;
            for (int d = 0; d < 3; ++d)
                rXyz[3 * v + static_cast<std::size_t>(d)] =
                    before[3 * v + static_cast<std::size_t>(d)];
            moved[v] = 0;
            for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k)
                for (const std::int64_t w :
                     rTets[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)])])
                    if (moved[static_cast<std::size_t>(w)])
                        next.push_back(w);
        }
        std::sort(next.begin(), next.end());
        next.erase(std::unique(next.begin(), next.end()), next.end());
        work.swap(next);
    }
    std::int64_t count = 0;
    for (std::size_t i = 0; i < n; ++i)
        count += moved[i];
    return count;
}

namespace {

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
    const auto tri_q = [&](int i, int j, int l) {
        const TetFlipTet a{ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(j)],
                           ring[static_cast<std::size_t>(l)], uu};
        const TetFlipTet b{ring[static_cast<std::size_t>(i)], ring[static_cast<std::size_t>(l)],
                           ring[static_cast<std::size_t>(j)], vv};
        const double qa = tet_flip_worst_q(rXyz, a, eps_vol6);
        if (qa < 0.0 || !(qa > bar))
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
                const double q = std::min(sides, tri_q(i, j, l));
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
                                        double SkipAbove, std::int64_t& rNum32) {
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
    parallel_sort(recs.begin(), recs.end(), [](const EdgeRec& a, const EdgeRec& b) {
        return a.mKey != b.mKey ? a.mKey < b.mKey : a.mTet < b.mTet;
    });

    // Worst-cell quality of every original tet, once: an edge pass otherwise
    // recomputes it for each of the tet's six edges.
    std::vector<double> tet_q(nt);
    parallel_for(nt, [&](std::size_t t) { tet_q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6); });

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

    std::vector<TetFlipTet> out;
    out.reserve(nt + new_tets.size());
    for (std::size_t t = 0; t < nt; ++t)
        if (alive[t])
            out.push_back(rTets[t]);
    out.insert(out.end(), new_tets.begin(), new_tets.end());
    rTets.swap(out);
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
                                      double SkipAbove) {
    const std::size_t nt = rTets.size();
    std::vector<std::uint8_t> alive(nt, 1);
    struct FaceRec {
        std::array<std::int64_t, 3> mKey;
        std::size_t mTet;
        std::int64_t mApex;
    };
    std::vector<FaceRec> recs(nt * 4);
    parallel_for(nt, [&](std::size_t t) {
        for (int lf = 0; lf < 4; ++lf) {
            const auto fo = tet_flip_face_ordered(rTets[t], lf);
            recs[t * 4 + static_cast<std::size_t>(lf)] = {tet_flip_face_key(fo[0], fo[1], fo[2]), t,
                                                          rTets[t][static_cast<std::size_t>(lf)]};
        }
    });
    parallel_sort(recs.begin(), recs.end(), [](const FaceRec& a, const FaceRec& b) {
        return a.mKey != b.mKey ? a.mKey < b.mKey : a.mTet < b.mTet;
    });
    std::vector<std::array<std::int64_t, 2>> edges;
    edges.reserve(nt * 6);
    for (const TetFlipTet& t : rTets)
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                edges.push_back(tet_flip_edge_key(t[static_cast<std::size_t>(i)],
                                                  t[static_cast<std::size_t>(j)]));
    parallel_sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    const auto has_edge = [&](std::int64_t a, std::int64_t b) {
        return std::binary_search(edges.begin(), edges.end(), tet_flip_edge_key(a, b));
    };
    // Each tet's four neighbours, as the record on the other side of the face
    // opposite each corner; `nt * 4` for a boundary or non-manifold face.
    std::vector<std::size_t> link(nt * 4, nt * 4);
    const auto slot_of = [&](const FaceRec& rR) {
        std::size_t lf = 0;
        while (lf < 3 && rTets[rR.mTet][lf] != rR.mApex)
            ++lf;
        return rR.mTet * 4 + lf;
    };
    parallel_for(recs.size(), [&](std::size_t r) {
        const auto same = [&](std::size_t q) {
            return q < recs.size() && recs[q].mKey == recs[r].mKey;
        };
        const bool first = r == 0 || !same(r - 1);
        if (first ? same(r + 1) && !same(r + 2) : (r < 2 || !same(r - 2)) && !same(r + 1))
            link[slot_of(recs[r])] = first ? r + 1 : r - 1;
    });
    // The apex across the face (x, y, apex) from the tet `from`, or -1.
    const auto across = [&](std::int64_t x, std::int64_t y, std::int64_t apex,
                            std::size_t from) -> std::pair<std::int64_t, std::size_t> {
        const TetFlipTet& t = rTets[from];
        std::size_t lf = 0;
        while (lf < 3 && (t[lf] == x || t[lf] == y || t[lf] == apex))
            ++lf;
        const std::size_t r = link[from * 4 + lf];
        if (r == nt * 4 || recs[r].mTet == from)
            return {-1, 0};
        return {recs[r].mApex, recs[r].mTet};
    };

    struct SFace {
        std::array<std::int64_t, 3> mV;
        std::size_t mTa, mTb;
    };
    // Worst-cell quality of every original tet, once (each is met by up to
    // four faces here, and again by the disc's old-quality minimum).
    std::vector<double> tet_q(nt);
    parallel_for(nt, [&](std::size_t t) { tet_q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6); });

    struct MultiScratch {
        std::vector<SFace> mDisc;
        std::vector<std::array<std::int64_t, 3>> mSeen;
        std::vector<std::array<std::int64_t, 2>> mBnd;
        std::vector<std::array<std::int64_t, 2>> mOnce;
        std::vector<std::int64_t> mRing;
        std::vector<std::uint8_t> mUsed;
        std::vector<TetFlipTet> mMade;
        std::vector<std::size_t> mConsulted;
    };

    const auto eval_cand = [&](std::size_t r, const std::vector<std::uint8_t>* pAlive,
                               MultiScratch& rS) -> bool {
        const std::size_t ta = recs[r].mTet, tb = recs[r + 1].mTet;
        const std::int64_t a = recs[r].mApex, b = recs[r + 1].mApex;
        rS.mDisc.clear();
        rS.mDisc.push_back({recs[r].mKey, ta, tb});
        rS.mSeen.clear();
        rS.mSeen.push_back(recs[r].mKey);
        if (pAlive == nullptr) {
            rS.mConsulted.clear();
            rS.mConsulted.push_back(ta);
            rS.mConsulted.push_back(tb);
        }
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
                    rS.mConsulted.push_back(na);
                    rS.mConsulted.push_back(nb);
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
        return std::all_of(rS.mMade.begin(), rS.mMade.end(), [&](const TetFlipTet& rT) {
            return tet_flip_worst_q(rXyz, rT, eps_vol6) > q_old + min_improve;
        });
    };

    std::vector<TetFlipTet> new_tets;
    std::int64_t applied = 0;
#ifndef MESHIOPLUSPLUS_PARALLEL_SEQ
    // Collect candidates past the alive-independent filters.
    std::vector<std::size_t> cands;
    for (std::size_t r = 0; r + 1 < recs.size(); ++r) {
        if (recs[r].mKey != recs[r + 1].mKey || (r > 0 && recs[r - 1].mKey == recs[r].mKey))
            continue;  // the first record of an interior face only
        if (r + 2 < recs.size() && recs[r + 2].mKey == recs[r].mKey)
            continue;
        const std::size_t ta = recs[r].mTet, tb = recs[r + 1].mTet;
        const std::int64_t a = recs[r].mApex, b = recs[r + 1].mApex;
        if (a == b || std::min(tet_q[ta], tet_q[tb]) >= SkipAbove || has_edge(a, b))
            continue;
        cands.push_back(r);
    }
    if (cands.size() >= 64) {
        // Speculatively evaluate all candidates in parallel, recording consulted tets.
        struct SpecVerdict {
            bool mAccepted = false;
            std::vector<std::size_t> mConsulted;
            std::vector<std::size_t> mKillTets;
            std::vector<TetFlipTet> mMade;
        };
        std::vector<SpecVerdict> verdicts(cands.size());
        parallel_for(cands.size(), [&](std::size_t ci) {
            thread_local MultiScratch s;
            SpecVerdict& v = verdicts[ci];
            v.mAccepted = eval_cand(cands[ci], nullptr, s);
            v.mConsulted = s.mConsulted;
            if (v.mAccepted) {
                v.mKillTets.reserve(s.mDisc.size() * 2);
                for (const SFace& f : s.mDisc) {
                    v.mKillTets.push_back(f.mTa);
                    v.mKillTets.push_back(f.mTb);
                }
                v.mMade = s.mMade;
            }
        });

        MultiScratch serial_scratch;
        for (std::size_t ci = 0; ci < cands.size(); ++ci) {
            const std::size_t r = cands[ci];
            if (!alive[recs[r].mTet] || !alive[recs[r + 1].mTet])
                continue;
            const SpecVerdict& v = verdicts[ci];
            bool all_alive = true;
            for (std::size_t t : v.mConsulted) {
                if (!alive[t]) {
                    all_alive = false;
                    break;
                }
            }
            if (all_alive) {
                if (!v.mAccepted)
                    continue;
                for (std::size_t t : v.mKillTets)
                    alive[t] = 0;
                new_tets.insert(new_tets.end(), v.mMade.begin(), v.mMade.end());
                ++applied;
            } else if (eval_cand(r, &alive, serial_scratch)) {
                for (const SFace& f : serial_scratch.mDisc) {
                    alive[f.mTa] = 0;
                    alive[f.mTb] = 0;
                }
                new_tets.insert(new_tets.end(), serial_scratch.mMade.begin(),
                                serial_scratch.mMade.end());
                ++applied;
            }
        }
    } else {
        MultiScratch serial_scratch;
        for (std::size_t ci = 0; ci < cands.size(); ++ci) {
            const std::size_t r = cands[ci];
            if (!alive[recs[r].mTet] || !alive[recs[r + 1].mTet])
                continue;
            if (eval_cand(r, &alive, serial_scratch)) {
                for (const SFace& f : serial_scratch.mDisc) {
                    alive[f.mTa] = 0;
                    alive[f.mTb] = 0;
                }
                new_tets.insert(new_tets.end(), serial_scratch.mMade.begin(),
                                serial_scratch.mMade.end());
                ++applied;
            }
        }
    }
#else
    MultiScratch serial_scratch;
    for (std::size_t r = 0; r + 1 < recs.size(); ++r) {
        if (recs[r].mKey != recs[r + 1].mKey || (r > 0 && recs[r - 1].mKey == recs[r].mKey))
            continue;  // the first record of an interior face only
        if (r + 2 < recs.size() && recs[r + 2].mKey == recs[r].mKey)
            continue;
        const std::size_t ta = recs[r].mTet, tb = recs[r + 1].mTet;
        if (!alive[ta] || !alive[tb])
            continue;
        const std::int64_t a = recs[r].mApex, b = recs[r + 1].mApex;
        if (a == b || std::min(tet_q[ta], tet_q[tb]) >= SkipAbove || has_edge(a, b))
            continue;
        if (eval_cand(r, &alive, serial_scratch)) {
            for (const SFace& f : serial_scratch.mDisc) {
                alive[f.mTa] = 0;
                alive[f.mTb] = 0;
            }
            new_tets.insert(new_tets.end(), serial_scratch.mMade.begin(),
                            serial_scratch.mMade.end());
            ++applied;
        }
    }
#endif

    std::vector<TetFlipTet> out;
    out.reserve(nt + new_tets.size());
    for (std::size_t t = 0; t < nt; ++t)
        if (alive[t])
            out.push_back(rTets[t]);
    out.insert(out.end(), new_tets.begin(), new_tets.end());
    rTets.swap(out);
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
    std::vector<std::size_t> mProbe;
    std::vector<double> mBase;
    std::vector<double> mTrial;
    std::vector<std::array<double, 3>> mAct;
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
    std::vector<std::size_t>& probe = rS.mProbe;
    std::vector<double>& base = rS.mBase;
    std::vector<double>& trial = rS.mTrial;
    std::vector<std::array<double, 3>>& act = rS.mAct;
    // The star's tets with v as corner 0, so a move of v moves corner 0.
    local.clear();
    double shortest = std::numeric_limits<double>::infinity();
    for (std::int64_t k = rStar.mStart[v]; k < rStar.mStart[v + 1]; ++k) {
        const TetFlipTet& t =
            rTets[static_cast<std::size_t>(rStar.mTets[static_cast<std::size_t>(k)])];
        local.push_back(t);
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
    // A walk that reaches the end has every cosine of the star at x, and
    // writes them to `pCos` (by `local` index): an accepted probe's are the
    // next iteration's active-set cosines, which are therefore never computed
    // twice (the same pure function of the same coordinates).
    probe.resize(local.size());
    for (std::size_t i = 0; i < probe.size(); ++i)
        probe[i] = i;
    const auto f_at = [&](const Vec3& x, double Floor, double* pCos) {
        const bool floored = Floor >= 0.0 && Floor <= 180.0;
        const double c_floor = floored ? std::cos(Floor / kTetRadToDeg) + kTetFlipCosMargin
                                       : std::numeric_limits<double>::infinity();
        double m = 180.0;
        double c_most = -2.0;
        for (std::size_t k = 0; k < probe.size(); ++k) {
            const TetFlipTet& t = local[probe[k]];
            Vec3 p[4];
            for (int c = 0; c < 4; ++c)
                p[c] = t[static_cast<std::size_t>(c)] == v64
                           ? x
                           : tet_flip_point(rXyz, t[static_cast<std::size_t>(c)]);
            if (detail::tet_volume6(p[0], p[1], p[2], p[3]) <= eps_vol6)
                return -1.0;
            double* cs = pCos + 6 * probe[k];
            bool degenerate = false;
            for (std::size_t e = 0; e < 6; ++e) {
                const double c = detail::tet_dihedral_cosine(p, e);
                cs[e] = c;
                if (c > c_floor) {
                    // An angle below Floor (or a degenerate face pair, a 0
                    // angle): the probe is rejected here, as it was.
                    std::swap(probe[0], probe[k]);
                    return Floor;
                }
                degenerate = degenerate || c > 1.0;
            }
            if (degenerate) {
                m = std::min(m, 0.0);  // tet_min_dihedral's 0
            } else {
                for (std::size_t e = 0; e < 6; ++e) {
                    const double c = cs[e];
                    if (!(c > c_most - kTetAcosSkip))
                        continue;
                    m = std::min(m, std::acos(c) * kTetRadToDeg);
                    c_most = std::max(c_most, c);
                }
            }
            if (m <= Floor) {
                std::swap(probe[0], probe[k]);
                return m;
            }
        }
        return m;
    };
    Vec3 x = tet_flip_point(rXyz, v64);
    const Vec3 x0 = x;
    base.resize(6 * local.size());
    trial.resize(6 * local.size());
    double fx = f_at(x, -std::numeric_limits<double>::infinity(), base.data());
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
        act.clear();
        // Per tet, the central differences of each active angle; `act` keeps
        // ascending angle order, and each difference is the same pure function
        // of the same inputs as before (`TetDihedralAngleDeg` is entry `j` of
        // `TetDihedralAnglesDeg`, bit for bit).
        for (std::size_t ti = 0; ti < local.size(); ++ti) {
            unsigned active = 0;
            for (std::size_t j = 0; j < 6; ++j)
                if (!inactive(base[6 * ti + j]))
                    active |= 1U << j;
            if (active == 0)
                continue;
            const TetFlipTet& t = local[ti];
            Vec3 pp[3][4], pm[3][4];
            for (int d = 0; d < 3; ++d) {
                Vec3 xp = x, xm = x;
                xp[static_cast<std::size_t>(d)] += h;
                xm[static_cast<std::size_t>(d)] -= h;
                for (int c = 0; c < 4; ++c) {
                    const std::int64_t w = t[static_cast<std::size_t>(c)];
                    pp[d][c] = w == v64 ? xp : tet_flip_point(rXyz, w);
                    pm[d][c] = w == v64 ? xm : tet_flip_point(rXyz, w);
                }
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
        for (int k = 0; k < 14; ++k) {
            const double alpha = 0.2 * shortest * std::ldexp(1.0, -k);
            const Vec3 y{x[0] + alpha * g[0] / gn, x[1] + alpha * g[1] / gn,
                         x[2] + alpha * g[2] / gn};
            const double fy = f_at(y, fx + 1e-9, trial.data());
            if (fy > fx + 1e-9) {
                x = y;
                fx = fy;
                base.swap(trial);  // the walk reached the end: every cosine at y
                stepped = true;
                break;
            }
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
                                   double Threshold) {
    const std::size_t n = rXyz.size() / 3;
    const TetFlipStar star = tet_flip_star(n, rTets);
    std::vector<double> q(rTets.size());
    parallel_for(rTets.size(),
                 [&](std::size_t t) { q[t] = tet_flip_worst_q(rXyz, rTets[t], eps_vol6); });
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

    // The wavefront: each visited vertex's level, then the vertices of each
    // level in visit order (a CSR).
    std::vector<std::int32_t> level(n, -1);
    std::int32_t num_levels = 0;
    for (const auto& [m0, v64] : order) {
        (void)m0;
        const auto v = static_cast<std::size_t>(v64);
        std::int32_t lv = 0;
        for (std::int64_t k = star.mStart[v]; k < star.mStart[v + 1]; ++k)
            for (const std::int64_t w :
                 rTets[static_cast<std::size_t>(star.mTets[static_cast<std::size_t>(k)])])
                lv = std::max(lv, level[static_cast<std::size_t>(w)] + 1);
        level[v] = lv;
        num_levels = std::max(num_levels, lv + 1);
    }
    std::vector<std::size_t> level_start(static_cast<std::size_t>(num_levels) + 1, 0);
    for (const auto& entry : order)
        ++level_start[static_cast<std::size_t>(level[static_cast<std::size_t>(entry.second)]) + 1];
    for (std::size_t l = 0; l < static_cast<std::size_t>(num_levels); ++l)
        level_start[l + 1] += level_start[l];
    std::vector<std::size_t> level_vertices(order.size());
    {
        std::vector<std::size_t> fill(level_start.begin(), level_start.end() - 1);
        for (const auto& entry : order) {
            const auto v = static_cast<std::size_t>(entry.second);
            level_vertices[fill[static_cast<std::size_t>(level[v])]++] = v;
        }
    }

    std::vector<std::uint8_t> moved(order.size(), 0);
    for (std::size_t l = 0; l < static_cast<std::size_t>(num_levels); ++l) {
        const std::size_t first = level_start[l];
        parallel_for(
            level_start[l + 1] - first,
            [&](std::size_t i) {
                static thread_local TetFlipSmoothScratch scratch;
                moved[first + i] = tet_flip_smooth_vertex(
                    rXyz, rTets, star, level_vertices[first + i], eps_vol6, scratch);
            },
            1);
    }
    std::int64_t improved = 0;
    for (const std::uint8_t m : moved)
        improved += m;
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
    parallel_sort(faces.begin(), faces.end());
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
