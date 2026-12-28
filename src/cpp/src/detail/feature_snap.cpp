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
// The feature graph and the feature snapping of detail/feature_snap.hpp.
// Anonymous-namespace helpers are prefixed `featsnap_` (the amalgamation
// concatenates every translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

// Project includes
#include "flat_rows.hpp"
#include "tet_facets.hpp"
#include "bcc_octree_tets.hpp"
#include "bucket_build.hpp"
#include "feature_snap.hpp"
#include "fem_kernels.hpp"
#include "meshioplusplus/log.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

constexpr double kFeatsnapPi = 3.14159265358979323846;
constexpr double kFeatsnapFloorDeg = 2.0;
// Lower floor for the nodes of a chain: its last step onto the edge can leave a
// sliver beside a free interior node, which the optimization repairs.
constexpr double kFeatsnapChainFloorDeg = 0.1;

// The arc length along a polyline of its nearest point to `rP`.
double featsnap_arc(const std::vector<Vec3>& rSkin, const std::vector<std::int64_t>& rChain,
                    const Vec3& rP) {
    double best_d = std::numeric_limits<double>::infinity(), best_s = 0.0, s = 0.0;
    for (std::size_t i = 0; i + 1 < rChain.size(); ++i) {
        const Vec3& a = rSkin[static_cast<std::size_t>(rChain[i])];
        const Vec3& b = rSkin[static_cast<std::size_t>(rChain[i + 1])];
        const Vec3 ab = vec3_sub(b, a);
        const double len2 = vec3_norm_sq(ab), len = std::sqrt(len2);
        const double t =
            len2 > 0.0 ? std::clamp(vec3_dot(vec3_sub(rP, a), ab) / len2, 0.0, 1.0) : 0.0;
        const double d = vec3_norm(vec3_sub(rP, vec3_add(a, vec3_scale(ab, t))));
        if (d < best_d) {
            best_d = d;
            best_s = s + t * len;
        }
        s += len;
    }
    return best_s;
}

// The point of a polyline at arc length `S`.
Vec3 featsnap_at_arc(const std::vector<Vec3>& rSkin, const std::vector<std::int64_t>& rChain,
                     double S) {
    double s = 0.0;
    for (std::size_t i = 0; i + 1 < rChain.size(); ++i) {
        const Vec3& a = rSkin[static_cast<std::size_t>(rChain[i])];
        const Vec3& b = rSkin[static_cast<std::size_t>(rChain[i + 1])];
        const double len = vec3_norm(vec3_sub(b, a));
        if (S <= s + len || i + 2 == rChain.size()) {
            const double t = len > 0.0 ? std::clamp((S - s) / len, 0.0, 1.0) : 0.0;
            return vec3_add(a, vec3_scale(vec3_sub(b, a), t));
        }
        s += len;
    }
    return rSkin[static_cast<std::size_t>(rChain.back())];
}

}  // namespace

std::pair<Vec3, double> feature_snap_on_polyline(const std::vector<Vec3>& rSkin,
                                                 const std::vector<std::int64_t>& rChain,
                                                 const Vec3& rP) {
    Vec3 best = rSkin[static_cast<std::size_t>(rChain[0])];
    double best_d = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i + 1 < rChain.size(); ++i) {
        const Vec3& a = rSkin[static_cast<std::size_t>(rChain[i])];
        const Vec3& b = rSkin[static_cast<std::size_t>(rChain[i + 1])];
        const Vec3 ab = vec3_sub(b, a);
        const double len2 = vec3_norm_sq(ab);
        const double t =
            len2 > 0.0 ? std::clamp(vec3_dot(vec3_sub(rP, a), ab) / len2, 0.0, 1.0) : 0.0;
        const Vec3 q = vec3_add(a, vec3_scale(ab, t));
        const double d = vec3_norm(vec3_sub(rP, q));
        if (d < best_d) {
            best_d = d;
            best = q;
        }
    }
    return {best, best_d};
}

FeatureGraph feature_graph(const std::vector<Vec3>& rPoints,
                           const std::vector<std::array<std::int64_t, 2>>& rEdges,
                           double CornerAngleDeg) {
    FeatureGraph g;
    const std::size_t np = rPoints.size();
    std::vector<std::vector<std::int64_t>> adj(np);
    std::vector<std::array<std::int64_t, 2>> edges;
    for (const auto& e : rEdges)
        if (e[0] != e[1])
            edges.push_back({std::min(e[0], e[1]), std::max(e[0], e[1])});
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    for (const auto& e : edges) {
        adj[static_cast<std::size_t>(e[0])].push_back(e[1]);
        adj[static_cast<std::size_t>(e[1])].push_back(e[0]);
    }
    for (auto& a : adj)
        std::sort(a.begin(), a.end());
    std::vector<std::uint8_t> corner(np, 0);
    for (std::size_t p = 0; p < np; ++p) {
        const auto& a = adj[p];
        if (a.empty())
            continue;
        if (a.size() != 2) {
            corner[p] = 1;
            continue;
        }
        const Vec3 u = vec3_sub(rPoints[static_cast<std::size_t>(a[0])], rPoints[p]);
        const Vec3 v = vec3_sub(rPoints[static_cast<std::size_t>(a[1])], rPoints[p]);
        const double c = vec3_dot(u, v) / std::sqrt(vec3_norm_sq(u) * vec3_norm_sq(v));
        const double turn = 180.0 - std::acos(std::clamp(c, -1.0, 1.0)) * 180.0 / kFeatsnapPi;
        corner[p] = turn > CornerAngleDeg;
    }
    auto edge_index = [&](std::int64_t A, std::int64_t B) {
        const std::array<std::int64_t, 2> k{std::min(A, B), std::max(A, B)};
        return static_cast<std::size_t>(std::lower_bound(edges.begin(), edges.end(), k) -
                                        edges.begin());
    };
    std::vector<std::uint8_t> used(edges.size(), 0);
    auto walk = [&](std::int64_t Start, std::int64_t Next) {
        std::vector<std::int64_t> chain{Start, Next};
        used[edge_index(Start, Next)] = 1;
        std::int64_t prev = Start, cur = Next;
        while (!corner[static_cast<std::size_t>(cur)]) {
            const auto& a = adj[static_cast<std::size_t>(cur)];
            const std::int64_t nxt = a[0] == prev ? a[1] : a[0];
            if (used[edge_index(cur, nxt)])
                break;
            used[edge_index(cur, nxt)] = 1;
            chain.push_back(nxt);
            prev = cur;
            cur = nxt;
        }
        return chain;
    };
    for (std::size_t p = 0; p < np; ++p)
        if (corner[p])
            for (std::int64_t n : adj[p])
                if (!used[edge_index(static_cast<std::int64_t>(p), n)])
                    g.mChains.push_back(walk(static_cast<std::int64_t>(p), n));
    // Closed loops with no corner: cut at the lowest vertex and half way round.
    for (std::size_t e = 0; e < edges.size(); ++e) {
        if (used[e])
            continue;
        const std::int64_t v0 = edges[e][0];
        corner[static_cast<std::size_t>(v0)] = 1;
        std::vector<std::int64_t> loop = walk(v0, edges[e][1]);
        if (loop.size() < 3 || loop.back() != v0) {
            g.mChains.push_back(std::move(loop));
            continue;
        }
        const std::size_t mid = loop.size() / 2;
        corner[static_cast<std::size_t>(loop[mid])] = 1;
        g.mChains.emplace_back(loop.begin(), loop.begin() + static_cast<std::ptrdiff_t>(mid) + 1);
        g.mChains.emplace_back(loop.begin() + static_cast<std::ptrdiff_t>(mid), loop.end());
    }
    for (std::size_t p = 0; p < np; ++p)
        if (corner[p])
            g.mCorners.push_back(static_cast<std::int64_t>(p));
    return g;
}

FeatureSnapReport feature_snap(std::vector<Vec3>& rPoints,
                               const std::vector<std::array<std::int64_t, 4>>& rTets,
                               const std::vector<std::uint8_t>& rInside,
                               const std::vector<std::uint8_t>& rGuarded,
                               const FeatureGraph& rGraph, const std::vector<Vec3>& rSkinPoints,
                               const std::function<double(const Vec3&)>& rLocalSize,
                               double MinVolume, std::vector<std::uint8_t>& rPinned,
                               std::vector<std::uint8_t>& rFeature) {
    FeatureSnapReport report;
    report.mNumCorners = static_cast<std::int64_t>(rGraph.mCorners.size());
    report.mNumChains = static_cast<std::int64_t>(rGraph.mChains.size());
    const std::size_t np = rPoints.size();
    rFeature.resize(np, 0);
    // The boundary faces of the inside tetrahedra, their vertices and edges.
    std::vector<std::uint8_t> boundary(np, 0);
    std::vector<std::array<std::int64_t, 2>> bedges;
    {
        const std::vector<std::int64_t> mates = tet_facet_mates(rTets, np, rInside.data());
        for (std::size_t s = 0; s < mates.size(); ++s) {
            if (!rInside[s / 4] || mates[s] >= 0)
                continue;
            const auto f = tet_facet_key(rTets, s);
            for (std::int64_t v : f)
                boundary[static_cast<std::size_t>(v)] = 1;
            bedges.push_back({f[0], f[1]});
            bedges.push_back({f[1], f[2]});
            bedges.push_back({f[0], f[2]});
        }
    }
    std::sort(bedges.begin(), bedges.end());
    bedges.erase(std::unique(bedges.begin(), bedges.end()), bedges.end());
    FlatRows<std::int64_t> badj;
    badj.Build(np, [&](auto&& rPut) {
        for (const auto& e : bedges) {
            rPut(static_cast<std::size_t>(e[0]), e[1]);
            rPut(static_cast<std::size_t>(e[1]), e[0]);
        }
    });
    for (std::size_t v = 0; v < np; ++v)
        std::sort(badj[v].begin(), badj[v].end());
    // Every tetrahedron around each point.
    FlatRows<std::int64_t> inc;
    inc.Build(np, [&](auto&& rPut) {
        for (std::size_t t = 0; t < rTets.size(); ++t)
            for (std::int64_t v : rTets[t])
                rPut(static_cast<std::size_t>(v), static_cast<std::int64_t>(t));
    });
    auto min_dihedral = [&](std::int64_t V, const Vec3& rAt, bool& rPositive) {
        double lo = 180.0;
        rPositive = true;
        for (std::int64_t t : inc[static_cast<std::size_t>(V)]) {
            if (!rGuarded[static_cast<std::size_t>(t)])
                continue;
            Vec3 p[4];
            for (std::size_t c = 0; c < 4; ++c) {
                const std::int64_t q = rTets[static_cast<std::size_t>(t)][c];
                p[c] = q == V ? rAt : rPoints[static_cast<std::size_t>(q)];
            }
            if (tet_volume(p[0], p[1], p[2], p[3]) <= MinVolume) {
                rPositive = false;
                return 0.0;
            }
            lo = std::min(lo, tet_dihedral_angles(p[0], p[1], p[2], p[3])[0]);
        }
        return lo;
    };
    // Whether every tetrahedron around `U` stays positive with `V` at `rAt`.
    auto star_positive = [&](std::int64_t U, std::int64_t V, const Vec3& rAt) {
        for (std::int64_t t : inc[static_cast<std::size_t>(U)]) {
            if (!rGuarded[static_cast<std::size_t>(t)])
                continue;
            Vec3 p[4];
            for (std::size_t c = 0; c < 4; ++c) {
                const std::int64_t q = rTets[static_cast<std::size_t>(t)][c];
                p[c] = q == V ? rAt : rPoints[static_cast<std::size_t>(q)];
            }
            if (tet_volume(p[0], p[1], p[2], p[3]) <= MinVolume)
                return false;
        }
        return true;
    };
    auto try_move = [&](std::int64_t V, const Vec3& rTarget, double Floor) {
        bool positive = true;
        const double before = min_dihedral(V, rPoints[static_cast<std::size_t>(V)], positive);
        double after = min_dihedral(V, rTarget, positive);
        // Blocked if the target inverts a guarded tetrahedron, or drops the
        // dihedral below the lower of its old value and the floor.
        auto blocked = [&]() { return !positive || after < std::min(before, Floor); };
        if (blocked()) {
            // Make room: move the free interior nodes of the tetrahedra around V
            // to the centroid of their stars.
            std::vector<std::pair<std::int64_t, Vec3>> undo;
            for (int pass = 0; pass < 2 && blocked(); ++pass) {
                for (std::int64_t t : inc[static_cast<std::size_t>(V)])
                    for (std::int64_t u : rTets[static_cast<std::size_t>(t)]) {
                        const auto ui = static_cast<std::size_t>(u);
                        if (u == V || boundary[ui] || rPinned[ui])
                            continue;
                        Vec3 c{0.0, 0.0, 0.0};
                        double w = 0.0;
                        for (std::int64_t s : inc[ui])
                            for (std::int64_t q : rTets[static_cast<std::size_t>(s)])
                                if (q != u) {
                                    c = vec3_add(
                                        c, q == V ? rTarget : rPoints[static_cast<std::size_t>(q)]);
                                    w += 1.0;
                                }
                        const Vec3 old = rPoints[ui];
                        rPoints[ui] = vec3_scale(c, 1.0 / w);
                        if (star_positive(u, V, rTarget) &&
                            star_positive(u, V, rPoints[static_cast<std::size_t>(V)]))
                            undo.emplace_back(u, old);
                        else
                            rPoints[ui] = old;
                    }
                positive = true;
                after = min_dihedral(V, rTarget, positive);
            }
            if (blocked()) {
                for (auto it = undo.rbegin(); it != undo.rend(); ++it)
                    rPoints[static_cast<std::size_t>(it->first)] = it->second;
                return false;
            }
        }
        rPoints[static_cast<std::size_t>(V)] = rTarget;
        ++report.mNumMoved;
        return true;
    };
    // Puts V back at rWas after a refused move, unless a neighbour that gave
    // room meanwhile would be inverted there; V then stays at its last accepted place
    auto put_back = [&](std::int64_t V, const Vec3& rWas) {
        if (star_positive(V, V, rWas))
            rPoints[static_cast<std::size_t>(V)] = rWas;
    };
    // A move in four steps, each making room around it as it goes; a refused
    // step keeps the steps before it.
    auto move_by_steps = [&](std::int64_t V, const Vec3& rTarget, double Floor) {
        const Vec3 at = rPoints[static_cast<std::size_t>(V)];
        for (int k = 1; k <= 4; ++k)
            if (!try_move(V, vec3_add(at, vec3_scale(vec3_sub(rTarget, at), 0.25 * k)), Floor))
                return false;
        return true;
    };
    // Corners: the nearest boundary vertex within reach that can take it.
    std::vector<std::int64_t> bverts;
    for (std::size_t p = 0; p < np; ++p)
        if (boundary[p])
            bverts.push_back(static_cast<std::int64_t>(p));
    std::vector<std::int64_t> snapped_at(rSkinPoints.size(), -1);
    // The boundary vertices by where they start; those a move has touched since
    // are looked at for every corner.
    double extent = 0.0;
    std::vector<double> reaches(rGraph.mCorners.size());
    for (std::size_t i = 0; i < reaches.size(); ++i) {
        reaches[i] = 1.5 * rLocalSize(rSkinPoints[static_cast<std::size_t>(rGraph.mCorners[i])]);
        extent = std::max(extent, reaches[i]);
    }
    extent *= 1.0 + 1e-6;  // a point at the reach itself stays a cell away at most
    BucketTable grid;
    if (extent > 0.0 && std::isfinite(extent)) {
        std::vector<GridKey> keys(bverts.size());
        for (std::size_t i = 0; i < bverts.size(); ++i)
            keys[i] = bucket_key(rPoints[static_cast<std::size_t>(bverts[i])].data(), extent);
        grid = build_bucket_table(extent, keys, keys);
    }
    std::vector<std::int64_t> strays, around;
    for (std::size_t ci = 0; ci < rGraph.mCorners.size(); ++ci) {
        const std::int64_t c = rGraph.mCorners[ci];
        const Vec3& cp = rSkinPoints[static_cast<std::size_t>(c)];
        const double reach = reaches[ci];
        std::vector<std::pair<double, std::int64_t>> cand;
        around = strays;
        if (extent > 0.0 && std::isfinite(extent)) {
            const GridKey at = grid.KeyOf(cp.data());
            grid.ForEachInBox({at.x - 1, at.y - 1, at.z - 1}, {at.x + 1, at.y + 1, at.z + 1},
                              [&](const auto& rBucket) {
                                  for (const std::int64_t i : rBucket)
                                      around.push_back(bverts[static_cast<std::size_t>(i)]);
                              });
        } else {
            around = bverts;
        }
        for (std::int64_t v : around) {
            if (rPinned[static_cast<std::size_t>(v)])
                continue;
            const double d = vec3_norm(vec3_sub(rPoints[static_cast<std::size_t>(v)], cp));
            if (d <= reach)
                cand.emplace_back(d, v);
        }
        std::sort(cand.begin(), cand.end());
        cand.erase(std::unique(cand.begin(), cand.end()), cand.end());
        for (const auto& [d, v] : cand) {
            strays.push_back(v);
            const Vec3 was = rPoints[static_cast<std::size_t>(v)];
            if (!move_by_steps(v, cp, kFeatsnapFloorDeg)) {
                put_back(v, was);
                continue;
            }
            rPinned[static_cast<std::size_t>(v)] = 1;
            rFeature[static_cast<std::size_t>(v)] = 1;
            snapped_at[static_cast<std::size_t>(c)] = v;
            ++report.mNumCornersSnapped;
            break;
        }
    }
    // Chains: a shortest boundary path in a tube around the polyline.
    std::vector<double> dist(np, std::numeric_limits<double>::infinity());
    std::vector<std::int64_t> prev(np, -1);
    std::vector<std::size_t> touched;
    std::vector<double> chain_dist(np, -1.0);
    std::vector<std::size_t> dist_touched;
    using Item = std::pair<double, std::int64_t>;
    std::vector<Item> heap_buf;
    std::priority_queue<Item, std::vector<Item>, std::greater<>> heap(std::greater<>{},
                                                                      std::move(heap_buf));
    for (const auto& chain : rGraph.mChains) {
        const std::int64_t from = snapped_at[static_cast<std::size_t>(chain.front())];
        const std::int64_t to = snapped_at[static_cast<std::size_t>(chain.back())];
        if (from < 0 || to < 0 || from == to) {
            log::debug("feature_snap: a chain's ends are not snapped ({}, {})", from, to);
            ++report.mNumChainsMissed;
            continue;
        }
        for (const std::size_t idx : touched) {
            dist[idx] = std::numeric_limits<double>::infinity();
            prev[idx] = -1;
        }
        touched.clear();
        for (const std::size_t idx : dist_touched)
            chain_dist[idx] = -1.0;
        dist_touched.clear();
        while (!heap.empty())
            heap.pop();
        const auto dist_to_chain = [&](std::int64_t id) {
            const auto ui = static_cast<std::size_t>(id);
            if (chain_dist[ui] < 0.0) {
                chain_dist[ui] = feature_snap_on_polyline(rSkinPoints, chain, rPoints[ui]).second;
                dist_touched.push_back(ui);
            }
            return chain_dist[ui];
        };
        const auto from_u = static_cast<std::size_t>(from);
        dist[from_u] = 0.0;
        touched.push_back(from_u);
        heap.emplace(0.0, from);
        while (!heap.empty()) {
            const auto [d, v] = heap.top();
            heap.pop();
            if (d > dist[static_cast<std::size_t>(v)] || v == to)
                continue;
            const Vec3& pv = rPoints[static_cast<std::size_t>(v)];
            const double dv = dist_to_chain(v);
            for (std::int64_t u : badj[static_cast<std::size_t>(v)]) {
                if (u != to && rPinned[static_cast<std::size_t>(u)])
                    continue;
                const Vec3& pu = rPoints[static_cast<std::size_t>(u)];
                const double h = rLocalSize(pu);
                const double du = dist_to_chain(u);
                if (u != to && du > 1.25 * h)
                    continue;
                const double w = vec3_norm(vec3_sub(pu, pv)) * (1.0 + 16.0 * (du + dv) / h);
                const double nd = d + w;
                const auto ui = static_cast<std::size_t>(u);
                if (nd < dist[ui] || (nd == dist[ui] && v < prev[ui])) {
                    if (!std::isfinite(dist[ui]) && prev[ui] < 0)
                        touched.push_back(ui);
                    dist[ui] = nd;
                    prev[ui] = v;
                    heap.emplace(nd, u);
                }
            }
        }
        if (prev[static_cast<std::size_t>(to)] < 0) {
            log::debug("feature_snap: no path for a chain of {} points", chain.size());
            ++report.mNumChainsMissed;
            continue;
        }
        std::vector<std::int64_t> path;
        for (std::int64_t v = prev[static_cast<std::size_t>(to)]; v != from;
             v = prev[static_cast<std::size_t>(v)])
            path.push_back(v);
        std::reverse(path.begin(), path.end());
        // A node whose neighbours on the path share an edge is a detour
        // through a triangle (projecting all three onto the chain would make
        // the triangle flat): drop it from the path.
        {
            std::vector<std::int64_t> full{from};
            full.insert(full.end(), path.begin(), path.end());
            full.push_back(to);
            for (bool changed = true; changed;) {
                changed = false;
                for (std::size_t i = 1; i + 1 < full.size(); ++i) {
                    const auto a = badj[static_cast<std::size_t>(full[i - 1])];
                    if (std::binary_search(a.begin(), a.end(), full[i + 1])) {
                        full.erase(full.begin() + static_cast<std::ptrdiff_t>(i));
                        changed = true;
                        break;
                    }
                }
            }
            path.assign(full.begin() + 1, full.end() - 1);
        }
        // Targets in order along the chain: each node's nearest arc length,
        // made increasing; when two land closer than a fifth of the local
        // size, or out of order, the nodes are spread evenly instead.
        double total = 0.0;
        for (std::size_t i = 0; i + 1 < chain.size(); ++i)
            total += vec3_norm(vec3_sub(rSkinPoints[static_cast<std::size_t>(chain[i + 1])],
                                        rSkinPoints[static_cast<std::size_t>(chain[i])]));
        std::vector<double> arc(path.size());
        bool even = false;
        double last = 0.0;
        for (std::size_t i = 0; i < path.size(); ++i) {
            const Vec3& pv = rPoints[static_cast<std::size_t>(path[i])];
            arc[i] = featsnap_arc(rSkinPoints, chain, pv);
            const double gap = 0.2 * rLocalSize(pv);
            if (arc[i] < last + gap || arc[i] > total - gap)
                even = true;
            last = arc[i];
        }
        if (even) {
            for (std::size_t i = 0; i < path.size(); ++i) {
                arc[i] = total * static_cast<double>(i + 1) / static_cast<double>(path.size() + 1);
            }
        }
        // The nodes advance together in quarter steps, so neighbours do not hold each other back;
        // a refused step is tried again at the next
        std::vector<Vec3> start(path.size());
        std::vector<Vec3> target(path.size());
        std::vector<std::uint8_t> arrived(path.size(), 0);
        for (std::size_t i = 0; i < path.size(); ++i) {
            start[i] = rPoints[static_cast<std::size_t>(path[i])];
            target[i] = featsnap_at_arc(rSkinPoints, chain, arc[i]);
        }
        for (int k = 1; k <= 4; ++k)
            for (std::size_t i = 0; i < path.size(); ++i)
                arrived[i] = try_move(
                    path[i],
                    vec3_add(start[i], vec3_scale(vec3_sub(target[i], start[i]), 0.25 * k)),
                    kFeatsnapChainFloorDeg);
        // A node held back by a free boundary neighbour lying between it and its target gives the
        // place to that neighbour, and so on along the column
        const auto nearer_free = [&](std::int64_t U, const Vec3& rTarget) {
            std::vector<std::pair<double, std::int64_t>> nearer;
            const double d_now = vec3_norm(vec3_sub(rPoints[static_cast<std::size_t>(U)], rTarget));
            for (std::int64_t u : badj[static_cast<std::size_t>(U)]) {
                const double d_u =
                    vec3_norm(vec3_sub(rPoints[static_cast<std::size_t>(u)], rTarget));
                if (!rPinned[static_cast<std::size_t>(u)] &&
                    std::find(path.begin(), path.end(), u) == path.end() && d_u < d_now)
                    nearer.emplace_back(d_u, u);
            }
            std::sort(nearer.begin(), nearer.end());
            return nearer;
        };
        const std::function<std::int64_t(std::int64_t, const Vec3&, int)> take_place =
            [&](std::int64_t U, const Vec3& rTarget, int Depth) -> std::int64_t {
            const Vec3 was = rPoints[static_cast<std::size_t>(U)];
            if (move_by_steps(U, rTarget, kFeatsnapChainFloorDeg))
                return U;
            put_back(U, was);
            if (Depth == 0)
                return -1;
            for (const auto& cand : nearer_free(U, rTarget)) {
                const std::int64_t taken = take_place(cand.second, rTarget, Depth - 1);
                if (taken >= 0)
                    return taken;
            }
            return -1;
        };
        for (std::size_t i = 0; i < path.size(); ++i) {
            if (arrived[i])
                continue;
            for (const auto& cand : nearer_free(path[i], target[i])) {
                const std::int64_t taken = take_place(cand.second, target[i], 3);
                if (taken >= 0) {
                    path[i] = taken;
                    arrived[i] = 1;
                    break;
                }
            }
        }
        bool all = true;
        std::int64_t refused = 0;
        for (std::size_t i = 0; i < path.size(); ++i) {
            all = all && arrived[i];
            refused += !arrived[i];
            rPinned[static_cast<std::size_t>(path[i])] = 1;
            rFeature[static_cast<std::size_t>(path[i])] = 2;
        }
        if (!all) {
            log::debug("feature_snap: a chain of {} points ({} nodes) kept {} off it", chain.size(),
                       path.size(), refused);
            ++report.mNumChainsMissed;
            continue;
        }
        // The chain nodes the boundary edges left apart.
        std::int64_t previous = from;
        for (std::size_t i = 0; i <= path.size(); ++i) {
            const std::int64_t next = i < path.size() ? path[i] : to;
            const auto adj = badj[static_cast<std::size_t>(previous)];
            if (previous != next && !std::binary_search(adj.begin(), adj.end(), next))
                report.mGaps.push_back({previous, next});
            previous = next;
        }
    }
    return report;
}

}  // namespace detail
}  // namespace meshioplusplus
