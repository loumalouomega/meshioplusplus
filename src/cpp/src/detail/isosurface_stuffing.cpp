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
// Isosurface stuffing of one interface (detail/isosurface_stuffing.hpp).
// Anonymous-namespace helpers are prefixed `isostuff_` (the amalgamation
// concatenates every translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "fem_kernels.hpp"
#include "geometry_utils.hpp"
#include "isosurface_stuffing.hpp"
#include "vertex_cell_csr.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

using IsostuffEdge = std::pair<std::int64_t, std::int64_t>;

// The pieces of one tetrahedron on the side whose vertices have sign `Target`.
struct IsostuffCutter {
    const std::vector<Vec3>* pPoints = nullptr;
    const std::vector<IsostuffEdge>* pEdges = nullptr;  // the surviving cut edges, sorted
    std::int64_t mFirstCut = 0;                         // the id of the first cut point
    const std::vector<Vec3>* pCutPos = nullptr;

    std::int64_t Cut(std::int64_t A, std::int64_t B) const {
        const IsostuffEdge e{std::min(A, B), std::max(A, B)};
        const auto it = std::lower_bound(pEdges->begin(), pEdges->end(), e);
        return mFirstCut + static_cast<std::int64_t>(it - pEdges->begin());
    }
    const Vec3& Pos(std::int64_t V) const {
        return V < mFirstCut ? (*pPoints)[static_cast<std::size_t>(V)]
                             : (*pCutPos)[static_cast<std::size_t>(V - mFirstCut)];
    }

    template <class Out>
    void Pieces(const std::array<std::int64_t, 4>& rV, const std::array<std::int8_t, 4>& rS,
                std::int8_t Target, Out& rOut) const {
        std::array<std::int64_t, 4> nr{}, zr{}, fr{};
        std::size_t nn = 0, nz = 0, nf = 0;
        for (std::size_t i = 0; i < 4; ++i) {
            if (rS[i] == Target)
                nr[nn++] = rV[i];
            else if (rS[i] == 0)
                zr[nz++] = rV[i];
            else
                fr[nf++] = rV[i];
        }
        std::sort(nr.begin(), nr.begin() + static_cast<std::ptrdiff_t>(nn));
        std::sort(zr.begin(), zr.begin() + static_cast<std::ptrdiff_t>(nz));
        std::sort(fr.begin(), fr.begin() + static_cast<std::ptrdiff_t>(nf));
        if (nn == 0)
            return;
        if (nf == 0) {
            rOut.push_back(rV);
            return;
        }
        if (nn == 1) {
            const std::int64_t a = nr[0];
            if (nz == 0)
                rOut.push_back({a, Cut(a, fr[0]), Cut(a, fr[1]), Cut(a, fr[2])});
            else if (nz == 1)
                rOut.push_back({a, zr[0], Cut(a, fr[0]), Cut(a, fr[1])});
            else
                rOut.push_back({a, zr[0], zr[1], Cut(a, fr[0])});
            return;
        }
        if (nn == 2 && nf == 2) {
            // A prism: the mesh faces' quadrilaterals take the diagonal through
            // the lower near vertex `x`; the interface's its shorter one.
            const std::int64_t x = nr[0], y = nr[1], c = fr[0], d = fr[1];
            const std::int64_t xc = Cut(x, c), xd = Cut(x, d), yc = Cut(y, c), yd = Cut(y, d);
            rOut.push_back({x, y, yc, yd});
            const double l1 = vec3_norm_sq(vec3_sub(Pos(xc), Pos(yd)));
            const double l2 = vec3_norm_sq(vec3_sub(Pos(yc), Pos(xd)));
            const bool first = l1 < l2 || (l1 == l2 && std::min(xc, yd) < std::min(yc, xd));
            if (first) {
                rOut.push_back({x, xc, yc, yd});
                rOut.push_back({x, xc, yd, xd});
            } else {
                rOut.push_back({x, xc, yc, xd});
                rOut.push_back({x, yc, yd, xd});
            }
            return;
        }
        if (nn == 2) {  // (2, 1, 1): a pyramid on the zero vertex
            const std::int64_t x = nr[0], y = nr[1], z = zr[0], d = fr[0];
            const std::int64_t xd = Cut(x, d), yd = Cut(y, d);
            rOut.push_back({z, x, y, yd});
            rOut.push_back({z, x, yd, xd});
            return;
        }
        // (3, 0, 1): a prism under the far vertex.
        const std::int64_t a = nr[0], b = nr[1], c = nr[2], d = fr[0];
        const std::int64_t ad = Cut(a, d), bd = Cut(b, d), cd = Cut(c, d);
        rOut.push_back({a, b, c, cd});
        rOut.push_back({a, b, cd, bd});
        rOut.push_back({a, ad, bd, cd});
    }
};

}  // namespace

StuffReport isosurface_stuff(StuffMesh& rMesh, std::vector<std::int8_t>& rSign,
                             const StuffCut& rCut, const StuffOptions& rOptions) {
    StuffReport report;
    const std::size_t nt = rMesh.mTets.size();
    const std::size_t np = rMesh.mPoints.size();
    // The crossing edges of the material being split, sorted.
    std::vector<IsostuffEdge> edges;
    for (std::size_t t = 0; t < nt; ++t) {
        if (rMesh.mMaterial[t] != rOptions.mMaterial)
            continue;
        const auto& v = rMesh.mTets[t];
        for (std::size_t a = 0; a < 4; ++a)
            for (std::size_t b = a + 1; b < 4; ++b) {
                const auto sa = rSign[static_cast<std::size_t>(v[a])];
                const auto sb = rSign[static_cast<std::size_t>(v[b])];
                if (sa * sb < 0)
                    edges.emplace_back(std::min(v[a], v[b]), std::max(v[a], v[b]));
            }
    }
    parallel_sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    // Their cut points, and where along each edge (from its lower end) they lie.
    std::vector<Vec3> cut(edges.size());
    std::vector<double> frac(edges.size());
    parallel_for(
        edges.size(),
        [&](std::size_t e) {
            const auto [lo, hi] = edges[e];
            const bool lo_neg = rSign[static_cast<std::size_t>(lo)] < 0;
            cut[e] = lo_neg ? rCut(lo, hi) : rCut(hi, lo);
            const Vec3& a = rMesh.mPoints[static_cast<std::size_t>(lo)];
            const Vec3 ab = vec3_sub(rMesh.mPoints[static_cast<std::size_t>(hi)], a);
            const double len2 = vec3_norm_sq(ab);
            frac[e] =
                len2 > 0.0 ? std::clamp(vec3_dot(vec3_sub(cut[e], a), ab) / len2, 0.0, 1.0) : 0.5;
        },
        64);
    // Which vertices each cut point violates.
    std::vector<std::pair<std::int64_t, std::int64_t>> violates;  // (vertex, edge)
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto [lo, hi] = edges[e];
        const bool short_edge = rMesh.mCentre[static_cast<std::size_t>(lo)] !=
                                rMesh.mCentre[static_cast<std::size_t>(hi)];
        const double alpha = short_edge ? rOptions.mAlphaShort : rOptions.mAlphaLong;
        if (frac[e] < alpha && !rMesh.mPinned[static_cast<std::size_t>(lo)])
            violates.emplace_back(lo, static_cast<std::int64_t>(e));
        if (1.0 - frac[e] < alpha && !rMesh.mPinned[static_cast<std::size_t>(hi)])
            violates.emplace_back(hi, static_cast<std::int64_t>(e));
    }
    std::sort(violates.begin(), violates.end());
    // Every tetrahedron around each vertex, for the inversion guard.
    std::vector<std::int64_t> inc_start, inc;
    vertex_cell_csr(rMesh.mTets, np, inc_start, inc);
    // Warp, vertex by vertex in ascending order, onto the nearest live cut point.
    for (std::size_t k = 0; k < violates.size();) {
        const std::int64_t v = violates[k].first;
        std::size_t end = k;
        while (end < violates.size() && violates[end].first == v)
            ++end;
        const auto vi = static_cast<std::size_t>(v);
        std::int64_t best = -1;
        double best_d = 0.0;
        for (std::size_t j = k; j < end; ++j) {
            const auto e = static_cast<std::size_t>(violates[j].second);
            const auto [lo, hi] = edges[e];
            if (rSign[static_cast<std::size_t>(lo)] * rSign[static_cast<std::size_t>(hi)] >= 0)
                continue;  // a warp at its other end removed it
            const double d = vec3_norm_sq(vec3_sub(cut[e], rMesh.mPoints[vi]));
            if (best < 0 || d < best_d) {
                best = static_cast<std::int64_t>(e);
                best_d = d;
            }
        }
        k = end;
        if (best < 0 || rSign[vi] == 0)
            continue;
        const Vec3 target = cut[static_cast<std::size_t>(best)];
        bool ok = true;
        for (std::int64_t q = inc_start[vi]; q < inc_start[vi + 1] && ok; ++q) {
            const auto& t = rMesh.mTets[static_cast<std::size_t>(inc[static_cast<std::size_t>(q)])];
            Vec3 p[4];
            for (std::size_t c = 0; c < 4; ++c)
                p[c] = t[c] == v ? target : rMesh.mPoints[static_cast<std::size_t>(t[c])];
            ok = tet_volume(p[0], p[1], p[2], p[3]) > rOptions.mMinVolume;
        }
        if (!ok) {
            ++report.mNumWarpRefused;
            continue;
        }
        rMesh.mPoints[vi] = target;
        rSign[vi] = 0;
        rMesh.mPinned[vi] = 1;
        ++report.mNumWarped;
    }
    // The surviving cut points become points.
    std::vector<IsostuffEdge> live;
    std::vector<Vec3> live_pos;
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto [lo, hi] = edges[e];
        if (rSign[static_cast<std::size_t>(lo)] * rSign[static_cast<std::size_t>(hi)] < 0) {
            live.push_back(edges[e]);
            live_pos.push_back(cut[e]);
        }
    }
    report.mNumCutPoints = static_cast<std::int64_t>(live.size());
    IsostuffCutter cutter;
    cutter.pPoints = &rMesh.mPoints;
    cutter.pEdges = &live;
    cutter.mFirstCut = static_cast<std::int64_t>(np);
    cutter.pCutPos = &live_pos;
    // Compactly store pieces only for cuttable tets (material matches and signs
    // are mixed or all zero), so uncut interior/exterior tets consume zero
    // piece-buffer memory (roadmap 5.48.1).
    struct IsostuffSide {
        std::array<std::array<std::int64_t, 4>, 3> mTets{};
        std::uint8_t mCount = 0;
        void push_back(const std::array<std::int64_t, 4>& rT) { mTets[mCount++] = rT; }
        std::size_t size() const { return mCount; }
        bool empty() const { return mCount == 0; }
        const std::array<std::int64_t, 4>& operator[](std::size_t i) const { return mTets[i]; }
        const std::array<std::int64_t, 4>* begin() const { return mTets.data(); }
        const std::array<std::int64_t, 4>* end() const { return mTets.data() + mCount; }
    };
    std::vector<std::int32_t> slot_of(nt, -1);
    std::vector<std::size_t> split_tets;
    for (std::size_t t = 0; t < nt; ++t) {
        if (rMesh.mMaterial[t] != rOptions.mMaterial)
            continue;
        const auto& v = rMesh.mTets[t];
        const std::int8_t s0 = rSign[static_cast<std::size_t>(v[0])];
        const std::int8_t s1 = rSign[static_cast<std::size_t>(v[1])];
        const std::int8_t s2 = rSign[static_cast<std::size_t>(v[2])];
        const std::int8_t s3 = rSign[static_cast<std::size_t>(v[3])];
        if (s0 == s1 && s1 == s2 && s2 == s3 && s0 != 0)
            continue;  // wholly on one side: emit directly without piece buffers
        slot_of[t] = static_cast<std::int32_t>(split_tets.size());
        split_tets.push_back(t);
    }
    const std::size_t nsplit = split_tets.size();
    std::vector<IsostuffSide> near(nsplit), far(nsplit);
    parallel_for(
        nsplit,
        [&](std::size_t si) {
            const std::size_t t = split_tets[si];
            const auto& v = rMesh.mTets[t];
            std::array<std::int8_t, 4> s{};
            std::size_t nonzero = 0;
            for (std::size_t c = 0; c < 4; ++c) {
                s[c] = rSign[static_cast<std::size_t>(v[c])];
                nonzero += s[c] != 0;
            }
            if (nonzero == 0) {
                near[si].push_back(v);  // on the interface: the near side's
                return;
            }
            cutter.Pieces(v, s, -1, near[si]);
            cutter.Pieces(v, s, +1, far[si]);
        },
        256);
    std::size_t out_tets = 0;
    for (std::size_t t = 0; t < nt; ++t) {
        const std::int32_t si = slot_of[t];
        if (si < 0)
            ++out_tets;
        else
            out_tets += near[static_cast<std::size_t>(si)].size() +
                        far[static_cast<std::size_t>(si)].size();
    }
    StuffMesh out;
    out.mPoints.reserve(rMesh.mPoints.size() + live_pos.size());
    out.mPoints = std::move(rMesh.mPoints);
    out.mPoints.insert(out.mPoints.end(), live_pos.begin(), live_pos.end());
    out.mCentre.reserve(out.mPoints.size());
    out.mCentre = std::move(rMesh.mCentre);
    out.mCentre.resize(out.mPoints.size(), 0);
    out.mPinned.reserve(out.mPoints.size());
    out.mPinned = std::move(rMesh.mPinned);
    out.mPinned.resize(out.mPoints.size(), 1);
    out.mTets.reserve(out_tets);
    out.mMaterial.reserve(out_tets);
    out.mParent.reserve(out_tets);
    out.mCut.reserve(out_tets);
    for (std::size_t t = 0; t < nt; ++t) {
        auto push = [&](std::array<std::int64_t, 4> rT, std::int32_t Material, bool Whole) {
            Vec3 p[4];
            for (std::size_t c = 0; c < 4; ++c)
                p[c] = out.mPoints[static_cast<std::size_t>(rT[c])];
            const double vol = tet_volume(p[0], p[1], p[2], p[3]);
            if (vol < 0.0)
                std::swap(rT[2], rT[3]);
            if (std::abs(vol) <= rOptions.mMinVolume)
                ++report.mNumDegenerate;
            out.mTets.push_back(rT);
            out.mMaterial.push_back(Material);
            out.mParent.push_back(rMesh.mParent[t]);
            out.mCut.push_back(Whole ? rMesh.mCut[t] : std::uint8_t{1});
        };
        if (rMesh.mMaterial[t] != rOptions.mMaterial) {
            push(rMesh.mTets[t], rMesh.mMaterial[t], true);
            continue;
        }
        const std::int32_t si = slot_of[t];
        if (si < 0) {
            const std::int8_t s0 = rSign[static_cast<std::size_t>(rMesh.mTets[t][0])];
            push(rMesh.mTets[t], s0 < 0 ? rOptions.mMaterial + 1 : rOptions.mMaterial, true);
            continue;
        }
        const auto& nr = near[static_cast<std::size_t>(si)];
        const auto& fr = far[static_cast<std::size_t>(si)];
        const bool whole_near = nr.size() == 1 && fr.empty() && nr[0] == rMesh.mTets[t];
        const bool whole_far = fr.size() == 1 && nr.empty() && fr[0] == rMesh.mTets[t];
        for (const auto& piece : nr)
            push(piece, rOptions.mMaterial + 1, whole_near);
        for (const auto& piece : fr)
            push(piece, rOptions.mMaterial, whole_far);
    }
    rSign.resize(out.mPoints.size(), 0);
    rMesh = std::move(out);
    return report;
}

std::vector<std::size_t> stuff_flat_on_surface(
    const std::vector<Vec3>& rPoints, const std::vector<std::int8_t>& rSign,
    const std::vector<std::array<std::int64_t, 4>>& rTets) {
    std::vector<std::size_t> flat;
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        const auto& v = rTets[t];
        if (!std::all_of(v.begin(), v.end(),
                         [&](std::int64_t V) { return rSign[static_cast<std::size_t>(V)] == 0; }))
            continue;
        std::array<Vec3, 4> p{};
        for (std::size_t k = 0; k < 4; ++k)
            p[k] = rPoints[static_cast<std::size_t>(v[k])];
        const auto angles = GeometryUtils::TetDihedralAnglesDeg(p[0], p[1], p[2], p[3]);
        const auto [lo, hi] = std::minmax_element(angles.begin(), angles.end());
        if (!(*lo >= kStuffLeastDihedral && *hi <= kStuffGreatestDihedral))
            flat.push_back(t);
    }
    if (flat.empty())
        return flat;
    std::vector<std::int64_t> start, at;
    vertex_cell_csr(rTets, rPoints.size(), start, at);
    std::vector<std::uint8_t> gone(rTets.size(), 0);
    // The tetrahedra left that hold both ends of an edge, other than T.
    const auto around = [&](std::size_t T, std::int64_t A, std::int64_t B, const auto& rVisit) {
        for (std::int64_t q = start[static_cast<std::size_t>(A)];
             q < start[static_cast<std::size_t>(A) + 1]; ++q) {
            const auto t = static_cast<std::size_t>(at[static_cast<std::size_t>(q)]);
            const auto& v = rTets[t];
            if (t != T && gone[t] == 0 && std::find(v.begin(), v.end(), B) != v.end())
                rVisit(v);
        }
    };
    std::vector<std::size_t> left_out;
    for (const std::size_t t : flat) {
        const auto v = rTets[t];
        // The corners opposite the faces it shares.
        std::array<std::size_t, 4> shared{};
        std::size_t n = 0;
        for (std::size_t k = 0; k < 4; ++k) {
            const std::int64_t a = v[(k + 1) % 4], b = v[(k + 2) % 4], c = v[(k + 3) % 4];
            bool found = false;
            around(t, a, b, [&](const auto& rV) {
                found = found || std::find(rV.begin(), rV.end(), c) != rV.end();
            });
            if (found)
                shared[n++] = k;
        }
        if (n > 2)
            continue;
        if (n == 2) {
            // The edge of both shared faces comes to the boundary: every other
            // face around it must have a tetrahedron on each side.
            std::array<std::int64_t, 2> e{};
            for (std::size_t k = 0, j = 0; k < 4; ++k)
                if (k != shared[0] && k != shared[1])
                    e[j++] = v[k];
            std::vector<std::int64_t> third;
            around(t, e[0], e[1], [&](const auto& rV) {
                for (const std::int64_t w : rV)
                    if (w != e[0] && w != e[1])
                        third.push_back(w);
            });
            std::sort(third.begin(), third.end());
            std::size_t once = 0;
            for (std::size_t i = 0; i < third.size(); ++i)
                once += (i == 0 || third[i - 1] != third[i]) &&
                        (i + 1 == third.size() || third[i + 1] != third[i]);
            if (once != 2)
                continue;
        }
        gone[t] = 1;
        left_out.push_back(t);
    }
    return left_out;
}

namespace {

// How far inside the paper's bound the worst dihedral angle lies, in degrees.
double isostuff_margin(const std::vector<Vec3>& rPoints, const std::array<std::int64_t, 4>& rT) {
    std::array<Vec3, 4> p{};
    for (std::size_t c = 0; c < 4; ++c)
        p[c] = rPoints[static_cast<std::size_t>(rT[c])];
    if (!(tet_volume(p[0], p[1], p[2], p[3]) > 0.0))
        return -180.0;
    const auto angles = GeometryUtils::TetDihedralAnglesDeg(p[0], p[1], p[2], p[3]);
    const auto [lo, hi] = std::minmax_element(angles.begin(), angles.end());
    return std::min(*lo - kStuffLeastDihedral, kStuffGreatestDihedral - *hi);
}

}  // namespace

std::array<std::int64_t, 2> stuff_repair_bound(
    std::vector<Vec3>& rPoints, const std::vector<std::uint8_t>& rOn,
    const std::vector<std::uint8_t>& rPinned, const std::vector<std::array<std::int64_t, 4>>& rTets,
    const StuffProject& rProject) {
    constexpr double enough = 0.01;  // degrees inside the bound
    std::vector<std::size_t> flat;
    for (std::size_t t = 0; t < rTets.size(); ++t)
        if (std::any_of(rTets[t].begin(), rTets[t].end(),
                        [&](std::int64_t V) { return rOn[static_cast<std::size_t>(V)] != 0; }) &&
            !(isostuff_margin(rPoints, rTets[t]) >= 0.0))
            flat.push_back(t);
    const auto found = static_cast<std::int64_t>(flat.size());
    if (flat.empty())
        return {0, 0};
    std::vector<std::int64_t> start, at;
    vertex_cell_csr(rTets, rPoints.size(), start, at);
    const auto star = [&](std::size_t V) {
        double worst = enough;
        for (std::int64_t q = start[V]; q < start[V + 1]; ++q) {
            const std::int64_t t = at[static_cast<std::size_t>(q)];
            worst = std::min(worst, isostuff_margin(rPoints, rTets[static_cast<std::size_t>(t)]));
        }
        return worst;
    };
    for (int round = 0; round < 64 && !flat.empty(); ++round) {
        bool moved = false;
        std::vector<std::size_t> next;
        for (const std::size_t t : flat) {
            double size = 0.0;
            for (std::size_t k = 1; k < 4; ++k)
                size = std::max(
                    size, vec3_norm(vec3_sub(rPoints[static_cast<std::size_t>(rTets[t][k])],
                                             rPoints[static_cast<std::size_t>(rTets[t][0])])));
            for (const std::int64_t id : rTets[t]) {
                const auto v = static_cast<std::size_t>(id);
                if (rOn[v] == 0 && rPinned[v] != 0)
                    continue;
                const Vec3 from = rPoints[v];
                double best = star(v);
                Vec3 to = from;
                for (const double step : {0.1, 0.05, 0.02, 0.01, 0.005})
                    for (int k = 0; k < 27; ++k) {
                        const int i = k % 3 - 1, j = (k / 3) % 3 - 1, l = k / 9 - 1;
                        const Vec3 way{static_cast<double>(i), static_cast<double>(j),
                                       static_cast<double>(l)};
                        const Vec3 q = vec3_add(from, vec3_scale(vec3_normalize(way), step * size));
                        if (rOn[v] == 0)
                            rPoints[v] = q;
                        else if (!rProject(q, rPoints[v]))
                            continue;
                        if (const double m = star(v); m > best + 1e-6) {
                            best = m;
                            to = rPoints[v];
                        }
                    }
                rPoints[v] = to;
                moved = moved || to != from;
                for (std::int64_t q = start[v]; q < start[v + 1]; ++q)
                    next.push_back(static_cast<std::size_t>(at[static_cast<std::size_t>(q)]));
            }
        }
        std::sort(next.begin(), next.end());
        next.erase(std::unique(next.begin(), next.end()), next.end());
        std::erase_if(next,
                      [&](std::size_t T) { return isostuff_margin(rPoints, rTets[T]) >= 0.0; });
        flat = std::move(next);
        if (!moved)
            break;
    }
    return {found, static_cast<std::int64_t>(flat.size())};
}

}  // namespace detail
}  // namespace meshioplusplus
