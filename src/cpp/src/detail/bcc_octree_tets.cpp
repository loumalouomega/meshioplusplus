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
// The graded BCC tetrahedralisation of detail/bcc_octree_tets.hpp.
// Anonymous-namespace helpers are prefixed `bcco_` (the amalgamation
// concatenates every translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "bcc_octree_tets.hpp"
#include "geometry_utils.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

using BccoPoint = std::array<std::int64_t, 3>;

std::uint64_t bcco_key(const BccoPoint& rP) {
    return linoct_key(rP[0], rP[1], rP[2]);
}

// One tetrahedron before numbering: its vertices' keys, the types of all four
// (two bits each) and its shape. The leaves' tetrahedra are held all at once, so
// a record is 40 bytes rather than the 112 of the coordinates themselves.
struct BccoTet {
    std::array<std::uint64_t, 4> mKey;
    std::uint32_t mLeaf;
    std::uint8_t mTypes;
    std::uint8_t mShape;

    std::uint8_t Type(std::size_t K) const {
        return static_cast<std::uint8_t>((mTypes >> (2 * K)) & 3);
    }
};

// The exact orientation of four integer points: the sign of
// `(b - a) · ((c - a) × (d - a))`, computed on the differences divided by
// their common power of two so that nothing overflows.
int bcco_orientation(const BccoPoint* pV) {
    std::int64_t d[3][3];
    std::int64_t g = 0;
    for (std::size_t r = 0; r < 3; ++r)
        for (std::size_t k = 0; k < 3; ++k) {
            d[r][k] = pV[r + 1][k] - pV[0][k];
            g = std::gcd(g, d[r][k] < 0 ? -d[r][k] : d[r][k]);
        }
    if (g > 1)
        for (auto& row : d)
            for (std::int64_t& v : row)
                v /= g;
    const std::int64_t det = d[0][0] * (d[1][1] * d[2][2] - d[1][2] * d[2][1]) -
                             d[0][1] * (d[1][0] * d[2][2] - d[1][2] * d[2][0]) +
                             d[0][2] * (d[1][0] * d[2][1] - d[1][1] * d[2][0]);
    return (det > 0) - (det < 0);
}

// Emit `(apex0, apex1, a, b)` positively oriented.
void bcco_emit(std::vector<BccoTet>& rOut, const BccoPoint& rP0, BccVertexType T0,
               const BccoPoint& rP1, BccVertexType T1, const BccoPoint& rA, const BccoPoint& rB,
               std::uint8_t Shape) {
    const BccoPoint v[4] = {rP0, rP1, rA, rB};
    const int o = bcco_orientation(v);
    if (o == 0)
        throw std::logic_error("meshio++: bcc_octree_lattice: a degenerate tetrahedron");
    // The last two vertices are corners (type 0) either way round.
    const std::uint64_t a = bcco_key(rA), b = bcco_key(rB);
    BccoTet t{};
    t.mKey = {bcco_key(rP0), bcco_key(rP1), o < 0 ? b : a, o < 0 ? a : b};
    t.mTypes =
        static_cast<std::uint8_t>(static_cast<unsigned>(T0) | static_cast<unsigned>(T1) << 2);
    t.mShape = Shape;
    rOut.push_back(t);
}

}  // namespace

std::array<double, 6> tet_dihedral_angles(const Vec3& rA, const Vec3& rB, const Vec3& rC,
                                          const Vec3& rD) {
    std::array<double, 6> out =
        GeometryUtils::TetDihedralAnglesDeg(rA, rB, rC, rD, /*GuardZero=*/false);
    std::sort(out.begin(), out.end());
    return out;
}

BccLattice bcc_octree_lattice(const LinearOctree& rTree, std::int64_t MaxTets) {
    for (std::size_t k = 0; k < 3; ++k)
        if (rTree.Extent(k) > (std::int64_t{1} << 20))
            throw std::invalid_argument(
                "meshio++: bcc_octree_lattice: the lattice is too fine for doubled keys");
    const std::size_t n = rTree.Size();
    // Every leaf corner, on the doubled lattice.
    std::vector<std::uint64_t> corner(n * 8);
    parallel_for(n, [&](std::size_t i) {
        const auto lo = rTree.Lo(i);
        const std::int64_t s2 = 2 * rTree.Span(i);
        for (std::size_t c = 0; c < 8; ++c)
            corner[i * 8 + c] =
                bcco_key({2 * lo[0] + ((c & 1) ? s2 : 0), 2 * lo[1] + ((c & 2) ? s2 : 0),
                          2 * lo[2] + ((c & 4) ? s2 : 0)});
    });
    parallel_sort(corner.begin(), corner.end());
    corner.erase(std::unique(corner.begin(), corner.end()), corner.end());
    auto is_corner = [&](const BccoPoint& rP) {
        return std::binary_search(corner.begin(), corner.end(), bcco_key(rP));
    };
    const auto faces = linear_octree_directions(OctreeAdjacency::Face);

    // Every leaf's tetrahedra, in a fixed order (chunked to avoid per-leaf vectors).
    const std::size_t nchunks = std::min<std::size_t>(n, 64);
    const std::size_t chunk_sz = nchunks ? (n + nchunks - 1) / nchunks : 0;
    std::vector<std::vector<BccoTet>> per_chunk(nchunks);
    parallel_for(nchunks, [&](std::size_t chunk_i) {
        const std::size_t b_idx = chunk_i * chunk_sz;
        if (b_idx >= n)
            return;
        const std::size_t e_idx = std::min(n, b_idx + chunk_sz);
        std::vector<BccoTet>& out = per_chunk[chunk_i];
        out.reserve((e_idx - b_idx) * 12);
        std::vector<std::int64_t> nb;
        std::vector<std::pair<BccoPoint, BccoPoint>> seg;
        std::vector<std::uint8_t> cut;
        for (std::size_t i = b_idx; i < e_idx; ++i) {
            const std::size_t leaf_start = out.size();
            const auto lo = rTree.Lo(i);
            const std::int64_t s = rTree.Span(i);  // finest units
            const BccoPoint centre{2 * lo[0] + s, 2 * lo[1] + s, 2 * lo[2] + s};
            for (const auto& d : faces) {
                const std::size_t k = d[0] ? 0 : (d[1] ? 1 : 2);
                const int sg = d[0] + d[1] + d[2];
                const std::size_t u = (k + 1) % 3, v = (k + 2) % 3;
                const std::int64_t plane = 2 * lo[k] + (sg > 0 ? 2 * s : 0);
                linear_octree_neighbours_into(rTree, i, d[0], d[1], d[2], nb);
                auto at = [&](std::int64_t A, std::int64_t B) {
                    BccoPoint p{};
                    p[k] = plane;
                    p[u] = A;
                    p[v] = B;
                    return p;
                };
                // The boundary of a square [u0, u0 + w] x [v0, v0 + w] on the
                // face, as segments, each cut at its midpoint when a corner
                // lies there; `Cut` receives whether it was.
                auto loop = [&](std::int64_t U0, std::int64_t V0, std::int64_t W) {
                    seg.clear();
                    cut.clear();
                    const BccoPoint q[4] = {at(U0, V0), at(U0 + W, V0), at(U0 + W, V0 + W),
                                            at(U0, V0 + W)};
                    for (std::size_t e = 0; e < 4; ++e) {
                        const BccoPoint& a = q[e];
                        const BccoPoint& b = q[(e + 1) % 4];
                        BccoPoint m{};
                        for (std::size_t c = 0; c < 3; ++c)
                            m[c] = (a[c] + b[c]) / 2;
                        if (W % 2 == 0 && is_corner(m)) {
                            // A second cut would need leaves two levels apart.
                            BccoPoint m1{}, m2{};
                            for (std::size_t c = 0; c < 3; ++c) {
                                m1[c] = (a[c] + m[c]) / 2;
                                m2[c] = (m[c] + b[c]) / 2;
                            }
                            if ((W / 2) % 2 == 0 && (is_corner(m1) || is_corner(m2)))
                                throw std::logic_error(
                                    "meshio++: bcc_octree_lattice: the tree is not 2:1-balanced "
                                    "across edges");
                            seg.emplace_back(a, m);
                            seg.emplace_back(m, b);
                            cut.push_back(1);
                            cut.push_back(1);
                        } else {
                            seg.emplace_back(a, b);
                            cut.push_back(0);
                        }
                    }
                };
                const std::int64_t u0 = 2 * lo[u], v0 = 2 * lo[v], w = 2 * s;
                if (nb.size() == 1 &&
                    rTree.mLevel[static_cast<std::size_t>(nb[0])] == rTree.mLevel[i]) {
                    // The same size across: the BCC tetrahedra around the axis
                    // between the two centres, emitted by the lower leaf.
                    if (sg < 0)
                        continue;
                    BccoPoint other = centre;
                    other[k] += 2 * s;
                    loop(u0, v0, w);
                    for (std::size_t e = 0; e < seg.size(); ++e)
                        bcco_emit(out, centre, BccVertexType::Centre, other, BccVertexType::Centre,
                                  seg[e].first, seg[e].second, cut[e] ? 2 : 1);
                    continue;
                }
                if (nb.size() <= 1) {
                    // The domain boundary, or a coarser leaf across: one portion.
                    BccoPoint q = at(u0 + s, v0 + s);
                    loop(u0, v0, w);
                    for (std::size_t e = 0; e < seg.size(); ++e)
                        bcco_emit(out, centre, BccVertexType::Centre, q, BccVertexType::FaceCentre,
                                  seg[e].first, seg[e].second, cut[e] ? 4 : 3);
                    continue;
                }
                // Four finer leaves across: four portions, their faces.
                if (nb.size() != 4)
                    throw std::logic_error(
                        "meshio++: bcc_octree_lattice: the tree is not 2:1-balanced across faces");
                const std::int64_t h = s;  // the quarter square's edge, doubled
                for (std::int64_t qv = 0; qv < 2; ++qv)
                    for (std::int64_t qu = 0; qu < 2; ++qu) {
                        const std::int64_t a0 = u0 + qu * h, b0 = v0 + qv * h;
                        const BccoPoint q = at(a0 + h / 2, b0 + h / 2);
                        loop(a0, b0, h);
                        for (std::size_t e = 0; e < seg.size(); ++e) {
                            if (cut[e])
                                throw std::logic_error(
                                    "meshio++: bcc_octree_lattice: the tree is not 2:1-balanced "
                                    "across edges");
                            // Outer when the segment lies on the leaf's own edge.
                            const BccoPoint& a = seg[e].first;
                            const BccoPoint& b = seg[e].second;
                            const bool outer = (a[u] == b[u] && (a[u] == u0 || a[u] == u0 + w)) ||
                                               (a[v] == b[v] && (a[v] == v0 || a[v] == v0 + w));
                            bcco_emit(out, centre, BccVertexType::Centre, q,
                                      BccVertexType::FaceCentre, a, b, outer ? 5 : 6);
                        }
                    }
            }
            for (std::size_t ti = leaf_start; ti < out.size(); ++ti)
                out[ti].mLeaf = static_cast<std::uint32_t>(i);
        }
    });

    // Count, check the budget, then number the vertices by key.
    std::vector<std::int64_t> count(nchunks), offset(nchunks);
    for (std::size_t c = 0; c < nchunks; ++c)
        count[c] = static_cast<std::int64_t>(per_chunk[c].size());
    const std::int64_t total =
        parallel_exclusive_scan(count.data(), nchunks, offset.data(), std::int64_t{0});
    if (MaxTets > 0 && total > MaxTets)
        throw std::invalid_argument("meshio++: octree_mesh: the lattice would have " +
                                    std::to_string(total) + " tetrahedra, more than max_tets (" +
                                    std::to_string(MaxTets) + ")");
    using BccoKeyType = std::pair<std::uint64_t, std::uint8_t>;
    BccLattice out;
    out.mTets.resize(static_cast<std::size_t>(total));
    out.mShape.resize(static_cast<std::size_t>(total));
    out.mLeaf.resize(static_cast<std::size_t>(total));
    // Extract flat keys per chunk, copy shape/leaf, and free each chunk's BccoTet
    // storage before sorting so the two never coexist (roadmap 5.48.2).
    std::vector<std::vector<std::uint64_t>> chunk_keys(nchunks);
    std::vector<std::vector<BccoKeyType>> chunk_unique(nchunks);
    parallel_for(nchunks, [&](std::size_t ch) {
        auto& chunk = per_chunk[ch];
        const std::size_t nt_c = chunk.size();
        const auto at = static_cast<std::size_t>(offset[ch]);
        auto& ckeys = chunk_keys[ch];
        auto& cuniq = chunk_unique[ch];
        ckeys.resize(nt_c * 4);
        cuniq.resize(nt_c * 4);
        for (std::size_t t = 0; t < nt_c; ++t) {
            for (std::size_t k = 0; k < 4; ++k) {
                ckeys[t * 4 + k] = chunk[t].mKey[k];
                cuniq[t * 4 + k] = {chunk[t].mKey[k], chunk[t].Type(k)};
            }
            out.mShape[at + t] = chunk[t].mShape;
            out.mLeaf[at + t] = chunk[t].mLeaf;
        }
        std::vector<BccoTet>().swap(chunk);
        std::sort(cuniq.begin(), cuniq.end());
        cuniq.erase(std::unique(cuniq.begin(), cuniq.end(),
                                [](const BccoKeyType& rA, const BccoKeyType& rB) {
                                    return rA.first == rB.first;
                                }),
                    cuniq.end());
        cuniq.shrink_to_fit();
    });
    // K-way merge of deduplicated chunk lists, keeping the lowest type per key.
    struct MergeEntry {
        std::uint64_t mKey;
        std::uint8_t mType;
        std::size_t mChunk;
        std::size_t mPos;
        bool operator>(const MergeEntry& rO) const {
            if (mKey != rO.mKey)
                return mKey > rO.mKey;
            return mType > rO.mType;
        }
    };
    std::vector<MergeEntry> heap;
    heap.reserve(nchunks);
    std::size_t upper = 0;
    for (std::size_t ch = 0; ch < nchunks; ++ch) {
        if (!chunk_unique[ch].empty()) {
            heap.push_back({chunk_unique[ch][0].first, chunk_unique[ch][0].second, ch, 0});
            upper += chunk_unique[ch].size();
        }
    }
    const auto heap_gt = std::greater<>{};
    std::make_heap(heap.begin(), heap.end(), heap_gt);
    out.mKey.reserve(upper);
    out.mType.reserve(upper);
    while (!heap.empty()) {
        std::pop_heap(heap.begin(), heap.end(), heap_gt);
        const MergeEntry cur = heap.back();
        heap.pop_back();
        if (out.mKey.empty() || cur.mKey != out.mKey.back()) {
            out.mKey.push_back(cur.mKey);
            out.mType.push_back(static_cast<BccVertexType>(cur.mType));
        }
        const std::size_t next_pos = cur.mPos + 1;
        const auto& cu = chunk_unique[cur.mChunk];
        if (next_pos < cu.size()) {
            heap.push_back({cu[next_pos].first, cu[next_pos].second, cur.mChunk, next_pos});
            std::push_heap(heap.begin(), heap.end(), heap_gt);
        }
    }
    std::vector<std::vector<BccoKeyType>>().swap(chunk_unique);
    const std::size_t nv = out.mKey.size();
    out.mIjk2.resize(nv);
    parallel_for(nv, [&](std::size_t p) { out.mIjk2[p] = linoct_decode(out.mKey[p]); });
    parallel_for(nchunks, [&](std::size_t ch) {
        const auto at = static_cast<std::size_t>(offset[ch]);
        auto& ckeys = chunk_keys[ch];
        const std::size_t nt_c = ckeys.size() / 4;
        for (std::size_t t = 0; t < nt_c; ++t) {
            for (std::size_t c = 0; c < 4; ++c)
                out.mTets[at + t][c] = static_cast<std::int64_t>(
                    std::lower_bound(out.mKey.begin(), out.mKey.end(), ckeys[t * 4 + c]) -
                    out.mKey.begin());
        }
        std::vector<std::uint64_t>().swap(ckeys);
    });
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
