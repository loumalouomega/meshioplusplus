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
// octree_mesh, tetrahedral output: fitting and optimisation after stuffing and
// feature snapping. Each round relocates the interior nodes by an ODT pass
// (`smooth_odt_pass`), relaxes the nodes on the skin along it (the mean of
// their neighbours on the skin, projected back onto the skin, kept only where
// it raises the worst dihedral angle around the node), puts back any node
// whose worst dihedral fell below the mesh's worst before the round, and
// (one material) tries 2-3 and 3-2 flips (`optimize_volume`), kept only when
// they do not lower that worst angle either. Features, the lattice's box and
// the interfaces between materials stay fixed. Anonymous-namespace helpers
// are prefixed `octmo_` (the amalgamation concatenates every translation
// unit into one).

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

// Project includes
#include "../detail/bcc_octree_tets.hpp"
#include "../detail/tet_flips.hpp"
#include "../detail/vertex_cell_csr.hpp"
#include "octree_mesh_internal.hpp"
#include "smooth_odt.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// The smallest and the largest dihedral angle of a tetrahedron, from one
// tet_dihedral_angles call (its angles are ascending); -1 and 181 for one
// that is not positive.
std::pair<double, double> octmo_min_max_dihedral(const std::vector<Vec3>& rP,
                                                 const std::array<std::int64_t, 4>& rT) {
    const Vec3& a = rP[static_cast<std::size_t>(rT[0])];
    const Vec3& b = rP[static_cast<std::size_t>(rT[1])];
    const Vec3& c = rP[static_cast<std::size_t>(rT[2])];
    const Vec3& d = rP[static_cast<std::size_t>(rT[3])];
    if (triple_product(vec3_sub(b, a), vec3_sub(c, a), vec3_sub(d, a)) <= 0.0)
        return {-1.0, 181.0};
    const std::array<double, 6> angles = tet_dihedral_angles(a, b, c, d);
    return {angles[0], angles[5]};
}

// The smallest dihedral angle of every tetrahedron into @p rLo and the largest
// into @p rHi, recomputed only where @p pDirty is set (every tetrahedron when it
// is null, or when the arrays do not have the tetrahedra's size); returns the
// minimum of @p rLo and the maximum of @p rHi.
std::pair<double, double> octmo_angles(const std::vector<Vec3>& rP,
                                       const std::vector<std::array<std::int64_t, 4>>& rT,
                                       std::vector<double>& rLo, std::vector<double>& rHi,
                                       const std::vector<std::uint8_t>* pDirty = nullptr) {
    const bool all = !pDirty || rLo.size() != rT.size() || rHi.size() != rT.size();
    rLo.resize(rT.size());
    rHi.resize(rT.size());
    parallel_for(rT.size(), [&](std::size_t t) {
        if (all || (*pDirty)[t])
            std::tie(rLo[t], rHi[t]) = octmo_min_max_dihedral(rP, rT[t]);
    });
    double lo = 180.0;
    for (double a : rLo)
        lo = std::min(lo, a);
    double hi = 0.0;
    for (double a : rHi)
        hi = std::max(hi, a);
    return {lo, hi};
}

}  // namespace

void octree_mesh_optimize(OctreeMeshSetup& rS, const OctreeMeshOptions& rO, OctreeMeshResult& rR,
                          OctreeMeshTets& rTets) {
    if (rO.mFitIterations <= 0)
        return;
    // The tetrahedra that are kept, as their own mesh.
    std::vector<std::size_t> kept;
    std::int32_t lo_mat = 1 << 30, hi_mat = -1;
    for (std::size_t t = 0; t < rTets.mTets.size(); ++t)
        if (rTets.mMaterial[t] > 0 || rO.mKeepOutside) {
            kept.push_back(t);
            lo_mat = std::min(lo_mat, rTets.mMaterial[t]);
            hi_mat = std::max(hi_mat, rTets.mMaterial[t]);
        }
    if (kept.empty())
        return;
    const bool one_material = lo_mat == hi_mat;
    std::vector<std::array<std::int64_t, 4>> tets(kept.size());
    for (std::size_t n = 0; n < kept.size(); ++n)
        tets[n] = rTets.mTets[kept[n]];
    std::vector<Vec3>& pts = rTets.mPoints;
    const std::size_t np = pts.size();
    // The faces used once (the mesh's boundary: the skin, and the box with
    // keep_outside), and the skin's surface graph.
    if (static_cast<std::uint64_t>(np) >= (std::uint64_t{1} << 32))
        throw std::invalid_argument("octree_mesh: at most 2^32 points can be optimised");
    struct FaceRec {
        std::array<std::uint32_t, 3> mKey;
        std::int32_t mMaterial;
    };
    std::vector<std::uint8_t> boundary(np, 0);
    // The skin's edges as (vertex, neighbour), sorted and unique: the rows of
    // the surface graph, `surf_start[v] .. surf_start[v + 1]`.
    std::vector<std::array<std::uint32_t, 2>> surf_adj;
    {
        std::vector<FaceRec> faces(tets.size() * 4);
        const auto& tet_faces = cell_faces(CellType::Tetra);
        parallel_for(tets.size(), [&](std::size_t n) {
            for (std::size_t f = 0; f < 4; ++f) {
                FaceRec& r_face = faces[n * 4 + f];
                for (std::size_t c = 0; c < 3; ++c)
                    r_face.mKey[c] = static_cast<std::uint32_t>(tets[n][tet_faces[f].mNodes[c]]);
                std::sort(r_face.mKey.begin(), r_face.mKey.end());
                r_face.mMaterial = rTets.mMaterial[kept[n]];
            }
        });
        parallel_sort(faces.begin(), faces.end(), [](const FaceRec& rA, const FaceRec& rB) {
            return rA.mKey != rB.mKey ? rA.mKey < rB.mKey : rA.mMaterial < rB.mMaterial;
        });
        for (std::size_t i = 0; i < faces.size();) {
            std::size_t j = i;
            while (j < faces.size() && faces[j].mKey == faces[i].mKey)
                ++j;
            const auto& k = faces[i].mKey;
            const bool once = j - i == 1;
            const bool interface = j - i == 2 && faces[i].mMaterial != faces[i + 1].mMaterial;
            if (once)
                for (const std::uint32_t v : k)
                    boundary[v] = 1;
            // The skin: an inside face used once, or one between two materials.
            if ((once && faces[i].mMaterial > 0) || interface)
                for (std::size_t e = 0; e < 3; ++e) {
                    surf_adj.push_back({k[e], k[(e + 1) % 3]});
                    surf_adj.push_back({k[(e + 1) % 3], k[e]});
                }
            i = j;
        }
    }
    std::sort(surf_adj.begin(), surf_adj.end());
    surf_adj.erase(std::unique(surf_adj.begin(), surf_adj.end()), surf_adj.end());
    std::vector<std::size_t> surf_start(np + 1, 0);
    for (const auto& a : surf_adj)
        ++surf_start[a[0] + std::size_t{1}];
    for (std::size_t p = 0; p < np; ++p)
        surf_start[p + 1] += surf_start[p];
    // What never moves: features, the box, the interfaces of several materials,
    // and (for the interior pass) every node on the skin.
    std::vector<std::uint8_t> frozen(np, 0), slide(np, 0);
    for (std::size_t p = 0; p < np; ++p) {
        const bool on_skin = surf_start[p] != surf_start[p + 1];
        const bool feature = !rTets.mFeature.empty() && rTets.mFeature[p];
        frozen[p] = boundary[p] || on_skin || feature || rTets.mOnSkin[p];
        slide[p] = on_skin && !feature && one_material && rTets.mOnSkin[p];
        if (boundary[p] && !on_skin)
            slide[p] = 0;  // the box
    }
    std::vector<std::uint8_t> moved(np, 0);
    SmoothOptions so;
    so.mMethod = SmoothMethod::Odt;
    // The dihedral floor below already puts back every node that inverts a
    // tetrahedron, so the pass's own guard (and its log line per sweep) is
    // only needed without it.
    so.mGuardInversion = !rO.mDihedralFloorGuard;
    so.mLambda = 0.9;
    std::int64_t flips = 0;
    std::vector<double> xyz(np * 3);
    std::vector<double> angle, big, fa, fb;
    std::vector<Vec3> before(np);
    std::vector<std::int64_t> inc_start, inc_at;
    bool inc_valid = false;
    bool angles_valid = false;
    std::vector<std::uint8_t> dirty;
    std::vector<std::int8_t> fine_now;
    std::vector<std::size_t> sliders;
    std::vector<Vec3> target;
    for (std::size_t p = 0; p < np; ++p)
        if (slide[p])
            sliders.push_back(p);
    target.resize(sliders.size());
    for (std::int64_t round = 0; round < rO.mFitIterations; ++round) {
        double floor = 0.0;
        double ceiling = 0.0;
        if (!angles_valid) {
            std::tie(floor, ceiling) = octmo_angles(pts, tets, angle, big);
            angles_valid = true;
        } else {
            floor = 180.0;
            for (double a : angle)
                floor = std::min(floor, a);
            ceiling = 0.0;
            for (double a : big)
                ceiling = std::max(ceiling, a);
        }
        before = pts;
        // 1. ODT relocation of the interior nodes.
        for (std::size_t p = 0; p < np; ++p)
            for (std::size_t k = 0; k < 3; ++k)
                xyz[p * 3 + k] = pts[p][k];
        if (!inc_valid) {
            vertex_cell_csr(tets, np, inc_start, inc_at);
            inc_valid = true;
        }
        smooth_odt_pass(xyz, tets, frozen, so, inc_start, inc_at);
        for (std::size_t p = 0; p < np; ++p)
            for (std::size_t k = 0; k < 3; ++k)
                pts[p][k] = xyz[p * 3 + k];
        // 2. The skin's nodes slide along it, where that helps.
        for (std::size_t k = 0; k < sliders.size(); ++k) {
            Vec3 c{0.0, 0.0, 0.0};
            const std::size_t first = surf_start[sliders[k]];
            const std::size_t last = surf_start[sliders[k] + 1];
            for (std::size_t a = first; a < last; ++a)
                c = vec3_add(c, pts[surf_adj[a][1]]);
            target[k] = vec3_scale(c, 1.0 / static_cast<double>(last - first));
        }
        const auto hits = sliders.empty() ? std::vector<ClosestPointHit>{}
                                          : query_closest_points(rS.mQuery, target);
        for (std::size_t k = 0; k < sliders.size(); ++k) {
            const std::size_t p = sliders[k];
            // The node's worst angle: the smaller of its smallest dihedral
            // and 180 minus its largest.
            auto worst_at = [&]() {
                double w = 180.0;
                for (std::int64_t ei = inc_start[p]; ei < inc_start[p + 1]; ++ei) {
                    const std::int64_t t = inc_at[static_cast<std::size_t>(ei)];
                    const auto [lo, hi] =
                        octmo_min_max_dihedral(pts, tets[static_cast<std::size_t>(t)]);
                    w = std::min({w, lo, 180.0 - hi});
                }
                return w;
            };
            const double worst = worst_at();
            const Vec3 keep = pts[p];
            pts[p] = hits[k].mPoint;
            const double after = worst_at();
            if (after <= worst) {
                pts[p] = keep;
                continue;
            }
        }
        // 3. The dihedral floor: put back every node whose worst angle fell
        // below the mesh's worst before the round, or that inverted or flattened
        // a tetrahedron, until none does.
        if (rO.mDihedralFloorGuard) {
            fine_now.assign(tets.size(), -1);
            const auto spoiled_by_move = [&](const std::size_t T) {
                const std::array<std::int64_t, 4>& rT = tets[T];
                if (fine_now[T] < 0) {
                    const auto [volume_now, tolerance_now] =
                        octree_mesh_volume_and_tolerance(pts, rT, rO.mZeroVolumeFactor);
                    fine_now[T] = volume_now > tolerance_now ? 1 : 0;
                }
                if (fine_now[T] == 1)
                    return false;
                const auto [volume_before, tolerance_before] =
                    octree_mesh_volume_and_tolerance(before, rT, rO.mZeroVolumeFactor);
                return volume_before > tolerance_before;
            };
            dirty.assign(tets.size(), 1);
            bool guard_failed = false;
            for (int sweep = 0; sweep < 64; ++sweep) {
                octmo_angles(pts, tets, angle, big, sweep == 0 ? nullptr : &dirty);
                std::fill(dirty.begin(), dirty.end(), std::uint8_t{0});
                std::fill(fine_now.begin(), fine_now.end(), std::int8_t{-1});
                bool any = false;
                for (std::size_t p = 0; p < np; ++p) {
                    if (pts[p] == before[p])
                        continue;
                    for (std::int64_t ei = inc_start[p]; ei < inc_start[p + 1]; ++ei) {
                        const std::int64_t t = inc_at[static_cast<std::size_t>(ei)];
                        if (angle[static_cast<std::size_t>(t)] < floor ||
                            big[static_cast<std::size_t>(t)] > ceiling ||
                            spoiled_by_move(static_cast<std::size_t>(t))) {
                            pts[p] = before[p];
                            for (std::int64_t ej = inc_start[p]; ej < inc_start[p + 1]; ++ej) {
                                const auto u =
                                    static_cast<std::size_t>(inc_at[static_cast<std::size_t>(ej)]);
                                fine_now[u] = -1;
                                dirty[u] = 1;
                            }
                            any = true;
                            break;
                        }
                    }
                }
                if (!any)
                    break;
                if (sweep == 63) {
                    pts = before;  // never left below the floor
                    guard_failed = true;
                }
            }
            angles_valid = !guard_failed;
        } else {
            angles_valid = false;
        }
        for (std::size_t p = 0; p < np; ++p)
            if (pts[p] != before[p])
                moved[p] = 1;
        // 4. Flips, for one material, kept when the worst angle holds.
        // Call tet_flip_pass_23 and tet_flip_pass_32 directly on our coordinate
        // buffer, matching optimize_volume()'s exact bbox/epsilons/default
        // mMinImprovement without mesh_from_soup or discarded min scans.
        if (one_material) {
            for (std::size_t p = 0; p < np; ++p)
                for (std::size_t k = 0; k < 3; ++k)
                    xyz[p * 3 + k] = pts[p][k];
            double lo_bb[3] = {0.0, 0.0, 0.0};
            double hi_bb[3] = {0.0, 0.0, 0.0};
            if (np > 0) {
                for (int d = 0; d < 3; ++d)
                    lo_bb[d] = hi_bb[d] = xyz[static_cast<std::size_t>(d)];
                for (std::size_t i = 1; i < np; ++i)
                    for (int d = 0; d < 3; ++d) {
                        const double v = xyz[i * 3 + static_cast<std::size_t>(d)];
                        lo_bb[d] = std::min(lo_bb[d], v);
                        hi_bb[d] = std::max(hi_bb[d], v);
                    }
            }
            const double box_diag = std::sqrt((hi_bb[0] - lo_bb[0]) * (hi_bb[0] - lo_bb[0]) +
                                              (hi_bb[1] - lo_bb[1]) * (hi_bb[1] - lo_bb[1]) +
                                              (hi_bb[2] - lo_bb[2]) * (hi_bb[2] - lo_bb[2]));
            const double eps_len = (box_diag > 0.0 ? box_diag : 1.0) * 1e-14;
            const double eps_vol6 = (box_diag > 0.0 ? box_diag * box_diag * box_diag : 1.0) * 1e-14;
            constexpr double min_improvement = 1e-6;
            const auto quality = [&](const TetFlipTet& t) {
                return tet_flip_quality_tet(xyz, t, eps_len);
            };
            std::vector<TetFlipTet> flipped = tets;
            const std::int64_t n23 =
                tet_flip_pass_23(xyz, flipped, min_improvement, eps_vol6, quality);
            const std::int64_t n32 =
                tet_flip_pass_32(xyz, flipped, min_improvement, eps_len, eps_vol6);
            const std::int64_t nflips = n23 + n32;
            if (nflips > 0) {
                double now = 0.0;
                double now_hi = 0.0;
                if (angles_valid) {
                    now = 180.0;
                    for (double a : angle)
                        now = std::min(now, a);
                    now_hi = 0.0;
                    for (double a : big)
                        now_hi = std::max(now_hi, a);
                } else {
                    std::tie(now, now_hi) = octmo_angles(pts, tets, angle, big);
                    angles_valid = true;
                }
                const auto [flipped_lo, flipped_hi] = octmo_angles(pts, flipped, fa, fb);
                if (flipped_lo >= std::min(now, floor) && flipped_hi <= std::max(now_hi, ceiling)) {
                    tets.swap(flipped);
                    angle.swap(fa);
                    big.swap(fb);
                    flips += nflips;
                    inc_valid = false;
                    angles_valid = true;
                }
            }
        }
    }
    // Write back: tetrahedra that kept their vertices and did not move keep
    // their lattice shape; the rest are optimised shapes.
    using TetKeyPair = std::pair<std::array<std::int64_t, 4>, std::size_t>;
    std::vector<TetKeyPair> old;
    old.reserve(kept.size());
    for (std::size_t n = 0; n < kept.size(); ++n) {
        auto k = rTets.mTets[kept[n]];
        std::sort(k.begin(), k.end());
        old.emplace_back(k, kept[n]);
    }
    std::stable_sort(old.begin(), old.end(), [](const TetKeyPair& rA, const TetKeyPair& rB) {
        return rA.first < rB.first;
    });
    old.erase(std::unique(
                  old.begin(), old.end(),
                  [](const TetKeyPair& rA, const TetKeyPair& rB) { return rA.first == rB.first; }),
              old.end());
    OctreeMeshTets out;
    out.mPoints = std::move(rTets.mPoints);
    out.mOnSkin = std::move(rTets.mOnSkin);
    out.mFeature = std::move(rTets.mFeature);
    out.mChainGaps = rTets.mChainGaps;
    out.mNumMaterials = rTets.mNumMaterials;
    out.mTets.reserve(tets.size());
    out.mMaterial.reserve(tets.size());
    out.mLevel.reserve(tets.size());
    const LinearOctree& tree = rS.mOctree.mTree;
    for (const auto& t : tets) {
        auto k = t;
        std::sort(k.begin(), k.end());
        const auto it =
            std::lower_bound(old.begin(), old.end(), k,
                             [](const TetKeyPair& rE, const std::array<std::int64_t, 4>& rKey) {
                                 return rE.first < rKey;
                             });
        const bool found = it != old.end() && it->first == k;
        bool still = found;
        for (std::int64_t v : t)
            still = still && !moved[static_cast<std::size_t>(v)];
        out.mTets.push_back(t);
        if (found) {
            out.mMaterial.push_back(rTets.mMaterial[it->second]);
            out.mLevel.push_back(rTets.mLevel[it->second]);
        } else {
            out.mMaterial.push_back(lo_mat);
            // The level of the leaf holding the centroid.
            Vec3 c{0.0, 0.0, 0.0};
            for (std::int64_t v : t)
                c = vec3_add(c, vec3_scale(out.mPoints[static_cast<std::size_t>(v)], 0.25));
            const double fine = rS.mFrame.Fine();
            std::int64_t x[3];
            for (std::size_t q = 0; q < 3; ++q)
                x[q] = std::clamp<std::int64_t>(
                    static_cast<std::int64_t>(std::floor((c[q] - rS.mFrame.mOrigin[q]) / fine)), 0,
                    tree.Extent(q) - 1);
            const std::int64_t j = tree.Locate(x[0], x[1], x[2]);
            out.mLevel.push_back(j < 0 ? 0 : tree.mLevel[static_cast<std::size_t>(j)]);
        }
        out.mShape.push_back(still ? rTets.mShape[it->second] : 0);
        out.mCut.push_back(still ? rTets.mCut[it->second] : std::uint8_t{1});
    }
    std::int64_t nmoved = 0;
    for (std::uint8_t m : moved)
        nmoved += m;
    rR.mNumOptimizedMoves = nmoved;
    rR.mNumFlips = flips;
    rTets = std::move(out);
}

}  // namespace detail
}  // namespace meshioplusplus
