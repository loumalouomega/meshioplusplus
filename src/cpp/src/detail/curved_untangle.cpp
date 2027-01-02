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
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <set>
#include <unordered_map>
#include <vector>

// Project includes
#include "bernstein_jacobian.hpp"
#include "curved_barrier.hpp"
#include "curved_quad.hpp"
#include "curved_untangle.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

namespace {

/// The least coefficient the barrier works towards, over the straight cell's
/// determinant: a proof is what counts, and a higher one bends good cells.
constexpr double kCuTarget = 0.02;
constexpr double kCuPi = std::numbers::pi;

/// What an element's bound must clear, over its largest coefficient, to count
/// as positive: a node pushed until a corner's angle closes leaves rounding.
constexpr double kCuZero = 1e-9;

/// The cell type the mesher writes such an element as.
const BernsteinElement* cu_element(int Order, bool Quad) {
    if (Order == 2)
        return Quad ? bernstein_element(CellType::Quad9, 9)
                    : bernstein_element(CellType::Triangle6, 6);
    if (Order == 3)
        return Quad ? bernstein_element(CellType::Quad16, 16)
                    : bernstein_element(CellType::Triangle10, 10);
    return Quad
               ? bernstein_element(CellType::VtkLagrangeQuadrilateral, curved_quad_num_nodes(Order))
               : bernstein_element(CellType::VtkLagrangeTriangle,
                                   static_cast<std::size_t>(curved_triangle_num_nodes(Order)));
}

/// The normal of an element's corners, as `bernstein_corner_normal`.
Vec3 cu_own_normal(const CurvedVec3* pX, bool Quad) {
    const Vec3 a = vec3_sub(pX[2], pX[0]);
    return vec3_normalize(Quad ? vec3_cross(a, vec3_sub(pX[3], pX[1]))
                               : vec3_cross(vec3_sub(pX[1], pX[0]), a));
}

/// The moving barrier (curved_barrier.hpp) on the free nodes, each in its
/// parameters.
void cu_barrier(int Order, const std::vector<CurvedUntangleElement>& rElems, double* pX,
                const std::vector<std::int64_t>& rFree, std::vector<std::array<double, 2>>& rUv,
                const CurvedUntangleLift& rLift,
                const std::vector<std::array<double, 4>>* pBounds) {
    const BernsteinElement* triangle = cu_element(Order, false);
    const BernsteinElement* quad = cu_element(Order, true);
    std::vector<BarrierCell> cells;
    std::vector<std::int64_t> conn;
    std::vector<std::int64_t> corners;
    cells.reserve(2 * rElems.size());
    for (const CurvedUntangleElement& r_el : rElems) {
        const BernsteinElement* e = r_el.mQuad ? quad : triangle;
        if (e == nullptr)
            return;
        const Vec3 normal = vec3_normalize(r_el.mNormal);
        cells.push_back({e, conn.size(), normal});
        // Against its own corners' normal too (`curved_element_valid`): a
        // second cell over the same nodes.
        std::array<Vec3, 4> x{};
        for (std::size_t k = 0; k < e->mNumCorners; ++k)
            std::copy_n(pX + 3 * r_el.mNodes[k], 3, x[k].begin());
        const Vec3 own = cu_own_normal(x.data(), r_el.mQuad);
        const double along = vec3_dot(own, normal);
        if (along > 0.0 && along < 1.0 - 1e-12)
            cells.push_back({e, conn.size(), own});
        conn.insert(conn.end(), r_el.mNodes.begin(),
                    r_el.mNodes.begin() + static_cast<std::ptrdiff_t>(e->mNumNodes));
        corners.insert(corners.end(), r_el.mNodes.begin(),
                       r_el.mNodes.begin() + static_cast<std::ptrdiff_t>(e->mNumCorners));
    }
    std::sort(corners.begin(), corners.end());
    std::vector<BarrierNode> nodes;
    nodes.reserve(rFree.size());
    for (const std::int64_t id : rFree)
        nodes.push_back({id, std::binary_search(corners.begin(), corners.end(), id)});
    const auto place = [&](std::size_t N, const std::array<double, 3>& rD) {
        std::array<double, 2> uv{rUv[N][0] + rD[0], rUv[N][1] + rD[1]};
        if (pBounds != nullptr) {
            const auto& r_b = (*pBounds)[N];
            uv = {std::clamp(uv[0], r_b[0], r_b[1]), std::clamp(uv[1], r_b[2], r_b[3])};
        }
        return uv;
    };
    BarrierMotion motion;
    motion.mAxes = [&](std::size_t N, std::array<Vec3, 3>& rAxes) {
        for (std::size_t d = 0; d < 2; ++d) {
            const double du = 1e-6 * (1.0 + std::fabs(rUv[N][d]));
            std::array<double, 2> a = rUv[N];
            std::array<double, 2> b = rUv[N];
            a[d] -= du;
            b[d] += du;
            rAxes[d] = vec3_scale(vec3_sub(rLift(N, b), rLift(N, a)), 0.5 / du);
        }
        return 2;
    };
    motion.mPlace = [&](std::size_t N, const std::array<double, 3>& rD) {
        return rLift(N, place(N, rD));
    };
    motion.mKeep = [&](std::size_t N, const std::array<double, 3>& rD) { rUv[N] = place(N, rD); };
    BarrierOptions options;
    options.mTarget = kCuTarget;
    options.mSerial = true;  // the callers run face by face in parallel
    curved_barrier_untangle(cells, conn, pX, nodes, motion, options);
}

/// The pattern search: the best of eight steps around each free node.
CurvedUntangleReport cu_pattern(int Order, const std::vector<CurvedUntangleElement>& rElems,
                                double* pX, const std::vector<std::int64_t>& rFree,
                                std::vector<std::array<double, 2>>& rUv,
                                const CurvedUntangleLift& rLift,
                                const std::vector<std::array<double, 4>>* pBounds, int MaxSweeps) {
    CurvedUntangleReport out;
    const auto nn = [&](std::size_t E) {
        return rElems[E].mQuad ? static_cast<int>(curved_quad_num_nodes(Order))
                               : curved_triangle_num_nodes(Order);
    };
    const auto node = [&](std::int64_t Id) {
        const auto i = static_cast<std::size_t>(Id);
        return CurvedVec3{pX[3 * i], pX[3 * i + 1], pX[3 * i + 2]};
    };
    const auto nodes_of = [&](std::size_t E) {
        std::array<CurvedVec3, 16> x{};
        for (int i = 0; i < nn(E); ++i)
            x[static_cast<std::size_t>(i)] = node(rElems[E].mNodes[static_cast<std::size_t>(i)]);
        return x;
    };
    const auto valid = [&](std::size_t E) {
        const auto x = nodes_of(E);
        return curved_element_valid(Order, x.data(), rElems[E].mNormal, rElems[E].mQuad);
    };
    const auto bound = [&](std::size_t E) {
        const auto x = nodes_of(E);
        return curved_element_scaled_bound(Order, x.data(), rElems[E].mNormal, rElems[E].mQuad);
    };
    // The free nodes by id, and the elements around each.
    std::unordered_map<std::int64_t, std::size_t> free_of;
    for (std::size_t i = 0; i < rFree.size(); ++i)
        free_of.emplace(rFree[i], i);
    std::vector<std::vector<std::size_t>> around(rFree.size());
    for (std::size_t e = 0; e < rElems.size(); ++e)
        for (int i = 0; i < nn(e); ++i) {
            const auto it = free_of.find(rElems[e].mNodes[static_cast<std::size_t>(i)]);
            if (it != free_of.end())
                around[it->second].push_back(e);
        }
    std::vector<char> bad(rElems.size(), 0);
    for (std::size_t e = 0; e < rElems.size(); ++e)
        if (!valid(e)) {
            bad[e] = 1;
            ++out.mInvalidBefore;
        }
    out.mInvalidAfter = out.mInvalidBefore;
    if (out.mInvalidBefore == 0 || rFree.empty())
        return out;
    // A node's step in its parameters: a quarter of the shortest corner edge
    // of its elements, over the surface's speed along each parameter.
    std::vector<std::array<double, 2>> step(rFree.size(), {0.0, 0.0});
    const auto init_step = [&](std::size_t F) {
        double h = std::numeric_limits<double>::infinity();
        for (const std::size_t e : around[F]) {
            const std::size_t corners = rElems[e].mQuad ? 4 : 3;
            for (std::size_t k = 0; k < corners; ++k)
                h = std::min(h, vec3_norm(vec3_sub(node(rElems[e].mNodes[k]),
                                                   node(rElems[e].mNodes[(k + 1) % corners]))));
        }
        const auto& uv = rUv[F];
        for (std::size_t d = 0; d < 2; ++d) {
            const double du = 1e-6 * (1.0 + std::fabs(uv[d]));
            std::array<double, 2> a = uv, b = uv;
            a[d] -= du;
            b[d] += du;
            const double speed = vec3_norm(vec3_sub(rLift(F, a), rLift(F, b))) / (2.0 * du);
            step[F][d] = speed > 0.0 && std::isfinite(h) ? 0.25 * h / speed : 0.0;
        }
    };
    std::set<std::size_t> active;
    std::vector<char> stepped(rFree.size(), 0);
    const auto activate = [&](std::size_t E) {
        for (int i = 0; i < nn(E); ++i) {
            const auto it = free_of.find(rElems[E].mNodes[static_cast<std::size_t>(i)]);
            if (it == free_of.end())
                continue;
            if (!stepped[it->second]) {
                init_step(it->second);
                stepped[it->second] = 1;
            }
            active.insert(it->second);
        }
    };
    for (std::size_t e = 0; e < rElems.size(); ++e)
        if (bad[e])
            activate(e);
    const auto star_bound = [&](std::size_t F) {
        double b = std::numeric_limits<double>::infinity();
        for (const std::size_t e : around[F])
            b = std::min(b, bound(e));
        return b;
    };
    std::vector<char> was_valid;
    std::vector<std::size_t> touched;
    std::vector<char> touched_mark(rElems.size(), 0);
    for (int sweep = 0; sweep < MaxSweeps && !active.empty(); ++sweep) {
        ++out.mSweeps;
        bool any_step = false;
        touched.clear();
        for (const std::size_t f : active) {
            if (!(step[f][0] > 0.0 || step[f][1] > 0.0))
                continue;
            any_step = true;
            const auto id = static_cast<std::size_t>(rFree[f]);
            const std::array<double, 2> uv0 = rUv[f];
            const CurvedVec3 x0 = node(rFree[f]);
            const double b0 = star_bound(f);
            double best = b0;
            std::array<double, 2> best_uv = uv0;
            CurvedVec3 best_x = x0;
            // The elements around it proved valid now must stay so: a move
            // that raises the worst bound cannot push a neighbour over.
            was_valid.resize(around[f].size());
            for (std::size_t i = 0; i < around[f].size(); ++i)
                was_valid[i] = bad[around[f][i]] ? 0 : 1;
            for (int k = 0; k < 8; ++k) {
                const double a = kCuPi * double(k) / 4.0;
                std::array<double, 2> uv{uv0[0] + step[f][0] * std::cos(a),
                                         uv0[1] + step[f][1] * std::sin(a)};
                if (pBounds != nullptr) {
                    const auto& r_b = (*pBounds)[f];
                    uv = {std::clamp(uv[0], r_b[0], r_b[1]), std::clamp(uv[1], r_b[2], r_b[3])};
                    if (uv == uv0)
                        continue;
                }
                const CurvedVec3 x = rLift(f, uv);
                for (std::size_t c = 0; c < 3; ++c)
                    pX[3 * id + c] = x[c];
                const double b = star_bound(f);
                if (!(b > best + 1e-12))
                    continue;
                bool keeps = true;
                for (std::size_t i = 0; i < around[f].size() && keeps; ++i)
                    if (was_valid[i] && !(bound(around[f][i]) > 0.0))
                        keeps = valid(around[f][i]);
                if (keeps) {
                    best = b;
                    best_uv = uv;
                    best_x = x;
                }
            }
            for (std::size_t c = 0; c < 3; ++c)
                pX[3 * id + c] = best_x[c];
            if (best > b0 + 1e-12) {
                rUv[f] = best_uv;
                ++out.mMoves;
                for (const std::size_t e : around[f])
                    if (!touched_mark[e]) {
                        touched_mark[e] = 1;
                        touched.push_back(e);
                    }
            } else {
                step[f][0] *= 0.5;
                step[f][1] *= 0.5;
                if (step[f][0] < 1e-12 * (1.0 + std::fabs(uv0[0])) &&
                    step[f][1] < 1e-12 * (1.0 + std::fabs(uv0[1])))
                    step[f] = {0.0, 0.0};
            }
        }
        // The elements a move changed are judged again: a newly invalid one
        // brings its own free nodes in.
        for (const std::size_t e : touched) {
            touched_mark[e] = 0;
            const bool now_bad = !valid(e);
            if (now_bad && !bad[e])
                activate(e);
            bad[e] = now_bad ? 1 : 0;
        }
        bool left = false;
        for (std::size_t e = 0; e < rElems.size() && !left; ++e)
            left = bad[e] != 0;
        if (!left || !any_step)
            break;
    }
    out.mInvalidAfter = 0;
    for (std::size_t e = 0; e < rElems.size(); ++e)
        out.mInvalidAfter += valid(e) ? 0 : 1;
    return out;
}

}  // namespace

bool curved_element_valid(int Order, const CurvedVec3* pNodes, const CurvedVec3& rNormal,
                          bool Quad) {
    if (!(Quad ? curved_quad_check(Order, pNodes, rNormal).mValid
               : curved_triangle_check(Order, pNodes, rNormal).mValid))
        return false;
    // The very proof check_curved_jacobian makes.
    const BernsteinElement* e = cu_element(Order, Quad);
    if (e == nullptr)
        return true;
    static thread_local BernsteinScratch scratch;
    static thread_local std::vector<double> b;
    b.resize(e->mNumCoefficients);
    bernstein_coefficients(*e, pNodes, cu_own_normal(pNodes, Quad), b.data(), scratch);
    const JacobianBounds bounds = bernstein_bounds(*e, b.data());
    return bounds.mVerdict == JacobianVerdict::Valid && bounds.mLower > kCuZero * bounds.mLargest;
}

double curved_element_scaled_bound(int Order, const CurvedVec3* pNodes, const CurvedVec3& rNormal,
                                   bool Quad) {
    const auto least = [&](const CurvedVec3& rN) {
        return Quad ? curved_quad_scaled_bound(Order, pNodes, rN)
                    : curved_triangle_scaled_bound(Order, pNodes, rN);
    };
    return std::min(least(rNormal), least(cu_own_normal(pNodes, Quad)));
}

CurvedUntangleReport curved_untangle(
    int Order, const std::vector<CurvedUntangleElement>& rElems, double* pX,
    const std::vector<std::int64_t>& rFree, std::vector<std::array<double, 2>>& rUv,
    const std::function<CurvedVec3(const std::array<double, 2>&)>& rLift, int MaxSweeps) {
    return curved_untangle(
        Order, rElems, pX, rFree, rUv,
        [&](std::size_t, const std::array<double, 2>& rP) { return rLift(rP); }, nullptr,
        MaxSweeps);
}

CurvedUntangleReport curved_untangle(int Order, const std::vector<CurvedUntangleElement>& rElems,
                                     double* pX, const std::vector<std::int64_t>& rFree,
                                     std::vector<std::array<double, 2>>& rUv,
                                     const CurvedUntangleLift& rLift,
                                     const std::vector<std::array<double, 4>>* pBounds,
                                     int MaxSweeps) {
    // Only judged: with no sweep the pattern search changes nothing.
    const CurvedUntangleReport judged =
        cu_pattern(Order, rElems, pX, rFree, rUv, rLift, pBounds, 0);
    if (judged.mInvalidBefore == 0 || rFree.empty())
        return judged;
    std::vector<double> start;
    for (const std::int64_t id : rFree)
        start.insert(start.end(), pX + 3 * id, pX + 3 * id + 3);
    const std::vector<std::array<double, 2>> start_uv = rUv;
    const auto put = [&](const std::vector<double>& rFrom) {
        for (std::size_t i = 0; i < rFree.size(); ++i)
            std::copy_n(rFrom.data() + 3 * i, 3, pX + 3 * rFree[i]);
    };
    // The barrier, then the pattern search on what is left; the pattern search
    // alone when that still leaves something and does no worse.
    cu_barrier(Order, rElems, pX, rFree, rUv, rLift, pBounds);
    CurvedUntangleReport out = cu_pattern(Order, rElems, pX, rFree, rUv, rLift, pBounds, MaxSweeps);
    out.mInvalidBefore = judged.mInvalidBefore;
    if (out.mInvalidAfter == 0)
        return out;
    std::vector<double> kept;
    for (const std::int64_t id : rFree)
        kept.insert(kept.end(), pX + 3 * id, pX + 3 * id + 3);
    std::vector<std::array<double, 2>> kept_uv = rUv;
    put(start);
    rUv = start_uv;
    const CurvedUntangleReport alone =
        cu_pattern(Order, rElems, pX, rFree, rUv, rLift, pBounds, MaxSweeps);
    if (alone.mInvalidAfter < out.mInvalidAfter)
        return alone;
    put(kept);
    rUv = std::move(kept_uv);
    return out;
}

}  // namespace meshioplusplus::detail
