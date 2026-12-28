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
// mesh_cad_surface and triangulate_polygon_2d: see operations/mesh_cad.hpp
// for the contract and doc/mesh_cad.md for the algorithm. Anonymous-namespace
// helpers are prefixed `mcad_` (the amalgamation concatenates every
// translation unit into one).

// System includes
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "../detail/cdt2d.hpp"
#include "../detail/union_find.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/curved_triangle.hpp"
#include "../detail/curved_quad.hpp"
#include "../detail/curved_untangle.hpp"
#include "../detail/edge_sampler.hpp"
#include "../detail/flat_rows.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/json_value.hpp"
#include "../detail/mesh_cad_reparam.hpp"
#include "../detail/mesh_cad_size.hpp"
#include "../detail/quad_recombine.hpp"
#include "mesh_cad_testing.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mesh_cad_internal.hpp"

namespace meshioplusplus::detail::mcad_detail {

/// The least quality a recombined quad may have (6.8): corners within 63
/// degrees of a right angle (27 to 153 degrees) on a flat pair.

std::atomic<std::uint64_t> g_mcad_face_order_seed{0};

/// The order the faces' parallel loops visit them in: their index order,
/// or (the test hook) a permutation of it.
std::vector<std::size_t> mcad_face_order(std::size_t N) {
    std::vector<std::size_t> order(N);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::uint64_t x = g_mcad_face_order_seed.load();
    if (x == 0)
        return order;
    for (std::size_t i = N; i > 1; --i) {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        std::swap(order[i - 1], order[static_cast<std::size_t>(x % i)]);
    }
    return order;
}

[[noreturn]] void mcad_fail(const std::string& rWhat) {
    throw std::invalid_argument(std::string(kMcadPrefix) + rWhat);
}

/// An exception's text without the operation's prefix.
std::string mcad_why(const std::exception& rE) {
    std::string s = rE.what();
    const std::string p = kMcadPrefix;
    if (s.starts_with(p))
        s.erase(0, p.size());
    return s;
}

double mcad_segment_distance(const Vec3& rP, const Vec3& rA, const Vec3& rB) {
    const Vec3 d{rB[0] - rA[0], rB[1] - rA[1], rB[2] - rA[2]};
    const double len2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    double t = 0.0;
    if (len2 > 0.0)
        t = std::clamp(
            ((rP[0] - rA[0]) * d[0] + (rP[1] - rA[1]) * d[1] + (rP[2] - rA[2]) * d[2]) / len2, 0.0,
            1.0);
    return detail::vec3_norm(
        detail::vec3_sub(rP, {rA[0] + t * d[0], rA[1] + t * d[1], rA[2] + t * d[2]}));
}

/// A straight trim in the parameters, for the boundary of an untrimmed face.
BrepCurve mcad_line(double U0, double V0, double U1, double V1) {
    BrepCurve c;
    c.mDegree = 1;
    c.mKnots = {0.0, 0.0, 1.0, 1.0};
    c.mControlPoints = NDArray(DType::Float64, {2, 3});
    double* p = c.mControlPoints.As<double>();
    p[0] = U0;
    p[1] = V0;
    p[2] = 0.0;
    p[3] = U1;
    p[4] = V1;
    p[5] = 0.0;
    c.mWeights = NDArray(DType::Float64, {2});
    c.mWeights.As<double>()[0] = 1.0;
    c.mWeights.As<double>()[1] = 1.0;
    return c;
}

/// The order to walk a loop's trims in: head to tail by their ends in the
/// face's parameters. The listed order is kept wherever it connects (to a
/// billionth of the loop's extent); elsewhere the next trim is the one whose
/// start is nearest the current end, so a loop listed out of order (a hole
/// whose trims run backwards but are listed forwards) still closes. A trim
/// that cannot be evaluated keeps the listed order; the trace fails later.
std::vector<std::size_t> mcad_chain(const BrepLoop& rLoop) {
    const std::size_t n = rLoop.mTrims.size();
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    if (n < 3)
        return order;
    std::vector<Vec2> start(n);
    std::vector<Vec2> end(n);
    double lo[2] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[2] = {-lo[0], -lo[1]};
    try {
        for (std::size_t k = 0; k < n; ++k) {
            const detail::BrepCurveEval c(rLoop.mTrims[k].mCurve);
            double a[3];
            double b[3];
            c.Eval(c.T0(), a, nullptr);
            c.Eval(c.T1(), b, nullptr);
            start[k] = {a[0], a[1]};
            end[k] = {b[0], b[1]};
            if (!rLoop.mTrims[k].mDirection)
                std::swap(start[k], end[k]);
            for (const Vec2* p : {&start[k], &end[k]})
                for (int d = 0; d < 2; ++d) {
                    lo[d] = std::min(lo[d], (*p)[static_cast<std::size_t>(d)]);
                    hi[d] = std::max(hi[d], (*p)[static_cast<std::size_t>(d)]);
                }
        }
    } catch (const std::exception&) {
        return order;
    }
    const double tol = 1e-9 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]);
    const auto gap = [&](std::size_t A, std::size_t B) {
        return std::hypot(end[A][0] - start[B][0], end[A][1] - start[B][1]);
    };
    std::vector<bool> used(n, false);
    order.clear();
    order.push_back(0);
    used[0] = true;
    for (std::size_t step = 1; step < n; ++step) {
        const std::size_t cur = order.back();
        std::size_t next = cur + 1 < n && !used[cur + 1] && gap(cur, cur + 1) <= tol ? cur + 1 : n;
        if (next == n) {
            double best = std::numeric_limits<double>::infinity();
            for (std::size_t k = 0; k < n; ++k)
                if (!used[k] && gap(cur, k) < best) {
                    best = gap(cur, k);
                    next = k;
                }
        }
        used[next] = true;
        order.push_back(next);
    }
    return order;
}

/// A uniform hash grid of 3-D points and segments, for the spacing test.

/// One trim of a face's loop: a use of an edge.

/// A boundary piece corner lopping asks to split (6.2.3) where its distance
/// from the lopped corner at one end (1 the piece's start, 2 its end) is the
/// corner's ball radius.

/// What refinement and smoothing ask of every face.

/// The angles of a triangle on the surface, in degrees.
std::array<double, 3> mcad_angles(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
    return detail::GeometryUtils::TriangleAnglesDeg(rA, rB, rC);
}

double mcad_min_angle(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
    const auto a = mcad_angles(rA, rB, rC);
    return std::min({a[0], a[1], a[2]});
}

/// Circumradius over shortest edge of a triangle on the surface: the
/// product of its two longer edges over twice its area's double.
double mcad_ratio(const Vec3& rA, const Vec3& rB, const Vec3& rC) {
    const double la = detail::vec3_norm(detail::vec3_sub(rB, rC));
    const double lb = detail::vec3_norm(detail::vec3_sub(rC, rA));
    const double lc = detail::vec3_norm(detail::vec3_sub(rA, rB));
    const double twice_area = detail::GeometryUtils::TriangleTwiceArea(rA, rB, rC);
    if (!(twice_area > 0.0))
        return std::numeric_limits<double>::infinity();
    return la * lb * lc / (2.0 * twice_area * std::min({la, lb, lc}));
}

/// How far a trace turns between two parameters (radians): the angles
/// between its tangents at nine equal steps of the parameter, summed (Pav and
/// Walkington's total variation of a curve, 6.2.3).
double mcad_piece_turning(const detail::TrimTrace& rTrace, double T0, double T1) {
    double sum = 0.0;
    Vec3 last{};
    for (int j = 0; j <= 8; ++j) {
        const Vec3 v = rTrace.Velocity(T0 + (T1 - T0) * (j / 8.0));
        if (j > 0) {
            const Vec3 c = detail::vec3_cross(last, v);
            sum += std::atan2(std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]),
                              last[0] * v[0] + last[1] * v[1] + last[2] * v[2]);
        }
        last = v;
    }
    return sum;
}

/// The elements around each node of a curved mesh, by node id.
class McadAround {
public:
    /// `rEmit(rPut)` calls `rPut(id, element)` for each pair; it runs three times.
    template <class TEmit>
    explicit McadAround(const TEmit& rEmit) {
        std::int64_t most = std::numeric_limits<std::int64_t>::min();
        mLeast = std::numeric_limits<std::int64_t>::max();
        rEmit([&](std::int64_t Id, std::size_t) {
            mLeast = std::min(mLeast, Id);
            most = std::max(most, Id);
        });
        if (most < mLeast)
            return;
        mRows.Build(static_cast<std::size_t>(most - mLeast + 1), [&](const auto& rPut) {
            rEmit([&](std::int64_t Id, std::size_t E) {
                rPut(static_cast<std::size_t>(Id - mLeast), E);
            });
        });
    }
    /// Of a node some element has.
    auto operator[](std::int64_t Id) const { return mRows[static_cast<std::size_t>(Id - mLeast)]; }

private:
    std::int64_t mLeast = 0;
    detail::FlatRows<std::size_t> mRows;
};

/// Elements to judge, the lowest first, each at most once at a time: all of
/// `[0, N)` to begin with.
class McadWorklist {
public:
    explicit McadWorklist(std::size_t N) : mQueued(N, 1), mLeft(N) {}
    bool Empty() const { return mLeft == 0; }
    std::size_t Pop() {
        while (mQueued[mAt] == 0)
            ++mAt;
        mQueued[mAt] = 0;
        --mLeft;
        return mAt;
    }
    void Push(std::size_t E) {
        if (mQueued[E] != 0)
            return;
        mQueued[E] = 1;
        ++mLeft;
        mAt = std::min(mAt, E);
    }

private:
    std::vector<char> mQueued;
    std::size_t mLeft = 0;
    std::size_t mAt = 0;  ///< no element below it is queued
};

/// Curved elements whose Jacobian is not positive everywhere (6.6, 6.6.1)
/// made straight-sided: their edge nodes moved to the chord points of their
/// corners and the centre to the corners' centroid. The nodes are shared, so
/// the elements around a moved node are judged again, until none changes
/// (nodes only ever move to straight). `rElems` holds the node ids, `Order`
/// gives their count; returns the elements straightened (marked in
/// `pStraight`), and in `rStillInvalid` those invalid even straight.
std::int64_t mcad_straighten(int Order, const std::vector<std::array<std::int64_t, 10>>& rElems,
                             const std::vector<Vec3>& rNormal, double* pX,
                             std::int64_t& rStillInvalid, std::vector<char>* pStraight) {
    const int nn = detail::curved_triangle_num_nodes(Order);
    // Elements around each high-order node.
    const McadAround around([&](const auto& rPut) {
        for (std::size_t e = 0; e < rElems.size(); ++e)
            for (int i = 3; i < nn; ++i)
                rPut(rElems[e][static_cast<std::size_t>(i)], e);
    });
    std::vector<char> straight(rElems.size(), 0);
    McadWorklist work(rElems.size());
    std::int64_t count = 0;
    rStillInvalid = 0;
    std::array<detail::CurvedVec3, 10> nodes{};
    while (!work.Empty()) {
        const std::size_t e = work.Pop();
        const auto& r_el = rElems[e];
        for (int i = 0; i < nn; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                nodes[static_cast<std::size_t>(i)][k] =
                    pX[3 * static_cast<std::size_t>(r_el[static_cast<std::size_t>(i)]) + k];
        if (detail::curved_triangle_check(Order, nodes.data(), rNormal[e]).mValid)
            continue;
        if (straight[e] != 0) {
            ++rStillInvalid;
            continue;
        }
        straight[e] = 1;
        ++count;
        // Edge k from corner k to corner k + 1, its nodes from corner k.
        int slot = 3;
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& a = nodes[k];
            const auto& b = nodes[(k + 1) % 3];
            for (int j = 1; j < Order; ++j, ++slot) {
                const double f = double(j) / Order;
                const auto id = static_cast<std::size_t>(r_el[static_cast<std::size_t>(slot)]);
                for (std::size_t c = 0; c < 3; ++c)
                    pX[3 * id + c] = a[c] + f * (b[c] - a[c]);
            }
        }
        if (Order == 3) {
            const auto id = static_cast<std::size_t>(r_el[9]);
            for (std::size_t c = 0; c < 3; ++c)
                pX[3 * id + c] = (nodes[0][c] + nodes[1][c] + nodes[2][c]) / 3.0;
        }
        for (int i = 3; i < nn; ++i)
            for (const std::size_t o : around[r_el[static_cast<std::size_t>(i)]])
                if (o != e)
                    work.Push(o);
    }
    if (pStraight != nullptr)
        *pStraight = std::move(straight);
    return count;
}

/// `mcad_straighten` for curved quads beside curved triangles (6.8.3): an
/// element whose Jacobian is not positive everywhere is made straight-sided,
/// a triangle as there, a quad's edge nodes moved to its chords' points at
/// their fractions and its inside nodes to the bilinear map of its corners
/// (a `quad9`'s centre to their mean), and the elements sharing a moved node
/// are judged again. Returns the elements straightened, and in
/// `rStillInvalid` those invalid even straight.
std::int64_t mcad_straighten_mixed(int Order,
                                   const std::vector<detail::CurvedUntangleElement>& rEls,
                                   double* pX, std::int64_t& rStillInvalid,
                                   std::vector<char>* pStraight) {
    const auto corners = [&](std::size_t E) { return rEls[E].mQuad ? std::size_t{4} : 3; };
    const auto nn = [&](std::size_t E) {
        return rEls[E].mQuad ? detail::curved_quad_num_nodes(Order)
                             : static_cast<std::size_t>(detail::curved_triangle_num_nodes(Order));
    };
    const McadAround around([&](const auto& rPut) {
        for (std::size_t e = 0; e < rEls.size(); ++e)
            for (std::size_t i = corners(e); i < nn(e); ++i)
                rPut(rEls[e].mNodes[i], e);
    });
    std::vector<char> straight(rEls.size(), 0);
    McadWorklist work(rEls.size());
    std::int64_t count = 0;
    rStillInvalid = 0;
    std::array<detail::CurvedVec3, 16> nodes{};
    const auto set = [&](std::int64_t Id, const detail::CurvedVec3& rX) {
        for (std::size_t c = 0; c < 3; ++c)
            pX[3 * static_cast<std::size_t>(Id) + c] = rX[c];
    };
    while (!work.Empty()) {
        const std::size_t e = work.Pop();
        const auto& r_el = rEls[e];
        for (std::size_t i = 0; i < nn(e); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                nodes[i][k] = pX[3 * static_cast<std::size_t>(r_el.mNodes[i]) + k];
        const bool valid =
            r_el.mQuad ? detail::curved_quad_check(Order, nodes.data(), r_el.mNormal).mValid
                       : detail::curved_triangle_check(Order, nodes.data(), r_el.mNormal).mValid;
        if (valid)
            continue;
        if (straight[e] != 0) {
            ++rStillInvalid;
            continue;
        }
        straight[e] = 1;
        ++count;
        const std::size_t nc = corners(e);
        // Edge k from corner k to corner k + 1, its nodes from corner k.
        std::size_t slot = nc;
        for (std::size_t k = 0; k < nc; ++k) {
            const auto& a = nodes[k];
            const auto& b = nodes[(k + 1) % nc];
            for (int j = 1; j < Order; ++j, ++slot) {
                const double f = double(j) / Order;
                set(r_el.mNodes[slot],
                    {a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2])});
            }
        }
        if (!r_el.mQuad && Order == 3) {
            detail::CurvedVec3 c{};
            for (std::size_t k = 0; k < 3; ++k)
                c[k] = (nodes[0][k] + nodes[1][k] + nodes[2][k]) / 3.0;
            set(r_el.mNodes[9], c);
        } else if (r_el.mQuad && Order == 2) {
            detail::CurvedVec3 c{};
            for (std::size_t k = 0; k < 3; ++k)
                c[k] = 0.25 * (nodes[0][k] + nodes[1][k] + nodes[2][k] + nodes[3][k]);
            set(r_el.mNodes[8], c);
        } else if (r_el.mQuad) {
            for (std::size_t i = 12; i < 16; ++i) {
                const auto p = detail::curved_quad_node_position(Order, i);
                const double u = p[0], v = p[1];
                detail::CurvedVec3 c{};
                for (std::size_t k = 0; k < 3; ++k)
                    c[k] = (1.0 - u) * (1.0 - v) * nodes[0][k] + u * (1.0 - v) * nodes[1][k] +
                           u * v * nodes[2][k] + (1.0 - u) * v * nodes[3][k];
                set(r_el.mNodes[i], c);
            }
        }
        for (std::size_t i = nc; i < nn(e); ++i)
            for (const std::size_t o : around[r_el.mNodes[i]])
                if (o != e)
                    work.Push(o);
    }
    if (pStraight != nullptr)
        *pStraight = std::move(straight);
    return count;
}

/// Untangling along the edges (6.6.3), after each face has moved its own
/// nodes: a fold the model's edges set (two curves meeting nearly tangent)
/// needs the nodes on the edge to slide along it. Edge by edge, in index
/// order, the nodes of an edge in an element still invalid move along the
/// master's trace (each in its own share of its piece, `rPieceFrac`), with
/// the faces' own nodes of those elements, against every element around
/// them on either face. The nodes are shared by id, so the elements of both
/// faces and the edge's line cells move together.
void mcad_untangle_edges(int Order, const std::vector<std::array<std::int64_t, 10>>& rElems,
                         const std::vector<Vec3>& rNormal, double* pX,
                         std::vector<McadFace>& rFaces, const std::vector<std::int64_t>& rHighBase,
                         const std::vector<McadEdge>& rEdges,
                         const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                         std::size_t NpLinear, const std::vector<std::size_t>& rPieceEdge,
                         const std::vector<std::array<double, 3>>& rPieceFrac) {
    const int nn = detail::curved_triangle_num_nodes(Order);
    const auto invalid = [&](std::size_t E) {
        std::array<detail::CurvedVec3, 10> x{};
        for (int i = 0; i < nn; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                x[static_cast<std::size_t>(i)][k] =
                    pX[3 * static_cast<std::size_t>(rElems[E][static_cast<std::size_t>(i)]) + k];
        return !detail::curved_triangle_check(Order, x.data(), rNormal[E]).mValid;
    };
    const McadAround around([&](const auto& rPut) {
        for (std::size_t e = 0; e < rElems.size(); ++e)
            for (int i = 3; i < nn; ++i)
                rPut(rElems[e][static_cast<std::size_t>(i)], e);
    });
    // The edges beside an element still invalid, ascending.
    std::vector<std::vector<std::size_t>> bad_of(rEdges.size());
    const auto piece_end = static_cast<std::int64_t>(NpLinear + rPieceEdge.size());
    const auto is_piece = [&](std::int64_t Id) {
        return Id >= static_cast<std::int64_t>(NpLinear) && Id < piece_end;
    };
    for (std::size_t e = 0; e < rElems.size(); ++e) {
        if (!invalid(e))
            continue;
        for (int i = 3; i < nn; ++i) {
            const std::int64_t id = rElems[e][static_cast<std::size_t>(i)];
            if (is_piece(id)) {
                auto& r_b = bad_of[rPieceEdge[static_cast<std::size_t>(id) - NpLinear]];
                if (r_b.empty() || r_b.back() != e)
                    r_b.push_back(e);
            }
        }
    }
    // A face's own node: its face, from the ascending bases.
    const auto face_of = [&](std::int64_t Id) {
        const auto it = std::upper_bound(rHighBase.begin(), rHighBase.end(), Id);
        // Faces with no nodes share the next one's base: the last face with
        // a base at or below the id holds it.
        return static_cast<std::size_t>(it - rHighBase.begin()) - 1;
    };
    constexpr double inf_val = std::numeric_limits<double>::infinity();
    for (std::size_t g = 0; g < rEdges.size(); ++g) {
        if (bad_of[g].empty())
            continue;
        std::vector<std::int64_t> free;
        std::set<std::int64_t> seen;
        for (const std::size_t e : bad_of[g]) {
            if (!invalid(e))
                continue;
            for (int i = 3; i < nn; ++i) {
                const std::int64_t id = rElems[e][static_cast<std::size_t>(i)];
                const bool own = id >= piece_end;
                const bool here =
                    is_piece(id) && rPieceEdge[static_cast<std::size_t>(id) - NpLinear] == g;
                if ((own || here) && seen.insert(id).second)
                    free.push_back(id);
            }
        }
        if (free.empty())
            continue;
        std::vector<std::array<double, 2>> uv(free.size());
        std::vector<std::array<double, 4>> box(free.size(), {-inf_val, inf_val, -inf_val, inf_val});
        std::vector<std::size_t> owner(free.size(), 0);
        bool usable = true;
        for (std::size_t i = 0; i < free.size(); ++i) {
            if (is_piece(free[i])) {
                const auto& r_f = rPieceFrac[static_cast<std::size_t>(free[i]) - NpLinear];
                uv[i] = {r_f[0], 0.0};
                box[i] = {r_f[1], r_f[2], 0.0, 0.0};
                continue;
            }
            const std::size_t f = face_of(free[i]);
            const auto k = static_cast<std::size_t>(free[i] - rHighBase[f]);
            if (k >= rFaces[f].mHighOrderUv.size()) {
                usable = false;
                break;
            }
            owner[i] = f;
            uv[i] = rFaces[f].mHighOrderUv[k];
        }
        if (!usable)
            continue;
        std::set<std::size_t> star;
        for (const std::int64_t id : free)
            for (const std::size_t e : around[id])
                star.insert(e);
        std::vector<detail::CurvedUntangleElement> els;
        els.reserve(star.size());
        for (const std::size_t e : star)
            els.push_back(detail::curved_untangle_triangle(rElems[e], rNormal[e]));
        const McadEdge& r_e = rEdges[g];
        const detail::TrimTrace& r_t = *rTraces[r_e.mMaster];
        const double length = r_e.mSamples.mLength;
        detail::curved_untangle(
            Order, els, pX, free, uv,
            [&](std::size_t F, const std::array<double, 2>& rP) {
                Vec3 x{};
                if (is_piece(free[F]))
                    return r_t.Point(r_t.ParamAtLength(rP[0] * length));
                rFaces[owner[F]].pSurface->Eval(rP[0], rP[1], x.data(), nullptr, nullptr);
                return x;
            },
            &box);
        for (std::size_t i = 0; i < free.size(); ++i)
            if (!is_piece(free[i]))
                rFaces[owner[i]]
                    .mHighOrderUv[static_cast<std::size_t>(free[i] - rHighBase[owner[i]])] = uv[i];
    }
}

void mcad_check_options(const MeshCadSurfaceOptions& rO) {
    if (!(std::isfinite(rO.mTargetSize) && rO.mTargetSize > 0.0))
        mcad_fail("target_size must be positive and finite");
    if (!(std::isfinite(rO.mMaxChordalDeviation) && rO.mMaxChordalDeviation >= 0.0))
        mcad_fail("max_chordal_deviation must be finite and not negative");
    if (rO.mMinPointsPerEdge < 0)
        mcad_fail("min_points_per_edge must not be negative");
    if (!(std::isfinite(rO.mGeometricTolerance) && rO.mGeometricTolerance >= 0.0))
        mcad_fail("tolerance must be finite and not negative");
    if (rO.mMaxPoints < 1)
        mcad_fail("max_points must be positive");
    if (!(std::isfinite(rO.mMinAngleDeg) && rO.mMinAngleDeg >= 0.0 && rO.mMinAngleDeg < 60.0))
        mcad_fail("min_angle must lie in [0, 60) degrees");
    if (rO.mSmoothIterations < 0)
        mcad_fail("smooth_iterations must not be negative");
    if (rO.mSmoothMethod != MeshCadSmoothing::Laplacian &&
        rO.mSmoothMethod != MeshCadSmoothing::Odt)
        mcad_fail("smooth_method must be laplacian or odt");
    // In the layout, not yet implemented: refused rather than ignored.
    const auto not_yet = [](const char* pOption, const char* pItem) {
        mcad_fail(std::string(pOption) + " is not implemented yet (roadmap " + pItem +
                  "); leave it at its default");
    };
    if (rO.mInsertion != MeshCadInsertion::Circumcentre)
        not_yet("insertion=\"offcentre\"", "6.2.9");
    if (!(std::isfinite(rO.mGrading) && (rO.mGrading == 0.0 || rO.mGrading > 1.0)))
        mcad_fail("grading must be 0 (the default, 1.5) or greater than 1");
    if (!(std::isfinite(rO.mCurvatureDeviation) && rO.mCurvatureDeviation >= 0.0))
        mcad_fail("curvature_deviation must be finite and not negative");
    if (!(std::isfinite(rO.mCellsAcrossGaps) && rO.mCellsAcrossGaps >= 0.0))
        mcad_fail("cells_across_gaps must be finite and not negative");
    if (rO.mMetric != MeshCadMetric::Mean && rO.mMetric != MeshCadMetric::Varying)
        mcad_fail(R"(metric must be "mean" or "varying")");
    if (rO.mPoleRings < 0 || rO.mPoleRings > 8)
        mcad_fail("pole_rings must lie in [0, 8]");
    if (!(std::isfinite(rO.mReparamConditionNumber) &&
          (rO.mReparamConditionNumber == 0.0 || rO.mReparamConditionNumber > 1.0)))
        mcad_fail("reparam_condition_number must be 0 (off) or greater than 1");
    if (rO.mOrder < 1 || rO.mOrder > 3)
        mcad_fail("order must be 1, 2 or 3");
}

/// One loop sample of a face: its mesh point, its parameters, and the use
/// and sample index it comes from.

/// A face's loops as closed polylines in its parameters, and the plane they
/// are triangulated in: x = L (u, v), L the Cholesky factor of the mean first
/// fundamental form over the loops' box, so a triangulation Delaunay in x is
/// Delaunay in (an average of) the surface's own metric. In raw parameters,
/// whose scales can differ by orders of magnitude, a Delaunay triangulation
/// links points far apart on the surface.

/// Whether the surface's metric at a point, (S_u, S_v) there, departs more
/// than twofold from the face's plane: the condition number of J L^-1 above
/// 2, where one affine map cannot follow the surface (a varying metric,
/// roadmap 6.4.1, is what can).
bool mcad_stretched(const Vec3& rSu, const Vec3& rSv, const McadPlane& rPl) {
    Vec3 c1{};
    Vec3 c2{};
    for (std::size_t i = 0; i < 3; ++i) {
        c1[i] = rSu[i] / rPl.mL11;
        c2[i] = rSv[i] / rPl.mL22 - rSu[i] * rPl.mL12 / (rPl.mL11 * rPl.mL22);
    }
    const double a = c1[0] * c1[0] + c1[1] * c1[1] + c1[2] * c1[2];
    const double b = c1[0] * c2[0] + c1[1] * c2[1] + c1[2] * c2[2];
    const double d = c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2];
    const double root = std::sqrt((a - d) * (a - d) + 4.0 * b * b);
    const double lmax = 0.5 * (a + d + root);
    const double lmin = 0.5 * (a + d - root);
    return !(lmin > 0.0 && lmax <= 4.0 * lmin);
}

/// Build a face's plane from its uses' current samples (`mParams`, `mIds`).
McadPlane mcad_face_plane(const McadFace& rF, const std::vector<McadUse>& rUses,
                          const std::vector<std::optional<detail::TrimTrace>>& rTraces) {
    McadPlane pl;
    double lo[2] = {std::numeric_limits<double>::infinity(),
                    std::numeric_limits<double>::infinity()};
    double hi[2] = {-lo[0], -lo[1]};
    for (std::size_t l = 0; l < rF.mLoops.size(); ++l) {
        const auto& r_loop = rF.mLoops[l];
        std::vector<McadEntry> poly;
        std::size_t samples = 0;
        for (const std::size_t u : r_loop)
            samples += rUses[u].mIds.size();
        poly.reserve(samples);
        for (std::size_t i = 0; i < r_loop.size(); ++i) {
            const std::size_t u = r_loop[i];
            const McadUse& r_u = rUses[u];
            const detail::TrimTrace& r_t = *rTraces[u];
            const bool back = !rF.mLoopReversed.empty() && rF.mLoopReversed[l][i] != 0;
            for (std::size_t s = 0; s + 1 < r_u.mIds.size(); ++s) {
                const std::size_t j = back ? r_u.mIds.size() - 1 - s : s;
                const std::int64_t id = r_u.mIds[j];
                if (rF.pSuppressed && id >= 0 &&
                    static_cast<std::size_t>(id) < rF.pSuppressed->size() &&
                    (*rF.pSuppressed)[static_cast<std::size_t>(id)])
                    continue;
                const Vec2 uv = r_t.Uv(r_u.mParams[j]);
                poly.push_back({id, uv, u, j, back});
                for (int k = 0; k < 2; ++k) {
                    lo[k] = std::min(lo[k], uv[static_cast<std::size_t>(k)]);
                    hi[k] = std::max(hi[k], uv[static_cast<std::size_t>(k)]);
                }
            }
        }
        if (!poly.empty()) {
            pl.mTotal += poly.size();
            pl.mLoops.push_back(std::move(poly));
        }
    }
    if (pl.mTotal < 3)
        return pl;

    const detail::BrepSurfaceEval& r_s = *rF.pSurface;
    constexpr int num_samples = 9;
    double me = 0.0;
    double mf = 0.0;
    double mg = 0.0;
    pl.mJac.reserve(std::size_t{num_samples} * num_samples);
    pl.mJacAt.reserve(std::size_t{num_samples} * num_samples);
    for (int j = 0; j < num_samples; ++j)
        for (int i = 0; i < num_samples; ++i) {
            const double u = lo[0] + (hi[0] - lo[0]) * double(i) / double(num_samples - 1);
            const double v = lo[1] + (hi[1] - lo[1]) * double(j) / double(num_samples - 1);
            double x[3];
            Vec3 su{};
            Vec3 sv{};
            r_s.Eval(u, v, x, su.data(), sv.data());
            pl.mJac.push_back({su, sv});
            pl.mJacAt.push_back({x[0], x[1], x[2]});
            me += su[0] * su[0] + su[1] * su[1] + su[2] * su[2];
            mf += su[0] * sv[0] + su[1] * sv[1] + su[2] * sv[2];
            mg += sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2];
        }
    const double ns = double(pl.mJac.size());
    me /= ns;
    mf /= ns;
    mg /= ns;
    if (me > 0.0 && mg > 0.0 && me - mf * mf / mg > 1e-12 * me) {
        pl.mL11 = std::sqrt(me);
        pl.mL12 = mf / pl.mL11;
        pl.mL22 = std::sqrt(mg - pl.mL12 * pl.mL12);
    }
    pl.mXs.reserve(pl.mTotal);
    pl.mXlo[0] = pl.mXlo[1] = std::numeric_limits<double>::infinity();
    pl.mXhi[0] = pl.mXhi[1] = -std::numeric_limits<double>::infinity();
    for (const auto& r_poly : pl.mLoops)
        for (const McadEntry& r_e : r_poly) {
            pl.mXs.push_back(pl.ToX(r_e.mUv));
            pl.mInRange = pl.mInRange && detail::cdt2d_in_range(pl.mXs.back()[0]) &&
                          detail::cdt2d_in_range(pl.mXs.back()[1]);
            for (int k = 0; k < 2; ++k) {
                pl.mXlo[k] = std::min(pl.mXlo[k], pl.mXs.back()[static_cast<std::size_t>(k)]);
                pl.mXhi[k] = std::max(pl.mXhi[k], pl.mXs.back()[static_cast<std::size_t>(k)]);
            }
        }
    if (!pl.mInRange) {
        // Real CAD writes parameters a hair off zero (7e-44 where 0 was
        // meant), under the 2^-128 the predicates hold for (roadmap 6.5.7):
        // a coordinate 1e-30 of the plane's size from zero is zero. Only a
        // face that would fail otherwise takes this, so every other face is
        // triangulated on the coordinates it always was.
        double size = 0.0;
        for (const Vec2& r_x : pl.mXs)
            size = std::max({size, std::fabs(r_x[0]), std::fabs(r_x[1])});
        const double flush = 1e-30 * size;
        pl.mInRange = true;
        for (Vec2& r_x : pl.mXs)
            for (double& r_c : r_x) {
                if (std::fabs(r_c) < flush)
                    r_c = 0.0;
                pl.mInRange = pl.mInRange && detail::cdt2d_in_range(r_c);
            }
        for (int k = 0; k < 2; ++k) {
            pl.mXlo[k] = std::min(pl.mXlo[k], 0.0);
            pl.mXhi[k] = std::max(pl.mXhi[k], 0.0);
        }
    }
    return pl;
}

/// A face's plane in the flattening of its coarse mesh (6.4.4): the loops
/// keep their parameters (the trim-range check reads them), and their samples
/// are their coarse vertices' disc points mapped by the disc's own plane.
/// False when a sample is not in the coarse mesh.
bool mcad_disc_plane(McadPlane& rPl, const detail::McadDisc& rDisc) {
    const detail::McadCoarseMesh& r_c = *rDisc.pCoarse;
    rPl.pDisc = &rDisc;
    rPl.mL11 = rDisc.mL11;
    rPl.mL12 = rDisc.mL12;
    rPl.mL22 = rDisc.mL22;
    rPl.mJac = rDisc.mJac;
    rPl.mJacAt = rDisc.mJacAt;
    rPl.mXs.clear();
    rPl.mXlo[0] = rPl.mXlo[1] = std::numeric_limits<double>::infinity();
    rPl.mXhi[0] = rPl.mXhi[1] = -std::numeric_limits<double>::infinity();
    rPl.mInRange = true;
    for (const auto& r_poly : rPl.mLoops)
        for (const McadEntry& r_e : r_poly) {
            const auto it = r_c.mOfSample.find({r_e.mUse, r_e.mK});
            if (it == r_c.mOfSample.end())
                return false;
            rPl.mXs.push_back(rPl.ToX(rDisc.mP[it->second]));
            rPl.mInRange = rPl.mInRange && detail::cdt2d_in_range(rPl.mXs.back()[0]) &&
                           detail::cdt2d_in_range(rPl.mXs.back()[1]);
            for (int k = 0; k < 2; ++k) {
                rPl.mXlo[k] = std::min(rPl.mXlo[k], rPl.mXs.back()[static_cast<std::size_t>(k)]);
                rPl.mXhi[k] = std::max(rPl.mXhi[k], rPl.mXs.back()[static_cast<std::size_t>(k)]);
            }
        }
    return true;
}

/// A host's (or a group's) and a sliver's coarse meshes glued along the
/// edges they share (6.5.2): the sliver's vertices at the shared samples
/// (`rShared`, mesh ids) become the host's, its triangles the next owner,
/// turned round when they run the same way as the host's along a shared edge
/// so the two are oriented alike. Empty `rWhy` on success.
detail::McadCoarseMesh mcad_glue(const detail::McadCoarseMesh& rHost,
                                 const detail::McadCoarseMesh& rSliver,
                                 const std::set<std::int64_t>& rShared, std::string& rWhy) {
    detail::McadCoarseMesh out = rHost;
    if (out.mReversed.empty())
        out.mReversed.push_back(0);
    const auto owner = static_cast<std::int32_t>(out.mReversed.size());
    std::map<std::int64_t, std::size_t> host_at;
    for (std::size_t v = 0; v < rHost.mId.size(); ++v)
        if (rShared.count(rHost.mId[v]) && !host_at.emplace(rHost.mId[v], v).second) {
            rWhy = "a shared point appears twice in the host's coarse mesh";
            return out;
        }
    std::vector<std::size_t> to(rSliver.mX.size());
    for (std::size_t v = 0; v < rSliver.mX.size(); ++v) {
        const auto it = host_at.find(rSliver.mId[v]);
        if (rShared.count(rSliver.mId[v]) && it != host_at.end()) {
            to[v] = it->second;
        } else {
            to[v] = out.mX.size();
            out.mX.push_back(rSliver.mX[v]);
            out.mId.push_back(rSliver.mId[v]);
        }
    }
    // The orientation along the shared edges: a directed edge both meshes
    // run the same way means the sliver's triangles turn the other way.
    std::set<std::pair<std::size_t, std::size_t>> host_dir;
    for (const auto& r_t : rHost.mTris)
        for (std::size_t k = 0; k < 3; ++k)
            host_dir.emplace(r_t[k], r_t[(k + 1) % 3]);
    std::size_t same = 0, opposite = 0;
    for (const auto& r_t : rSliver.mTris)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = to[r_t[k]], b = to[r_t[(k + 1) % 3]];
            if (host_dir.count({a, b}))
                ++same;
            if (host_dir.count({b, a}))
                ++opposite;
        }
    if (same + opposite == 0) {
        rWhy = "the two coarse meshes share no edge";
        return out;
    }
    if (same > 0 && opposite > 0) {
        rWhy = "the two faces are not oriented alike along their shared edges";
        return out;
    }
    const bool turn = same > 0;
    for (std::size_t t = 0; t < rSliver.mTris.size(); ++t) {
        std::array<std::size_t, 3> tri{to[rSliver.mTris[t][0]], to[rSliver.mTris[t][1]],
                                       to[rSliver.mTris[t][2]]};
        auto uv = rSliver.mCornerUv[t];
        std::int8_t pole = rSliver.mPoleCorner[t];
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[0] == tri[2])
            continue;
        if (turn) {
            std::swap(tri[1], tri[2]);
            std::swap(uv[1], uv[2]);
            if (pole == 1 || pole == 2)
                pole = static_cast<std::int8_t>(3 - pole);
        }
        out.mTris.push_back(tri);
        out.mCornerUv.push_back(uv);
        out.mOwner.push_back(owner);
        out.mPoleCorner.push_back(pole);
    }
    out.mReversed.push_back(char(turn ? 1 : 0));
    for (const auto& [key, seg] : rSliver.mPoleSegment)
        out.mPoleSegment[{owner, to[key.second]}] = seg;
    for (const auto& [key, v] : rSliver.mOfSample)
        out.mOfSample[key] = to[v];
    if (!rSliver.mWhy.empty())
        rWhy = rSliver.mWhy;
    return out;
}

/// What the crossing search asks of one face.

/**
 * @brief Find where a face's sampled loops and embedded edges meet in its
 * plane, so they can be split before the triangulation refuses them.
 *
 * Each segment of a crossing pair of loops asks for its edge's master piece
 * to be halved. When a piece involved is already within the tolerance, the
 * curves themselves meet there and the face is stuck (it stays
 * self_intersecting). A pair with an embedded edge is not split: that edge
 * (the later of two embedded edges) is dropped, since refining the loops
 * around a curve that really crosses them or another embedded curve (two
 * stiffeners crossing, a curve leaving its face) would only crowd points on
 * boundaries the neighbouring faces share. A face whose loop uses failed is
 * skipped, as is an embedded use that failed. Two samples are one vertex
 * when they are one mesh point at the same place, as the triangulation
 * would merge them.
 */
McadCrossings mcad_face_crossings(const McadFace& rF, const std::vector<McadUse>& rUses,
                                  const std::vector<std::optional<detail::TrimTrace>>& rTraces,
                                  const std::vector<McadEdge>& rEdges, double Tol) {
    McadCrossings out;
    for (const auto& r_loop : rF.mLoops)
        for (const std::size_t u : r_loop)
            if (rUses[u].mFail != MeshCadFaceStatus::Ok)
                return out;
    const McadPlane pl = mcad_face_plane(rF, rUses, rTraces);
    if (pl.mTotal < 3 || !pl.mInRange)
        return out;  // the triangulation refuses the face
    std::vector<Vec2> pts;
    std::vector<std::array<std::int64_t, 2>> segs;
    std::vector<std::array<std::size_t, 2>> origin;  // (use, sample) a segment starts at
    pts.reserve(pl.mXs.size());
    segs.reserve(pl.mXs.size());
    origin.reserve(pl.mXs.size());
    detail::ScopedArena arena;
    detail::ArenaMap<std::pair<std::int64_t, Vec2>, std::int64_t> vertex(arena);
    const auto vertex_of = [&](std::int64_t Id, const Vec2& rX) {
        const auto [it, fresh] =
            vertex.emplace(std::make_pair(Id, rX), static_cast<std::int64_t>(pts.size()));
        if (fresh)
            pts.push_back(rX);
        return it->second;
    };
    std::size_t at = 0;
    for (const auto& r_poly : pl.mLoops) {
        std::vector<std::int64_t> idx(r_poly.size());
        for (std::size_t i = 0; i < r_poly.size(); ++i)
            idx[i] = vertex_of(r_poly[i].mId, pl.mXs[at + i]);
        for (std::size_t i = 0; i < r_poly.size(); ++i) {
            const std::int64_t a = idx[i];
            const std::int64_t b = idx[(i + 1) % r_poly.size()];
            if (a == b)
                continue;
            segs.push_back({a, b});
            origin.push_back({r_poly[i].mUse, r_poly[i].mK});
        }
        at += r_poly.size();
    }
    for (const std::size_t u : rF.mEmbedded) {
        const McadUse& r_u = rUses[u];
        if (!rTraces[u] || r_u.mFail != MeshCadFaceStatus::Ok || r_u.mIds.empty())
            continue;
        std::int64_t prev = -1;
        for (std::size_t j = 0; j < r_u.mIds.size(); ++j) {
            const Vec2 x = pl.ToX(rTraces[u]->Uv(r_u.mParams[j]));
            if (!detail::cdt2d_in_range(x[0]) || !detail::cdt2d_in_range(x[1]))
                break;  // left out when the face is meshed
            const std::int64_t v = vertex_of(r_u.mIds[j], x);
            if (j > 0 && v != prev) {
                segs.push_back({prev, v});
                origin.push_back({u, j - 1});
            }
            prev = v;
        }
    }
    for (const auto& r_c : detail::cdt2d_find_crossings(pts, segs)) {
        std::array<std::size_t, 2> ask[2];
        bool tiny[2];
        bool embedded[2];
        std::size_t use[2];
        for (int i = 0; i < 2; ++i) {
            const auto& r_o = origin[static_cast<std::size_t>(r_c[static_cast<std::size_t>(i)])];
            const McadUse& r_u = rUses[r_o[0]];
            const auto edge = static_cast<std::size_t>(r_u.mEdge);
            const std::size_t n = r_u.mParams.size();
            const std::size_t piece = r_u.mSame ? r_o[1] : n - 2 - r_o[1];
            const auto& r_pts = rEdges[edge].mSamples.mPoints;
            ask[i] = {edge, piece};
            tiny[i] = !(detail::vec3_norm(detail::vec3_sub(r_pts[piece], r_pts[piece + 1])) > Tol);
            embedded[i] = r_u.mEmbedded;
            use[i] = r_o[0];
        }
        if (embedded[0] || embedded[1]) {
            out.mDrop.push_back(embedded[1] && (!embedded[0] || use[1] > use[0]) ? use[1] : use[0]);
            continue;
        }
        if (tiny[0] || tiny[1]) {
            out.mStuck = true;
            continue;
        }
        out.mAsks.push_back(ask[0]);
        out.mAsks.push_back(ask[1]);
    }
    if (out.mStuck || !out.mDrop.empty())
        out.mAsks.clear();
    return out;
}

/// Mesh one face in its parameters (see the file comment of mesh_cad.hpp).
/// With `pSnapshot`, stop at the unrefined lattice and record it there as
/// the face's coarse mesh (6.4.4); with `pDisc`, mesh in the flattening of
/// that coarse mesh instead of the parameters.

}  // namespace meshioplusplus::detail::mcad_detail
