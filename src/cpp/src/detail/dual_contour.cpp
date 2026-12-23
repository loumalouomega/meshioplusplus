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
// Dual contouring over a complex of polyhedra; see the header.

// System includes
#include <algorithm>
#include <cmath>
#include <numeric>

// Project includes (private, not installed)
#include "dual_contour.hpp"
#include "math_utils.hpp"
#include "quadric_minimiser.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

using DualKey = std::array<std::int64_t, 2>;

DualKey dc_key(std::int64_t A, std::int64_t B) {
    return A < B ? DualKey{A, B} : DualKey{B, A};
}

/// One arc seen from one of the two cells of its face: from the crossing that
/// the cell's ring walks up to the crossing it walks down.
struct DualHalf {
    std::int64_t mCell;
    std::int64_t mFrom;
    std::int64_t mTo;
    /// Twice the arc, plus one on the neighbour's side.
    std::int64_t mId;
};

/// Whether the positive corners of a quadrilateral that alternates in sign are
/// joined across it: the sign of the bilinear field at its saddle (Nielson and
/// Hamann, "The asymptotic decider", IEEE Visualization 1991).
bool dc_positive_joined(double A, double B, double C, double D) {
    // A and C have one sign, B and D the other, so the denominator is not zero.
    return (A * C - B * D) / ((A + C) - (B + D)) >= 0.0;
}

}  // namespace

DualContour dual_contour(const GlobalFaces& rCells, const std::vector<double>& rValues) {
    DualContour out;
    const auto up = [&](std::int64_t V) { return rValues[static_cast<std::size_t>(V)] >= 0.0; };

    // The faces the surface passes through, and the edges it crosses.
    const std::size_t nf = rCells.NumFaces();
    std::vector<std::uint8_t> cut(nf, 0);
    parallel_for(nf, [&](std::size_t f) {
        const std::int64_t* v = rCells.Face(f);
        const std::size_t n = rCells.FaceSize(f);
        for (std::size_t k = 1; k < n; ++k)
            if (up(v[k]) != up(v[0]))
                cut[f] = 1;
    });
    std::vector<std::size_t> faces;
    for (std::size_t f = 0; f < nf; ++f)
        if (cut[f] != 0)
            faces.push_back(f);
    std::vector<DualKey>& cross = out.mCrossings;
    for (const std::size_t f : faces) {
        const std::int64_t* v = rCells.Face(f);
        const std::size_t n = rCells.FaceSize(f);
        for (std::size_t k = 0; k < n; ++k)
            if (up(v[k]) != up(v[(k + 1) % n]))
                cross.push_back(dc_key(v[k], v[(k + 1) % n]));
    }
    std::sort(cross.begin(), cross.end());
    cross.erase(std::unique(cross.begin(), cross.end()), cross.end());
    const auto id = [&](std::int64_t A, std::int64_t B) {
        return static_cast<std::int64_t>(
            std::lower_bound(cross.begin(), cross.end(), dc_key(A, B)) - cross.begin());
    };

    // The arcs of every face, once per cell beside it.
    std::vector<DualHalf> half;
    std::int64_t arcs = 0;
    std::vector<std::uint8_t> open(cross.size(), 0);
    std::vector<std::int64_t> ring;
    for (const std::size_t f : faces) {
        const std::int64_t* v = rCells.Face(f);
        const std::size_t n = rCells.FaceSize(f);
        // Crossings in ring order, from one that is walked up: they alternate.
        std::size_t first = 0;
        while (up(v[first]) || !up(v[(first + 1) % n]))
            ++first;
        ring.clear();
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t k = (first + i) % n;
            if (up(v[k]) != up(v[(k + 1) % n]))
                ring.push_back(id(v[k], v[(k + 1) % n]));
        }
        // An arc cuts off a run of positive corners (up to the next crossing)
        // or, where these are joined across the face, a run of negative ones
        // (up to the crossing before).
        const std::size_t pairs = ring.size() / 2;
        bool joined = false;
        if (pairs == 2 && n == 4) {
            const auto at = [&](std::size_t K) { return rValues[static_cast<std::size_t>(v[K])]; };
            joined = dc_positive_joined(at(0), at(1), at(2), at(3));
        }
        const std::int64_t owner = rCells.mOwner[f], other = rCells.mNeighbour[f];
        for (std::size_t p = 0; p < pairs; ++p) {
            const std::int64_t a = ring[2 * p];
            const std::int64_t b =
                joined ? ring[(2 * p + ring.size() - 1) % ring.size()] : ring[2 * p + 1];
            half.push_back({owner, b, a, 2 * arcs});
            if (other >= 0)
                half.push_back({other, a, b, 2 * arcs + 1});
            else
                open[static_cast<std::size_t>(a)] = open[static_cast<std::size_t>(b)] = 1;
            ++arcs;
        }
    }
    std::sort(half.begin(), half.end(), [](const DualHalf& rA, const DualHalf& rB) {
        return rA.mCell != rB.mCell ? rA.mCell < rB.mCell : rA.mFrom < rB.mFrom;
    });

    // The components: the cycles in each cell.
    const std::size_t nh = half.size();
    std::vector<std::size_t> before(nh), slot(2 * static_cast<std::size_t>(arcs), nh);
    std::vector<std::int64_t> vertex(nh, -1);
    for (std::size_t i = 0; i < nh; ++i)
        slot[static_cast<std::size_t>(half[i].mId)] = i;
    for (std::size_t lo = 0; lo < nh;) {
        std::size_t hi = lo;
        while (hi < nh && half[hi].mCell == half[lo].mCell)
            ++hi;
        const auto from = [&](std::int64_t Crossing) {
            return static_cast<std::size_t>(
                std::lower_bound(half.begin() + static_cast<std::ptrdiff_t>(lo),
                                 half.begin() + static_cast<std::ptrdiff_t>(hi), Crossing,
                                 [](const DualHalf& rH, std::int64_t C) { return rH.mFrom < C; }) -
                half.begin());
        };
        for (std::size_t i = lo; i < hi; ++i) {
            if (vertex[i] >= 0)
                continue;
            const auto me = static_cast<std::int64_t>(out.mVertexCell.size());
            std::size_t h = i;
            do {
                vertex[h] = me;
                out.mVertexCrossings.push_back(half[h].mFrom);
                const std::size_t next = from(half[h].mTo);
                before[next] = h;
                h = next;
            } while (h != i);
            out.mVertexCell.push_back(half[i].mCell);
            out.mVertexStart.push_back(static_cast<std::int64_t>(out.mVertexCrossings.size()));
        }
        lo = hi;
    }

    // Arcs that join the same two components get a vertex each.
    std::vector<std::int64_t> middle(static_cast<std::size_t>(arcs), -1);
    {
        std::vector<std::array<std::int64_t, 3>> joins;
        for (std::int64_t a = 0; a < arcs; ++a) {
            const std::size_t s = slot[static_cast<std::size_t>(2 * a)];
            const std::size_t t = slot[static_cast<std::size_t>(2 * a + 1)];
            if (t != nh) {
                const DualKey k = dc_key(vertex[s], vertex[t]);
                joins.push_back({k[0], k[1], a});
            }
        }
        std::sort(joins.begin(), joins.end());
        const auto same = [&](std::size_t I, std::size_t J) {
            return joins[I][0] == joins[J][0] && joins[I][1] == joins[J][1];
        };
        std::vector<std::int64_t> shared;
        for (std::size_t i = 0; i < joins.size(); ++i)
            if ((i > 0 && same(i, i - 1)) || (i + 1 < joins.size() && same(i, i + 1)))
                shared.push_back(joins[i][2]);
        std::sort(shared.begin(), shared.end());
        for (const std::int64_t a : shared) {
            const DualHalf& h = half[slot[static_cast<std::size_t>(2 * a)]];
            middle[static_cast<std::size_t>(a)] = static_cast<std::int64_t>(out.mVertexCell.size());
            out.mVertexCell.push_back(h.mCell);
            out.mVertexCrossings.push_back(h.mFrom);
            out.mVertexCrossings.push_back(h.mTo);
            out.mVertexStart.push_back(static_cast<std::int64_t>(out.mVertexCrossings.size()));
        }
        out.mNumArcVertices = static_cast<std::int64_t>(shared.size());
    }

    // The polygon of an edge: from cell to cell around it. In a cell the arc
    // that leaves the edge is `h`, the one that arrives is before it, and
    // across that one's face the neighbour's arc leaves the edge again.
    std::vector<std::size_t> order(nh);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        return half[A].mFrom != half[B].mFrom ? half[A].mFrom < half[B].mFrom : A < B;
    });
    std::vector<std::uint8_t> used(nh, 0);
    for (const std::size_t start : order) {
        if (used[start] != 0 || open[static_cast<std::size_t>(half[start].mFrom)] != 0)
            continue;
        std::size_t h = start;
        do {
            used[h] = 1;
            out.mPolygonVertices.push_back(vertex[h]);
            const std::int64_t arrives = half[before[h]].mId;
            if (middle[static_cast<std::size_t>(arrives / 2)] >= 0)
                out.mPolygonVertices.push_back(middle[static_cast<std::size_t>(arrives / 2)]);
            h = slot[static_cast<std::size_t>(arrives ^ 1)];
        } while (h != start);
        out.mPolygonStart.push_back(static_cast<std::int64_t>(out.mPolygonVertices.size()));
        out.mPolygonCrossing.push_back(half[start].mFrom);
    }
    out.mNumOpen = std::count(open.begin(), open.end(), std::uint8_t{1});
    return out;
}

std::vector<Vec3> dual_contour_at_crossings(const DualContour& rContour,
                                            const std::vector<double>& rValues,
                                            const std::vector<Vec3>& rNodal) {
    std::vector<Vec3> out(rContour.mCrossings.size());
    parallel_for(out.size(), [&](std::size_t i) {
        const auto a = static_cast<std::size_t>(rContour.mCrossings[i][0]);
        const auto b = static_cast<std::size_t>(rContour.mCrossings[i][1]);
        const double t = rValues[a] / (rValues[a] - rValues[b]);
        out[i] = vec3_add(rNodal[a], vec3_scale(vec3_sub(rNodal[b], rNodal[a]), t));
    });
    return out;
}

std::vector<Vec3> dual_contour_gradients(const DualContour& rContour, const GlobalFaces& rCells,
                                         const std::vector<Vec3>& rPoints,
                                         const std::vector<double>& rValues) {
    // The nodes at the ends of the crossings, and the edges that meet there.
    std::vector<std::int64_t> index(rPoints.size(), -1);
    std::vector<std::int64_t> nodes;
    for (const DualKey& c : rContour.mCrossings)
        for (const std::int64_t v : c)
            if (index[static_cast<std::size_t>(v)] < 0) {
                index[static_cast<std::size_t>(v)] = static_cast<std::int64_t>(nodes.size());
                nodes.push_back(v);
            }
    std::vector<DualKey> links;
    for (std::size_t f = 0; f < rCells.NumFaces(); ++f) {
        const std::int64_t* v = rCells.Face(f);
        const std::size_t n = rCells.FaceSize(f);
        for (std::size_t k = 0; k < n; ++k) {
            const std::int64_t a = v[k], b = v[(k + 1) % n];
            if (index[static_cast<std::size_t>(a)] >= 0)
                links.push_back({index[static_cast<std::size_t>(a)], b});
            if (index[static_cast<std::size_t>(b)] >= 0)
                links.push_back({index[static_cast<std::size_t>(b)], a});
        }
    }
    std::sort(links.begin(), links.end());
    links.erase(std::unique(links.begin(), links.end()), links.end());
    std::vector<Vec3> nodal(rPoints.size(), Vec3{0.0, 0.0, 0.0});
    parallel_for(nodes.size(), [&](std::size_t i) {
        const auto me = static_cast<std::size_t>(nodes[i]);
        std::array<double, 6> m{};
        Vec3 rhs{0.0, 0.0, 0.0};
        for (auto it = std::lower_bound(links.begin(), links.end(),
                                        DualKey{static_cast<std::int64_t>(i), -1});
             it != links.end() && (*it)[0] == static_cast<std::int64_t>(i); ++it) {
            const auto j = static_cast<std::size_t>((*it)[1]);
            const Vec3 d = vec3_sub(rPoints[j], rPoints[me]);
            const double l2 = vec3_norm_sq(d);
            if (!(l2 > 0.0))
                continue;
            const double w = 1.0 / l2, df = rValues[j] - rValues[me];
            m[0] += w * d[0] * d[0];
            m[1] += w * d[0] * d[1];
            m[2] += w * d[0] * d[2];
            m[3] += w * d[1] * d[1];
            m[4] += w * d[1] * d[2];
            m[5] += w * d[2] * d[2];
            for (std::size_t k = 0; k < 3; ++k)
                rhs[k] += w * df * d[k];
        }
        Vec3 g{0.0, 0.0, 0.0};
        if (MathUtils::SolveSymmetric3(m[0], m[1], m[2], m[3], m[4], m[5], rhs.data(), g.data()))
            nodal[me] = g;
    });
    return dual_contour_at_crossings(rContour, rValues, nodal);
}

std::vector<Vec3> dual_contour_place(const DualContour& rContour,
                                     const std::vector<Vec3>& rCrossings,
                                     const std::vector<Vec3>& rNormals, double Rank,
                                     const DualContourClamp& rClamp) {
    const std::size_t nv = rContour.NumVertices();
    const std::size_t cells = nv - static_cast<std::size_t>(rContour.mNumArcVertices);
    std::vector<Vec3> out(nv);
    parallel_for(nv, [&](std::size_t v) {
        const auto lo = static_cast<std::size_t>(rContour.mVertexStart[v]);
        const auto hi = static_cast<std::size_t>(rContour.mVertexStart[v + 1]);
        const auto at = [&](std::size_t I) {
            return static_cast<std::size_t>(rContour.mVertexCrossings[I]);
        };
        Vec3 mean{0.0, 0.0, 0.0};
        for (std::size_t i = lo; i < hi; ++i)
            mean = vec3_add(mean, rCrossings[at(i)]);
        mean = vec3_scale(mean, 1.0 / static_cast<double>(hi - lo));
        out[v] = mean;
        if (v >= cells)
            return;
        std::array<double, 9> a{};
        Vec3 b{0.0, 0.0, 0.0};
        bool any = false;
        for (std::size_t i = lo; i < hi; ++i) {
            const Vec3 n = vec3_normalize(rNormals[at(i)]);
            const double d = vec3_dot(n, vec3_sub(rCrossings[at(i)], mean));
            any = any || vec3_norm_sq(n) > 0.0;
            for (std::size_t r = 0; r < 3; ++r) {
                b[r] += d * n[r];
                for (std::size_t c = 0; c < 3; ++c)
                    a[3 * r + c] += n[r] * n[c];
            }
        }
        if (any)
            out[v] =
                rClamp(rContour.mVertexCell[v], mean, quadric_minimise(a, b, mean, Rank).mPoint);
    });
    return out;
}

DualContourFaces dual_contour_faces(const DualContour& rContour, std::vector<Vec3>& rPoints) {
    DualContourFaces out;
    // The fan of each larger polygon with the best least angle.
    const std::size_t np = rContour.NumPolygons();
    const auto size = [&](std::size_t P) {
        return static_cast<std::size_t>(rContour.mPolygonStart[P + 1] - rContour.mPolygonStart[P]);
    };
    const auto corner = [&](std::size_t P, std::size_t K) {
        return rContour
            .mPolygonVertices[static_cast<std::size_t>(rContour.mPolygonStart[P]) + K % size(P)];
    };
    std::vector<std::size_t> apex(np, 0);
    parallel_for(np, [&](std::size_t p) {
        const std::size_t n = size(p);
        if (n <= 4)
            return;
        double best = -1.0;
        for (std::size_t s = 0; s < n; ++s) {
            double least = 4.0;
            for (std::size_t k = 1; k + 1 < n; ++k) {
                const std::array<std::int64_t, 3> t{corner(p, s), corner(p, s + k),
                                                    corner(p, s + k + 1)};
                for (std::size_t c = 0; c < 3; ++c) {
                    const Vec3& o = rPoints[static_cast<std::size_t>(t[c])];
                    const Vec3 u = vec3_sub(rPoints[static_cast<std::size_t>(t[(c + 1) % 3])], o);
                    const Vec3 w = vec3_sub(rPoints[static_cast<std::size_t>(t[(c + 2) % 3])], o);
                    least =
                        std::min(least, std::atan2(vec3_norm(vec3_cross(u, w)), vec3_dot(u, w)));
                }
            }
            if (least > best) {
                best = least;
                apex[p] = s;
            }
        }
    });
    // A diagonal that is an edge elsewhere would be shared by four triangles.
    std::vector<DualKey> edges;
    const auto diagonals = [&](std::size_t P, const auto& rDo) {
        for (std::size_t k = 2; size(P) > 4 && k + 1 < size(P); ++k)
            rDo(dc_key(corner(P, apex[P]), corner(P, apex[P] + k)));
    };
    for (std::size_t p = 0; p < np; ++p) {
        if (size(p) > 4)
            for (std::size_t q = 0; q < size(p); ++q)
                edges.push_back(dc_key(corner(p, q), corner(p, q + 1)));
        diagonals(p, [&](const DualKey& rK) { edges.push_back(rK); });
    }
    if (!edges.empty()) {
        // The edges of the smaller polygons matter too.
        for (std::size_t p = 0; p < np; ++p)
            if (size(p) <= 4)
                for (std::size_t q = 0; q < size(p); ++q)
                    edges.push_back(dc_key(corner(p, q), corner(p, q + 1)));
        std::sort(edges.begin(), edges.end());
    }
    for (std::size_t p = 0; p < np; ++p) {
        const std::size_t n = size(p);
        const std::int64_t crossing = rContour.mPolygonCrossing[p];
        const auto add = [&](std::array<std::int64_t, 4> Face) {
            out.mFaces.push_back(Face);
            out.mCrossing.push_back(crossing);
        };
        if (n <= 4) {
            add({corner(p, 0), corner(p, 1), corner(p, 2), n == 4 ? corner(p, 3) : -1});
            continue;
        }
        bool taken = false;
        diagonals(p, [&](const DualKey& rK) {
            const auto it = std::lower_bound(edges.begin(), edges.end(), rK);
            taken = taken || (it + 1 != edges.end() && *(it + 1) == rK);
        });
        if (!taken) {
            for (std::size_t k = 1; k + 1 < n; ++k)
                add({corner(p, apex[p]), corner(p, apex[p] + k), corner(p, apex[p] + k + 1), -1});
            continue;
        }
        Vec3 mean{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < n; ++k)
            mean = vec3_add(mean, rPoints[static_cast<std::size_t>(corner(p, k))]);
        const auto centre = static_cast<std::int64_t>(rPoints.size());
        rPoints.push_back(vec3_scale(mean, 1.0 / static_cast<double>(n)));
        out.mCentreOf.push_back(static_cast<std::int64_t>(p));
        for (std::size_t k = 0; k < n; ++k)
            add({centre, corner(p, k), corner(p, k + 1), -1});
    }
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
