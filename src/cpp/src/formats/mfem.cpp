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
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <initializer_list>
#include <ios>
#include <iterator>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/hash_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mfem_internal.hpp"

namespace meshioplusplus {

namespace detail::mfem_detail {

// ---------------------------------------------------------------------------
// Order 3 and up: VTK Lagrange cells.
//
// A nodal H1 space's degrees of freedom are MFEM's: every vertex, then every
// edge's (q-1), every face's, and every element's interior ones, entities in
// order of first appearance (FiniteElementSpace::Construct). Rather than
// replaying MFEM's orientation tables, each element's dofs are placed at their
// reference positions -- an edge's from its lower global vertex (the edge's
// own direction), a face's in the frame of the vertex order its first element
// gave it, the interior in the element's own order (fem/fe/fe_h1.cpp) -- and
// matched by position to one canonical node set per (geometry, order, point
// family). One matrix per such set then interpolates to the equispaced nodes
// of the VTK Lagrange cell, which share their edge and face nodes.
// ---------------------------------------------------------------------------

lagrange::Shape mf_shape(int Geom) {
    switch (Geom) {
        case 1:
            return lagrange::Shape::Line;
        case 2:
            return lagrange::Shape::Triangle;
        case 3:
            return lagrange::Shape::Quad;
        case 4:
            return lagrange::Shape::Tetra;
        case 5:
            return lagrange::Shape::Hexahedron;
        case 6:
            return lagrange::Shape::Wedge;
        default:
            throw ReadError("MFEM mesh: geometry " + std::to_string(Geom) +
                            " has no Lagrange cell");
    }
}

const char* mf_lagrange_type(int Geom) {
    static const char* const types[] = {"vertex",
                                        "VTK_LAGRANGE_CURVE",
                                        "VTK_LAGRANGE_TRIANGLE",
                                        "VTK_LAGRANGE_QUADRILATERAL",
                                        "VTK_LAGRANGE_TETRAHEDRON",
                                        "VTK_LAGRANGE_HEXAHEDRON",
                                        "VTK_LAGRANGE_WEDGE"};
    return types[Geom];
}

MfPos mf_ref_vertex(int Geom, std::size_t K) {
    static const MfPos line_types[2] = {{0, 0, 0}, {1, 0, 0}};
    static const MfPos tri_types[3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
    static const MfPos quad_types[4] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    static const MfPos tet_types[4] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    static const MfPos hex_types[8] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                                       {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    static const MfPos wedge_types[6] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0},
                                         {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
    switch (Geom) {
        case 1:
            return line_types[K];
        case 2:
            return tri_types[K];
        case 3:
            return quad_types[K];
        case 4:
            return tet_types[K];
        case 5:
            return hex_types[K];
        default:
            return wedge_types[K];
    }
}

MfPos mf_mix(const std::vector<std::pair<double, MfPos>>& rTerms) {
    MfPos out = {0, 0, 0};
    for (const auto& [w, p] : rTerms)
        for (int d = 0; d < 3; ++d)
            out[static_cast<std::size_t>(d)] += w * p[static_cast<std::size_t>(d)];
    return out;
}

// The mesh's edges and (3-D) faces, numbered by first appearance, and each
// face's vertices in the order its first element lists them.

MfEntities mf_entities(const std::vector<MfElement>& rElements, int Dim) {
    const auto& geoms = mf_geoms();
    MfEntities ent;
    for (const MfElement& el : rElements) {
        const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
        if (Dim >= 2)
            for (const auto& e : g.mEdges)
                ent.mEdges.emplace(mf_key({el.mVertices[static_cast<std::size_t>(e[0])],
                                           el.mVertices[static_cast<std::size_t>(e[1])]}),
                                   ent.mEdges.size());
        if (Dim == 3)
            for (const auto& f : g.mFaces) {
                std::vector<std::int64_t> v;
                v.reserve(f.size());
                for (int k : f)
                    v.push_back(el.mVertices[static_cast<std::size_t>(k)]);
                if (ent.mFaces.emplace(mf_key(v), ent.mFaces.size()).second)
                    ent.mFaceVertices.push_back(std::move(v));
            }
    }
    return ent;
}

// The dof layout of one nodal space over a mesh.

std::size_t mf_interior_count(int Geom, int Q, MfSpace::Points Points = MfSpace::Gll) {
    const std::size_t q = static_cast<std::size_t>(Q);
    if (Points == MfSpace::Serendipity && Geom == 3)
        return q < 4 ? 0 : (q - 2) * (q - 3) / 2;  // MFEM's bubbles from order 4
    switch (Geom) {
        case 1:
            return q - 1;
        case 2:
            return (q - 1) * (q - 2) / 2;
        case 3:
            return (q - 1) * (q - 1);
        case 4:
            return q < 3 ? 0 : (q - 1) * (q - 2) * (q - 3) / 6;
        case 5:
            return (q - 1) * (q - 1) * (q - 1);
        case 6:
            return (q - 1) * (q - 2) / 2 * (q - 1);
        default:
            return 0;
    }
}

MfDofs mf_dofs(const MfFile& rF, const MfEntities& rEnt, int Q, MfSpace::Points Points) {
    const auto& geoms = mf_geoms();
    // The order comes from the file's collection name (`H1_3D_P2`); an
    // order in the millions would size point tables of gigabytes.
    if (Q < 1 || Q > 64)
        throw ReadError("MFEM: finite element order " + std::to_string(Q) + " is out of range");
    MfDofs d;
    d.mOrder = Q;
    d.mPoints = Points;
    d.mCp = Points == MfSpace::Gll || Points == MfSpace::Serendipity ? lagrange::gll_points(Q)
                                                                     : lagrange::uniform_points(Q);
    const std::size_t q = static_cast<std::size_t>(Q);
    std::size_t next = rF.mNumVertices;
    d.mEdgeBase = next;
    next += rEnt.mEdges.size() * (q - 1);
    for (const auto& fv : rEnt.mFaceVertices) {
        d.mFaceOffset.push_back(next);
        next += fv.size() == 3 ? (q - 1) * (q - 2) / 2 : (q - 1) * (q - 1);
    }
    for (const MfElement& el : rF.mElements) {
        d.mInteriorOffset.push_back(next);
        if (geoms[static_cast<std::size_t>(el.mGeom)].mDim == rF.mDim)
            next += mf_interior_count(el.mGeom, Q, Points);
    }
    d.mSize = next;
    return d;
}

// An element's dofs of a space and their reference positions. `pEnt` null:
// the reference element itself (vertices 0..n-1), for the canonical set.
void mf_element_dofs(const MfElement& rEl, int Dim, const MfEntities* pEnt, const MfDofs& rD,
                     std::size_t Element, std::vector<std::pair<std::size_t, MfPos>>& rOut) {
    rOut.clear();
    const auto& geoms = mf_geoms();
    const MfGeom& g = geoms[static_cast<std::size_t>(rEl.mGeom)];
    const int q = rD.mOrder;
    const auto& cp = rD.mCp;
    const auto cpq = [&](int i) { return cp[static_cast<std::size_t>(i)]; };
    const auto rv = [&](std::size_t k) { return mf_ref_vertex(rEl.mGeom, k); };
    for (std::size_t j = 0; j < g.mNumVertices; ++j)
        rOut.emplace_back(pEnt ? static_cast<std::size_t>(rEl.mVertices[j]) : j, rv(j));
    if (q < 2)
        return;
    std::size_t local = g.mNumVertices;  // canonical numbering when pEnt is null
    const auto local_of = [&](std::int64_t V) {
        return static_cast<std::size_t>(std::find(rEl.mVertices.begin(), rEl.mVertices.end(), V) -
                                        rEl.mVertices.begin());
    };
    if (Dim >= 2 && g.mDim >= 2) {
        for (const auto& e : g.mEdges) {
            const std::size_t a = static_cast<std::size_t>(e[0]),
                              b = static_cast<std::size_t>(e[1]);
            const bool a_low = rEl.mVertices[a] < rEl.mVertices[b];
            const std::size_t lo = a_low ? a : b, hi = a_low ? b : a;
            std::size_t base = 0;
            if (pEnt)
                base =
                    rD.mEdgeBase + pEnt->mEdges.at(mf_key({rEl.mVertices[a], rEl.mVertices[b]})) *
                                       static_cast<std::size_t>(q - 1);
            for (int k = 1; k < q; ++k) {
                const double t = cpq(k);
                rOut.emplace_back(pEnt ? base + static_cast<std::size_t>(k - 1) : local++,
                                  mf_mix({{1 - t, rv(lo)}, {t, rv(hi)}}));
            }
        }
    }
    if (Dim == 3 && g.mDim == 3) {
        for (const auto& f : g.mFaces) {
            std::vector<std::int64_t> v;
            v.reserve(f.size());
            for (int k : f)
                v.push_back(rEl.mVertices[static_cast<std::size_t>(k)]);
            std::size_t base = 0;
            std::vector<MfPos> r;
            if (pEnt) {
                const std::size_t idx = pEnt->mFaces.at(mf_key(v));
                base = rD.mFaceOffset[idx];
                for (std::int64_t gv : pEnt->mFaceVertices[idx])
                    r.push_back(rv(local_of(gv)));
            } else {
                for (int k : f)
                    r.push_back(rv(static_cast<std::size_t>(k)));
            }
            std::size_t o = 0;
            if (r.size() == 3) {
                for (int j = 1; j < q; ++j)
                    for (int i = 1; i + j < q; ++i) {
                        const double w = cpq(i) + cpq(j) + cpq(q - i - j);
                        const double x = cpq(i) / w, y = cpq(j) / w;
                        rOut.emplace_back(pEnt ? base + o++ : local++,
                                          mf_mix({{1 - x - y, r[0]}, {x, r[1]}, {y, r[2]}}));
                    }
            } else {
                for (int j = 1; j < q; ++j)
                    for (int i = 1; i < q; ++i) {
                        const double x = cpq(i), y = cpq(j);
                        rOut.emplace_back(pEnt ? base + o++ : local++,
                                          mf_mix({{(1 - x) * (1 - y), r[0]},
                                                  {x * (1 - y), r[1]},
                                                  {x * y, r[2]},
                                                  {(1 - x) * y, r[3]}}));
                    }
            }
        }
    }
    if (g.mDim != Dim)
        return;
    std::size_t o = pEnt ? rD.mInteriorOffset[Element] : 0;
    const auto add = [&](const MfPos& rP) { rOut.emplace_back(pEnt ? o++ : local++, rP); };
    switch (rEl.mGeom) {
        case 1:
            for (int i = 1; i < q; ++i)
                add({cpq(i), 0, 0});
            break;
        case 2:
        case 6: {
            std::vector<std::pair<double, double>> tri;
            for (int j = 1; j < q; ++j)
                for (int i = 1; i + j < q; ++i) {
                    const double w = cpq(i) + cpq(j) + cpq(q - i - j);
                    tri.emplace_back(cpq(i) / w, cpq(j) / w);
                }
            if (rEl.mGeom == 2) {
                for (const auto& [x, y] : tri)
                    add({x, y, 0});
            } else {
                for (int k = 1; k < q; ++k)
                    for (const auto& [x, y] : tri)
                        add({x, y, cpq(k)});
            }
            break;
        }
        case 3:
            if (rD.mPoints == MfSpace::Serendipity) {
                // non-nodal bubbles: positions outside the element only name them
                const std::size_t n = mf_interior_count(3, q, rD.mPoints);
                for (std::size_t b = 0; b < n; ++b)
                    add({-1.0 - static_cast<double>(b), -1.0, 0});
                break;
            }
            for (int j = 1; j < q; ++j)
                for (int i = 1; i < q; ++i)
                    add({cpq(i), cpq(j), 0});
            break;
        case 4:
            for (int k = 1; k < q; ++k)
                for (int j = 1; j + k < q; ++j)
                    for (int i = 1; i + j + k < q; ++i) {
                        const double w = cpq(i) + cpq(j) + cpq(k) + cpq(q - i - j - k);
                        add({cpq(i) / w, cpq(j) / w, cpq(k) / w});
                    }
            break;
        case 5:
            if (rD.mPoints == MfSpace::Cubic) {
                // LagrangeHexFiniteElement(3): the eight interior nodes go
                // round each layer like the corners do.
                static const int cubic_types[8][3] = {{1, 1, 1}, {2, 1, 1}, {2, 2, 1}, {1, 2, 1},
                                                      {1, 1, 2}, {2, 1, 2}, {2, 2, 2}, {1, 2, 2}};
                for (const auto& c : cubic_types)
                    add({cpq(c[0]), cpq(c[1]), cpq(c[2])});
            } else {
                for (int k = 1; k < q; ++k)
                    for (int j = 1; j < q; ++j)
                        for (int i = 1; i < q; ++i)
                            add({cpq(i), cpq(j), cpq(k)});
            }
            break;
        default:
            break;
    }
}

// Quantised reference positions -> canonical node, for the matching.

// One (geometry, space) pair's canonical nodes and its matrix to the VTK
// Lagrange nodes of the output order.
struct MfInterp {
    MfPosIndex mIndex;
    std::size_t mNodes = 0;
    std::vector<double> mMatrix;  // VTK nodes x canonical nodes
};

// The canonical nodes of a (geometry, space) pair, in the reference element's
// own dof order, and their position index.
std::vector<MfPos> mf_canonical(int Geom, int Dim, const MfDofs& rD, MfPosIndex& rIndex) {
    MfElement ref;
    ref.mGeom = Geom;
    for (std::size_t k = 0; k < mf_geoms()[static_cast<std::size_t>(Geom)].mNumVertices; ++k)
        ref.mVertices.push_back(static_cast<std::int64_t>(k));
    std::vector<std::pair<std::size_t, MfPos>> nodes;
    mf_element_dofs(ref, Dim, nullptr, rD, 0, nodes);
    std::vector<MfPos> pos(nodes.size());
    for (const auto& [k, p] : nodes) {
        pos[k] = p;
        rIndex.Add(p, k);
    }
    return pos;
}

// The equispaced VTK Lagrange nodes of order `Order` on a geometry, as
// reference positions, in VTK order.
std::vector<MfPos> mf_vtk_positions(int Geom, int Order) {
    std::vector<MfPos> out;
    for (const auto& ijk : lagrange::vtk_lattice(mf_shape(Geom), Order))
        out.push_back({static_cast<double>(ijk[0]) / Order, static_cast<double>(ijk[1]) / Order,
                       static_cast<double>(ijk[2]) / Order});
    return out;
}

// The Lagrange order of a written cell by its node count: 1 for its corners,
// 2 for the complete quadratic types (VTK order-2 Lagrange node order), p for
// a VTK Lagrange cell; -1 for a serendipity cell.
int mf_cell_order(int Geom, std::size_t NumNodes) {
    if (Geom <= 0 || Geom > 6)
        return 1;
    for (int q = 1; q <= 64; ++q) {
        const std::size_t n = lagrange::num_nodes(mf_shape(Geom), q);
        if (n == NumNodes)
            return q;
        if (n > NumNodes)
            break;
    }
    return -1;
}

// MFEM's positive (Bernstein) basis at rTargets, one column per canonical
// node: the coefficient at lattice point a / Q weighs the Bernstein polynomial
// of multi-index a -- a tensor product on quadrilaterals and hexahedra,
// barycentric on simplices, a triangle times a segment on prisms.
std::vector<double> mf_bernstein_matrix(int Geom, int Q, const std::vector<MfPos>& rNodes,
                                        const std::vector<MfPos>& rTargets) {
    std::vector<double> fact(static_cast<std::size_t>(Q) + 1, 1.0);
    for (std::size_t k = 1; k < fact.size(); ++k)
        fact[k] = fact[k - 1] * static_cast<double>(k);
    const auto b1 = [&](int A, double X) {
        return fact[static_cast<std::size_t>(Q)] /
               (fact[static_cast<std::size_t>(A)] * fact[static_cast<std::size_t>(Q - A)]) *
               std::pow(X, A) * std::pow(1.0 - X, Q - A);
    };
    const auto bs = [&](std::initializer_list<std::pair<int, double>> Terms) {
        double v = fact[static_cast<std::size_t>(Q)];
        for (const auto& [a, x] : Terms)
            v *= std::pow(x, a) / fact[static_cast<std::size_t>(a)];
        return v;
    };
    std::vector<double> out(rTargets.size() * rNodes.size());
    for (std::size_t c = 0; c < rNodes.size(); ++c) {
        int a[3];
        for (int d = 0; d < 3; ++d)
            a[d] = static_cast<int>(std::lround(rNodes[c][static_cast<std::size_t>(d)] * Q));
        for (std::size_t t = 0; t < rTargets.size(); ++t) {
            const MfPos& x = rTargets[t];
            double v = 1.0;
            switch (Geom) {
                case 1:
                    v = b1(a[0], x[0]);
                    break;
                case 3:
                    v = b1(a[0], x[0]) * b1(a[1], x[1]);
                    break;
                case 5:
                    v = b1(a[0], x[0]) * b1(a[1], x[1]) * b1(a[2], x[2]);
                    break;
                case 2:
                    v = bs({{Q - a[0] - a[1], 1.0 - x[0] - x[1]}, {a[0], x[0]}, {a[1], x[1]}});
                    break;
                case 4:
                    v = bs({{Q - a[0] - a[1] - a[2], 1.0 - x[0] - x[1] - x[2]},
                            {a[0], x[0]},
                            {a[1], x[1]},
                            {a[2], x[2]}});
                    break;
                default:  // a prism
                    v = bs({{Q - a[0] - a[1], 1.0 - x[0] - x[1]}, {a[0], x[0]}, {a[1], x[1]}}) *
                        b1(a[2], x[2]);
                    break;
            }
            out[t * rNodes.size() + c] = v;
        }
    }
    return out;
}

// H1Ser_QuadrilateralElement::CalcShape (MFEM fe_ser.cpp): nodal Gauss-Lobatto
// edge functions times the linear function vanishing on the opposite edge,
// bilinear vertex functions corrected by them, and Legendre bubbles from
// order 4; in MFEM's local order.
std::vector<double> mf_serendipity_shape(int P, const std::vector<double>& rCp, double X,
                                         double Y) {
    const auto p = static_cast<std::size_t>(P);
    const auto lag = [&](double T) {
        std::vector<double> out(p + 1);
        lagrange::nodal_basis_1d(rCp.data(), p + 1, T, out.data());
        return out;
    };
    const std::vector<double> nx = lag(X), ny = lag(Y);
    const std::size_t e = p - 1;
    std::vector<double> shape(4 + 4 * e + mf_interior_count(3, P, MfSpace::Serendipity), 0.0);
    for (std::size_t i = 0; i < e; ++i) {
        shape[4 + i] = nx[i + 1] * (1 - Y);
        shape[4 + e + i] = ny[i + 1] * X;
        shape[4 + 3 * e - i - 1] = nx[i + 1] * Y;
        shape[4 + 4 * e - i - 1] = ny[i + 1] * (1 - X);
    }
    const double bil[4] = {(1 - X) * (1 - Y), X * (1 - Y), X * Y, (1 - X) * Y};
    double fix[4] = {0, 0, 0, 0};
    for (std::size_t i = 0; i < e; ++i) {
        const double w = 1 - rCp[i + 1];
        fix[0] += w * (shape[4 + i] + shape[4 + 4 * e - i - 1]);
        fix[1] += w * (shape[4 + e + i] + shape[4 + (p - 2) - i]);
        fix[2] += w * (shape[4 + 2 * e + i] + shape[1 + 2 * p - i]);
        fix[3] += w * (shape[4 + 3 * e + i] + shape[3 * p - i]);
    }
    for (std::size_t v = 0; v < 4; ++v)
        shape[v] = bil[v] - fix[v];
    if (p > 3) {
        const auto leg = [&](double T) {
            std::vector<double> u = {1.0, 2 * T - 1};
            for (std::size_t k = 1; k + 2 < p; ++k)
                u.push_back((static_cast<double>(2 * k + 1) * (2 * T - 1) * u[k] -
                             static_cast<double>(k) * u[k - 1]) /
                            static_cast<double>(k + 1));
            return u;
        };
        const std::vector<double> lx = leg(X), ly = leg(Y);
        std::size_t m = 0;
        for (std::size_t j = 4; j <= p; ++j)
            for (std::size_t k = 0; k + 3 < j; ++k)
                shape[4 + 4 * e + m++] = lx[k] * ly[j - 4 - k] * X * (1 - X) * Y * (1 - Y);
    }
    return shape;
}

// MFEM's serendipity basis at rTargets, one column per canonical node: the
// vertex, edge (by position) and bubble (by index) functions.
std::vector<double> mf_serendipity_matrix(int P, const std::vector<double>& rCp,
                                          const std::vector<MfPos>& rNodes,
                                          const std::vector<MfPos>& rTargets) {
    const auto p = static_cast<std::size_t>(P);
    const std::size_t e = p - 1;
    const auto is_close = [](double A, double B) { return std::abs(A - B) < 1e-12; };
    std::vector<std::size_t> local;
    for (const MfPos& n : rNodes) {
        const double x = n[0], y = n[1];
        if (x < 0) {  // a bubble, named by its index
            local.push_back(4 + 4 * e + static_cast<std::size_t>(std::lround(-1.0 - x)));
            continue;
        }
        const bool x0 = is_close(x, 0), x1 = is_close(x, 1), y0 = is_close(y, 0),
                   y1 = is_close(y, 1);
        if ((x0 || x1) && (y0 || y1)) {
            local.push_back(x0 ? (y0 ? 0 : 3) : (y0 ? 1 : 2));
            continue;
        }
        const double t = (y0 || y1) ? x : y;
        std::size_t i = 0;
        for (std::size_t k = 1; k < p; ++k)
            if (is_close(rCp[k], t))
                i = k - 1;
        if (y0)
            local.push_back(4 + i);
        else if (x1)
            local.push_back(4 + e + i);
        else if (y1)
            local.push_back(4 + 3 * e - i - 1);
        else
            local.push_back(4 + 4 * e - i - 1);
    }
    std::vector<double> out(rTargets.size() * rNodes.size());
    for (std::size_t t = 0; t < rTargets.size(); ++t) {
        const std::vector<double> shape =
            mf_serendipity_shape(P, rCp, rTargets[t][0], rTargets[t][1]);
        for (std::size_t c = 0; c < rNodes.size(); ++c)
            out[t * rNodes.size() + c] = shape[local[c]];
    }
    return out;
}

const MfInterp& mf_interp(std::map<std::pair<int, int>, MfInterp>& rCache, int Geom, int Dim,
                          const MfDofs& rD, int Order, int Slot) {
    const auto key = std::make_pair(Geom, Slot);
    auto it = rCache.find(key);
    if (it != rCache.end())
        return it->second;
    MfInterp in;
    const std::vector<MfPos> pos = mf_canonical(Geom, Dim, rD, in.mIndex);
    in.mNodes = pos.size();
    const lagrange::Shape shape = mf_shape(Geom);
    const std::vector<MfPos> targets = mf_vtk_positions(Geom, Order);
    if (rD.mPoints == MfSpace::Bernstein)
        in.mMatrix = mf_bernstein_matrix(Geom, rD.mOrder, pos, targets);
    else if (rD.mPoints == MfSpace::Serendipity)
        in.mMatrix = mf_serendipity_matrix(rD.mOrder, rD.mCp, pos, targets);
    else
        in.mMatrix = lagrange::interpolation_matrix(shape, rD.mOrder, pos, targets);
    return rCache.emplace(key, std::move(in)).first->second;
}

// A nodal field over one part: its space layout and a value accessor.
struct MfField {
    MfDofs mDofs;
    std::size_t mComponents = 1;
    std::function<double(std::size_t, std::size_t)> mValue;  // (dof, component)
};

// One part of the mesh to read: a whole serial file, or one rank of a parallel
// mesh, with its local vertices' output numbers.
struct MfPart {
    const MfFile* mpF = nullptr;
    std::vector<const MfGridData*> mGfs;  // the grid functions, in the caller's order
    bool mNodesH1 = false;                // coordinates from H1 nodes, else the vertices
    std::vector<double> mVertexXyz;       // local vertices, SpaceDim each
    std::vector<std::int64_t> mGlobal;    // local vertex -> output vertex
    // A part whose values it computes itself (a NURBS mesh): per element, every
    // field's values at the cell's lattice nodes (mEvalComponents each).
    std::function<void(std::size_t, std::vector<std::vector<double>>&)> mEval;
    std::vector<std::size_t> mEvalComponents;
};

// The output type of a cell: VTK Lagrange at order 3 and up, else the linear or
// complete quadratic type (their node order is VTK's order-1 and order-2
// Lagrange order).
std::string mf_cell_type(int Geom, int Order) {
    if (Geom == 0 || Order <= 1)
        return mf_geoms()[static_cast<std::size_t>(Geom)].mLinear;
    if (Order == 2)
        return mf_geoms()[static_cast<std::size_t>(Geom)].mQuadratic;
    return mf_lagrange_type(Geom);
}

// Reads the parts into one mesh of order-`Order` cells: every cell's nodes
// keyed by the output vertices they combine, so parts share their interface
// nodes; values from each part's own dof numbering; `partition:part` (the
// rank) on every cell when `Labels`.
Mesh mf_read_parts(const std::vector<MfPart>& rParts, std::size_t NumVertices, int Order,
                   bool Labels, const std::string& rPath) {
    const auto& geoms = mf_geoms();
    const MfFile& first = *rParts[0].mpF;
    const int dim = first.mDim;
    const std::size_t sdim = static_cast<std::size_t>(first.mSpaceDim);
    const std::size_t ngfs = rParts[0].mGfs.size();

    // Per part: its entities and fields (the coordinates, then each H1 grid
    // function); the L2 ones become cell data.
    std::vector<MfEntities> ents(rParts.size());
    std::vector<std::vector<MfField>> fields(rParts.size());
    std::vector<std::size_t> point_gfs;  // indices into mGfs
    for (std::size_t g = 0; g < ngfs; ++g)
        if (rParts[0].mGfs[g]->mSpace.mKind == MfSpace::H1 ||
            rParts[0].mGfs[g]->mSpace.mKind == MfSpace::Nurbs)
            point_gfs.push_back(g);
    for (std::size_t q = 0; q < rParts.size(); ++q) {
        const MfPart& part = rParts[q];
        const MfFile& f = *part.mpF;
        if (f.mDim != dim || static_cast<std::size_t>(f.mSpaceDim) != sdim)
            throw ReadError("MFEM mesh: the parts of " + rPath + " disagree on the dimension");
        for (const MfElement& el : f.mElements)
            if (el.mGeom == 0 || geoms[static_cast<std::size_t>(el.mGeom)].mDim != dim ||
                (el.mGeom == 7 && Order > 1))
                throw ReadError("MFEM mesh: element of geometry " + std::to_string(el.mGeom) +
                                " in a " + std::to_string(dim) + "-D mesh of order " +
                                std::to_string(Order) + " (line " + std::to_string(el.mLine) + ")");
        ents[q] = mf_entities(f.mElements, dim);
        if (part.mEval) {  // values come from the part itself
            for (std::size_t c : part.mEvalComponents) {
                MfField fld;
                fld.mComponents = c;
                fields[q].push_back(std::move(fld));
            }
            continue;
        }
        MfField xyz;
        xyz.mComponents = sdim;
        if (part.mNodesH1) {
            const MfSpace& s = f.mNodesSpace;
            xyz.mDofs = mf_dofs(f, ents[q], s.mOrder, s.mPoints);
            const std::size_t ndofs = f.mNodes.size() / static_cast<std::size_t>(s.mVDim);
            if (ndofs != xyz.mDofs.mSize)
                throw ReadError("MFEM mesh: the order-" + std::to_string(s.mOrder) + " nodes of " +
                                rPath + " have " + std::to_string(ndofs) +
                                " dofs; the mesh numbers " + std::to_string(xyz.mDofs.mSize));
            xyz.mValue = [&f, ndofs](std::size_t Dof, std::size_t C) {
                return mf_value(f.mNodes, f.mNodesSpace, ndofs, Dof, C);
            };
        } else {
            xyz.mDofs = mf_dofs(f, ents[q], 1, MfSpace::Gll);
            xyz.mValue = [&part, sdim](std::size_t Dof, std::size_t C) {
                return part.mVertexXyz[Dof * sdim + C];
            };
        }
        fields[q].push_back(std::move(xyz));
        for (std::size_t g : point_gfs) {
            const MfGridData& gd = *part.mGfs[g];
            const MfSpace& s = gd.mSpace;
            const std::size_t vdim = static_cast<std::size_t>(s.mVDim);
            if (gd.mValues.size() % vdim != 0)
                throw ReadError("MFEM grid function '" + gd.mName +
                                "': " + std::to_string(gd.mValues.size()) +
                                " values, not a multiple of VDim " + std::to_string(vdim));
            MfField field;
            field.mDofs = mf_dofs(f, ents[q], s.mOrder, s.mPoints);
            field.mComponents = vdim;
            const std::size_t ndofs = gd.mValues.size() / vdim;
            if (ndofs != field.mDofs.mSize)
                throw ReadError("MFEM grid function '" + gd.mName + "' has " +
                                std::to_string(ndofs) + " dofs; the mesh has " +
                                std::to_string(field.mDofs.mSize) + " at order " +
                                std::to_string(s.mOrder));
            field.mValue = [&gd, ndofs](std::size_t Dof, std::size_t C) {
                return mf_value(gd.mValues, gd.mSpace, ndofs, Dof, C);
            };
            fields[q].push_back(std::move(field));
        }
    }
    const std::size_t nfields = 1 + point_gfs.size();

    // Output points: the vertices first, then every other VTK node by the
    // output vertices and corner weights that place it.
    using NodeKey = std::vector<std::pair<std::int64_t, std::int64_t>>;
    std::map<NodeKey, std::size_t> node_of;
    const std::int64_t p3 = static_cast<std::int64_t>(Order) * Order * Order;
    for (std::size_t v = 0; v < NumVertices; ++v)
        node_of.emplace(NodeKey{{static_cast<std::int64_t>(v), p3}}, v);
    std::size_t npoints = NumVertices;
    const auto cell_nodes = [&](const MfPart& rPart, const MfElement& rEl,
                                std::vector<std::size_t>& rIds) {
        rIds.clear();
        const auto global = [&](std::int64_t V) {
            // A vertex the part does not have makes the element malformed.
            if (V < 0 || static_cast<std::size_t>(V) >= rPart.mGlobal.size())
                throw ReadError("MFEM: element vertex " + std::to_string(V) +
                                " is not a vertex of its part");
            return rPart.mGlobal[static_cast<std::size_t>(V)];
        };
        if (rEl.mGeom == 0 || rEl.mGeom == 7) {  // a point; a (linear) pyramid
            for (std::int64_t v : rEl.mVertices)
                rIds.push_back(static_cast<std::size_t>(global(v)));
            return;
        }
        const lagrange::Shape shape = mf_shape(rEl.mGeom);
        for (const auto& ijk : lagrange::vtk_lattice(shape, Order)) {
            NodeKey key;
            for (const auto& [corner, w] : lagrange::lattice_weights(shape, Order, ijk))
                key.emplace_back(global(rEl.mVertices[static_cast<std::size_t>(corner)]), w);
            std::sort(key.begin(), key.end());
            const auto [it, fresh] = node_of.emplace(std::move(key), npoints);
            if (fresh)
                ++npoints;
            rIds.push_back(it->second);
        }
    };
    std::vector<std::vector<std::vector<std::size_t>>> element_nodes(rParts.size()),
        boundary_nodes(rParts.size());
    for (std::size_t q = 0; q < rParts.size(); ++q) {
        const MfFile& f = *rParts[q].mpF;
        element_nodes[q].resize(f.mElements.size());
        for (std::size_t e = 0; e < f.mElements.size(); ++e)
            cell_nodes(rParts[q], f.mElements[e], element_nodes[q][e]);
        boundary_nodes[q].resize(f.mBoundary.size());
        for (std::size_t b = 0; b < f.mBoundary.size(); ++b)
            cell_nodes(rParts[q], f.mBoundary[b], boundary_nodes[q][b]);
    }

    // Values at the nodes, element by element (a node shared by several takes
    // the first's; a conforming mesh gives the same value).
    std::vector<std::vector<double>> values(nfields);
    values[0].assign(npoints * sdim, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t k = 1; k < nfields; ++k)
        values[k].assign(npoints * fields[0][k].mComponents,
                         std::numeric_limits<double>::quiet_NaN());
    std::vector<bool> known(npoints, false);
    std::vector<std::pair<std::size_t, MfPos>> dofs;
    std::vector<std::size_t> perm;
    for (std::size_t q = 0; q < rParts.size(); ++q) {
        const MfFile& f = *rParts[q].mpF;
        std::vector<std::map<std::pair<int, int>, MfInterp>> caches(nfields);
        for (std::size_t e = 0; e < f.mElements.size(); ++e) {
            const MfElement& el = f.mElements[e];
            const auto& ids = element_nodes[q][e];
            bool any = false;
            for (std::size_t id : ids)
                any = any || !known[id];
            if (!any)
                continue;
            if (rParts[q].mEval) {
                std::vector<std::vector<double>> vals;
                rParts[q].mEval(e, vals);
                for (std::size_t k = 0; k < nfields; ++k) {
                    const std::size_t nc = fields[q][k].mComponents;
                    for (std::size_t t = 0; t < ids.size(); ++t)
                        if (!known[ids[t]])
                            for (std::size_t c = 0; c < nc; ++c)
                                values[k][ids[t] * nc + c] = vals[k][t * nc + c];
                }
                for (std::size_t id : ids)
                    known[id] = true;
                continue;
            }
            if (el.mGeom == 7) {  // a linear pyramid: its vertices
                for (std::size_t k = 0; k < nfields; ++k) {
                    const MfField& fld = fields[q][k];
                    for (std::size_t j = 0; j < ids.size(); ++j)
                        for (std::size_t c = 0; c < fld.mComponents; ++c)
                            values[k][ids[j] * fld.mComponents + c] =
                                fld.mValue(static_cast<std::size_t>(el.mVertices[j]), c);
                }
                for (std::size_t id : ids)
                    known[id] = true;
                continue;
            }
            for (std::size_t k = 0; k < nfields; ++k) {
                const MfField& fld = fields[q][k];
                const MfInterp& in = mf_interp(caches[k], el.mGeom, dim, fld.mDofs, Order, 0);
                mf_element_dofs(el, dim, &ents[q], fld.mDofs, e, dofs);
                perm.assign(in.mNodes, static_cast<std::size_t>(-1));
                for (const auto& [dof, pos] : dofs) {
                    const std::size_t c = in.mIndex.Find(pos);
                    if (c >= in.mNodes)
                        throw ReadError("MFEM mesh: a degree of freedom of element " +
                                        std::to_string(e) + " matches no node of its element");
                    perm[c] = dof;
                }
                const std::size_t nc = fld.mComponents;
                std::vector<double> u(in.mNodes * nc);
                for (std::size_t m = 0; m < in.mNodes; ++m)
                    for (std::size_t c = 0; c < nc; ++c)
                        u[m * nc + c] = fld.mValue(perm[m], c);
                for (std::size_t t = 0; t < ids.size(); ++t) {
                    if (known[ids[t]])
                        continue;
                    const double* row = in.mMatrix.data() + t * in.mNodes;
                    for (std::size_t c = 0; c < nc; ++c) {
                        double v = 0.0;
                        for (std::size_t m = 0; m < in.mNodes; ++m)
                            v += row[m] * u[m * nc + c];
                        values[k][ids[t] * nc + c] = v;
                    }
                }
            }
            for (std::size_t id : ids)
                known[id] = true;
        }
    }
    // Vertices no element holds keep their own coordinates; a boundary node on
    // no element face is placed from its corners.
    for (const MfPart& part : rParts)
        for (std::size_t v = 0; v < part.mGlobal.size() && !part.mEval; ++v) {
            const auto g = static_cast<std::size_t>(part.mGlobal[v]);
            if (known[g])
                continue;
            for (std::size_t c = 0; c < sdim; ++c)
                values[0][g * sdim + c] = part.mVertexXyz[v * sdim + c];
            known[g] = true;
        }
    std::size_t orphans = 0;
    for (std::size_t q = 0; q < rParts.size(); ++q) {
        const MfPart& part = rParts[q];
        for (std::size_t b = 0; b < part.mpF->mBoundary.size() && !part.mEval; ++b) {
            const MfElement& el = part.mpF->mBoundary[b];
            if (el.mGeom == 0 || el.mGeom == 7)
                continue;
            const lagrange::Shape shape = mf_shape(el.mGeom);
            const auto lattice = lagrange::vtk_lattice(shape, Order);
            for (std::size_t t = 0; t < lattice.size(); ++t) {
                const std::size_t id = boundary_nodes[q][b][t];
                if (known[id])
                    continue;
                ++orphans;
                for (const auto& [corner, w] :
                     lagrange::lattice_weights(shape, Order, lattice[t])) {
                    const auto v =
                        static_cast<std::size_t>(el.mVertices[static_cast<std::size_t>(corner)]);
                    for (std::size_t c = 0; c < sdim; ++c) {
                        double& x = values[0][id * sdim + c];
                        x = (std::isnan(x) ? 0.0 : x) + static_cast<double>(w) /
                                                            static_cast<double>(p3) *
                                                            part.mVertexXyz[v * sdim + c];
                    }
                }
                known[id] = true;
            }
        }
    }
    if (orphans)
        log::warn(
            "MFEM mesh: {} boundary node(s) lie on no element face; placed from their "
            "corners",
            orphans);

    Mesh mesh;
    NDArray points(DType::Float64, {npoints, sdim});
    std::copy(values[0].begin(), values[0].end(), points.As<double>());
    mesh.AssignPoints(std::move(points));

    // Cells: elements then boundary elements (every part's), a block per type
    // in order of first appearance within each group.
    struct Cell {
        std::size_t mPart;
        std::size_t mSource;
        bool mBoundary;
    };
    std::vector<std::pair<std::string, std::vector<Cell>>> blocks;
    for (const bool boundary : {false, true}) {
        std::map<std::string, std::size_t> index;
        for (std::size_t q = 0; q < rParts.size(); ++q) {
            const auto& list = boundary ? rParts[q].mpF->mBoundary : rParts[q].mpF->mElements;
            for (std::size_t k = 0; k < list.size(); ++k) {
                const std::string t = mf_cell_type(list[k].mGeom, Order);
                auto [it, fresh] = index.emplace(t, blocks.size());
                if (fresh)
                    blocks.push_back({t, {}});
                blocks[it->second].second.push_back({q, k, boundary});
            }
        }
    }
    std::vector<NDArray> attr_blocks, part_blocks;
    std::vector<std::int64_t> cell_attr;
    std::vector<bool> cell_is_boundary;
    std::vector<std::vector<std::size_t>> element_cell(rParts.size());
    for (std::size_t q = 0; q < rParts.size(); ++q)
        element_cell[q].resize(rParts[q].mpF->mElements.size());
    std::vector<std::size_t> block_sizes;
    std::size_t global = 0;
    for (const auto& [type, members] : blocks) {
        const Cell& c0 = members[0];
        const std::size_t k =
            (c0.mBoundary ? boundary_nodes : element_nodes)[c0.mPart][c0.mSource].size();
        NDArray conn(DType::Int64, {members.size(), k});
        NDArray attrs(DType::Int64, {members.size()});
        NDArray parts(DType::Int64, {members.size()});
        std::int64_t* c = conn.As<std::int64_t>();
        for (std::size_t r = 0; r < members.size(); ++r) {
            const Cell& cell = members[r];
            const MfFile& f = *rParts[cell.mPart].mpF;
            const MfElement& el =
                cell.mBoundary ? f.mBoundary[cell.mSource] : f.mElements[cell.mSource];
            const auto& ids =
                (cell.mBoundary ? boundary_nodes : element_nodes)[cell.mPart][cell.mSource];
            for (std::size_t j = 0; j < k; ++j)
                c[r * k + j] = static_cast<std::int64_t>(ids[j]);
            attrs.As<std::int64_t>()[r] = el.mAttribute;
            parts.As<std::int64_t>()[r] = f.mRank;
            cell_attr.push_back(el.mAttribute);
            cell_is_boundary.push_back(cell.mBoundary);
            if (!cell.mBoundary)
                element_cell[cell.mPart][cell.mSource] = global;
            ++global;
        }
        mesh.AddCellBlock(type, std::move(conn));
        attr_blocks.push_back(std::move(attrs));
        part_blocks.push_back(std::move(parts));
        block_sizes.push_back(members.size());
    }
    if (!attr_blocks.empty())
        mesh.AddCellData("mfem:attribute", std::move(attr_blocks));
    if (Labels && !part_blocks.empty())
        mesh.AddCellData(detail::kPartitionPart, std::move(part_blocks));

    for (std::size_t k = 1; k < nfields; ++k) {
        const std::size_t nc = fields[0][k].mComponents;
        NDArray data =
            nc == 1 ? NDArray(DType::Float64, {npoints}) : NDArray(DType::Float64, {npoints, nc});
        std::copy(values[k].begin(), values[k].end(), data.As<double>());
        mesh.AddPointData(rParts[0].mGfs[point_gfs[k - 1]]->mName, std::move(data));
    }
    // Element-wise grid functions: each part's values on its elements.
    for (std::size_t g = 0; g < ngfs; ++g) {
        if (rParts[0].mGfs[g]->mSpace.mKind == MfSpace::H1 ||
            rParts[0].mGfs[g]->mSpace.mKind == MfSpace::Nurbs)
            continue;
        const std::size_t vdim = static_cast<std::size_t>(rParts[0].mGfs[g]->mSpace.mVDim);
        std::vector<double> per_cell(global * vdim, std::numeric_limits<double>::quiet_NaN());
        for (std::size_t q = 0; q < rParts.size(); ++q) {
            const MfGridData& gd = *rParts[q].mGfs[g];
            const std::size_t ne = rParts[q].mpF->mElements.size();
            const std::size_t ndofs = gd.mValues.size() / vdim;
            if (ndofs != ne)
                throw ReadError("MFEM grid function '" + gd.mName + "' has " +
                                std::to_string(ndofs) + " dofs for " + std::to_string(ne) +
                                " elements");
            for (std::size_t e = 0; e < ne; ++e)
                for (std::size_t c = 0; c < vdim; ++c)
                    per_cell[element_cell[q][e] * vdim + c] =
                        mf_value(gd.mValues, gd.mSpace, ndofs, e, c);
        }
        std::vector<NDArray> out;
        std::size_t start = 0;
        for (std::size_t n : block_sizes) {
            NDArray a =
                vdim == 1 ? NDArray(DType::Float64, {n}) : NDArray(DType::Float64, {n, vdim});
            std::copy(per_cell.begin() + static_cast<std::ptrdiff_t>(start * vdim),
                      per_cell.begin() + static_cast<std::ptrdiff_t>((start + n) * vdim),
                      a.As<double>());
            start += n;
            out.push_back(std::move(a));
        }
        mesh.AddCellData(rParts[0].mGfs[g]->mName, std::move(out));
    }
    mf_add_regions(mesh, first, cell_attr, cell_is_boundary);
    return mesh;
}

// The order-3-and-up read of one serial file.
Mesh mf_read_high_order(const MfFile& rF, const std::vector<MfGridData>& rGfs, bool NodesH1,
                        const std::vector<double>& rVertexXyz, int Order,
                        const std::string& rPath) {
    MfPart part;
    part.mpF = &rF;
    for (const MfGridData& g : rGfs)
        part.mGfs.push_back(&g);
    part.mNodesH1 = NodesH1;
    part.mVertexXyz = rVertexXyz;
    part.mGlobal.resize(rF.mNumVertices);
    for (std::size_t v = 0; v < rF.mNumVertices; ++v)
        part.mGlobal[v] = static_cast<std::int64_t>(v);
    return mf_read_parts({part}, rF.mNumVertices, Order, false, rPath);
}

// The rows of `rTable` (`Cols` per control point, MFEM's global numbering) over
// patch P's own control lattice, direction 0 fastest: what the `patches` form
// would list.
NDArray mf_nurbs_gather(const MfNurbs& rN, std::size_t P, const std::vector<double>& rTable,
                        std::size_t Cols) {
    const auto& kvs = rN.mCompr[P];
    std::int64_t n[3] = {1, 1, 1};
    for (std::size_t d = 0; d < kvs.size(); ++d)
        n[d] = static_cast<std::int64_t>(kvs[d].mNumCp);
    const MfPatchMap m = rN.PatchMap(P, true);
    NDArray out(DType::Float64, {static_cast<std::size_t>(n[0] * n[1] * n[2]), Cols});
    double* dst = out.As<double>();
    for (std::int64_t k = 0; k < n[2]; ++k)
        for (std::int64_t j = 0; j < n[1]; ++j)
            for (std::int64_t i = 0; i < n[0]; ++i, dst += Cols) {
                const std::int64_t idx[3] = {i, j, k};
                const auto g = static_cast<std::size_t>(m.At(idx, rN.mDim));
                std::copy(rTable.begin() + static_cast<std::ptrdiff_t>(g * Cols),
                          rTable.begin() + static_cast<std::ptrdiff_t>((g + 1) * Cols), dst);
            }
    return out;
}

// An Int64 `(Rows, Cols)` array from MFEM rows of vertices.
NDArray mf_nurbs_rows(const std::vector<MfElement>& rRows, std::size_t Cols) {
    NDArray out(DType::Int64, {rRows.size(), Cols});
    for (std::size_t r = 0; r < rRows.size(); ++r)
        for (std::size_t c = 0; c < Cols; ++c)
            out.As<std::int64_t>()[r * Cols + c] = rRows[r].mVertices[c];
    return out;
}

// The side channel of a sampled NURBS mesh: per patch its degrees, knot
// vectors, control net, weights and field control values; the patch topology;
// each element cell's patch and knot span, each boundary cell's patch.
NurbsInfo mf_nurbs_info(const MfNurbs& rN, const std::vector<double>& rWeights,
                        const std::vector<double>& rXyz, std::size_t SpaceDim,
                        const std::vector<std::string>& rNames,
                        const std::vector<std::vector<double>>& rTables,
                        const std::vector<std::size_t>& rComponents,
                        const std::vector<MfNurbsElement>& rElements,
                        const std::vector<std::int64_t>& rBdrPatch) {
    NurbsInfo info;
    for (std::size_t p = 0; p < rN.mPatches.size(); ++p) {
        NurbsPatch patch;
        for (const MfKnotVector& kv : rN.mCompr[p]) {
            patch.mDegrees.push_back(kv.mOrder);
            patch.mKnots.push_back(kv.mKnots);
        }
        patch.mControlPoints = mf_nurbs_gather(rN, p, rXyz, SpaceDim);
        NDArray w = mf_nurbs_gather(rN, p, rWeights, 1);
        w.Reshape({w.Size()});
        patch.mWeights = std::move(w);
        for (std::size_t k = 0; k < rTables.size(); ++k)
            patch.mFields.push_back(mf_nurbs_gather(rN, p, rTables[k], rComponents[k]));
        info.mPatches.push_back(std::move(patch));
    }
    info.mFieldNames = rNames;
    const auto d = static_cast<std::size_t>(rN.mDim);
    NurbsTopology& t = info.mTopology;
    t.mDimension = rN.mDim;
    t.mNumVertices = static_cast<std::int64_t>(rN.mNumTopoVertices);
    t.mPatchVertices = mf_nurbs_rows(rN.mPatches, std::size_t{1} << d);
    t.mBoundaryVertices = mf_nurbs_rows(rN.mBPatches, std::size_t{1} << (d - 1));
    t.mPatchAttributes = NDArray(DType::Int64, {rN.mPatches.size()});
    for (std::size_t p = 0; p < rN.mPatches.size(); ++p)
        t.mPatchAttributes.As<std::int64_t>()[p] = rN.mPatches[p].mAttribute;
    t.mBoundaryAttributes = NDArray(DType::Int64, {rN.mBPatches.size()});
    for (std::size_t b = 0; b < rN.mBPatches.size(); ++b)
        t.mBoundaryAttributes.As<std::int64_t>()[b] = rN.mBPatches[b].mAttribute;
    t.mEdges = NDArray(DType::Int64, {rN.mEdgeRows.size(), 3});
    for (std::size_t e = 0; e < rN.mEdgeRows.size(); ++e)
        for (std::size_t c = 0; c < 3; ++c)
            t.mEdges.As<std::int64_t>()[e * 3 + c] = rN.mEdgeRows[e][c];
    info.mCellPatch = NDArray(DType::Int64, {rElements.size()});
    info.mCellSpan = NDArray(DType::Int64, {rElements.size(), 3});
    for (std::size_t e = 0; e < rElements.size(); ++e) {
        info.mCellPatch.As<std::int64_t>()[e] = static_cast<std::int64_t>(rElements[e].mPatch);
        for (std::size_t c = 0; c < 3; ++c)
            info.mCellSpan.As<std::int64_t>()[e * 3 + c] = rElements[e].mSpan[c];
    }
    info.mBoundaryCellPatch = NDArray(DType::Int64, {rBdrPatch.size()});
    std::copy(rBdrPatch.begin(), rBdrPatch.end(), info.mBoundaryCellPatch.As<std::int64_t>());
    if (rN.mNcPatch) {
        NurbsPatchTopology pt;
        const std::size_t cols = rN.mDim == 3 ? 7 : 4;
        pt.mVertexToKnotSpan = NDArray(DType::Int64, {rN.mVertexToKnotSpan.size(), cols});
        for (std::size_t i = 0; i < rN.mVertexToKnotSpan.size(); ++i)
            for (std::size_t c = 0; c < cols; ++c)
                pt.mVertexToKnotSpan.As<std::int64_t>()[i * cols + c] = rN.mVertexToKnotSpan[i][c];
        if (!rN.mNcCoords.empty() && rN.mNcSpaceDim > 0) {
            const auto sd = static_cast<std::size_t>(rN.mNcSpaceDim);
            pt.mCoordinates = NDArray(DType::Float64, {rN.mNcCoords.size() / sd, sd});
            std::copy(rN.mNcCoords.begin(), rN.mNcCoords.end(), pt.mCoordinates.As<double>());
        }
        info.mPatchTopology = std::move(pt);
    }
    return info;
}

// A NURBS mesh as its knot-span elements: VTK Lagrange cells (or linear and
// quadratic ones) of the highest knot-vector order, their nodes the rational
// patch geometry at the cell's lattice; NURBS grid functions on the mesh's own
// space the same way, element-wise ones as cell data. `rGfs` are parsed and
// already sorted into those two kinds; `pInfo`, when given, gets the patches.
Mesh mf_sample_nurbs(const MfNurbs& rN, const std::vector<MfGridData>& rGfs,
                     const std::string& rPath, NurbsInfo* pInfo) {
    const std::vector<MfNurbsElement> elements = rN.Elements();
    std::vector<double> weights, xyz;
    int sdim = 0;
    rN.ControlPoints(weights, xyz, sdim);
    int order = 1;
    for (const auto& row : rN.mCompr)
        for (const MfKnotVector& kv : row)
            order = std::max(order, kv.mOrder);
    std::vector<std::vector<double>> tables;  // NURBS grid functions, dof-major
    std::vector<std::string> names;
    std::vector<std::size_t> components = {static_cast<std::size_t>(sdim)};
    const auto ndofs = static_cast<std::size_t>(rN.NumDofs());
    for (const MfGridData& g : rGfs) {
        if (g.mSpace.mKind != MfSpace::Nurbs)
            continue;
        const auto vdim = static_cast<std::size_t>(g.mSpace.mVDim);
        std::vector<double> t(ndofs * vdim);
        for (std::size_t d = 0; d < ndofs; ++d)
            for (std::size_t c = 0; c < vdim; ++c)
                t[d * vdim + c] = mf_value(g.mValues, g.mSpace, ndofs, d, c);
        tables.push_back(std::move(t));
        names.push_back(g.mName);
        components.push_back(vdim);
    }
    MfFile f;
    f.mDim = rN.mDim;
    f.mSpaceDim = sdim;
    f.mNumVertices = static_cast<std::size_t>(rN.NumVertices());
    for (const MfNurbsElement& el : elements)
        f.mElements.push_back(el.mElement);
    std::vector<std::int64_t> bdr_patch;
    f.mBoundary = rN.Boundary(&bdr_patch);

    const lagrange::Shape shape = mf_shape(mf_nurbs_geom(rN.mDim));
    std::vector<std::array<double, 3>> refs;
    for (const auto& ijk : lagrange::vtk_lattice(shape, order))
        refs.push_back({static_cast<double>(ijk[0]) / order, static_cast<double>(ijk[1]) / order,
                        static_cast<double>(ijk[2]) / order});
    std::vector<const std::vector<double>*> nurbs_tables;  // the coordinates, then each field
    nurbs_tables.push_back(&xyz);
    for (const auto& t : tables)
        nurbs_tables.push_back(&t);

    MfPart part;
    part.mpF = &f;
    for (const MfGridData& g : rGfs)
        part.mGfs.push_back(&g);
    part.mGlobal.resize(f.mNumVertices);
    for (std::size_t v = 0; v < f.mNumVertices; ++v)
        part.mGlobal[v] = static_cast<std::int64_t>(v);
    part.mEvalComponents = components;
    part.mEval = [&](std::size_t E, std::vector<std::vector<double>>& rOut) {
        rOut.resize(nurbs_tables.size());
        for (std::size_t k = 0; k < nurbs_tables.size(); ++k)
            rN.Evaluate(weights, *nurbs_tables[k], components[k], elements[E], refs, rOut[k]);
    };
    Mesh mesh = mf_read_parts({part}, f.mNumVertices, order, false, rPath);
    if (!rN.mHangingVertices.empty()) {
        const std::size_t npts = mesh.NumPoints();
        NDArray flags = NDArray::Uninit(DType::Int64, {npts, std::size_t{1}});
        auto* dst = flags.As<std::int64_t>();
        std::fill(dst, dst + npts, std::int64_t{0});
        for (std::int64_t v : rN.mHangingVertices)
            if (v >= 0 && static_cast<std::size_t>(v) < npts)
                dst[static_cast<std::size_t>(v)] = 1;
        mesh.AddPointData("refine:hanging", std::move(flags));
    }
    if (pInfo)
        *pInfo = mf_nurbs_info(rN, weights, xyz, static_cast<std::size_t>(sdim), names, tables,
                               std::vector<std::size_t>(components.begin() + 1, components.end()),
                               elements, bdr_patch);
    return mesh;
}

// The grid functions a NURBS mesh reads with it: NURBS ones on its own space
// and element-wise ones; any other is skipped with a warning.
Mesh mf_read_nurbs(const MfNurbs& rN, const std::vector<MfemGridFunction>& rGridFunctions,
                   const std::string& rPath, NurbsInfo* pInfo) {
    std::vector<MfGridData> gfs;
    const auto ndofs = static_cast<std::size_t>(rN.NumDofs());
    for (const MfemGridFunction& gf : rGridFunctions) {
        MfGridData g = mf_parse_gf(gf);
        const auto vdim = static_cast<std::size_t>(g.mSpace.mVDim);
        if ((g.mSpace.mKind == MfSpace::Nurbs && g.mValues.size() == ndofs * vdim) ||
            ((g.mSpace.mKind == MfSpace::L2 || g.mSpace.mKind == MfSpace::L2T1) &&
             g.mSpace.mOrder == 0)) {
            gfs.push_back(std::move(g));
        } else {
            log::warn(
                "MFEM grid function '{}': the '{}' space is not the NURBS mesh's own nor "
                "element-wise; skipped",
                gf.mPath, g.mSpace.mCollection);
        }
    }
    return mf_sample_nurbs(rN, gfs, rPath, pInfo);
}

// `<prefix>.NNNNNN`: the rank a parallel-mesh file name carries, or -1.
std::int64_t mf_rank_suffix(const std::string& rPath, std::string& rPrefix) {
    const std::size_t dot = rPath.rfind('.');
    if (dot == std::string::npos || rPath.size() - dot != 7)
        return -1;
    std::int64_t rank = 0;
    for (std::size_t k = dot + 1; k < rPath.size(); ++k) {
        if (rPath[k] < '0' || rPath[k] > '9')
            return -1;
        rank = 10 * rank + (rPath[k] - '0');
    }
    rPrefix = rPath.substr(0, dot + 1);
    return rank;
}

std::string mf_rank_path(const std::string& rPrefix, std::int64_t Rank) {
    std::string digits = std::to_string(Rank);
    if (digits.size() < 6)
        digits.insert(0, 6 - digits.size(), '0');
    return rPrefix + digits;
}

// Whether `rPath` is `<prefix>.NNNNNN` beside rank files 000000 and 000001:
// one rank of a parallel mesh as ParMesh::Save writes it.
bool mf_rank_siblings(const std::string& rPath) {
    std::string prefix;
    if (mf_rank_suffix(rPath, prefix) < 0)
        return false;
    std::error_code ec;
    return std::filesystem::exists(mf_rank_path(prefix, 0), ec) &&
           std::filesystem::exists(mf_rank_path(prefix, 1), ec);
}

// A parallel mesh: every rank file beside `rPath` (or the one piece asked for).
// With communication groups (ParMesh::ParPrint) the ranks' shared vertices are
// merged by group; without them (ParMesh::Save, the files GLVis reads) every
// rank is a serial mesh whose boundary also lists its faces on other ranks:
// boundary vertices at identical coordinates are merged, and a boundary face
// two ranks list is dropped.
Mesh mf_read_parallel(const std::string& rPath, const MfFile& rFirst,
                      const std::vector<MfemGridFunction>& rGridFunctions,
                      const ReadOptions& rOptions) {
    namespace fs = std::filesystem;
    std::string prefix;
    std::vector<std::string> paths;
    if (mf_rank_suffix(rPath, prefix) >= 0) {
        std::error_code ec;
        for (std::int64_t r = 0; fs::exists(mf_rank_path(prefix, r), ec); ++r)
            paths.push_back(mf_rank_path(prefix, r));
    }
    if (paths.empty()) {
        log::warn(
            "MFEM mesh: '{}' is one rank of a parallel mesh, not named <prefix>.NNNNNN "
            "beside its siblings; reading that rank alone",
            rPath);
        paths = {rPath};
    }
    if (paths.size() == 1 && !rFirst.mParallel)
        paths = {rPath};
    std::vector<std::size_t> selected;
    if (rOptions.mPieceSet) {
        if (rOptions.mPiece < 0 || static_cast<std::size_t>(rOptions.mPiece) >= paths.size())
            throw ReadError("MFEM mesh: piece " + std::to_string(rOptions.mPiece) +
                            " is out of range: " + rPath + " has " + std::to_string(paths.size()) +
                            " ranks");
        selected = {static_cast<std::size_t>(rOptions.mPiece)};
    } else {
        for (std::size_t r = 0; r < paths.size(); ++r)
            selected.push_back(r);
    }
    std::vector<MfFile> files;
    for (std::size_t r : selected) {
        files.push_back(paths[r] == rPath ? rFirst : mf_parse(paths[r]));
        MfFile& f = files.back();
        if (f.mParallel && paths.size() > 1 && f.mRank != static_cast<std::int64_t>(r))
            throw ReadError("MFEM mesh: " + paths[r] + " holds rank " + std::to_string(f.mRank));
        if (!f.mParallel)
            f.mRank = static_cast<std::int64_t>(r);
    }

    bool groups = true;
    for (const MfFile& f : files)
        groups = groups && f.mParallel;
    std::vector<MfPart> parts(files.size());
    bool pyramid = false, corners = false;
    int order = 1;
    for (std::size_t q = 0; q < files.size(); ++q) {
        const MfFile& f = files[q];
        MfPart& part = parts[q];
        part.mpF = &f;
        const std::size_t sdim = static_cast<std::size_t>(f.mSpaceDim);
        if (f.mHasNodes) {
            const MfSpace& s = f.mNodesSpace;
            if (s.mKind == MfSpace::L2T1 || s.mKind == MfSpace::L2 || s.mKind == MfSpace::Other)
                throw ReadError("MFEM mesh: nodes in '" + s.mCollection +
                                "' are not supported in a parallel mesh");
            const std::size_t ndofs = f.mNodes.size() / static_cast<std::size_t>(s.mVDim);
            if (ndofs < f.mNumVertices)
                throw ReadError("MFEM mesh: the nodes of " + paths[selected[q]] + " have " +
                                std::to_string(ndofs) + " dofs for " +
                                std::to_string(f.mNumVertices) + " vertices");
            part.mVertexXyz.resize(f.mNumVertices * sdim);
            for (std::size_t v = 0; v < f.mNumVertices; ++v)
                for (std::size_t c = 0; c < sdim; ++c)
                    part.mVertexXyz[v * sdim + c] = mf_value(f.mNodes, s, ndofs, v, c);
            part.mNodesH1 = s.mKind == MfSpace::H1;
            corners = corners || s.mKind == MfSpace::H1Other;
            if (part.mNodesH1)
                order = std::max(order, s.mOrder);
        } else {
            part.mVertexXyz = f.mCoords;
        }
        for (const MfElement& el : f.mElements)
            pyramid = pyramid || el.mGeom == 7;
    }

    // Output vertices. With communication groups (ParPrint), a shared vertex by
    // (its group's ranks, its place in the group's list: every rank of a group
    // lists its vertices in the same order). Without them (ParMesh::Save), a
    // boundary vertex (any vertex of a 1-D mesh) is merged with the one at the
    // same position, to 1e-9 of the mesh's extent: ranks compute curved nodes
    // from their own elements, so they agree to rounding only. Every other
    // vertex is its own.
    std::size_t sdim_all = static_cast<std::size_t>(files[0].mSpaceDim);
    double extent = 0.0;
    {
        std::vector<double> lo(sdim_all, std::numeric_limits<double>::max()),
            hi(sdim_all, std::numeric_limits<double>::lowest());
        for (const MfPart& part : parts)
            for (std::size_t k = 0; k < part.mVertexXyz.size(); ++k) {
                lo[k % sdim_all] = std::min(lo[k % sdim_all], part.mVertexXyz[k]);
                hi[k % sdim_all] = std::max(hi[k % sdim_all], part.mVertexXyz[k]);
            }
        for (std::size_t c = 0; c < sdim_all; ++c)
            extent = std::max(extent, hi[c] - lo[c]);
    }
    const double tol = std::max(extent, 1.0) * 1e-9;
    std::map<std::vector<std::int64_t>, std::vector<std::int64_t>> buckets;
    std::vector<std::vector<double>> global_xyz;
    std::map<std::pair<std::vector<std::int64_t>, std::size_t>, std::int64_t> by_group;
    std::int64_t nglobal = 0;
    for (std::size_t q = 0; q < files.size(); ++q) {
        const MfFile& f = files[q];
        MfPart& part = parts[q];
        part.mGlobal.assign(f.mNumVertices, -1);
        const std::size_t sdim = static_cast<std::size_t>(f.mSpaceDim);
        std::vector<bool> candidate(f.mNumVertices, f.mDim == 1 && !groups);
        if (groups) {
            for (std::size_t g = 1; g < f.mGroupVertices.size(); ++g)
                for (std::size_t k = 0; k < f.mGroupVertices[g].size(); ++k) {
                    const std::int64_t v = f.mGroupVertices[g][k];
                    if (v < 0 || static_cast<std::size_t>(v) >= f.mNumVertices)
                        throw ReadError("MFEM mesh: shared vertex " + std::to_string(v) +
                                        " out of range in " + paths[selected[q]]);
                    const auto [it, fresh] =
                        by_group.emplace(std::make_pair(f.mGroups[g], k), nglobal);
                    if (fresh) {
                        ++nglobal;
                        global_xyz.emplace_back();
                    }
                    part.mGlobal[static_cast<std::size_t>(v)] = it->second;
                }
        } else if (f.mNonConforming) {
            // a non-conforming rank (ParPrint): the vertices its ghosts share
            for (std::int64_t v : f.mInterface)
                candidate[static_cast<std::size_t>(v)] = true;
        } else {
            for (const MfElement& b : f.mBoundary)
                for (std::int64_t v : b.mVertices)
                    candidate[static_cast<std::size_t>(v)] = true;
        }
        for (std::size_t v = 0; v < f.mNumVertices; ++v) {
            if (!candidate[v])
                continue;
            const double* x = part.mVertexXyz.data() + v * sdim;
            std::vector<std::int64_t> cell(sdim);
            for (std::size_t c = 0; c < sdim; ++c)
                cell[c] = static_cast<std::int64_t>(std::floor(x[c] / tol));
            // Search the 3^sdim neighbouring buckets for a vertex within tol.
            std::int64_t match = -1;
            std::vector<std::int64_t> probe(sdim);
            const std::size_t combos = sdim == 1 ? 3 : (sdim == 2 ? 9 : 27);
            for (std::size_t m = 0; m < combos && match < 0; ++m) {
                std::size_t code = m;
                for (std::size_t c = 0; c < sdim; ++c) {
                    probe[c] = cell[c] + static_cast<std::int64_t>(code % 3) - 1;
                    code /= 3;
                }
                const auto it = buckets.find(probe);
                if (it == buckets.end())
                    continue;
                for (std::int64_t g : it->second) {
                    bool close = true;
                    for (std::size_t c = 0; c < sdim; ++c)
                        close = close &&
                                std::fabs(global_xyz[static_cast<std::size_t>(g)][c] - x[c]) <= tol;
                    if (close) {
                        match = g;
                        break;
                    }
                }
            }
            if (match < 0) {
                match = nglobal++;
                global_xyz.emplace_back(x, x + sdim);
                buckets[cell].push_back(match);
            }
            part.mGlobal[v] = match;
        }
        for (std::int64_t& g : part.mGlobal)
            if (g < 0) {
                g = nglobal++;
                global_xyz.emplace_back();
            }
    }
    // Without groups, a boundary face two ranks list is their interface.
    if (!groups && files.size() > 1) {
        std::map<std::vector<std::int64_t>, std::set<std::size_t>> owners;
        const auto key_of = [&](std::size_t Q, const MfElement& rB) {
            std::vector<std::int64_t> key;
            key.reserve(rB.mVertices.size());
            for (std::int64_t v : rB.mVertices)
                key.push_back(parts[Q].mGlobal[static_cast<std::size_t>(v)]);
            std::sort(key.begin(), key.end());
            return key;
        };
        for (std::size_t q = 0; q < files.size(); ++q)
            for (const MfElement& b : files[q].mBoundary)
                owners[key_of(q, b)].insert(q);
        std::size_t dropped = 0;
        for (std::size_t q = 0; q < files.size(); ++q) {
            std::vector<MfElement> kept;
            for (MfElement& b : files[q].mBoundary) {
                if (owners[key_of(q, b)].size() > 1)
                    ++dropped;
                else
                    kept.push_back(std::move(b));
            }
            files[q].mBoundary = std::move(kept);
        }
        if (dropped)
            log::debug("MFEM mesh: {} rank-interface boundary element(s) of {} dropped", dropped,
                       rPath);
    }
    if (corners)
        log::warn("MFEM mesh: nodes of {} that are not nodal H1 are read at the vertices only",
                  rPath);

    // Grid functions: each rank its own `<name>.NNNNNN`.
    std::vector<std::vector<MfGridData>> gdata(files.size());
    std::vector<std::string> gf_names;
    for (const MfemGridFunction& g : rGridFunctions) {
        std::string gprefix;
        if (mf_rank_suffix(g.mPath, gprefix) < 0)
            throw ReadError("MFEM grid function '" + g.mPath +
                            "': a parallel mesh's grid function is named by one of its rank "
                            "files, <name>.NNNNNN");
        std::vector<MfGridData> per_rank;
        per_rank.reserve(files.size());
        for (const auto& file : files)
            per_rank.push_back(mf_parse_gf({g.mName, mf_rank_path(gprefix, file.mRank)}));
        const MfSpace& s = per_rank[0].mSpace;
        const bool h1 = s.mKind == MfSpace::H1;
        const bool l2p0 = (s.mKind == MfSpace::L2 || s.mKind == MfSpace::L2T1) && s.mOrder == 0;
        if (!h1 && !l2p0) {
            log::warn("MFEM grid function '{}': the '{}' space is not supported; skipped", g.mPath,
                      s.mCollection);
            continue;
        }
        if (h1 && s.mOrder >= 2 && pyramid) {
            log::warn(
                "MFEM grid function '{}': an order-{} field on this mesh is not supported; "
                "skipped",
                g.mPath, s.mOrder);
            continue;
        }
        if (h1)
            order = std::max(order, s.mOrder);
        for (std::size_t q = 0; q < files.size(); ++q)
            gdata[q].push_back(std::move(per_rank[q]));
    }
    if (pyramid && order >= 2) {
        log::warn(
            "MFEM mesh: '{}' has pyramids, which meshio++ holds at order 1 only; reading "
            "the vertices",
            rPath);
        order = 1;
        for (MfPart& part : parts)
            part.mNodesH1 = false;
    }
    for (std::size_t q = 0; q < files.size(); ++q)
        for (const MfGridData& g : gdata[q])
            parts[q].mGfs.push_back(&g);
    return mf_read_parts(parts, static_cast<std::size_t>(nglobal), order, true, rPath);
}

Mesh mf_read_mfem(const std::string& rPath, const std::vector<MfemGridFunction>& rGridFunctions,
                  const ReadOptions& rOptions, NurbsInfo* pInfo) {
    MfFile f = mf_parse(rPath);
    if (f.mpNurbs) {
        if (rOptions.mPieceSet && rOptions.mPiece != 0)
            throw ReadError("MFEM mesh: " + rPath + " is not parallel; its only piece is 0");
        return mf_read_nurbs(*f.mpNurbs, rGridFunctions, rPath, pInfo);
    }
    if (f.mParallel || mf_rank_siblings(rPath))
        return mf_read_parallel(rPath, f, rGridFunctions, rOptions);
    if (rOptions.mPieceSet && rOptions.mPiece != 0)
        throw ReadError("MFEM mesh: " + rPath + " is not parallel; its only piece is 0");
    const auto& geoms = mf_geoms();
    const int dim = f.mDim;
    const std::size_t nv = f.mNumVertices;

    // --- the nodes space ---------------------------------------------------------
    enum class Coords { Vertices, H1, Corners, Discontinuous } coords = Coords::Vertices;
    int mesh_order = 1;
    std::size_t node_dofs = 0;
    const int sdim = f.mSpaceDim;
    // MFEM's serendipity elements are quadrilaterals
    bool serendipity_ok = dim == 2;
    for (const MfElement& el : f.mElements)
        serendipity_ok = serendipity_ok && el.mGeom == 3;
    if (f.mHasNodes && f.mNodesSpace.mPoints == MfSpace::Serendipity && !serendipity_ok)
        f.mNodesSpace.mKind = MfSpace::H1Other;
    if (f.mHasNodes) {
        const MfSpace& s = f.mNodesSpace;
        if (f.mNodes.size() % static_cast<std::size_t>(s.mVDim) != 0)
            throw ReadError("MFEM mesh: the nodes of " + rPath + " hold " +
                            std::to_string(f.mNodes.size()) + " values, not a multiple of VDim " +
                            std::to_string(s.mVDim));
        node_dofs = f.mNodes.size() / static_cast<std::size_t>(s.mVDim);
        if (s.mKind == MfSpace::H1) {
            coords = Coords::H1;
            mesh_order = s.mOrder;
        } else if (s.mKind == MfSpace::H1Other) {
            coords = Coords::Corners;
            log::warn(
                "MFEM mesh: nodes in '{}' (order {}) are read at the vertices only: only "
                "nodal H1 spaces (Gauss-Lobatto or equispaced) are read as curved cells",
                s.mCollection, s.mOrder);
        } else if (s.mKind == MfSpace::L2T1 && s.mOrder == 1) {
            coords = Coords::Discontinuous;
        } else {
            throw ReadError("MFEM mesh: nodes in '" + s.mCollection + "' are not supported");
        }
        if (coords != Coords::Discontinuous && node_dofs < nv)
            throw ReadError("MFEM mesh: the nodes of " + rPath + " have " +
                            std::to_string(node_dofs) + " dofs for " + std::to_string(nv) +
                            " vertices");
    }
    bool has_pyramid = false;
    for (const MfElement& el : f.mElements)
        has_pyramid = has_pyramid || el.mGeom == 7;

    // --- grid functions -------------------------------------------------------------
    std::vector<MfGridData> gfs;
    for (const MfemGridFunction& g : rGridFunctions) {
        MfGridData data = mf_parse_gf(g);
        const MfSpace& s = data.mSpace;
        const bool h1 = s.mKind == MfSpace::H1;
        const bool l2p0 = (s.mKind == MfSpace::L2 || s.mKind == MfSpace::L2T1) && s.mOrder == 0;
        if (!h1 && !l2p0) {
            log::warn("MFEM grid function '{}': the '{}' space is not supported; skipped", g.mPath,
                      s.mCollection);
            continue;
        }
        if (h1 && s.mPoints == MfSpace::Serendipity && !serendipity_ok) {
            log::warn(
                "MFEM grid function '{}': serendipity fields are read on quadrilateral meshes "
                "only; skipped",
                g.mPath);
            continue;
        }
        if (h1 && s.mOrder >= 2 && (coords == Coords::Discontinuous || has_pyramid)) {
            log::warn(
                "MFEM grid function '{}': an order-{} field on this mesh is not supported; "
                "skipped",
                g.mPath, s.mOrder);
            continue;
        }
        gfs.push_back(std::move(data));
    }
    int order = coords == Coords::Discontinuous ? 1 : mesh_order;
    for (const MfGridData& g : gfs)
        if (g.mSpace.mKind == MfSpace::H1)
            order = std::max(order, g.mSpace.mOrder);
    if (order >= 2 && has_pyramid) {
        log::warn(
            "MFEM mesh: '{}' has pyramids, which meshio++ holds at order 1 only; reading "
            "the vertices",
            rPath);
        order = 1;
        if (coords == Coords::H1 && mesh_order >= 2)
            coords = Coords::Corners;
    }
    const std::size_t pdim = static_cast<std::size_t>(sdim);
    // Vertex coordinates first.
    std::vector<double> vxyz(nv * pdim, 0.0);
    if (coords == Coords::Vertices) {
        vxyz = f.mCoords;
    } else if (coords == Coords::H1 || coords == Coords::Corners) {
        for (std::size_t v = 0; v < nv; ++v)
            for (std::size_t c = 0; c < pdim; ++c)
                vxyz[v * pdim + c] = mf_value(f.mNodes, f.mNodesSpace, node_dofs, v, c);
    }
    // Bernstein and serendipity coefficients are no nodal values: every order
    // of them goes through the interpolating reader.
    const auto modal = [](const MfSpace& rS) {
        return rS.mKind == MfSpace::H1 &&
               (rS.mPoints == MfSpace::Bernstein || rS.mPoints == MfSpace::Serendipity);
    };
    bool any_modal = coords == Coords::H1 && modal(f.mNodesSpace);
    for (const MfGridData& g : gfs)
        any_modal = any_modal || modal(g.mSpace);
    if (order >= 3 || (order == 2 && any_modal))
        return mf_read_high_order(f, gfs, coords == Coords::H1, vxyz, order, rPath);
    if (order == 2)
        for (const MfElement& el : f.mElements)
            if (el.mGeom == 0 || geoms[static_cast<std::size_t>(el.mGeom)].mDim != dim)
                throw ReadError("MFEM mesh: element of geometry " + std::to_string(el.mGeom) +
                                " in a " + std::to_string(dim) + "-D mesh (line " +
                                std::to_string(el.mLine) + ")");

    // --- numbering and points ---------------------------------------------------
    MfNumbering numbering;
    if (order == 2) {
        numbering = mf_number(f.mElements, dim, nv);
    } else {
        numbering.mNumVertices = nv;
        for (std::size_t v = 0; v < nv; ++v)
            numbering.mNodeKeys.push_back({static_cast<std::int64_t>(v)});
    }
    if (coords == Coords::H1 && mesh_order == 2 && node_dofs != numbering.Size())
        throw ReadError("MFEM mesh: the order-2 nodes of " + rPath + " have " +
                        std::to_string(node_dofs) + " dofs; the mesh numbers " +
                        std::to_string(numbering.Size()));

    Mesh mesh;
    // In the discontinuous case every element (and boundary element) gets its
    // own points; `point_vertex` records the MFEM vertex each point stands for.
    std::vector<std::int64_t> point_vertex;
    std::vector<MfKey> point_keys;  // continuous case: the dof keys
    NDArray points;
    // Per element: the point of each MFEM local vertex (discontinuous case).
    std::vector<std::vector<std::int64_t>> dg_points;
    if (coords == Coords::Discontinuous) {
        static const int quad_lex[4] = {0, 1, 3, 2};
        static const int hex_lex[8] = {0, 1, 3, 2, 4, 5, 7, 6};
        std::vector<double> xyz;
        std::size_t offset = 0;
        for (const MfElement& el : f.mElements) {
            const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
            if (el.mGeom != 1 && el.mGeom != 2 && el.mGeom != 3 && el.mGeom != 4 && el.mGeom != 5)
                throw ReadError("MFEM mesh: discontinuous nodes on geometry " +
                                std::to_string(el.mGeom) + " are not supported");
            std::vector<std::int64_t> pts;
            for (std::size_t j = 0; j < g.mNumVertices; ++j) {
                const std::size_t local =
                    el.mGeom == 3 ? static_cast<std::size_t>(quad_lex[j])
                                  : (el.mGeom == 5 ? static_cast<std::size_t>(hex_lex[j]) : j);
                if (offset + local >= node_dofs)
                    throw ReadError("MFEM mesh: the discontinuous nodes of " + rPath +
                                    " are too few for its elements");
                pts.push_back(static_cast<std::int64_t>(point_vertex.size()));
                point_vertex.push_back(el.mVertices[j]);
                for (std::size_t c = 0; c < pdim; ++c)
                    xyz.push_back(mf_value(f.mNodes, f.mNodesSpace, node_dofs, offset + local, c));
            }
            offset += g.mNumVertices;
            dg_points.push_back(std::move(pts));
        }
        if (offset != node_dofs)
            throw ReadError("MFEM mesh: the discontinuous nodes of " + rPath + " have " +
                            std::to_string(node_dofs) + " dofs; the elements need " +
                            std::to_string(offset));
        points = NDArray(DType::Float64, {point_vertex.size(), pdim});
        std::copy(xyz.begin(), xyz.end(), points.As<double>());
    } else {
        const std::size_t n = numbering.Size();
        points = NDArray(DType::Float64, {n, pdim});
        double* p = points.As<double>();
        for (std::size_t k = 0; k < n; ++k) {
            for (std::size_t c = 0; c < pdim; ++c) {
                if (coords == Coords::H1 && mesh_order == 2) {
                    p[k * pdim + c] = mf_value(f.mNodes, f.mNodesSpace, node_dofs, k, c);
                } else {
                    double sum = 0;
                    for (std::int64_t v : numbering.mNodeKeys[k])
                        sum += vxyz[static_cast<std::size_t>(v) * pdim + c];
                    p[k * pdim + c] = sum / static_cast<double>(numbering.mNodeKeys[k].size());
                }
            }
        }
        point_keys = numbering.mNodeKeys;
    }
    const std::size_t npts =
        coords == Coords::Discontinuous ? point_vertex.size() : numbering.Size();
    mesh.AssignPoints(std::move(points));

    // --- cells --------------------------------------------------------------------
    // Elements then boundary elements, one block per type in order of first
    // appearance within each group.
    struct Cell {
        std::size_t mSource;  // index into elements or boundary
        bool mBoundary;
    };
    std::vector<std::pair<std::string, std::vector<Cell>>> blocks;
    auto type_of = [&](const MfElement& el) {
        const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
        return std::string(order == 2 ? g.mQuadratic : g.mLinear);
    };
    auto add_group = [&](const std::vector<MfElement>& rList, bool Boundary) {
        std::map<std::string, std::size_t> index;
        for (std::size_t k = 0; k < rList.size(); ++k) {
            const std::string t = type_of(rList[k]);
            auto [it, fresh] = index.emplace(t, blocks.size());
            if (fresh)
                blocks.push_back({t, {}});
            blocks[it->second].second.push_back({k, Boundary});
        }
    };
    add_group(f.mElements, false);

    // Discontinuous case: a boundary element takes the points of an element
    // that holds all its vertices.
    std::unordered_map<std::int64_t, std::vector<std::size_t>> vertex_elements;
    if (coords == Coords::Discontinuous)
        for (std::size_t e = 0; e < f.mElements.size(); ++e)
            for (std::int64_t v : f.mElements[e].mVertices)
                vertex_elements[v].push_back(e);
    std::vector<MfElement> boundary;
    std::vector<std::vector<std::int64_t>> boundary_dg;
    std::size_t orphan_boundary = 0;
    for (const MfElement& b : f.mBoundary) {
        if (coords == Coords::Discontinuous) {
            std::vector<std::int64_t> pts;
            const auto it = vertex_elements.find(b.mVertices[0]);
            if (it != vertex_elements.end()) {
                for (std::size_t e : it->second) {
                    const MfElement& el = f.mElements[e];
                    pts.clear();
                    for (std::int64_t v : b.mVertices) {
                        const auto pos = std::find(el.mVertices.begin(), el.mVertices.end(), v);
                        if (pos == el.mVertices.end())
                            break;
                        pts.push_back(
                            dg_points[e][static_cast<std::size_t>(pos - el.mVertices.begin())]);
                    }
                    if (pts.size() == b.mVertices.size())
                        break;
                }
            }
            if (pts.size() != b.mVertices.size()) {
                ++orphan_boundary;
                continue;
            }
            boundary_dg.push_back(std::move(pts));
        }
        boundary.push_back(b);
    }
    if (orphan_boundary)
        log::warn("MFEM mesh: {} boundary element(s) lie on no element; dropped", orphan_boundary);
    add_group(boundary, true);

    std::size_t unresolved = 0;
    std::vector<NDArray> attr_blocks;
    std::vector<std::int64_t> cell_attr;
    std::vector<bool> cell_is_boundary;
    std::vector<std::size_t> element_cell(f.mElements.size());
    std::size_t global = 0;
    for (const auto& [type, members] : blocks) {
        const std::size_t k =
            static_cast<std::size_t>(cell_type_num_nodes(cell_type_from_name(type)));
        NDArray conn(DType::Int64, {members.size(), k});
        NDArray attrs(DType::Int64, {members.size()});
        std::int64_t* c = conn.As<std::int64_t>();
        for (std::size_t r = 0; r < members.size(); ++r) {
            const Cell& cell = members[r];
            const MfElement& el =
                cell.mBoundary ? boundary[cell.mSource] : f.mElements[cell.mSource];
            const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
            // Corners in meshio++ order.
            std::vector<std::int64_t> corner(g.mNumVertices);
            for (std::size_t j = 0; j < g.mNumVertices; ++j) {
                const std::size_t src = mf_vtk_corner(el.mGeom, j);
                corner[j] = el.mVertices[src];
                if (coords == Coords::Discontinuous) {
                    const auto& own =
                        cell.mBoundary ? boundary_dg[cell.mSource] : dg_points[cell.mSource];
                    c[r * k + j] = own[src];
                } else {
                    c[r * k + j] = el.mVertices[src];
                }
            }
            const auto& slots = mf_slots(type);
            const std::int64_t element =
                cell.mBoundary ? -1 : static_cast<std::int64_t>(cell.mSource);
            for (std::size_t s = 0; s < slots.size(); ++s) {
                std::vector<std::int64_t> sv;
                for (int q : slots[s])
                    sv.push_back(corner[static_cast<std::size_t>(q)]);
                std::int64_t dof = mf_slot_dof(numbering, dim, sv, g.mNumVertices, element);
                if (dof < 0) {
                    ++unresolved;
                    dof = sv[0];
                }
                c[r * k + g.mNumVertices + s] = dof;
            }
            attrs.As<std::int64_t>()[r] = el.mAttribute;
            cell_attr.push_back(el.mAttribute);
            cell_is_boundary.push_back(cell.mBoundary);
            if (!cell.mBoundary)
                element_cell[cell.mSource] = global;
            ++global;
        }
        mesh.AddCellBlock(type, std::move(conn));
        attr_blocks.push_back(std::move(attrs));
    }
    if (unresolved)
        log::warn("MFEM mesh: {} boundary node(s) lie on no element edge or face", unresolved);
    if (!attr_blocks.empty())
        mesh.AddCellData("mfem:attribute", std::move(attr_blocks));

    // --- grid functions as data -------------------------------------------------
    for (const MfGridData& g : gfs) {
        const MfSpace& s = g.mSpace;
        const std::size_t vdim = static_cast<std::size_t>(s.mVDim);
        if (g.mValues.size() % vdim != 0)
            throw ReadError("MFEM grid function '" + g.mName +
                            "': " + std::to_string(g.mValues.size()) +
                            " values, not a multiple of VDim " + std::to_string(vdim));
        const std::size_t ndofs = g.mValues.size() / vdim;
        if (s.mKind == MfSpace::H1) {
            const std::size_t expect = s.mOrder == 2 ? numbering.Size() : nv;
            if (ndofs != expect)
                throw ReadError("MFEM grid function '" + g.mName + "' has " +
                                std::to_string(ndofs) + " dofs; the mesh has " +
                                std::to_string(expect) + " at order " + std::to_string(s.mOrder));
            NDArray data =
                vdim == 1 ? NDArray(DType::Float64, {npts}) : NDArray(DType::Float64, {npts, vdim});
            double* d = data.As<double>();
            for (std::size_t p = 0; p < npts; ++p) {
                for (std::size_t c = 0; c < vdim; ++c) {
                    if (coords == Coords::Discontinuous) {
                        d[p * vdim + c] = mf_value(g.mValues, s, ndofs,
                                                   static_cast<std::size_t>(point_vertex[p]), c);
                    } else if (s.mOrder == 2) {
                        d[p * vdim + c] = mf_value(g.mValues, s, ndofs, p, c);
                    } else {
                        double sum = 0;
                        for (std::int64_t v : point_keys[p])
                            sum += mf_value(g.mValues, s, ndofs, static_cast<std::size_t>(v), c);
                        d[p * vdim + c] = sum / static_cast<double>(point_keys[p].size());
                    }
                }
            }
            mesh.AddPointData(g.mName, std::move(data));
        } else {
            if (ndofs != f.mElements.size())
                throw ReadError("MFEM grid function '" + g.mName + "' has " +
                                std::to_string(ndofs) + " dofs for " +
                                std::to_string(f.mElements.size()) + " elements");
            std::vector<double> per_cell(global * vdim, std::numeric_limits<double>::quiet_NaN());
            for (std::size_t e = 0; e < f.mElements.size(); ++e)
                for (std::size_t c = 0; c < vdim; ++c)
                    per_cell[element_cell[e] * vdim + c] = mf_value(g.mValues, s, ndofs, e, c);
            std::vector<NDArray> out;
            std::size_t start = 0;
            for (const auto& [type, members] : blocks) {
                NDArray a = vdim == 1 ? NDArray(DType::Float64, {members.size()})
                                      : NDArray(DType::Float64, {members.size(), vdim});
                std::copy(
                    per_cell.begin() + static_cast<std::ptrdiff_t>(start * vdim),
                    per_cell.begin() + static_cast<std::ptrdiff_t>((start + members.size()) * vdim),
                    a.As<double>());
                start += members.size();
                out.push_back(std::move(a));
            }
            mesh.AddCellData(g.mName, std::move(out));
        }
    }

    // --- regions ----------------------------------------------------------------
    mf_add_regions(mesh, f, cell_attr, cell_is_boundary);
    return mesh;
}

}  // namespace detail::mfem_detail

using namespace detail::mfem_detail;

Mesh read_mfem(const std::string& rPath) {
    return read_mfem(rPath, {});
}

Mesh read_mfem(const std::string& rPath, const std::vector<MfemGridFunction>& rGridFunctions) {
    return read_mfem(rPath, rGridFunctions, ReadOptions{});
}

Mesh read_mfem(const std::string& rPath, const std::vector<MfemGridFunction>& rGridFunctions,
               const ReadOptions& rOptions) {
    return mf_read_mfem(rPath, rGridFunctions, rOptions, nullptr);
}

Mesh read_mfem(const std::string& rPath, const std::vector<MfemGridFunction>& rGridFunctions,
               const ReadOptions& rOptions, NurbsInfo& rInfo) {
    NurbsInfo info;
    Mesh mesh = mf_read_mfem(rPath, rGridFunctions, rOptions, &info);
    rInfo = std::move(info);
    return mesh;
}

// ===========================================================================
// Writer
// ===========================================================================

}  // namespace meshioplusplus
