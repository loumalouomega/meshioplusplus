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
#include <limits>
#include <stdexcept>
#include <utility>

// Project includes
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/mesh_api.hpp"

// Project includes (private, not installed)
#include "../detail/fem_kernels.hpp"
#include "../detail/operator_csr.hpp"
#include "../detail/sparse_solve.hpp"
#include "../detail/surface_fem.hpp"
#include "../detail/tet_fem.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/union_find.hpp"

namespace meshioplusplus {

namespace {

using detail::SparseTriplet;
using detail::Vec3;

/// One cell with a measure: its nodes, its P1 gradients and that measure.
struct DecCell {
    std::array<std::int64_t, 4> mNodes{-1, -1, -1, -1};
    std::array<Vec3, 4> mGrad{};
    std::array<double, 3> mCot{};
    double mMeasure = 0.0;
    std::size_t mIndex = 0;  ///< Among the triangles (tetrahedra), in input order.
};

/// The mesh as a simplicial complex.
struct DecComplex {
    int mDim = 0;
    std::vector<Vec3> mPoints;
    std::vector<std::array<std::int64_t, 4>> mAll;  ///< Every cell, kept or not.
    std::vector<DecCell> mCells;
    std::vector<std::array<std::int64_t, 2>> mEdges;
    std::vector<std::array<std::int64_t, 3>> mFaces;

    std::size_t Edge(std::int64_t A, std::int64_t B) const {
        const std::array<std::int64_t, 2> key{std::min(A, B), std::max(A, B)};
        return static_cast<std::size_t>(std::lower_bound(mEdges.begin(), mEdges.end(), key) -
                                        mEdges.begin());
    }

    std::size_t Face(std::array<std::int64_t, 3> Key) const {
        std::sort(Key.begin(), Key.end());
        return static_cast<std::size_t>(std::lower_bound(mFaces.begin(), mFaces.end(), Key) -
                                        mFaces.begin());
    }
};

template <class T>
void dec_sort_unique(std::vector<T>& rValues) {
    std::sort(rValues.begin(), rValues.end());
    rValues.erase(std::unique(rValues.begin(), rValues.end()), rValues.end());
}

DecComplex dec_complex(const Mesh& rMesh, const std::string& rOp) {
    DecComplex out;
    if (detail::mesh_is_pure_tetra(rMesh)) {
        out.mDim = 3;
        const detail::TetFem fem = detail::build_tet_fem(rMesh, rOp);
        out.mPoints = fem.mPoints;
        for (const detail::TetFemCell& t : fem.mCells) {
            DecCell cell;
            cell.mNodes = t.mNodes;
            cell.mGrad = t.mGrad;
            cell.mMeasure = t.mVolume;
            cell.mIndex = static_cast<std::size_t>(t.mIndex);
            out.mCells.push_back(cell);
        }
    } else {
        out.mDim = 2;
        const detail::SurfaceFem fem = detail::build_surface_fem(rMesh, rOp);
        out.mPoints = fem.mPoints;
        for (const detail::SurfaceFemTriangle& t : fem.mTriangles) {
            DecCell cell;
            const Vec3 p[3] = {out.mPoints[static_cast<std::size_t>(t.mNodes[0])],
                               out.mPoints[static_cast<std::size_t>(t.mNodes[1])],
                               out.mPoints[static_cast<std::size_t>(t.mNodes[2])]};
            const Vec3 normal = detail::vec3_scale(
                detail::vec3_cross(detail::vec3_sub(p[1], p[0]), detail::vec3_sub(p[2], p[0])),
                1.0 / (t.mDoubleArea * t.mDoubleArea));
            for (std::size_t i = 0; i < 3; ++i) {
                cell.mNodes[i] = t.mNodes[i];
                cell.mGrad[i] = detail::vec3_cross(
                    normal, detail::vec3_sub(p[(i + 2) % 3], p[(i + 1) % 3]));
            }
            cell.mCot = t.mCot;
            cell.mMeasure = 0.5 * t.mDoubleArea;
            cell.mIndex = static_cast<std::size_t>(t.mIndex);
            out.mCells.push_back(cell);
        }
    }
    const std::size_t k = static_cast<std::size_t>(out.mDim) + 1;
    const CellType type = out.mDim == 3 ? CellType::Tetra : CellType::Triangle;
    for (const auto cb : rMesh.CellRange()) {
        if (cb.IsRagged() || cb.NumCells() == 0 || cell_type_from_name(cb.Type()) != type)
            continue;
        const detail::Int64View conn(cb.Conn());
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            std::array<std::int64_t, 4> nodes{-1, -1, -1, -1};
            for (std::size_t i = 0; i < k; ++i)
                nodes[i] = conn[c * k + i];
            out.mAll.push_back(nodes);
        }
    }
    for (const auto& nodes : out.mAll) {
        for (std::size_t a = 0; a < k; ++a)
            for (std::size_t b = a + 1; b < k; ++b)
                out.mEdges.push_back(
                    {std::min(nodes[a], nodes[b]), std::max(nodes[a], nodes[b])});
        if (out.mDim == 2) {
            out.mFaces.push_back({nodes[0], nodes[1], nodes[2]});
            continue;
        }
        for (std::size_t skip = 0; skip < 4; ++skip) {
            std::array<std::int64_t, 3> face{};
            for (std::size_t i = 0, at = 0; i < 4; ++i)
                if (i != skip)
                    face[at++] = nodes[i];
            std::sort(face.begin(), face.end());
            out.mFaces.push_back(face);
        }
    }
    dec_sort_unique(out.mEdges);
    if (out.mDim == 3)
        dec_sort_unique(out.mFaces);
    return out;
}

std::vector<SparseTriplet> dec_d0(const DecComplex& rComplex) {
    std::vector<SparseTriplet> out;
    for (std::size_t e = 0; e < rComplex.mEdges.size(); ++e) {
        out.push_back({e, static_cast<std::size_t>(rComplex.mEdges[e][0]), -1.0});
        out.push_back({e, static_cast<std::size_t>(rComplex.mEdges[e][1]), 1.0});
    }
    return out;
}

std::vector<SparseTriplet> dec_d1(const DecComplex& rComplex) {
    std::vector<SparseTriplet> out;
    for (std::size_t f = 0; f < rComplex.mFaces.size(); ++f) {
        const auto& face = rComplex.mFaces[f];
        for (std::size_t i = 0; i < 3; ++i) {
            const std::int64_t a = face[i], b = face[(i + 1) % 3];
            out.push_back({f, rComplex.Edge(a, b), a < b ? 1.0 : -1.0});
        }
    }
    return out;
}

std::vector<SparseTriplet> dec_d2(const DecComplex& rComplex) {
    std::vector<SparseTriplet> out;
    if (rComplex.mDim != 3)
        return out;
    for (std::size_t t = 0; t < rComplex.mAll.size(); ++t)
        for (std::size_t skip = 0; skip < 4; ++skip) {
            std::array<std::int64_t, 3> face{};
            for (std::size_t i = 0, at = 0; i < 4; ++i)
                if (i != skip)
                    face[at++] = rComplex.mAll[t][i];
            // The parity of the sort, times the alternating sign of the boundary.
            double sign = skip % 2 == 0 ? 1.0 : -1.0;
            for (std::size_t a = 0; a < 3; ++a)
                for (std::size_t b = a + 1; b < 3; ++b)
                    if (face[a] > face[b])
                        sign = -sign;
            out.push_back({t, rComplex.Face(face), sign});
        }
    return out;
}

/// The stars of one kind, by the degree of the form.
struct DecStars {
    std::vector<double> mStar[4];
};

/// The barycentric stars: each cell shared out through its centroids.
DecStars dec_barycentric(const DecComplex& rComplex) {
    DecStars out;
    const std::size_t d = static_cast<std::size_t>(rComplex.mDim);
    out.mStar[0].assign(rComplex.mPoints.size(), 0.0);
    out.mStar[1].assign(rComplex.mEdges.size(), 0.0);
    out.mStar[2].assign(rComplex.mFaces.size(), 0.0);
    if (d == 3)
        out.mStar[3].assign(rComplex.mAll.size(), 0.0);
    const auto point = [&](std::int64_t Id) {
        return rComplex.mPoints[static_cast<std::size_t>(Id)];
    };
    for (const DecCell& cell : rComplex.mCells) {
        Vec3 centre{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i <= d; ++i) {
            out.mStar[0][static_cast<std::size_t>(cell.mNodes[i])] +=
                cell.mMeasure / static_cast<double>(d + 1);
            centre = detail::vec3_add(centre, point(cell.mNodes[i]));
        }
        centre = detail::vec3_scale(centre, 1.0 / static_cast<double>(d + 1));
        out.mStar[d][cell.mIndex] = 1.0 / cell.mMeasure;
        for (std::size_t a = 0; a <= d; ++a)
            for (std::size_t b = a + 1; b <= d; ++b) {
                const Vec3 pa = point(cell.mNodes[a]), pb = point(cell.mNodes[b]);
                const Vec3 mid = detail::vec3_scale(detail::vec3_add(pa, pb), 0.5);
                const double length = detail::vec3_norm(detail::vec3_sub(pb, pa));
                double dual = 0.0;
                if (d == 2) {
                    dual = detail::vec3_norm(detail::vec3_sub(centre, mid));
                } else {
                    // Two triangles, one on each side towards the faces at the edge.
                    for (std::size_t c = 0; c < 4; ++c) {
                        if (c == a || c == b)
                            continue;
                        const Vec3 face = detail::vec3_scale(
                            detail::vec3_add(detail::vec3_add(pa, pb), point(cell.mNodes[c])),
                            1.0 / 3.0);
                        dual += 0.5 * detail::vec3_norm(detail::vec3_cross(
                                          detail::vec3_sub(face, mid),
                                          detail::vec3_sub(centre, mid)));
                    }
                }
                out.mStar[1][rComplex.Edge(cell.mNodes[a], cell.mNodes[b])] += dual / length;
            }
        if (d == 2)
            continue;
        for (std::size_t skip = 0; skip < 4; ++skip) {
            std::array<std::int64_t, 3> face{};
            for (std::size_t i = 0, at = 0; i < 4; ++i)
                if (i != skip)
                    face[at++] = cell.mNodes[i];
            const Vec3 p0 = point(face[0]), p1 = point(face[1]), p2 = point(face[2]);
            const Vec3 middle =
                detail::vec3_scale(detail::vec3_add(detail::vec3_add(p0, p1), p2), 1.0 / 3.0);
            const double area = 0.5 * detail::vec3_norm(detail::vec3_cross(
                                          detail::vec3_sub(p1, p0), detail::vec3_sub(p2, p0)));
            out.mStar[2][rComplex.Face(face)] +=
                detail::vec3_norm(detail::vec3_sub(centre, middle)) / area;
        }
    }
    return out;
}

/// The circumcentric stars, signed: each cell is cut into the right-angled
/// pieces point - edge middle - face circumcentre - cell circumcentre.
DecStars dec_circumcentric(const DecComplex& rComplex, const DecStars& rBarycentric) {
    DecStars out;
    const std::size_t d = static_cast<std::size_t>(rComplex.mDim);
    out.mStar[0].assign(rComplex.mPoints.size(), 0.0);
    out.mStar[1].assign(rComplex.mEdges.size(), 0.0);
    out.mStar[2].assign(rComplex.mFaces.size(), 0.0);
    out.mStar[d] = rBarycentric.mStar[d];
    const auto point = [&](std::int64_t Id) {
        return rComplex.mPoints[static_cast<std::size_t>(Id)];
    };
    // From the middle of `(A, B)`, the height of the circumcentre of the
    // triangle towards its corner `C`: half the edge times the cotangent at C.
    const auto rise = [](const Vec3& rA, const Vec3& rB, const Vec3& rC) {
        const Vec3 u = detail::vec3_sub(rA, rC), v = detail::vec3_sub(rB, rC);
        const double length = detail::vec3_norm(detail::vec3_sub(rB, rA));
        return 0.5 * length * detail::vec3_dot(u, v) /
               detail::vec3_norm(detail::vec3_cross(u, v));
    };
    for (const DecCell& cell : rComplex.mCells) {
        for (std::size_t c = 0; c < 3 && d == 2; ++c) {
            const std::int64_t a = cell.mNodes[(c + 1) % 3], b = cell.mNodes[(c + 2) % 3];
            const double length = detail::vec3_norm(detail::vec3_sub(point(b), point(a)));
            const double h = 0.5 * length * cell.mCot[c];
            out.mStar[1][rComplex.Edge(a, b)] += 0.5 * cell.mCot[c];
            for (const std::int64_t v : {a, b})
                out.mStar[0][static_cast<std::size_t>(v)] += 0.25 * length * h;
        }
        if (d == 2)
            continue;
        // The circumcentre, from the three bisecting planes of corner 0.
        const Vec3 p0 = point(cell.mNodes[0]);
        const Vec3 e1 = detail::vec3_sub(point(cell.mNodes[1]), p0);
        const Vec3 e2 = detail::vec3_sub(point(cell.mNodes[2]), p0);
        const Vec3 e3 = detail::vec3_sub(point(cell.mNodes[3]), p0);
        const Vec3 sum = detail::vec3_add(
            detail::vec3_add(detail::vec3_scale(detail::vec3_cross(e2, e3), detail::vec3_dot(e1, e1)),
                             detail::vec3_scale(detail::vec3_cross(e3, e1), detail::vec3_dot(e2, e2))),
            detail::vec3_scale(detail::vec3_cross(e1, e2), detail::vec3_dot(e3, e3)));
        const Vec3 centre =
            detail::vec3_add(p0, detail::vec3_scale(sum, 0.5 / detail::triple_product(e1, e2, e3)));
        for (std::size_t skip = 0; skip < 4; ++skip) {
            std::array<std::int64_t, 3> face{};
            for (std::size_t i = 0, at = 0; i < 4; ++i)
                if (i != skip)
                    face[at++] = cell.mNodes[i];
            // The gradient of the opposite corner points into the cell.
            const Vec3 inward = detail::vec3_normalize(cell.mGrad[skip]);
            const double height =
                detail::vec3_dot(detail::vec3_sub(centre, point(face[0])), inward);
            const Vec3 p[3] = {point(face[0]), point(face[1]), point(face[2])};
            const double area = 0.5 * detail::vec3_norm(detail::vec3_cross(
                                          detail::vec3_sub(p[1], p[0]),
                                          detail::vec3_sub(p[2], p[0])));
            out.mStar[2][rComplex.Face(face)] += height / area;
            for (std::size_t c = 0; c < 3; ++c) {
                const std::size_t a = (c + 1) % 3, b = (c + 2) % 3;
                const double length = detail::vec3_norm(detail::vec3_sub(p[b], p[a]));
                const double dual = 0.5 * rise(p[a], p[b], p[c]) * height;
                out.mStar[1][rComplex.Edge(face[a], face[b])] += dual / length;
                for (const std::int64_t v : {face[a], face[b]})
                    out.mStar[0][static_cast<std::size_t>(v)] += dual * length / 6.0;
            }
        }
    }
    return out;
}

/// What `mPositive` raises a star entry to, as a share of the barycentric one. A
/// right angle's weight is exactly zero and an obtuse one's negative: the whole
/// barycentric value there would add a third to the energy of a structured
/// grid, while this keeps it to 1e-3 and the solves well conditioned.
constexpr double kDecStarFloor = 1e-3;

DecStars dec_stars(const DecComplex& rComplex, DecStar Kind, bool Positive,
                   std::int64_t& rNumClamped) {
    const DecStars centroid = dec_barycentric(rComplex);
    DecStars out = centroid;
    if (Kind == DecStar::Circumcentric) {
        out = dec_circumcentric(rComplex, centroid);
    } else if (Kind == DecStar::Cotan) {
        std::fill(out.mStar[1].begin(), out.mStar[1].end(), 0.0);
        for (const DecCell& cell : rComplex.mCells) {
            if (rComplex.mDim == 2) {
                for (std::size_t c = 0; c < 3; ++c)
                    out.mStar[1][rComplex.Edge(cell.mNodes[(c + 1) % 3],
                                               cell.mNodes[(c + 2) % 3])] += 0.5 * cell.mCot[c];
                continue;
            }
            for (std::size_t a = 0; a < 4; ++a)
                for (std::size_t b = a + 1; b < 4; ++b)
                    out.mStar[1][rComplex.Edge(cell.mNodes[a], cell.mNodes[b])] -=
                        cell.mMeasure * detail::vec3_dot(cell.mGrad[a], cell.mGrad[b]);
        }
    }
    rNumClamped = 0;
    if (Positive)
        for (std::size_t degree = 0; degree < 4; ++degree)
            for (std::size_t i = 0; i < out.mStar[degree].size(); ++i) {
                double& v = out.mStar[degree][i];
                const double floor = kDecStarFloor * centroid.mStar[degree][i];
                if (!(v >= floor) && floor > 0.0) {
                    v = floor;
                    ++rNumClamped;
                }
            }
    return out;
}

/// Solves the semi-definite `rA x = b` with the unknowns of @p rPinned at zero
/// (their rows are dropped): directly, or by conjugate gradients when the
/// factor would not fit. One step of refinement takes off the rounding.
std::vector<double> dec_solve_pinned(std::size_t N, const std::vector<SparseTriplet>& rTriplets,
                                     const std::vector<bool>& rPinned, std::vector<double> B,
                                     double Tolerance) {
    std::vector<SparseTriplet> kept;
    for (const SparseTriplet& t : rTriplets)
        if (!rPinned[t.mRow] && !rPinned[t.mCol])
            kept.push_back(t);
    for (std::size_t i = 0; i < N; ++i)
        if (rPinned[i]) {
            kept.push_back({i, i, 1.0});
            B[i] = 0.0;
        }
    const detail::SparseCsr a = detail::csr_from_triplets(N, N, std::move(kept));
    std::vector<double> x(N, 0.0);
    detail::CsrLdlt factor;
    if (!factor.Factor(a)) {
        detail::csr_ic0_pcg(a, B.data(), x.data(), Tolerance, 20 * N + 100);
        return x;
    }
    factor.Solve(B.data(), x.data());
    std::vector<double> r(N), dx(N);
    detail::csr_multiply(a, x.data(), r.data());
    for (std::size_t i = 0; i < N; ++i)
        r[i] = B[i] - r[i];
    factor.Solve(r.data(), dx.data());
    for (std::size_t i = 0; i < N; ++i)
        x[i] += dx[i];
    return x;
}

/// The faces to pin so that `d1 *1^-1 d1^T` of a triangle mesh is regular: one
/// per piece without boundary whose triangles can be wound consistently.
std::vector<bool> dec_face_pins(const DecComplex& rComplex) {
    const std::size_t nf = rComplex.mFaces.size();
    std::vector<std::vector<std::pair<std::size_t, double>>> at_edge(rComplex.mEdges.size());
    for (const SparseTriplet& t : dec_d1(rComplex))
        at_edge[t.mCol].emplace_back(t.mRow, t.mValue);
    std::vector<std::array<std::size_t, 3>> edges(nf);
    for (std::size_t f = 0; f < nf; ++f)
        for (std::size_t i = 0; i < 3; ++i)
            edges[f][i] = rComplex.Edge(rComplex.mFaces[f][i], rComplex.mFaces[f][(i + 1) % 3]);
    std::vector<bool> pinned(nf, false);
    std::vector<double> sign(nf, 0.0);
    for (std::size_t seed = 0; seed < nf; ++seed) {
        if (sign[seed] != 0.0)
            continue;
        std::vector<std::size_t> piece{seed};
        sign[seed] = 1.0;
        for (std::size_t i = 0; i < piece.size(); ++i)
            for (const std::size_t e : edges[piece[i]]) {
                double own = 0.0;
                for (const auto& [f, s] : at_edge[e])
                    if (f == piece[i])
                        own = s;
                for (const auto& [f, s] : at_edge[e])
                    if (sign[f] == 0.0) {
                        sign[f] = -sign[piece[i]] * own * s;
                        piece.push_back(f);
                    }
            }
        // The signs are a null vector exactly when no edge is left with a sum.
        bool closed = true;
        for (const std::size_t f : piece)
            for (const std::size_t e : edges[f]) {
                double total = 0.0;
                for (const auto& [g, s] : at_edge[e])
                    total += sign[g] * s;
                closed = closed && total == 0.0;
            }
        if (closed)
            pinned[seed] = true;
    }
    return pinned;
}

}  // namespace

DecStar dec_star_from_name(const std::string& rName) {
    if (rName == "cotan" || rName == "cotangent" || rName.empty())
        return DecStar::Cotan;
    if (rName == "circumcentric")
        return DecStar::Circumcentric;
    if (rName == "barycentric")
        return DecStar::Barycentric;
    throw std::invalid_argument("meshio++: dec_operators: unknown star '" + rName +
                                "' (expected 'cotan', 'circumcentric' or 'barycentric')");
}

DecOperatorsResult dec_operators(const Mesh& rMesh, const DecOperatorsOptions& rOptions) {
    const DecComplex complex = dec_complex(rMesh, "dec_operators");
    DecOperatorsResult out;
    out.mDim = complex.mDim;
    out.mNumPoints = static_cast<std::int64_t>(complex.mPoints.size());
    out.mNumDegenerate = static_cast<std::int64_t>(complex.mAll.size() - complex.mCells.size());
    for (const auto& e : complex.mEdges)
        out.mEdges.insert(out.mEdges.end(), e.begin(), e.end());
    for (const auto& f : complex.mFaces)
        out.mFaces.insert(out.mFaces.end(), f.begin(), f.end());
    const std::size_t ne = complex.mEdges.size(), nf = complex.mFaces.size();
    out.mD0 = detail::operator_from_triplets(ne, complex.mPoints.size(), dec_d0(complex), 0);
    out.mD1 = detail::operator_from_triplets(nf, ne, dec_d1(complex), 0);
    out.mD2 = detail::operator_from_triplets(complex.mDim == 3 ? complex.mAll.size() : 0, nf,
                                             dec_d2(complex), 0);
    DecStars stars = dec_stars(complex, rOptions.mStar, rOptions.mPositive, out.mNumClamped);
    out.mStar0 = std::move(stars.mStar[0]);
    out.mStar1 = std::move(stars.mStar[1]);
    out.mStar2 = std::move(stars.mStar[2]);
    out.mStar3 = std::move(stars.mStar[3]);
    return out;
}

HelmholtzHodgeResult helmholtz_hodge(const Mesh& rMesh, const HelmholtzHodgeOptions& rOptions) {
    const std::string prefix = "meshio++: helmholtz_hodge: ";
    const std::string& name = rOptions.mArray;
    if (name.empty())
        throw std::invalid_argument(prefix + "an array name is required");
    const DataLocation location = rOptions.mLocation;
    const bool found = location == DataLocation::Point  ? rMesh.HasPointData(name)
                       : location == DataLocation::Cell ? rMesh.HasCellData(name)
                                                        : rMesh.HasFieldData(name);
    if (!found)
        throw std::invalid_argument(prefix + data_unknown_key_message(rMesh, location, name));
    if (!(rOptions.mTolerance > 0.0))
        throw std::invalid_argument(prefix + "the tolerance must be positive");
    const DecComplex complex = dec_complex(rMesh, "helmholtz_hodge");
    const std::size_t np = complex.mPoints.size(), ne = complex.mEdges.size();
    const std::size_t nf = complex.mFaces.size();
    const std::size_t d = static_cast<std::size_t>(complex.mDim);
    if (!rOptions.mOverwrite) {
        const auto refuse = [&](const char* pSuffix, const char* pWhere) {
            throw std::invalid_argument(prefix + "'" + name + pSuffix + "' already exists in " +
                                        pWhere + " (pass overwrite=true to replace it)");
        };
        for (const char* suffix : {kHodgeExactSuffix, kHodgeCoexactSuffix, kHodgeHarmonicSuffix}) {
            if (rMesh.HasCellData(name + suffix))
                refuse(suffix, "cell_data");
            if (rMesh.HasFieldData(name + suffix))
                refuse(suffix, "field_data");
        }
        for (const char* suffix : {kHodgePotentialSuffix, kHodgeDivergenceSuffix})
            if (rMesh.HasPointData(name + suffix))
                refuse(suffix, "point_data");
        if (rMesh.HasCellData(name + kHodgeCurlSuffix))
            refuse(kHodgeCurlSuffix, "cell_data");
        if (d == 2 && rMesh.HasCellData(name + kHodgeStreamSuffix))
            refuse(kHodgeStreamSuffix, "cell_data");
    }

    // --- the field as a 1-form ----------------------------------------------
    const CellType type = d == 3 ? CellType::Tetra : CellType::Triangle;
    std::vector<double> omega(ne, 0.0);
    const auto wrong_shape = [&] {
        throw std::invalid_argument(prefix + "'" + name + "' must have 2 or 3 components");
    };
    if (location == DataLocation::Field) {
        const NDArray& values = rMesh.FieldData(name);
        if (values.Size() != ne)
            throw std::invalid_argument(prefix + "the edge form '" + name + "' has " +
                                        std::to_string(values.Size()) + " values, the mesh " +
                                        std::to_string(ne) + " edges");
        const detail::DoubleView view(values);
        std::copy(view.Data(), view.Data() + ne, omega.begin());
    } else {
        std::vector<Vec3> at_edge(ne, Vec3{0.0, 0.0, 0.0});
        if (location == DataLocation::Point) {
            const NDArray& values = rMesh.PointData(name);
            const std::size_t nc = data_num_components(values);
            if ((nc != 2 && nc != 3) || values.Size() != np * nc)
                wrong_shape();
            const detail::DoubleView view(values);
            for (std::size_t e = 0; e < ne; ++e)
                for (const std::int64_t v : complex.mEdges[e])
                    for (std::size_t c = 0; c < nc; ++c)
                        at_edge[e][c] += 0.5 * view[static_cast<std::size_t>(v) * nc + c];
        } else {
            std::vector<Vec3> cell_values;
            for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
                const auto cb = rMesh.Cells(b);
                if (cb.IsRagged() || cb.NumCells() == 0 || cell_type_from_name(cb.Type()) != type)
                    continue;
                const NDArray& values = rMesh.CellData(name, b);
                const std::size_t nc = data_num_components(values);
                if ((nc != 2 && nc != 3) || values.Size() != cb.NumCells() * nc)
                    wrong_shape();
                const detail::DoubleView view(values);
                for (std::size_t c = 0; c < cb.NumCells(); ++c)
                    cell_values.push_back({view[c * nc], view[c * nc + 1],
                                           nc == 3 ? view[c * nc + 2] : 0.0});
            }
            std::vector<double> weight(ne, 0.0);
            for (const DecCell& cell : complex.mCells)
                for (std::size_t a = 0; a <= d; ++a)
                    for (std::size_t b = a + 1; b <= d; ++b) {
                        const std::size_t e = complex.Edge(cell.mNodes[a], cell.mNodes[b]);
                        weight[e] += cell.mMeasure;
                        at_edge[e] = detail::vec3_add(
                            at_edge[e],
                            detail::vec3_scale(cell_values[cell.mIndex], cell.mMeasure));
                    }
            for (std::size_t e = 0; e < ne; ++e)
                if (weight[e] > 0.0)
                    at_edge[e] = detail::vec3_scale(at_edge[e], 1.0 / weight[e]);
        }
        for (std::size_t e = 0; e < ne; ++e)
            omega[e] = detail::vec3_dot(
                at_edge[e],
                detail::vec3_sub(complex.mPoints[static_cast<std::size_t>(complex.mEdges[e][1])],
                                 complex.mPoints[static_cast<std::size_t>(complex.mEdges[e][0])]));
    }
    if (!std::all_of(omega.begin(), omega.end(), [](double v) { return std::isfinite(v); }))
        throw std::invalid_argument(prefix + "'" + name + "' has a value that is not finite");

    HelmholtzHodgeResult result;
    result.mNumEdges = static_cast<std::int64_t>(ne);
    const DecStars stars = dec_stars(complex, rOptions.mStar, true, result.mNumClamped);
    std::vector<double> star = stars.mStar[1];
    // An edge of degenerate cells alone has no dual; it takes a neutral weight.
    double top = 0.0;
    for (const double v : star)
        top = std::max(top, v);
    for (double& v : star)
        if (!(v > 0.0))
            v = top;

    // --- the exact part: d0^T * d0 alpha = d0^T * omega --------------------
    std::vector<SparseTriplet> laplacian;
    std::vector<double> flux(np, 0.0);
    detail::UnionFind<std::int64_t> pieces(np);
    for (std::size_t e = 0; e < ne; ++e) {
        const std::size_t a = static_cast<std::size_t>(complex.mEdges[e][0]);
        const std::size_t b = static_cast<std::size_t>(complex.mEdges[e][1]);
        laplacian.push_back({a, a, star[e]});
        laplacian.push_back({b, b, star[e]});
        laplacian.push_back({a, b, -star[e]});
        laplacian.push_back({b, a, -star[e]});
        flux[a] -= star[e] * omega[e];
        flux[b] += star[e] * omega[e];
        pieces.Unite(complex.mEdges[e][0], complex.mEdges[e][1]);
    }
    std::vector<bool> pinned(np, false);
    for (std::size_t i = 0; i < np; ++i)
        pinned[i] = pieces.Find(static_cast<std::int64_t>(i)) == static_cast<std::int64_t>(i);
    const std::vector<double> alpha =
        dec_solve_pinned(np, laplacian, pinned, flux, rOptions.mTolerance);
    std::vector<double> exact(ne), rest(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        exact[e] = alpha[static_cast<std::size_t>(complex.mEdges[e][1])] -
                   alpha[static_cast<std::size_t>(complex.mEdges[e][0])];
        rest[e] = omega[e] - exact[e];
    }

    // --- the coexact part: d1 *^-1 d1^T beta = d1 omega ---------------------
    const std::vector<SparseTriplet> d1 = dec_d1(complex);
    std::vector<std::vector<std::pair<std::size_t, double>>> at_edge(ne);
    std::vector<double> circulation(nf, 0.0);
    for (const SparseTriplet& t : d1) {
        at_edge[t.mCol].emplace_back(t.mRow, t.mValue);
        circulation[t.mRow] += t.mValue * rest[t.mCol];
    }
    std::vector<SparseTriplet> dual;
    for (std::size_t e = 0; e < ne; ++e)
        for (const auto& [f, s] : at_edge[e])
            for (const auto& [g, t] : at_edge[e])
                dual.push_back({f, g, s * t / star[e]});
    std::vector<double> beta(nf, 0.0);
    if (d == 2) {
        beta = dec_solve_pinned(nf, dual, dec_face_pins(complex), circulation, rOptions.mTolerance);
    } else {
        // The closed surfaces of faces make this singular but consistent, which
        // conjugate gradients take as it is.
        const detail::SparseCsr a = detail::csr_from_triplets(nf, nf, std::move(dual));
        detail::csr_pcg(a, circulation.data(), beta.data(), rOptions.mTolerance, 20 * nf + 100);
    }
    std::vector<double> coexact(ne, 0.0), harmonic(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        for (const auto& [f, s] : at_edge[e])
            coexact[e] += s * beta[f];
        coexact[e] /= star[e];
        harmonic[e] = rest[e] - coexact[e];
        result.mEnergy += star[e] * omega[e] * omega[e];
        result.mEnergyExact += star[e] * exact[e] * exact[e];
        result.mEnergyCoexact += star[e] * coexact[e] * coexact[e];
        result.mEnergyHarmonic += star[e] * harmonic[e] * harmonic[e];
    }

    // --- back to the mesh ----------------------------------------------------
    const double nan = std::numeric_limits<double>::quiet_NaN();
    result.mMesh = detail::clone_mesh(rMesh);
    const std::size_t ncells = complex.mAll.size();
    std::vector<double> vectors[3], curl(ncells * 3, nan);
    const std::vector<double>* parts[3] = {&exact, &coexact, &harmonic};
    for (auto& v : vectors)
        v.assign(ncells * 3, nan);
    for (const DecCell& cell : complex.mCells) {
        Vec3 sums[3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
        Vec3 turn{0.0, 0.0, 0.0};
        const double share = 1.0 / static_cast<double>(d + 1);
        for (std::size_t a = 0; a <= d; ++a)
            for (std::size_t b = a + 1; b <= d; ++b) {
                const bool forward = cell.mNodes[a] < cell.mNodes[b];
                const Vec3& lo = cell.mGrad[forward ? a : b];
                const Vec3& hi = cell.mGrad[forward ? b : a];
                const std::size_t e = complex.Edge(cell.mNodes[a], cell.mNodes[b]);
                // The Whitney form `l_lo grad l_hi - l_hi grad l_lo` at the centroid.
                const Vec3 form = detail::vec3_scale(detail::vec3_sub(hi, lo), share);
                for (std::size_t p = 0; p < 3; ++p)
                    sums[p] = detail::vec3_add(sums[p], detail::vec3_scale(form, (*parts[p])[e]));
                turn = detail::vec3_add(
                    turn, detail::vec3_scale(detail::vec3_cross(lo, hi), 2.0 * omega[e]));
            }
        for (std::size_t c = 0; c < 3; ++c) {
            for (std::size_t p = 0; p < 3; ++p)
                vectors[p][cell.mIndex * 3 + c] = sums[p][c];
            curl[cell.mIndex * 3 + c] = turn[c];
        }
    }
    const auto store_cells = [&](const std::string& rName, const std::vector<double>& rValues,
                                 std::size_t Nc) {
        std::vector<NDArray> blocks;
        std::size_t at = 0;
        for (const auto cb : rMesh.CellRange()) {
            const std::size_t n = cb.NumCells();
            NDArray block(DType::Float64, Nc == 1 ? std::vector<std::size_t>{n}
                                                  : std::vector<std::size_t>{n, Nc});
            double* p = block.As<double>();
            if (!cb.IsRagged() && n > 0 && cell_type_from_name(cb.Type()) == type) {
                std::copy(rValues.data() + at * Nc, rValues.data() + (at + n) * Nc, p);
                at += n;
            } else {
                std::fill(p, p + n * Nc, nan);
            }
            blocks.push_back(std::move(block));
        }
        result.mMesh.AddCellData(rName, std::move(blocks));
    };
    const auto one = [](const std::vector<double>& rValues) {
        NDArray a(DType::Float64, {rValues.size()});
        std::copy(rValues.begin(), rValues.end(), a.As<double>());
        return a;
    };
    const char* suffixes[3] = {kHodgeExactSuffix, kHodgeCoexactSuffix, kHodgeHarmonicSuffix};
    for (std::size_t p = 0; p < 3; ++p) {
        store_cells(name + suffixes[p], vectors[p], 3);
        result.mMesh.AddFieldData(name + suffixes[p], one(*parts[p]));
    }
    store_cells(name + kHodgeCurlSuffix, curl, 3);
    if (d == 2)
        store_cells(name + kHodgeStreamSuffix, beta, 1);
    std::vector<double> divergence(np, nan);
    for (std::size_t i = 0; i < np; ++i)
        if (stars.mStar[0][i] > 0.0)
            divergence[i] = -flux[i] / stars.mStar[0][i];
    result.mMesh.AddPointData(name + kHodgePotentialSuffix, one(alpha));
    result.mMesh.AddPointData(name + kHodgeDivergenceSuffix, one(divergence));
    return result;
}

}  // namespace meshioplusplus
