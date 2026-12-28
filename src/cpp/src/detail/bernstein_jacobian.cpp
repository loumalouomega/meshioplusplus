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
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>

// Project includes (private, not installed)
#include "bernstein_jacobian.hpp"
#include "reference_element.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr int kBjMaxOrder = 4;
/// A corner value within this fraction of the largest coefficient is zero.
constexpr double kBjZero = 1e-12;
/// The round-off of one sample over the determinant's size.
constexpr double kBjSampleRoundOff = 1e-15;

using BjPoint = std::array<double, 3>;
using lagrange::Shape;

/// The nodes of a cell in [0, 1] coordinates, corners first, as its type orders
/// them; for quad8, hexahedron20 and wedge15 with the nodes they leave out
/// last.
std::vector<BjPoint> bj_nodes(CellType Type, Shape S, int P) {
    std::vector<BjPoint> corners;
    std::vector<std::vector<int>> means;
    const auto add = [&](const std::vector<std::vector<int>>& rM) {
        means.insert(means.end(), rM.begin(), rM.end());
    };
    if (P == 2 && cell_type_name(Type).rfind("VTK_", 0) != 0) {
        switch (S) {
            case Shape::Triangle:
                corners = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
                add({{0, 1}, {1, 2}, {0, 2}});
                break;
            case Shape::Quad:
                corners = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
                add({{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 1, 2, 3}});
                break;
            case Shape::Tetra:
                corners = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
                add({{0, 1}, {1, 2}, {0, 2}, {0, 3}, {1, 3}, {2, 3}});
                break;
            case Shape::Hexahedron:
                corners = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                           {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
                add({{0, 1},
                     {1, 2},
                     {2, 3},
                     {3, 0},
                     {4, 5},
                     {5, 6},
                     {6, 7},
                     {7, 4},
                     {0, 4},
                     {1, 5},
                     {2, 6},
                     {3, 7},
                     {0, 4, 7, 3},
                     {1, 2, 6, 5},
                     {0, 1, 5, 4},
                     {2, 3, 7, 6},
                     {0, 1, 2, 3},
                     {4, 5, 6, 7},
                     {0, 1, 2, 3, 4, 5, 6, 7}});
                break;
            default:
                corners = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
                add({{0, 1},
                     {1, 2},
                     {2, 0},
                     {3, 4},
                     {4, 5},
                     {5, 3},
                     {0, 3},
                     {1, 4},
                     {2, 5},
                     {0, 1, 4, 3},
                     {1, 2, 5, 4},
                     {2, 0, 3, 5}});
                break;
        }
        for (const auto& of : means) {
            BjPoint p{0.0, 0.0, 0.0};
            for (const int c : of)
                for (std::size_t d = 0; d < 3; ++d)
                    p[d] +=
                        corners[static_cast<std::size_t>(c)][d] / static_cast<double>(of.size());
            corners.push_back(p);
        }
        return corners;
    }
    // The linear cells number their corners as VTK does.
    const bool gmsh = P > 2 && cell_type_name(Type).rfind("VTK_", 0) != 0;
    for (const auto& ijk : gmsh ? lagrange::gmsh_lattice(S, P) : lagrange::vtk_lattice(S, P))
        corners.push_back({static_cast<double>(ijk[0]) / P, static_cast<double>(ijk[1]) / P,
                           static_cast<double>(ijk[2]) / P});
    return corners;
}

/// The weights of the straight-sided cell's corners at reference point rX.
std::vector<double> bj_corner_weights(Shape S, const BjPoint& rX) {
    const double u = rX[0];
    const double v = rX[1];
    const double w = rX[2];
    const double r = 1.0 - u - v;
    switch (S) {
        case Shape::Triangle:
            return {r, u, v};
        case Shape::Quad:
            return {(1 - u) * (1 - v), u * (1 - v), u * v, (1 - u) * v};
        case Shape::Tetra:
            return {r - w, u, v, w};
        case Shape::Hexahedron:
            return {(1 - u) * (1 - v) * (1 - w),
                    u * (1 - v) * (1 - w),
                    u * v * (1 - w),
                    (1 - u) * v * (1 - w),
                    (1 - u) * (1 - v) * w,
                    u * (1 - v) * w,
                    u * v * w,
                    (1 - u) * v * w};
        default:
            return {r * (1 - w), u * (1 - w), v * (1 - w), r * w, u * w, v * w};
    }
}

/// The nodes a serendipity cell leaves out, as weights of those it has (its
/// functions are the full cell's with these nodes tied to the others).
std::vector<double> bj_tie(CellType Type, std::size_t Full, std::size_t Have,
                           const std::vector<BjPoint>& rNodes, Shape S) {
    std::vector<double> tie(Full * Have, 0.0);
    for (std::size_t i = 0; i < Have; ++i)
        tie[i * Have + i] = 1.0;
    const std::size_t corners = Type == CellType::Quad8 ? 4 : (Type == CellType::Wedge15 ? 6 : 8);
    for (std::size_t i = Have; i < Full; ++i) {
        const std::vector<double> on = bj_corner_weights(S, rNodes[i]);
        const auto count = static_cast<double>(
            std::count_if(on.begin(), on.end(), [](double W) { return W > 0.0; }));
        // Of a face: -1/4 of its corners, 1/2 of its edges; of a hexahedron:
        // -1/4 and 1/4.
        for (std::size_t c = 0; c < corners; ++c)
            if (on[c] > 0.0)
                tie[i * Have + c] = -0.25;
        for (std::size_t e = corners; e < Have; ++e) {
            const std::vector<double> at = bj_corner_weights(S, rNodes[e]);
            bool inside = true;
            for (std::size_t c = 0; c < corners; ++c)
                inside = inside && (at[c] == 0.0 || on[c] > 0.0);
            if (inside)
                tie[i * Have + e] = count == 8.0 ? 0.25 : 0.5;
        }
    }
    return tie;
}

/// Multi-indices of a simplex of dimension Dim and degree D, and the matrix from
/// values at the lattice points to Bernstein coefficients.
BernsteinElement::Factor bj_simplex(int Dim, int D, std::vector<std::array<int, 4>>& rIndex) {
    rIndex.clear();
    for (int k = 0; k <= (Dim > 2 ? D : 0); ++k)
        for (int j = 0; j <= (Dim > 1 ? D - k : 0); ++j)
            for (int i = 0; i <= D - j - k; ++i)
                rIndex.push_back({D - i - j - k, i, j, k});
    const std::size_t n = rIndex.size();
    std::vector<double> fact(static_cast<std::size_t>(D) + 1, 1.0);
    for (std::size_t k = 1; k < fact.size(); ++k)
        fact[k] = fact[k - 1] * static_cast<double>(k);
    std::vector<double> b(n * n, 0.0);
    for (std::size_t r = 0; r < n; ++r)
        for (std::size_t c = 0; c < n; ++c) {
            double v = fact.back();
            for (std::size_t d = 0; d < 4; ++d) {
                const double x = D > 0 ? static_cast<double>(rIndex[r][d]) / D : 0.0;
                v /= fact[static_cast<std::size_t>(rIndex[c][d])];
                for (int e = 0; e < rIndex[c][d]; ++e)
                    v *= x;
            }
            b[r * n + c] = v;
        }
    BernsteinElement::Factor f;
    f.mSize = n;
    f.mMatrix = lagrange::invert_small_matrix(std::move(b), n);
    // The coefficient at a corner is the value there: say so exactly.
    for (std::size_t r = 0; r < n; ++r)
        if (std::count(rIndex[r].begin(), rIndex[r].end(), D) > 0)
            for (std::size_t c = 0; c < n; ++c)
                f.mMatrix[r * n + c] = r == c ? 1.0 : 0.0;
    return f;
}

std::unique_ptr<BernsteinElement> bj_build(CellType Type, std::size_t NumNodes) {
    ReferenceElementInfo info;
    if (!reference_element_info(Type, NumNodes, info)) {
        // The quadratic wedges, which that table does not have.
        if (!((Type == CellType::Wedge15 && NumNodes == 15) ||
              (Type == CellType::Wedge18 && NumNodes == 18)))
            return nullptr;
        info = {};
        info.mShape = Shape::Wedge;
        info.mOrder = 2;
        info.mDim = 3;
        info.mIsSerendipity = Type == CellType::Wedge15;
    }
    if (info.mDim < 2 || info.mIsPyramid || info.mOrder < 1 || info.mOrder > kBjMaxOrder)
        return nullptr;
    auto e = std::make_unique<BernsteinElement>();
    const Shape s = info.mShape;
    const int p = info.mOrder;
    e->mDim = info.mDim;
    e->mOrder = p;
    e->mNumNodes = NumNodes;
    const std::vector<BjPoint> nodes = bj_nodes(Type, s, p);
    const std::size_t full = nodes.size();
    e->mNumCorners = bj_corner_weights(s, {0.0, 0.0, 0.0}).size();
    for (std::size_t i = 0; i < NumNodes; ++i) {
        const std::vector<double> w = bj_corner_weights(s, nodes[i]);
        for (const double x : w)
            e->mWeights.push_back(std::fabs(x) < 1e-12 ? 0.0 : x);
    }

    // The lattice the determinant is sampled on, as factors.
    std::vector<BjPoint> samples;
    std::vector<std::vector<std::array<int, 4>>> index;
    const auto line = [&](int D) {
        index.emplace_back();
        e->mFactors.push_back(bj_simplex(1, D, index.back()));
    };
    const auto simplex = [&](int Dim, int D) {
        index.emplace_back();
        e->mFactors.push_back(bj_simplex(Dim, D, index.back()));
    };
    std::vector<int> degree;
    switch (s) {
        case Shape::Triangle:
            degree = {2 * (p - 1)};
            simplex(2, degree[0]);
            break;
        case Shape::Tetra:
            degree = {3 * (p - 1)};
            simplex(3, degree[0]);
            break;
        case Shape::Quad:
            degree.assign(2, 2 * p - 1);
            line(degree[0]);
            line(degree[1]);
            break;
        case Shape::Hexahedron:
            degree.assign(3, 3 * p - 1);
            for (const int d : degree)
                line(d);
            break;
        default:
            degree = {3 * p - 2, 3 * p - 1};
            simplex(2, degree[0]);
            line(degree[1]);
            break;
    }
    std::size_t n = 1;
    e->mRoundOff = kBjSampleRoundOff;
    for (BernsteinElement::Factor& f : e->mFactors) {
        f.mStride = n;
        n *= f.mSize;
        double grows = 0.0;
        for (std::size_t r = 0; r < f.mSize; ++r) {
            double row = 0.0;
            for (std::size_t c = 0; c < f.mSize; ++c)
                row += std::fabs(f.mMatrix[r * f.mSize + c]);
            grows = std::max(grows, row);
        }
        e->mRoundOff *= grows;
    }
    e->mNumCoefficients = n;
    for (std::size_t i = 0; i < n; ++i) {
        BjPoint x{0.0, 0.0, 0.0};
        std::size_t axis = 0;
        bool corner = true;
        for (std::size_t f = 0; f < e->mFactors.size(); ++f) {
            const auto& at = index[f][(i / e->mFactors[f].mStride) % e->mFactors[f].mSize];
            const std::size_t span =
                s == Shape::Tetra ? 3
                                  : (f == 0 && (s == Shape::Triangle || s == Shape::Wedge) ? 2 : 1);
            for (std::size_t d = 0; d < span; ++d)
                x[axis + d] = degree[f] > 0 ? static_cast<double>(at[d + 1]) / degree[f] : 0.0;
            axis += span;
            corner = corner && std::count(at.begin(), at.end(), degree[f]) > 0;
        }
        samples.push_back(x);
        if (corner)
            e->mCornerCoefficients.push_back(i);
    }

    // Shape function gradients: through the Bernstein basis of the cell's own
    // order, whose values at the nodes give the change of basis.
    std::vector<double> value;
    std::vector<BjPoint> grad;
    std::vector<double> to_control(full * full, 0.0);
    if (info.mIsBezier) {
        for (std::size_t i = 0; i < full; ++i)
            to_control[i * full + i] = 1.0;
    } else {
        for (std::size_t i = 0; i < full; ++i) {
            lagrange::bernstein_basis_and_ders(s, p, nodes[i], value, grad);
            std::copy(value.begin(), value.end(),
                      to_control.begin() + static_cast<std::ptrdiff_t>(i * full));
        }
        to_control = lagrange::invert_small_matrix(std::move(to_control), full);
    }
    if (info.mIsSerendipity) {
        const std::vector<double> tie = bj_tie(Type, full, NumNodes, nodes, s);
        std::vector<double> tied(full * NumNodes, 0.0);
        for (std::size_t r = 0; r < full; ++r)
            for (std::size_t k = 0; k < full; ++k)
                for (std::size_t c = 0; c < NumNodes; ++c)
                    tied[r * NumNodes + c] += to_control[r * full + k] * tie[k * NumNodes + c];
        to_control = std::move(tied);
    }
    e->mGrad.assign(n * NumNodes, Vec3{0.0, 0.0, 0.0});
    for (std::size_t q = 0; q < n; ++q) {
        lagrange::bernstein_basis_and_ders(s, p, samples[q], value, grad);
        for (std::size_t k = 0; k < full; ++k)
            for (std::size_t c = 0; c < NumNodes; ++c)
                for (std::size_t d = 0; d < 3; ++d)
                    e->mGrad[q * NumNodes + c][d] += grad[k][d] * to_control[k * NumNodes + c];
    }

    // The lines each direction splits along: from one corner of a factor to
    // another, the rest of the index fixed.
    for (std::size_t f = 0; f < e->mFactors.size(); ++f) {
        const auto& at = index[f];
        const std::size_t size = e->mFactors[f].mSize;
        const std::size_t stride = e->mFactors[f].mStride;
        std::map<std::array<int, 4>, std::size_t> place;
        for (std::size_t i = 0; i < size; ++i)
            place[at[i]] = i;
        const std::size_t ends = s == Shape::Tetra ? 4 : (size == 1 || index[f].back()[2] ? 3 : 2);
        if (size == 1)
            continue;
        for (std::size_t a = 0; a < ends; ++a)
            for (std::size_t b = a + 1; b < ends; ++b) {
                BernsteinElement::Direction dir;
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t k = (i / stride) % size;
                    if (at[k][b] != 0 || at[k][a] == 0)
                        continue;  // not where a line starts, or a line of one
                    dir.mStart.push_back(dir.mLines.size());
                    std::array<int, 4> m = at[k];
                    for (;;) {
                        dir.mLines.push_back(i + (place.at(m) - k) * stride);
                        if (m[a] == 0)
                            break;
                        --m[a];
                        ++m[b];
                    }
                }
                dir.mStart.push_back(dir.mLines.size());
                e->mDirections.push_back(std::move(dir));
            }
    }
    return e;
}

/// Samples to coefficients in place, one factor after the other.
void bj_transform(const BernsteinElement& rE, double* pValues, std::vector<double>& rWork) {
    const std::size_t n = rE.mNumCoefficients;
    for (const BernsteinElement::Factor& f : rE.mFactors) {
        if (f.mSize == 1)
            continue;
        rWork.assign(f.mSize, 0.0);
        const std::size_t block = f.mStride * f.mSize;
        for (std::size_t outer = 0; outer < n; outer += block)
            for (std::size_t inner = 0; inner < f.mStride; ++inner) {
                double* p = pValues + outer + inner;
                for (std::size_t r = 0; r < f.mSize; ++r) {
                    double sum = 0.0;
                    const double* m = f.mMatrix.data() + r * f.mSize;
                    for (std::size_t c = 0; c < f.mSize; ++c)
                        sum += m[c] * p[c * f.mStride];
                    rWork[r] = sum;
                }
                for (std::size_t r = 0; r < f.mSize; ++r)
                    p[r * f.mStride] = rWork[r];
            }
    }
}

/// The three (or two) columns of the Jacobian at every sample.
void bj_columns(const BernsteinElement& rE, const Vec3* pX, std::vector<Vec3>& rColumns) {
    const std::size_t dim = static_cast<std::size_t>(rE.mDim);
    rColumns.assign(rE.mNumCoefficients * dim, Vec3{0.0, 0.0, 0.0});
    const Vec3* g = rE.mGrad.data();
    for (std::size_t q = 0; q < rE.mNumCoefficients; ++q) {
        Vec3* c = rColumns.data() + q * dim;
        for (std::size_t i = 0; i < rE.mNumNodes; ++i, ++g)
            for (std::size_t d = 0; d < dim; ++d)
                for (std::size_t k = 0; k < 3; ++k)
                    c[d][k] += (*g)[d] * pX[i][k];
    }
}

}  // namespace

const BernsteinElement* bernstein_element(CellType Type, std::size_t NumNodes) {
    static std::mutex mutex;
    static std::map<std::pair<CellType, std::size_t>, std::unique_ptr<BernsteinElement>> cache;
    const std::lock_guard<std::mutex> lock(mutex);
    const auto [it, fresh] = cache.try_emplace({Type, NumNodes});
    if (fresh)
        it->second = bj_build(Type, NumNodes);
    return it->second.get();
}

void bernstein_coefficients(const BernsteinElement& rE, const Vec3* pX, const Vec3& rNormal,
                            double* pOut, BernsteinScratch& rScratch) {
    bj_columns(rE, pX, rScratch.mColumns);
    const Vec3* c = rScratch.mColumns.data();
    for (std::size_t q = 0; q < rE.mNumCoefficients; ++q)
        pOut[q] = rE.mDim == 3 ? triple_product(c[3 * q], c[3 * q + 1], c[3 * q + 2])
                               : triple_product(c[2 * q], c[2 * q + 1], rNormal);
    bj_transform(rE, pOut, rScratch.mWork);
}

void bernstein_coefficients_and_slope(const BernsteinElement& rE, const Vec3* pX,
                                      const Vec3& rNormal, std::size_t Node, double* pOut,
                                      Vec3* pSlope, BernsteinScratch& rScratch) {
    const std::size_t n = rE.mNumCoefficients;
    bj_columns(rE, pX, rScratch.mColumns);
    const Vec3* c = rScratch.mColumns.data();
    std::vector<double>& slope = rScratch.mSlope;
    slope.resize(3 * n);
    for (std::size_t q = 0; q < n; ++q) {
        const Vec3& g = rE.mGrad[q * rE.mNumNodes + Node];
        const Vec3& a = c[q * static_cast<std::size_t>(rE.mDim)];
        const Vec3& b = c[q * static_cast<std::size_t>(rE.mDim) + 1];
        const Vec3& t = rE.mDim == 3 ? c[3 * q + 2] : rNormal;
        const Vec3 bt = vec3_cross(b, t);
        const Vec3 ta = vec3_cross(t, a);
        pOut[q] = vec3_dot(a, bt);
        Vec3 s = vec3_add(vec3_scale(bt, g[0]), vec3_scale(ta, g[1]));
        if (rE.mDim == 3)
            s = vec3_add(s, vec3_scale(vec3_cross(a, b), g[2]));
        for (std::size_t k = 0; k < 3; ++k)
            slope[k * n + q] = s[k];
    }
    bj_transform(rE, pOut, rScratch.mWork);
    for (std::size_t k = 0; k < 3; ++k) {
        bj_transform(rE, slope.data() + k * n, rScratch.mWork);
        for (std::size_t q = 0; q < n; ++q)
            pSlope[q][k] = slope[k * n + q];
    }
}

JacobianBounds bernstein_bounds(const BernsteinElement& rE, const double* pB, std::size_t MaxParts,
                                bool Tighten) {
    const std::size_t n = rE.mNumCoefficients;
    JacobianBounds out;
    for (std::size_t i = 0; i < n; ++i)
        out.mLargest = std::max(out.mLargest, std::fabs(pB[i]));
    // A coefficient is known to this; a corner's is a plain value.
    const double zero = std::max(kBjZero, rE.mRoundOff) * out.mLargest;
    const auto at_corners = [&](const double* pC) {
        double least = pC[rE.mCornerCoefficients.front()];
        for (const std::size_t i : rE.mCornerCoefficients)
            least = std::min(least, pC[i]);
        return least;
    };
    out.mSampled = at_corners(pB);
    out.mLower = *std::min_element(pB, pB + n);
    if (!(out.mLargest > 0.0) || !std::isfinite(out.mLargest) ||
        !(out.mSampled > kBjZero * out.mLargest)) {
        out.mVerdict = JacobianVerdict::Invalid;
        return out;
    }
    if (out.mLower > zero && !Tighten) {
        out.mVerdict = JacobianVerdict::Valid;
        return out;
    }
    // Split the part with the least coefficient until it settles.
    struct Part {
        double mLeast;
        std::vector<double> mB;
    };
    const auto after = [](const Part& rA, const Part& rB) { return rA.mLeast > rB.mLeast; };
    std::vector<Part> parts;
    parts.push_back({out.mLower, std::vector<double>(pB, pB + n)});
    const double gap = Tighten ? 0.01 * out.mLargest : 0.0;
    const auto settled = [&] {
        return parts.front().mLeast > zero &&
               (!Tighten || out.mSampled - parts.front().mLeast <= gap);
    };
    if (rE.mDirections.empty())
        MaxParts = 1;  // a constant
    for (std::size_t made = 1; made < MaxParts && !settled(); ++made) {
        std::pop_heap(parts.begin(), parts.end(), after);
        Part& low = parts.back();
        // Along the direction the coefficients change most.
        std::size_t best = 0;
        double most = -1.0;
        for (std::size_t d = 0; d < rE.mDirections.size(); ++d) {
            const auto& dir = rE.mDirections[d];
            double change = 0.0;
            for (std::size_t l = 0; l + 1 < dir.mStart.size(); ++l)
                for (std::size_t i = dir.mStart[l] + 1; i < dir.mStart[l + 1]; ++i)
                    change = std::max(change,
                                      std::fabs(low.mB[dir.mLines[i]] - low.mB[dir.mLines[i - 1]]));
            if (change > most) {
                most = change;
                best = d;
            }
        }
        Part high{0.0, low.mB};
        const auto& dir = rE.mDirections[best];
        for (std::size_t l = 0; l + 1 < dir.mStart.size(); ++l) {
            const std::size_t* at = dir.mLines.data() + dir.mStart[l];
            const std::size_t m = dir.mStart[l + 1] - dir.mStart[l];
            // De Casteljau at a half: high keeps the right part in place, low
            // takes the left one from the fronts.
            for (std::size_t k = 1; k < m; ++k) {
                for (std::size_t i = 0; i + k < m; ++i)
                    high.mB[at[i]] = 0.5 * (high.mB[at[i]] + high.mB[at[i + 1]]);
                low.mB[at[k]] = high.mB[at[0]];
            }
        }
        for (Part* p : {&low, &high}) {
            p->mLeast = *std::min_element(p->mB.begin(), p->mB.end());
            out.mSampled = std::min(out.mSampled, at_corners(p->mB.data()));
        }
        std::push_heap(parts.begin(), parts.end(), after);
        parts.push_back(std::move(high));
        std::push_heap(parts.begin(), parts.end(), after);
        if (!(out.mSampled > zero))
            break;
    }
    out.mLower = parts.front().mLeast;
    if (out.mSampled < -zero)
        out.mVerdict = JacobianVerdict::Invalid;
    else if (out.mLower > zero)
        out.mVerdict = JacobianVerdict::Valid;
    return out;
}

Vec3 bernstein_corner_normal(const BernsteinElement& rE, const Vec3* pX) {
    const Vec3 a = vec3_sub(pX[2], pX[0]);
    if (rE.mNumCorners == 3)
        return vec3_normalize(vec3_cross(vec3_sub(pX[1], pX[0]), a));
    return vec3_normalize(vec3_cross(a, vec3_sub(pX[3], pX[1])));
}

}  // namespace meshioplusplus::detail
