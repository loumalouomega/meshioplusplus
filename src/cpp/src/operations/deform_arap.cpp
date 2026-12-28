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

// As-rigid-as-possible deformation: the matrix factored once, rotations and
// positions solved for in turn, Anderson-accelerated. See
// operations/deform_arap.hpp for the contract.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/closest_rotation.hpp"
#include "../detail/deform_common.hpp"
#include "../detail/dense_chol.hpp"
#include "../detail/fem_kernels.hpp"
#include "../detail/sparse_solve.hpp"
#include "../detail/union_find.hpp"
#include "../detail/vertex_cell_csr.hpp"

namespace meshioplusplus {

namespace {

using detail::Mat3;
using detail::Vec3;

constexpr const char* kArapPrefix = "meshio++: deform_arap: ";
/// Past iterates the acceleration combines.
constexpr std::size_t kArapHistory = 5;
/// The largest factor kept in memory (16 bytes an entry); past it the positions
/// are solved for by conjugate gradients.
constexpr std::size_t kArapMaxFactor = 120'000'000;

[[noreturn]] void arap_fail(const std::string& rWhat) {
    throw std::invalid_argument(kArapPrefix + rWhat);
}

/// The top dimension of the mesh's cells, refusing what is not linear.
int arap_dimension(const Mesh& rMesh) {
    static const char* const kTypes[] = {"tetra", "hexahedron", "wedge", "pyramid", "triangle",
                                         "quad",  "polygon",    "line",  "vertex"};
    int top = 0;
    for (const auto cb : rMesh.CellRange()) {
        if (cb.IsPolyhedron())
            arap_fail("polyhedra have no simplices of their own; cut them with poly_to_tet first");
        if (!cb.IsRagged() && std::none_of(std::begin(kTypes), std::end(kTypes),
                                           [&](const char* pT) { return cb.Type() == pT; }))
            arap_fail("'" + cb.Type() +
                      "' cells are not linear; make them so with "
                      "convert_cells(mode=\"linearize\") first");
        if (cb.NumCells() > 0)
            top = std::max(top,
                           cb.IsRagged() ? 2 : cell_type_dimension(cell_type_from_name(cb.Type())));
    }
    if (top < 2)
        arap_fail("the mesh has no surface or volume cell");
    return top;
}

/// The simplices of dimension @p Top, `Top + 1` corners each, over the mesh's points.
std::vector<std::int64_t> arap_simplices(const Mesh& rMesh, int Top) {
    ConvertCellsOptions options;
    options.mMode = ConvertCellsMode::Simplexify;
    const ConvertCellsResult split = convert_cells(detail::clone_geometry(rMesh), options);
    const std::string want = Top == 3 ? "tetra" : "triangle";
    std::vector<std::int64_t> out;
    for (const auto cb : split.mMesh.CellRange())
        if (!cb.IsRagged() && cb.Type() == want) {
            const std::size_t entries = cb.NumCells() * cb.NodesPerCell();
            for (std::size_t i = 0; i < entries; ++i)
                out.push_back(detail::read_int(cb.Conn(), i));
        }
    return out;
}

/// The energy on simplices of `K` corners: `sum_e sum_ab w_ab |x_ab - R X_ab|^2`.
template <std::size_t K>
class ArapSystem {
public:
    ArapSystem(const std::vector<Vec3>& rRest, const std::vector<std::int64_t>& rSimplices,
               bool Rims, bool Plane)
        : mRest(rRest), mRims(Rims), mPlane(Plane) {
        const std::size_t count = rSimplices.size() / K;
        for (std::size_t e = 0; e < count; ++e) {
            std::array<std::int64_t, K> c{};
            for (std::size_t k = 0; k < K; ++k)
                c[k] = rSimplices[e * K + k];
            double edges[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
            for (std::size_t k = 1; k < K; ++k)
                for (std::size_t a = 0; a < 3; ++a)
                    edges[3 * (k - 1) + a] = At(rRest, c[k])[a] - At(rRest, c[0])[a];
            double det = 0.0;
            std::array<double, K * K> stiffness{};
            if (!detail::simplex_p1_stiffness<static_cast<int>(K) - 1>(edges, 3, det,
                                                                       stiffness.data()))
                continue;  // flat: it has no gradient to keep rigid
            const double measure = std::sqrt(det) / (K == 3 ? 2.0 : 6.0);
            for (double& x : stiffness)
                x *= measure;
            mCells.push_back(c);
            mStiffness.push_back(stiffness);
            mMeasure += measure;
        }
        detail::vertex_cell_csr(mCells, rRest.size(), mStart, mCellsAt);
        mCellCovariance.resize(mCells.size());
        mCellForce.resize(mCells.size());
        mEnergyOf.resize(mCells.size());
        mRotation.resize(K == 3 ? rRest.size() : mCells.size());
    }

    std::size_t NumCells() const { return mCells.size(); }
    const std::vector<std::array<std::int64_t, K>>& Cells() const { return mCells; }
    const std::array<double, K * K>& Stiffness(std::size_t E) const { return mStiffness[E]; }

    /// Fit the rotations to the positions @p rX; returns the energy there.
    double Local(const std::vector<Vec3>& rX) {
        const auto fit = [&](const Mat3& rS) {
            return mPlane ? detail::closest_rotation_plane(rS) : detail::closest_rotation(rS);
        };
        parallel_for(mCells.size(), [&](std::size_t e) {
            Mat3 s{};
            ForEdges(e, [&](std::size_t A, std::size_t B, double W) {
                detail::mat3_add_outer(s, detail::vec3_scale(Edge(mRest, e, A, B), W),
                                       Edge(rX, e, A, B));
            });
            mCellCovariance[e] = s;
            if constexpr (K == 4)
                mRotation[e] = fit(s);
        });
        if constexpr (K == 3) {
            parallel_for(mRest.size(), [&](std::size_t v) {
                Mat3 s{};
                for (std::int64_t i = mStart[v]; i < mStart[v + 1]; ++i) {
                    const auto e = static_cast<std::size_t>(mCellsAt[static_cast<std::size_t>(i)]);
                    if (mRims) {
                        for (std::size_t k = 0; k < 9; ++k)
                            s[k] += mCellCovariance[e][k];
                    } else {
                        ForEdges(e, [&](std::size_t A, std::size_t B, double W) {
                            if (Id(e, A) == v || Id(e, B) == v)
                                detail::mat3_add_outer(s,
                                                       detail::vec3_scale(Edge(mRest, e, A, B), W),
                                                       Edge(rX, e, A, B));
                        });
                    }
                }
                mRotation[v] = fit(s);
            });
        }
        parallel_for(mCells.size(), [&](std::size_t e) {
            double energy = 0.0;
            ForEdges(e, [&](std::size_t A, std::size_t B, double W) {
                const Vec3 rest = Edge(mRest, e, A, B), now = Edge(rX, e, A, B);
                ForRotations(e, A, B, [&](const Mat3& rR, double Share) {
                    energy +=
                        W * Share *
                        detail::vec3_norm_sq(detail::vec3_sub(now, detail::mat3_apply(rR, rest)));
                });
            });
            mEnergyOf[e] = energy;
        });
        return parallel_reduce(
            mCells.size(), detail::kSparseChunk, 0.0,
            [&](std::size_t Begin, std::size_t End) {
                double s = 0.0;
                for (std::size_t e = Begin; e < End; ++e)
                    s += mEnergyOf[e];
                return s;
            },
            [](double A, double B) { return A + B; });
    }

    /// The right-hand side of the positions for the rotations of the last `Local`.
    void Forces(std::vector<Vec3>& rOut) {
        parallel_for(mCells.size(), [&](std::size_t e) {
            std::array<Vec3, K> f{};
            ForEdges(e, [&](std::size_t A, std::size_t B, double W) {
                const Vec3 rest = Edge(mRest, e, A, B);
                Vec3 turned{0.0, 0.0, 0.0};
                ForRotations(e, A, B, [&](const Mat3& rR, double Share) {
                    turned = detail::vec3_add(
                        turned, detail::vec3_scale(detail::mat3_apply(rR, rest), W * Share));
                });
                f[A] = detail::vec3_sub(f[A], turned);
                f[B] = detail::vec3_add(f[B], turned);
            });
            mCellForce[e] = f;
        });
        rOut.resize(mRest.size());
        parallel_for(mRest.size(), [&](std::size_t v) {
            Vec3 sum{0.0, 0.0, 0.0};
            for (std::int64_t i = mStart[v]; i < mStart[v + 1]; ++i) {
                const auto e = static_cast<std::size_t>(mCellsAt[static_cast<std::size_t>(i)]);
                for (std::size_t k = 0; k < K; ++k)
                    if (Id(e, k) == v)
                        sum = detail::vec3_add(sum, mCellForce[e][k]);
            }
            rOut[v] = sum;
        });
    }

    /// The energy as a mean over the measure.
    double Mean(double Energy) const { return mMeasure > 0.0 ? Energy / mMeasure : 0.0; }

private:
    static const Vec3& At(const std::vector<Vec3>& rX, std::int64_t V) {
        return rX[static_cast<std::size_t>(V)];
    }
    std::size_t Id(std::size_t E, std::size_t K0) const {
        return static_cast<std::size_t>(mCells[E][K0]);
    }
    /// Corner B minus corner A.
    Vec3 Edge(const std::vector<Vec3>& rX, std::size_t E, std::size_t A, std::size_t B) const {
        return detail::vec3_sub(rX[Id(E, B)], rX[Id(E, A)]);
    }
    template <class F>
    void ForEdges(std::size_t E, F&& rF) const {
        for (std::size_t a = 0; a < K; ++a)
            for (std::size_t b = a + 1; b < K; ++b)
                rF(a, b, -mStiffness[E][a * K + b]);
    }
    /// The rotations an edge is measured against and the share of each: the
    /// tetrahedron's own, or those of the triangle's corners.
    template <class F>
    void ForRotations(std::size_t E, std::size_t A, std::size_t B, F&& rF) const {
        if constexpr (K == 4) {
            rF(mRotation[E], 1.0);
        } else if (mRims) {
            for (std::size_t k = 0; k < K; ++k)
                rF(mRotation[Id(E, k)], 1.0 / 3.0);
        } else {
            rF(mRotation[Id(E, A)], 0.5);
            rF(mRotation[Id(E, B)], 0.5);
        }
    }

    const std::vector<Vec3>& mRest;
    bool mRims;
    bool mPlane;
    double mMeasure = 0.0;
    std::vector<std::array<std::int64_t, K>> mCells;
    std::vector<std::array<double, K * K>> mStiffness;
    std::vector<std::int64_t> mStart, mCellsAt;
    std::vector<Mat3> mCellCovariance;
    std::vector<Mat3> mRotation;
    std::vector<std::array<Vec3, K>> mCellForce;
    std::vector<double> mEnergyOf;
};

/// What constrains the points: 0 free, 1 fixed, 2 a handle.
struct ArapConstraints {
    std::vector<char> mKind;
    std::vector<Vec3> mTarget;
};

ArapConstraints arap_constraints(const Mesh& rMesh, const ArapOptions& rOptions,
                                 const std::vector<Vec3>& rRest) {
    const std::size_t n = rRest.size(), dim = rMesh.PointDim();
    ArapConstraints out;
    out.mKind.assign(n, 0);
    out.mTarget = rRest;
    if (!rOptions.mFixedRegion.empty()) {
        const std::vector<std::uint8_t> mask = detail::deform_region_mask(
            rMesh, rOptions.mFixedRegion, "meshio++: deform_arap: fixed_region");
        for (std::size_t i = 0; i < n; ++i)
            out.mKind[i] = mask[i] != 0 ? 1 : 0;
    }
    const auto checked = [&](std::int64_t P, const char* pWhat) {
        if (P < 0 || static_cast<std::size_t>(P) >= n)
            arap_fail(std::string(pWhat) + " " + std::to_string(P) + " is outside the mesh's " +
                      std::to_string(n) + " points");
        return static_cast<std::size_t>(P);
    };
    for (const std::int64_t p : rOptions.mFixedPoints)
        out.mKind[checked(p, "fixed point")] = 1;
    const auto handle = [&](std::size_t P, const Vec3& rTo) {
        if (out.mKind[P] == 2 && out.mTarget[P] != rTo)
            arap_fail("point " + std::to_string(P) + " is given two positions");
        out.mKind[P] = 2;
        out.mTarget[P] = rTo;
    };
    if (rOptions.mHandlePositions.size() != 3 * rOptions.mHandlePoints.size())
        arap_fail("handle_positions must hold three coordinates per handle point, " +
                  std::to_string(3 * rOptions.mHandlePoints.size()) + " numbers, not " +
                  std::to_string(rOptions.mHandlePositions.size()));
    for (std::size_t h = 0; h < rOptions.mHandlePoints.size(); ++h) {
        const std::size_t p = checked(rOptions.mHandlePoints[h], "handle point");
        const double* x = rOptions.mHandlePositions.data() + 3 * h;
        if (!std::isfinite(x[0]) || !std::isfinite(x[1]) || !std::isfinite(x[2]))
            arap_fail("handle position " + std::to_string(h) + " is not finite");
        if (dim < 3 && x[2] != 0.0)
            arap_fail("the mesh lies in the plane, so the third coordinate of a handle must be 0");
        handle(p, {x[0], x[1], x[2]});
    }
    if (!rOptions.mHandleArray.empty()) {
        if (!rMesh.HasPointData(rOptions.mHandleArray))
            arap_fail("no point data named '" + rOptions.mHandleArray + "'");
        const NDArray& d = rMesh.PointData(rOptions.mHandleArray);
        const std::size_t comps = n > 0 ? d.Size() / n : 0;
        if (d.Size() != n * comps || (comps != dim && comps != 3))
            arap_fail("'" + rOptions.mHandleArray +
                      "' must be (n, dim) or (n, 3), one row per point");
        for (std::size_t i = 0; i < n; ++i) {
            Vec3 to = rRest[i];
            for (std::size_t k = 0; k < comps && k < dim; ++k)
                to[k] += detail::read_double(d, i * comps + k);
            if (std::isfinite(to[0]) && std::isfinite(to[1]) && std::isfinite(to[2]))
                handle(i, to);
        }
    }
    if (std::none_of(out.mKind.begin(), out.mKind.end(), [](char c) { return c == 2; }))
        arap_fail("no handle: give handle_points with handle_positions, or a handle_array");
    return out;
}

/// The free unknowns' matrix, factored once, or its preconditioner.
class ArapSolver {
public:
    explicit ArapSolver(detail::SparseCsr Matrix) : mMatrix(std::move(Matrix)) {
        if (!mFactor.Factor(mMatrix, kArapMaxFactor))
            mPrecond.Build(mMatrix);
    }
    void Solve(const std::array<std::vector<double>, 3>& rB,
               std::array<std::vector<double>, 3>& rX) {
        const double* b[3] = {rB[0].data(), rB[1].data(), rB[2].data()};
        double* x[3] = {rX[0].data(), rX[1].data(), rX[2].data()};
        if (mFactor.mValid)
            mFactor.SolveBlock(3, b, x);
        else
            detail::csr_ic0_pcg_block(mMatrix, mPrecond, 3, b, x, mWorkspace, 1e-10);
    }

private:
    detail::SparseCsr mMatrix;
    detail::CsrLdlt mFactor;
    detail::CsrIc0 mPrecond;
    detail::CsrPcgWorkspace mWorkspace;
};

double arap_dot(const std::vector<Vec3>& rA, const std::vector<Vec3>& rB) {
    return detail::sparse_dot(rA.empty() ? nullptr : rA[0].data(),
                              rB.empty() ? nullptr : rB[0].data(), 3 * rA.size());
}

/// The last iterates' steps and images, and what they combine to.
class ArapAnderson {
public:
    /// The accelerated iterate for the step @p rF, image @p rG (free unknowns).
    std::vector<Vec3> Push(const std::vector<Vec3>& rF, const std::vector<Vec3>& rG) {
        std::vector<Vec3> next = rG;
        if (!mLastF.empty()) {
            if (mDf.size() == kArapHistory) {
                mDf.erase(mDf.begin());
                mDg.erase(mDg.begin());
            }
            mDf.push_back(Difference(rF, mLastF));
            mDg.push_back(Difference(rG, mLastG));
            const std::size_t m = mDf.size();
            std::vector<double> gram(m * m, 0.0), rhs(m, 0.0);
            double trace = 0.0;
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t j = 0; j <= i; ++j)
                    gram[i * m + j] = arap_dot(mDf[i], mDf[j]);
                trace = std::max(trace, gram[i * m + i]);
                rhs[i] = arap_dot(mDf[i], rF);
            }
            for (std::size_t i = 0; i < m; ++i)
                gram[i * m + i] += 1e-12 * trace;
            if (trace > 0.0 && detail::chol_factor(gram, m)) {
                detail::chol_solve(gram, m, rhs.data());
                parallel_for(next.size(), [&](std::size_t v) {
                    for (std::size_t j = 0; j < m; ++j)
                        for (std::size_t k = 0; k < 3; ++k)
                            next[v][k] -= rhs[j] * mDg[j][v][k];
                });
            } else {
                Clear();
            }
        }
        mLastF = rF;
        mLastG = rG;
        return next;
    }
    void Clear() {
        mDf.clear();
        mDg.clear();
        mLastF.clear();
        mLastG.clear();
    }

private:
    static std::vector<Vec3> Difference(const std::vector<Vec3>& rA, const std::vector<Vec3>& rB) {
        std::vector<Vec3> out(rA.size());
        parallel_for(rA.size(), [&](std::size_t v) { out[v] = detail::vec3_sub(rA[v], rB[v]); });
        return out;
    }
    std::vector<std::vector<Vec3>> mDf, mDg;
    std::vector<Vec3> mLastF, mLastG;
};

/// Deform the points @p rX (the rest positions on entry); fills the counts.
template <std::size_t K>
void arap_run(const std::vector<Vec3>& rRest, const std::vector<std::int64_t>& rSimplices,
              const ArapOptions& rOptions, bool Plane, ArapConstraints& rWhat,
              std::vector<Vec3>& rX, ArapResult& rResult) {
    const std::size_t n = rRest.size();
    ArapSystem<K> system(rRest, rSimplices, rOptions.mSpokesAndRims, Plane);
    if (system.NumCells() == 0)
        arap_fail("every cell is flat");

    // Pieces with no constraint, and points in no cell, stand still.
    detail::UnionFind<std::size_t> pieces(n);
    std::vector<char> used(n, 0), held(n, 0);
    for (const auto& c : system.Cells())
        for (const std::int64_t v : c) {
            used[static_cast<std::size_t>(v)] = 1;
            pieces.Unite(static_cast<std::size_t>(c[0]), static_cast<std::size_t>(v));
        }
    for (std::size_t v = 0; v < n; ++v)
        if (rWhat.mKind[v] != 0)
            held[pieces.Find(v)] = 1;
    std::vector<std::int64_t> slot(n, -1);
    std::vector<std::size_t> free;
    for (std::size_t v = 0; v < n; ++v) {
        if (rWhat.mKind[v] == 0 && (used[v] == 0 || held[pieces.Find(v)] == 0))
            rWhat.mKind[v] = 1;
        if (rWhat.mKind[v] == 0) {
            slot[v] = static_cast<std::int64_t>(free.size());
            free.push_back(v);
        }
        rX[v] = rWhat.mTarget[v];
    }
    rResult.mNumFree = static_cast<std::int64_t>(free.size());

    if (free.empty()) {
        rResult.mConverged = true;
        rResult.mEnergy = system.Mean(system.Local(rX));
        return;
    }

    // The matrix over the free points, and what the others contribute.
    std::vector<detail::SparseTriplet> inner, outer;
    for (std::size_t e = 0; e < system.NumCells(); ++e)
        for (std::size_t a = 0; a < K; ++a) {
            const auto va = static_cast<std::size_t>(system.Cells()[e][a]);
            if (slot[va] < 0)
                continue;
            for (std::size_t b = 0; b < K; ++b) {
                const auto vb = static_cast<std::size_t>(system.Cells()[e][b]);
                const double w = system.Stiffness(e)[a * K + b];
                if (slot[vb] >= 0)
                    inner.push_back({static_cast<std::size_t>(slot[va]),
                                     static_cast<std::size_t>(slot[vb]), w});
                else
                    outer.push_back({static_cast<std::size_t>(slot[va]), vb, w});
            }
        }
    const std::size_t m = free.size();
    ArapSolver solver(detail::csr_from_triplets(m, m, std::move(inner)));
    std::array<std::vector<double>, 3> pulled, rhs, sol;
    const detail::SparseCsr coupling = detail::csr_from_triplets(m, n, std::move(outer));
    for (std::size_t k = 0; k < 3; ++k) {
        pulled[k].assign(m, 0.0);
        rhs[k].assign(m, 0.0);
        sol[k].assign(m, 0.0);
    }

    // The start: the constraints' displacements extended harmonically.
    {
        std::vector<double> moved(n, 0.0);
        for (std::size_t k = 0; k < 3; ++k) {
            for (std::size_t v = 0; v < n; ++v)
                moved[v] = slot[v] < 0 ? rX[v][k] - rRest[v][k] : 0.0;
            detail::csr_multiply(coupling, moved.data(), rhs[k].data());
            for (double& x : rhs[k])
                x = -x;
        }
        solver.Solve(rhs, sol);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                rX[free[i]][k] = rRest[free[i]][k] + sol[k][i];
        for (std::size_t k = 0; k < 3; ++k) {
            for (std::size_t v = 0; v < n; ++v)
                moved[v] = slot[v] < 0 ? rX[v][k] : 0.0;
            detail::csr_multiply(coupling, moved.data(), pulled[k].data());
        }
    }

    const double diagonal =
        detail::BoundingBoxUtils::Diagonal(detail::BoundingBoxUtils::FromPoints(rRest));
    std::vector<Vec3> forces, image(m), step(m), next(m);
    ArapAnderson anderson;
    double energy = system.Local(rX);
    while (rResult.mIterations < rOptions.mMaxIterations) {
        ++rResult.mIterations;
        system.Forces(forces);
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t i = 0; i < m; ++i) {
                rhs[k][i] = forces[free[i]][k] - pulled[k][i];
                sol[k][i] = rX[free[i]][k];  // the iterative solver's start
            }
        solver.Solve(rhs, sol);
        double change = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            image[i] = {sol[0][i], sol[1][i], sol[2][i]};
            step[i] = detail::vec3_sub(image[i], rX[free[i]]);
            change = std::max(change, detail::vec3_norm_sq(step[i]));
        }
        const bool done = std::sqrt(change) <= rOptions.mTolerance * diagonal;
        const auto place = [&](const std::vector<Vec3>& rTo) {
            for (std::size_t i = 0; i < m; ++i)
                rX[free[i]] = rTo[i];
            return system.Local(rX);
        };
        if (done) {
            energy = place(image);
            rResult.mConverged = true;
            break;
        }
        next = anderson.Push(step, image);
        const double accelerated = place(next);
        if (accelerated <= energy) {
            energy = accelerated;
        } else {
            anderson.Clear();
            energy = place(image);
        }
    }
    rResult.mEnergy = system.Mean(energy);
}

}  // namespace

ArapResult deform_arap(const Mesh& rMesh, const ArapOptions& rOptions) {
    if (rOptions.mMaxIterations < 1)
        arap_fail("max_iterations must be at least 1");
    if (!std::isfinite(rOptions.mTolerance) || rOptions.mTolerance < 0.0)
        arap_fail("tolerance must be a number that is not negative");
    const int top = arap_dimension(rMesh);
    const std::vector<Vec3> xyz = detail::deform_read_xyz(rMesh);
    ArapConstraints what = arap_constraints(rMesh, rOptions, xyz);
    const std::vector<std::int64_t> simplices = arap_simplices(rMesh, top);
    for (const std::int64_t v : simplices)
        if (v < 0 || static_cast<std::size_t>(v) >= xyz.size())
            arap_fail("a cell names a point outside the mesh");

    ArapResult counts;
    std::vector<Vec3> moved(xyz.size());
    if (top == 3)
        arap_run<4>(xyz, simplices, rOptions, false, what, moved, counts);
    else
        arap_run<3>(xyz, simplices, rOptions, rMesh.PointDim() < 3, what, moved, counts);

    auto out = detail::deform_finalize<ArapResult>(rMesh, xyz, moved);
    out.mNumHandles = std::count(what.mKind.begin(), what.mKind.end(), char{2});
    out.mNumFixed = std::count(what.mKind.begin(), what.mKind.end(), char{1});
    out.mNumFree = counts.mNumFree;
    out.mIterations = counts.mIterations;
    out.mConverged = counts.mConverged;
    out.mEnergy = counts.mEnergy;
    return out;
}

}  // namespace meshioplusplus
