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
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

// Project includes
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/complex_pairs.hpp"
#include "../detail/dense_eigen.hpp"
#include "../detail/lumped_measures.hpp"
#include "../detail/splitmix.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using MdComplex = std::complex<double>;

/// `sum_i w_i a_i b_i` over the rows, `Nc` components each.
double md_dot(const double* pA, const double* pB, const std::vector<double>& rWeight,
              std::size_t Nc) {
    double sum = 0.0;
    for (std::size_t i = 0; i < rWeight.size(); ++i) {
        double row = 0.0;
        for (std::size_t c = 0; c < Nc; ++c)
            row += pA[i * Nc + c] * pB[i * Nc + c];
        sum += rWeight[i] * row;
    }
    return sum;
}

/// The steps of the field as rows of a matrix, read on demand: at most
/// `mBudget` at once, or once and for all when the run is no longer than that.
class MdSnapshots {
public:
    MdSnapshots(const SnapshotSource& rSource, const std::string& rField, DataLocation Location,
                bool MassWeighted, int Budget, const char* pPrefix)
        : mrSource(rSource), mrField(rField), mLocation(Location), mPrefix(pPrefix) {
        if (rField.empty())
            throw std::invalid_argument(mPrefix + "an array name is required");
        if (Location == DataLocation::Field)
            throw std::invalid_argument(mPrefix + "the location must be 'point' or 'cell'");
        if (Budget < 2)
            throw std::invalid_argument(mPrefix + "max_snapshots must be at least 2");
        if (rSource.mNumSteps < 2 || !rSource.mVisit)
            throw std::invalid_argument(mPrefix + "the sequence needs at least 2 steps");
        if (!rSource.mTimes.empty() && rSource.mTimes.size() != rSource.mNumSteps)
            throw std::invalid_argument(mPrefix + "the times and the steps differ in number");
        mBudget = static_cast<std::size_t>(Budget);
        std::vector<double> first;
        Read(0, [&](const Mesh& rMesh) {
            const bool found = Location == DataLocation::Point ? rMesh.HasPointData(rField)
                                                               : rMesh.HasCellData(rField);
            if (!found)
                throw std::invalid_argument(mPrefix +
                                            data_unknown_key_message(rMesh, Location, rField));
            mReference = detail::clone_geometry(rMesh);
            for (const auto cb : rMesh.CellRange())
                mBlockCells.push_back(cb.NumCells());
            mNumPoints = rMesh.NumPoints();
            if (Location == DataLocation::Point) {
                mRows = mNumPoints;
                mComponents = data_num_components(rMesh.PointData(rField));
            } else {
                mRows = std::accumulate(mBlockCells.begin(), mBlockCells.end(), std::size_t{0});
                for (std::size_t b = 0; b < mBlockCells.size(); ++b)
                    if (mBlockCells[b] > 0)
                        mComponents = data_num_components(rMesh.CellData(rField, b));
            }
            if (mRows == 0 || mComponents == 0)
                throw std::invalid_argument(mPrefix + "'" + rField + "' carries no values");
            Weigh(rMesh, MassWeighted);
            first.resize(Length());
            Extract(rMesh, 0, first.data());
        });
        if (rSource.mNumSteps <= mBudget) {
            mKept.resize(rSource.mNumSteps * Length());
            std::copy(first.begin(), first.end(), mKept.begin());
            for (std::size_t j = 1; j < rSource.mNumSteps; ++j)
                Fetch(j, mKept.data() + j * Length());
        }
    }

    std::size_t NumSteps() const { return mrSource.mNumSteps; }
    std::size_t Components() const { return mComponents; }
    std::size_t Length() const { return mRows * mComponents; }
    std::size_t Budget() const { return mBudget; }
    std::int64_t NumReads() const { return mNumReads; }
    const std::vector<double>& Weights() const { return mWeights; }
    Mesh& Reference() { return mReference; }

    double Time(std::size_t Step) const {
        return mrSource.mTimes.empty() ? static_cast<double>(Step) : mrSource.mTimes[Step];
    }

    /// Steps `[Begin, End)` less @p rMean (when it is not empty), into @p rOut.
    void Load(std::size_t Begin, std::size_t End, const std::vector<double>& rMean,
              std::vector<double>& rOut) {
        const std::size_t len = Length();
        rOut.resize((End - Begin) * len);
        for (std::size_t j = Begin; j < End; ++j) {
            double* row = rOut.data() + (j - Begin) * len;
            if (!mKept.empty())
                std::copy(mKept.data() + j * len, mKept.data() + (j + 1) * len, row);
            else
                Fetch(j, row);
            for (std::size_t i = 0; i < rMean.size(); ++i)
                row[i] -= rMean[i];
        }
    }

    /// Adds one array of `Length()` values to @p rMesh at the field's location.
    void Store(Mesh& rMesh, const std::string& rName, const double* pValues) const {
        const auto shape = [&](std::size_t Rows) {
            return mComponents == 1 ? std::vector<std::size_t>{Rows}
                                    : std::vector<std::size_t>{Rows, mComponents};
        };
        if (mLocation == DataLocation::Point) {
            NDArray out(DType::Float64, shape(mRows));
            std::copy(pValues, pValues + Length(), out.As<double>());
            rMesh.AddPointData(rName, std::move(out));
            return;
        }
        std::vector<NDArray> blocks;
        std::size_t at = 0;
        for (const std::size_t n : mBlockCells) {
            NDArray out(DType::Float64, shape(n));
            std::copy(pValues + at, pValues + at + n * mComponents, out.As<double>());
            at += n * mComponents;
            blocks.push_back(std::move(out));
        }
        rMesh.AddCellData(rName, std::move(blocks));
    }

private:
    void Read(std::size_t Step, const std::function<void(const Mesh&)>& rUse) {
        ++mNumReads;
        mrSource.mVisit(Step, rUse);
    }

    void Fetch(std::size_t Step, double* pOut) {
        Read(Step, [&](const Mesh& rMesh) { Extract(rMesh, Step, pOut); });
    }

    void Weigh(const Mesh& rMesh, bool MassWeighted) {
        mWeights.assign(mRows, 1.0);
        if (!MassWeighted)
            return;
        const int dim = detail::mesh_cell_dimension(rMesh);
        if (mLocation == DataLocation::Point) {
            mWeights = detail::lumped_point_measures(rMesh, dim);
        } else {
            std::size_t at = 0;
            for (const auto cb : rMesh.CellRange())
                for (std::size_t c = 0; c < cb.NumCells(); ++c, ++at) {
                    const double m =
                        detail::block_dimension(cb) == dim
                            ? detail::cell_measure(rMesh.Points(), rMesh.PointDim(), cb, c)
                            : 0.0;
                    mWeights[at] = std::isfinite(m) ? m : 0.0;
                }
        }
        if (!std::any_of(mWeights.begin(), mWeights.end(), [](double w) { return w > 0.0; }))
            throw std::invalid_argument(
                mPrefix + "the mesh has no cell with a measure to weigh by (pass "
                          "mass_weighted=false for the Euclidean product)");
    }

    /// Checks @p rMesh against the first step and copies its values.
    void Extract(const Mesh& rMesh, std::size_t Step, double* pOut) const {
        const auto fail = [&](const std::string& rWhat) {
            throw std::invalid_argument(mPrefix + "step " + std::to_string(Step) + " " + rWhat);
        };
        bool same = rMesh.NumPoints() == mNumPoints && rMesh.NumCellBlocks() == mBlockCells.size();
        for (std::size_t b = 0; same && b < mBlockCells.size(); ++b)
            same = rMesh.Cells(b).NumCells() == mBlockCells[b];
        if (!same)
            fail("has a different number of points or cells from the first step");
        if (!(mLocation == DataLocation::Point ? rMesh.HasPointData(mrField)
                                               : rMesh.HasCellData(mrField)))
            fail("has no array '" + mrField + "'");
        const auto copy = [&](const NDArray& rArray, std::size_t Rows, double* pTo) {
            if (rArray.Size() != Rows * mComponents)
                fail("has '" + mrField + "' in another shape than the first step");
            const detail::DoubleView view(rArray);
            for (std::size_t i = 0; i < Rows * mComponents; ++i) {
                if (!std::isfinite(view[i]))
                    fail("has a value of '" + mrField + "' that is not finite");
                pTo[i] = view[i];
            }
        };
        if (mLocation == DataLocation::Point) {
            copy(rMesh.PointData(mrField), mRows, pOut);
            return;
        }
        std::size_t at = 0;
        for (std::size_t b = 0; b < mBlockCells.size(); ++b) {
            if (mBlockCells[b] > 0)
                copy(rMesh.CellData(mrField, b), mBlockCells[b], pOut + at);
            at += mBlockCells[b] * mComponents;
        }
    }

    const SnapshotSource& mrSource;
    const std::string& mrField;
    DataLocation mLocation;
    std::string mPrefix;
    std::size_t mBudget = 0;
    std::size_t mNumPoints = 0;
    std::size_t mRows = 0;
    std::size_t mComponents = 0;
    std::vector<std::size_t> mBlockCells;
    std::vector<double> mWeights;
    std::vector<double> mKept;
    Mesh mReference;
    std::int64_t mNumReads = 0;
};

/// What finds the subspace, shared by the two operations.
struct MdBasisOptions {
    std::size_t mDirections = 0;
    bool mSubtractMean = false;
    PodMethod mMethod = PodMethod::Auto;
    int mOversampling = 0;
    int mPowerIterations = 0;
    std::uint64_t mSeed = 0;
};

/// The truncated SVD of the snapshot matrix in the mass inner product:
/// `x_j - mean = sum_k mCoefficients[j, k] mode_k`.
struct MdBasis {
    std::vector<double> mMean;
    std::size_t mSize = 0;
    std::vector<double> mModes;         ///< `mSize` rows of `Length()`, orthonormal.
    std::vector<double> mSingular;      ///< Descending.
    std::vector<double> mCoefficients;  ///< `M x mSize`.
    double mTotalEnergy = 0.0;
    PodMethod mMethod = PodMethod::Snapshots;
};

/// Modified Gram-Schmidt, twice over, on the rows of @p rQ; a row left with
/// nothing of its own is dropped. Returns the rows kept.
std::size_t md_orthonormalize(std::vector<double>& rQ, std::size_t Count, std::size_t Length,
                              const std::vector<double>& rWeight, std::size_t Nc) {
    std::size_t kept = 0;
    for (std::size_t k = 0; k < Count; ++k) {
        double* row = rQ.data() + kept * Length;
        if (kept != k)
            std::copy(rQ.data() + k * Length, rQ.data() + (k + 1) * Length, row);
        const double before = std::sqrt(md_dot(row, row, rWeight, Nc));
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t i = 0; i < kept; ++i) {
                const double* other = rQ.data() + i * Length;
                const double r = md_dot(row, other, rWeight, Nc);
                for (std::size_t p = 0; p < Length; ++p)
                    row[p] -= r * other[p];
            }
        const double after = std::sqrt(md_dot(row, row, rWeight, Nc));
        if (!(after > 1e-13 * before) || !(after > 0.0))
            continue;
        for (std::size_t p = 0; p < Length; ++p)
            row[p] /= after;
        ++kept;
    }
    rQ.resize(kept * Length);
    return kept;
}

/// `rOut(j, k) = <x_(Begin + j), q_k>` for the loaded steps.
void md_project(const std::vector<double>& rTile, std::size_t Steps, const std::vector<double>& rQ,
                std::size_t Count, std::size_t Length, const std::vector<double>& rWeight,
                std::size_t Nc, double* pOut) {
    parallel_for(
        Steps * Count,
        [&](std::size_t t) {
            const std::size_t j = t / Count, k = t % Count;
            pOut[t] = md_dot(rTile.data() + j * Length, rQ.data() + k * Length, rWeight, Nc);
        },
        1);
}

/// `rows of rTo += pC(j, k) x_j`, `Steps x Count` coefficients.
void md_accumulate(const std::vector<double>& rTile, std::size_t Steps, const double* pC,
                   std::size_t Count, std::size_t Length, std::vector<double>& rTo) {
    parallel_for(
        Count,
        [&](std::size_t k) {
            double* to = rTo.data() + k * Length;
            for (std::size_t j = 0; j < Steps; ++j) {
                const double c = pC[j * Count + k];
                const double* x = rTile.data() + j * Length;
                for (std::size_t p = 0; p < Length; ++p)
                    to[p] += c * x[p];
            }
        },
        1);
}

MdBasis md_basis(MdSnapshots& rSnapshots, const MdBasisOptions& rOptions,
                 const std::string& rPrefix) {
    const std::size_t m = rSnapshots.NumSteps();
    const std::size_t len = rSnapshots.Length();
    const std::size_t nc = rSnapshots.Components();
    const std::vector<double>& weight = rSnapshots.Weights();
    const std::size_t budget = rSnapshots.Budget();
    if (rOptions.mOversampling < 0 || rOptions.mPowerIterations < 0)
        throw std::invalid_argument(rPrefix +
                                    "oversampling and power_iterations must not be negative");

    MdBasis basis;
    basis.mMethod = rOptions.mMethod;
    if (basis.mMethod == PodMethod::Auto)
        basis.mMethod = m <= 4 * budget ? PodMethod::Snapshots : PodMethod::Randomized;
    const std::size_t count =
        std::min({m, len, rOptions.mDirections + static_cast<std::size_t>(rOptions.mOversampling)});

    std::vector<double> tile;
    static const std::vector<double> kNoMean;
    std::vector<double> q(count * len, 0.0);
    if (basis.mMethod == PodMethod::Snapshots) {
        if (rOptions.mSubtractMean) {
            basis.mMean.assign(len, 0.0);
            for (std::size_t a = 0; a < m; a += budget) {
                const std::size_t b = std::min(m, a + budget);
                rSnapshots.Load(a, b, kNoMean, tile);
                for (std::size_t j = 0; j < b - a; ++j)
                    for (std::size_t p = 0; p < len; ++p)
                        basis.mMean[p] += tile[j * len + p];
            }
            for (double& v : basis.mMean)
                v /= static_cast<double>(m);
        }
        // The Gram matrix by pairs of tiles: half the budget each, or one tile
        // for the whole run when it fits.
        const std::size_t step = m <= budget ? m : budget / 2;
        std::vector<double> gram(m * m, 0.0);
        std::vector<double> other;
        for (std::size_t a = 0; a < m; a += step) {
            const std::size_t a_end = std::min(m, a + step);
            rSnapshots.Load(a, a_end, basis.mMean, tile);
            for (std::size_t b = a; b < m; b += step) {
                const std::size_t b_end = std::min(m, b + step);
                if (b != a)
                    rSnapshots.Load(b, b_end, basis.mMean, other);
                const std::vector<double>& right = b == a ? tile : other;
                const std::size_t na = a_end - a, nb = b_end - b;
                parallel_for(
                    na * nb,
                    [&](std::size_t t) {
                        const std::size_t i = t / nb, j = t % nb;
                        if (b == a && j < i)
                            return;
                        const double v = md_dot(tile.data() + i * len, right.data() + j * len,
                                                weight, nc);
                        gram[(a + i) * m + b + j] = v;
                        gram[(b + j) * m + a + i] = v;
                    },
                    1);
            }
        }
        std::vector<double> eigen;
        if (!detail::sym_eigen_ql(gram, m, eigen))
            throw std::runtime_error(rPrefix + "the snapshot eigenproblem did not converge");
        // Directions under the rounding of the products are noise.
        const double top = eigen.back();
        if (!(top > 0.0))
            throw std::invalid_argument(rPrefix + "the field does not vary over the sequence");
        std::size_t kept = 0;
        while (kept < count && eigen[m - 1 - kept] > 1e-15 * top)
            ++kept;
        std::vector<double> combine(m * kept);
        for (std::size_t k = 0; k < kept; ++k)
            for (std::size_t j = 0; j < m; ++j)
                combine[j * kept + k] = gram[j * m + (m - 1 - k)] / std::sqrt(eigen[m - 1 - k]);
        q.assign(kept * len, 0.0);
        for (std::size_t a = 0; a < m; a += budget) {
            const std::size_t b = std::min(m, a + budget);
            rSnapshots.Load(a, b, basis.mMean, tile);
            md_accumulate(tile, b - a, combine.data() + a * kept, kept, len, q);
        }
        basis.mSize = kept;
    } else {
        // The sketch and the mean in one pass: `sum_j (x_j - mean) g_j`.
        detail::SplitMix64 random{rOptions.mSeed};
        std::vector<double> gaussian(m * count);
        for (std::size_t i = 0; i < gaussian.size(); ++i) {
            const double u = 1.0 - random.NextUnit();
            const double v = random.NextUnit();
            gaussian[i] = std::sqrt(-2.0 * std::log(u)) * std::cos(2.0 * std::numbers::pi * v);
        }
        if (rOptions.mSubtractMean)
            basis.mMean.assign(len, 0.0);
        for (std::size_t a = 0; a < m; a += budget) {
            const std::size_t b = std::min(m, a + budget);
            rSnapshots.Load(a, b, kNoMean, tile);
            md_accumulate(tile, b - a, gaussian.data() + a * count, count, len, q);
            if (!basis.mMean.empty())
                for (std::size_t j = 0; j < b - a; ++j)
                    for (std::size_t p = 0; p < len; ++p)
                        basis.mMean[p] += tile[j * len + p] / static_cast<double>(m);
        }
        if (!basis.mMean.empty())
            for (std::size_t k = 0; k < count; ++k) {
                double total = 0.0;
                for (std::size_t j = 0; j < m; ++j)
                    total += gaussian[j * count + k];
                for (std::size_t p = 0; p < len; ++p)
                    q[k * len + p] -= total * basis.mMean[p];
            }
        basis.mSize = md_orthonormalize(q, count, len, weight, nc);
        std::vector<double> coefficients;
        for (int it = 0; it < rOptions.mPowerIterations && basis.mSize > 0; ++it) {
            std::vector<double> next(basis.mSize * len, 0.0);
            for (std::size_t a = 0; a < m; a += budget) {
                const std::size_t b = std::min(m, a + budget);
                rSnapshots.Load(a, b, basis.mMean, tile);
                coefficients.resize((b - a) * basis.mSize);
                md_project(tile, b - a, q, basis.mSize, len, weight, nc, coefficients.data());
                md_accumulate(tile, b - a, coefficients.data(), basis.mSize, len, next);
            }
            q = std::move(next);
            basis.mSize = md_orthonormalize(q, basis.mSize, len, weight, nc);
        }
    }
    if (basis.mMethod == PodMethod::Snapshots)
        basis.mSize = md_orthonormalize(q, basis.mSize, len, weight, nc);
    const std::size_t r = basis.mSize;
    if (r == 0)
        throw std::invalid_argument(rPrefix + "the field does not vary over the sequence");

    // Project every step on the subspace, and rotate it to the singular
    // directions of the small matrix that gives.
    std::vector<double> small(m * r);
    for (std::size_t a = 0; a < m; a += budget) {
        const std::size_t b = std::min(m, a + budget);
        rSnapshots.Load(a, b, basis.mMean, tile);
        md_project(tile, b - a, q, r, len, weight, nc, small.data() + a * r);
        for (std::size_t j = 0; j < b - a; ++j)
            basis.mTotalEnergy +=
                md_dot(tile.data() + j * len, tile.data() + j * len, weight, nc);
    }
    std::vector<double> right;
    detail::jacobi_svd(small, m, r, basis.mSingular, right);
    basis.mModes.assign(r * len, 0.0);
    md_accumulate(q, r, right.data(), r, len, basis.mModes);
    basis.mCoefficients.resize(m * r);
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t k = 0; k < r; ++k)
            basis.mCoefficients[j * r + k] = small[j * r + k] * basis.mSingular[k];
    // The sign: each mode's largest entry (the first of equals) is positive.
    for (std::size_t k = 0; k < r; ++k) {
        double* mode = basis.mModes.data() + k * len;
        std::size_t at = 0;
        for (std::size_t p = 1; p < len; ++p)
            if (std::abs(mode[p]) > std::abs(mode[at]) * (1.0 + 1e-9))
                at = p;
        if (mode[at] < 0.0) {
            for (std::size_t p = 0; p < len; ++p)
                mode[p] = -mode[p];
            for (std::size_t j = 0; j < m; ++j)
                basis.mCoefficients[j * r + k] = -basis.mCoefficients[j * r + k];
        }
    }
    return basis;
}

NDArray md_array(const std::vector<double>& rValues, std::vector<std::size_t> Shape) {
    NDArray out(DType::Float64, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), out.As<double>());
    return out;
}

/// One eigenpair of the reduced map: a real one, or a complex one that stands
/// for its conjugate too.
struct MdPair {
    MdComplex mMu;
    std::vector<MdComplex> mReduced;  ///< In the `r` directions of the map.
    std::vector<MdComplex> mSpatial;  ///< In the POD modes, unit length.
    MdComplex mAmplitude;
    bool mConjugate = false;
};

/// The least-squares amplitudes of @p rPairs over every column of `rG`
/// (`r x N`), the conjugates counted; with @p Gamma the l1-regularised ones.
/// `rP` and `rRhs` are the normal equations in the order of `rSlots`.
struct MdNormal {
    std::size_t mSize = 0;
    std::vector<MdComplex> mP;
    std::vector<MdComplex> mQ;
};

MdNormal md_normal_equations(const std::vector<std::vector<MdComplex>>& rW,
                             const std::vector<MdComplex>& rMu, const std::vector<double>& rG,
                             std::size_t R, std::size_t N) {
    MdNormal out;
    const std::size_t s = rMu.size();
    out.mSize = s;
    out.mP.assign(s * s, {0.0, 0.0});
    out.mQ.assign(s, {0.0, 0.0});
    for (std::size_t i = 0; i < s; ++i) {
        for (std::size_t k = 0; k < s; ++k) {
            MdComplex w{0.0, 0.0}, v{0.0, 0.0}, power{1.0, 0.0};
            for (std::size_t a = 0; a < R; ++a)
                w += std::conj(rW[i][a]) * rW[k][a];
            const MdComplex ratio = std::conj(rMu[i]) * rMu[k];
            for (std::size_t j = 0; j < N; ++j, power *= ratio)
                v += power;
            out.mP[i * s + k] = w * v;
        }
        MdComplex power{1.0, 0.0};
        for (std::size_t j = 0; j < N; ++j, power *= rMu[i])
            for (std::size_t a = 0; a < R; ++a)
                out.mQ[i] += std::conj(rW[i][a] * power) * rG[a * N + j];
    }
    return out;
}

std::vector<MdComplex> md_solve(const MdNormal& rNormal, const std::vector<std::size_t>& rActive) {
    const std::size_t s = rNormal.mSize, k = rActive.size();
    std::vector<MdComplex> a(k * k), b(k);
    for (std::size_t i = 0; i < k; ++i) {
        b[i] = rNormal.mQ[rActive[i]];
        for (std::size_t j = 0; j < k; ++j)
            a[i * k + j] = rNormal.mP[rActive[i] * s + rActive[j]];
    }
    std::vector<MdComplex> out(s, {0.0, 0.0});
    if (k == 0)
        return out;
    if (!detail::complex_solve(a, k, b)) {
        // Two modes the steps cannot tell apart: the least regularisation.
        double trace = 0.0;
        for (std::size_t i = 0; i < k; ++i)
            trace += a[i * k + i].real();
        for (std::size_t i = 0; i < k; ++i) {
            b[i] = rNormal.mQ[rActive[i]];
            a[i * k + i] += 1e-12 * trace;
        }
        detail::complex_solve(a, k, b);
    }
    for (std::size_t i = 0; i < k; ++i)
        out[rActive[i]] = b[i];
    return out;
}

/// The modes the l1-regularised fit keeps, by ADMM on
/// `b* P b - 2 Re(q* b) + gamma sum |b_i|` (Jovanovic et al. 2014).
std::vector<std::size_t> md_sparse_support(const MdNormal& rNormal, double Share) {
    const std::size_t s = rNormal.mSize;
    double q_max = 0.0, trace = 0.0;
    for (std::size_t i = 0; i < s; ++i) {
        q_max = std::max(q_max, std::abs(rNormal.mQ[i]));
        trace += rNormal.mP[i * s + i].real();
    }
    const double gamma = 2.0 * q_max * Share;
    const double rho = 2.0 * trace / static_cast<double>(s);
    std::vector<MdComplex> shifted = rNormal.mP;
    for (std::size_t i = 0; i < s; ++i)
        shifted[i * s + i] += 0.5 * rho;
    // The inverse once, column by column.
    std::vector<MdComplex> inverse(s * s);
    for (std::size_t c = 0; c < s; ++c) {
        std::vector<MdComplex> e(s, {0.0, 0.0});
        e[c] = 1.0;
        detail::complex_solve(shifted, s, e);
        for (std::size_t i = 0; i < s; ++i)
            inverse[i * s + c] = e[i];
    }
    std::vector<MdComplex> z(s, {0.0, 0.0}), u(s, {0.0, 0.0});
    for (int it = 0; it < 10000; ++it) {
        double change = 0.0, size = 0.0;
        std::vector<MdComplex> b(s, {0.0, 0.0});
        for (std::size_t i = 0; i < s; ++i)
            for (std::size_t k = 0; k < s; ++k)
                b[i] += inverse[i * s + k] * (rNormal.mQ[k] + 0.5 * rho * (z[k] - u[k]));
        for (std::size_t i = 0; i < s; ++i) {
            const MdComplex v = b[i] + u[i];
            const double length = std::abs(v);
            const MdComplex next =
                length > gamma / rho ? v * (1.0 - gamma / rho / length) : MdComplex{0.0, 0.0};
            change = std::max({change, std::abs(next - z[i]), std::abs(b[i] - next)});
            size = std::max(size, std::abs(next));
            z[i] = next;
            u[i] = v - next;
        }
        if (change <= 1e-9 * std::max(size, q_max / trace))
            break;
    }
    std::vector<std::size_t> active;
    for (std::size_t i = 0; i < s; ++i)
        if (std::abs(z[i]) > 0.0)
            active.push_back(i);
    return active;
}

}  // namespace

PodMethod pod_method_from_name(const std::string& rName) {
    if (rName == "auto" || rName.empty())
        return PodMethod::Auto;
    if (rName == "snapshots")
        return PodMethod::Snapshots;
    if (rName == "randomized")
        return PodMethod::Randomized;
    throw std::invalid_argument("meshio++: sequence_pod: unknown method '" + rName +
                                "' (expected 'auto', 'snapshots' or 'randomized')");
}

const char* pod_method_name(PodMethod Method) {
    switch (Method) {
        case PodMethod::Snapshots:
            return "snapshots";
        case PodMethod::Randomized:
            return "randomized";
        default:
            return "auto";
    }
}

SnapshotSource snapshot_source(const SequenceInput& rInput, const std::string& rField) {
    SequenceInput input = rInput;
    input.mOptions.mDataArrays = std::vector<std::string>{rField};
    SnapshotSource source;
    const std::vector<SequenceEntry> entries = sequence_expand(input);
    source.mNumSteps = entries.size();
    source.mTimes = sequence_times(input);
    source.mVisit = [entries, input](std::size_t Index,
                                     const std::function<void(const Mesh&)>& rUse) {
        rUse(sequence_read_step(entries, Index, input.mFormat, input.mOptions));
    };
    return source;
}

SequencePodResult sequence_pod(const SnapshotSource& rSource, const SequencePodOptions& rOptions) {
    const std::string prefix = "meshio++: sequence_pod: ";
    if (rOptions.mNumModes < 1)
        throw std::invalid_argument(prefix + "num_modes must be at least 1");
    MdSnapshots snapshots(rSource, rOptions.mField, rOptions.mLocation, rOptions.mMassWeighted,
                          rOptions.mMaxSnapshots, prefix.c_str());
    MdBasisOptions bo;
    bo.mDirections = static_cast<std::size_t>(rOptions.mNumModes);
    bo.mSubtractMean = rOptions.mSubtractMean;
    bo.mMethod = rOptions.mMethod;
    bo.mOversampling = rOptions.mOversampling;
    bo.mPowerIterations = rOptions.mPowerIterations;
    bo.mSeed = rOptions.mSeed;
    const MdBasis basis = md_basis(snapshots, bo, prefix);

    const std::size_t m = snapshots.NumSteps(), len = snapshots.Length(), r = basis.mSize;
    std::size_t k = 0;
    while (k < std::min(r, bo.mDirections) && basis.mSingular[k] > 1e-12 * basis.mSingular[0])
        ++k;
    SequencePodResult result;
    result.mNumSteps = static_cast<std::int64_t>(m);
    result.mNumModes = static_cast<std::int64_t>(k);
    result.mMethod = basis.mMethod;
    result.mNumReads = snapshots.NumReads();
    result.mTotalEnergy = basis.mTotalEnergy;
    Mesh out = std::move(snapshots.Reference());
    if (!basis.mMean.empty())
        snapshots.Store(out, kPodMeanName, basis.mMean.data());
    std::vector<double> sigma(k), energy(k), coefficients(m * k), times(m);
    for (std::size_t i = 0; i < k; ++i) {
        snapshots.Store(out, kPodModePrefix + std::to_string(i), basis.mModes.data() + i * len);
        sigma[i] = basis.mSingular[i];
        energy[i] = basis.mTotalEnergy > 0.0 ? sigma[i] * sigma[i] / basis.mTotalEnergy : 0.0;
        result.mCapturedEnergy += energy[i];
    }
    for (std::size_t j = 0; j < m; ++j) {
        times[j] = snapshots.Time(j);
        for (std::size_t i = 0; i < k; ++i)
            coefficients[j * k + i] = basis.mCoefficients[j * r + i];
    }
    out.AddFieldData(kPodSingularValuesName, md_array(sigma, {k}));
    out.AddFieldData(kPodEnergyName, md_array(energy, {k}));
    out.AddFieldData(kPodCoefficientsName, md_array(coefficients, {m, k}));
    out.AddFieldData(kPodTimesName, md_array(times, {m}));
    result.mMesh = std::move(out);
    return result;
}

SequencePodResult sequence_pod(const SequenceInput& rInput, const SequencePodOptions& rOptions) {
    return sequence_pod(snapshot_source(rInput, rOptions.mField), rOptions);
}

SequenceDmdResult sequence_dmd(const SnapshotSource& rSource, const SequenceDmdOptions& rOptions) {
    const std::string prefix = "meshio++: sequence_dmd: ";
    if (rOptions.mRank < 0 || rOptions.mMaxDirections < 1)
        throw std::invalid_argument(prefix + "rank must not be negative and max_directions "
                                             "must be positive");
    if (rOptions.mDelays < 1)
        throw std::invalid_argument(prefix + "delays must be at least 1");
    if (!(rOptions.mTolerance >= 0.0) || !(rOptions.mTolerance < 1.0))
        throw std::invalid_argument(prefix + "tolerance must be in [0, 1)");
    if (!(rOptions.mSparsity >= 0.0) || !(rOptions.mSparsity < 1.0))
        throw std::invalid_argument(prefix + "sparsity must be in [0, 1)");
    if (!(rOptions.mTimeStep >= 0.0) || !std::isfinite(rOptions.mTimeStep))
        throw std::invalid_argument(prefix + "time_step must not be negative");
    const std::size_t m = rSource.mNumSteps;
    const std::size_t d = static_cast<std::size_t>(rOptions.mDelays);
    if (m < d + 2)
        throw std::invalid_argument(prefix + "a DMD of " + std::to_string(d) +
                                    " delay(s) needs at least " + std::to_string(d + 2) +
                                    " steps, the sequence has " + std::to_string(m));
    double dt = rOptions.mTimeStep;
    if (!(dt > 0.0)) {
        dt = 1.0;
        if (rSource.mTimes.size() == m) {
            dt = (rSource.mTimes.back() - rSource.mTimes.front()) / static_cast<double>(m - 1);
            if (!(dt > 0.0))
                throw std::invalid_argument(prefix + "the step times do not increase");
            for (std::size_t j = 0; j < m; ++j)
                if (std::abs(rSource.mTimes[j] - rSource.mTimes[0] - dt * static_cast<double>(j)) >
                    1e-6 * dt + 1e-12 * std::abs(rSource.mTimes[j]))
                    throw std::invalid_argument(
                        prefix + "the steps are not evenly spaced (step " + std::to_string(j) +
                        "); resample the sequence first, or pass time_step");
        }
    }

    MdSnapshots snapshots(rSource, rOptions.mField, rOptions.mLocation, rOptions.mMassWeighted,
                          rOptions.mMaxSnapshots, prefix.c_str());
    MdBasisOptions bo;
    bo.mDirections = static_cast<std::size_t>(rOptions.mRank > 0 ? rOptions.mRank
                                                                 : rOptions.mMaxDirections);
    bo.mSubtractMean = rOptions.mSubtractMean;
    bo.mMethod = rOptions.mMethod;
    bo.mOversampling = rOptions.mOversampling;
    bo.mPowerIterations = rOptions.mPowerIterations;
    bo.mSeed = rOptions.mSeed;
    const MdBasis basis = md_basis(snapshots, bo, prefix);
    const std::size_t len = snapshots.Length();
    std::size_t p = 0;  // the POD directions above the rounding of the smallest
    const double cut = std::max(rOptions.mTolerance, 1e-13);
    while (p < basis.mSize && basis.mSingular[p] > cut * basis.mSingular[0])
        ++p;

    // The stacked states, one per row: `cols` transitions from X to Y.
    const std::size_t rows = d * p, states = m - d + 1, cols = states - 1;
    std::vector<double> z(states * rows);
    for (std::size_t j = 0; j < states; ++j)
        for (std::size_t s = 0; s < d; ++s)
            for (std::size_t i = 0; i < p; ++i)
                z[j * rows + s * p + i] = basis.mCoefficients[(j + s) * basis.mSize + i];
    // X^T = left diag(sigma) right^T, on whichever side is the taller.
    std::vector<double> time_vectors, sigma, state_vectors;
    if (cols >= rows) {
        time_vectors.assign(z.begin(), z.begin() + static_cast<std::ptrdiff_t>(cols * rows));
        detail::jacobi_svd(time_vectors, cols, rows, sigma, state_vectors);
    } else {
        state_vectors.resize(rows * cols);
        for (std::size_t j = 0; j < cols; ++j)
            for (std::size_t i = 0; i < rows; ++i)
                state_vectors[i * cols + j] = z[j * rows + i];
        detail::jacobi_svd(state_vectors, rows, cols, sigma, time_vectors);
    }
    const std::size_t width = std::min(rows, cols);
    std::size_t r = 0;
    while (r < width && sigma[r] > cut * sigma[0] &&
           (rOptions.mRank == 0 || r < static_cast<std::size_t>(rOptions.mRank)))
        ++r;
    if (r == 0)
        throw std::invalid_argument(prefix + "the field is zero over the sequence");
    // T = Y V sigma^-1 (`rows x r`), the map from the reduced state to the next.
    std::vector<double> t(rows * r, 0.0), reduced(r * r, 0.0);
    for (std::size_t j = 0; j < cols; ++j)
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t k = 0; k < r; ++k)
                t[i * r + k] += z[(j + 1) * rows + i] * time_vectors[j * width + k] / sigma[k];
    for (std::size_t a = 0; a < r; ++a)
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t k = 0; k < r; ++k)
                reduced[a * r + k] += state_vectors[i * width + a] * t[i * r + k];
    std::vector<MdComplex> mu, vectors;
    if (!detail::real_eigen(reduced, r, mu, vectors))
        throw std::runtime_error(prefix + "the reduced eigenproblem did not converge");

    double largest = 0.0;
    for (const MdComplex& v : mu)
        largest = std::max(largest, std::abs(v));
    std::vector<MdPair> pairs;
    for (std::size_t e = 0; e < r; ++e) {
        const double size = std::abs(mu[e]);
        // A zero eigenvalue is a transient that is gone after one step.
        if (!(size > 1e-12 * largest))
            continue;
        const bool real = std::abs(mu[e].imag()) <= 1e-12 * largest;
        if (!real && mu[e].imag() < 0.0)
            continue;
        MdPair pair;
        pair.mMu = real ? MdComplex{mu[e].real(), 0.0} : mu[e];
        pair.mConjugate = !real;
        pair.mReduced.resize(r);
        for (std::size_t a = 0; a < r; ++a)
            pair.mReduced[a] = vectors[a * r + e];
        if (real) {
            std::size_t at = 0;
            for (std::size_t a = 1; a < r; ++a)
                if (std::abs(pair.mReduced[a]) > std::abs(pair.mReduced[at]))
                    at = a;
            const MdComplex turn = std::conj(pair.mReduced[at]) / std::abs(pair.mReduced[at]);
            for (MdComplex& v : pair.mReduced)
                v = {(v * turn).real(), 0.0};
        }
        // The exact mode `Y V sigma^-1 w / mu`, its first step alone.
        pair.mSpatial.assign(p, {0.0, 0.0});
        double norm = 0.0;
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t k = 0; k < r; ++k)
                pair.mSpatial[i] += t[i * r + k] * pair.mReduced[k];
            pair.mSpatial[i] /= pair.mMu;
            norm += std::norm(pair.mSpatial[i]);
        }
        norm = std::sqrt(norm);
        if (!(norm > 0.0))
            continue;
        for (MdComplex& v : pair.mSpatial)
            v /= norm;
        for (MdComplex& v : pair.mReduced)
            v /= norm;
        pairs.push_back(std::move(pair));
    }

    // The amplitudes, over every state in the directions of the map.
    std::vector<double> g(r * states, 0.0);
    for (std::size_t j = 0; j < states; ++j)
        for (std::size_t i = 0; i < rows; ++i)
            for (std::size_t a = 0; a < r; ++a)
                g[a * states + j] += state_vectors[i * width + a] * z[j * rows + i];
    std::vector<std::vector<MdComplex>> w;
    std::vector<MdComplex> all_mu;
    std::vector<std::size_t> owner;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        w.push_back(pairs[i].mReduced);
        all_mu.push_back(pairs[i].mMu);
        owner.push_back(i);
        if (pairs[i].mConjugate) {
            std::vector<MdComplex> other = pairs[i].mReduced;
            for (MdComplex& v : other)
                v = std::conj(v);
            w.push_back(std::move(other));
            all_mu.push_back(std::conj(pairs[i].mMu));
            owner.push_back(i);
        }
    }
    const MdNormal normal = md_normal_equations(w, all_mu, g, r, states);
    std::vector<std::size_t> active(all_mu.size());
    std::iota(active.begin(), active.end(), std::size_t{0});
    if (rOptions.mSparsity > 0.0 && !active.empty()) {
        std::vector<bool> keep(pairs.size(), false);
        for (const std::size_t i : md_sparse_support(normal, rOptions.mSparsity))
            keep[owner[i]] = true;
        active.clear();
        for (std::size_t i = 0; i < all_mu.size(); ++i)
            if (keep[owner[i]])
                active.push_back(i);
    }
    const std::vector<MdComplex> amplitude = md_solve(normal, active);
    std::vector<std::size_t> order;
    for (const std::size_t i : active)
        if (i == 0 || owner[i] != owner[i - 1]) {
            pairs[owner[i]].mAmplitude = pairs[owner[i]].mConjugate
                                             ? amplitude[i]
                                             : MdComplex{amplitude[i].real(), 0.0};
            order.push_back(owner[i]);
        }

    double miss = 0.0, whole = 0.0;
    for (std::size_t j = 0; j < states; ++j)
        for (std::size_t a = 0; a < r; ++a) {
            double model = 0.0;
            for (const std::size_t i : order) {
                const MdPair& pair = pairs[i];
                const double term = (pair.mReduced[a] * pair.mAmplitude *
                                     std::pow(pair.mMu, static_cast<double>(j)))
                                        .real();
                model += pair.mConjugate ? 2.0 * term : term;
            }
            miss += (g[a * states + j] - model) * (g[a * states + j] - model);
            whole += g[a * states + j] * g[a * states + j];
        }

    std::stable_sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        return std::abs(pairs[A].mAmplitude) > std::abs(pairs[B].mAmplitude);
    });

    SequenceDmdResult result;
    result.mNumSteps = static_cast<std::int64_t>(m);
    result.mRank = static_cast<std::int64_t>(r);
    result.mTimeStep = dt;
    result.mNumReads = snapshots.NumReads();
    result.mResidual = whole > 0.0 ? std::sqrt(miss / whole) : 0.0;
    Mesh out = std::move(snapshots.Reference());
    if (!basis.mMean.empty())
        snapshots.Store(out, kDmdMeanName, basis.mMean.data());
    std::vector<double> mu_real, mu_imag, growth, frequency, amplitudes;
    std::vector<double> field_real(len), field_imag(len);
    const std::string real_suffix(detail::kComplexRealSuffix);
    const std::string imag_suffix(detail::kComplexImagSuffix);
    for (const std::size_t i : order) {
        const MdPair& pair = pairs[i];
        const double size = std::abs(pair.mAmplitude);
        const MdComplex turn = size > 0.0 ? pair.mAmplitude / size : MdComplex{1.0, 0.0};
        std::fill(field_real.begin(), field_real.end(), 0.0);
        std::fill(field_imag.begin(), field_imag.end(), 0.0);
        for (std::size_t k = 0; k < p; ++k) {
            const MdComplex c = pair.mSpatial[k] * turn;
            const double* mode = basis.mModes.data() + k * len;
            for (std::size_t q = 0; q < len; ++q) {
                field_real[q] += c.real() * mode[q];
                field_imag[q] += c.imag() * mode[q];
            }
        }
        for (int side = 0; side < (pair.mConjugate ? 2 : 1); ++side) {
            const double sign = side == 0 ? 1.0 : -1.0;
            if (side == 1)
                for (double& v : field_imag)
                    v = -v;
            const std::string name = kDmdModePrefix + std::to_string(amplitudes.size());
            snapshots.Store(out, name + real_suffix, field_real.data());
            snapshots.Store(out, name + imag_suffix, field_imag.data());
            mu_real.push_back(pair.mMu.real());
            mu_imag.push_back(sign * pair.mMu.imag());
            growth.push_back(std::log(std::abs(pair.mMu)) / dt);
            frequency.push_back(sign * std::arg(pair.mMu) / (2.0 * std::numbers::pi * dt));
            amplitudes.push_back(size);
        }
    }
    const std::size_t k = amplitudes.size();
    result.mNumModes = static_cast<std::int64_t>(k);
    out.AddFieldData(kDmdEigenvaluesName + real_suffix, md_array(mu_real, {k}));
    out.AddFieldData(kDmdEigenvaluesName + imag_suffix, md_array(mu_imag, {k}));
    out.AddFieldData(kDmdGrowthName, md_array(growth, {k}));
    out.AddFieldData(kDmdFrequenciesName, md_array(frequency, {k}));
    out.AddFieldData(kDmdAmplitudesName, md_array(amplitudes, {k}));
    result.mMesh = std::move(out);
    return result;
}

SequenceDmdResult sequence_dmd(const SequenceInput& rInput, const SequenceDmdOptions& rOptions) {
    return sequence_dmd(snapshot_source(rInput, rOptions.mField), rOptions);
}

}  // namespace meshioplusplus
