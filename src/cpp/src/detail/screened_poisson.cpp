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

// Screened Poisson reconstruction on a linear octree; see the header.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>

// Project includes (private, not installed)
#include "screened_poisson.hpp"
#include "bounding_box_utils.hpp"
#include "dual_octree_contour.hpp"
#include "linear_octree.hpp"
#include "math_utils.hpp"
#include "sparse_solve.hpp"

// Project includes
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus::detail {

namespace {

/// The box over the samples' longest extent.
constexpr double kPsnBox = 1.25;
/// The coarsest leaf a sample may have: the box's margin holds one of them.
constexpr std::int32_t kPsnMinLevel = 4;
/// The samples that agree on a level.
constexpr std::size_t kPsnAgree = 16;
/// The coarsest level of the multigrid hierarchy, solved directly.
constexpr std::int32_t kPsnCoarsest = 2;
constexpr int kPsnSmoothing = 3;
constexpr double kPsnTolerance = 1e-4;
constexpr int kPsnMaxIterations = 60;
/// Rows assembled together, each batch with a scratch of its own.
constexpr std::size_t kPsnBatch = 4096;

/// The integrals of the trilinear hat functions over the unit cube, corners
/// numbered by the bits x, y, z.
struct PsnElement {
    double mStiffness[8][8] = {};
    double mGradient[8][8][3] = {};  ///< `int dN_a/dx_k N_b`

    PsnElement() {
        const double mass[2][2] = {{1.0 / 3.0, 1.0 / 6.0}, {1.0 / 6.0, 1.0 / 3.0}};
        const double stiff[2][2] = {{1.0, -1.0}, {-1.0, 1.0}};
        const double grad[2] = {-0.5, 0.5};
        for (unsigned a = 0; a < 8; ++a)
            for (unsigned b = 0; b < 8; ++b) {
                double k = 0.0;
                for (unsigned d = 0; d < 3; ++d) {
                    double s = 1.0, g = 1.0;
                    for (unsigned e = 0; e < 3; ++e) {
                        const unsigned i = (a >> e) & 1U, j = (b >> e) & 1U;
                        s *= e == d ? stiff[i][j] : mass[i][j];
                        g *= e == d ? grad[i] : mass[i][j];
                    }
                    k += s;
                    mGradient[a][b][d] = g;
                }
                mStiffness[a][b] = k;
            }
    }
};

/// The samples in lattice coordinates, with what they contribute.
struct PsnSamples {
    std::vector<Vec3> mAt;
    std::vector<Vec3> mFlux;      ///< area times normal
    std::vector<double> mScreen;  ///< the screening weight
};

/// A sparse matrix in blocks of rows, 8 bytes an entry: the matrices are most of
/// the memory, and a block's arrays are never copied once made.
struct PsnMatrix {
    struct Block {
        std::vector<std::int32_t> mStart;
        std::vector<std::int32_t> mCol;
        std::vector<float> mValue;
    };
    std::vector<Block> mBlocks;
    std::size_t mRows = 0;

    /// Calls `rF(column, value)` over row @p R.
    template <class F>
    void ForRow(std::size_t R, F&& rF) const {
        const Block& b = mBlocks[R / kPsnBatch];
        for (auto k = static_cast<std::size_t>(b.mStart[R % kPsnBatch]);
             k < static_cast<std::size_t>(b.mStart[R % kPsnBatch + 1]); ++k)
            rF(static_cast<std::size_t>(b.mCol[k]), static_cast<double>(b.mValue[k]));
    }
    void Multiply(const std::vector<double>& rX, std::vector<double>& rY) const {
        rY.resize(mRows);
        parallel_for(
            mBlocks.size(),
            [&](std::size_t b) {
                const std::size_t begin = b * kPsnBatch;
                for (std::size_t r = begin; r < std::min(mRows, begin + kPsnBatch); ++r) {
                    double s = 0.0;
                    ForRow(r, [&](std::size_t C, double V) { s += V * rX[C]; });
                    rY[r] = s;
                }
            },
            1);
    }
};

/// A row being summed: the columns met, in any order and more than once.
struct PsnRow {
    std::vector<std::pair<std::int32_t, double>> mEntries;

    void Add(std::int32_t Col, double Value) { mEntries.emplace_back(Col, Value); }
    void Flush(std::vector<std::int32_t>& rCol, std::vector<float>& rValue) {
        std::sort(mEntries.begin(), mEntries.end());
        for (std::size_t i = 0; i < mEntries.size();) {
            double s = 0.0;
            const std::int32_t c = mEntries[i].first;
            for (; i < mEntries.size() && mEntries[i].first == c; ++i)
                s += mEntries[i].second;
            rCol.push_back(c);
            rValue.push_back(static_cast<float>(s));
        }
        mEntries.clear();
    }
};

/// The matrix whose rows @p rRow adds up.
template <class F>
PsnMatrix psn_rows(std::size_t Rows, F&& rRow) {
    PsnMatrix m;
    m.mRows = Rows;
    m.mBlocks.resize((Rows + kPsnBatch - 1) / kPsnBatch);
    parallel_for(
        m.mBlocks.size(),
        [&](std::size_t b) {
            PsnRow row;
            PsnMatrix::Block made;
            made.mStart.push_back(0);
            for (std::size_t r = b * kPsnBatch; r < std::min(Rows, (b + 1) * kPsnBatch); ++r) {
                rRow(r, row);
                row.Flush(made.mCol, made.mValue);
                made.mStart.push_back(static_cast<std::int32_t>(made.mCol.size()));
            }
            m.mBlocks[b] = made;  // a copy, of the size needed
        },
        1);
    return m;
}

/// A leaf that a degree of freedom has a share in: one of its corners is the
/// degree's own node, or hangs on it with a weight of 1, 1/2 or 1/4.
struct PsnUse {
    std::uint32_t mPacked;

    PsnUse() = default;
    PsnUse(std::size_t Leaf, std::size_t Corner, double Weight)
        : mPacked((static_cast<std::uint32_t>(Leaf) << 5U) |
                  (static_cast<std::uint32_t>(Corner) << 2U) |
                  (Weight == 1.0 ? 0U : (Weight == 0.5 ? 1U : 2U))) {}
    std::size_t Leaf() const { return mPacked >> 5U; }
    std::size_t Corner() const { return (mPacked >> 2U) & 7U; }
    double Weight() const { return 1.0 / static_cast<double>(1U << (mPacked & 3U)); }
};
/// The leaves `PsnUse` can number.
constexpr std::int64_t kPsnMostLeaves = std::int64_t{1} << 27U;

/// The trilinear functions on a tree: its corners, which of them hang and on
/// which others, and the degrees of freedom, the corners that neither hang nor
/// lie on the box.
class PsnSpace {
public:
    explicit PsnSpace(LinearOctree Tree) : mTree(std::move(Tree)) {
        const std::size_t n = mTree.Size();
        std::vector<std::uint64_t> keys(8 * n);
        parallel_for(n, [&](std::size_t i) {
            const auto lo = mTree.Lo(i);
            const std::int64_t s = mTree.Span(i);
            for (std::size_t c = 0; c < 8; ++c)
                keys[8 * i + c] = NodeKey(Corner(lo, s, c));
        });
        mNodes = keys;
        parallel_sort(mNodes.begin(), mNodes.end());
        mNodes.erase(std::unique(mNodes.begin(), mNodes.end()), mNodes.end());
        mNodes.shrink_to_fit();
        mCorner.resize(n);
        parallel_for(n, [&](std::size_t i) {
            for (std::size_t c = 0; c < 8; ++c)
                mCorner[i][c] = static_cast<std::int32_t>(Find(keys[8 * i + c]));
        });
        keys = {};
        FindHanging();
        CountUses();
    }

    const LinearOctree& Tree() const { return mTree; }
    std::size_t NumNodes() const { return mNodes.size(); }
    std::size_t NumDofs() const { return mDofNode.size(); }
    const std::vector<std::uint64_t>& Nodes() const { return mNodes; }
    std::size_t DofNode(std::size_t D) const { return static_cast<std::size_t>(mDofNode[D]); }
    const std::array<std::int32_t, 8>& Corners(std::size_t Leaf) const { return mCorner[Leaf]; }

    static std::uint64_t NodeKey(const std::array<std::int64_t, 3>& rP) {
        return (static_cast<std::uint64_t>(rP[0]) << 42U) |
               (static_cast<std::uint64_t>(rP[1]) << 21U) | static_cast<std::uint64_t>(rP[2]);
    }
    static std::array<std::int64_t, 3> NodeAt(std::uint64_t Key) {
        constexpr std::uint64_t mask = (std::uint64_t{1} << 21U) - 1;
        return {static_cast<std::int64_t>(Key >> 42U),
                static_cast<std::int64_t>((Key >> 21U) & mask),
                static_cast<std::int64_t>(Key & mask)};
    }

    /// The degrees a node's value is the weighted sum of (none on the box).
    template <class F>
    void ForDofs(std::int32_t Node, F&& rF) const {
        const auto v = static_cast<std::size_t>(Node);
        if (mHang[v] < 0) {
            if (mDof[v] >= 0)
                rF(mDof[v], 1.0);
            return;
        }
        const std::array<std::int32_t, 4>& on = mHangOn[static_cast<std::size_t>(mHang[v])];
        const int count = on[2] < 0 ? 2 : 4;
        for (int k = 0; k < count; ++k)
            if (mDof[static_cast<std::size_t>(on[static_cast<std::size_t>(k)])] >= 0)
                rF(mDof[static_cast<std::size_t>(on[static_cast<std::size_t>(k)])], 1.0 / count);
    }

    /// The uses of degree @p D, ascending by leaf.
    template <class F>
    void ForUses(std::size_t D, F&& rF) const {
        for (std::size_t u = mUseStart[D]; u < mUseStart[D + 1]; ++u)
            rF(mUse[u]);
    }

    /// The nodes' values from the degrees' (0 on the box). One that hangs is
    /// never outside the range of those it hangs on, rounding included.
    void Expand(const std::vector<double>& rDofs, std::vector<double>& rOut) const {
        const auto value = [&](std::int32_t Node) {
            const std::int32_t d = mDof[static_cast<std::size_t>(Node)];
            return d < 0 ? 0.0 : rDofs[static_cast<std::size_t>(d)];
        };
        rOut.resize(NumNodes());
        parallel_for(NumNodes(), [&](std::size_t v) {
            if (mHang[v] < 0) {
                rOut[v] = value(static_cast<std::int32_t>(v));
                return;
            }
            const std::array<std::int32_t, 4>& on = mHangOn[static_cast<std::size_t>(mHang[v])];
            const double pair = value(on[0]) + value(on[1]);
            rOut[v] = on[2] < 0 ? 0.5 * pair : 0.25 * (pair + (value(on[2]) + value(on[3])));
        });
    }

    /// The hat functions of the leaf at a point in lattice coordinates.
    void Hats(std::size_t Leaf, const Vec3& rX, double (&rN)[8]) const {
        const auto lo = mTree.Lo(Leaf);
        const double inv = 1.0 / static_cast<double>(mTree.Span(Leaf));
        double t[3];
        for (std::size_t k = 0; k < 3; ++k)
            t[k] = (rX[k] - static_cast<double>(lo[k])) * inv;
        for (unsigned c = 0; c < 8; ++c)
            rN[c] = ((c & 1U) != 0U ? t[0] : 1.0 - t[0]) * ((c & 2U) != 0U ? t[1] : 1.0 - t[1]) *
                    ((c & 4U) != 0U ? t[2] : 1.0 - t[2]);
    }

    std::size_t LeafAt(const Vec3& rX) const {
        return static_cast<std::size_t>(mTree.Locate(static_cast<std::int64_t>(rX[0]),
                                                     static_cast<std::int64_t>(rX[1]),
                                                     static_cast<std::int64_t>(rX[2])));
    }

private:
    static std::array<std::int64_t, 3> Corner(const std::array<std::int64_t, 3>& rLo,
                                              std::int64_t Span, std::size_t C) {
        return {rLo[0] + ((C & 1U) != 0U ? Span : 0), rLo[1] + ((C & 2U) != 0U ? Span : 0),
                rLo[2] + ((C & 4U) != 0U ? Span : 0)};
    }
    std::int64_t Find(std::uint64_t Key) const {
        return std::lower_bound(mNodes.begin(), mNodes.end(), Key) - mNodes.begin();
    }

    /// A node hangs when a leaf around it does not have it for a corner: it is
    /// then the middle of an edge or a face of that leaf, whose corners do not
    /// hang themselves, the tree being balanced across corners.
    void FindHanging() {
        const std::size_t nv = NumNodes();
        std::vector<std::array<std::int32_t, 4>> on(nv, {-1, -1, -1, -1});
        std::vector<char> box(nv, 0);
        const std::int64_t extent = mTree.Extent(0);
        parallel_for(nv, [&](std::size_t v) {
            const auto p = NodeAt(mNodes[v]);
            for (std::size_t k = 0; k < 3; ++k)
                if (p[k] == 0 || p[k] == extent)
                    box[v] = 1;
            for (std::size_t c = 0; c < 8; ++c) {
                const std::int64_t leaf =
                    mTree.Locate(p[0] - static_cast<std::int64_t>(c & 1U),
                                 p[1] - static_cast<std::int64_t>((c >> 1U) & 1U),
                                 p[2] - static_cast<std::int64_t>((c >> 2U) & 1U));
                if (leaf < 0)
                    continue;
                const auto lo = mTree.Lo(static_cast<std::size_t>(leaf));
                const std::int64_t s = mTree.Span(static_cast<std::size_t>(leaf));
                std::size_t base = 0, middle[3], count = 0;
                for (std::size_t k = 0; k < 3; ++k) {
                    if (p[k] == lo[k] + s)
                        base |= std::size_t{1} << k;
                    else if (p[k] != lo[k])
                        middle[count++] = std::size_t{1} << k;
                }
                if (count == 0)
                    continue;
                const auto& corner = mCorner[static_cast<std::size_t>(leaf)];
                on[v][0] = corner[base];
                on[v][1] = corner[base | middle[0]];
                if (count > 1) {
                    on[v][2] = corner[base | middle[1]];
                    on[v][3] = corner[base | middle[0] | middle[1]];
                }
                return;
            }
        });
        mHang.assign(nv, -1);
        mDof.assign(nv, -1);
        for (std::size_t v = 0; v < nv; ++v) {
            if (on[v][0] >= 0) {
                mHang[v] = static_cast<std::int32_t>(mHangOn.size());
                mHangOn.push_back(on[v]);
            } else if (box[v] == 0) {
                mDof[v] = static_cast<std::int32_t>(mDofNode.size());
                mDofNode.push_back(static_cast<std::int32_t>(v));
            }
        }
    }

    void CountUses() {
        mUseStart.assign(NumDofs() + 1, 0);
        const auto each = [&](auto&& rF) {
            for (std::size_t i = 0; i < mTree.Size(); ++i)
                for (std::size_t c = 0; c < 8; ++c)
                    ForDofs(mCorner[i][c], [&](std::int32_t D, double W) {
                        rF(static_cast<std::size_t>(D), PsnUse(i, c, W));
                    });
        };
        each([&](std::size_t D, const PsnUse&) { ++mUseStart[D + 1]; });
        for (std::size_t d = 0; d < NumDofs(); ++d)
            mUseStart[d + 1] += mUseStart[d];
        mUse.resize(mUseStart.back());
        std::vector<std::size_t> fill(mUseStart.begin(), mUseStart.end() - 1);
        each([&](std::size_t D, const PsnUse& rU) { mUse[fill[D]++] = rU; });
    }

    LinearOctree mTree;
    std::vector<std::uint64_t> mNodes;  ///< the corners, ascending by x, then y, then z
    std::vector<std::array<std::int32_t, 8>> mCorner;
    std::vector<std::int32_t> mHang;  ///< per node its row in `mHangOn`, or -1
    std::vector<std::array<std::int32_t, 4>> mHangOn;
    std::vector<std::int32_t> mDof;      ///< per node, or -1
    std::vector<std::int32_t> mDofNode;  ///< per degree its node
    std::vector<std::size_t> mUseStart;
    std::vector<PsnUse> mUse;
};

/// The samples in each leaf, ascending.
struct PsnInLeaf {
    std::vector<std::int32_t> mStart;
    std::vector<std::int32_t> mSample;

    template <class F>
    void ForSamples(std::size_t Leaf, F&& rF) const {
        for (std::int32_t s = mStart[Leaf]; s < mStart[Leaf + 1]; ++s)
            rF(static_cast<std::size_t>(mSample[static_cast<std::size_t>(s)]));
    }
};

PsnInLeaf psn_samples_in_leaves(const PsnSpace& rSpace, const PsnSamples& rSamples) {
    const std::size_t m = rSamples.mAt.size();
    std::vector<std::int32_t> leaf(m);
    parallel_for(m, [&](std::size_t i) {
        leaf[i] = static_cast<std::int32_t>(rSpace.LeafAt(rSamples.mAt[i]));
    });
    PsnInLeaf out;
    out.mStart.assign(rSpace.Tree().Size() + 1, 0);
    for (const std::int32_t l : leaf)
        ++out.mStart[static_cast<std::size_t>(l) + 1];
    for (std::size_t l = 0; l < rSpace.Tree().Size(); ++l)
        out.mStart[l + 1] += out.mStart[l];
    out.mSample.resize(m);
    std::vector<std::int32_t> fill(out.mStart.begin(), out.mStart.end() - 1);
    for (std::size_t i = 0; i < m; ++i)
        out.mSample[static_cast<std::size_t>(fill[static_cast<std::size_t>(leaf[i])]++)] =
            static_cast<std::int32_t>(i);
    return out;
}

/// The operator `int grad u . grad v + sum_i w_i u(p_i) v(p_i)` on a tree. It is
/// applied leaf by leaf and never stored: its matrix would be most of the memory
/// and most of the time.
class PsnOperator {
public:
    PsnOperator(std::shared_ptr<const PsnSpace> pSpace, const PsnSamples& rSamples,
                const PsnElement& rElement)
        : mpSpace(std::move(pSpace)),
          mrSamples(rSamples),
          mrElement(rElement),
          mIn(psn_samples_in_leaves(*mpSpace, rSamples)) {}

    const PsnSpace& Space() const { return *mpSpace; }
    const PsnInLeaf& Samples() const { return mIn; }
    std::size_t Size() const { return mpSpace->NumDofs(); }

    void Multiply(const std::vector<double>& rX, std::vector<double>& rY) {
        const LinearOctree& tree = mpSpace->Tree();
        mpSpace->Expand(rX, mNodal);
        mOut.resize(tree.Size());
        parallel_for(tree.Size(), [&](std::size_t l) {
            const std::array<std::int32_t, 8>& corner = mpSpace->Corners(l);
            double u[8], y[8] = {};
            for (std::size_t c = 0; c < 8; ++c)
                u[c] = mNodal[static_cast<std::size_t>(corner[c])];
            const auto h = static_cast<double>(tree.Span(l));
            for (std::size_t a = 0; a < 8; ++a) {
                for (std::size_t b = 0; b < 8; ++b)
                    y[a] += mrElement.mStiffness[a][b] * u[b];
                y[a] *= h;
            }
            mIn.ForSamples(l, [&](std::size_t I) {
                double hat[8], at = 0.0;
                mpSpace->Hats(l, mrSamples.mAt[I], hat);
                for (std::size_t c = 0; c < 8; ++c)
                    at += hat[c] * u[c];
                for (std::size_t c = 0; c < 8; ++c)
                    y[c] += mrSamples.mScreen[I] * at * hat[c];
            });
            for (std::size_t c = 0; c < 8; ++c)
                mOut[l][c] = static_cast<float>(y[c]);
        });
        rY.resize(Size());
        parallel_for(Size(), [&](std::size_t d) {
            double sum = 0.0;
            mpSpace->ForUses(d, [&](const PsnUse& rU) {
                sum += rU.Weight() * static_cast<double>(mOut[rU.Leaf()][rU.Corner()]);
            });
            rY[d] = sum;
        });
    }

    /// The inverse of a bound on the sum of each row's magnitudes: scaled by it,
    /// the operator has no eigenvalue above 1.
    std::vector<double> InverseBound() const {
        double row = 0.0;
        for (std::size_t b = 0; b < 8; ++b)
            row += std::fabs(mrElement.mStiffness[0][b]);
        std::vector<double> out(Size());
        parallel_for(Size(), [&](std::size_t d) {
            double sum = 0.0;
            mpSpace->ForUses(d, [&](const PsnUse& rU) {
                const std::size_t l = rU.Leaf();
                double own = row * static_cast<double>(mpSpace->Tree().Span(l));
                mIn.ForSamples(l, [&](std::size_t I) {
                    double hat[8];
                    mpSpace->Hats(l, mrSamples.mAt[I], hat);
                    own += mrSamples.mScreen[I] * hat[rU.Corner()];
                });
                sum += rU.Weight() * own;
            });
            out[d] = 1.0 / sum;
        });
        return out;
    }

private:
    std::shared_ptr<const PsnSpace> mpSpace;
    const PsnSamples& mrSamples;
    const PsnElement& mrElement;
    PsnInLeaf mIn;
    std::vector<double> mNodal;              ///< scratch: the values at the corners
    std::vector<std::array<float, 8>> mOut;  ///< scratch: what each leaf gives its corners
};

/// The values of the coarse functions at the fine degrees' nodes.
PsnMatrix psn_prolong(const PsnSpace& rFine, const PsnSpace& rCoarse) {
    const auto last = static_cast<double>(rCoarse.Tree().Extent(0)) - 0.5;
    return psn_rows(rFine.NumDofs(), [&](std::size_t D, PsnRow& rRow) {
        const auto p = PsnSpace::NodeAt(rFine.Nodes()[rFine.DofNode(D)]);
        const Vec3 x{static_cast<double>(p[0]), static_cast<double>(p[1]),
                     static_cast<double>(p[2])};
        const std::size_t leaf =
            rCoarse.LeafAt({std::min(x[0], last), std::min(x[1], last), std::min(x[2], last)});
        double hat[8];
        rCoarse.Hats(leaf, x, hat);
        for (std::size_t c = 0; c < 8; ++c)
            if (hat[c] != 0.0)
                rCoarse.ForDofs(rCoarse.Corners(leaf)[c],
                                [&](std::int32_t C, double W) { rRow.Add(C, W * hat[c]); });
    });
}

PsnMatrix psn_transpose(const PsnMatrix& rA, std::size_t Cols) {
    std::vector<std::size_t> start(Cols + 1, 0);
    for (const PsnMatrix::Block& b : rA.mBlocks)
        for (const std::int32_t c : b.mCol)
            ++start[static_cast<std::size_t>(c) + 1];
    for (std::size_t c = 0; c < Cols; ++c)
        start[c + 1] += start[c];
    PsnMatrix out;
    out.mRows = Cols;
    out.mBlocks.resize((Cols + kPsnBatch - 1) / kPsnBatch);
    for (std::size_t b = 0; b < out.mBlocks.size(); ++b) {
        const std::size_t begin = b * kPsnBatch, end = std::min(Cols, begin + kPsnBatch);
        PsnMatrix::Block& block = out.mBlocks[b];
        for (std::size_t c = begin; c <= end; ++c)
            block.mStart.push_back(static_cast<std::int32_t>(start[c] - start[begin]));
        block.mCol.resize(start[end] - start[begin]);
        block.mValue.resize(start[end] - start[begin]);
    }
    std::vector<std::int32_t> filled(Cols, 0);
    for (std::size_t r = 0; r < rA.mRows; ++r)
        rA.ForRow(r, [&](std::size_t C, double V) {
            PsnMatrix::Block& block = out.mBlocks[C / kPsnBatch];
            const auto at = static_cast<std::size_t>(block.mStart[C % kPsnBatch] + filled[C]++);
            block.mCol[at] = static_cast<std::int32_t>(r);
            block.mValue[at] = static_cast<float>(V);
        });
    return out;
}

/// One level of the hierarchy.
struct PsnLevel {
    PsnOperator mOperator;
    std::vector<double> mInverse;
    PsnMatrix mFromCoarse, mToCoarse;
    std::vector<double> mB, mX, mR, mP, mT;

    explicit PsnLevel(PsnOperator Operator)
        : mOperator(std::move(Operator)), mInverse(mOperator.InverseBound()) {
        for (std::vector<double>* v : {&mB, &mX, &mR, &mP, &mT})
            v->assign(mOperator.Size(), 0.0);
    }

    /// Chebyshev steps for `A x = b` on the upper part of the spectrum, from
    /// `x` (zero when @p Zero).
    void Smooth(bool Zero) {
        const std::size_t n = mOperator.Size();
        constexpr double high = 1.0, low = high / 6.0;
        constexpr double theta = 0.5 * (high + low), delta = 0.5 * (high - low);
        double rho = delta / theta;
        if (Zero) {
            mR = mB;
        } else {
            mOperator.Multiply(mX, mT);
            parallel_for(n, [&](std::size_t i) { mR[i] = mB[i] - mT[i]; });
        }
        parallel_for(n, [&](std::size_t i) {
            mP[i] = mInverse[i] * mR[i] / theta;
            mX[i] = (Zero ? 0.0 : mX[i]) + mP[i];
        });
        for (int k = 1; k < kPsnSmoothing; ++k) {
            mOperator.Multiply(mP, mT);
            const double next = 1.0 / (2.0 * theta / delta - rho);
            parallel_for(n, [&](std::size_t i) {
                mR[i] -= mT[i];
                mP[i] = next * rho * mP[i] + 2.0 * next / delta * mInverse[i] * mR[i];
                mX[i] += mP[i];
            });
            rho = next;
        }
    }
};

/// The hierarchy as a preconditioner, finest level first.
class PsnMultigrid {
public:
    explicit PsnMultigrid(std::vector<PsnLevel> Levels) : mLevels(std::move(Levels)) {
        // The coarsest level has 27 degrees.
        PsnOperator& a = mLevels.back().mOperator;
        SparseCsr coarse;
        coarse.mRows = coarse.mCols = a.Size();
        coarse.mStart.push_back(0);
        std::vector<double> unit(a.Size(), 0.0), column;
        for (std::size_t c = 0; c < a.Size(); ++c) {
            unit[c] = 1.0;
            a.Multiply(unit, column);
            unit[c] = 0.0;
            for (std::size_t r = 0; r < a.Size(); ++r)
                if (column[r] != 0.0) {
                    coarse.mCol.push_back(r);
                    coarse.mValue.push_back(column[r]);
                }
            coarse.mStart.push_back(coarse.mCol.size());
        }
        if (!mCoarse.Factor(coarse))
            throw std::runtime_error(
                "meshio++: screened_poisson: internal error: the coarse system is singular");
    }

    PsnOperator& Operator() { return mLevels.front().mOperator; }

    void Apply(const std::vector<double>& rB, std::vector<double>& rX) {
        mLevels.front().mB = rB;
        Cycle(0);
        rX = mLevels.front().mX;
    }

private:
    void Cycle(std::size_t L) {
        PsnLevel& level = mLevels[L];
        if (L + 1 == mLevels.size()) {
            mCoarse.Solve(level.mB.data(), level.mX.data());
            return;
        }
        PsnLevel& below = mLevels[L + 1];
        level.Smooth(true);
        level.mOperator.Multiply(level.mX, level.mT);
        parallel_for(level.mR.size(),
                     [&](std::size_t i) { level.mR[i] = level.mB[i] - level.mT[i]; });
        level.mToCoarse.Multiply(level.mR, below.mB);
        Cycle(L + 1);
        level.mFromCoarse.Multiply(below.mX, level.mT);
        parallel_for(level.mX.size(), [&](std::size_t i) { level.mX[i] += level.mT[i]; });
        level.Smooth(false);
    }

    std::vector<PsnLevel> mLevels;
    CsrLdlt mCoarse;
};

/// The tree cut off at @p Level: leaves below it give way to their ancestors.
LinearOctree psn_cut(const LinearOctree& rTree, std::int32_t Level) {
    LinearOctree out;
    out.mMaxLevel = rTree.mMaxLevel;
    out.mRoots = rTree.mRoots;
    const std::uint64_t volume = std::uint64_t{1} << (3 * (rTree.mMaxLevel - Level));
    for (std::size_t i = 0; i < rTree.Size(); ++i) {
        const bool deep = static_cast<std::int32_t>(rTree.mLevel[i]) > Level;
        const std::uint64_t key = deep ? rTree.mKey[i] & ~(volume - 1) : rTree.mKey[i];
        if (deep && !out.mKey.empty() && out.mKey.back() == key)
            continue;
        out.mKey.push_back(key);
        out.mLevel.push_back(deep ? static_cast<std::uint8_t>(Level) : rTree.mLevel[i]);
    }
    return out;
}

/// The conjugate gradients on the finest level; the iterations taken.
std::int64_t psn_solve(PsnMultigrid& rGrid, const std::vector<double>& rB,
                       std::vector<double>& rX) {
    const std::size_t n = rB.size();
    std::vector<double> r = rB, z(n), p, q(n);
    rX.assign(n, 0.0);
    const double target = kPsnTolerance * std::sqrt(sparse_dot(rB.data(), rB.data(), n));
    double rz = 0.0;
    for (int it = 0; it < kPsnMaxIterations; ++it) {
        if (std::sqrt(sparse_dot(r.data(), r.data(), n)) <= target)
            return it;
        rGrid.Apply(r, z);
        const double now = sparse_dot(r.data(), z.data(), n);
        if (it == 0) {
            p = z;
        } else {
            const double beta = now / rz;
            parallel_for(n, [&](std::size_t i) { p[i] = z[i] + beta * p[i]; });
        }
        rz = now;
        rGrid.Operator().Multiply(p, q);
        const double alpha = rz / sparse_dot(p.data(), q.data(), n);
        if (!std::isfinite(alpha))
            return it;
        parallel_for(n, [&](std::size_t i) {
            rX[i] += alpha * p[i];
            r[i] -= alpha * q[i];
        });
    }
    return kPsnMaxIterations;
}

/// The normals spread onto the leaves, as the right-hand side of the system.
std::vector<double> psn_load(const PsnOperator& rOperator, const PsnSamples& rSamples,
                             const PsnElement& rElement, double Outside) {
    const PsnSpace& space = rOperator.Space();
    const LinearOctree& tree = space.Tree();
    const std::size_t n = space.NumDofs();
    // The field of normals: each degree's share of flux over its volume.
    std::array<std::vector<double>, 3> field;
    for (auto& f : field)
        f.assign(n, 0.0);
    std::vector<double> load(n, 0.0);
    parallel_for(n, [&](std::size_t d) {
        double sum[4] = {0.0, 0.0, 0.0, 0.0}, volume = 0.0;
        space.ForUses(d, [&](const PsnUse& rU) {
            const std::size_t l = rU.Leaf();
            const auto h = static_cast<double>(tree.Span(l));
            rOperator.Samples().ForSamples(l, [&](std::size_t I) {
                double hat[8];
                space.Hats(l, rSamples.mAt[I], hat);
                const double w = rU.Weight() * hat[rU.Corner()];
                for (std::size_t k = 0; k < 3; ++k)
                    sum[k] += w * rSamples.mFlux[I][k];
                sum[3] += w * rSamples.mScreen[I];
            });
            volume += rU.Weight() * h * h * h / 8.0;
        });
        for (std::size_t k = 0; k < 3; ++k)
            field[k][d] = sum[k] / volume;
        load[d] = -Outside * sum[3];
    });
    std::array<std::vector<double>, 3> nodal;
    for (std::size_t k = 0; k < 3; ++k)
        space.Expand(field[k], nodal[k]);
    parallel_for(n, [&](std::size_t d) {
        double sum = 0.0;
        space.ForUses(d, [&](const PsnUse& rU) {
            const std::size_t l = rU.Leaf();
            const auto h = static_cast<double>(tree.Span(l));
            double s = 0.0;
            for (std::size_t b = 0; b < 8; ++b)
                for (std::size_t k = 0; k < 3; ++k)
                    s += rElement.mGradient[rU.Corner()][b][k] *
                         nodal[k][static_cast<std::size_t>(space.Corners(l)[b])];
            sum += rU.Weight() * h * h * s;
        });
        load[d] += sum;
    });
    return load;
}

/// The triangles of the contour: a quadrilateral is cut along its shorter
/// diagonal, unless that is an edge of the surface already.
std::vector<std::array<std::int64_t, 3>> psn_triangles(const OctreeContour& rContour) {
    const auto& faces = rContour.mFaces.mFaces;
    const std::vector<Vec3>& p = rContour.mPoints;
    std::unordered_set<std::uint64_t> edges;
    const auto key = [](std::int64_t A, std::int64_t B) {
        return (static_cast<std::uint64_t>(std::min(A, B)) << 32U) |
               static_cast<std::uint64_t>(std::max(A, B));
    };
    edges.reserve(faces.size() * 3);
    for (const auto& f : faces) {
        const std::size_t n = f[3] < 0 ? 3 : 4;
        for (std::size_t k = 0; k < n; ++k)
            edges.insert(key(f[k], f[(k + 1) % n]));
    }
    std::vector<std::array<std::int64_t, 3>> out;
    out.reserve(2 * faces.size());
    for (const auto& f : faces) {
        if (f[3] < 0) {
            out.push_back({f[0], f[1], f[2]});
            continue;
        }
        const auto length = [&](std::size_t A, std::size_t B) {
            return MathUtils::Distance(p[static_cast<std::size_t>(f[A])],
                                       p[static_cast<std::size_t>(f[B])]);
        };
        bool first = length(0, 2) <= length(1, 3);
        if (edges.count(first ? key(f[0], f[2]) : key(f[1], f[3])) != 0)
            first = !first;
        if (first) {
            edges.insert(key(f[0], f[2]));
            out.push_back({f[0], f[1], f[2]});
            out.push_back({f[0], f[2], f[3]});
        } else {
            edges.insert(key(f[1], f[3]));
            out.push_back({f[0], f[1], f[3]});
            out.push_back({f[1], f[2], f[3]});
        }
    }
    return out;
}

/// The spaces of the trees cut off at coarser levels, down to the one solved
/// directly.
std::vector<PsnLevel> psn_hierarchy(PsnOperator Finest, const PsnSamples& rSamples,
                                    const PsnElement& rElement) {
    const std::int32_t deepest = Finest.Space().Tree().mMaxLevel;
    std::vector<PsnLevel> levels;
    levels.emplace_back(std::move(Finest));
    for (std::int32_t l = deepest - 1; l >= kPsnCoarsest; --l) {
        const PsnSpace& above = levels.back().mOperator.Space();
        LinearOctree cut = psn_cut(above.Tree(), l);
        // A level that would hardly be smaller is passed over.
        if (l > kPsnCoarsest && 2 * cut.Size() > above.Tree().Size())
            continue;
        PsnLevel coarse(
            PsnOperator(std::make_shared<const PsnSpace>(std::move(cut)), rSamples, rElement));
        levels.back().mFromCoarse = psn_prolong(above, coarse.mOperator.Space());
        levels.back().mToCoarse = psn_transpose(levels.back().mFromCoarse, coarse.mOperator.Size());
        levels.push_back(std::move(coarse));
    }
    return levels;
}

/// The mean of the function's gradients in the leaves around node @p V.
Vec3 psn_gradient(const PsnSpace& rSpace, const std::vector<double>& rValues, std::size_t V) {
    const LinearOctree& tree = rSpace.Tree();
    const auto p = PsnSpace::NodeAt(rSpace.Nodes()[V]);
    Vec3 out{0.0, 0.0, 0.0};
    for (std::size_t c = 0; c < 8; ++c) {
        const std::int64_t leaf = tree.Locate(p[0] - static_cast<std::int64_t>(c & 1U),
                                              p[1] - static_cast<std::int64_t>((c >> 1U) & 1U),
                                              p[2] - static_cast<std::int64_t>((c >> 2U) & 1U));
        if (leaf < 0)
            continue;
        const auto l = static_cast<std::size_t>(leaf);
        const auto lo = tree.Lo(l);
        const auto h = static_cast<double>(tree.Span(l));
        double t[3];
        for (std::size_t k = 0; k < 3; ++k)
            t[k] = static_cast<double>(p[k] - lo[k]) / h;
        for (std::size_t q = 0; q < 8; ++q) {
            const double u = rValues[static_cast<std::size_t>(rSpace.Corners(l)[q])] / h;
            for (std::size_t k = 0; k < 3; ++k) {
                double g = ((q >> k) & 1U) != 0U ? u : -u;
                for (std::size_t e = 0; e < 3; ++e)
                    if (e != k)
                        g *= ((q >> e) & 1U) != 0U ? t[e] : 1.0 - t[e];
                out[k] += g;
            }
        }
    }
    return out;
}

/// The surface where @p Values, one per corner of the tree, cross zero. Only the
/// leaves crossed and their corners are looked at, and @p pSpace is let go of
/// once those are known.
OctreeContour psn_contour(std::shared_ptr<const PsnSpace> pSpace, std::vector<double> Values,
                          const Vec3& rOrigin, double Step) {
    const LinearOctree tree = pSpace->Tree();
    std::vector<char> crossed(tree.Size(), 0);
    parallel_for(tree.Size(), [&](std::size_t l) {
        std::size_t positive = 0;
        for (const std::int32_t v : pSpace->Corners(l))
            positive += Values[static_cast<std::size_t>(v)] >= 0.0 ? 1U : 0U;
        crossed[l] = static_cast<char>(positive > 0 && positive < 8);
    });
    std::vector<char> used(Values.size(), 0);
    for (std::size_t l = 0; l < tree.Size(); ++l)
        if (crossed[l] != 0)
            for (const std::int32_t v : pSpace->Corners(l))
                used[static_cast<std::size_t>(v)] = 1;
    std::vector<std::size_t> nodes;
    for (std::size_t v = 0; v < used.size(); ++v)
        if (used[v] != 0)
            nodes.push_back(v);
    std::vector<std::array<std::int64_t, 3>> corners(nodes.size());
    std::vector<double> values(nodes.size());
    std::vector<Vec3> gradients(nodes.size());
    parallel_for(nodes.size(), [&](std::size_t i) {
        corners[i] = PsnSpace::NodeAt(pSpace->Nodes()[nodes[i]]);
        values[i] = Values[nodes[i]];
        gradients[i] = psn_gradient(*pSpace, Values, nodes[i]);
    });
    pSpace.reset();
    Values = {};
    nodes = {};
    const OctreeComplex complex = octree_complex(tree, std::move(corners), values, crossed);
    return dual_octree_contour(tree, complex, rOrigin, Step, values, &gradients);
}

/// The tree with a leaf of its level at every sample, and the seven leaves the
/// sample is nearest, so that the functions around it are of its size; balanced.
LinearOctree psn_tree(const std::vector<Vec3>& rAt, const std::vector<std::int32_t>& rLevel,
                      std::int32_t Deepest, std::int64_t MaxLeaves) {
    LinearOctree tree = linear_octree_roots({1, 1, 1}, Deepest);
    const std::size_t m = rAt.size();
    const std::int64_t extent = tree.Extent(0);
    const std::int64_t most = std::min(MaxLeaves, kPsnMostLeaves);
    std::vector<std::pair<std::uint64_t, std::int32_t>> required(8 * m);
    parallel_for(m, [&](std::size_t i) {
        const std::int64_t s = std::int64_t{1} << (Deepest - rLevel[i]);
        for (std::size_t q = 0; q < 8; ++q) {
            std::array<std::int64_t, 3> c{};
            for (std::size_t k = 0; k < 3; ++k) {
                const double x = rAt[i][k] / static_cast<double>(s) - 0.5;
                const auto lo = static_cast<std::int64_t>(std::floor(x));
                c[k] = std::clamp<std::int64_t>(lo + static_cast<std::int64_t>((q >> k) & 1U), 0,
                                                extent / s - 1) *
                       s;
            }
            required[8 * i + q] = {linoct_key(c[0], c[1], c[2]), rLevel[i]};
        }
    });
    parallel_sort(required.begin(), required.end());
    required.erase(std::unique(required.begin(), required.end()), required.end());
    linear_octree_require(tree, std::move(required), most);
    linear_octree_balance(tree, OctreeAdjacency::Full, most);
    return tree;
}

}  // namespace

ScreenedPoissonResult screened_poisson(const PointKnn& rCloud, const std::vector<Vec3>& rNormals,
                                       const std::vector<double>& rAreas,
                                       const ScreenedPoissonOptions& rOptions) {
    const std::vector<Vec3>& points = rCloud.Points();
    const std::size_t m = points.size();
    const BoundingBox3 box = BoundingBoxUtils::FromPoints(points);
    const double size = kPsnBox * BoundingBoxUtils::MaxExtent(box);
    const Vec3 centre = vec3_scale(vec3_add(box.mMin, box.mMax), 0.5);
    const Vec3 origin{centre[0] - 0.5 * size, centre[1] - 0.5 * size, centre[2] - 0.5 * size};

    // Each sample asks for a leaf whose face its neighbours fill as wanted.
    // Neighbours agree on it, or the scatter of their areas would refine at
    // random.
    std::vector<std::int32_t> level(m);
    std::vector<double> wanted(m);
    const auto deepest_allowed = static_cast<double>(std::max(rOptions.mDepth, kPsnMinLevel));
    parallel_for(m, [&](std::size_t i) {
        const double edge = std::sqrt(rOptions.mSamplesPerNode * rAreas[i]);
        wanted[i] =
            edge > 0.0 ? std::min(std::log2(size / edge), deepest_allowed) : deepest_allowed;
    });
    parallel_for(m, [&](std::size_t i) {
        std::pair<double, std::int64_t> near[kPsnAgree];
        const std::size_t got = rCloud.KNearest(points[i], kPsnAgree, near);
        double l = 0.0;
        for (std::size_t j = 0; j < got; ++j)
            l += wanted[static_cast<std::size_t>(near[j].second)];
        l = std::round(l / static_cast<double>(got));
        level[i] = static_cast<std::int32_t>(
            std::clamp(l, static_cast<double>(kPsnMinLevel), deepest_allowed));
    });
    const std::int32_t deepest = *std::max_element(level.begin(), level.end());

    ScreenedPoissonResult result;
    result.mDepth = deepest;
    const double step = std::ldexp(size, -deepest);
    result.mCellSize = step;
    PsnSamples samples;
    samples.mAt.resize(m);
    samples.mFlux.resize(m);
    samples.mScreen.resize(m);
    double total = 0.0, outward = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            samples.mAt[i][k] = (points[i][k] - origin[k]) / step;
            samples.mFlux[i][k] = rNormals[i][k] * rAreas[i] / (step * step);
        }
        total += rAreas[i];
        outward += rAreas[i] * vec3_dot(vec3_sub(points[i], centre), rNormals[i]);
    }

    auto fine = std::make_shared<const PsnSpace>(
        psn_tree(samples.mAt, level, deepest, rOptions.mMaxLeaves));
    const LinearOctree& tree = fine->Tree();
    result.mNumLeaves = static_cast<std::int64_t>(tree.Size());
    // The screening is worth the smoothness at the scale of a leaf.
    parallel_for(m, [&](std::size_t i) {
        const auto leaf =
            static_cast<std::size_t>(tree.Locate(static_cast<std::int64_t>(samples.mAt[i][0]),
                                                 static_cast<std::int64_t>(samples.mAt[i][1]),
                                                 static_cast<std::int64_t>(samples.mAt[i][2])));
        samples.mScreen[i] = rOptions.mPointWeight * rAreas[i] / (step * step) /
                             static_cast<double>(tree.Span(leaf));
    });

    const double outside = outward < 0.0 ? -0.5 : 0.5;
    result.mNumCorners = static_cast<std::int64_t>(fine->NumNodes());
    std::vector<double> values(fine->NumNodes());
    {
        const PsnElement element;
        PsnOperator finest(fine, samples, element);
        const std::vector<double> load = psn_load(finest, samples, element, outside);
        PsnMultigrid grid(psn_hierarchy(std::move(finest), samples, element));
        std::vector<double> solution;
        result.mIterations = psn_solve(grid, load, solution);
        fine->Expand(solution, values);
    }
    // The level set through the samples.
    std::vector<double> at(m);
    parallel_for(m, [&](std::size_t i) {
        const std::size_t leaf = fine->LeafAt(samples.mAt[i]);
        double hat[8], s = 0.0;
        fine->Hats(leaf, samples.mAt[i], hat);
        for (std::size_t c = 0; c < 8; ++c)
            s += hat[c] * values[static_cast<std::size_t>(fine->Corners(leaf)[c])];
        at[i] = s;
    });
    double level_set = 0.0;
    for (std::size_t i = 0; i < m; ++i)
        level_set += rAreas[i] * at[i];
    level_set = total > 0.0 ? level_set / total : 0.0;
    result.mIsoValue = level_set + outside;
    parallel_for(values.size(), [&](std::size_t v) { values[v] -= level_set; });
    OctreeContour contour = psn_contour(std::move(fine), std::move(values), origin, step);
    result.mTriangles = psn_triangles(contour);
    result.mPoints = std::move(contour.mPoints);
    return result;
}

}  // namespace meshioplusplus::detail
