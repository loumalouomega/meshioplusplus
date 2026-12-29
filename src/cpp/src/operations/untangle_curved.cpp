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
// Prove the sign of curved cells' Jacobians and mend the folded ones (roadmap
// 16.1). See operations/untangle_curved.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/bernstein_jacobian.hpp"
#include "../detail/curved_barrier.hpp"
#include "../detail/mesh_edit.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

[[noreturn]] void uc_fail(const char* pOp, const std::string& rWhat) {
    throw std::invalid_argument("meshio++: " + std::string(pOp) + ": " + rWhat);
}

/// The surface and volume cells of a mesh that have a table.
struct UcCells {
    std::vector<detail::BarrierCell> mCells;
    std::vector<std::int64_t> mConn;
    /// Per block, where its cells start in mCells, or -1 when it is not known.
    std::vector<std::int64_t> mFirst;
    std::vector<std::uint8_t> mSkippedNode;  ///< a point of a cell without a table
    std::int64_t mNumSkipped = 0;
    std::vector<double> mX;

    void Load(std::size_t Cell, std::vector<Vec3>& rX) const {
        const detail::BarrierCell& c = mCells[Cell];
        rX.resize(c.mpElement->mNumNodes);
        for (std::size_t i = 0; i < rX.size(); ++i) {
            const auto p = 3 * static_cast<std::size_t>(mConn[c.mFirst + i]);
            rX[i] = {mX[p], mX[p + 1], mX[p + 2]};
        }
    }
};

/// Gather the cells of dimension Low to 3.
UcCells uc_gather(const char* pOp, const Mesh& rMesh, int Low) {
    UcCells out;
    out.mX = detail::mesh_edit_points(rMesh);
    const std::size_t np = rMesh.NumPoints();
    out.mSkippedNode.assign(np, 0);
    const auto check = [&](std::int64_t P) {
        if (P < 0 || static_cast<std::size_t>(P) >= np)
            uc_fail(pOp, "a cell names a point the mesh does not have");
        return static_cast<std::size_t>(P);
    };
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        out.mFirst.push_back(-1);
        const std::size_t nc = cells.NumCells();
        const CellType type = cell_type_from_name(cells.Type());
        const int dim =
            cells.IsPolyhedron() ? 3 : (cells.IsRagged() ? 2 : cell_type_dimension(type));
        if (dim < Low)
            continue;
        if (cells.IsRagged()) {
            out.mNumSkipped += static_cast<std::int64_t>(nc);
            for (std::size_t c = 0; c < nc; ++c) {
                if (cells.IsPolyhedron()) {
                    for (std::size_t f = 0; f < cells.NumFaces(c); ++f) {
                        const auto [face, size] = cells.Face(c, f);
                        for (std::size_t i = 0; i < size; ++i)
                            out.mSkippedNode[check(face[i])] = 1;
                    }
                } else {
                    for (std::size_t i = 0; i < cells.RowSize(c); ++i)
                        out.mSkippedNode[check(cells.Row(c)[i])] = 1;
                }
            }
            continue;
        }
        const std::size_t n = cells.NodesPerCell();
        const detail::Int64View conn(cells.Conn());
        const detail::BernsteinElement* element = detail::bernstein_element(type, n);
        if (element == nullptr) {
            out.mNumSkipped += static_cast<std::int64_t>(nc);
            for (std::size_t i = 0; i < nc * n; ++i)
                out.mSkippedNode[check(conn[i])] = 1;
            continue;
        }
        out.mFirst.back() = static_cast<std::int64_t>(out.mCells.size());
        for (std::size_t c = 0; c < nc; ++c) {
            out.mCells.push_back({element, out.mConn.size(), {0.0, 0.0, 1.0}});
            for (std::size_t i = 0; i < n; ++i) {
                check(conn[n * c + i]);
                out.mConn.push_back(conn[n * c + i]);
            }
        }
    }
    // A surface cell in space is measured against its own straight sides.
    if (rMesh.PointDim() > 2)
        parallel_for(out.mCells.size(), [&](std::size_t c) {
            if (out.mCells[c].mpElement->mDim != 2)
                return;
            std::vector<Vec3> x;
            out.Load(c, x);
            out.mCells[c].mNormal =
                detail::bernstein_corner_normal(*out.mCells[c].mpElement, x.data());
        });
    return out;
}

double uc_scaled(const detail::JacobianBounds& rB) {
    return rB.mLargest > 0.0 ? rB.mLower / rB.mLargest : 0.0;
}

std::vector<detail::JacobianBounds> uc_check(const UcCells& rCells, std::size_t MaxParts,
                                             bool Tighten) {
    std::vector<detail::JacobianBounds> out(rCells.mCells.size());
    parallel_for(out.size(), [&](std::size_t c) {
        static thread_local detail::BernsteinScratch scratch;
        static thread_local std::vector<Vec3> x;
        static thread_local std::vector<double> b;
        const detail::BarrierCell& cell = rCells.mCells[c];
        rCells.Load(c, x);
        b.resize(cell.mpElement->mNumCoefficients);
        detail::bernstein_coefficients(*cell.mpElement, x.data(), cell.mNormal, b.data(), scratch);
        out[c] = detail::bernstein_bounds(*cell.mpElement, b.data(), MaxParts, Tighten);
    });
    return out;
}

/// The corners of every facet of a cell with this many corners.
std::vector<std::vector<int>> uc_facets(int Dim, std::size_t Corners) {
    std::vector<std::vector<int>> out;
    if (Dim == 2) {
        for (std::size_t i = 0; i < Corners; ++i)
            out.push_back({static_cast<int>(i), static_cast<int>((i + 1) % Corners)});
        return out;
    }
    const CellType linear =
        Corners == 4 ? CellType::Tetra : (Corners == 6 ? CellType::Wedge : CellType::Hexahedron);
    for (const auto& f : detail::cell_faces(linear))
        out.emplace_back(f.mNodes.begin(), f.mNodes.begin() + f.mNumCorners);
    return out;
}

/// Per point, whether it lies on a facet of one cell only.
std::vector<std::uint8_t> uc_boundary(const UcCells& rCells, std::size_t NumPoints) {
    struct Use {
        std::array<std::int64_t, 4> mKey;
        std::size_t mCell;
        std::size_t mFacet;
    };
    std::vector<Use> uses;
    for (std::size_t c = 0; c < rCells.mCells.size(); ++c) {
        const detail::BernsteinElement& e = *rCells.mCells[c].mpElement;
        const auto facets = uc_facets(e.mDim, e.mNumCorners);
        for (std::size_t f = 0; f < facets.size(); ++f) {
            Use u{{-1, -1, -1, -1}, c, f};
            for (std::size_t i = 0; i < facets[f].size(); ++i)
                u.mKey[i] =
                    rCells.mConn[rCells.mCells[c].mFirst + static_cast<std::size_t>(facets[f][i])];
            std::sort(u.mKey.begin(), u.mKey.end());
            uses.push_back(u);
        }
    }
    std::sort(uses.begin(), uses.end(), [](const Use& rA, const Use& rB) {
        return rA.mKey != rB.mKey ? rA.mKey < rB.mKey
                                  : std::pair(rA.mCell, rA.mFacet) < std::pair(rB.mCell, rB.mFacet);
    });
    std::vector<std::uint8_t> on(NumPoints, 0);
    for (std::size_t i = 0; i < uses.size(); ++i) {
        if ((i > 0 && uses[i - 1].mKey == uses[i].mKey) ||
            (i + 1 < uses.size() && uses[i + 1].mKey == uses[i].mKey))
            continue;
        const detail::BarrierCell& cell = rCells.mCells[uses[i].mCell];
        const detail::BernsteinElement& e = *cell.mpElement;
        const std::vector<int> facet = uc_facets(e.mDim, e.mNumCorners)[uses[i].mFacet];
        for (std::size_t n = 0; n < e.mNumNodes; ++n) {
            bool inside = true;
            for (std::size_t c = 0; c < e.mNumCorners; ++c)
                inside = inside &&
                         (e.Weight(n, c) == 0.0 || std::find(facet.begin(), facet.end(),
                                                             static_cast<int>(c)) != facet.end());
            if (inside)
                on[static_cast<std::size_t>(rCells.mConn[cell.mFirst + n])] = 1;
        }
    }
    return on;
}

/// Per point, the normal of the plane all its surface cells lie in, or zero.
std::vector<Vec3> uc_planes(const UcCells& rCells, std::size_t NumPoints) {
    std::vector<Vec3> plane(NumPoints, Vec3{0.0, 0.0, 0.0});
    std::vector<std::uint8_t> state(NumPoints, 0);  // 1 has a plane, 2 has none
    std::vector<Vec3> x;
    for (std::size_t c = 0; c < rCells.mCells.size(); ++c) {
        const detail::BarrierCell& cell = rCells.mCells[c];
        rCells.Load(c, x);
        double size = 0.0;
        double off = 0.0;
        for (const Vec3& p : x) {
            const Vec3 d = detail::vec3_sub(p, x[0]);
            size = std::max(size, detail::vec3_norm(d));
            off = std::max(off, std::fabs(detail::vec3_dot(d, cell.mNormal)));
        }
        const bool flat = detail::vec3_norm(cell.mNormal) > 0.0 && off <= 1e-7 * size;
        for (std::size_t i = 0; i < x.size(); ++i) {
            const auto p = static_cast<std::size_t>(rCells.mConn[cell.mFirst + i]);
            if (state[p] == 0) {
                plane[p] = cell.mNormal;
                state[p] = flat ? 1 : 2;
            } else if (state[p] == 1 && (!flat || std::fabs(detail::vec3_dot(
                                                      plane[p], cell.mNormal)) < 1.0 - 1e-10)) {
                state[p] = 2;
            }
        }
    }
    for (std::size_t p = 0; p < NumPoints; ++p)
        if (state[p] == 2)
            plane[p] = {0.0, 0.0, 0.0};
    return plane;
}

std::string uc_skipped(std::int64_t N) {
    return std::to_string(N) +
           " cell(s) of types without a proof (pyramids, polyhedra, orders "
           "above 4) are not checked";
}

}  // namespace

CheckCurvedJacobianResult check_curved_jacobian(const Mesh& rMesh,
                                                const CheckCurvedJacobianOptions& rOptions) {
    const char* op = "check_curved_jacobian";
    if (rOptions.mMaxParts < 1)
        uc_fail(op, "a cell needs at least one part");
    const UcCells cells = uc_gather(op, rMesh, 2);
    const std::vector<detail::JacobianBounds> bounds =
        uc_check(cells, static_cast<std::size_t>(rOptions.mMaxParts), rOptions.mTighten);
    CheckCurvedJacobianResult result;
    result.mNumChecked = static_cast<std::int64_t>(bounds.size());
    result.mNumSkipped = cells.mNumSkipped;
    std::vector<std::array<NDArray, 3>> real(rMesh.NumCellBlocks());
    std::vector<NDArray> status;
    std::int64_t global = 0;
    std::size_t at = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::size_t nc = rMesh.Cells(b).NumCells();
        if (rOptions.mAttach) {
            for (NDArray& a : real[b]) {
                a = NDArray::Uninit(DType::Float64, {nc});
                std::fill_n(a.As<double>(), nc, std::numeric_limits<double>::quiet_NaN());
            }
            status.push_back(NDArray::Uninit(DType::Int32, {nc}));
            std::fill_n(status.back().As<std::int32_t>(), nc, -2);
        }
        for (std::size_t c = 0; cells.mFirst[b] >= 0 && c < nc; ++c, ++at) {
            const detail::JacobianBounds& v = bounds[at];
            const double scaled = uc_scaled(v);
            result.mNumValid += v.mVerdict == detail::JacobianVerdict::Valid ? 1 : 0;
            result.mNumInvalid += v.mVerdict == detail::JacobianVerdict::Invalid ? 1 : 0;
            result.mNumUndecided += v.mVerdict == detail::JacobianVerdict::Undecided ? 1 : 0;
            if (at == 0 || scaled < result.mMinScaled) {
                result.mMinScaled = scaled;
                result.mWorstCell = global + static_cast<std::int64_t>(c);
            }
            result.mMinBound = at == 0 ? v.mLower : std::min(result.mMinBound, v.mLower);
            result.mMinSampled = at == 0 ? v.mSampled : std::min(result.mMinSampled, v.mSampled);
            if (rOptions.mAttach) {
                real[b][0].As<double>()[c] = v.mLower;
                real[b][1].As<double>()[c] = v.mSampled;
                real[b][2].As<double>()[c] = scaled;
                status.back().As<std::int32_t>()[c] = static_cast<std::int32_t>(v.mVerdict);
            }
        }
        global += static_cast<std::int64_t>(nc);
    }
    result.mMesh = detail::clone_mesh(rMesh);
    if (rOptions.mAttach) {
        const char* names[3] = {kCurvedBoundName, kCurvedSampledName, kCurvedScaledName};
        for (std::size_t k = 0; k < 3; ++k) {
            std::vector<NDArray> blocks;
            blocks.reserve(real.size());
            for (auto& r : real)
                blocks.push_back(std::move(r[k]));
            result.mMesh.AddCellData(names[k], std::move(blocks));
        }
        result.mMesh.AddCellData(kCurvedStatusName, std::move(status));
    }
    if (result.mNumSkipped > 0) {
        result.mWarnings.push_back(uc_skipped(result.mNumSkipped));
        log::warn("{}: {}", op, result.mWarnings.back());
    }
    return result;
}

UntangleCurvedResult untangle_curved(const Mesh& rMesh, const UntangleCurvedOptions& rOptions) {
    const char* op = "untangle_curved";
    const std::size_t np = rMesh.NumPoints();
    if (!rOptions.mFrozen.empty() && rOptions.mFrozen.size() != np)
        uc_fail(op, "the frozen mask needs one entry per point");
    if (!(rOptions.mTarget >= 0.0 && rOptions.mTarget < 1.0))
        uc_fail(op, "the target must be in [0, 1)");
    if (rOptions.mMaxIterations < 1)
        uc_fail(op, "there must be at least one iteration");
    if (rOptions.mRings < 0)
        uc_fail(op, "the number of rings cannot be negative");
    UcCells cells = uc_gather(op, rMesh, 3);
    if (cells.mCells.empty() && cells.mNumSkipped == 0)
        cells = uc_gather(op, rMesh, 2);
    if (cells.mCells.empty())
        uc_fail(op, "the mesh has no cell of a type it knows");
    UntangleCurvedResult result;
    result.mNumChecked = static_cast<std::int64_t>(cells.mCells.size());
    result.mNumSkipped = cells.mNumSkipped;
    const auto measure = [&](std::int64_t& rInvalid, double& rScaled) {
        const auto bounds = uc_check(cells, 4096, false);
        rInvalid = 0;
        rScaled = std::numeric_limits<double>::infinity();
        for (const detail::JacobianBounds& b : bounds) {
            rInvalid += b.mVerdict == detail::JacobianVerdict::Valid ? 0 : 1;
            rScaled = std::min(rScaled, uc_scaled(b));
        }
    };
    measure(result.mNumInvalidBefore, result.mMinScaledBefore);

    // What may move, and in which directions.
    const bool surface = cells.mCells.front().mpElement->mDim == 2;
    std::vector<std::uint8_t> fixed =
        rOptions.mFixBoundary ? uc_boundary(cells, np) : std::vector<std::uint8_t>(np, 0);
    const std::vector<Vec3> plane = surface ? uc_planes(cells, np) : std::vector<Vec3>();
    std::vector<std::uint8_t> corner(np, 0);
    std::vector<std::uint8_t> used(np, 0);
    for (const detail::BarrierCell& c : cells.mCells)
        for (std::size_t i = 0; i < c.mpElement->mNumNodes; ++i) {
            const auto p = static_cast<std::size_t>(cells.mConn[c.mFirst + i]);
            used[p] = 1;
            corner[p] = corner[p] || c.mpElement->IsCorner(i);
        }
    std::vector<detail::BarrierNode> nodes;
    for (std::size_t p = 0; p < np; ++p) {
        const bool frozen = !rOptions.mFrozen.empty() && rOptions.mFrozen[p] != 0;
        const bool bent = surface && !(detail::vec3_norm(plane[p]) > 0.0);
        if (!used[p] || fixed[p] || frozen || bent || cells.mSkippedNode[p] ||
            (corner[p] && !rOptions.mMoveCorners))
            continue;
        nodes.push_back({static_cast<std::int64_t>(p), corner[p] != 0});
    }
    detail::BarrierMotion motion;
    if (surface) {
        const auto axes = [&](std::size_t N) {
            const Vec3& n = plane[static_cast<std::size_t>(nodes[N].mPoint)];
            const Vec3 seed = std::fabs(n[0]) < 0.6 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
            const Vec3 a = detail::vec3_normalize(detail::vec3_cross(n, seed));
            return std::pair{a, detail::vec3_cross(n, a)};
        };
        motion.mAxes = [&, axes](std::size_t N, std::array<Vec3, 3>& rAxes) {
            std::tie(rAxes[0], rAxes[1]) = axes(N);
            return 2;
        };
        motion.mPlace = [&, axes](std::size_t N, const std::array<double, 3>& rD) {
            const double* x = cells.mX.data() + 3 * nodes[N].mPoint;
            const auto [a, b] = axes(N);
            return detail::vec3_add(
                Vec3{x[0], x[1], x[2]},
                detail::vec3_add(detail::vec3_scale(a, rD[0]), detail::vec3_scale(b, rD[1])));
        };
        motion.mKeep = [](std::size_t, const std::array<double, 3>&) {};
    }
    detail::BarrierOptions barrier;
    barrier.mTarget = rOptions.mTarget;
    barrier.mMaxSweeps = rOptions.mMaxIterations;
    barrier.mRings = rOptions.mRings;
    const std::vector<double> before = cells.mX;
    const detail::BarrierReport report = detail::curved_barrier_untangle(
        cells.mCells, cells.mConn, cells.mX.data(), nodes, motion, barrier);
    result.mIterations = report.mSweeps;
    measure(result.mNumInvalidAfter, result.mMinScaledAfter);
    if (result.mNumInvalidAfter > result.mNumInvalidBefore) {
        cells.mX = before;
        result.mNumInvalidAfter = result.mNumInvalidBefore;
        result.mMinScaledAfter = result.mMinScaledBefore;
    }
    const std::size_t dim = rMesh.PointDim();
    const DType in = rMesh.Points().Dtype();
    NDArray points = detail::data_owned_copy(rMesh.Points());
    if (in != DType::Float32 && in != DType::Float64)
        points = NDArray::Uninit(DType::Float64, {np, dim});
    {
        detail::DoubleSink sink(points, 0, np * dim);
        for (std::size_t p = 0; p < np; ++p) {
            double moved = 0.0;
            for (std::size_t d = 0; d < std::min<std::size_t>(dim, 3); ++d) {
                sink.Data()[dim * p + d] = cells.mX[3 * p + d];
                const double e = cells.mX[3 * p + d] - before[3 * p + d];
                moved += e * e;
            }
            result.mNumMoved += moved > 0.0 ? 1 : 0;
            result.mMaxDisplacement = std::max(result.mMaxDisplacement, std::sqrt(moved));
        }
        sink.Commit();
    }
    result.mMesh = detail::clone_mesh(rMesh);
    result.mMesh.AssignPoints(std::move(points));
    if (result.mNumSkipped > 0)
        result.mWarnings.push_back(uc_skipped(result.mNumSkipped));
    if (result.mNumInvalidAfter > 0)
        result.mWarnings.push_back(std::to_string(result.mNumInvalidAfter) +
                                   " cell(s) are still not proved valid");
    for (const std::string& w : result.mWarnings)
        log::warn("{}: {}", op, w);
    return result;
}

}  // namespace meshioplusplus
