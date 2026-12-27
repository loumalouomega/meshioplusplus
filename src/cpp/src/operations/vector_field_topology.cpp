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
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/spatial_hash.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/dense_eigen.hpp"
#include "../detail/lsq_fit.hpp"
#include "../detail/lumped_measures.hpp"
#include "../detail/patch_recovery.hpp"
#include "../detail/point_field_check.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/streamlines.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;
using VftRef = std::array<double, 3>;

constexpr const char* kVftPrefix = "meshio++: vector_field_topology: ";

/// One zero: where, in which cell, and the Jacobian there (row-major 3 x 3)
/// with the plane it is read in (2-D cells).
struct VftZero {
    Vec3 mPos{0.0, 0.0, 0.0};
    std::int64_t mCell = -1;
    std::array<double, 9> mJacobian{};
    Vec3 mAxis[3];
};

/// The in-plane frame of a 2-D cell from its corners, or the global axes.
bool vft_frame(const std::vector<Vec3>& rPoints, std::size_t NumCorners, int Dim, Vec3* pAxis) {
    pAxis[0] = {1.0, 0.0, 0.0};
    pAxis[1] = {0.0, 1.0, 0.0};
    pAxis[2] = {0.0, 0.0, 1.0};
    if (Dim == 3)
        return true;
    Vec3 normal{0.0, 0.0, 0.0};
    for (std::size_t i = 1; i + 1 < NumCorners; ++i)
        normal = detail::vec3_add(normal,
                                  detail::vec3_cross(detail::vec3_sub(rPoints[i], rPoints[0]),
                                                     detail::vec3_sub(rPoints[i + 1], rPoints[0])));
    normal = detail::vec3_normalize(normal);
    if (!(detail::vec3_norm_sq(normal) > 0.0))
        return false;
    // A mesh in the xy plane keeps the global axes, so its numbers are its own.
    if (normal[0] == 0.0 && normal[1] == 0.0)
        return true;
    pAxis[2] = normal;
    detail::lsq_frame(normal.data(), pAxis[0].data(), pAxis[1].data());
    return true;
}

/// Solves the `Dim`-square system with columns `pA[0..Dim)`, or returns false
/// when it is singular next to the length of its columns.
bool vft_solve(const Vec3* pA, const Vec3& rB, int Dim, double* pX) {
    double scale = 1.0;
    for (int j = 0; j < Dim; ++j)
        scale *= detail::vec3_norm(pA[j]);
    if (Dim == 2) {
        const double det = pA[0][0] * pA[1][1] - pA[1][0] * pA[0][1];
        if (!(std::abs(det) > 1e-12 * scale))
            return false;
        pX[0] = (rB[0] * pA[1][1] - pA[1][0] * rB[1]) / det;
        pX[1] = (pA[0][0] * rB[1] - rB[0] * pA[0][1]) / det;
        return true;
    }
    const double det = detail::triple_product(pA[0], pA[1], pA[2]);
    if (!(std::abs(det) > 1e-12 * scale))
        return false;
    pX[0] = detail::triple_product(rB, pA[1], pA[2]) / det;
    pX[1] = detail::triple_product(pA[0], rB, pA[2]) / det;
    pX[2] = detail::triple_product(pA[0], pA[1], rB) / det;
    return true;
}

/// Whether every component takes both signs (or a zero) over the values.
bool vft_may_vanish(const std::vector<Vec3>& rValues, int Dim) {
    for (int d = 0; d < Dim; ++d) {
        bool low = false, high = false;
        for (const Vec3& v : rValues) {
            low = low || v[static_cast<std::size_t>(d)] <= 0.0;
            high = high || v[static_cast<std::size_t>(d)] >= 0.0;
        }
        if (!low || !high)
            return false;
    }
    return true;
}

/// What a block needs once: its element, its seeds, and the matrix that turns
/// the nodal values into Bernstein ones, whose hull contains the field.
struct VftBlock {
    CellType mType = CellType::Custom;
    detail::ReferenceElementInfo mInfo;
    std::size_t mNumCorners = 0;
    std::vector<VftRef> mSeeds;
    std::vector<double> mToBezier;
    bool mFilter = true;
    bool mSimplex = false;
};

/// The reference points where the interpolated in-plane values vanish.
void vft_cell_zeros(const VftBlock& rBlock, const std::vector<Vec3>& rLocal, double Tolerance,
                    std::int64_t MaxIterations, std::vector<VftRef>& rOut) {
    const std::size_t k = rLocal.size();
    const int dim = rBlock.mInfo.mDim;
    rOut.clear();
    if (rBlock.mFilter) {
        if (rBlock.mToBezier.empty()) {
            if (!vft_may_vanish(rLocal, dim))
                return;
        } else {
            std::vector<Vec3> control(k, Vec3{0.0, 0.0, 0.0});
            for (std::size_t i = 0; i < k; ++i)
                for (std::size_t j = 0; j < k; ++j)
                    control[i] = detail::vec3_add(
                        control[i], detail::vec3_scale(rLocal[j], rBlock.mToBezier[i * k + j]));
            if (!vft_may_vanish(control, dim))
                return;
        }
    }
    if (rBlock.mSimplex) {
        Vec3 columns[3];
        for (int j = 0; j < dim; ++j)
            columns[j] = detail::vec3_sub(rLocal[static_cast<std::size_t>(j) + 1], rLocal[0]);
        VftRef xi{0.0, 0.0, 0.0};
        if (vft_solve(columns, detail::vec3_scale(rLocal[0], -1.0), dim, xi.data()) &&
            detail::reference_contains(rBlock.mInfo, xi, 1e-9))
            rOut.push_back(xi);
        return;
    }
    std::vector<double> value;
    std::vector<VftRef> slope;
    for (const VftRef& seed : rBlock.mSeeds) {
        VftRef xi = seed;
        bool found = false;
        for (std::int64_t it = 0; it < MaxIterations; ++it) {
            if (!detail::eval_reference_shape(rBlock.mType, k, xi, value, slope))
                break;
            Vec3 f{0.0, 0.0, 0.0};
            Vec3 columns[3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
            for (std::size_t i = 0; i < k; ++i) {
                f = detail::vec3_add(f, detail::vec3_scale(rLocal[i], value[i]));
                for (int d = 0; d < dim; ++d)
                    columns[d] = detail::vec3_add(
                        columns[d],
                        detail::vec3_scale(rLocal[i], slope[i][static_cast<std::size_t>(d)]));
            }
            double step[3] = {0.0, 0.0, 0.0};
            // A singular matrix at the zero is a line of zeroes, not a point.
            if (!vft_solve(columns, detail::vec3_scale(f, -1.0), dim, step))
                break;
            const double length = detail::vec3_norm({step[0], step[1], step[2]});
            if (detail::vec3_norm(f) <= Tolerance && length <= 1e-7) {
                found = true;
                break;
            }
            const double damp = length > 0.5 ? 0.5 / length : 1.0;
            for (std::size_t d = 0; d < static_cast<std::size_t>(dim); ++d)
                xi[d] += damp * step[d];
            if (!detail::reference_contains(rBlock.mInfo, xi, 0.25))
                break;
        }
        if (!found || !detail::reference_contains(rBlock.mInfo, xi, 1e-9))
            continue;
        const bool known = std::any_of(rOut.begin(), rOut.end(), [&](const VftRef& rOther) {
            return detail::vec3_norm(detail::vec3_sub(xi, rOther)) <= 1e-5;
        });
        if (!known)
            rOut.push_back(xi);
    }
}

/// One classified point: its type, eigenvalues and the directions to trace.
struct VftPoint {
    VectorFieldPointType mType = VectorFieldPointType::Degenerate;
    std::vector<std::complex<double>> mEigen;
    std::vector<std::pair<Vec3, int>> mDirections;
};

VftPoint vft_classify(const VftZero& rZero, int Dim, double CenterTolerance, double Smallest) {
    const std::size_t d = static_cast<std::size_t>(Dim);
    std::vector<double> local(d * d, 0.0);
    for (std::size_t a = 0; a < d; ++a)
        for (std::size_t b = 0; b < d; ++b)
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    local[a * d + b] +=
                        rZero.mAxis[a][i] * rZero.mJacobian[i * 3 + j] * rZero.mAxis[b][j];
    VftPoint out;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::complex<double>> values, vectors;
    if (!std::all_of(local.begin(), local.end(), [](double v) { return std::isfinite(v); }) ||
        !detail::real_eigen(local, d, values, vectors)) {
        out.mEigen.assign(d, {nan, nan});
        return out;
    }
    double scale = 0.0;
    for (const auto& v : values)
        scale = std::max(scale, std::abs(v));
    // Descending real part, the positive imaginary part of a pair first.
    std::vector<std::size_t> order(d);
    for (std::size_t i = 0; i < d; ++i) {
        order[i] = i;
        if (std::abs(values[i].imag()) <= 1e-9 * scale)
            values[i] = {values[i].real(), 0.0};
    }
    std::sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        const double gap = values[A].real() - values[B].real();
        if (std::abs(gap) > 1e-9 * scale)
            return gap > 0.0;
        if (values[A].imag() != values[B].imag())
            return values[A].imag() > values[B].imag();
        return A < B;
    });
    for (const std::size_t i : order)
        out.mEigen.push_back(values[i]);
    if (!(scale > Smallest))
        return out;

    bool pair = false, center = false, zero = false;
    int positive = 0, negative = 0;
    for (const auto& v : out.mEigen) {
        const bool turns = v.imag() != 0.0;
        pair = pair || turns;
        if (turns && std::abs(v.real()) <= CenterTolerance * std::abs(v))
            center = true;
        else if (!turns && std::abs(v.real()) <= 1e-6 * scale)
            zero = true;
        else if (v.real() > 0.0)
            ++positive;
        else
            ++negative;
    }
    if (center)
        out.mType = VectorFieldPointType::Center;
    else if (zero)
        out.mType = VectorFieldPointType::Degenerate;
    else if (positive > 0 && negative > 0)
        out.mType = VectorFieldPointType::Saddle;
    else if (positive > 0)
        out.mType =
            pair ? VectorFieldPointType::RepellingFocus : VectorFieldPointType::RepellingNode;
    else
        out.mType =
            pair ? VectorFieldPointType::AttractingFocus : VectorFieldPointType::AttractingNode;
    if (out.mType != VectorFieldPointType::Saddle)
        return out;
    for (const std::size_t i : order) {
        const int sign = values[i].real() > 0.0 ? 1 : -1;
        if ((sign > 0 ? positive : negative) != 1)
            continue;
        // A lone eigenvalue is real; its vector may carry a common phase.
        std::size_t at = 0;
        for (std::size_t a = 1; a < d; ++a)
            if (std::abs(vectors[a * d + i]) > std::abs(vectors[at * d + i]) * (1.0 + 1e-9))
                at = a;
        const std::complex<double> turn =
            std::conj(vectors[at * d + i]) / std::abs(vectors[at * d + i]);
        Vec3 direction{0.0, 0.0, 0.0};
        for (std::size_t a = 0; a < d; ++a)
            direction = detail::vec3_add(
                direction, detail::vec3_scale(rZero.mAxis[a], (vectors[a * d + i] * turn).real()));
        out.mDirections.emplace_back(detail::vec3_normalize(direction), sign);
    }
    return out;
}

}  // namespace

const char* vector_field_point_type_name(VectorFieldPointType Type) {
    switch (Type) {
        case VectorFieldPointType::AttractingNode:
            return "attracting_node";
        case VectorFieldPointType::RepellingNode:
            return "repelling_node";
        case VectorFieldPointType::AttractingFocus:
            return "attracting_focus";
        case VectorFieldPointType::RepellingFocus:
            return "repelling_focus";
        case VectorFieldPointType::Saddle:
            return "saddle";
        case VectorFieldPointType::Center:
            return "center";
        default:
            return "degenerate";
    }
}

VectorFieldTopologyResult vector_field_topology(const Mesh& rMesh,
                                                const VectorFieldTopologyOptions& rOptions) {
    const std::string prefix(kVftPrefix);
    detail::require_point_field(rMesh, rOptions.mArray, DataLocation::Point, kVftPrefix);
    const NDArray& field = rMesh.PointData(rOptions.mArray);
    const std::size_t n = rMesh.NumPoints();
    const std::size_t nc = data_num_components(field);
    if ((nc != 2 && nc != 3) || field.Size() != n * nc)
        throw std::invalid_argument(prefix + "'" + rOptions.mArray +
                                    "' must have 2 or 3 components");
    if (!(rOptions.mTolerance > 0.0) || !(rOptions.mMergeTolerance > 0.0) ||
        !(rOptions.mCenterTolerance >= 0.0) || !(rOptions.mOffset > 0.0) ||
        !(rOptions.mMaxLength > 0.0) || rOptions.mMaxIterations < 1 || rOptions.mMaxSteps < 0)
        throw std::invalid_argument(prefix +
                                    "the tolerances, the offset, the length and the "
                                    "iterations must be positive");
    const int dim = detail::mesh_cell_dimension(rMesh);
    if (dim < 2)
        throw std::invalid_argument(prefix + "the mesh has no 2-D or 3-D cells");

    const detail::DoubleView raw(field);
    const detail::DoubleView coords(rMesh.Points());
    const std::size_t pdim = rMesh.PointDim();
    std::vector<double> xyz(n * 3, 0.0), vec(n * 3, 0.0);
    double lo[3] = {0.0, 0.0, 0.0}, hi[3] = {0.0, 0.0, 0.0}, fastest = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t c = 0; c < std::min<std::size_t>(pdim, 3); ++c)
            xyz[i * 3 + c] = coords[i * pdim + c];
        for (std::size_t c = 0; c < nc; ++c) {
            vec[i * 3 + c] = raw[i * nc + c];
            if (!std::isfinite(vec[i * 3 + c]))
                throw std::invalid_argument(prefix + "'" + rOptions.mArray +
                                            "' has a value that is not finite");
        }
        for (std::size_t c = 0; c < 3; ++c) {
            lo[c] = i == 0 ? xyz[c] : std::min(lo[c], xyz[i * 3 + c]);
            hi[c] = i == 0 ? xyz[c] : std::max(hi[c], xyz[i * 3 + c]);
        }
        fastest =
            std::max(fastest, detail::vec3_norm({vec[i * 3], vec[i * 3 + 1], vec[i * 3 + 2]}));
    }
    const double diagonal = detail::vec3_norm({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    // Rounding noise on a point or a wall where the field is zero would read as
    // an isolated zero of its own.
    for (double& v : vec)
        if (std::abs(v) <= 1e-13 * fastest)
            v = 0.0;

    VectorFieldTopologyResult result;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    std::vector<VftZero> zeros;
    detail::PatchRecovery nodal;
    if (fastest > 0.0) {
        NDArray padded(DType::Float64, {n, 3});
        std::copy(vec.begin(), vec.end(), padded.As<double>());
        nodal = detail::recover_patches(rMesh, padded, false);
    }
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::size_t ncells = cb.NumCells();
        if (ncells == 0 || detail::block_dimension(cb) != dim || !(fastest > 0.0))
            continue;
        VftBlock block;
        if (!cb.IsRagged())
            block.mType = cell_type_from_name(cb.Type());
        const std::size_t k = cb.IsRagged() ? 0 : cb.NodesPerCell();
        if (cb.IsRagged() || !detail::reference_element_info(block.mType, k, block.mInfo)) {
            result.mNumSkipped += static_cast<std::int64_t>(ncells);
            continue;
        }
        const bool triangle = block.mInfo.mShape == lagrange::Shape::Triangle;
        const bool tetra = block.mInfo.mShape == lagrange::Shape::Tetra;
        block.mSimplex = block.mInfo.mOrder == 1 && (triangle || tetra);
        block.mNumCorners = triangle ? 3 : 4;
        block.mFilter = !block.mInfo.mIsSerendipity;
        if (!block.mSimplex)
            block.mSeeds = detail::reference_seeds(block.mInfo, block.mInfo.mOrder + 1);
        if (block.mFilter && block.mInfo.mOrder > 1 && !block.mInfo.mIsBezier) {
            // The tabulated hexahedron27 orders two edges its own way.
            if (block.mType == CellType::Hexahedron27)
                block.mFilter = false;
            else
                block.mToBezier =
                    lagrange::lagrange_to_bezier_matrix(block.mInfo.mShape, block.mInfo.mOrder);
        }
        const detail::Int64View conn(cb.Conn());
        const bool recovered = block.mInfo.mOrder == 1;
        std::vector<std::vector<VftZero>> found(ncells);
        parallel_for(ncells, [&](std::size_t c) {
            static thread_local std::vector<Vec3> points, local;
            static thread_local std::vector<VftRef> refs;
            points.resize(k);
            local.resize(k);
            for (std::size_t i = 0; i < k; ++i) {
                const std::size_t u = static_cast<std::size_t>(conn[c * k + i]);
                points[i] = {xyz[u * 3], xyz[u * 3 + 1], xyz[u * 3 + 2]};
            }
            VftZero zero;
            if (!vft_frame(points, block.mNumCorners, dim, zero.mAxis))
                return;
            for (std::size_t i = 0; i < k; ++i) {
                const std::size_t u = static_cast<std::size_t>(conn[c * k + i]);
                const Vec3 v{vec[u * 3], vec[u * 3 + 1], vec[u * 3 + 2]};
                local[i] = {detail::vec3_dot(v, zero.mAxis[0]), detail::vec3_dot(v, zero.mAxis[1]),
                            dim == 3 ? detail::vec3_dot(v, zero.mAxis[2]) : 0.0};
            }
            vft_cell_zeros(block, local, rOptions.mTolerance * fastest, rOptions.mMaxIterations,
                           refs);
            for (const VftRef& xi : refs) {
                std::vector<double> value;
                std::vector<Vec3> slope;
                double measure = 0.0;
                if (!detail::shape_eval_and_jacobian(block.mType, points, xi, value, slope,
                                                     measure))
                    continue;
                zero.mPos = {0.0, 0.0, 0.0};
                zero.mCell = bases[b] + static_cast<std::int64_t>(c);
                std::array<double, 9> own{}, smooth{};
                for (std::size_t i = 0; i < k; ++i) {
                    const std::size_t u = static_cast<std::size_t>(conn[c * k + i]);
                    zero.mPos =
                        detail::vec3_add(zero.mPos, detail::vec3_scale(points[i], value[i]));
                    for (std::size_t r = 0; r < 3; ++r)
                        for (std::size_t s = 0; s < 3; ++s) {
                            own[r * 3 + s] += vec[u * 3 + r] * slope[i][s];
                            if (recovered)
                                smooth[r * 3 + s] += value[i] * nodal.mGradient[u * 9 + r * 3 + s];
                        }
                }
                const bool usable =
                    recovered && std::all_of(smooth.begin(), smooth.end(),
                                             [](double v) { return std::isfinite(v); });
                zero.mJacobian = usable ? smooth : own;
                found[c].push_back(zero);
            }
        });
        for (std::vector<VftZero>& cell : found)
            for (VftZero& zero : cell)
                zeros.push_back(std::move(zero));
    }

    // One of each, the lowest cell's.
    const double merge = rOptions.mMergeTolerance * diagonal;
    std::vector<VftZero> unique;
    detail::SpatialGrid grid(std::max(merge, std::numeric_limits<double>::min()));
    for (const VftZero& zero : zeros) {
        const detail::GridKey key = grid.KeyOf(zero.mPos.data());
        bool known = false;
        detail::grid_for_each_in_box(
            {key.x - 1, key.y - 1, key.z - 1}, {key.x + 1, key.y + 1, key.z + 1},
            [&](const detail::GridKey& rKey) {
                if (const std::vector<std::int64_t>* ids = grid.Find(rKey))
                    for (const std::int64_t id : *ids)
                        known = known ||
                                detail::vec3_norm(detail::vec3_sub(
                                    zero.mPos, unique[static_cast<std::size_t>(id)].mPos)) <= merge;
            });
        if (known)
            continue;
        grid.Insert(key, static_cast<std::int64_t>(unique.size()));
        unique.push_back(zero);
    }

    const std::size_t count = unique.size();
    std::vector<VftPoint> classes;
    const double smallest = diagonal > 0.0 ? 1e-9 * fastest / diagonal : 0.0;
    for (const VftZero& zero : unique) {
        classes.push_back(vft_classify(zero, dim, rOptions.mCenterTolerance, smallest));
        switch (classes.back().mType) {
            case VectorFieldPointType::AttractingNode:
                ++result.mNumAttractingNodes;
                break;
            case VectorFieldPointType::RepellingNode:
                ++result.mNumRepellingNodes;
                break;
            case VectorFieldPointType::AttractingFocus:
                ++result.mNumAttractingFoci;
                break;
            case VectorFieldPointType::RepellingFocus:
                ++result.mNumRepellingFoci;
                break;
            case VectorFieldPointType::Saddle:
                ++result.mNumSaddles;
                break;
            case VectorFieldPointType::Center:
                ++result.mNumCenters;
                break;
            default:
                ++result.mNumDegenerate;
                break;
        }
    }

    // --- separatrices --------------------------------------------------------
    std::vector<double> out_xyz;
    for (const VftZero& zero : unique)
        out_xyz.insert(out_xyz.end(), zero.mPos.begin(), zero.mPos.end());
    std::vector<std::int64_t> segments, segment_saddle, segment_end, segment_direction;
    const double offset = rOptions.mOffset * diagonal;
    for (const int sign : {1, -1}) {
        if (!rOptions.mTraceSeparatrices)
            break;
        detail::StreamlineTraceOptions trace;
        std::vector<std::size_t> owner;
        for (std::size_t i = 0; i < count; ++i)
            for (const auto& [direction, way] : classes[i].mDirections) {
                if (way != sign)
                    continue;
                for (const double side : {1.0, -1.0}) {
                    const Vec3 seed = detail::vec3_add(
                        unique[i].mPos, detail::vec3_scale(direction, side * offset));
                    trace.mSeedPoints.insert(trace.mSeedPoints.end(), seed.begin(), seed.end());
                    owner.push_back(i);
                }
            }
        if (owner.empty())
            continue;
        trace.mForward = sign > 0;
        trace.mBackward = sign < 0;
        trace.mAdaptive = true;
        trace.mMaxLength = rOptions.mMaxLength;
        trace.mMaxSteps = static_cast<std::size_t>(rOptions.mMaxSteps);
        trace.mTerminalSpeed = 1e-6 * fastest;
        const detail::StreamlineTraces traces =
            detail::trace_streamlines_timed(rMesh, xyz.data(), vec.data(), trace);
        for (const detail::StreamlineTrace& line : traces.mLines) {
            const std::size_t from = owner[static_cast<std::size_t>(line.mSeedId)];
            const std::size_t size = line.mTime.size();
            std::vector<std::int64_t> chain{static_cast<std::int64_t>(from)};
            std::int64_t end = -1;
            for (std::size_t step = 0; step < size && end < 0; ++step) {
                // The seed is the last point of a backward line.
                const double* p = line.mXyz.data() + 3 * (sign > 0 ? step : size - 1 - step);
                const Vec3 at{p[0], p[1], p[2]};
                for (std::size_t i = 0; i < count; ++i)
                    if (i != from &&
                        detail::vec3_norm(detail::vec3_sub(at, unique[i].mPos)) <= offset) {
                        end = static_cast<std::int64_t>(i);
                        break;
                    }
                if (end >= 0) {
                    chain.push_back(end);
                } else {
                    chain.push_back(static_cast<std::int64_t>(out_xyz.size() / 3));
                    out_xyz.insert(out_xyz.end(), at.begin(), at.end());
                }
            }
            ++result.mNumSeparatrices;
            result.mNumConnected += end >= 0 ? 1 : 0;
            for (std::size_t s = 0; s + 1 < chain.size(); ++s) {
                segments.push_back(chain[s]);
                segments.push_back(chain[s + 1]);
                segment_saddle.push_back(static_cast<std::int64_t>(from));
                segment_end.push_back(end);
                segment_direction.push_back(sign);
            }
        }
    }

    // --- the skeleton --------------------------------------------------------
    const std::size_t total = out_xyz.size() / 3;
    const std::size_t width = static_cast<std::size_t>(dim);
    NDArray points(DType::Float64, {total, 3});
    std::copy(out_xyz.begin(), out_xyz.end(), points.As<double>());
    NDArray type(DType::Int32, {total});
    NDArray cell(DType::Int64, {total});
    NDArray real(DType::Float64, {total, width}), imag(DType::Float64, {total, width});
    std::fill(type.As<std::int32_t>(), type.As<std::int32_t>() + total, -1);
    std::fill(cell.As<std::int64_t>(), cell.As<std::int64_t>() + total, std::int64_t{-1});
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::fill(real.As<double>(), real.As<double>() + total * width, nan);
    std::fill(imag.As<double>(), imag.As<double>() + total * width, nan);
    for (std::size_t i = 0; i < count; ++i) {
        type.As<std::int32_t>()[i] = static_cast<std::int32_t>(classes[i].mType);
        cell.As<std::int64_t>()[i] = unique[i].mCell;
        for (std::size_t d = 0; d < width; ++d) {
            real.As<double>()[i * width + d] = classes[i].mEigen[d].real();
            imag.As<double>()[i * width + d] = classes[i].mEigen[d].imag();
        }
    }
    Mesh out;
    out.AssignPoints(std::move(points));
    std::vector<NDArray> saddles, ends, directions;
    const auto fill = [](std::size_t Count, std::int64_t Value) {
        NDArray a(DType::Int64, {Count});
        std::fill(a.As<std::int64_t>(), a.As<std::int64_t>() + Count, Value);
        return a;
    };
    const auto copy = [](const std::vector<std::int64_t>& rValues) {
        NDArray a(DType::Int64, {rValues.size()});
        std::copy(rValues.begin(), rValues.end(), a.As<std::int64_t>());
        return a;
    };
    if (count > 0) {
        NDArray conn(DType::Int64, {count, 1});
        for (std::size_t i = 0; i < count; ++i)
            conn.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
        out.AddCellBlock(cell_type_name(CellType::Vertex), std::move(conn));
        saddles.push_back(fill(count, -1));
        ends.push_back(fill(count, -1));
        directions.push_back(fill(count, 0));
    }
    if (!segment_saddle.empty()) {
        NDArray conn(DType::Int64, {segment_saddle.size(), 2});
        std::copy(segments.begin(), segments.end(), conn.As<std::int64_t>());
        out.AddCellBlock(cell_type_name(CellType::Line), std::move(conn));
        saddles.push_back(copy(segment_saddle));
        ends.push_back(copy(segment_end));
        directions.push_back(copy(segment_direction));
    }
    out.AddPointData(kVectorFieldTypeName, std::move(type));
    out.AddPointData(kVectorFieldCellName, std::move(cell));
    out.AddPointData(kVectorFieldEigenRealName, std::move(real));
    out.AddPointData(kVectorFieldEigenImagName, std::move(imag));
    if (!saddles.empty()) {
        out.AddCellData(kVectorFieldSaddleName, std::move(saddles));
        out.AddCellData(kVectorFieldEndName, std::move(ends));
        out.AddCellData(kVectorFieldDirectionName, std::move(directions));
    }
    result.mMesh = std::move(out);
    return result;
}

}  // namespace meshioplusplus
