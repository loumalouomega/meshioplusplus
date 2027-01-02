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
// The Zienkiewicz-Zhu (ZZ) recovery-based error indicator, plus a marking
// pass. Deliberately a COMPOSITION of shipped operations (gradient +
// cell_data_to_point_data + point_data_to_cell_data), not a new numerical
// kernel; see operations/error.hpp for the full contract.
//
// The three composed meshes (the raw gradient, the recovered points, the
// recovered-back-to-cells result) are private working state under fixed
// internal names -- never returned to the caller -- so a name collision with
// a real array in the input mesh cannot lose data: the actual result mesh is
// built separately from a fresh clone of the ORIGINAL input.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/node_adjacency.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/field_recovery.hpp"
#include "../detail/lumped_measures.hpp"
#include "../detail/patch_recovery.hpp"
#include "../detail/quadrature.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kErrPrefix = "meshio++: estimate_error: ";
// Private working names: never reach the returned mesh (see the header
// comment above), so any clash with a user array only affects internal
// intermediate copies, not the caller's data.
constexpr const char* kErrRawName = "__estimate_error_raw__";
constexpr const char* kErrRecSuffix = "_recovered";

/// One evaluable cell's indicator plus its global (block-major) index, for the
/// Fraction/Dorfler marking passes.
struct ErrEntry {
    double mValue;
    std::int64_t mGlobal;
};

/// Descending by value, ascending by global index on a tie -- a strict weak
/// order, so the result does not depend on how the per-cell work scheduled.
bool err_greater(const ErrEntry& rA, const ErrEntry& rB) {
    if (rA.mValue != rB.mValue)
        return rA.mValue > rB.mValue;
    return rA.mGlobal < rB.mGlobal;
}

/// The averaging-recovery indicator of every cell, into @p pGlobal.
///
/// The recovery operator IS the same averaging round trip as composing the
/// public operations (gradient -> cell_to_point -> point_to_cell), driven
/// through their core-private array-level helpers (roadmap 5.27), so the mesh
/// is not cloned per stage and each cell's measure is computed once.
void err_zz_indicator(const Mesh& rMesh, const ErrorOptions& rOptions,
                      const std::vector<std::int64_t>& rBases, double* pGlobal) {
    GradientOptions grad_opts;
    grad_opts.mArrayName = rOptions.mArrayName;
    grad_opts.mLocation = DataLocation::Cell;
    grad_opts.mOutputName = kErrRawName;
    grad_opts.mOverwrite = true;
    const detail::GradientArrayResult raw = detail::gradient_array(rMesh, grad_opts);

    DataAverageOptions to_point;
    to_point.names = {kErrRawName};
    to_point.weight = CellPointWeight::Measure;
    to_point.overwrite = true;
    std::vector<std::vector<double>> raw_measures;
    const NDArray recovered_pt =
        detail::cell_to_point_array(rMesh, raw.mBlocks, kErrRawName, to_point, &raw_measures);

    DataAverageOptions to_cell;
    to_cell.names = {kErrRawName};
    to_cell.suffix = kErrRecSuffix;
    to_cell.overwrite = true;
    const std::vector<NDArray> rec_blocks =
        detail::point_to_cell_array(rMesh, recovered_pt, kErrRawName, to_cell);

    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::size_t ncells = rMesh.Cells(b).NumCells();
        const NDArray& raw_arr = raw.mBlocks[b];
        const double* praw = raw_arr.As<double>();
        const double* prec = rec_blocks[b].As<double>();
        const std::size_t comp = data_num_components(raw_arr);
        const std::size_t base = static_cast<std::size_t>(rBases[b]);
        const std::vector<double>* p_blk_measures =
            b < raw_measures.size() ? &raw_measures[b] : nullptr;

        parallel_for(ncells, [&](std::size_t c) {
            bool finite_pair = true;
            double sumsq = 0.0;
            for (std::size_t k = 0; k < comp; ++k) {
                const double rv = praw[c * comp + k];
                const double gv = prec[c * comp + k];
                if (!std::isfinite(rv) || !std::isfinite(gv)) {
                    finite_pair = false;
                    break;
                }
                const double d = gv - rv;
                sumsq += d * d;
            }
            double zz = std::nan("");
            if (finite_pair && p_blk_measures && c < p_blk_measures->size()) {
                // Reuses the unclamped `detail::cell_measure` values computed
                // during `cell_to_point_array`'s Measure weighting pass.
                const double measure = std::fabs((*p_blk_measures)[c]);
                if (std::isfinite(measure))
                    zz = std::sqrt(measure * sumsq);
            }
            pGlobal[base + c] = std::isfinite(zz) ? zz : std::nan("");
        });
    }
}

/// The linear cell on a cell's corners, or `Custom` when it has none here.
CellType err_corner_type(int Dim, int NumCorners) {
    if (Dim == 1 && NumCorners == 2)
        return CellType::Line;
    if (Dim == 2 && NumCorners == 3)
        return CellType::Triangle;
    if (Dim == 2 && NumCorners == 4)
        return CellType::Quad;
    if (Dim == 3 && NumCorners == 4)
        return CellType::Tetra;
    if (Dim == 3 && NumCorners == 8)
        return CellType::Hexahedron;
    if (Dim == 3 && NumCorners == 6)
        return CellType::Wedge;
    if (Dim == 3 && NumCorners == 5)
        return CellType::Pyramid;
    return CellType::Custom;
}

/// The patch-recovery indicator of every cell, into @p pGlobal:
/// `sqrt(int_K |G - grad u_h|^2)`, `G` the linear interpolant of the recovered
/// nodal gradients and `u_h` the cell's own, both on its corners.
void err_spr_indicator(const Mesh& rMesh, const ErrorOptions& rOptions,
                       const std::vector<std::int64_t>& rBases, double* pGlobal) {
    using detail::Vec3;
    const NDArray& field = rMesh.PointData(rOptions.mArrayName);
    const std::size_t nc = data_num_components(field);
    const std::size_t npoints = rMesh.NumPoints();
    if (nc == 0 || field.Size() != npoints * nc)
        throw std::invalid_argument(std::string(kErrPrefix) + "'" + rOptions.mArrayName +
                                    "' does not have one row per point");
    const int mesh_dim = detail::mesh_cell_dimension(rMesh);
    if (mesh_dim < 1)
        throw std::invalid_argument(std::string(kErrPrefix) +
                                    "the mesh has no cells of dimension 1 or more");
    const detail::PatchRecovery rec = detail::recover_patches(rMesh, field, false);
    if (rec.mNumLinear > 0)
        log::warn(
            "estimate_error: {} point(s) had too few neighbours for the quadratic patch "
            "fit and took a linear one",
            rec.mNumLinear);
    const detail::DoubleView values(field);
    const NDArray& points = rMesh.Points();
    const std::size_t pdim = rMesh.PointDim();

    // Ragged cells have no shape functions here: they take the cell's own
    // Green-Gauss gradient and the mean over the nodes in place of the integral.
    bool ragged = false;
    for (const auto cb : rMesh.CellRange())
        ragged = ragged || (cb.IsRagged() && cb.NumCells() > 0);
    detail::GradientArrayResult raw;
    if (ragged) {
        GradientOptions grad_opts;
        grad_opts.mArrayName = rOptions.mArrayName;
        grad_opts.mOutputName = kErrRawName;
        grad_opts.mOverwrite = true;
        raw = detail::gradient_array(rMesh, grad_opts);
    }

    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::size_t ncells = cb.NumCells();
        double* dst = pGlobal + static_cast<std::size_t>(rBases[b]);
        std::fill(dst, dst + ncells, std::nan(""));
        if (ncells == 0 || detail::block_dimension(cb) != mesh_dim)
            continue;
        if (cb.IsRagged()) {
            const double* praw = raw.mBlocks[b].As<double>();
            parallel_for(ncells, [&](std::size_t c) {
                std::vector<std::int64_t> ids;
                detail::cell_node_ids(cb, c, npoints, ids);
                std::sort(ids.begin(), ids.end());
                ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
                if (ids.empty())
                    return;
                double sum = 0.0;
                for (const std::int64_t v : ids)
                    for (std::size_t k = 0; k < nc * 3; ++k) {
                        const double d = rec.mGradient[static_cast<std::size_t>(v) * nc * 3 + k] -
                                         praw[c * nc * 3 + k];
                        sum += d * d;
                    }
                const double measure = std::fabs(detail::cell_measure(points, pdim, cb, c));
                const double eta = std::sqrt(measure * sum / static_cast<double>(ids.size()));
                if (std::isfinite(eta))
                    dst[c] = eta;
            });
            continue;
        }
        const int corners = detail::cell_corner_count(cell_type_from_name(cb.Type()));
        const CellType type = err_corner_type(mesh_dim, corners);
        if (type == CellType::Custom)
            continue;
        const auto nv = static_cast<std::size_t>(corners);
        const std::size_t npc = cb.NodesPerCell();
        const detail::Int64View conn(cb.Conn());
        const bool simplex =
            type == CellType::Line || type == CellType::Triangle || type == CellType::Tetra;
        const detail::QuadratureRule rule = detail::quadrature_rule(type, simplex ? 2 : 4);
        parallel_for(ncells, [&](std::size_t c) {
            static thread_local std::vector<Vec3> x, grad;
            static thread_local std::vector<std::size_t> node;
            static thread_local std::vector<double> shape;
            x.resize(nv);
            node.resize(nv);
            for (std::size_t i = 0; i < nv; ++i) {
                const std::int64_t id = conn[c * npc + i];
                if (id < 0 || static_cast<std::size_t>(id) >= npoints)
                    return;
                node[i] = static_cast<std::size_t>(id);
                x[i] = detail::read_point(points, pdim, id);
            }
            double sum = 0.0;
            for (std::size_t q = 0; q < rule.mPoints.size(); ++q) {
                double jac = 0.0;
                if (!detail::shape_eval_and_jacobian(type, x, rule.mPoints[q], shape, grad, jac))
                    return;
                double at = 0.0;
                for (std::size_t k = 0; k < nc; ++k) {
                    Vec3 own{0.0, 0.0, 0.0};
                    Vec3 smooth{0.0, 0.0, 0.0};
                    for (std::size_t i = 0; i < nv; ++i) {
                        own = detail::vec3_add(
                            own, detail::vec3_scale(grad[i], values[node[i] * nc + k]));
                        const double* g = rec.mGradient.data() + (node[i] * nc + k) * 3;
                        for (std::size_t j = 0; j < 3; ++j)
                            smooth[j] += shape[i] * g[j];
                    }
                    Vec3 d = detail::vec3_sub(smooth, own);
                    // On a curved surface the recovered gradient leaves the
                    // cell's plane; only the tangential part is an error.
                    if (mesh_dim == 2) {
                        const Vec3 nrm = detail::vec3_normalize(detail::vec3_cross(
                            detail::vec3_sub(x[1], x[0]), detail::vec3_sub(x[nv - 1], x[0])));
                        d = detail::vec3_sub(d, detail::vec3_scale(nrm, detail::vec3_dot(d, nrm)));
                    } else if (mesh_dim == 1) {
                        const Vec3 t = detail::vec3_normalize(detail::vec3_sub(x[1], x[0]));
                        d = detail::vec3_scale(t, detail::vec3_dot(d, t));
                    }
                    at += detail::vec3_norm_sq(d);
                }
                sum += rule.mWeights[q] * jac * at;
            }
            const double eta = std::sqrt(sum);
            if (std::isfinite(eta))
                dst[c] = eta;
        });
    }
}

}  // namespace

ErrorMethod error_method_from_name(const std::string& rName) {
    if (rName == "zz" || rName.empty())
        return ErrorMethod::Zz;
    if (rName == "spr")
        return ErrorMethod::Spr;
    throw std::invalid_argument(std::string(kErrPrefix) + "unknown method '" + rName +
                                "' (expected 'zz' or 'spr')");
}

ErrorMarking error_marking_from_name(const std::string& rName) {
    if (rName == "none" || rName.empty())
        return ErrorMarking::None;
    if (rName == "absolute" || rName == "abs")
        return ErrorMarking::Absolute;
    if (rName == "fraction" || rName == "frac")
        return ErrorMarking::Fraction;
    if (rName == "dorfler" || rName == "bulk")
        return ErrorMarking::Dorfler;
    throw std::invalid_argument(std::string(kErrPrefix) + "unknown marking policy '" + rName +
                                "' (expected 'none', 'absolute', 'fraction', or 'dorfler')");
}

ErrorResult estimate_error(const Mesh& rMesh, const ErrorOptions& rOptions) {
    // --- validation, all before any work -------------------------------------
    if (rOptions.mArrayName.empty())
        throw std::invalid_argument(std::string(kErrPrefix) + "an array name is required");
    if (!rMesh.HasPointData(rOptions.mArrayName)) {
        // Same restriction gradient states, for the same reason.
        if (rMesh.HasCellData(rOptions.mArrayName))
            throw std::invalid_argument(
                std::string(kErrPrefix) + "'" + rOptions.mArrayName +
                "' is cell_data, which is piecewise constant and has no derivative to recover; "
                "convert it first with cell_data_to_point_data (CLI: meshioplusplus data "
                "to-point)");
        throw std::invalid_argument(
            std::string(kErrPrefix) +
            data_unknown_key_message(rMesh, DataLocation::Point, rOptions.mArrayName));
    }
    if (rOptions.mMarking == ErrorMarking::Fraction || rOptions.mMarking == ErrorMarking::Dorfler) {
        if (!(rOptions.mMarkingValue > 0.0) || rOptions.mMarkingValue > 1.0)
            throw std::invalid_argument(
                std::string(kErrPrefix) +
                "mMarkingValue must be in (0, 1] for the 'fraction'/'dorfler' marking policy");
    }

    if (rOptions.mMethod != ErrorMethod::Zz && rOptions.mMethod != ErrorMethod::Spr)
        throw std::invalid_argument(std::string(kErrPrefix) + "unknown method");
    const std::string default_name =
        rOptions.mMethod == ErrorMethod::Spr ? kErrorSprName : kErrorZzName;
    const std::string zz_name = rOptions.mOutputName.empty() ? default_name : rOptions.mOutputName;
    const std::string marked_name =
        rOptions.mMarkedName.empty() ? kErrorMarkedName : rOptions.mMarkedName;
    if (!rOptions.mOverwrite) {
        if (rMesh.HasCellData(zz_name))
            throw std::invalid_argument(std::string(kErrPrefix) + "'" + zz_name +
                                        "' already exists in cell_data (pass overwrite=true to "
                                        "replace it)");
        if (rOptions.mMarking != ErrorMarking::None && rMesh.HasCellData(marked_name))
            throw std::invalid_argument(std::string(kErrPrefix) + "'" + marked_name +
                                        "' already exists in cell_data (pass overwrite=true to "
                                        "replace it)");
    }

    const std::size_t nblocks = rMesh.NumCellBlocks();
    Mesh out = detail::clone_mesh(rMesh);
    if (nblocks == 0)
        return ErrorResult{std::move(out), 0.0, 0, 0};

    // A flat, block-major buffer of every cell's indicator (NaN where
    // unevaluable), used both as the per-block cell_data source and as the
    // input to the deterministic FiniteStats reduction below.
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::size_t total = static_cast<std::size_t>(detail::total_cells(bases));
    NDArray global_zz(DType::Float64, {total});
    double* p_global = global_zz.As<double>();
    if (rOptions.mMethod == ErrorMethod::Spr)
        err_spr_indicator(rMesh, rOptions, bases, p_global);
    else
        err_zz_indicator(rMesh, rOptions, bases, p_global);

    std::vector<NDArray> zz_blocks;
    zz_blocks.reserve(nblocks);
    std::int64_t skipped = 0;
    for (std::size_t b = 0; b < nblocks; ++b) {
        const std::size_t ncells = rMesh.Cells(b).NumCells();
        const double* src = p_global + static_cast<std::size_t>(bases[b]);
        NDArray dst(DType::Float64, {ncells});
        std::copy(src, src + ncells, dst.As<double>());
        // Counted serially -- data_average's "apply the policy serially" idiom.
        for (std::size_t c = 0; c < ncells; ++c)
            skipped += std::isfinite(src[c]) ? 0 : 1;
        zz_blocks.push_back(std::move(dst));
    }

    out.AddCellData(zz_name, std::move(zz_blocks));

    // --- global error, via the existing deterministic reduction ----------------
    std::vector<detail::FiniteStats> stats;
    detail::accumulate_stats(global_zz, 1, stats);
    const detail::FiniteStats combined = detail::combine_components(stats);
    const double global_error = combined.mNumFinite > 0 ? std::sqrt(combined.mSumSq) : 0.0;

    // --- marking -----------------------------------------------------------
    std::int64_t marked_count = 0;
    if (rOptions.mMarking != ErrorMarking::None) {
        std::vector<std::uint8_t> mark(total, 0);

        if (rOptions.mMarking == ErrorMarking::Absolute) {
            parallel_for_bw(total, [&](std::size_t i) {
                const double v = p_global[i];
                mark[i] = (std::isfinite(v) && v > rOptions.mMarkingValue) ? 1 : 0;
            });
        } else {
            // Fraction / Dorfler both need the full ranking, so build it once.
            std::vector<ErrEntry> entries;
            entries.reserve(static_cast<std::size_t>(combined.mNumFinite));
            for (std::size_t i = 0; i < total; ++i) {
                const double v = p_global[i];
                if (std::isfinite(v))
                    entries.push_back(ErrEntry{v, static_cast<std::int64_t>(i)});
            }
            std::sort(entries.begin(), entries.end(), err_greater);

            std::size_t take = 0;
            if (rOptions.mMarking == ErrorMarking::Fraction) {
                // int64(ratio * F + 0.5) truncation -- decimate's own
                // target-count rounding convention, never llround.
                take = static_cast<std::size_t>(
                    std::floor(rOptions.mMarkingValue * static_cast<double>(entries.size()) + 0.5));
                take = std::min(take, entries.size());
            } else {
                // Dorfler: smallest prefix whose cumulative eta_K^2 (added
                // BEFORE the check below fires) already covers the target.
                const double target = rOptions.mMarkingValue * combined.mSumSq;
                double cum = 0.0;
                for (; take < entries.size(); ++take) {
                    if (cum >= target)
                        break;
                    cum += entries[take].mValue * entries[take].mValue;
                }
            }
            for (std::size_t i = 0; i < take; ++i)
                mark[static_cast<std::size_t>(entries[i].mGlobal)] = 1;
        }

        std::vector<NDArray> marked_blocks;
        marked_blocks.reserve(nblocks);
        for (std::size_t b = 0; b < nblocks; ++b) {
            const auto cb = rMesh.Cells(b);
            const std::size_t ncells = cb.NumCells();
            const std::size_t base = static_cast<std::size_t>(bases[b]);
            NDArray dst(DType::Int64, {ncells});
            std::int64_t* pdst = dst.As<std::int64_t>();
            parallel_for_bw(ncells, [&](std::size_t c) { pdst[c] = mark[base + c]; });
            marked_blocks.push_back(std::move(dst));
        }
        out.AddCellData(marked_name, std::move(marked_blocks));

        for (std::uint8_t m : mark)
            marked_count += m;
    }

    return ErrorResult{std::move(out), global_error, skipped, marked_count};
}

}  // namespace meshioplusplus
