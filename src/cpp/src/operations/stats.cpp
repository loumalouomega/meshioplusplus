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
// Geometric statistics of a mesh (read-only): bbox / extent / centroid, per-cell-
// type counts, total area (2D cells + 3D boundary), signed/unsigned volume, and
// inverted-cell count. Reuses detail::geometry and the surface operation for the
// 3D boundary. Built entirely through the uniform mesh API so it compiles under
// every mesh backend. See operations/stats.hpp for the contract.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

// Project includes
#include "meshioplusplus/operations/stats.hpp"
#include "../detail/typed_view.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

// Sum the areas of the triangle/quad facets of a (linearized) surface mesh.
double stats_surface_area(const Mesh& rSurf) {
    const NDArray& points = rSurf.Points();
    const detail::DoubleView points_v(points);
    const std::size_t pdim = rSurf.PointDim();
    const std::size_t kd = pdim < 3 ? pdim : 3;
    double area = 0.0;
    std::vector<Vec3> ragged_coords;
    for (const auto cb : rSurf.CellRange()) {
        if (cb.IsPolyhedron())
            continue;  // a volume cell, not a facet of one
        if (cb.IsRagged()) {
            for (std::size_t i = 0; i < cb.NumCells(); ++i) {
                const std::size_t n = cb.RowSize(i);
                const std::int64_t* row = cb.Row(i);
                ragged_coords.resize(n);
                for (std::size_t k = 0; k < n; ++k) {
                    Vec3 p{0.0, 0.0, 0.0};
                    const std::size_t base = static_cast<std::size_t>(row[k]) * pdim;
                    for (std::size_t d = 0; d < kd; ++d)
                        p[d] = points_v[base + d];
                    ragged_coords[k] = p;
                }
                area += detail::polygon_area(ragged_coords.data(), n);
            }
            continue;
        }
        const CellType ct = cell_type_from_name(cb.Type());
        const int cc = detail::cell_corner_count(ct);
        if (cell_type_dimension(ct) != 2 || (cc != 3 && cc != 4))
            continue;
        const NDArray& conn = cb.Conn();
        const detail::Int64View conn_v(conn);
        const std::size_t npc = cb.NodesPerCell();
        const std::size_t nc = cb.NumCells();
        std::vector<double> vals(nc);
        parallel_for(nc, [&](std::size_t i) {
            std::array<Vec3, 4> coords{};
            for (int k = 0; k < cc; ++k) {
                const std::int64_t nid = conn_v[i * npc + static_cast<std::size_t>(k)];
                const std::size_t base = static_cast<std::size_t>(nid) * pdim;
                for (std::size_t d = 0; d < kd; ++d)
                    coords[static_cast<std::size_t>(k)][d] = points_v[base + d];
            }
            vals[i] = detail::polygon_area(coords.data(), static_cast<std::size_t>(cc));
        });
        for (double v : vals)
            area += v;
    }
    return area;
}

}  // namespace

StatsReport compute_stats(const Mesh& rMesh) {
    StatsReport rep;
    const NDArray& points = rMesh.Points();
    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    rep.mNumPoints = static_cast<std::int64_t>(n);

    // --- bounding box / centroid (chunked parallel reduction) ---------------
    if (n > 0 && dim > 0) {
        const std::size_t ddim = std::min<std::size_t>(dim, 3);
        // Fixed 4096-point chunks folded in chunk order (parallel_reduce): the
        // bounding box is exact under any chunking, and the centroid sum is
        // the same on every backend and thread count.
        constexpr double kInf = std::numeric_limits<double>::infinity();
        using Acc = std::array<double, 9>;  // min[3], max[3], sum[3]
        const Acc acc = parallel_reduce(
            n, 4096, Acc{kInf, kInf, kInf, -kInf, -kInf, -kInf, 0.0, 0.0, 0.0},
            [&](std::size_t start, std::size_t stop) {
                Acc l{kInf, kInf, kInf, -kInf, -kInf, -kInf, 0.0, 0.0, 0.0};
                for (std::size_t g = start; g < stop; ++g)
                    for (std::size_t d = 0; d < ddim; ++d) {
                        const double v = detail::read_double(points, g * dim + d);
                        l[d] = std::min(l[d], v);
                        l[3 + d] = std::max(l[3 + d], v);
                        l[6 + d] += v;
                    }
                return l;
            },
            [](Acc g, const Acc& p) {
                for (std::size_t d = 0; d < 3; ++d) {
                    g[d] = std::min(g[d], p[d]);
                    g[3 + d] = std::max(g[3 + d], p[3 + d]);
                    g[6 + d] += p[6 + d];
                }
                return g;
            });
        const double* gmin = acc.data();
        const double* gmax = acc.data() + 3;
        const double* gsum = acc.data() + 6;
        for (std::size_t d = 0; d < ddim; ++d) {
            rep.mBBoxMin[d] = gmin[d];
            rep.mBBoxMax[d] = gmax[d];
            rep.mExtent[d] = gmax[d] - gmin[d];
            rep.mCentroid[d] = gsum[d] / static_cast<double>(n);
        }
    }

    // --- per-cell-type counts + areas / volumes -----------------------------
    std::unordered_map<std::string, std::size_t> type_index;
    bool any_3d = false;
    for (const auto cb : rMesh.CellRange()) {
        const std::string type(cb.Type());
        const CellType ct = cell_type_from_name(type);
        const std::size_t nc = cb.NumCells();
        rep.mNumCells += static_cast<std::int64_t>(nc);

        auto it = type_index.find(type);
        if (it == type_index.end()) {
            type_index[type] = rep.mCellTypeCounts.size();
            rep.mCellTypeCounts.emplace_back(type, static_cast<std::int64_t>(nc));
        } else {
            rep.mCellTypeCounts[it->second].second += static_cast<std::int64_t>(nc);
        }

        if (cb.IsPolyhedron()) {
            // A polyhedron block's face winding is NOT a contract -- meshio++
            // repairs it rather than requiring it (doc/polyhedra.md) -- so
            // "inverted" is not a question one can ask of such a cell: there is
            // no convention for it to violate. Orient, then take the (now
            // positive) volume. What IS meaningful is an unorientable cell,
            // which is the polyhedral analogue of degenerate and is counted as
            // such rather than silently contributing zero.
            any_3d = true;
            std::vector<double> vals(nc);
            parallel_for(nc, [&](std::size_t i) {
                static thread_local detail::CellRings rings;
                static thread_local std::vector<Vec3> coords;
                if (!detail::cell_rings(cb, i, points, dim, rings, coords)) {
                    vals[i] = std::nan("");
                    return;
                }
                if (detail::orient_rings(rings, coords.data()) ==
                    detail::RingOrientation::Unorientable) {
                    vals[i] = std::nan("");
                    return;
                }
                vals[i] = std::abs(detail::poly_measure(rings, coords.data()).mVolume);
            });
            std::size_t n_bad = 0;
            for (double v : vals) {
                if (std::isnan(v)) {
                    ++n_bad;
                    continue;
                }
                rep.mSignedVolume += v;
                rep.mUnsignedVolume += v;
            }
            if (n_bad > 0)
                log::warn(
                    "stats: {} polyhedron cell(s) in block '{}' are not closed orientable "
                    "surfaces; their volume is not defined and is excluded",
                    n_bad, type);
            continue;
        }
        if (cb.IsRagged()) {
            // 1-level ragged (jagged polygons): a surface, so it contributes
            // area. Before v9.16.0 such a block contributed nothing at all.
            const detail::DoubleView points_v(points);
            const std::size_t kd = dim < 3 ? dim : 3;
            std::vector<double> vals(nc);
            parallel_for(nc, [&](std::size_t i) {
                const std::size_t inner_n = cb.RowSize(i);
                const std::int64_t* row = cb.Row(i);
                static thread_local std::vector<Vec3> coords;
                coords.resize(inner_n);
                for (std::size_t k = 0; k < inner_n; ++k) {
                    Vec3 p{0.0, 0.0, 0.0};
                    const std::size_t base = static_cast<std::size_t>(row[k]) * dim;
                    for (std::size_t d = 0; d < kd; ++d)
                        p[d] = points_v[base + d];
                    coords[k] = p;
                }
                vals[i] = detail::polygon_area(coords.data(), inner_n);
            });
            for (double v : vals)
                rep.mTotalArea += v;
            continue;
        }
        const int cc = detail::cell_corner_count(ct);
        const int cdim = cell_type_dimension(ct);
        if (cc <= 0)
            continue;
        const NDArray& conn = cb.Conn();
        const std::size_t npc = cb.NodesPerCell();

        if (cdim == 2 && (cc == 3 || cc == 4)) {
            const detail::DoubleView points_v(points);
            const detail::Int64View conn_v(conn);
            const std::size_t kd = dim < 3 ? dim : 3;
            std::vector<double> vals(nc);
            parallel_for(nc, [&](std::size_t i) {
                std::array<Vec3, 4> coords{};
                for (int k = 0; k < cc; ++k) {
                    const std::int64_t nid = conn_v[i * npc + static_cast<std::size_t>(k)];
                    const std::size_t base = static_cast<std::size_t>(nid) * dim;
                    for (std::size_t d = 0; d < kd; ++d)
                        coords[static_cast<std::size_t>(k)][d] = points_v[base + d];
                }
                vals[i] = detail::polygon_area(coords.data(), static_cast<std::size_t>(cc));
            });
            for (double v : vals)
                rep.mTotalArea += v;
        } else if (cdim == 3) {
            // Deliberately NOT oriented: `cell_faces`' rows are canonically
            // outward-wound, so the sign here genuinely measures whether the
            // CELL is inverted. Repairing the winding first would make every
            // cell positive and silently zero `mNumInverted`.
            any_3d = true;
            std::vector<double> vals(nc);
            parallel_for(nc, [&](std::size_t i) {
                static thread_local detail::CellRings rings;
                static thread_local std::vector<Vec3> coords;
                vals[i] = detail::cell_rings(cb, i, points, dim, rings, coords)
                              ? detail::poly_measure(rings, coords.data()).mVolume
                              : std::nan("");
            });
            for (double v : vals) {
                if (std::isnan(v))
                    continue;
                rep.mSignedVolume += v;
                rep.mUnsignedVolume += std::abs(v);
                if (v < 0.0)
                    ++rep.mNumInverted;
            }
        }
    }

    // --- boundary area of 3D cells (via the surface operation) --------------
    if (any_3d) {
        try {
            rep.mTotalArea += stats_surface_area(extract_surface(rMesh));
        } catch (...) {
            // Ignored: boundary extraction failed (unsupported cell mix) — leave 3D
            // boundary area out rather than failing the whole stats report.
        }
    }

    return rep;
}

}  // namespace meshioplusplus
