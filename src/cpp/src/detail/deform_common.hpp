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

#pragma once

/**
 * @file detail/deform_common.hpp
 * @brief What the deformation operations share: the points read as `Vec3`,
 * the points a region names, and the moved copy of the mesh with its counts.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/region.hpp"

namespace meshioplusplus::detail {

/// The points as three coordinates each (a missing one is 0).
inline std::vector<Vec3> deform_read_xyz(const Mesh& rMesh) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t pdim = rMesh.PointDim();
    const NDArray& pts = rMesh.Points();
    std::vector<Vec3> xyz(n);
    for (std::size_t i = 0; i < n; ++i) {
        xyz[i] = {read_double(pts, i * pdim + 0), pdim > 1 ? read_double(pts, i * pdim + 1) : 0.0,
                  pdim > 2 ? read_double(pts, i * pdim + 2) : 0.0};
    }
    return xyz;
}

/// Per point, whether the named Point region holds it or a cell of the named
/// Cell region uses it (all points when unnamed); an unknown name throws,
/// prefixed with @p pOp.
inline std::vector<std::uint8_t> deform_region_mask(const Mesh& rMesh, const std::string& rRegion,
                                                    const char* pOp) {
    const std::size_t n = rMesh.NumPoints();
    if (rRegion.empty())
        return std::vector<std::uint8_t>(n, 1);
    std::vector<std::uint8_t> mask(n, 0);
    const std::size_t pidx = rMesh.FindRegion(rRegion, RegionKind::Point);
    if (pidx != Mesh::npos) {
        const Region& reg = rMesh.Region(pidx);
        const std::int64_t* e = reg.Entries();
        for (std::size_t i = 0; i < reg.NumEntries(); ++i)
            if (e[i] >= 0 && static_cast<std::size_t>(e[i]) < n)
                mask[static_cast<std::size_t>(e[i])] = 1;
        return mask;
    }
    const std::size_t cidx = rMesh.FindRegion(rRegion, RegionKind::Cell);
    if (cidx != Mesh::npos) {
        const auto bases = block_bases(rMesh);
        const Region& reg = rMesh.Region(cidx);
        const std::int64_t* e = reg.Entries();
        for (std::size_t i = 0; i < reg.NumEntries(); ++i) {
            const auto [b, row] = global_to_block_row(bases, e[i]);
            if (b == static_cast<std::size_t>(-1))
                continue;
            const auto cb = rMesh.Cells(b);
            if (cb.IsRagged()) {
                const auto r = static_cast<std::size_t>(row);
                const std::int64_t* p = cb.Row(r);
                const std::size_t sz = cb.RowSize(r);
                for (std::size_t j = 0; j < sz; ++j)
                    if (p[j] >= 0 && static_cast<std::size_t>(p[j]) < n)
                        mask[static_cast<std::size_t>(p[j])] = 1;
            } else {
                const std::size_t k = cb.NodesPerCell();
                const NDArray& conn = cb.Conn();
                for (std::size_t j = 0; j < k; ++j) {
                    const std::int64_t v = read_int(conn, static_cast<std::size_t>(row) * k + j);
                    if (v >= 0 && static_cast<std::size_t>(v) < n)
                        mask[static_cast<std::size_t>(v)] = 1;
                }
            }
        }
        return mask;
    }
    throw std::invalid_argument(std::string(pOp) + ": unknown region '" + rRegion + "'");
}

/// Volume cells whose signed volume is negative.
inline std::int64_t deform_count_inverted(const Mesh& rMesh) {
    std::int64_t inverted = 0;
    const NDArray& pts = rMesh.Points();
    const std::size_t pdim = rMesh.PointDim();
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        if (cell_type_dimension(cell_type_from_name(cb.Type())) != 3)
            continue;
        CellRings rings;
        std::vector<Vec3> local_pts;
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            if (cell_rings(cb, c, pts, pdim, rings, local_pts)) {
                const PolyMeasure pm = poly_measure(rings, local_pts.data());
                if (pm.mVolume < 0.0)
                    ++inverted;
            }
        }
    }
    return inverted;
}

/// The mesh with its points at @p rNew: a copy, with what moved counted. A
/// @p TOut has the members of `DeformResult`.
template <class TOut>
TOut deform_finalize(const Mesh& rMesh, const std::vector<Vec3>& rOrig,
                     const std::vector<Vec3>& rNew) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t pdim = rMesh.PointDim();
    TOut res;
    res.mMesh = clone_mesh(rMesh);
    NDArray out_pts(DType::Float64, {n, pdim});
    double* po = out_pts.As<double>();
    for (std::size_t i = 0; i < n; ++i) {
        const double d = vec3_norm(vec3_sub(rNew[i], rOrig[i]));
        if (d > 0.0) {
            ++res.mNumNodesMoved;
            res.mMaxDisplacement = std::max(res.mMaxDisplacement, d);
        }
        po[i * pdim + 0] = rNew[i][0];
        if (pdim > 1)
            po[i * pdim + 1] = rNew[i][1];
        if (pdim > 2)
            po[i * pdim + 2] = rNew[i][2];
    }
    res.mMesh.AssignPoints(std::move(out_pts));
    res.mNumInverted = deform_count_inverted(res.mMesh);
    return res;
}

}  // namespace meshioplusplus::detail
