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
 * @file detail/node_table.hpp
 * @brief The `.node` table shared by the TetGen and Triangle writers.
 *
 * A **core-private** header: no installed header names it, and it adds
 * nothing to the API or the ABI.
 */

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "typed_view.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Write a marker/ref value: integral values as integers, else `%.16e`.
 */
inline void node_table_write_marker(std::ostream& rOs, double v) {
    const double r = std::nearbyint(v);
    if (v == r && std::fabs(v) < 9.2e18) {
        rOs << static_cast<std::int64_t>(r);
    } else {
        char buf[40];
        snprintf_c(buf, sizeof(buf), "%.16e", v);
        rOs << buf;
    }
}

/**
 * @brief A data array of a table: a name and how many columns it takes, one per component.
 */
struct NodeTableArray {
    std::string mName;
    std::size_t mWidth = 1;
};

/// The values @p rArray holds for each of @p Rows rows (1 for an empty table).
inline std::size_t node_table_width(const NDArray& rArray, std::size_t Rows) {
    return Rows == 0 ? 1 : std::max<std::size_t>(rArray.Size() / Rows, 1);
}

/// The columns @p rArrays take together.
inline std::size_t node_table_num_columns(const std::vector<NodeTableArray>& rArrays) {
    std::size_t n = 0;
    for (const auto& array : rArrays)
        n += array.mWidth;
    return n;
}

/// The names of the columns, comma separated: `t`, or `v[0], v[1], v[2]` for a vector.
inline std::string node_table_column_names(const std::vector<NodeTableArray>& rArrays) {
    std::string out;
    for (const auto& array : rArrays)
        for (std::size_t c = 0; c < array.mWidth; ++c) {
            out += out.empty() ? "" : ", ";
            out += array.mName;
            if (array.mWidth > 1)
                out += "[" + std::to_string(c) + "]";
        }
    return out;
}

/// Where the first scalar array whose name holds `:ref` is in @p rArrays, or its size.
inline std::size_t node_table_find_ref(const std::vector<NodeTableArray>& rArrays) {
    return static_cast<std::size_t>(std::find_if(rArrays.begin(), rArrays.end(),
                                                 [](const NodeTableArray& rArray) {
                                                     return rArray.mWidth == 1 &&
                                                            rArray.mName.find(":ref") !=
                                                                std::string::npos;
                                                 }) -
                                    rArrays.begin());
}

/**
 * @brief Split the point data into attribute columns and at most one marker
 * column (the first scalar ":ref" array, or else the first scalar one).
 */
inline void node_table_split_arrays(const Mesh& rMesh, std::vector<NodeTableArray>& rAttrs,
                                    std::vector<NodeTableArray>& rRefs) {
    // The names are sorted: a deterministic column order.
    for (const auto& name : rMesh.PointDataNames())
        rAttrs.push_back({name, node_table_width(rMesh.PointData(name), rMesh.NumPoints())});
    std::size_t at = node_table_find_ref(rAttrs);
    if (at == rAttrs.size())
        at = static_cast<std::size_t>(
            std::find_if(rAttrs.begin(), rAttrs.end(),
                         [](const NodeTableArray& rArray) { return rArray.mWidth == 1; }) -
            rAttrs.begin());
    if (at == rAttrs.size())
        return;
    rRefs.push_back(rAttrs[at]);
    rAttrs.erase(rAttrs.begin() + static_cast<std::ptrdiff_t>(at));
}

/**
 * @brief Write the `.node` rows: index, @p Dim coordinates and the attribute
 * columns as `%.16e`, then the marker columns through
 * `node_table_write_marker`.
 */
template <int Dim>
void node_table_write_rows(std::ostream& rOs, const Mesh& rMesh,
                           const std::vector<NodeTableArray>& rAttrs,
                           const std::vector<NodeTableArray>& rRefs) {
    const NDArray& points = rMesh.Points();
    const std::size_t np = rMesh.NumPoints();
    char fbuf[40];
    const DoubleView point_values(points);
    // One view per attribute / reference array, made before the row loop.
    std::vector<std::optional<DoubleView>> attrs(rAttrs.size());
    for (std::size_t a = 0; a < rAttrs.size(); ++a)
        attrs[a].emplace(rMesh.PointData(rAttrs[a].mName));
    std::vector<std::optional<DoubleView>> refs(rRefs.size());
    for (std::size_t a = 0; a < rRefs.size(); ++a)
        refs[a].emplace(rMesh.PointData(rRefs[a].mName));
    for (std::size_t i = 0; i < np; ++i) {
        rOs << i;
        for (std::size_t c = 0; c < Dim; ++c) {
            snprintf_c(fbuf, sizeof(fbuf), "%.16e", point_values[i * Dim + c]);
            rOs << " " << fbuf;
        }
        for (std::size_t a = 0; a < attrs.size(); ++a)
            for (std::size_t c = 0; c < rAttrs[a].mWidth; ++c) {
                snprintf_c(fbuf, sizeof(fbuf), "%.16e", (*attrs[a])[i * rAttrs[a].mWidth + c]);
                rOs << " " << fbuf;
            }
        for (const auto& ref : refs) {
            rOs << " ";
            node_table_write_marker(rOs, (*ref)[i]);
        }
        rOs << "\n";
    }
}

/**
 * @brief The cell data of an `.ele` table over the blocks of @p rType, the
 * first scalar ":ref" array in front.
 */
inline std::vector<NodeTableArray> node_table_cell_arrays(const Mesh& rMesh,
                                                          const std::string& rType) {
    std::vector<NodeTableArray> out;
    for (const auto& name : rMesh.CellDataNames()) {  // sorted
        NodeTableArray array{name, 1};
        for (std::size_t b = 0; b < rMesh.NumCellBlocks() && b < rMesh.CellDataNumBlocks(name); ++b)
            if (const auto cb = rMesh.Cells(b); cb.Type() == rType)
                array.mWidth = std::max(array.mWidth,
                                        node_table_width(rMesh.CellData(name, b), cb.NumCells()));
        out.push_back(std::move(array));
    }
    if (const std::size_t at = node_table_find_ref(out); at < out.size())
        std::rotate(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(at),
                    out.begin() + static_cast<std::ptrdiff_t>(at) + 1);
    return out;
}

/**
 * @brief Write the `.ele` rows of every block of @p rType, numbered on from
 * block to block: index, @p NodesPerCell nodes and the columns of @p rArrays
 * through `node_table_write_marker` (0 where a block has none).
 */
inline void node_table_write_cells(std::ostream& rOs, const Mesh& rMesh, const std::string& rType,
                                   std::size_t NodesPerCell,
                                   const std::vector<NodeTableArray>& rArrays) {
    std::size_t id = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        if (cb.Type() != rType)
            continue;
        const Int64View conn(cb.Conn());
        const std::size_t n = cb.NumCells();
        std::vector<std::optional<DoubleView>> values(rArrays.size());
        for (std::size_t a = 0; a < rArrays.size(); ++a)
            if (b < rMesh.CellDataNumBlocks(rArrays[a].mName))
                if (const NDArray& array = rMesh.CellData(rArrays[a].mName, b);
                    array.Size() == n * rArrays[a].mWidth)
                    values[a].emplace(array);
        for (std::size_t i = 0; i < n; ++i) {
            rOs << id++;
            for (std::size_t c = 0; c < NodesPerCell; ++c)
                rOs << " " << conn[i * NodesPerCell + c];
            for (std::size_t a = 0; a < values.size(); ++a)
                for (std::size_t c = 0; c < rArrays[a].mWidth; ++c) {
                    rOs << " ";
                    if (values[a])
                        node_table_write_marker(rOs, (*values[a])[i * rArrays[a].mWidth + c]);
                    else
                        rOs << "0";
                }
            rOs << "\n";
        }
    }
}

}  // namespace meshioplusplus::detail
