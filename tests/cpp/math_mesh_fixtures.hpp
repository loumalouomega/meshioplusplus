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
// Meshes and fields of known answers for the operations of roadmap section 15:
// irregular versions of the primitives, sampled fields and sparse products.

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/mesh_operator.hpp"

namespace math_mesh {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::MeshOperatorResult;
using meshioplusplus::NDArray;
using Point = std::array<double, 3>;

/// A fixed pseudo-random value in [-1, 1).
inline double wobble(std::size_t Seed) {
    const double v = std::sin(static_cast<double>(Seed) * 12.9898 + 4.1414) * 43758.5453;
    return 2.0 * (v - std::floor(v)) - 1.0;
}

inline NDArray floats(const std::vector<double>& rValues, std::vector<std::size_t> Shape) {
    NDArray a(DType::Float64, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), a.As<double>());
    return a;
}

inline NDArray ints(const std::vector<std::int64_t>& rValues, std::vector<std::size_t> Shape) {
    NDArray a(DType::Int64, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), a.As<std::int64_t>());
    return a;
}

/// @p rMesh with every point off its bounding box moved by up to @p Move along
/// each axis (z stays on a flat mesh), so that no patch is regular.
inline Mesh jiggled(const Mesh& rMesh, double Move) {
    const std::size_t n = rMesh.NumPoints(), d = rMesh.PointDim();
    std::vector<double> xyz(rMesh.Points().As<double>(), rMesh.Points().As<double>() + n * d);
    std::vector<double> lo(d, 1e300), hi(d, -1e300);
    for (std::size_t i = 0; i < n * d; ++i) {
        lo[i % d] = std::min(lo[i % d], xyz[i]);
        hi[i % d] = std::max(hi[i % d], xyz[i]);
    }
    for (std::size_t i = 0; i < n; ++i) {
        bool inner = true;
        for (std::size_t c = 0; c < d; ++c)
            if (hi[c] > lo[c])
                inner = inner && xyz[i * d + c] > lo[c] + 1e-9 && xyz[i * d + c] < hi[c] - 1e-9;
        for (std::size_t c = 0; inner && c < d; ++c)
            if (hi[c] > lo[c])
                xyz[i * d + c] += Move * wobble(i * d + c + 1);
    }
    Mesh out;
    out.AssignPoints(floats(xyz, {n, d}));
    for (const auto cb : rMesh.CellRange())
        out.AddCellBlock(cb.Type(), meshioplusplus::detail::data_owned_copy(cb.Conn()));
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        out.AddRegion(rMesh.Region(r));
    return out;
}

inline Point point(const Mesh& rMesh, std::size_t I) {
    const std::size_t d = rMesh.PointDim();
    const double* p = rMesh.Points().As<double>() + I * d;
    return {p[0], p[1], d > 2 ? p[2] : 0.0};
}

/// Adds `Nc` components of @p rField at the points.
inline void sample(Mesh& rMesh, const std::string& rName, std::size_t Nc,
                   const std::function<std::vector<double>(const Point&)>& rField) {
    std::vector<double> values;
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i) {
        const std::vector<double> v = rField(point(rMesh, i));
        values.insert(values.end(), v.begin(), v.end());
    }
    rMesh.AddPointData(rName, floats(values, Nc == 1 ? std::vector<std::size_t>{rMesh.NumPoints()}
                                                     : std::vector<std::size_t>{rMesh.NumPoints(),
                                                                                Nc}));
}

inline std::vector<double> multiply(const MeshOperatorResult& rA, const std::vector<double>& rX) {
    std::vector<double> y(static_cast<std::size_t>(rA.mRows), 0.0);
    for (std::size_t r = 0; r < y.size(); ++r)
        for (std::int64_t k = rA.mIndptr[r]; k < rA.mIndptr[r + 1]; ++k)
            y[r] += rA.mValues[static_cast<std::size_t>(k)] *
                    rX[static_cast<std::size_t>(rA.mIndices[static_cast<std::size_t>(k)])];
    return y;
}

inline std::vector<double> transposed(const MeshOperatorResult& rA,
                                      const std::vector<double>& rX) {
    std::vector<double> y(static_cast<std::size_t>(rA.mCols), 0.0);
    for (std::size_t r = 0; r < static_cast<std::size_t>(rA.mRows); ++r)
        for (std::int64_t k = rA.mIndptr[r]; k < rA.mIndptr[r + 1]; ++k)
            y[static_cast<std::size_t>(rA.mIndices[static_cast<std::size_t>(k)])] +=
                rA.mValues[static_cast<std::size_t>(k)] * rX[r];
    return y;
}

}  // namespace math_mesh
