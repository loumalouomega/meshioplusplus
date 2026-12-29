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

/// Curved meshes shared by the tests of the curved-cell operations.

// System includes
#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "../../src/cpp/src/detail/bernstein_jacobian.hpp"
#include "../../src/cpp/src/detail/curved_barrier.hpp"
#include "../../src/cpp/src/detail/quadratic_jacobian.hpp"
#include "../../src/cpp/src/detail/reference_element.hpp"

namespace curved_fixtures {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::detail::Vec3;

inline NDArray int_array(const std::vector<std::int64_t>& rV, std::size_t Cols) {
    NDArray a = NDArray::Uninit(DType::Int64, {rV.size() / Cols, Cols});
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

inline NDArray real_array(const std::vector<double>& rV, std::size_t Cols) {
    NDArray a = NDArray::Uninit(DType::Float64, {rV.size() / Cols, Cols});
    std::copy(rV.begin(), rV.end(), a.As<double>());
    return a;
}

inline Mesh one_cell(const std::string& rType, const std::vector<std::vector<double>>& rX) {
    std::vector<double> x;
    std::vector<std::int64_t> conn;
    for (const auto& p : rX) {
        conn.push_back(static_cast<std::int64_t>(conn.size()));
        x.insert(x.end(), p.begin(), p.end());
    }
    Mesh m;
    m.AssignPoints(real_array(x, rX[0].size()));
    m.AddCellBlock(rType, int_array(conn, rX.size()));
    return m;
}

/// The Jacobian determinant at a point of [0, 1]^d by central differences of the
/// tables of another part of the core: the quadratic shapes, or the Lagrange and
/// Bezier bases. Nothing outside the cell.
inline std::optional<double> determinant(const std::string& rType, const std::vector<Vec3>& rX,
                                         const std::array<double, 3>& rAt) {
    namespace d = meshioplusplus::detail;
    namespace l = meshioplusplus::lagrange;
    const auto type = meshioplusplus::cell_type_from_name(rType);
    const auto* e = d::bernstein_element(type, rX.size());
    const double u = rAt[0];
    const double v = rAt[1];
    const double w = rAt[2];
    if (e->mNumCorners == 3 || e->mNumCorners == 6 || (e->mDim == 3 && e->mNumCorners == 4))
        if (u + v + (e->mNumCorners == 4 ? w : 0.0) > 1.0 + 1e-12)
            return std::nullopt;
    std::vector<std::array<double, 3>> grad(rX.size());
    if (rType == "wedge15" || rType == "wedge18" || rType == "hexahedron20" ||
        rType == "hexahedron27" || rType == "tetra10") {
        static std::map<meshioplusplus::CellType, d::QuadraticSolid> cache;
        const d::QuadraticSolid& solid =
            cache.try_emplace(type, d::quadratic_solid(type)).first->second;
        std::array<double, 3> at = rAt;
        double scale[3] = {1.0, 1.0, 1.0};
        for (int k = 0; k < 3; ++k)
            if (rType[0] == 'h' || (rType[0] == 'w' && k == 2)) {
                at[static_cast<std::size_t>(k)] = 2.0 * at[static_cast<std::size_t>(k)] - 1.0;
                scale[k] = 2.0;
            }
        for (std::size_t i = 0; i < rX.size(); ++i) {
            const auto s = d::quadratic_shape(solid, i, at);
            for (std::size_t k = 0; k < 3; ++k)
                grad[i][k] = s.mGrad[k] * scale[k];
        }
    } else if (rType == "quad8") {
        // The usual serendipity functions on [-1, 1]^2.
        const auto n = [](double X, double Y) {
            std::array<double, 8> s{};
            const double c[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
            for (int i = 0; i < 4; ++i)
                s[static_cast<std::size_t>(i)] =
                    0.25 * (1 + c[i][0] * X) * (1 + c[i][1] * Y) * (c[i][0] * X + c[i][1] * Y - 1);
            s[4] = 0.5 * (1 - X * X) * (1 - Y);
            s[5] = 0.5 * (1 + X) * (1 - Y * Y);
            s[6] = 0.5 * (1 - X * X) * (1 + Y);
            s[7] = 0.5 * (1 - X) * (1 - Y * Y);
            return s;
        };
        const double x = 2 * u - 1;
        const double y = 2 * v - 1;
        const double h = 1e-5;
        for (std::size_t i = 0; i < 8; ++i)
            grad[i] = {(n(x + h, y)[i] - n(x - h, y)[i]) / h, (n(x, y + h)[i] - n(x, y - h)[i]) / h,
                       0.0};
    } else {
        d::ReferenceElementInfo info;
        d::reference_element_info(type, rX.size(), info);
        std::vector<double> value;
        const bool bezier = info.mIsBezier;
        const auto fill = [&](const std::vector<std::array<double, 3>>& rG,
                              const std::vector<std::size_t>& rTo) {
            for (std::size_t i = 0; i < rG.size(); ++i)
                grad[rTo[i]] = rG[i];
        };
        std::vector<std::array<double, 3>> g;
        std::vector<std::size_t> same(rX.size());
        for (std::size_t i = 0; i < same.size(); ++i)
            same[i] = i;
        if (bezier) {
            l::bernstein_basis_and_ders(info.mShape, info.mOrder, rAt, value, g);
            fill(g, same);
        } else {
            l::lagrange_shape_and_ders(info.mShape, info.mOrder, rAt, value, g);
            if (rType[0] != 'V' && info.mOrder > 2) {
                const auto a = l::vtk_lattice(info.mShape, info.mOrder);
                const auto b = l::gmsh_lattice(info.mShape, info.mOrder);
                for (std::size_t i = 0; i < a.size(); ++i)
                    for (std::size_t j = 0; j < b.size(); ++j)
                        if (a[i] == b[j])
                            same[i] = j;
            }
            fill(g, same);
        }
    }
    Vec3 c[3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    if (e->mDim == 2)
        c[2] = {0, 0, 1};
    for (std::size_t i = 0; i < rX.size(); ++i)
        for (int k = 0; k < e->mDim; ++k)
            for (std::size_t j = 0; j < 3; ++j)
                c[k][j] += grad[i][static_cast<std::size_t>(k)] * rX[i][j];
    return d::triple_product(c[0], c[1], c[2]);
}

/// The linear cells of the unit cube (or square) cut N times a side, as corner
/// points; hexahedra, or each cut in two wedges or six tetrahedra.
inline std::vector<std::vector<Vec3>> linear_cells(std::size_t Corners, int Dim, int N) {
    std::vector<std::vector<Vec3>> out;
    const double h = 1.0 / N;
    for (int k = 0; k < (Dim == 3 ? N : 1); ++k)
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                std::vector<Vec3> c;
                for (const auto& o : {std::array<int, 3>{0, 0, 0},
                                      {1, 0, 0},
                                      {1, 1, 0},
                                      {0, 1, 0},
                                      {0, 0, 1},
                                      {1, 0, 1},
                                      {1, 1, 1},
                                      {0, 1, 1}})
                    c.push_back({(i + o[0]) * h, (j + o[1]) * h, Dim == 3 ? (k + o[2]) * h : 0.0});
                std::vector<std::vector<int>> pick;
                if (Dim == 2)
                    pick = Corners == 4 ? std::vector<std::vector<int>>{{0, 1, 2, 3}}
                                        : std::vector<std::vector<int>>{{0, 1, 2}, {0, 2, 3}};
                else if (Corners == 8)
                    pick = {{0, 1, 2, 3, 4, 5, 6, 7}};
                else if (Corners == 6)
                    pick = {{0, 1, 2, 4, 5, 6}, {0, 2, 3, 4, 6, 7}};
                else
                    pick = {{0, 1, 2, 6}, {0, 2, 3, 6}, {0, 3, 7, 6},
                            {0, 7, 4, 6}, {0, 4, 5, 6}, {0, 5, 1, 6}};
                for (const auto& p : pick) {
                    std::vector<Vec3> cell;
                    for (const int q : p)
                        cell.push_back(c[static_cast<std::size_t>(q)]);
                    out.push_back(cell);
                }
            }
    return out;
}

/// The unit cube or square of cells of rType, its nodes merged; then every
/// point is moved by rMove.
template <class F>
Mesh block(const std::string& rType, int Dim, int N, F&& rMove) {
    namespace d = meshioplusplus::detail;
    const auto type = meshioplusplus::cell_type_from_name(rType);
    const std::map<std::string, std::size_t> nodes = {
        {"tetra10", 10}, {"tetra20", 20}, {"hexahedron20", 20}, {"hexahedron27", 27},
        {"wedge15", 15}, {"wedge18", 18}, {"triangle6", 6},     {"triangle10", 10},
        {"quad8", 8},    {"quad9", 9}};
    const auto* e = d::bernstein_element(type, nodes.at(rType));
    std::map<std::array<std::int64_t, 3>, std::int64_t> ids;
    std::vector<double> x;
    std::vector<std::int64_t> conn;
    for (const auto& cell : linear_cells(e->mNumCorners, Dim, N)) {
        std::vector<Vec3> p(e->mNumNodes);
        d::curved_barrier_straight(*e, cell.data(), p.data());
        for (const Vec3& q : p) {
            const std::array<std::int64_t, 3> key{
                std::llround(q[0] * 1e6), std::llround(q[1] * 1e6), std::llround(q[2] * 1e6)};
            const auto [it, fresh] = ids.emplace(key, static_cast<std::int64_t>(ids.size()));
            if (fresh)
                for (std::size_t k = 0; k < static_cast<std::size_t>(Dim); ++k)
                    x.push_back(static_cast<double>(key[k]) == 1e6 ? 1.0 : q[k]);
            conn.push_back(it->second);
        }
    }
    for (std::size_t i = 0; i < x.size(); i += static_cast<std::size_t>(Dim))
        rMove(x.data() + i);
    Mesh m;
    m.AssignPoints(real_array(x, static_cast<std::size_t>(Dim)));
    m.AddCellBlock(rType, int_array(conn, e->mNumNodes));
    return m;
}

/// Inner points moved at random by up to Amount of a cell's side.
inline Mesh shaken(const std::string& rType, int Dim, int N, double Amount) {
    std::mt19937 gen(11);
    return block(rType, Dim, N, [&, Dim, N, Amount](double* pX) {
        bool wall = false;
        for (int d = 0; d < Dim; ++d)
            wall = wall || pX[d] <= 0.0 || pX[d] >= 1.0;
        for (int d = 0; d < Dim; ++d) {
            const double r = 2.0 * static_cast<double>(gen()) / 4294967295.0 - 1.0;
            if (!wall)
                pX[d] += r * Amount / N;
        }
    });
}
inline Mesh shaken_block(const std::string& rType, int N, double Amount) {
    return shaken(rType, 3, N, Amount);
}
inline Mesh shaken_square(const std::string& rType, int N, double Amount) {
    return shaken(rType, 2, N, Amount);
}

/// The floor of the cube pushed up by a bump the cells above do not follow.
inline Mesh bulged_block(const std::string& rType, int N, double Height) {
    return block(rType, 3, N, [Height](double* pX) {
        if (pX[2] == 0.0)
            pX[2] = Height * 16.0 * pX[0] * (1.0 - pX[0]) * pX[1] * (1.0 - pX[1]);
    });
}

}  // namespace curved_fixtures
