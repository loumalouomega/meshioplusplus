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
#pragma once

/**
 * @file detail/quadratic_jacobian.hpp
 * @brief The sign of a quadratic solid's Jacobian at its nodes, for `untangle`'s
 * report.
 *
 * The map of a quadratic cell can fold although its corners are fine, when a node
 * of an edge or face sits too far off. A Jacobian that is not positive at a node
 * proves that; positive ones at every node do not prove the opposite. The nodes are
 * in the VTK order. The quadratic pyramids are left out: their shape functions are
 * rational and have no gradient at the apex.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 */

// System includes
#include <array>
#include <cstddef>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus::detail {

/// A value with its derivatives along the three reference directions.
struct RefDual {
    double mValue = 0.0;
    Vec3 mGrad{0.0, 0.0, 0.0};

    friend RefDual operator+(const RefDual& rA, const RefDual& rB) {
        return {rA.mValue + rB.mValue, vec3_add(rA.mGrad, rB.mGrad)};
    }
    friend RefDual operator*(const RefDual& rA, const RefDual& rB) {
        RefDual out{rA.mValue * rB.mValue, {}};
        for (std::size_t k = 0; k < 3; ++k)
            out.mGrad[k] = rA.mGrad[k] * rB.mValue + rA.mValue * rB.mGrad[k];
        return out;
    }
    friend RefDual operator+(double A, const RefDual& rB) { return {A + rB.mValue, rB.mGrad}; }
    friend RefDual operator*(double A, const RefDual& rB) {
        return {A * rB.mValue, vec3_scale(rB.mGrad, A)};
    }
};

/// The nodes of a quadratic solid in reference coordinates: a cube `[-1, 1]^3`, a
/// tetrahedron `r, s, t >= 0, r + s + t <= 1`, or a triangle times `[-1, 1]`.
struct QuadraticSolid {
    CellType mType;
    std::vector<Vec3> mNodes;
    /// Per node to evaluate at, per node of the cell, the shape function's gradient.
    std::vector<Vec3> mGrad;

    /// The least Jacobian determinant over the nodes of the cell with points @p pP.
    double LeastJacobian(const std::vector<Vec3>& rP) const {
        const std::size_t n = mNodes.size();
        double least = 0.0;
        for (std::size_t at = 0; at < n; ++at) {
            std::array<Vec3, 3> j{};
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t r = 0; r < 3; ++r)
                    for (std::size_t x = 0; x < 3; ++x)
                        j[r][x] += mGrad[at * n + i][r] * rP[i][x];
            const double det = triple_product(j[0], j[1], j[2]);
            least = at == 0 || det < least ? det : least;
        }
        return least;
    }
};

inline RefDual quadratic_shape(const QuadraticSolid& rSolid, std::size_t I, const Vec3& rAt) {
    const std::array<RefDual, 3> x{RefDual{rAt[0], {1.0, 0.0, 0.0}},
                                   RefDual{rAt[1], {0.0, 1.0, 0.0}},
                                   RefDual{rAt[2], {0.0, 0.0, 1.0}}};
    const Vec3& at = rSolid.mNodes[I];
    // Along [-1, 1]: the quadratic that is 1 at @p Node and 0 at the other two of -1, 0, 1.
    const auto line = [](const RefDual& rX, double Node) {
        return Node == 0.0 ? 1.0 + -1.0 * (rX * rX) : 0.5 * (rX * (rX + RefDual{Node, {}}));
    };
    const auto half = [](const RefDual& rX, double Node) { return 0.5 * (1.0 + Node * rX); };
    // On a simplex: from the barycentric coordinates and those of the node, 0, 1/2 or 1.
    const auto simplex = [](const std::vector<RefDual>& rL, const std::vector<double>& rNode) {
        RefDual out{1.0, {}};
        for (std::size_t k = 0; k < rL.size(); ++k) {
            if (rNode[k] == 1.0)
                return rL[k] * (-1.0 + 2.0 * rL[k]);
            if (rNode[k] == 0.5)
                out = 2.0 * (out * rL[k]);
        }
        return out;
    };
    switch (rSolid.mType) {
        case CellType::Tetra10: {
            const RefDual rest = 1.0 + -1.0 * (x[0] + x[1] + x[2]);
            return simplex({rest, x[0], x[1], x[2]},
                           {1.0 - at[0] - at[1] - at[2], at[0], at[1], at[2]});
        }
        case CellType::Hexahedron27:
            return line(x[0], at[0]) * line(x[1], at[1]) * line(x[2], at[2]);
        case CellType::Hexahedron20: {
            RefDual out{1.0, {}};
            RefDual sum{-2.0, {}};
            bool corner = true;
            for (std::size_t k = 0; k < 3; ++k) {
                corner = corner && at[k] != 0.0;
                out = out * (at[k] == 0.0 ? line(x[k], 0.0) : half(x[k], at[k]));
                sum = sum + at[k] * x[k];
            }
            return corner ? out * sum : out;
        }
        default:
            break;
    }
    // The wedges: a triangle's functions times a line's.
    const RefDual rest = 1.0 + -1.0 * (x[0] + x[1]);
    const std::vector<RefDual> tri{rest, x[0], x[1]};
    const std::vector<double> node{1.0 - at[0] - at[1], at[0], at[1]};
    if (rSolid.mType == CellType::Wedge18)
        return simplex(tri, node) * line(x[2], at[2]);
    RefDual linear{0.0, {}};
    bool corner = false;
    for (std::size_t k = 0; k < 3; ++k)
        if (node[k] == 1.0) {
            linear = tri[k];
            corner = true;
        }
    if (!corner)
        return simplex(tri, node) * half(x[2], at[2]);
    if (at[2] == 0.0)
        return linear * line(x[2], 0.0);
    return simplex(tri, node) * half(x[2], at[2]) + -0.5 * (linear * line(x[2], 0.0));
}

/// The solid of @p Type; no nodes when it is not a quadratic one that this knows.
inline QuadraticSolid quadratic_solid(CellType Type) {
    QuadraticSolid out{Type, {}, {}};
    std::vector<Vec3> corners;
    std::vector<std::vector<int>> means;  // the other nodes, each amid these corners
    switch (Type) {
        case CellType::Tetra10:
            corners = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            means = {{0, 1}, {1, 2}, {0, 2}, {0, 3}, {1, 3}, {2, 3}};
            break;
        case CellType::Hexahedron20:
        case CellType::Hexahedron27:
            corners = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
                       {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1}};
            means = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {4, 5}, {5, 6},
                     {6, 7}, {7, 4}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
            if (Type == CellType::Hexahedron27)
                means.insert(means.end(), {{0, 4, 7, 3},
                                           {1, 2, 6, 5},
                                           {0, 1, 5, 4},
                                           {2, 3, 7, 6},
                                           {0, 1, 2, 3},
                                           {4, 5, 6, 7},
                                           {0, 1, 2, 3, 4, 5, 6, 7}});
            break;
        case CellType::Wedge15:
        case CellType::Wedge18:
            corners = {{0, 0, -1}, {1, 0, -1}, {0, 1, -1}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}};
            means = {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}};
            if (Type == CellType::Wedge18)
                means.insert(means.end(), {{0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}});
            break;
        default:
            return out;
    }
    out.mNodes = corners;
    for (const auto& r_of : means) {
        Vec3 p{0.0, 0.0, 0.0};
        for (const int c : r_of)
            p = vec3_add(p, corners[static_cast<std::size_t>(c)]);
        out.mNodes.push_back(vec3_scale(p, 1.0 / static_cast<double>(r_of.size())));
    }
    for (const Vec3& r_at : out.mNodes)
        for (std::size_t i = 0; i < out.mNodes.size(); ++i)
            out.mGrad.push_back(quadratic_shape(out, i, r_at).mGrad);
    return out;
}

}  // namespace meshioplusplus::detail
