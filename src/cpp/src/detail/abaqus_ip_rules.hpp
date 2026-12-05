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
 * @file detail/abaqus_ip_rules.hpp
 * @brief Where Abaqus puts an element's integration points (roadmap 8.3).
 *
 * The rules whose point order the Abaqus element library documents without
 * ambiguity, in meshio++'s `[0, 1]` reference frame: the tensor Gauss rules
 * of the continuum quadrilaterals and hexahedra (2x2, 3x3, 2x2x2, 3x3x3, the
 * first isoparametric coordinate fastest, then the second, then the third) and
 * the one-point rules (reduced-integration linear elements, the linear
 * triangle and tetrahedron) at the centroid. Abaqus' isoparametric corners are
 * meshio++'s (no node permutation), so the `[-1, 1]` points map by `(x + 1) / 2`.
 *
 * Other elements (C3D10, CPS6, the wedges, shells with their section points,
 * the modified `M`, pore-pressure `P` and coupled `T` variants) are left
 * without a rule: their layout still reads, and `ip_to_points` uses the
 * layout's order. The Python twin is `abaqus_ip_rule` in `abaqus_fil/_abaqus_fil.py`.
 */

// System includes
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "quadrature.hpp"

namespace meshioplusplus::detail {

/**
 * @brief The integration points and weights of Abaqus element @p Name read as
 *        meshio++ type @p Type, or false when no rule is documented here.
 */
inline bool abaqus_ip_rule(std::string_view Name, CellType Type, QuadratureRule& rRule, int& rDim) {
    rRule = QuadratureRule{};
    rDim = 0;
    int family_dim = 0;
    std::size_t at = 0;
    if (Name.starts_with("C3D")) {
        family_dim = 3;
        at = 3;
    } else if (Name.starts_with("CPS") || Name.starts_with("CPE") || Name.starts_with("CAX")) {
        family_dim = 2;
        at = 3;
    } else {
        return false;
    }
    std::size_t digits = at;
    while (digits < Name.size() && std::isdigit(static_cast<unsigned char>(Name[digits])))
        ++digits;
    if (digits == at)
        return false;
    bool reduced = false;
    for (std::size_t i = digits; i < Name.size(); ++i) {
        if (Name[i] == 'R')
            reduced = true;
        else if (Name[i] != 'H' && Name[i] != 'I')
            return false;  // M, P, T, E, ...: a different formulation
    }
    int tensor = 0;  // points per direction; 0 = the centroid
    switch (Type) {
        case CellType::Hexahedron:
        case CellType::Quad:
            tensor = reduced ? 0 : 2;
            break;
        case CellType::Hexahedron20:
        case CellType::Quad8:
            tensor = reduced ? 2 : 3;
            break;
        case CellType::Tetra:
        case CellType::Triangle:
            tensor = 0;
            break;
        default:
            return false;
    }
    const bool solid =
        Type == CellType::Hexahedron || Type == CellType::Hexahedron20 || Type == CellType::Tetra;
    if (solid != (family_dim == 3))
        return false;
    rDim = family_dim;
    if (tensor == 0) {
        if (Type == CellType::Tetra) {
            rRule.mPoints.push_back({0.25, 0.25, 0.25});
            rRule.mWeights.push_back(1.0 / 6.0);
        } else if (Type == CellType::Triangle) {
            rRule.mPoints.push_back({1.0 / 3.0, 1.0 / 3.0, 0.0});
            rRule.mWeights.push_back(0.5);
        } else {
            rRule.mPoints.push_back({0.5, 0.5, rDim == 3 ? 0.5 : 0.0});
            rRule.mWeights.push_back(1.0);
        }
        return true;
    }
    // Closed forms on [0, 1] (the Python twin's, bit for bit).
    std::vector<double> x, w;
    if (tensor == 2) {
        // NOLINTNEXTLINE(modernize-use-std-numbers): the Python twin's formula, bit for bit.
        const double g = 0.5 / std::sqrt(3.0);
        x = {0.5 - g, 0.5 + g};
        w = {0.5, 0.5};
    } else {
        const double g = 0.5 * std::sqrt(0.6);
        x = {0.5 - g, 0.5, 0.5 + g};
        w = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
    }
    const std::size_t n = x.size();
    const std::size_t nk = rDim == 3 ? n : 1;
    for (std::size_t k = 0; k < nk; ++k)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i) {
                rRule.mPoints.push_back({x[i], x[j], rDim == 3 ? x[k] : 0.0});
                rRule.mWeights.push_back(w[i] * w[j] * (rDim == 3 ? w[k] : 1.0));
            }
    return true;
}

}  // namespace meshioplusplus::detail
