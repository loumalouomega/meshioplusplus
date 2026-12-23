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
// The truncated quadric solve; see the header.

// System includes
#include <algorithm>
#include <cstddef>

// Project includes (private, not installed)
#include "jacobi_eigen.hpp"
#include "quadric_minimiser.hpp"

namespace meshioplusplus {
namespace detail {

QuadricMinimum quadric_minimise(std::array<double, 9> A, const Vec3& rB, const Vec3& rFrom,
                                double Rank, double MaxStep) {
    std::array<double, 9> v{};
    std::array<double, 3> w{};
    jacobi_eigen_sym(A.data(), 3, w.data(), v.data(), 1e-30);
    const double most = std::max({w[0], w[1], w[2]});
    std::array<bool, 3> kept{};
    for (std::size_t k = 0; k < 3; ++k)
        kept[k] = w[k] > Rank * most;
    for (;;) {
        QuadricMinimum out;
        out.mPoint = rFrom;
        std::size_t least = 3;
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3 axis{v[k], v[3 + k], v[6 + k]};
            if (!kept[k]) {
                out.mFree = axis;
                continue;
            }
            out.mPoint = vec3_add(out.mPoint, vec3_scale(axis, vec3_dot(axis, rB) / w[k]));
            ++out.mRank;
            if (least == 3 || w[k] < w[least])
                least = k;
        }
        if (!(MaxStep > 0.0) || out.mRank == 0 ||
            vec3_norm(vec3_sub(out.mPoint, rFrom)) <= MaxStep)
            return out;
        kept[least] = false;
    }
}

}  // namespace detail
}  // namespace meshioplusplus
