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
 * @file detail/operator_csr.hpp
 * @brief `operator_from_triplets`: summed triplets as the public compressed-row
 * `MeshOperatorResult`. A **core-private** header (not installed).
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "sparse_solve.hpp"

namespace meshioplusplus {
namespace detail {

/// The @p Rows x @p Cols matrix of @p Triplets, duplicates summed, columns ascending.
inline MeshOperatorResult operator_from_triplets(std::size_t Rows, std::size_t Cols,
                                                 std::vector<SparseTriplet>&& Triplets,
                                                 std::int64_t NumDegenerate) {
    const SparseCsr csr = csr_from_triplets(Rows, Cols, std::move(Triplets));
    MeshOperatorResult out;
    out.mRows = static_cast<std::int64_t>(csr.mRows);
    out.mCols = static_cast<std::int64_t>(csr.mCols);
    out.mIndptr.assign(csr.mStart.begin(), csr.mStart.end());
    out.mIndices.assign(csr.mCol.begin(), csr.mCol.end());
    out.mValues = csr.mValue;
    out.mNumDegenerate = NumDegenerate;
    return out;
}

/// The lumped mass @p rMass as diagonal triplets, zero entries left out.
inline std::vector<SparseTriplet> diagonal_triplets(const std::vector<double>& rMass) {
    std::vector<SparseTriplet> out;
    for (std::size_t i = 0; i < rMass.size(); ++i)
        if (rMass[i] != 0.0)
            out.push_back({i, i, rMass[i]});
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
