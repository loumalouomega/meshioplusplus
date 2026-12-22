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
// System includes
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/log.hpp"

// Project includes (private, not installed)
#include "../detail/intrinsic_tri.hpp"
#include "../detail/operator_csr.hpp"
#include "../detail/sparse_solve.hpp"
#include "../detail/surface_fem.hpp"

namespace meshioplusplus {

IntrinsicDelaunayResult intrinsic_delaunay(const Mesh& rMesh,
                                           const IntrinsicDelaunayOptions& rOptions) {
    if (rOptions.mMaxFlips < 0)
        throw std::invalid_argument("intrinsic_delaunay: max_flips must not be negative");
    detail::SurfaceFem fem = detail::build_surface_fem(rMesh, "intrinsic_delaunay");
    const detail::IntrinsicTriReport report =
        detail::make_intrinsic_delaunay(fem, rOptions.mMaxFlips);

    IntrinsicDelaunayResult result;
    std::vector<double> mass;
    std::vector<detail::SparseTriplet> stiffness;
    detail::surface_fem_assemble(fem, mass, stiffness);
    const std::size_t n = fem.mPoints.size();
    result.mLaplacian =
        detail::operator_from_triplets(n, n, std::move(stiffness), fem.mNumDegenerate);
    result.mMass =
        detail::operator_from_triplets(n, n, detail::diagonal_triplets(mass), fem.mNumDegenerate);
    result.mTriangles.reserve(3 * fem.mTriangles.size());
    result.mEdgeLengths.reserve(3 * fem.mTriangles.size());
    for (std::size_t t = 0; t < fem.mTriangles.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            result.mTriangles.push_back(fem.mTriangles[t].mNodes[k]);
            result.mEdgeLengths.push_back(report.mLengths[t][k]);
        }
    result.mNumFlips = report.mNumFlips;
    result.mNumInteriorEdges = report.mNumInteriorEdges;
    result.mNumBoundaryEdges = report.mNumBoundaryEdges;
    result.mNumFixedEdges = report.mNumFixedEdges;
    result.mNumNegativeBefore = report.mNumNegativeBefore;
    result.mNumNegativeAfter = report.mNumNegativeAfter;
    result.mMinCotanWeightBefore = report.mMinWeightBefore;
    result.mMinCotanWeightAfter = report.mMinWeightAfter;
    result.mNumDegenerate = fem.mNumDegenerate;
    result.mConverged = report.mConverged;
    if (!report.mConverged)
        result.mWarnings.push_back("intrinsic_delaunay: stopped at the cap of " +
                                   std::to_string(report.mNumFlips) + " flips");
    if (report.mNumNegativeAfter > 0)
        result.mWarnings.push_back(
            "intrinsic_delaunay: " + std::to_string(report.mNumNegativeAfter) +
            " interior edges keep a negative weight");
    for (const std::string& r_w : result.mWarnings)
        log::warn("{}", r_w);
    return result;
}

}  // namespace meshioplusplus
