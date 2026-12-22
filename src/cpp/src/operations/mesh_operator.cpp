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
#include <array>
#include <stdexcept>
#include <vector>

// Project includes
#include "meshioplusplus/operations/mesh_operator.hpp"
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "../detail/intrinsic_tri.hpp"
#include "../detail/operator_csr.hpp"
#include "../detail/sparse_solve.hpp"
#include "../detail/surface_fem.hpp"
#include "../detail/tet_fem.hpp"

namespace meshioplusplus {

MeshOperatorResult mesh_operator(const Mesh& rMesh, const MeshOperatorOptions& rOptions) {
    using detail::SparseTriplet;
    using detail::Vec3;

    if (rOptions.mIntrinsicDelaunay && rOptions.mKind == MeshOperatorKind::Gradient)
        throw std::invalid_argument(
            "mesh_operator: the gradient needs the input triangles; an intrinsic triangle has no "
            "plane in space");
    if (detail::mesh_is_pure_tetra(rMesh)) {
        if (rOptions.mIntrinsicDelaunay)
            throw std::invalid_argument(
                "mesh_operator: intrinsic_delaunay is for a triangle surface, not tetrahedra");
        const detail::TetFem fem = detail::build_tet_fem(rMesh, "mesh_operator");
        const std::size_t n = fem.mPoints.size();
        std::size_t rows = n;
        std::vector<SparseTriplet> triplets;
        switch (rOptions.mKind) {
            case MeshOperatorKind::Laplacian: {
                std::vector<double> mass;
                detail::tet_fem_assemble(fem, mass, triplets);
                break;
            }
            case MeshOperatorKind::MassLumped: {
                std::vector<double> mass;
                std::vector<SparseTriplet> stiffness;
                detail::tet_fem_assemble(fem, mass, stiffness);
                triplets = detail::diagonal_triplets(mass);
                break;
            }
            case MeshOperatorKind::MassConsistent: {
                double M[4][4];
                for (const detail::TetFemCell& tc : fem.mCells) {
                    detail::tet_p1_mass_consistent(tc.mVolume, M);
                    for (std::size_t a = 0; a < 4; ++a)
                        for (std::size_t b = 0; b < 4; ++b)
                            triplets.push_back({static_cast<std::size_t>(tc.mNodes[a]),
                                                static_cast<std::size_t>(tc.mNodes[b]), M[a][b]});
                }
                break;
            }
            case MeshOperatorKind::Gradient: {
                rows = 3 * static_cast<std::size_t>(fem.mNumInput);
                for (const detail::TetFemCell& tc : fem.mCells) {
                    for (std::size_t a = 0; a < 4; ++a)
                        for (std::size_t k = 0; k < 3; ++k)
                            triplets.push_back({3 * static_cast<std::size_t>(tc.mIndex) + k,
                                                static_cast<std::size_t>(tc.mNodes[a]),
                                                tc.mGrad[a][k]});
                }
                break;
            }
            default:
                throw std::invalid_argument("mesh_operator: unknown kind");
        }
        return detail::operator_from_triplets(rows, n, std::move(triplets), fem.mNumDegenerate);
    }

    detail::SurfaceFem fem = detail::build_surface_fem(rMesh, "mesh_operator");
    if (rOptions.mIntrinsicDelaunay)
        detail::make_intrinsic_delaunay(fem);
    const std::size_t n = fem.mPoints.size();

    std::size_t rows = n;
    std::vector<SparseTriplet> triplets;
    switch (rOptions.mKind) {
        case MeshOperatorKind::Laplacian: {
            std::vector<double> mass;
            detail::surface_fem_assemble(fem, mass, triplets);
            break;
        }
        case MeshOperatorKind::MassLumped: {
            std::vector<double> mass;
            std::vector<SparseTriplet> stiffness;
            detail::surface_fem_assemble(fem, mass, stiffness);
            triplets = detail::diagonal_triplets(mass);
            break;
        }
        case MeshOperatorKind::MassConsistent: {
            for (const detail::SurfaceFemTriangle& t : fem.mTriangles)
                for (std::size_t a = 0; a < 3; ++a)
                    for (std::size_t b = 0; b < 3; ++b)
                        triplets.push_back({static_cast<std::size_t>(t.mNodes[a]),
                                            static_cast<std::size_t>(t.mNodes[b]),
                                            t.mDoubleArea / 24.0 * (a == b ? 2.0 : 1.0)});
            break;
        }
        case MeshOperatorKind::Gradient: {
            rows = 3 * static_cast<std::size_t>(fem.mNumInput);
            for (const detail::SurfaceFemTriangle& t : fem.mTriangles) {
                const std::array<Vec3, 3> p = {fem.mPoints[static_cast<std::size_t>(t.mNodes[0])],
                                               fem.mPoints[static_cast<std::size_t>(t.mNodes[1])],
                                               fem.mPoints[static_cast<std::size_t>(t.mNodes[2])]};
                const Vec3 normal =
                    detail::vec3_cross(detail::vec3_sub(p[1], p[0]), detail::vec3_sub(p[2], p[0]));
                // The unit normal; |normal| is the doubled area.
                const Vec3 unit = {normal[0] / t.mDoubleArea, normal[1] / t.mDoubleArea,
                                   normal[2] / t.mDoubleArea};
                for (std::size_t i = 0; i < 3; ++i) {
                    // grad(phi_i) = n x e_i / (2 A), e_i the opposite edge, counter-clockwise.
                    const Vec3 edge = detail::vec3_sub(p[(i + 2) % 3], p[(i + 1) % 3]);
                    const Vec3 g = detail::vec3_cross(unit, edge);
                    for (std::size_t k = 0; k < 3; ++k)
                        triplets.push_back({3 * static_cast<std::size_t>(t.mIndex) + k,
                                            static_cast<std::size_t>(t.mNodes[i]),
                                            g[k] / t.mDoubleArea});
                }
            }
            break;
        }
        default:
            throw std::invalid_argument("mesh_operator: unknown kind");
    }

    return detail::operator_from_triplets(rows, n, std::move(triplets), fem.mNumDegenerate);
}

}  // namespace meshioplusplus
