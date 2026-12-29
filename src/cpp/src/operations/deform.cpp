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

#include "meshioplusplus/operations/deform.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"

#include "../detail/bounding_box_utils.hpp"
#include "../detail/deform_common.hpp"
#include "../detail/iga_kernels.hpp"
#include "../detail/lsq_fit.hpp"
#include "../detail/point_knn.hpp"
#include "../detail/sparse_solve.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

std::string df_lower(const std::string& rS) {
    std::string out = rS;
    for (char& c : out)
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return out;
}

std::vector<double> df_clamped_uniform_knots(std::size_t N, int P) {
    const std::size_t m = N + static_cast<std::size_t>(P) + 1;
    std::vector<double> knots(m, 0.0);
    for (std::size_t i = 0; i <= static_cast<std::size_t>(P); ++i)
        knots[i] = 0.0;
    const std::size_t n_int = N - static_cast<std::size_t>(P) - 1;
    for (std::size_t i = 1; i <= n_int; ++i)
        knots[static_cast<std::size_t>(P) + i] =
            static_cast<double>(i) / static_cast<double>(n_int + 1);
    for (std::size_t i = N; i < m; ++i)
        knots[i] = 1.0;
    return knots;
}

inline double df_wendland_c2(double R, double Radius) {
    if (R >= Radius)
        return 0.0;
    const double q = R / Radius;
    const double om = 1.0 - q;
    const double om2 = om * om;
    return om2 * om2 * (4.0 * q + 1.0);
}

inline double df_rbf_eval(RbfKernel Kernel, double R, double Radius) {
    if (Kernel == RbfKernel::Tps)
        return R;  // 3-D biharmonic RBF
    return df_wendland_c2(R, Radius);
}

}  // namespace

RbfKernel rbf_kernel_from_name(const std::string& rName) {
    const std::string low = df_lower(rName);
    if (low == "tps")
        return RbfKernel::Tps;
    if (low == "wendland_c2" || low == "wendland-c2" || low == "wendland")
        return RbfKernel::WendlandC2;
    throw std::invalid_argument("deform_rbf: unknown kernel '" + rName +
                                "' (expected 'tps' or 'wendland_c2')");
}

DeformResult deform_ffd(const Mesh& rMesh, const FfdOptions& rOptions) {
    const std::size_t npts = rMesh.NumPoints();
    if (npts == 0)
        throw std::invalid_argument("deform_ffd: mesh has no points");

    std::array<std::size_t, 3> counts{};
    std::array<int, 3> degs{};
    for (int d = 0; d < 3; ++d) {
        if (rOptions.mGridDims[static_cast<std::size_t>(d)] < 2)
            throw std::invalid_argument("deform_ffd: grid_dims must be >= 2 in each direction");
        counts[static_cast<std::size_t>(d)] =
            static_cast<std::size_t>(rOptions.mGridDims[static_cast<std::size_t>(d)]);
        const std::int64_t req = rOptions.mDegrees[static_cast<std::size_t>(d)];
        const int p = req < 0 ? static_cast<int>(counts[static_cast<std::size_t>(d)] - 1)
                              : static_cast<int>(req);
        if (p < 1 || static_cast<std::size_t>(p) >= counts[static_cast<std::size_t>(d)])
            throw std::invalid_argument("deform_ffd: degree must satisfy 1 <= p <= grid_dims - 1");
        degs[static_cast<std::size_t>(d)] = p;
    }

    const std::size_t n_ctrl = counts[0] * counts[1] * counts[2];
    if (rOptions.mDisplacements.size() != n_ctrl * 3)
        throw std::invalid_argument("deform_ffd: displacements length must be 3 * nx * ny * nz");

    const std::vector<Vec3> xyz = detail::deform_read_xyz(rMesh);
    const std::vector<std::uint8_t> mask =
        detail::deform_region_mask(rMesh, rOptions.mRegion, "deform_ffd");

    Vec3 lo = rOptions.mBoxMin;
    Vec3 hi = rOptions.mBoxMax;
    if (!rOptions.mHasBounds) {
        const auto bb = detail::BoundingBoxUtils::FromPoints(xyz);
        lo = bb.mMin;
        hi = bb.mMax;
    }
    Vec3 inv_span{};
    for (int d = 0; d < 3; ++d) {
        const double span = hi[static_cast<std::size_t>(d)] - lo[static_cast<std::size_t>(d)];
        inv_span[static_cast<std::size_t>(d)] = span > 1e-15 ? (1.0 / span) : 0.0;
    }

    const std::vector<double> kx = df_clamped_uniform_knots(counts[0], degs[0]);
    const std::vector<double> ky = df_clamped_uniform_knots(counts[1], degs[1]);
    const std::vector<double> kz = df_clamped_uniform_knots(counts[2], degs[2]);

    detail::IgaEvalNet net;
    net.mDim = 3;
    net.mDegrees = degs;
    net.mKnots = {&kx, &ky, &kz};
    net.mCounts = counts;
    net.mValues = rOptions.mDisplacements.data();
    net.mColumns = 3;
    net.mWeights = nullptr;

    std::vector<Vec3> out_xyz = xyz;
    parallel_for(npts, [&](std::size_t i) {
        if (!mask[i])
            return;
        double u[3];
        std::size_t span[3];
        for (int d = 0; d < 3; ++d) {
            const double t =
                (xyz[i][static_cast<std::size_t>(d)] - lo[static_cast<std::size_t>(d)]) *
                inv_span[static_cast<std::size_t>(d)];
            u[d] = std::clamp(t, 0.0, 1.0);
            span[d] = detail::nurbs_find_span(degs[static_cast<std::size_t>(d)],
                                              *net.mKnots[static_cast<std::size_t>(d)],
                                              counts[static_cast<std::size_t>(d)], u[d]);
        }
        double disp[3] = {0.0, 0.0, 0.0};
        detail::iga_eval_point(net, span, u, 0, disp, nullptr);
        out_xyz[i] = {xyz[i][0] + disp[0], xyz[i][1] + disp[1], xyz[i][2] + disp[2]};
    });

    return detail::deform_finalize<DeformResult>(rMesh, xyz, out_xyz);
}

DeformResult deform_rbf(const Mesh& rMesh, const RbfOptions& rOptions) {
    const std::size_t npts = rMesh.NumPoints();
    if (npts == 0)
        throw std::invalid_argument("deform_rbf: mesh has no points");
    if (rOptions.mControlPoints.empty() || rOptions.mControlPoints.size() % 3 != 0)
        throw std::invalid_argument("deform_rbf: control_points must be non-empty flat 3*M");
    if (rOptions.mDisplacements.size() != rOptions.mControlPoints.size())
        throw std::invalid_argument("deform_rbf: displacements must match control_points length");
    if (!(rOptions.mRegularization >= 0.0) || !std::isfinite(rOptions.mRegularization))
        throw std::invalid_argument("deform_rbf: regularization must be >= 0 and finite");

    const std::size_t m = rOptions.mControlPoints.size() / 3;
    std::vector<Vec3> ctrl(m);
    for (std::size_t i = 0; i < m; ++i) {
        ctrl[i] = {rOptions.mControlPoints[i * 3 + 0], rOptions.mControlPoints[i * 3 + 1],
                   rOptions.mControlPoints[i * 3 + 2]};
    }

    const std::vector<Vec3> xyz = detail::deform_read_xyz(rMesh);
    const std::vector<std::uint8_t> mask =
        detail::deform_region_mask(rMesh, rOptions.mRegion, "deform_rbf");

    double radius = rOptions.mRadius;
    if (rOptions.mKernel == RbfKernel::WendlandC2 && radius <= 0.0) {
        const auto bb = detail::BoundingBoxUtils::FromPoints(xyz);
        radius = 0.5 * detail::BoundingBoxUtils::Diagonal(bb);
        if (!(radius > 0.0))
            radius = 1.0;
    }

    // Solve for RBF weights gamma (m x 3) and optional linear polynomial coeffs poly (4 x 3).
    std::array<std::vector<double>, 3> gamma;
    std::array<std::array<double, 4>, 3> poly = {{{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}};
    for (int d = 0; d < 3; ++d)
        gamma[static_cast<std::size_t>(d)].assign(m, 0.0);

    const bool use_sparse = (rOptions.mKernel == RbfKernel::WendlandC2 && m > 512);
    const bool use_poly = rOptions.mPolynomial && m >= 4;

    if (!use_sparse) {
        const std::size_t k = use_poly ? (m + 4) : m;
        std::vector<double> mat(k * k, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            mat[i * k + i] = df_rbf_eval(rOptions.mKernel, 0.0, radius) + rOptions.mRegularization;
            for (std::size_t j = i + 1; j < m; ++j) {
                const double r = detail::vec3_norm(detail::vec3_sub(ctrl[i], ctrl[j]));
                const double val = df_rbf_eval(rOptions.mKernel, r, radius);
                mat[i * k + j] = val;
                mat[j * k + i] = val;
            }
            if (use_poly) {
                mat[i * k + m + 0] = 1.0;
                mat[i * k + m + 1] = ctrl[i][0];
                mat[i * k + m + 2] = ctrl[i][1];
                mat[i * k + m + 3] = ctrl[i][2];
                mat[(m + 0) * k + i] = 1.0;
                mat[(m + 1) * k + i] = ctrl[i][0];
                mat[(m + 2) * k + i] = ctrl[i][1];
                mat[(m + 3) * k + i] = ctrl[i][2];
            }
        }
        for (int d = 0; d < 3; ++d) {
            std::vector<double> a = mat;
            std::vector<double> b(k, 0.0);
            for (std::size_t i = 0; i < m; ++i)
                b[i] = rOptions.mDisplacements[i * 3 + static_cast<std::size_t>(d)];
            if (!detail::lsq_solve(a, b, k))
                throw std::invalid_argument(
                    "deform_rbf: singular RBF system (coincident or coplanar control points; try "
                    "adding regularization or disabling polynomial reproduction)");
            for (std::size_t i = 0; i < m; ++i)
                gamma[static_cast<std::size_t>(d)][i] = b[i];
            if (use_poly) {
                for (std::size_t p = 0; p < 4; ++p)
                    poly[static_cast<std::size_t>(d)][p] = b[m + p];
            }
        }
    } else {
        // Large Wendland C2: subtract least-squares linear trend if requested, then solve SPD Phi.
        std::array<std::vector<double>, 3> rhs;
        for (int d = 0; d < 3; ++d) {
            rhs[static_cast<std::size_t>(d)].resize(m);
            for (std::size_t i = 0; i < m; ++i)
                rhs[static_cast<std::size_t>(d)][i] =
                    rOptions.mDisplacements[i * 3 + static_cast<std::size_t>(d)];
        }
        if (use_poly) {
            std::vector<double> ata(16, 0.0);
            for (std::size_t i = 0; i < m; ++i) {
                const double row[4] = {1.0, ctrl[i][0], ctrl[i][1], ctrl[i][2]};
                for (std::size_t a = 0; a < 4; ++a)
                    for (std::size_t b = 0; b < 4; ++b)
                        ata[a * 4 + b] += row[a] * row[b];
            }
            for (int d = 0; d < 3; ++d) {
                std::vector<double> a = ata;
                std::vector<double> b(4, 0.0);
                for (std::size_t i = 0; i < m; ++i) {
                    const double row[4] = {1.0, ctrl[i][0], ctrl[i][1], ctrl[i][2]};
                    const double val = rhs[static_cast<std::size_t>(d)][i];
                    for (std::size_t k = 0; k < 4; ++k)
                        b[k] += row[k] * val;
                }
                if (detail::lsq_solve(a, b, 4)) {
                    for (std::size_t k = 0; k < 4; ++k)
                        poly[static_cast<std::size_t>(d)][k] = b[k];
                    for (std::size_t i = 0; i < m; ++i) {
                        rhs[static_cast<std::size_t>(d)][i] -=
                            b[0] + b[1] * ctrl[i][0] + b[2] * ctrl[i][1] + b[3] * ctrl[i][2];
                    }
                }
            }
        }
        const detail::PointKnn knn(ctrl, std::max(radius, 1e-12));
        std::vector<detail::SparseTriplet> triplets;
        triplets.reserve(m * 16);
        std::vector<std::pair<double, std::int64_t>> nbrs;
        for (std::size_t i = 0; i < m; ++i) {
            knn.WithinRadius(ctrl[i], radius, nbrs);
            for (const auto& [d2, j] : nbrs) {
                const double val =
                    df_wendland_c2(std::sqrt(d2), radius) +
                    (static_cast<std::size_t>(j) == i ? rOptions.mRegularization : 0.0);
                if (val != 0.0)
                    triplets.push_back({i, static_cast<std::size_t>(j), val});
            }
        }
        const detail::SparseCsr phi = detail::csr_from_triplets(m, m, std::move(triplets));
        detail::CsrIc0 precond;
        precond.Build(phi);
        detail::CsrPcgWorkspace ws;
        const double* rhs_ptrs[3] = {rhs[0].data(), rhs[1].data(), rhs[2].data()};
        double* x_ptrs[3] = {gamma[0].data(), gamma[1].data(), gamma[2].data()};
        detail::csr_ic0_pcg_block(phi, precond, 3, rhs_ptrs, x_ptrs, ws, 1e-12, m + 200);
    }

    // Evaluate displacements in parallel_for.
    std::vector<Vec3> out_xyz = xyz;
    if (rOptions.mKernel == RbfKernel::WendlandC2) {
        const detail::PointKnn knn(ctrl, std::max(radius, 1e-12));
        parallel_for(npts, [&](std::size_t i) {
            if (!mask[i])
                return;
            std::vector<std::pair<double, std::int64_t>> nbrs;
            knn.WithinRadius(xyz[i], radius, nbrs);
            Vec3 disp{0.0, 0.0, 0.0};
            for (const auto& [d2, j] : nbrs) {
                const double w = df_wendland_c2(std::sqrt(d2), radius);
                const auto ju = static_cast<std::size_t>(j);
                disp[0] += w * gamma[0][ju];
                disp[1] += w * gamma[1][ju];
                disp[2] += w * gamma[2][ju];
            }
            if (use_poly) {
                for (int d = 0; d < 3; ++d) {
                    const auto& p = poly[static_cast<std::size_t>(d)];
                    disp[static_cast<std::size_t>(d)] +=
                        p[0] + p[1] * xyz[i][0] + p[2] * xyz[i][1] + p[3] * xyz[i][2];
                }
            }
            out_xyz[i] = {xyz[i][0] + disp[0], xyz[i][1] + disp[1], xyz[i][2] + disp[2]};
        });
    } else {
        parallel_for(npts, [&](std::size_t i) {
            if (!mask[i])
                return;
            Vec3 disp{0.0, 0.0, 0.0};
            for (std::size_t j = 0; j < m; ++j) {
                const double r = detail::vec3_norm(detail::vec3_sub(xyz[i], ctrl[j]));
                disp[0] += r * gamma[0][j];
                disp[1] += r * gamma[1][j];
                disp[2] += r * gamma[2][j];
            }
            if (use_poly) {
                for (int d = 0; d < 3; ++d) {
                    const auto& p = poly[static_cast<std::size_t>(d)];
                    disp[static_cast<std::size_t>(d)] +=
                        p[0] + p[1] * xyz[i][0] + p[2] * xyz[i][1] + p[3] * xyz[i][2];
                }
            }
            out_xyz[i] = {xyz[i][0] + disp[0], xyz[i][1] + disp[1], xyz[i][2] + disp[2]};
        });
    }

    return detail::deform_finalize<DeformResult>(rMesh, xyz, out_xyz);
}

}  // namespace meshioplusplus
