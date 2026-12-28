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
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/sym3_eigen.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/metric.hpp"

// Project includes (private, not installed)
#include "../detail/lumped_measures.hpp"
#include "../detail/patch_recovery.hpp"
#include "../detail/point_field_check.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kEmPrefix = "meshio++: error_metric: ";
/// The private name the unnormalised metric goes to `prepare_metric` under.
constexpr const char* kEmWorkName = "__error_metric_work__";

}  // namespace

ErrorMetricResult error_metric(const Mesh& rMesh, const ErrorMetricOptions& rOptions) {
    const std::string prefix(kEmPrefix);
    detail::require_point_field(rMesh, rOptions.mArrayName, DataLocation::Point, kEmPrefix);
    const NDArray& field = rMesh.PointData(rOptions.mArrayName);
    const std::size_t n = rMesh.NumPoints();
    if (data_num_components(field) != 1 || field.Size() != n)
        throw std::invalid_argument(prefix + "'" + rOptions.mArrayName +
                                    "' must have one component; write one metric per component "
                                    "and intersect them with prepare_metric");
    if (!(rOptions.mTargetVertices > 0.0) || !std::isfinite(rOptions.mTargetVertices))
        throw std::invalid_argument(prefix + "target_vertices must be positive");
    if (rOptions.mOutput.empty())
        throw std::invalid_argument(prefix + "the output name is empty");
    if (!rOptions.mOverwrite && rMesh.HasPointData(rOptions.mOutput))
        throw std::invalid_argument(prefix + "'" + rOptions.mOutput +
                                    "' already exists in point_data (pass overwrite=true to "
                                    "replace it)");
    if (!(rOptions.mHmin >= 0.0) || !(rOptions.mHmax >= 0.0) ||
        (rOptions.mHmin > 0.0 && rOptions.mHmax > 0.0 && rOptions.mHmin > rOptions.mHmax))
        throw std::invalid_argument(prefix + "need 0 <= hmin <= hmax");
    const int dim = detail::mesh_cell_dimension(rMesh);
    if (dim < 2)
        throw std::invalid_argument(prefix + "the mesh has no 2-D or 3-D cells");

    const std::size_t pdim = rMesh.PointDim();
    const NDArray& points = rMesh.Points();
    double lo[3] = {0.0, 0.0, 0.0}, hi[3] = {0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Vec3 p = detail::read_point(points, pdim, static_cast<std::int64_t>(i));
        for (std::size_t k = 0; k < 3; ++k) {
            lo[k] = i == 0 ? p[k] : std::min(lo[k], p[k]);
            hi[k] = i == 0 ? p[k] : std::max(hi[k], p[k]);
        }
    }
    const double diagonal = detail::vec3_norm({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    const bool planar = dim == 2 && !(hi[2] - lo[2] > 0.0);
    const double hmax = rOptions.mHmax > 0.0 ? rOptions.mHmax : diagonal;

    ErrorMetricResult result;
    const detail::PatchRecovery rec = detail::recover_patches(rMesh, field, true);

    // |H| per point. A direction without curvature keeps a floor relative to
    // the greatest curvature of the field, so det|H| orders the points instead
    // of vanishing on the many where one direction is flat.
    std::vector<double> values(n * 3, 0.0);
    std::vector<double> vectors(n * 9, 0.0);
    double top = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double* hess = rec.mHessian.data() + i * 9;
        const double sym[6] = {hess[0], hess[4], hess[8], hess[1], hess[5], hess[2]};
        if (!std::all_of(sym, sym + 6, [](double v) { return std::isfinite(v); })) {
            ++result.mNumUnrecovered;
            continue;
        }
        detail::sym3_eigen(sym, values.data() + i * 3, vectors.data() + i * 9);
        for (std::size_t k = 0; k < 3; ++k) {
            values[i * 3 + k] = std::abs(values[i * 3 + k]);
            top = std::max(top, values[i * 3 + k]);
        }
    }
    // The fit's rounding is a curvature too: under 1e-9 of the field over the
    // mesh's size there is nothing to see.
    double largest = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        largest = std::max(largest, std::abs(detail::read_double(field, i)));
    if (!(top * diagonal * diagonal > 1e-9 * largest))
        throw std::invalid_argument(prefix + "the Hessian of '" + rOptions.mArrayName +
                                    "' is zero everywhere: a linear field asks for no metric");
    const double floor = 1e-6 * top;
    const std::size_t width = planar ? 3 : 6;
    NDArray work(DType::Float64, {n, width});
    double* pw = work.As<double>();
    for (std::size_t i = 0; i < n; ++i) {
        double m[9] = {floor, 0.0, 0.0, 0.0, floor, 0.0, 0.0, 0.0, floor};
        for (std::size_t k = 0; k < 3; ++k) {
            const double extra = std::max(0.0, values[i * 3 + k] - floor);
            const double* vecs = vectors.data() + i * 9;
            for (std::size_t a = 0; a < 3; ++a)
                for (std::size_t b = 0; b < 3; ++b)
                    m[a * 3 + b] += extra * vecs[a * 3 + k] * vecs[b * 3 + k];
        }
        double* out = pw + i * width;
        out[0] = m[0];
        out[1] = m[1];
        out[2] = m[4];
        if (!planar) {
            out[3] = m[2];
            out[4] = m[5];
            out[5] = m[8];
        }
    }

    // `prepare_metric` works on the geometry alone, so it gets no other data.
    Mesh bare = detail::clone_geometry(rMesh);
    bare.AddPointData(kEmWorkName, std::move(work));
    PrepareMetricOptions prepare;
    prepare.mArrays = {kEmWorkName};
    prepare.mOutput = kEmWorkName;
    prepare.mTargetVertices = rOptions.mTargetVertices;
    prepare.mNorm = rOptions.mNorm;
    prepare.mHmin = rOptions.mHmin;
    prepare.mHmax = hmax;
    prepare.mGradation = rOptions.mGradation;
    const PrepareMetricResult prepared = prepare_metric(bare, prepare);
    result.mComplexity = prepared.mComplexityAfter;
    result.mNumGraded = prepared.mNumGraded;

    NDArray metric = detail::data_owned_copy(prepared.mMesh.PointData(kEmWorkName));
    const double* pm = metric.As<double>();
    for (std::size_t i = 0; i < n; ++i) {
        const double* m = pm + i * width;
        double ratio = 1.0;
        if (planar) {
            const double mean = 0.5 * (m[0] + m[2]);
            const double r = std::hypot(0.5 * (m[0] - m[2]), m[1]);
            ratio = (mean + r) / (mean - r);
        } else {
            const double sym[6] = {m[0], m[2], m[5], m[1], m[4], m[3]};
            double w[3];
            detail::sym3_principal(sym, w);
            // A surface's normal direction has no size of its own.
            std::sort(w, w + 3);
            ratio = w[2] / (dim == 2 ? w[1] : w[0]);
        }
        if (std::isfinite(ratio))
            result.mMaxAnisotropy = std::max(result.mMaxAnisotropy, std::sqrt(ratio));
    }
    result.mMesh = detail::clone_mesh(rMesh);
    result.mMesh.AddPointData(rOptions.mOutput, std::move(metric));
    return result;
}

}  // namespace meshioplusplus
