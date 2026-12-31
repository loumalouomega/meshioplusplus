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
 * @file detail/integration_points.hpp
 * @brief Unified integration-point (Gauss-point and element-nodal) metadata
 *        convention in `field_data` (roadmap 8.3).
 *
 * A per-integration-point cell array is stored as a 2-D `cell_data` array of
 * shape `(num_cells, points * width)` in point-major order (all `width`
 * components of integration point `0`, then point `1`, ...). Its layout is
 * recorded in:
 *
 *   `field_data["meshio:ip:<name>"] = Int64[3] { points, width, rule_id }`
 *
 * where `rule_id` identifies the point locations in `[0, 1]` reference
 * coordinates:
 *   - `-1`: unknown / format-defined order (uniform averaging for `ip_to_cells`,
 *           mean extrapolation for `ip_to_points`).
 *   - `0`: element-nodal data (one sample per cell node in connectivity order).
 *   - `>= 1`: exactness order passed to `detail::quadrature_rule(type, rule_id)`.
 *
 * Custom reference coordinates and weights may also be attached per cell type:
 *   `field_data["meshio:ip_coords:<name>:<cell_type>"] = Float64[points, dim]`
 *   `field_data["meshio:ip_weights:<name>:<cell_type>"] = Float64[points]`
 *
 * For backward compatibility, `get_ip_layout` also recognises the legacy
 * format-specific keys `abaqus:layout:<name>`, `lsdyna_d3plot:layout:<name>`,
 * `gid:gauss_points:<name>`, and `gmsh:element_node_components:<name>`.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "quadrature.hpp"
#include "reference_element.hpp"

namespace meshioplusplus::detail {

inline constexpr const char* kIpLayoutPrefix = "meshio:ip:";
inline constexpr const char* kIpCoordsPrefix = "meshio:ip_coords:";
inline constexpr const char* kIpWeightsPrefix = "meshio:ip_weights:";

/// Parsed integration-point layout for a cell_data array.
struct IpLayout {
    std::int64_t mPoints = 0;
    std::int64_t mWidth = 0;
    std::int64_t mRuleId = -1;
    bool mValid = false;
};

/// Build the `meshio:ip:<name>` field_data key.
inline std::string ip_layout_key(const std::string& rName) {
    return std::string(kIpLayoutPrefix) + rName;
}

/// Build the `meshio:ip_coords:<name>:<cell_type>` field_data key.
inline std::string ip_coords_key(const std::string& rName, const std::string& rCellType) {
    return std::string(kIpCoordsPrefix) + rName + ":" + rCellType;
}

/// Build the `meshio:ip_weights:<name>:<cell_type>` field_data key.
inline std::string ip_weights_key(const std::string& rName, const std::string& rCellType) {
    return std::string(kIpWeightsPrefix) + rName + ":" + rCellType;
}

/// Attach or overwrite `field_data["meshio:ip:<name>"] = [points, width, rule_id]`.
inline void set_ip_layout(Mesh& rMesh, const std::string& rName, std::int64_t Points,
                          std::int64_t Width, std::int64_t RuleId = -1) {
    NDArray arr(DType::Int64, {3});
    auto* p = arr.As<std::int64_t>();
    p[0] = Points;
    p[1] = Width;
    p[2] = RuleId;
    rMesh.AddFieldData(ip_layout_key(rName), std::move(arr));
}

/// Infer the smallest `quadrature_rule` exactness order (1..6) whose point count
/// equals `NumPoints` for `Type`, or `-1` if none matches.
inline std::int64_t infer_ip_rule_id(CellType Type, std::int64_t NumPoints) {
    if (NumPoints < 1)
        return -1;
    for (int order = 1; order <= 6; ++order) {
        const QuadratureRule rule = quadrature_rule(Type, order);
        if (static_cast<std::int64_t>(rule.mPoints.size()) == NumPoints)
            return static_cast<std::int64_t>(order);
    }
    return -1;
}

/// Read integration-point layout for `cell_data[rName]`, checking `meshio:ip:`
/// first and falling back to legacy per-format layout keys.
inline IpLayout get_ip_layout(const Mesh& rMesh, const std::string& rName) {
    IpLayout out;
    const std::string unified = ip_layout_key(rName);
    if (rMesh.HasFieldData(unified)) {
        const NDArray& a = rMesh.FieldData(unified);
        if (a.Size() >= 2) {
            out.mPoints = read_int(a, 0);
            out.mWidth = read_int(a, 1);
            out.mRuleId = a.Size() >= 3 ? read_int(a, 2) : -1;
            out.mValid = (out.mPoints >= 1 && out.mWidth >= 1);
            return out;
        }
    }

    // Legacy 2-element `[points, width]` keys.
    for (const char* p_prefix : {"abaqus:layout:", "lsdyna_d3plot:layout:"}) {
        const std::string key = std::string(p_prefix) + rName;
        if (rMesh.HasFieldData(key)) {
            const NDArray& a = rMesh.FieldData(key);
            if (a.Size() >= 2) {
                out.mPoints = read_int(a, 0);
                out.mWidth = read_int(a, 1);
                out.mRuleId = -1;
                out.mValid = (out.mPoints >= 1 && out.mWidth >= 1);
                return out;
            }
        }
    }

    // Helper: inspect first non-empty block column count for single-number legacy keys.
    auto first_cols = [&]() -> std::size_t {
        if (!rMesh.HasCellData(rName))
            return 0;
        const std::size_t nb = rMesh.CellDataNumBlocks(rName);
        for (std::size_t b = 0; b < nb; ++b) {
            const NDArray& arr = rMesh.CellData(rName, b);
            if (rows(arr) > 0)
                return cols(arr);
        }
        return 0;
    };

    const std::string gid_key = "gid:gauss_points:" + rName;
    if (rMesh.HasFieldData(gid_key)) {
        const NDArray& a = rMesh.FieldData(gid_key);
        if (a.Size() >= 1) {
            const std::int64_t g = static_cast<std::int64_t>(read_double(a, 0));
            const std::size_t c = first_cols();
            if (g >= 1 && c > 0 && c % static_cast<std::size_t>(g) == 0) {
                out.mPoints = g;
                out.mWidth = static_cast<std::int64_t>(c / static_cast<std::size_t>(g));
                out.mRuleId = -1;
                out.mValid = true;
                return out;
            }
        }
    }

    const std::string gmsh_key = "gmsh:element_node_components:" + rName;
    if (rMesh.HasFieldData(gmsh_key)) {
        const NDArray& a = rMesh.FieldData(gmsh_key);
        if (a.Size() >= 1) {
            const std::int64_t w = read_int(a, 0);
            const std::size_t c = first_cols();
            if (w >= 1 && c > 0 && c % static_cast<std::size_t>(w) == 0) {
                out.mPoints = static_cast<std::int64_t>(c / static_cast<std::size_t>(w));
                out.mWidth = w;
                out.mRuleId = 0;
                out.mValid = true;
                return out;
            }
        }
    }

    return out;
}

/**
 * @brief The corner nodes of @p Type's reference element in meshio++'s `[0, 1]`
 *        frame, in meshio++ (VTK) node order, and the element's dimension.
 *
 * Higher-order types report their corners only (the first nodes of their
 * connectivity). Returns false for a type with no reference element here
 * (polygons, polyhedra, vertices).
 */
inline bool reference_corner_coords(CellType Type, std::vector<std::array<double, 3>>& rOut,
                                    int& rDim) {
    rOut.clear();
    rDim = 0;
    const int nn = cell_type_num_nodes(Type);
    const std::size_t nodes = nn > 0 ? static_cast<std::size_t>(nn) : 0;
    ReferenceElementInfo info;
    if (nodes == 0 || !reference_element_info(Type, nodes, info))
        return false;
    rDim = info.mDim;
    if (info.mIsPyramid) {
        rOut = {
            {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        return true;
    }
    for (const auto& ijk : lagrange::vtk_lattice(info.mShape, 1))
        rOut.push_back({static_cast<double>(ijk[0]), static_cast<double>(ijk[1]),
                        static_cast<double>(ijk[2])});
    return !rOut.empty();
}

/// An affine map `y = A x + b` between two reference frames of one cell type.
struct ReferenceAffine {
    int mDim = 0;
    std::array<std::array<double, 3>, 3> mA{};  ///< Row-major, `mDim x mDim` used.
    std::array<double, 3> mB{};
    double mDetAbs = 0.0;  ///< |det A|: the ratio of the two frames' measures.

    std::array<double, 3> Apply(const std::array<double, 3>& rX) const {
        std::array<double, 3> y{0.0, 0.0, 0.0};
        for (int r = 0; r < mDim; ++r) {
            double s = mB[static_cast<std::size_t>(r)];
            for (int c = 0; c < mDim; ++c)
                s += mA[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] *
                     rX[static_cast<std::size_t>(c)];
            y[static_cast<std::size_t>(r)] = s;
        }
        return y;
    }
};

/**
 * @brief Fit the affine map taking the reference nodes @p rFrom to @p rTo
 *        (same count, same node correspondence) by least squares, and check it.
 *
 * Two reference frames of one simplex, tensor cell or prism differ by an affine
 * map (a MED, Abaqus or Code_Aster `[-1, 1]` cube against meshio++'s `[0, 1]`
 * one, a permuted tetrahedron, a flipped axis), so the fit is exact there; a
 * residual above @p Tol (relative to the frames' size) means the two node sets
 * are not affine images of each other and the function returns false.
 */
inline bool fit_reference_affine(const std::vector<std::array<double, 3>>& rFrom,
                                 const std::vector<std::array<double, 3>>& rTo, int Dim,
                                 ReferenceAffine& rOut, double Tol = 1e-9) {
    rOut = ReferenceAffine{};
    if (Dim < 1 || Dim > 3 || rFrom.size() != rTo.size() ||
        rFrom.size() < static_cast<std::size_t>(Dim) + 1)
        return false;
    const std::size_t n = static_cast<std::size_t>(Dim) + 1;
    // Normal equations (X^T X) c = X^T y with rows [x_0 .. x_{d-1}, 1].
    std::vector<double> m(n * n, 0.0);
    std::vector<std::array<double, 4>> rhs(static_cast<std::size_t>(Dim), {0.0, 0.0, 0.0, 0.0});
    double scale = 0.0;
    for (std::size_t k = 0; k < rFrom.size(); ++k) {
        std::array<double, 4> row{0.0, 0.0, 0.0, 0.0};
        for (int c = 0; c < Dim; ++c) {
            row[static_cast<std::size_t>(c)] = rFrom[k][static_cast<std::size_t>(c)];
            scale = std::max(scale, std::fabs(rFrom[k][static_cast<std::size_t>(c)]));
            scale = std::max(scale, std::fabs(rTo[k][static_cast<std::size_t>(c)]));
        }
        row[static_cast<std::size_t>(Dim)] = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j)
                m[i * n + j] += row[i] * row[j];
            for (int r = 0; r < Dim; ++r)
                rhs[static_cast<std::size_t>(r)][i] += row[i] * rTo[k][static_cast<std::size_t>(r)];
        }
    }
    const std::vector<double> inv = lagrange::invert_small_matrix(m, n);
    for (double v : inv)
        if (!std::isfinite(v))
            return false;
    rOut.mDim = Dim;
    for (int r = 0; r < Dim; ++r) {
        std::array<double, 4> coef{0.0, 0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                coef[i] += inv[i * n + j] * rhs[static_cast<std::size_t>(r)][j];
        for (int c = 0; c < Dim; ++c)
            rOut.mA[static_cast<std::size_t>(r)][static_cast<std::size_t>(c)] =
                coef[static_cast<std::size_t>(c)];
        rOut.mB[static_cast<std::size_t>(r)] = coef[static_cast<std::size_t>(Dim)];
    }
    const auto& a = rOut.mA;
    double det = 0.0;
    if (Dim == 1)
        det = a[0][0];
    else if (Dim == 2)
        det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
    else
        det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) -
              a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
              a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    rOut.mDetAbs = std::fabs(det);
    if (!(rOut.mDetAbs > 0.0) || !std::isfinite(rOut.mDetAbs))
        return false;
    const double tol = Tol * (1.0 + scale);
    for (std::size_t k = 0; k < rFrom.size(); ++k) {
        const auto y = rOut.Apply(rFrom[k]);
        for (int r = 0; r < Dim; ++r)
            if (std::fabs(y[static_cast<std::size_t>(r)] - rTo[k][static_cast<std::size_t>(r)]) >
                tol)
                return false;
    }
    return true;
}

/// Attach `meshio:ip_coords:<name>:<type>` and `meshio:ip_weights:<name>:<type>`.
inline void set_ip_rule(Mesh& rMesh, const std::string& rName, const std::string& rCellType,
                        const std::vector<std::array<double, 3>>& rPoints,
                        const std::vector<double>& rWeights, int Dim) {
    const std::size_t npts = rPoints.size();
    const std::size_t d = static_cast<std::size_t>(Dim);
    NDArray coords(DType::Float64, {npts, d});
    double* pc = coords.As<double>();
    for (std::size_t i = 0; i < npts; ++i)
        for (std::size_t c = 0; c < d; ++c)
            pc[i * d + c] = rPoints[i][c];  // NOSONAR(cpp:S3519)
    rMesh.AddFieldData(ip_coords_key(rName, rCellType), std::move(coords));
    NDArray weights(DType::Float64, {npts});
    double* pw = weights.As<double>();
    for (std::size_t i = 0; i < npts && i < rWeights.size(); ++i)
        pw[i] = rWeights[i];  // NOSONAR(cpp:S3519)
    rMesh.AddFieldData(ip_weights_key(rName, rCellType), std::move(weights));
}

/// Resolve the quadrature rule (`mPoints` in `[0, 1]` reference coordinates and
/// `mWeights`) for `(rName, Type)` given `rLayout`. Returns true when a rule is
/// found: the type's custom coordinates first, then the layout's exactness
/// order with exactly `rLayout.mPoints` points, then with fewer, then an order
/// inferred from the count. A rule with fewer points than the layout is for a
/// block of a mixed-type field whose rows are NaN-padded to the field's largest
/// count (`points_to_ip`'s layout, a MED field over hexahedra and tetrahedra):
/// the caller reads the first `rRule.mPoints.size()` points of such a block.
inline bool resolve_ip_quadrature(const Mesh& rMesh, const std::string& rName, CellType Type,
                                  const IpLayout& rLayout, QuadratureRule& rRule) {
    rRule = QuadratureRule{};
    if (!rLayout.mValid || rLayout.mPoints < 1)
        return false;

    const std::string ct_name = cell_type_name(Type);
    const std::string ckey = ip_coords_key(rName, ct_name);
    auto custom = [&](bool Exact) {
        if (!rMesh.HasFieldData(ckey))
            return false;
        const NDArray& coords = rMesh.FieldData(ckey);
        const std::size_t npts = rows(coords);
        const std::size_t dim = cols(coords);
        const auto n = static_cast<std::int64_t>(npts);
        if (npts == 0 || dim < 1 || dim > 3 ||
            (Exact ? n != rLayout.mPoints : n >= rLayout.mPoints))
            return false;
        rRule.mPoints.assign(npts, {0.0, 0.0, 0.0});
        for (std::size_t i = 0; i < npts; ++i) {
            for (std::size_t d = 0; d < dim; ++d)
                rRule.mPoints[i][d] = read_double(coords, i * dim + d);
        }
        const std::string wkey = ip_weights_key(rName, ct_name);
        if (rMesh.HasFieldData(wkey) && rMesh.FieldData(wkey).Size() == npts) {
            const NDArray& w = rMesh.FieldData(wkey);
            rRule.mWeights.resize(npts);
            for (std::size_t i = 0; i < npts; ++i)
                rRule.mWeights[i] = read_double(w, i);
        } else {
            rRule.mWeights.assign(npts, 1.0 / static_cast<double>(npts));
        }
        return true;
    };

    // A type's own coordinates are the file's word on where its points are,
    // whether its block fills the layout or is NaN-padded within it.
    if (custom(/*Exact=*/true) || custom(/*Exact=*/false))
        return true;

    if (rLayout.mRuleId >= 1) {
        QuadratureRule q = quadrature_rule(Type, static_cast<int>(rLayout.mRuleId));
        if (static_cast<std::int64_t>(q.mPoints.size()) == rLayout.mPoints) {
            rRule = std::move(q);
            return true;
        }
    }

    // A padded block of a mixed-type field: the layout's exactness order on
    // this type (a wedge's 6 points beside a pyramid's 12), before any order
    // inferred from the padded count.
    if (rLayout.mRuleId >= 1) {
        QuadratureRule q = quadrature_rule(Type, static_cast<int>(rLayout.mRuleId));
        if (!q.mPoints.empty() && static_cast<std::int64_t>(q.mPoints.size()) < rLayout.mPoints) {
            rRule = std::move(q);
            return true;
        }
        // Fallback: check if another exactness order matches `rLayout.mPoints`.
        const std::int64_t inferred = infer_ip_rule_id(Type, rLayout.mPoints);
        if (inferred >= 1) {
            rRule = quadrature_rule(Type, static_cast<int>(inferred));
            return true;
        }
    }
    return false;
}

}  // namespace meshioplusplus::detail
