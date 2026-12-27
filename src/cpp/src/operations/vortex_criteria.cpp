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
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/side_data.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/cell_centroids.hpp"
#include "../detail/field_recovery.hpp"
#include "../detail/lumped_measures.hpp"
#include "../detail/patch_recovery.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr const char* kVtxPrefix = "meshio++: vortex_criteria: ";
constexpr std::uint32_t kVtxAll = 63;

bool vtx_has(std::uint32_t Bits, VortexCriterion Criterion) {
    return (Bits & static_cast<std::uint32_t>(Criterion)) != 0;
}

/// One scalar criterion from a cell's gradient block and mean velocity.
double vtx_criterion(VortexCriterion Criterion, const double* pGrad, const double* pValue,
                     std::size_t NumComp) {
    double out[3] = {0.0, 0.0, 0.0};
    switch (Criterion) {
        case VortexCriterion::Q:
            detail::apply_gradient_operator(GradientOperator::QCriterion, pGrad, pValue, NumComp,
                                            out);
            return out[0];
        case VortexCriterion::Lambda2:
            detail::apply_gradient_operator(GradientOperator::Lambda2, pGrad, pValue, NumComp, out);
            return out[0];
        case VortexCriterion::Delta: {
            detail::apply_gradient_operator(GradientOperator::QCriterion, pGrad, pValue, NumComp,
                                            out);
            const double third = out[0] / 3.0;
            double det = 0.0;
            if (NumComp == 3)
                det = detail::det3({pGrad[0], pGrad[1], pGrad[2]}, {pGrad[3], pGrad[4], pGrad[5]},
                                   {pGrad[6], pGrad[7], pGrad[8]});
            return third * third * third + 0.25 * det * det;
        }
        case VortexCriterion::Enstrophy:
            detail::apply_gradient_operator(GradientOperator::Curl, pGrad, pValue, NumComp, out);
            return 0.5 * detail::vec3_norm_sq({out[0], out[1], out[2]});
        default: {
            detail::apply_gradient_operator(GradientOperator::Curl, pGrad, pValue, NumComp, out);
            const Vec3 curl{out[0], out[1], out[2]};
            const Vec3 u{pValue[0], pValue[1], NumComp == 3 ? pValue[2] : 0.0};
            const double scale = detail::vec3_norm(u) * detail::vec3_norm(curl);
            if (!(scale > 0.0))
                return 0.0;
            return std::clamp(detail::vec3_dot(u, curl) / scale, -1.0, 1.0);
        }
    }
}

/// The wall facets, `(global cell, local facet)`, sorted and distinct.
std::vector<std::pair<std::int64_t, std::int64_t>> vtx_wall_facets(
    const Mesh& rMesh, int Dim, const std::vector<std::string>& rRegions) {
    std::vector<std::pair<std::int64_t, std::int64_t>> facets;
    if (!rRegions.empty()) {
        for (const std::string& name : rRegions) {
            const std::size_t at = rMesh.FindRegion(name, RegionKind::Side);
            if (at == Mesh::npos)
                throw std::invalid_argument(std::string(kVtxPrefix) + "no side region named '" +
                                            name + "'" +
                                            (rMesh.HasRegion(name) ? " (walls are Side regions)"
                                                                   : ""));
            const auto& region = rMesh.Region(at);
            const std::int64_t* e = region.Entries();
            for (std::size_t i = 0; i < region.NumEntries(); ++i)
                facets.emplace_back(e[2 * i], e[2 * i + 1]);
        }
        std::sort(facets.begin(), facets.end());
        facets.erase(std::unique(facets.begin(), facets.end()), facets.end());
        return facets;
    }
    const detail::FacetIndex index(rMesh);
    std::vector<std::int64_t> nodes;
    CellType type = CellType::Custom;
    std::int64_t global = 0;
    // `FacetIndex` holds facets of up to four corners; a polyhedron's larger
    // faces are matched here, a face met twice being an interior one.
    std::map<std::vector<std::int64_t>, std::pair<std::int64_t, std::int64_t>> large;
    for (const auto cb : rMesh.CellRange()) {
        const bool volume = detail::block_dimension(cb) == Dim;
        for (std::size_t c = 0; c < cb.NumCells(); ++c, ++global) {
            if (!volume)
                continue;
            for (std::int64_t f = 0; detail::facet_nodes(rMesh, global, f, type, nodes); ++f) {
                if (type == CellType::Polygon) {
                    std::sort(nodes.begin(), nodes.end());
                    const auto [at, inserted] = large.try_emplace(nodes, global, f);
                    if (!inserted)
                        at->second.first = -1;
                    continue;
                }
                const int nc = detail::cell_corner_count(type);
                const detail::FacetHit* hit =
                    index.Find(nodes.data(), static_cast<std::size_t>(std::max(nc, 0)));
                if (hit != nullptr && hit->mCount == 1)
                    facets.emplace_back(global, f);
            }
        }
    }
    if (!large.empty()) {
        for (const auto& [key, facet] : large)
            if (facet.first >= 0)
                facets.push_back(facet);
        std::sort(facets.begin(), facets.end());
    }
    return facets;
}

}  // namespace

std::uint32_t vortex_criterion_from_name(const std::string& rName) {
    std::string n = rName;
    std::replace(n.begin(), n.end(), '-', '_');
    if (n == "q" || n == "q_criterion")
        return static_cast<std::uint32_t>(VortexCriterion::Q);
    if (n == "lambda2")
        return static_cast<std::uint32_t>(VortexCriterion::Lambda2);
    if (n == "delta")
        return static_cast<std::uint32_t>(VortexCriterion::Delta);
    if (n == "enstrophy")
        return static_cast<std::uint32_t>(VortexCriterion::Enstrophy);
    if (n == "helicity" || n == "normalized_helicity")
        return static_cast<std::uint32_t>(VortexCriterion::NormalizedHelicity);
    if (n == "wall_shear")
        return static_cast<std::uint32_t>(VortexCriterion::WallShear);
    if (n == "all")
        return kVtxAll;
    throw std::invalid_argument(std::string(kVtxPrefix) + "unknown criterion '" + rName +
                                "' (expected 'q', 'lambda2', 'delta', 'enstrophy', 'helicity', "
                                "'wall_shear' or 'all')");
}

VortexCriteriaResult vortex_criteria(const Mesh& rMesh, const VortexCriteriaOptions& rOptions) {
    const std::string prefix(kVtxPrefix);
    const std::uint32_t bits = rOptions.mCriteria;
    if (bits == 0 || (bits & ~kVtxAll) != 0)
        throw std::invalid_argument(prefix + "select at least one criterion");
    if (!(rOptions.mDynamicViscosity >= 0.0) || !std::isfinite(rOptions.mDynamicViscosity))
        throw std::invalid_argument(prefix + "the viscosity must not be negative");
    const bool at_points = rOptions.mLocation == DataLocation::Point;
    const bool wall = vtx_has(bits, VortexCriterion::WallShear);
    static const std::pair<VortexCriterion, const char*> kNames[5] = {
        {VortexCriterion::Q, kVortexQName},
        {VortexCriterion::Lambda2, kVortexLambda2Name},
        {VortexCriterion::Delta, kVortexDeltaName},
        {VortexCriterion::Enstrophy, kVortexEnstrophyName},
        {VortexCriterion::NormalizedHelicity, kVortexHelicityName}};

    GradientOptions gopt;
    gopt.mArrayName = rOptions.mVelocityField;
    gopt.mMethod = rOptions.mGradientMethod;
    gopt.mLocation = rOptions.mLocation;
    if (rMesh.HasPointData(gopt.mArrayName)) {
        const std::size_t nc = data_num_components(rMesh.PointData(gopt.mArrayName));
        if (nc != 2 && nc != 3)
            throw std::invalid_argument(prefix + "'" + gopt.mArrayName + "' has " +
                                        std::to_string(nc) +
                                        " components; a velocity has 2 or 3");
    }
    if (!rOptions.mOverwrite) {
        const auto check = [&](const char* pName, bool Point) {
            if (Point ? rMesh.HasPointData(pName) : rMesh.HasCellData(pName))
                throw std::invalid_argument(prefix + "'" + pName + "' already exists in " +
                                            (Point ? "point_data" : "cell_data") +
                                            " (pass overwrite=true to replace it)");
        };
        for (const auto& [criterion, name] : kNames)
            if (vtx_has(bits, criterion))
                check(name, at_points);
        for (const char* name : {kVortexWallShearName, kVortexTauName}) {
            if (wall)
                check(name, true);
            if (wall && rOptions.mWallFacets)
                check(name, false);
        }
    }

    // The one gradient: `[component][derivative]` rows per cell, block by block.
    // It also validates the field, so nothing below reads an unchecked one.
    detail::GradientArrayResult grad = detail::gradient_array(rMesh, gopt);
    const NDArray& field = rMesh.PointData(rOptions.mVelocityField);
    const std::size_t nc = data_num_components(field);
    const std::size_t n = rMesh.NumPoints();
    const detail::DoubleView velocity(field);

    VortexCriteriaResult result;
    result.mNumSkipped = grad.mNumSkipped;
    result.mNumFallback = grad.mNumFallback;
    result.mMesh = detail::clone_mesh(rMesh);

    if ((bits & kVortexVolumeCriteria) != 0) {
        DataAverageOptions mean;
        mean.names = {rOptions.mVelocityField};
        mean.overwrite = true;
        std::vector<NDArray> cell_velocity;
        if (vtx_has(bits, VortexCriterion::NormalizedHelicity))
            cell_velocity =
                detail::point_to_cell_array(rMesh, field, rOptions.mVelocityField, mean);
        for (const auto& [criterion, name] : kNames) {
            if (!vtx_has(bits, criterion))
                continue;
            const VortexCriterion which = criterion;
            std::vector<NDArray> blocks;
            blocks.reserve(grad.mBlocks.size());
            for (std::size_t b = 0; b < grad.mBlocks.size(); ++b) {
                const std::size_t ncells = rMesh.Cells(b).NumCells();
                NDArray out(DType::Float64, {ncells});
                double* po = out.As<double>();
                const double* pg = grad.mBlocks[b].As<double>();
                const double* pu =
                    cell_velocity.empty() ? nullptr : cell_velocity[b].As<double>();
                parallel_for_bw(ncells, [&](std::size_t c) {
                    const double* g = pg + c * nc * 3;
                    static constexpr double kZero[3] = {0.0, 0.0, 0.0};
                    po[c] = std::isfinite(g[0])
                                ? vtx_criterion(which, g, pu != nullptr ? pu + c * nc : kZero, nc)
                                : std::numeric_limits<double>::quiet_NaN();
                });
                blocks.push_back(std::move(out));
            }
            if (at_points) {
                DataAverageOptions avg;
                avg.names = {name};
                avg.weight = CellPointWeight::Uniform;
                avg.overwrite = true;
                result.mMesh.AddPointData(name,
                                          detail::cell_to_point_array(rMesh, blocks, name, avg));
            } else {
                result.mMesh.AddCellData(name, std::move(blocks));
            }
        }
    }
    if (!wall)
        return result;

    // --- wall shear ----------------------------------------------------------
    const int dim = detail::mesh_cell_dimension(rMesh);
    if (dim < 2)
        throw std::invalid_argument(prefix + "the wall shear needs 2-D or 3-D cells");
    const auto facets = vtx_wall_facets(rMesh, dim, rOptions.mWallRegions);
    const detail::PatchRecovery nodal = detail::recover_patches(rMesh, field, false);
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::vector<double> centroids =
        detail::cell_centroids(rMesh, static_cast<std::size_t>(detail::total_cells(bases)));
    const NDArray& points = rMesh.Points();
    const std::size_t pdim = rMesh.PointDim();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    std::vector<double> facet_tau(facets.size() * 3, nan);
    std::vector<double> facet_area(facets.size(), 0.0);
    std::vector<std::int64_t> corners_flat;
    std::vector<std::size_t> corner_offsets(1, 0);
    {
        std::vector<std::int64_t> nodes;
        CellType type = CellType::Custom;
        for (const auto& [cell, local] : facets) {
            if (detail::facet_nodes(rMesh, cell, local, type, nodes)) {
                const std::size_t k = type == CellType::Polygon
                                          ? nodes.size()
                                          : static_cast<std::size_t>(std::max(
                                                0, detail::cell_corner_count(type)));
                corners_flat.insert(corners_flat.end(), nodes.begin(),
                                    nodes.begin() + static_cast<std::ptrdiff_t>(k));
            }
            corner_offsets.push_back(corners_flat.size());
        }
    }
    parallel_for(facets.size(), [&](std::size_t f) {
        const std::int64_t* ids = corners_flat.data() + corner_offsets[f];
        const std::size_t k = corner_offsets[f + 1] - corner_offsets[f];
        if (k < 2)
            return;
        Vec3 mid{0.0, 0.0, 0.0};
        double g[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < k; ++i) {
            mid = detail::vec3_add(mid, detail::read_point(points, pdim, ids[i]));
            const double* row =
                nodal.mGradient.data() + static_cast<std::size_t>(ids[i]) * nc * 3;
            for (std::size_t j = 0; j < nc * 3; ++j)
                g[j] += row[j] / static_cast<double>(k);
        }
        mid = detail::vec3_scale(mid, 1.0 / static_cast<double>(k));
        const std::size_t cell = static_cast<std::size_t>(facets[f].first);
        const Vec3 inward = detail::vec3_sub(
            {centroids[cell * 3], centroids[cell * 3 + 1], centroids[cell * 3 + 2]}, mid);
        const Vec3 a = detail::read_point(points, pdim, ids[0]);
        const Vec3 ab = detail::vec3_sub(detail::read_point(points, pdim, ids[1]), a);
        Vec3 normal{0.0, 0.0, 0.0};
        double area = 0.0;
        if (k == 2) {
            area = detail::vec3_norm(ab);
            const Vec3 t = detail::vec3_normalize(ab);
            normal = detail::vec3_normalize(
                detail::vec3_sub(inward, detail::vec3_scale(t, detail::vec3_dot(inward, t))));
        } else {
            Vec3 av{0.0, 0.0, 0.0};
            Vec3 prev = ab;
            for (std::size_t i = 2; i < k; ++i) {
                const Vec3 next = detail::vec3_sub(detail::read_point(points, pdim, ids[i]), a);
                av = detail::vec3_add(av, detail::vec3_cross(prev, next));
                prev = next;
            }
            area = 0.5 * detail::vec3_norm(av);
            normal = detail::vec3_normalize(av);
            if (detail::vec3_dot(normal, inward) < 0.0)
                normal = detail::vec3_scale(normal, -1.0);
        }
        if (!(area > 0.0) || !(detail::vec3_norm_sq(normal) > 0.0) || !std::isfinite(g[0]))
            return;
        // 2 mu S n, less its normal part.
        Vec3 tn{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                tn[i] += rOptions.mDynamicViscosity * (g[i * 3 + j] + g[j * 3 + i]) * normal[j];
        const Vec3 tau = detail::vec3_sub(
            tn, detail::vec3_scale(normal, detail::vec3_dot(tn, normal)));
        facet_area[f] = area;
        for (std::size_t i = 0; i < 3; ++i)
            facet_tau[f * 3 + i] = tau[i];
    });

    NDArray shear(DType::Float64, {n, 3});
    NDArray tau_w(DType::Float64, {n});
    double* ps = shear.As<double>();
    double* pt = tau_w.As<double>();
    std::fill(ps, ps + n * 3, 0.0);
    std::vector<double> weight(n, 0.0);
    for (std::size_t f = 0; f < facets.size(); ++f) {
        if (!(facet_area[f] > 0.0)) {
            ++result.mNumWallSkipped;
            continue;
        }
        ++result.mNumWallFacets;
        result.mWallArea += facet_area[f];
        for (std::size_t i = 0; i < 3; ++i)
            result.mWallForce[i] += facet_area[f] * facet_tau[f * 3 + i];
        for (std::size_t c = corner_offsets[f]; c < corner_offsets[f + 1]; ++c) {
            const std::size_t v = static_cast<std::size_t>(corners_flat[c]);
            weight[v] += facet_area[f];
            for (std::size_t i = 0; i < 3; ++i)
                ps[v * 3 + i] += facet_area[f] * facet_tau[f * 3 + i];
        }
    }
    for (std::size_t v = 0; v < n; ++v) {
        for (std::size_t i = 0; i < 3; ++i)
            ps[v * 3 + i] = weight[v] > 0.0 ? ps[v * 3 + i] / weight[v] : nan;
        pt[v] = detail::vec3_norm({ps[v * 3], ps[v * 3 + 1], ps[v * 3 + 2]});
    }
    result.mMesh.AddPointData(kVortexWallShearName, std::move(shear));
    result.mMesh.AddPointData(kVortexTauName, std::move(tau_w));
    if (!rOptions.mWallFacets || facets.empty())
        return result;

    // The facets as cells: a temporary Side region through `sides_to_cells`,
    // which pads every array and records each facet's owner.
    NDArray entries(DType::Int64, {facets.size(), 2});
    for (std::size_t f = 0; f < facets.size(); ++f) {
        entries.As<std::int64_t>()[2 * f] = facets[f].first;
        entries.As<std::int64_t>()[2 * f + 1] = facets[f].second;
    }
    result.mMesh.AddRegion(Region(kVortexWallRegionName, RegionKind::Side, std::move(entries)));
    SidesToCellsResult walls = sides_to_cells(result.mMesh, {kVortexWallRegionName});
    for (std::size_t p = 0; p < rMesh.NumPropertySets(); ++p)
        walls.mMesh.AddPropertySet(rMesh.GetPropertySet(p));
    walls.mMesh.RemoveRegion(walls.mMesh.FindRegion(kVortexWallRegionName, RegionKind::Side));
    std::vector<NDArray> shear_blocks, tau_blocks;
    for (std::size_t b = 0; b < walls.mMesh.NumCellBlocks(); ++b) {
        const std::size_t ncells = walls.mMesh.Cells(b).NumCells();
        NDArray sb(DType::Float64, {ncells, 3});
        NDArray tb(DType::Float64, {ncells});
        std::fill(sb.As<double>(), sb.As<double>() + ncells * 3, nan);
        std::fill(tb.As<double>(), tb.As<double>() + ncells, nan);
        if (b >= rMesh.NumCellBlocks()) {
            const std::int64_t* owner =
                walls.mMesh.CellData(kSideOfName, b).As<std::int64_t>();
            for (std::size_t c = 0; c < ncells; ++c) {
                const auto at = std::lower_bound(
                    facets.begin(), facets.end(), std::make_pair(owner[2 * c], owner[2 * c + 1]));
                const double* tau = facet_tau.data() + (at - facets.begin()) * 3;
                std::copy(tau, tau + 3, sb.As<double>() + c * 3);
                tb.As<double>()[c] = detail::vec3_norm({tau[0], tau[1], tau[2]});
            }
        }
        shear_blocks.push_back(std::move(sb));
        tau_blocks.push_back(std::move(tb));
    }
    walls.mMesh.AddCellData(kVortexWallShearName, std::move(shear_blocks));
    walls.mMesh.AddCellData(kVortexTauName, std::move(tau_blocks));
    result.mMesh = std::move(walls.mMesh);
    return result;
}

}  // namespace meshioplusplus
