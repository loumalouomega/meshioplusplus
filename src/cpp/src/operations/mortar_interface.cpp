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
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/spatial_hash.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/lsq_fit.hpp"
#include "../detail/lumped_measures.hpp"
#include "../detail/operator_csr.hpp"
#include "../detail/polygon_clip.hpp"
#include "../detail/quadrature.hpp"
#include "../detail/sparse_solve.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr const char* kMtPrefix = "meshio++: mortar_interface: ";

/// One facet: three or four corners, its plane, and the cell it is (of).
struct MortarFacet {
    std::array<std::int64_t, 4> mNodes{-1, -1, -1, -1};
    std::array<Vec3, 4> mPoints{};
    std::size_t mSize = 0;
    std::int64_t mCell = -1;
    Vec3 mCentre{0.0, 0.0, 0.0};
    Vec3 mNormal{0.0, 0.0, 0.0};
    double mArea = 0.0;
};

/// The facets of one side.
struct MortarSurface {
    std::vector<MortarFacet> mFacets;
    double mArea = 0.0;
    double mMeanEdge = 0.0;
};

void mortar_add_facet(const Mesh& rMesh, CellType Type, const std::vector<std::int64_t>& rNodes,
                      std::int64_t Cell, MortarSurface& rOut) {
    const int corners = detail::cell_corner_count(Type);
    if (cell_type_dimension(Type) != 2 || (corners != 3 && corners != 4) ||
        rNodes.size() < static_cast<std::size_t>(corners))
        return;
    MortarFacet facet;
    facet.mSize = static_cast<std::size_t>(corners);
    facet.mCell = Cell;
    Vec3 area{0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < facet.mSize; ++i) {
        facet.mNodes[i] = rNodes[i];
        facet.mPoints[i] = detail::read_point(rMesh.Points(), rMesh.PointDim(), rNodes[i]);
        facet.mCentre = detail::vec3_add(facet.mCentre, facet.mPoints[i]);
    }
    facet.mCentre = detail::vec3_scale(facet.mCentre, 1.0 / static_cast<double>(facet.mSize));
    for (std::size_t i = 1; i + 1 < facet.mSize; ++i)
        area = detail::vec3_add(
            area, detail::vec3_cross(detail::vec3_sub(facet.mPoints[i], facet.mPoints[0]),
                                     detail::vec3_sub(facet.mPoints[i + 1], facet.mPoints[0])));
    facet.mArea = 0.5 * detail::vec3_norm(area);
    facet.mNormal = detail::vec3_normalize(area);
    double edge = 0.0;
    for (std::size_t i = 0; i < facet.mSize; ++i)
        edge += detail::vec3_norm(
            detail::vec3_sub(facet.mPoints[(i + 1) % facet.mSize], facet.mPoints[i]));
    if (!(facet.mArea > 1e-14 * edge * edge))
        return;
    rOut.mArea += facet.mArea;
    rOut.mMeanEdge += edge / static_cast<double>(facet.mSize);
    rOut.mFacets.push_back(facet);
}

MortarSurface mortar_surface(const Mesh& rMesh, const std::string& rRegion, const char* pSide) {
    const std::string prefix = std::string(kMtPrefix) + "the " + pSide;
    MortarSurface out;
    CellType type = CellType::Custom;
    std::vector<std::int64_t> nodes;
    const auto add_cell = [&](std::int64_t Global) {
        std::int64_t base = 0;
        for (const auto cb : rMesh.CellRange()) {
            const std::int64_t n = static_cast<std::int64_t>(cb.NumCells());
            if (Global < base + n) {
                if (cb.IsRagged())
                    return;
                const std::size_t k = cb.NodesPerCell();
                nodes.resize(k);
                for (std::size_t i = 0; i < k; ++i)
                    nodes[i] = detail::read_int(
                        cb.Conn(), static_cast<std::size_t>(Global - base) * k + i);
                mortar_add_facet(rMesh, cell_type_from_name(cb.Type()), nodes, Global, out);
                return;
            }
            base += n;
        }
    };
    if (!rRegion.empty()) {
        std::size_t at = rMesh.FindRegion(rRegion, RegionKind::Side);
        if (at != Mesh::npos) {
            const auto& region = rMesh.Region(at);
            const std::int64_t* e = region.Entries();
            for (std::size_t i = 0; i < region.NumEntries(); ++i)
                if (detail::facet_nodes(rMesh, e[2 * i], e[2 * i + 1], type, nodes))
                    mortar_add_facet(rMesh, type, nodes, e[2 * i], out);
        } else {
            at = rMesh.FindRegion(rRegion, RegionKind::Cell);
            if (at == Mesh::npos)
                throw std::invalid_argument(prefix + " has no side or cell region named '" +
                                            rRegion + "'");
            const auto& region = rMesh.Region(at);
            for (std::size_t i = 0; i < region.NumEntries(); ++i)
                add_cell(region.Entries()[i]);
        }
    } else {
        std::int64_t global = 0;
        for (const auto cb : rMesh.CellRange())
            for (std::size_t c = 0; c < cb.NumCells(); ++c, ++global)
                if (detail::block_dimension(cb) == 2)
                    add_cell(global);
        if (out.mFacets.empty() && detail::mesh_cell_dimension(rMesh) == 3) {
            const detail::FacetIndex index(rMesh);
            global = 0;
            for (const auto cb : rMesh.CellRange())
                for (std::size_t c = 0; c < cb.NumCells(); ++c, ++global) {
                    if (detail::block_dimension(cb) != 3)
                        continue;
                    for (std::int64_t f = 0; detail::facet_nodes(rMesh, global, f, type, nodes);
                         ++f) {
                        const int corners = detail::cell_corner_count(type);
                        const detail::FacetHit* hit =
                            corners < 3 || corners > 4
                                ? nullptr
                                : index.Find(nodes.data(), static_cast<std::size_t>(corners));
                        if (hit != nullptr && hit->mCount == 1)
                            mortar_add_facet(rMesh, type, nodes, global, out);
                    }
                }
        }
    }
    if (out.mFacets.empty())
        throw std::invalid_argument(
            prefix + (rRegion.empty() ? " mesh has no triangle or quad surface"
                                      : " region '" + rRegion + "' holds no triangle or quad"));
    out.mMeanEdge /= static_cast<double>(out.mFacets.size());
    return out;
}

/// The shape functions of a facet at reference `(U, V)`.
void mortar_shape(std::size_t Size, double U, double V, double* pN) {
    if (Size == 3) {
        pN[0] = 1.0 - U - V;
        pN[1] = U;
        pN[2] = V;
        return;
    }
    pN[0] = (1.0 - U) * (1.0 - V);
    pN[1] = U * (1.0 - V);
    pN[2] = U * V;
    pN[3] = (1.0 - U) * V;
}

/// The reference coordinates of an in-plane point of a facet whose corners are
/// @p pCorner in that plane: exact on a triangle or a parallelogram, a few
/// Newton steps on another quad.
bool mortar_locate(const Vec3* pCorner, std::size_t Size, const Vec3& rPoint, double* pXi) {
    if (Size == 3) {
        const Vec3 a = detail::vec3_sub(pCorner[1], pCorner[0]);
        const Vec3 b = detail::vec3_sub(pCorner[2], pCorner[0]);
        const Vec3 r = detail::vec3_sub(rPoint, pCorner[0]);
        const double det = a[0] * b[1] - a[1] * b[0];
        if (det == 0.0)
            return false;
        pXi[0] = (r[0] * b[1] - r[1] * b[0]) / det;
        pXi[1] = (a[0] * r[1] - a[1] * r[0]) / det;
        return true;
    }
    double u = 0.5, v = 0.5;
    for (int it = 0; it < 30; ++it) {
        double n[4];
        mortar_shape(4, u, v, n);
        const double du[4] = {v - 1.0, 1.0 - v, v, -v};
        const double dv[4] = {u - 1.0, -u, u, 1.0 - u};
        double f[2] = {-rPoint[0], -rPoint[1]}, j[4] = {0.0, 0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t c = 0; c < 2; ++c) {
                f[c] += n[i] * pCorner[i][c];
                j[c * 2] += du[i] * pCorner[i][c];
                j[c * 2 + 1] += dv[i] * pCorner[i][c];
            }
        const double det = j[0] * j[3] - j[1] * j[2];
        if (det == 0.0)
            return false;
        const double su = (f[0] * j[3] - f[1] * j[1]) / det;
        const double sv = (f[1] * j[0] - f[0] * j[2]) / det;
        u -= su;
        v -= sv;
        if (std::abs(su) + std::abs(sv) <= 1e-15)
            break;
    }
    pXi[0] = u;
    pXi[1] = v;
    return std::isfinite(u) && std::isfinite(v);
}

/// One quadrature point of one overlap.
struct MortarPoint {
    Vec3 mPos{0.0, 0.0, 0.0};
    double mWeight = 0.0;
    double mGap = 0.0;
    std::array<double, 2> mXiSlave{};
    std::array<double, 2> mXiMaster{};
    std::size_t mMaster = 0;
};

/// What one slave facet contributes.
struct MortarLocal {
    std::vector<MortarPoint> mPoints;
    std::vector<std::array<double, 4>> mD;  ///< Per master entry: a column of `D`.
    std::vector<std::int64_t> mColumns;
    std::array<double, 16> mM{};
    std::int64_t mPairs = 0;
    double mCovered = 0.0;
    double mGap = 0.0;
    bool mLumped = false;
};

/// Solves the `N`-square `A X = B` with `N` right-hand sides in place by
/// Gauss-Jordan with partial pivoting; false when it is singular.
bool mortar_invert(std::array<double, 16>& rA, std::size_t N, std::array<double, 16>& rInverse) {
    double largest = 0.0;
    for (std::size_t i = 0; i < N * N; ++i)
        largest = std::max(largest, std::abs(rA[i]));
    rInverse.fill(0.0);
    for (std::size_t i = 0; i < N; ++i)
        rInverse[i * N + i] = 1.0;
    for (std::size_t c = 0; c < N; ++c) {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < N; ++r)
            if (std::abs(rA[r * N + c]) > std::abs(rA[pivot * N + c]))
                pivot = r;
        if (!(std::abs(rA[pivot * N + c]) > 1e-10 * largest))
            return false;
        for (std::size_t k = 0; k < N; ++k) {
            std::swap(rA[c * N + k], rA[pivot * N + k]);
            std::swap(rInverse[c * N + k], rInverse[pivot * N + k]);
        }
        const double inv = 1.0 / rA[c * N + c];
        for (std::size_t k = 0; k < N; ++k) {
            rA[c * N + k] *= inv;
            rInverse[c * N + k] *= inv;
        }
        for (std::size_t r = 0; r < N; ++r) {
            if (r == c)
                continue;
            const double factor = rA[r * N + c];
            for (std::size_t k = 0; k < N; ++k) {
                rA[r * N + k] -= factor * rA[c * N + k];
                rInverse[r * N + k] -= factor * rInverse[c * N + k];
            }
        }
    }
    return true;
}

}  // namespace

MortarBasis mortar_basis_from_name(const std::string& rName) {
    if (rName == "dual" || rName.empty())
        return MortarBasis::Dual;
    if (rName == "standard")
        return MortarBasis::Standard;
    throw std::invalid_argument(std::string(kMtPrefix) + "unknown basis '" + rName +
                                "' (expected 'dual' or 'standard')");
}

MortarInterfaceResult mortar_interface(const Mesh& rSlave, const Mesh& rMaster,
                                       const MortarInterfaceOptions& rOptions) {
    if (!(rOptions.mMaxGap >= 0.0) || !std::isfinite(rOptions.mMaxGap))
        throw std::invalid_argument(std::string(kMtPrefix) + "max_gap must not be negative");
    if (!(rOptions.mNormalAngle > 0.0) || !(rOptions.mNormalAngle < 90.0))
        throw std::invalid_argument(std::string(kMtPrefix) +
                                    "normal_angle must be between 0 and 90 degrees");
    if (rOptions.mOrder < 0 || rOptions.mOrder > 20)
        throw std::invalid_argument(std::string(kMtPrefix) + "order must be between 0 and 20");
    const MortarSurface slave = mortar_surface(rSlave, rOptions.mSlaveRegion, "slave");
    const MortarSurface master = mortar_surface(rMaster, rOptions.mMasterRegion, "master");
    const double max_gap = rOptions.mMaxGap > 0.0
                               ? rOptions.mMaxGap
                               : 0.1 * std::max(slave.mMeanEdge, master.mMeanEdge);
    const double cos_limit = std::cos(rOptions.mNormalAngle * std::numbers::pi / 180.0);

    // The master's boxes, grown by the gap, in a bucket grid.
    const auto box = [](const MortarFacet& rFacet, double Grow, Vec3& rLo, Vec3& rHi) {
        rLo = rHi = rFacet.mPoints[0];
        for (std::size_t i = 0; i < rFacet.mSize; ++i)
            for (std::size_t c = 0; c < 3; ++c) {
                rLo[c] = std::min(rLo[c], rFacet.mPoints[i][c]);
                rHi[c] = std::max(rHi[c], rFacet.mPoints[i][c]);
            }
        for (std::size_t c = 0; c < 3; ++c) {
            rLo[c] -= Grow;
            rHi[c] += Grow;
        }
    };
    double largest = 0.0;
    for (const MortarFacet& facet : master.mFacets) {
        Vec3 lo, hi;
        box(facet, 0.0, lo, hi);
        for (std::size_t c = 0; c < 3; ++c)
            largest = std::max(largest, hi[c] - lo[c]);
    }
    detail::SpatialGrid grid(std::max({master.mMeanEdge, max_gap, largest / 16.0}));
    for (std::size_t m = 0; m < master.mFacets.size(); ++m) {
        Vec3 lo, hi;
        box(master.mFacets[m], max_gap, lo, hi);
        grid.InsertBox(grid.KeyOf(lo.data()), grid.KeyOf(hi.data()),
                       static_cast<std::int64_t>(m));
    }
    const detail::QuadratureRule coarse =
        detail::quadrature_triangle(rOptions.mOrder > 0 ? rOptions.mOrder : 2);
    const detail::QuadratureRule fine =
        detail::quadrature_triangle(rOptions.mOrder > 0 ? rOptions.mOrder : 4);

    const std::size_t ns = slave.mFacets.size();
    std::vector<MortarLocal> locals(ns);
    parallel_for(
        ns,
        [&](std::size_t s) {
            const MortarFacet& a = slave.mFacets[s];
            MortarLocal& local = locals[s];
            Vec3 e1, e2;
            detail::lsq_frame(a.mNormal.data(), e1.data(), e2.data());
            const auto flatten = [&](const Vec3& rPoint) {
                const Vec3 r = detail::vec3_sub(rPoint, a.mCentre);
                return Vec3{detail::vec3_dot(r, e1), detail::vec3_dot(r, e2), 0.0};
            };
            Vec3 ring[4];
            for (std::size_t i = 0; i < a.mSize; ++i)
                ring[i] = flatten(a.mPoints[i]);

            Vec3 lo, hi;
            box(a, 0.0, lo, hi);
            static thread_local std::vector<std::int64_t> candidates;
            candidates.clear();
            detail::grid_for_each_in_box(
                grid.KeyOf(lo.data()), grid.KeyOf(hi.data()), [&](const detail::GridKey& rKey) {
                    if (const std::vector<std::int64_t>* ids = grid.Find(rKey))
                        candidates.insert(candidates.end(), ids->begin(), ids->end());
                });
            std::sort(candidates.begin(), candidates.end());
            candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

            static thread_local std::vector<Vec3> polygon, clipped;
            for (const std::int64_t id : candidates) {
                const MortarFacet& b = master.mFacets[static_cast<std::size_t>(id)];
                const double facing = detail::vec3_dot(a.mNormal, b.mNormal);
                if (std::abs(facing) < cos_limit)
                    continue;
                Vec3 shadow[4];
                polygon.clear();
                for (std::size_t i = 0; i < b.mSize; ++i) {
                    shadow[i] = flatten(b.mPoints[i]);
                    polygon.push_back(shadow[i]);
                }
                for (std::size_t i = 0; i < a.mSize && polygon.size() >= 3; ++i) {
                    const Vec3 edge = detail::vec3_sub(ring[(i + 1) % a.mSize], ring[i]);
                    detail::clip_ring(polygon.data(), polygon.size(), ring[i],
                                      {edge[1], -edge[0], 0.0}, clipped, nullptr);
                    polygon.swap(clipped);
                }
                if (polygon.size() < 3)
                    continue;
                const detail::QuadratureRule& rule = a.mSize == 3 && b.mSize == 3 ? coarse : fine;
                std::vector<MortarPoint> points;
                double area = 0.0, reach = 0.0;
                bool good = true;
                for (std::size_t t = 1; good && t + 1 < polygon.size(); ++t) {
                    const Vec3 u = detail::vec3_sub(polygon[t], polygon[0]);
                    const Vec3 v = detail::vec3_sub(polygon[t + 1], polygon[0]);
                    const double twice = std::abs(u[0] * v[1] - u[1] * v[0]);
                    if (!(twice > 1e-14 * a.mArea))
                        continue;
                    for (std::size_t q = 0; q < rule.mWeights.size(); ++q) {
                        const Vec3 at = detail::vec3_add(
                            polygon[0], detail::vec3_add(detail::vec3_scale(u, rule.mPoints[q][0]),
                                                         detail::vec3_scale(v, rule.mPoints[q][1])));
                        MortarPoint point;
                        point.mWeight = rule.mWeights[q] * twice;
                        point.mMaster = static_cast<std::size_t>(id);
                        point.mPos = detail::vec3_add(
                            a.mCentre, detail::vec3_add(detail::vec3_scale(e1, at[0]),
                                                        detail::vec3_scale(e2, at[1])));
                        // Along the slave's normal, to the plane of the master.
                        point.mGap = detail::vec3_dot(detail::vec3_sub(b.mCentre, point.mPos),
                                                      b.mNormal) /
                                     facing;
                        good = good &&
                               mortar_locate(ring, a.mSize, at, point.mXiSlave.data()) &&
                               mortar_locate(shadow, b.mSize, at, point.mXiMaster.data());
                        reach = std::max(reach, std::abs(point.mGap));
                        area += point.mWeight;
                        points.push_back(point);
                    }
                }
                if (!good || !(area > 1e-12 * a.mArea) || reach > max_gap)
                    continue;
                ++local.mPairs;
                local.mCovered += area;
                local.mGap = std::max(local.mGap, reach);
                local.mPoints.insert(local.mPoints.end(), points.begin(), points.end());
            }
            if (local.mPoints.empty())
                return;

            // The multipliers `psi = A N`, the slave mass and the coupling.
            const std::size_t k = a.mSize;
            std::array<double, 16> mass{}, basis{};
            std::array<double, 4> lumped{};
            for (const MortarPoint& point : local.mPoints) {
                double n[4];
                mortar_shape(k, point.mXiSlave[0], point.mXiSlave[1], n);
                for (std::size_t i = 0; i < k; ++i) {
                    lumped[i] += point.mWeight * n[i];
                    for (std::size_t j = 0; j < k; ++j)
                        mass[i * k + j] += point.mWeight * n[i] * n[j];
                }
            }
            for (std::size_t i = 0; i < k; ++i)
                basis[i * k + i] = 1.0;
            if (rOptions.mBasis == MortarBasis::Standard) {
                local.mM = mass;
            } else {
                std::array<double, 16> inverse{};
                if (mortar_invert(mass, k, inverse)) {
                    for (std::size_t i = 0; i < k; ++i)
                        for (std::size_t j = 0; j < k; ++j)
                            basis[i * k + j] = lumped[i] * inverse[i * k + j];
                } else {
                    local.mLumped = true;
                }
                for (std::size_t i = 0; i < k; ++i)
                    local.mM[i * k + i] = lumped[i];
            }
            std::size_t begin = 0;
            while (begin < local.mPoints.size()) {
                const std::size_t id = local.mPoints[begin].mMaster;
                const MortarFacet& b = master.mFacets[id];
                std::array<std::array<double, 4>, 4> columns{};
                std::size_t end = begin;
                for (; end < local.mPoints.size() && local.mPoints[end].mMaster == id; ++end) {
                    const MortarPoint& point = local.mPoints[end];
                    double n[4], m[4];
                    mortar_shape(k, point.mXiSlave[0], point.mXiSlave[1], n);
                    mortar_shape(b.mSize, point.mXiMaster[0], point.mXiMaster[1], m);
                    for (std::size_t i = 0; i < k; ++i) {
                        double psi = 0.0;
                        for (std::size_t j = 0; j < k; ++j)
                            psi += basis[i * k + j] * n[j];
                        for (std::size_t j = 0; j < b.mSize; ++j)
                            columns[j][i] += point.mWeight * psi * m[j];
                    }
                }
                for (std::size_t j = 0; j < b.mSize; ++j) {
                    local.mColumns.push_back(b.mNodes[j]);
                    local.mD.push_back(columns[j]);
                }
                begin = end;
            }
        },
        16);

    MortarInterfaceResult out;
    out.mNumSlaveFacets = static_cast<std::int64_t>(ns);
    out.mNumMasterFacets = static_cast<std::int64_t>(master.mFacets.size());
    out.mSlaveArea = slave.mArea;
    out.mMasterArea = master.mArea;
    out.mMaxGap = max_gap;
    const std::size_t rows = rSlave.NumPoints(), cols = rMaster.NumPoints();
    std::vector<detail::SparseTriplet> d, m;
    std::vector<double> diagonal(rows, 0.0);
    std::vector<bool> on_surface(rows, false), reached(rows, false);
    for (std::size_t s = 0; s < ns; ++s) {
        const MortarFacet& a = slave.mFacets[s];
        const MortarLocal& local = locals[s];
        out.mNumPairs += local.mPairs;
        out.mNumQuadrature += static_cast<std::int64_t>(local.mPoints.size());
        out.mOverlapArea += local.mCovered;
        out.mGap = std::max(out.mGap, local.mGap);
        out.mNumLumped += local.mLumped ? 1 : 0;
        out.mNumPartial += local.mCovered < (1.0 - 1e-6) * a.mArea ? 1 : 0;
        for (std::size_t i = 0; i < a.mSize; ++i) {
            const std::size_t row = static_cast<std::size_t>(a.mNodes[i]);
            on_surface[row] = true;
            if (local.mPoints.empty())
                continue;
            reached[row] = true;
            diagonal[row] += local.mM[i * a.mSize + i];
            for (std::size_t j = 0; j < a.mSize; ++j)
                if (rOptions.mBasis == MortarBasis::Standard || i == j)
                    m.push_back({row, static_cast<std::size_t>(a.mNodes[j]),
                                 local.mM[i * a.mSize + j]});
            for (std::size_t c = 0; c < local.mColumns.size(); ++c)
                d.push_back({row, static_cast<std::size_t>(local.mColumns[c]), local.mD[c][i]});
        }
    }
    for (std::size_t i = 0; i < rows; ++i)
        out.mNumUncovered += on_surface[i] && !reached[i] ? 1 : 0;
    out.mD = detail::operator_from_triplets(rows, cols, std::move(d), 0);
    out.mM = detail::operator_from_triplets(rows, rows, std::move(m), 0);
    if (rOptions.mBasis == MortarBasis::Dual) {
        out.mP = out.mD;
        for (std::size_t i = 0; i < rows; ++i)
            for (std::int64_t e = out.mP.mIndptr[i]; e < out.mP.mIndptr[i + 1]; ++e)
                out.mP.mValues[static_cast<std::size_t>(e)] /= diagonal[i];
    } else {
        out.mP = detail::operator_from_triplets(rows, cols, {}, 0);
    }
    if (!rOptions.mReturnQuadrature)
        return out;

    const std::size_t nq = static_cast<std::size_t>(out.mNumQuadrature);
    NDArray points(DType::Float64, {nq, 3}), weight(DType::Float64, {nq});
    NDArray gap(DType::Float64, {nq});
    NDArray xi_slave(DType::Float64, {nq, 2}), xi_master(DType::Float64, {nq, 2});
    NDArray slave_cell(DType::Int64, {nq}), master_cell(DType::Int64, {nq});
    NDArray conn(DType::Int64, {nq, 1});
    std::size_t q = 0;
    for (std::size_t s = 0; s < ns; ++s)
        for (const MortarPoint& point : locals[s].mPoints) {
            std::copy(point.mPos.begin(), point.mPos.end(), points.As<double>() + 3 * q);
            weight.As<double>()[q] = point.mWeight;
            gap.As<double>()[q] = point.mGap;
            for (std::size_t c = 0; c < 2; ++c) {
                xi_slave.As<double>()[2 * q + c] = point.mXiSlave[c];
                xi_master.As<double>()[2 * q + c] = point.mXiMaster[c];
            }
            slave_cell.As<std::int64_t>()[q] = slave.mFacets[s].mCell;
            master_cell.As<std::int64_t>()[q] = master.mFacets[point.mMaster].mCell;
            conn.As<std::int64_t>()[q] = static_cast<std::int64_t>(q);
            ++q;
        }
    out.mQuadrature.AssignPoints(std::move(points));
    if (nq > 0)
        out.mQuadrature.AddCellBlock(cell_type_name(CellType::Vertex), std::move(conn));
    out.mQuadrature.AddPointData(kMortarWeightName, std::move(weight));
    out.mQuadrature.AddPointData(kMortarGapName, std::move(gap));
    out.mQuadrature.AddPointData(kMortarXiSlaveName, std::move(xi_slave));
    out.mQuadrature.AddPointData(kMortarXiMasterName, std::move(xi_master));
    out.mQuadrature.AddPointData(kMortarSlaveCellName, std::move(slave_cell));
    out.mQuadrature.AddPointData(kMortarMasterCellName, std::move(master_cell));
    return out;
}

}  // namespace meshioplusplus
