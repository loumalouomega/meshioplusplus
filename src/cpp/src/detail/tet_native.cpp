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

// The native tetrahedral mesher; see the header.

// Project includes (private, not installed)
#include "tet_native.hpp"

// System includes
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/progress.hpp"

namespace meshioplusplus {
namespace detail {

namespace {

// Where the size comes from: a vertex of the surface and the size there.
struct TetNativeSource {
    Vec3 mAt;
    double mSize;
};

std::vector<TetNativeSource> tet_native_sources(
    const std::vector<Vec3>& rX, const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    std::vector<double> sum(rX.size(), 0.0);
    std::vector<std::int64_t> count(rX.size(), 0);
    for (const auto& t : rTriangles)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto a = static_cast<std::size_t>(t[k]);
            const auto b = static_cast<std::size_t>(t[(k + 1) % 3]);
            const Vec3 e = vec3_sub(rX[b], rX[a]);
            const double length = std::sqrt(vec3_dot(e, e));
            sum[a] += length;
            sum[b] += length;
            ++count[a];
            ++count[b];
        }
    std::vector<TetNativeSource> out;
    for (std::size_t i = 0; i < rX.size(); ++i)
        if (count[i] > 0)
            out.push_back({rX[i], sum[i] / static_cast<double>(count[i])});
    return out;
}

// The points of the octree, each with its size.
class TetNativeLattice {
public:
    TetNativeLattice(std::vector<TetNativeSource> Sources, const TetNativeOptions& rOptions)
        : mSources(std::move(Sources)), mOptions(rOptions) {
        Vec3 lo = mSources[0].mAt, hi = lo;
        for (const TetNativeSource& s : mSources)
            for (std::size_t k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], s.mAt[k]);
                hi[k] = std::max(hi[k], s.mAt[k]);
            }
        mEdge = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
        mOrigin = lo;
        std::vector<std::int32_t> all(mSources.size());
        for (std::size_t i = 0; i < all.size(); ++i)
            all[i] = static_cast<std::int32_t>(i);
        Split({0, 0, 0}, kLevels, all);
    }

    void Points(std::vector<Vec3>& rPoints, std::vector<double>& rSizes) const {
        for (const auto& [key, size] : mFound) {
            rPoints.push_back(At(key));
            rSizes.push_back(size);
        }
    }

private:
    static constexpr int kLevels = 20;
    using Key = std::array<std::int32_t, 3>;

    Vec3 At(const Key& rKey) const {
        Vec3 p = mOrigin;
        for (std::size_t k = 0; k < 3; ++k)
            p[k] += std::ldexp(mEdge * rKey[k], -kLevels);
        return p;
    }

    void Split(const Key& rLo, int Level, const std::vector<std::int32_t>& rNear) {
        const std::int32_t half = Level > 0 ? 1 << (Level - 1) : 0;
        const double edge = std::ldexp(mEdge, Level - kLevels);
        const Vec3 centre = At({rLo[0] + half, rLo[1] + half, rLo[2] + half});
        // Only sources that can have the least size somewhere in the leaf go
        // on to its children.
        const double reach = edge * 0.5 * std::sqrt(3.0);
        double size = mOptions.mMaxSize > 0.0 ? mOptions.mMaxSize : 1e300;
        std::vector<double> here(rNear.size());
        for (std::size_t i = 0; i < rNear.size(); ++i) {
            const TetNativeSource& r_s = mSources[static_cast<std::size_t>(rNear[i])];
            const Vec3 d = vec3_sub(r_s.mAt, centre);
            here[i] = r_s.mSize + mOptions.mGrading * std::sqrt(vec3_dot(d, d));
            size = std::min(size, here[i]);
        }
        if (edge <= size * 4.0 / 3.0 || Level < 2) {
            for (std::int32_t c = 0; c < 8; ++c)
                Add({rLo[0] + (c & 1) * 2 * half, rLo[1] + (c >> 1 & 1) * 2 * half,
                     rLo[2] + (c >> 2) * 2 * half},
                    size);
            Add({rLo[0] + half, rLo[1] + half, rLo[2] + half}, size);
            return;
        }
        std::vector<std::int32_t> next;
        for (std::size_t i = 0; i < rNear.size(); ++i)
            if (here[i] - mOptions.mGrading * reach <= size + mOptions.mGrading * reach)
                next.push_back(rNear[i]);
        for (std::int32_t c = 0; c < 8; ++c)
            Split({rLo[0] + (c & 1) * half, rLo[1] + (c >> 1 & 1) * half, rLo[2] + (c >> 2) * half},
                  Level - 1, next);
    }

    void Add(const Key& rKey, double Size) {
        const auto [it, fresh] = mFound.emplace(rKey, Size);
        if (!fresh)
            it->second = std::min(it->second, Size);
        // Each point makes about six cells.
        if (mOptions.mMaxCells > 0 &&
            static_cast<std::int64_t>(mFound.size()) > 100000 + 2 * mOptions.mMaxCells)
            throw std::length_error("the mesh would have more than " +
                                    std::to_string(mOptions.mMaxCells) + " tetrahedra (max_cells)");
    }

    std::vector<TetNativeSource> mSources;
    TetNativeOptions mOptions;
    double mEdge = 0.0;
    Vec3 mOrigin{};
    std::map<Key, double> mFound;
};

// `optimize_volume` on each component, whose boundary it holds still.
void tet_native_optimize(TetPlc::Result& rCells, int Steps) {
    std::int32_t components = 0;
    for (const std::int32_t c : rCells.mComponent)
        components = std::max(components, c + 1);
    std::vector<std::array<std::int64_t, 4>> tets;
    std::vector<std::int32_t> component;
    for (std::int32_t c = 0; c < components; ++c) {
        std::vector<std::int64_t> used;
        for (std::size_t t = 0; t < rCells.mTets.size(); ++t)
            if (rCells.mComponent[t] == c)
                used.insert(used.end(), rCells.mTets[t].begin(), rCells.mTets[t].end());
        if (used.empty())
            continue;
        std::vector<std::int64_t> conn = used;
        std::sort(used.begin(), used.end());
        used.erase(std::unique(used.begin(), used.end()), used.end());
        for (std::int64_t& r_v : conn)
            r_v = std::lower_bound(used.begin(), used.end(), r_v) - used.begin();
        Mesh mesh;
        NDArray x = NDArray::Uninit(DType::Float64, {used.size(), std::size_t{3}});
        for (std::size_t i = 0; i < used.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                x.As<double>()[3 * i + k] = rCells.mPoints[static_cast<std::size_t>(used[i])][k];
        mesh.AssignPoints(std::move(x));
        NDArray cells = NDArray::Uninit(DType::Int64, {conn.size() / 4, std::size_t{4}});
        std::copy(conn.begin(), conn.end(), cells.As<std::int64_t>());
        mesh.AddCellBlock("tetra", std::move(cells));
        OptimizeVolumeOptions options;
        options.mMaxIterations = Steps;
        options.mInsertVertices = true;
        options.mReconnect = true;
        const OptimizeVolumeResult better = optimize_volume(mesh, options);
        const NDArray& r_x = better.mMesh.Points();
        for (std::size_t i = 0; i < better.mMesh.NumPoints(); ++i) {
            const Vec3 p{read_double(r_x, 3 * i), read_double(r_x, 3 * i + 1),
                         read_double(r_x, 3 * i + 2)};
            if (i < used.size()) {
                rCells.mPoints[static_cast<std::size_t>(used[i])] = p;
            } else {
                used.push_back(static_cast<std::int64_t>(rCells.mPoints.size()));
                rCells.mPoints.push_back(p);
            }
        }
        const auto block = better.mMesh.Cells(0);
        for (std::size_t t = 0; t < block.NumCells(); ++t) {
            std::array<std::int64_t, 4> v{};
            for (std::size_t k = 0; k < 4; ++k)
                v[k] = used[static_cast<std::size_t>(read_int(block.Conn(), 4 * t + k))];
            tets.push_back(v);
            component.push_back(c);
        }
    }
    rCells.mTets = std::move(tets);
    rCells.mComponent = std::move(component);
}

}  // namespace

TetNativeResult tet_native_mesh(const std::vector<Vec3>& rPoints,
                                const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                                const TetNativeOptions& rOptions) {
    TetNativeResult out;
    TetPlc plc;
    progress_checkpoint(0.0, "tetrahedralize:surface");
    plc.Build(rPoints, rTriangles);
    progress_checkpoint(0.4, "tetrahedralize:interior");
    std::vector<Vec3> points;
    std::vector<double> sizes;
    TetNativeLattice(tet_native_sources(rPoints, rTriangles), rOptions).Points(points, sizes);
    for (double& r_s : sizes)
        r_s *= 0.6;
    plc.InsertInterior(points, sizes);
    plc.Finish();
    out.mCounts = plc.GetCounts();
    out.mCells = plc.Take();
    if (rOptions.mMaxCells > 0 &&
        static_cast<std::int64_t>(out.mCells.mTets.size()) > rOptions.mMaxCells)
        throw std::length_error("the mesh would have more than " +
                                std::to_string(rOptions.mMaxCells) + " tetrahedra (max_cells)");
    progress_checkpoint(0.7, "tetrahedralize:optimize");
    if (rOptions.mOptimizeSteps > 0)
        tet_native_optimize(out.mCells, rOptions.mOptimizeSteps);
    for (std::size_t t = 0; t < rTriangles.size(); ++t)
        out.mSides.push_back(plc.Sides(t));
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        out.mCanonical.push_back(plc.Canonical(i));
    return out;
}

}  // namespace detail
}  // namespace meshioplusplus
