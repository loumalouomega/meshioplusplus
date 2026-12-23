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
// Wrapping a soup into a closed manifold surface. See operations/wrap.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/wrap.hpp"

// Project includes (private, not installed)
#include "../detail/geometry_utils.hpp"
#include "../detail/implicit_surface.hpp"
#include "../detail/union_find.hpp"
#include "../detail/wrap_local.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr const char* kWrpPrefix = "meshio++: wrap: ";

[[noreturn]] void wrp_fail(const std::string& rWhat) {
    throw std::invalid_argument(kWrpPrefix + rWhat);
}

void wrp_check(const WrapOptions& rOptions) {
    if (!std::isfinite(rOptions.mCellSize) || rOptions.mCellSize <= 0.0)
        wrp_fail("cell_size must be positive");
    if (!std::isfinite(rOptions.mOffset) || rOptions.mOffset < 0.0)
        wrp_fail("offset must be a finite number that is not negative");
    if (!(rOptions.mIsovalue > 0.0 && rOptions.mIsovalue < 1.0))
        wrp_fail("isovalue must be between 0 and 1");
    if (rOptions.mMaxCells < 1)
        wrp_fail("max_cells must be positive");
    if (!(rOptions.mFeatureAngle > 0.0 && rOptions.mFeatureAngle < 180.0))
        wrp_fail("feature_angle must be between 0 and 180 degrees");
    if (!std::isfinite(rOptions.mCloseGaps) || rOptions.mCloseGaps < 0.0)
        wrp_fail("close_gaps must be a finite number that is not negative");
    if (rOptions.mRings < 0)
        wrp_fail("rings must not be negative");
    if (std::isnan(rOptions.mMaxHoleSize))
        wrp_fail("max_hole_size must not be NaN");
    if (rOptions.mLocal && rOptions.mOffset > 0.0)
        wrp_fail("local rebuilds parts of the surface in place, which an offset would leave");
}

// Where the data of the new cells and points comes from.
class WrpTransfer {
public:
    WrpTransfer(const Mesh& rIn, const detail::ImplicitInput& rInput,
                const detail::ImplicitSurface& rSurface)
        : mrIn(rIn), mrSoup(rInput.Skin().mSoup), mBase{0} {
        for (const auto cb : rIn.CellRange())
            mBase.push_back(mBase.back() + static_cast<std::int64_t>(cb.NumCells()));
        std::vector<Vec3> middle(rSurface.mTris.size());
        for (std::size_t t = 0; t < middle.size(); ++t)
            for (const std::int64_t v : rSurface.mTris[t])
                middle[t] = detail::vec3_add(
                    middle[t],
                    detail::vec3_scale(rSurface.mPoints[static_cast<std::size_t>(v)], 1.0 / 3.0));
        mCells = detail::query_closest_points(rInput.Query(), middle);
        mPoints = detail::query_surface_projections(rInput.Query(), rSurface.mPoints);
    }

    /// Fill in the data and regions of @p rOut; cells farther than @p Far from the input
    /// are flagged as created.
    void Apply(double Far, Mesh& rOut, WrapResult& rResult) const {
        for (const std::string& r_name : mrIn.CellDataNames())
            CellArray(r_name, rOut);
        NDArray created(DType::Int8, {mCells.size()});
        std::int64_t count = 0;
        for (std::size_t i = 0; i < mCells.size(); ++i) {
            const bool far = mCells[i].mDistance > Far;
            created.As<std::int8_t>()[i] = far ? 1 : 0;
            count += far ? 1 : 0;
        }
        std::vector<NDArray> blocks;
        blocks.push_back(std::move(created));
        rOut.AddCellData(kRepairCreatedName, std::move(blocks));
        rResult.mCounts.emplace_back("num_faces_far", count);
        for (const std::string& r_name : mrIn.PointDataNames())
            PointArray(mrIn.PointData(r_name), r_name, rOut);
        for (const std::string& r_name : mrIn.FieldDataNames())
            rOut.AddFieldData(r_name, detail::data_owned_copy(mrIn.FieldData(r_name)));
        Regions(rOut, rResult);
        for (std::size_t i = 0; i < mrIn.NumPropertySets(); ++i)
            rOut.AddPropertySet(mrIn.GetPropertySet(i));
    }

private:
    static std::size_t Rows(const NDArray& rArray) {
        return rArray.Shape().empty() ? 0 : rArray.Shape()[0];
    }

    void CellArray(const std::string& rName, Mesh& rOut) const {
        if (rName == kRepairCreatedName || mrIn.CellDataNumBlocks(rName) + 1 != mBase.size() ||
            mCells.empty())
            return;
        std::vector<std::size_t> block(mCells.size());
        for (std::size_t i = 0; i < block.size(); ++i)
            block[i] = static_cast<std::size_t>(
                std::upper_bound(mBase.begin(), mBase.end(), mCells[i].mSourceCell) -
                mBase.begin() - 1);
        const NDArray& r_first = mrIn.CellData(rName, block[0]);
        const auto rows = [&](std::size_t B) {
            return static_cast<std::size_t>(mBase[B + 1] - mBase[B]);
        };
        if (Rows(r_first) != rows(block[0]))
            return;
        const std::size_t comps = r_first.Size() / rows(block[0]);
        std::vector<std::size_t> shape = r_first.Shape();
        shape[0] = mCells.size();
        NDArray out(r_first.Dtype(), shape);
        const std::size_t bytes =
            comps * r_first.Nbytes() / std::max<std::size_t>(r_first.Size(), 1);
        for (std::size_t i = 0; i < mCells.size(); ++i) {
            const NDArray& r_from = mrIn.CellData(rName, block[i]);
            if (r_from.Dtype() != r_first.Dtype() || Rows(r_from) != rows(block[i]) ||
                r_from.Size() != comps * rows(block[i]) || bytes == 0)
                continue;
            const auto row = static_cast<std::size_t>(mCells[i].mSourceCell - mBase[block[i]]);
            std::memcpy(out.Data() + i * bytes, r_from.Data() + row * bytes, bytes);
        }
        std::vector<NDArray> blocks;
        blocks.push_back(std::move(out));
        rOut.AddCellData(rName, std::move(blocks));
    }

    void PointArray(const NDArray& rArray, const std::string& rName, Mesh& rOut) const {
        const std::size_t n = mrIn.NumPoints();
        if (Rows(rArray) != n || n == 0 || mPoints.empty())
            return;
        const std::size_t comps = rArray.Size() / n;
        std::vector<std::size_t> shape = rArray.Shape();
        shape[0] = mPoints.size();
        NDArray out(rArray.Dtype(), shape);
        const bool blend = detail::is_float_dtype(rArray.Dtype());
        for (std::size_t i = 0; i < mPoints.size(); ++i) {
            const auto t = static_cast<std::size_t>(mPoints[i].mTriangle);
            const std::array<std::int64_t, 3>& r_v = mrSoup.mVertices[t];
            const Vec3* p_corner = &mrSoup.mCorners[3 * t];
            const std::array<double, 3> w = detail::GeometryUtils::TriangleWeights(
                mPoints[i].mPoint, p_corner[0], p_corner[1], p_corner[2]);
            const std::size_t heaviest =
                static_cast<std::size_t>(std::max_element(w.begin(), w.end()) - w.begin());
            for (std::size_t c = 0; c < comps; ++c) {
                if (!blend) {
                    detail::write_int(
                        out, i * comps + c,
                        detail::read_int(rArray,
                                         static_cast<std::size_t>(r_v[heaviest]) * comps + c));
                    continue;
                }
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k)
                    if (w[k] > 0.0)
                        sum += w[k] * detail::read_double(
                                          rArray, static_cast<std::size_t>(r_v[k]) * comps + c);
                detail::write_double(out, i * comps + c, sum);
            }
        }
        rOut.AddPointData(rName, std::move(out));
    }

    void Regions(Mesh& rOut, WrapResult& rResult) const {
        std::int64_t dropped = 0;
        for (std::size_t r = 0; r < mrIn.NumRegions(); ++r) {
            const Region& r_region = mrIn.Region(r);
            if (r_region.mKind != RegionKind::Cell) {
                ++dropped;
                continue;
            }
            std::vector<std::uint8_t> in(static_cast<std::size_t>(mBase.back()), 0);
            const std::int64_t* p = r_region.Entries();
            for (std::size_t i = 0; i < r_region.NumEntries(); ++i)
                if (p[i] >= 0 && p[i] < mBase.back())
                    in[static_cast<std::size_t>(p[i])] = 1;
            std::vector<std::int64_t> cells;
            for (std::size_t i = 0; i < mCells.size(); ++i)
                if (in[static_cast<std::size_t>(mCells[i].mSourceCell)])
                    cells.push_back(static_cast<std::int64_t>(i));
            NDArray entries(DType::Int64, {cells.size()});
            std::copy(cells.begin(), cells.end(), entries.As<std::int64_t>());
            rOut.AddRegion(Region(r_region.mName, r_region.mKind, r_region.mDim, r_region.mTag,
                                  std::move(entries)));
        }
        if (dropped > 0)
            rResult.mWarnings.push_back(
                std::to_string(dropped) +
                " Point or Side regions were dropped: the wrap has points and edges of its own");
    }

    const Mesh& mrIn;
    const detail::TriangleSoup& mrSoup;
    std::vector<std::int64_t> mBase;  // per block + 1: its first global cell
    std::vector<detail::ClosestPointHit> mCells;
    std::vector<detail::SurfaceProjection> mPoints;
};

std::int64_t wrp_components(const detail::ImplicitSurface& rSurface) {
    detail::UnionFind<std::size_t> parts(rSurface.mPoints.size());
    for (const auto& t : rSurface.mTris) {
        parts.Unite(static_cast<std::size_t>(t[0]), static_cast<std::size_t>(t[1]));
        parts.Unite(static_cast<std::size_t>(t[0]), static_cast<std::size_t>(t[2]));
    }
    std::int64_t out = 0;
    for (std::size_t i = 0; i < rSurface.mPoints.size(); ++i)
        out += parts.Find(i) == i ? 1 : 0;
    return out;
}

Mesh wrp_mesh(const detail::ImplicitSurface& rSurface) {
    NDArray xyz(DType::Float64, {rSurface.mPoints.size(), std::size_t{3}});
    for (std::size_t i = 0; i < rSurface.mPoints.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            xyz.As<double>()[3 * i + k] = rSurface.mPoints[i][k];
    NDArray conn(DType::Int64, {rSurface.mTris.size(), std::size_t{3}});
    for (std::size_t t = 0; t < rSurface.mTris.size(); ++t)
        for (std::size_t k = 0; k < 3; ++k)
            conn.As<std::int64_t>()[3 * t + k] = rSurface.mTris[t][k];
    Mesh out;
    out.AssignPoints(std::move(xyz));
    out.AddCellBlock("triangle", std::move(conn));
    return out;
}

}  // namespace

WrapResult wrap(const Mesh& rMesh, const WrapOptions& rOptions) {
    wrp_check(rOptions);
    const detail::ImplicitInput input(rMesh, kWrpPrefix);
    const double diagonal = input.Diagonal();
    if (!(diagonal > 0.0))
        wrp_fail("the surface has no extent");
    if (input.Skin().mFromVolume && (rOptions.mTransferData || rOptions.mLocal))
        wrp_fail(std::string(rOptions.mLocal ? "local" : "transfer_data") +
                 " needs a surface mesh: use extract_surface first");
    const double unit = rOptions.mRelative ? diagonal : 1.0;
    detail::ImplicitOptions engine;
    engine.mCellSize = rOptions.mCellSize * unit;
    engine.mOffset = rOptions.mOffset * unit;
    engine.mClose = rOptions.mCloseGaps * unit;
    engine.mIsovalue = rOptions.mIsovalue;
    engine.mProject = rOptions.mProject;
    engine.mSharp = rOptions.mSharpEdges;
    engine.mFeatureAngle = rOptions.mFeatureAngle;
    engine.mMaxCells = rOptions.mMaxCells;
    const double cell = engine.mCellSize, offset = engine.mOffset;
    if (cell > 0.5 * diagonal)
        wrp_fail("cell_size must be at most half of the bounding-box diagonal");
    if (detail::implicit_surface_rings(engine) > 64.0)
        wrp_fail(engine.mClose > 0.0
                     ? "offset and half of close_gaps must together be at most 63 times cell_size"
                     : "offset must be at most 63 times cell_size");
    if (rOptions.mLocal)
        return detail::wrap_local(rMesh, rOptions, engine);
    const detail::ImplicitSurface surface = detail::implicit_surface(input, engine, kWrpPrefix);

    WrapResult out;
    out.mCounts = {{"num_points", static_cast<std::int64_t>(surface.mPoints.size())},
                   {"num_faces", static_cast<std::int64_t>(surface.mTris.size())},
                   {"num_components", wrp_components(surface)},
                   {"num_projected", surface.mNumProjected},
                   {"num_projection_refused", surface.mNumProjectionRefused},
                   {"num_lattice_cells", surface.mNumLatticeCells}};
    if (rOptions.mSharpEdges)
        out.mCounts.emplace_back("num_feature_points", surface.mNumFeaturePoints);
    out.mUnchanged = false;
    out.mDefectsRemain = surface.mPoints.empty();
    if (surface.mPoints.empty())
        out.mWarnings.emplace_back(
            "the surface encloses nothing at this isovalue; give an offset to wrap an open sheet");
    if (offset > 0.0 && offset < cell)
        out.mWarnings.emplace_back(
            "the offset is smaller than cell_size: thin parts of the wrap can be missed");
    if (engine.mClose > 0.0 && engine.mClose < 2.0 * cell)
        out.mWarnings.emplace_back(
            "close_gaps is smaller than two cells: gaps can stay open in places");
    out.mMesh = wrp_mesh(surface);
    if (rOptions.mTransferData)
        WrpTransfer(rMesh, input, surface).Apply(offset + cell, out.mMesh, out);
    return out;
}

}  // namespace meshioplusplus
