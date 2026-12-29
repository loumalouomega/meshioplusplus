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
#include <cstring>
#include <utility>

// Project includes
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/ragged_csr.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "mesh_edit.hpp"
#include "typed_view.hpp"

namespace meshioplusplus::detail {

namespace {

NDArray medit_int64(const std::vector<std::int64_t>& rV, std::vector<std::size_t> Shape) {
    NDArray a = NDArray::Uninit(DType::Int64, std::move(Shape));
    if (!rV.empty())
        std::memcpy(a.Data(), rV.data(), rV.size() * sizeof(std::int64_t));
    return a;
}

/// Per output cell (block-major), the global input cell it comes from.
std::vector<std::int64_t> medit_parents(const Mesh& rMesh, const std::vector<EditBlock>& rBlocks) {
    const std::vector<std::int64_t> bases = block_bases(rMesh);
    std::vector<std::int64_t> parents;
    for (const EditBlock& b : rBlocks) {
        const std::int64_t base = bases[b.mParentBlock];
        if (b.mVerbatim) {
            for (std::int64_t c = base; c < bases[b.mParentBlock + 1]; ++c)
                parents.push_back(c);
        } else {
            for (const std::int64_t p : b.mParents)
                parents.push_back(base + p);
        }
    }
    return parents;
}

void medit_regions(const Mesh& rMesh, const std::vector<std::int64_t>& rPointRegion,
                   const std::vector<EditBlock>& rBlocks, const EditSideMap& rSides,
                   const std::string& rOp, Mesh& rOut) {
    if (rMesh.NumRegions() == 0)
        return;
    const std::vector<std::int64_t> parents = medit_parents(rMesh, rBlocks);
    const auto total = static_cast<std::size_t>(total_cells(block_bases(rMesh)));
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        const Int64View entries(region.mEntries);
        std::vector<std::int64_t> out;
        if (region.mKind == RegionKind::Side) {
            std::size_t lost = 0;
            for (std::size_t e = 0; e < region.NumEntries(); ++e) {
                const std::size_t before = out.size();
                rSides(entries[2 * e], entries[2 * e + 1], out);
                lost += out.size() == before ? 1U : 0U;
            }
            if (lost > 0)
                log::warn("{}: side region '{}' loses {} facet(s) that are gone", rOp, region.mName,
                          lost);
        } else {
            const bool points = region.mKind == RegionKind::Point;
            std::vector<std::uint8_t> in(points ? rMesh.NumPoints() : total, 0);
            for (std::size_t e = 0; e < region.NumEntries(); ++e)
                if (entries[e] >= 0 && static_cast<std::size_t>(entries[e]) < in.size())
                    in[static_cast<std::size_t>(entries[e])] = 1;
            const std::vector<std::int64_t>& from = points ? rPointRegion : parents;
            for (std::size_t i = 0; i < from.size(); ++i)
                if (from[i] >= 0 && in[static_cast<std::size_t>(from[i])])
                    out.push_back(static_cast<std::int64_t>(i));
        }
        mesh_edit_add_region(region, region.mKind, out, rOut);
    }
}

}  // namespace

void mesh_edit_add_region(const Region& rFrom, RegionKind Kind,
                          const std::vector<std::int64_t>& rEntries, Mesh& rOut) {
    if (rEntries.empty() && rFrom.NumEntries() > 0)
        return;
    std::vector<std::size_t> shape;
    if (Kind == RegionKind::Side)
        shape = {rEntries.size() / 2, 2};
    else
        shape = {rEntries.size()};
    rOut.AddRegion(
        Region(rFrom.mName, Kind, rFrom.mDim, rFrom.mTag, medit_int64(rEntries, std::move(shape))));
}

std::int64_t mesh_edit_local_facet(CellType Solid, std::vector<int> Corners) {
    std::sort(Corners.begin(), Corners.end());
    const auto& faces = cell_faces(Solid);
    for (std::size_t f = 0; f < faces.size(); ++f) {
        std::vector<int> have(faces[f].mNodes.begin(),
                              faces[f].mNodes.begin() + faces[f].mNumCorners);
        std::sort(have.begin(), have.end());
        if (have == Corners)
            return static_cast<std::int64_t>(f);
    }
    return -1;
}

std::vector<double> mesh_edit_points(const Mesh& rMesh) {
    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t used = std::min<std::size_t>(dim, 3);
    const DoubleView p(rMesh.Points());
    std::vector<double> x(3 * n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t d = 0; d < used; ++d)
            x[3 * i + d] = p[dim * i + d];
    return x;
}

Mesh mesh_edit_build(const Mesh& rMesh, const std::vector<double>& rX,
                     const std::vector<std::int64_t>& rPointSource,
                     const std::vector<std::int64_t>& rPointRegion,
                     const std::vector<EditBlock>& rBlocks, const EditSideMap& rSides,
                     const std::string& rOp) {
    Mesh out;
    const std::size_t n = rPointSource.size();
    {
        const std::size_t dim = rMesh.PointDim();
        const DType in = rMesh.Points().Dtype();
        const DType dtype = in == DType::Float32 ? in : DType::Float64;
        NDArray points = NDArray::Uninit(dtype, {n, dim});
        DoubleSink sink(points, 0, n * dim);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t d = 0; d < dim; ++d)
                sink.Data()[dim * i + d] = d < 3 ? rX[3 * i + d] : 0.0;
        sink.Commit();
        out.AssignPoints(std::move(points));
    }
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        out.AddPointData(name, rows(a) == rMesh.NumPoints() ? subset_gather_rows(a, rPointSource)
                                                            : data_owned_copy(a));
    }
    for (const EditBlock& b : rBlocks) {
        const auto cells = rMesh.Cells(b.mParentBlock);
        if (!b.mVerbatim)
            out.AddCellBlock(b.mType, medit_int64(b.mConn, {b.mParents.size(), b.mNodesPerCell}));
        else if (cells.IsRagged())
            append_ragged_copy(cells, out);
        else
            out.AddCellBlock(std::string(cells.Type()), data_owned_copy(cells.Conn()));
    }
    for (const std::string& name : rMesh.CellDataNames()) {
        const std::size_t have = rMesh.CellDataNumBlocks(name);
        std::vector<NDArray> arrays;
        if (have != rMesh.NumCellBlocks()) {
            for (std::size_t b = 0; b < have; ++b)
                arrays.push_back(data_owned_copy(rMesh.CellData(name, b)));
        } else {
            for (const EditBlock& b : rBlocks) {
                const NDArray& a = rMesh.CellData(name, b.mParentBlock);
                arrays.push_back(b.mVerbatim ? data_owned_copy(a)
                                             : subset_gather_rows(a, b.mParents));
            }
        }
        out.AddCellData(name, std::move(arrays));
    }
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, data_owned_copy(rMesh.FieldData(name)));
    for (std::size_t i = 0; i < rMesh.NumPropertySets(); ++i)
        out.AddPropertySet(rMesh.GetPropertySet(i));
    if (rSides)
        medit_regions(rMesh, rPointRegion, rBlocks, rSides, rOp, out);
    return out;
}

}  // namespace meshioplusplus::detail
