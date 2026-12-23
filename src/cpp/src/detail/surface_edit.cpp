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
// The editable surface behind the repair operations; see surface_edit.hpp.

// System includes
#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "bounding_box_utils.hpp"
#include "surface_edit.hpp"

namespace meshioplusplus::detail {

namespace {

NDArray sed_int64(const std::vector<std::int64_t>& rValues) {
    NDArray a = NDArray::Uninit(DType::Int64, {rValues.size()});
    std::copy(rValues.begin(), rValues.end(), a.As<std::int64_t>());
    return a;
}

std::size_t sed_rows(const NDArray& rA) {
    return rA.Shape().empty() ? 0 : rA.Shape()[0];
}

}  // namespace

NDArray identity_map(std::size_t N) {
    NDArray a = NDArray::Uninit(DType::Int64, {N});
    std::int64_t* p = a.As<std::int64_t>();
    for (std::size_t i = 0; i < N; ++i)
        p[i] = static_cast<std::int64_t>(i);
    return a;
}

SurfaceEdit::SurfaceEdit(const Mesh& rMesh, const char* pOp, SurfaceFaces Faces)
    : mpMesh(&rMesh), mOp(pOp), mNumIn(rMesh.NumPoints()), mDim(rMesh.PointDim()) {
    const NDArray& points = rMesh.Points();
    mXyz.resize(mNumIn);
    parallel_for_bw(mNumIn, [&](std::size_t i) {
        mXyz[i] = read_point(points, mDim, static_cast<std::int64_t>(i));
    });
    for (const Vec3& r_p : mXyz)
        if (!std::isfinite(r_p[0]) || !std::isfinite(r_p[1]) || !std::isfinite(r_p[2]))
            throw std::invalid_argument("meshio++: " + mOp +
                                        ": the mesh has a coordinate that is not finite");
    if (mNumIn > 0)
        mDiagonal = BoundingBoxUtils::Diagonal(BoundingBoxUtils::FromPoints(mXyz));
    mMoved.assign(mNumIn, 0);
    mCopyOf.assign(mNumIn, -1);
    mInto.resize(mNumIn);
    for (std::size_t i = 0; i < mNumIn; ++i)
        mInto[i] = static_cast<std::int64_t>(i);

    mBlockBase.push_back(0);
    std::vector<std::int64_t> ring;
    for (const auto cb : rMesh.CellRange()) {
        const std::string& type = cb.Type();
        const std::int64_t base = mBlockBase.back();
        mBlockBase.push_back(base + static_cast<std::int64_t>(cb.NumCells()));
        const CellType ct = cell_type_from_name(type);
        const bool polygon = !cb.IsPolyhedron() && type.starts_with("polygon");
        if (cb.IsPolyhedron() || (!polygon && cell_type_dimension(ct) != 2)) {
            mBlockIsSurface.push_back(0);
            continue;
        }
        if (!polygon && ct != CellType::Triangle && ct != CellType::Quad)
            throw std::invalid_argument("meshio++: " + mOp +
                                        ": cannot work on higher-order cells '" + type +
                                        "'; run convert_cells(mode=\"linearize\") first");
        mBlockIsSurface.push_back(1);
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            const std::size_t n = cb.IsRagged() ? cb.RowSize(c) : cb.NodesPerCell();
            ring.resize(n);
            for (std::size_t k = 0; k < n; ++k)
                ring[k] = cb.IsRagged() ? cb.Row(c)[k] : read_int(cb.Conn(), c * n + k);
            for (const std::int64_t v : ring)
                if (v < 0 || static_cast<std::size_t>(v) >= mNumIn)
                    throw std::invalid_argument("meshio++: " + mOp + ": a cell names point " +
                                                std::to_string(v) + " but the mesh has " +
                                                std::to_string(mNumIn) + " points");
            const std::int64_t cell = base + static_cast<std::int64_t>(c);
            if (Faces == SurfaceFaces::Triangles && n > 3) {
                for (std::size_t k = 1; k + 1 < n; ++k)
                    AddTriangle(ring[0], ring[k], ring[k + 1], cell);
                continue;
            }
            mBegin.push_back(mNodes.size());
            mSize.push_back(n);
            mNodes.insert(mNodes.end(), ring.begin(), ring.end());
            mCell.push_back(cell);
            mDonor.push_back(-1);
            mAlive.push_back(1);
        }
    }
}

SurfaceRings SurfaceEdit::Rings() const {
    SurfaceRings out;
    out.mNodes.reserve(mNodes.size());
    out.mStart.reserve(NumFaces() + 1);
    out.mCell.reserve(NumFaces());
    for (std::size_t f = 0; f < NumFaces(); ++f) {
        if (!mAlive[f])
            continue;
        const std::int64_t* ring = mNodes.data() + mBegin[f];
        out.mNodes.insert(out.mNodes.end(), ring, ring + mSize[f]);
        out.mStart.push_back(static_cast<std::int64_t>(out.mNodes.size()));
        out.mCell.push_back(static_cast<std::int64_t>(f));
    }
    return out;
}

void SurfaceEdit::LogBlend(std::int64_t P, const Sources& rSources) {
    mBlends.push_back({P, mBlendSource.size(), rSources.size()});
    for (const auto& [source, weight] : rSources) {
        mBlendSource.push_back(source);
        mBlendWeight.push_back(weight);
    }
}

std::int64_t SurfaceEdit::AddPoint(const Vec3& rXyz, const Sources& rSources) {
    const auto id = static_cast<std::int64_t>(mXyz.size());
    mXyz.push_back(rXyz);
    mMoved.push_back(1);
    mInto.push_back(id);
    std::int64_t copy_of = -1;
    if (rSources.size() == 1) {
        copy_of = rSources[0].first;
        if (copy_of >= static_cast<std::int64_t>(mNumIn))
            copy_of = mCopyOf[static_cast<std::size_t>(copy_of)];
    }
    mCopyOf.push_back(copy_of);
    LogBlend(id, rSources);
    return id;
}

void SurfaceEdit::MovePoint(std::int64_t P, const Vec3& rXyz, const Sources& rSources) {
    mXyz[static_cast<std::size_t>(P)] = rXyz;
    mMoved[static_cast<std::size_t>(P)] = 1;
    LogBlend(P, rSources);
}

void SurfaceEdit::MergePoint(std::int64_t P, std::int64_t Into) {
    mInto[static_cast<std::size_t>(P)] = Into;
}

std::int64_t SurfaceEdit::Survivor(std::int64_t P) const {
    while (mInto[static_cast<std::size_t>(P)] != P)
        P = mInto[static_cast<std::size_t>(P)];
    return P;
}

std::int64_t SurfaceEdit::AddTriangle(std::int64_t A, std::int64_t B, std::int64_t C,
                                      std::int64_t Cell, std::int64_t Donor) {
    mBegin.push_back(mNodes.size());
    mSize.push_back(3);
    mNodes.insert(mNodes.end(), {A, B, C});
    mCell.push_back(Cell);
    mDonor.push_back(Donor);
    mAlive.push_back(1);
    return static_cast<std::int64_t>(mCell.size()) - 1;
}

void SurfaceEdit::SetRing(std::int64_t F, const std::vector<std::int64_t>& rRing) {
    const auto f = static_cast<std::size_t>(F);
    if (rRing.size() > mSize[f]) {
        mBegin[f] = mNodes.size();
        mNodes.insert(mNodes.end(), rRing.begin(), rRing.end());
    } else {
        std::copy(rRing.begin(), rRing.end(),
                  mNodes.begin() + static_cast<std::ptrdiff_t>(mBegin[f]));
    }
    mSize[f] = rRing.size();
}

std::vector<RepairSkipped> SurfaceEdit::PassedThrough() const {
    std::vector<RepairSkipped> out;
    std::size_t b = 0;
    for (const auto cb : mpMesh->CellRange()) {
        if (!mBlockIsSurface[b] && cb.NumCells() > 0)
            out.push_back({std::to_string(cb.NumCells()) + " " + std::string(cb.Type()) + " cells",
                           "not a surface cell: passed through"});
        ++b;
    }
    return out;
}

void SurfaceEdit::EmitUnchanged(RepairStepResult& rResult) const {
    rResult.mMesh = clone_mesh(*mpMesh);
    rResult.mPointMap = identity_map(mNumIn);
    rResult.mCellMaps.clear();
    for (const auto cb : mpMesh->CellRange())
        rResult.mCellMaps.push_back(identity_map(cb.NumCells()));
    rResult.mUnchanged = true;
}

// One point data array of the output: the input's rows, the logged blends in
// order, then the rows of the surviving points.
NDArray SurfaceEdit::EmitPointData(const NDArray& rArray,
                                   const std::vector<std::int64_t>& rKept) const {
    const std::size_t row_bytes = mNumIn == 0 ? 0 : rArray.Nbytes() / mNumIn;
    const std::size_t comps = mNumIn == 0 ? 0 : rArray.Size() / mNumIn;
    std::vector<std::size_t> shape = rArray.Shape();
    shape[0] = mXyz.size();
    NDArray all(rArray.Dtype(), shape);
    if (rArray.Nbytes() > 0)
        std::memcpy(all.Data(), rArray.Data(), rArray.Nbytes());
    const bool blend = is_float_dtype(rArray.Dtype());
    std::vector<double> row(comps);
    for (const Blend& r_b : mBlends) {
        std::size_t heaviest = r_b.mFirst;
        for (std::size_t k = r_b.mFirst + 1; k < r_b.mFirst + r_b.mCount; ++k)
            if (mBlendWeight[k] > mBlendWeight[heaviest])
                heaviest = k;
        const auto to = static_cast<std::size_t>(r_b.mPoint);
        if (!blend || r_b.mCount == 1) {
            std::memmove(all.Data() + to * row_bytes,
                         all.Data() + static_cast<std::size_t>(mBlendSource[heaviest]) * row_bytes,
                         row_bytes);
            continue;
        }
        std::fill(row.begin(), row.end(), 0.0);
        for (std::size_t k = r_b.mFirst; k < r_b.mFirst + r_b.mCount; ++k)
            for (std::size_t c = 0; c < comps; ++c)
                row[c] += mBlendWeight[k] *
                          read_double(all, static_cast<std::size_t>(mBlendSource[k]) * comps + c);
        for (std::size_t c = 0; c < comps; ++c)
            write_double(all, to * comps + c, row[c]);
    }
    if (rKept.size() == mXyz.size())
        return all;
    shape[0] = rKept.size();
    NDArray out(rArray.Dtype(), shape);
    parallel_for_bw(rKept.size(), [&](std::size_t i) {
        std::memcpy(out.Data() + i * row_bytes,
                    all.Data() + static_cast<std::size_t>(rKept[i]) * row_bytes, row_bytes);
    });
    return out;
}

std::vector<std::uint8_t> SurfaceEdit::Orphans() const {
    std::vector<std::uint8_t> out(mXyz.size(), 0);
    for (std::size_t f = 0; f < NumFaces(); ++f)
        if (!mAlive[f])
            for (std::size_t k = 0; k < mSize[f]; ++k)
                out[static_cast<std::size_t>(mNodes[mBegin[f] + k])] = 1;
    for (std::size_t f = 0; f < NumFaces(); ++f)
        if (mAlive[f])
            for (std::size_t k = 0; k < mSize[f]; ++k)
                out[static_cast<std::size_t>(mNodes[mBegin[f] + k])] = 0;
    std::size_t b = 0;
    for (const auto cb : mpMesh->CellRange()) {
        if (mBlockIsSurface[b++])
            continue;
        const auto use = [&](std::int64_t P) {
            if (P >= 0 && static_cast<std::size_t>(P) < mNumIn)
                out[static_cast<std::size_t>(Survivor(P))] = 0;
        };
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            if (cb.IsPolyhedron()) {
                for (std::size_t f = 0; f < cb.NumFaces(c); ++f)
                    for (std::size_t k = 0; k < cb.Face(c, f).second; ++k)
                        use(cb.Face(c, f).first[k]);
            } else if (cb.IsRagged()) {
                for (std::size_t k = 0; k < cb.RowSize(c); ++k)
                    use(cb.Row(c)[k]);
            } else {
                for (std::size_t k = 0; k < cb.NodesPerCell(); ++k)
                    use(read_int(cb.Conn(), c * cb.NodesPerCell() + k));
            }
        }
    }
    return out;
}

void SurfaceEdit::Emit(const SurfaceEmitOptions& rOptions, RepairStepResult& rResult) const {
    const Mesh& r_in = *mpMesh;
    rResult.mUnchanged = false;
    Mesh out;

    // --- points ---------------------------------------------------------------
    std::vector<std::int64_t> kept;
    std::vector<std::int64_t> number(mXyz.size(), -1);
    const std::vector<std::uint8_t> orphan =
        rOptions.mDropOrphans ? Orphans() : std::vector<std::uint8_t>(mXyz.size(), 0);
    for (std::size_t i = 0; i < mXyz.size(); ++i)
        if (mInto[i] == static_cast<std::int64_t>(i) && !orphan[i]) {
            number[i] = static_cast<std::int64_t>(kept.size());
            kept.push_back(static_cast<std::int64_t>(i));
        }
    for (std::size_t i = 0; i < mXyz.size(); ++i)
        if (number[i] < 0)
            number[i] = number[static_cast<std::size_t>(Survivor(static_cast<std::int64_t>(i)))];
    const NDArray& points = r_in.Points();
    {
        NDArray pts = NDArray::Uninit(points.Dtype(), {kept.size(), mDim});
        dispatch_dtype(points.Dtype(), [&]<class T>() {
            const T* src = points.As<T>();
            T* dst = pts.As<T>();
            parallel_for_bw(kept.size(), [&](std::size_t i) {
                const auto from = static_cast<std::size_t>(kept[i]);
                for (std::size_t d = 0; d < mDim; ++d)
                    dst[i * mDim + d] =
                        mMoved[from] ? static_cast<T>(mXyz[from][d]) : src[from * mDim + d];
            });
        });
        out.AssignPoints(std::move(pts));
    }
    rResult.mPointMap =
        sed_int64({number.begin(), number.begin() + static_cast<std::ptrdiff_t>(mNumIn)});

    // --- faces, by input cell and then in the order they were made --------------
    const auto num_cells = static_cast<std::size_t>(mBlockBase.back());
    std::vector<std::size_t> cell_start(num_cells + 1, 0);
    std::vector<std::int64_t> made;
    for (std::size_t f = 0; f < NumFaces(); ++f) {
        if (!mAlive[f])
            continue;
        if (mCell[f] >= 0)
            ++cell_start[static_cast<std::size_t>(mCell[f]) + 1];
        else
            made.push_back(static_cast<std::int64_t>(f));
    }
    for (std::size_t c = 0; c < num_cells; ++c)
        cell_start[c + 1] += cell_start[c];
    std::vector<std::int64_t> order(cell_start[num_cells]);
    {
        std::vector<std::size_t> at(cell_start.begin(), cell_start.end() - 1);
        for (std::size_t f = 0; f < NumFaces(); ++f)
            if (mAlive[f] && mCell[f] >= 0)
                order[at[static_cast<std::size_t>(mCell[f])]++] = static_cast<std::int64_t>(f);
    }

    // Per output block, the input cell of each row; empty for an untouched block.
    std::vector<std::vector<std::int64_t>> row_cell(mBlockIsSurface.size());
    rResult.mCellMaps.clear();
    std::size_t b = 0;
    for (const auto cb : r_in.CellRange()) {
        const std::string& type = cb.Type();
        const std::size_t nc = cb.NumCells();
        const auto base = static_cast<std::size_t>(mBlockBase[b]);
        if (!mBlockIsSurface[b]) {
            rResult.mCellMaps.push_back(identity_map(nc));
            const auto renumber = [&](std::int64_t V) {
                return V >= 0 && static_cast<std::size_t>(V) < mNumIn
                           ? number[static_cast<std::size_t>(V)]
                           : V;
            };
            if (cb.IsPolyhedron()) {
                std::vector<std::vector<std::vector<std::int64_t>>> cells(nc);
                for (std::size_t c = 0; c < nc; ++c) {
                    cells[c].resize(cb.NumFaces(c));
                    for (std::size_t f = 0; f < cells[c].size(); ++f) {
                        const auto face = cb.Face(c, f);
                        for (std::size_t k = 0; k < face.second; ++k)
                            cells[c][f].push_back(renumber(face.first[k]));
                    }
                }
                out.AddPolyhedronBlock(type, cells);
            } else if (cb.IsRagged()) {
                std::vector<std::vector<std::int64_t>> rows(nc);
                for (std::size_t c = 0; c < nc; ++c)
                    for (std::size_t k = 0; k < cb.RowSize(c); ++k)
                        rows[c].push_back(renumber(cb.Row(c)[k]));
                out.AddPolygonBlock(type, rows);
            } else {
                NDArray conn = data_owned_copy(cb.Conn());
                parallel_for_bw(conn.Size(), [&](std::size_t i) {
                    const std::int64_t v = read_int(conn, i);
                    const std::int64_t to = renumber(v);
                    if (to != v)
                        write_int(conn, i, to);
                });
                out.AddCellBlock(type, std::move(conn));
            }
            ++b;
            continue;
        }
        const std::size_t first = cell_start[base], last = cell_start[base + nc];
        std::vector<std::int64_t> map(nc, -1);
        row_cell[b].resize(last - first);
        std::size_t npc = cb.IsRagged() ? 0 : cb.NodesPerCell();
        bool triangles = true, same_size = !cb.IsRagged();
        for (std::size_t i = first; i < last; ++i) {
            const auto f = static_cast<std::size_t>(order[i]);
            const auto local = static_cast<std::size_t>(mCell[f]) - base;
            row_cell[b][i - first] = static_cast<std::int64_t>(local);
            if (map[local] < 0)
                map[local] = static_cast<std::int64_t>(i - first);
            triangles = triangles && mSize[f] == 3;
            same_size = same_size && mSize[f] == npc;
        }
        if (!same_size && triangles && last > first) {
            npc = 3;
            same_size = true;
        }
        if (same_size) {
            NDArray conn = NDArray::Uninit(DType::Int64, {last - first, npc});
            std::int64_t* dst = conn.As<std::int64_t>();
            parallel_for_bw(last - first, [&](std::size_t i) {
                const auto f = static_cast<std::size_t>(order[first + i]);
                for (std::size_t k = 0; k < npc; ++k)
                    dst[i * npc + k] = number[static_cast<std::size_t>(mNodes[mBegin[f] + k])];
            });
            const bool keep_type = !cb.IsRagged() && npc == cb.NodesPerCell();
            out.AddCellBlock(keep_type ? type : std::string("triangle"), std::move(conn));
        } else {
            std::vector<std::int64_t> flat, offsets{0};
            for (std::size_t i = first; i < last; ++i) {
                const auto f = static_cast<std::size_t>(order[i]);
                for (std::size_t k = 0; k < mSize[f]; ++k)
                    flat.push_back(number[static_cast<std::size_t>(mNodes[mBegin[f] + k])]);
                offsets.push_back(static_cast<std::int64_t>(flat.size()));
            }
            out.AddPolygonBlock(type.starts_with("polygon") ? type : std::string("polygon"),
                                std::move(flat), std::move(offsets));
        }
        rResult.mCellMaps.push_back(sed_int64(map));
        ++b;
    }
    const std::size_t num_blocks = mBlockIsSurface.size();
    if (!made.empty()) {
        NDArray conn = NDArray::Uninit(DType::Int64, {made.size(), std::size_t{3}});
        std::int64_t* dst = conn.As<std::int64_t>();
        for (const std::int64_t f : made)
            for (std::size_t k = 0; k < 3; ++k)
                *dst++ = number[static_cast<std::size_t>(Ring(f)[k])];
        out.AddCellBlock("triangle", std::move(conn));
    }

    // --- cell data ----------------------------------------------------------------
    const auto block_rows = [&](std::size_t Block) {
        return static_cast<std::size_t>(mBlockBase[Block + 1] - mBlockBase[Block]);
    };
    for (const std::string& r_name : r_in.CellDataNames()) {
        const std::size_t have = r_in.CellDataNumBlocks(r_name);
        std::vector<NDArray> blocks;
        for (std::size_t k = 0; k < have; ++k) {
            const NDArray& a = r_in.CellData(r_name, k);
            if (k >= num_blocks || !mBlockIsSurface[k] || sed_rows(a) != block_rows(k) ||
                block_rows(k) == 0) {
                blocks.push_back(data_owned_copy(a));
                continue;
            }
            const std::size_t bytes = a.Nbytes() / block_rows(k);
            std::vector<std::size_t> shape = a.Shape();
            shape[0] = row_cell[k].size();
            NDArray rows(a.Dtype(), shape);
            parallel_for_bw(row_cell[k].size(), [&](std::size_t i) {
                std::memcpy(rows.Data() + i * bytes,
                            a.Data() + static_cast<std::size_t>(row_cell[k][i]) * bytes, bytes);
            });
            blocks.push_back(std::move(rows));
        }
        if (!made.empty() && have == num_blocks && have > 0) {
            const NDArray& a = r_in.CellData(r_name, 0);
            std::vector<std::size_t> shape = a.Shape();
            if (shape.empty())
                shape.push_back(0);
            shape[0] = made.size();
            NDArray rows(a.Dtype(), shape);
            const std::size_t comps = rows.Size() / made.size();
            for (std::size_t i = 0; i < made.size(); ++i) {
                if (r_name == kRepairCreatedName) {
                    for (std::size_t c = 0; c < comps; ++c)
                        write_double(rows, i * comps + c, 1.0);
                    continue;
                }
                const std::int64_t donor = mDonor[static_cast<std::size_t>(made[i])];
                if (is_float_dtype(a.Dtype()) && (!rOptions.mDonorData || donor < 0)) {
                    for (std::size_t c = 0; c < comps; ++c)
                        write_double(rows, i * comps + c, rOptions.mFillValue);
                    continue;
                }
                if (donor < 0)
                    continue;
                const auto at = static_cast<std::size_t>(
                    std::upper_bound(mBlockBase.begin(), mBlockBase.end(), donor) -
                    mBlockBase.begin() - 1);
                const NDArray& from = r_in.CellData(r_name, at);
                if (sed_rows(from) != block_rows(at) || from.Dtype() != a.Dtype() ||
                    from.Size() / block_rows(at) != comps)
                    continue;
                const std::size_t bytes = from.Nbytes() / block_rows(at);
                std::memcpy(rows.Data() + i * bytes,
                            from.Data() + static_cast<std::size_t>(donor - mBlockBase[at]) * bytes,
                            bytes);
            }
            blocks.push_back(std::move(rows));
        }
        out.AddCellData(r_name, std::move(blocks));
    }
    const auto add_cell_array = [&](const char* pName, DType Type, auto&& value) {
        std::vector<NDArray> blocks;
        for (std::size_t k = 0; k < out.NumCellBlocks(); ++k) {
            const std::size_t rows = out.Cells(k).NumCells();
            NDArray a(Type, {rows});
            for (std::size_t i = 0; i < rows; ++i)
                write_int(a, i, value(k, i));
            blocks.push_back(std::move(a));
        }
        out.AddCellData(pName, std::move(blocks));
    };
    if (!made.empty() && !r_in.HasCellData(kRepairCreatedName))
        add_cell_array(kRepairCreatedName, DType::Int8, [&](std::size_t Block, std::size_t) {
            return static_cast<std::int64_t>(Block == num_blocks);
        });
    if (rOptions.mRecordParentIds)
        add_cell_array(kRepairParentCellName, DType::Int64, [&](std::size_t Block, std::size_t I) {
            if (Block >= num_blocks)
                return std::int64_t{-1};
            return mBlockBase[Block] +
                   (mBlockIsSurface[Block] ? row_cell[Block][I] : static_cast<std::int64_t>(I));
        });

    // --- point data and the rest ------------------------------------------------------
    for (const std::string& r_name : r_in.PointDataNames()) {
        const NDArray& a = r_in.PointData(r_name);
        out.AddPointData(r_name, sed_rows(a) == mNumIn && mNumIn > 0 ? EmitPointData(a, kept)
                                                                     : data_owned_copy(a));
    }
    if (rOptions.mRecordParentIds) {
        std::vector<std::int64_t> source(kept.size());
        for (std::size_t i = 0; i < kept.size(); ++i)
            source[i] = kept[i] < static_cast<std::int64_t>(mNumIn)
                            ? kept[i]
                            : mCopyOf[static_cast<std::size_t>(kept[i])];
        out.AddPointData(kRepairSourcePointName, sed_int64(source));
    }
    for (const std::string& r_name : r_in.FieldDataNames())
        out.AddFieldData(r_name, data_owned_copy(r_in.FieldData(r_name)));

    // --- regions ------------------------------------------------------------------------
    RegionRemap remap;
    remap.pPointMap = &rResult.mPointMap;
    remap.mCellMapKind = CellMapKind::FirstChild;
    remap.pCellMaps = &rResult.mCellMaps;
    remap.mOpName = mOp;
    remap_regions(r_in, out, remap);
    std::vector<Region> changed;
    for (std::size_t i = 0; i < out.NumRegions(); ++i) {
        const Region& r = out.Region(i);
        const std::int64_t* p = r.Entries();
        if (r.mKind != RegionKind::Point)
            continue;
        std::vector<std::int64_t> entries(p, p + r.NumEntries());
        const std::size_t before = entries.size();
        for (std::size_t q = mNumIn; q < mXyz.size(); ++q)
            if (mCopyOf[q] >= 0 && mInto[q] == static_cast<std::int64_t>(q) &&
                std::binary_search(entries.begin(),
                                   entries.begin() + static_cast<std::ptrdiff_t>(before),
                                   number[static_cast<std::size_t>(mCopyOf[q])]))
                entries.push_back(number[q]);
        if (entries.size() == before)
            continue;
        changed.emplace_back(r.mName, r.mKind, r.mDim, r.mTag, sed_int64(entries));
    }
    std::int64_t made_base = 0;
    for (std::size_t k = 0; k < num_blocks; ++k)
        made_base += static_cast<std::int64_t>(out.Cells(k).NumCells());
    if (rOptions.mDonorData && !made.empty())
        for (std::size_t i = 0; i < r_in.NumRegions(); ++i) {
            const Region& r_from = r_in.Region(i);
            if (r_from.mKind != RegionKind::Cell)
                continue;
            const std::int64_t* p = r_from.Entries();
            std::vector<std::int64_t> members(p, p + r_from.NumEntries()), entries;
            std::sort(members.begin(), members.end());
            for (std::size_t k = 0; k < out.NumRegions(); ++k)
                if (const Region& r = out.Region(k);
                    r.mKind == RegionKind::Cell && r.mName == r_from.mName)
                    entries.assign(r.Entries(), r.Entries() + r.NumEntries());
            const std::size_t before = entries.size();
            for (std::size_t k = 0; k < made.size(); ++k)
                if (std::binary_search(members.begin(), members.end(),
                                       mDonor[static_cast<std::size_t>(made[k])]))
                    entries.push_back(made_base + static_cast<std::int64_t>(k));
            if (entries.size() > before)
                changed.emplace_back(r_from.mName, r_from.mKind, r_from.mDim, r_from.mTag,
                                     sed_int64(entries));
        }
    if (!rOptions.mRegionForNewCells.empty() && !made.empty()) {
        const std::int64_t base = made_base;
        Region region(rOptions.mRegionForNewCells, RegionKind::Cell, 2, -1, NDArray());
        std::vector<std::int64_t> entries;
        for (std::size_t i = 0; i < out.NumRegions(); ++i) {
            const Region& r = out.Region(i);
            if (r.mKind != RegionKind::Cell || r.mName != rOptions.mRegionForNewCells)
                continue;
            region.mDim = r.mDim;
            region.mTag = r.mTag;
            const std::int64_t* p = r.Entries();
            entries.assign(p, p + r.NumEntries());
            break;
        }
        for (std::size_t k = 0; k < made.size(); ++k)
            entries.push_back(base + static_cast<std::int64_t>(k));
        region.mEntries = sed_int64(entries);
        changed.push_back(std::move(region));
    }
    for (Region& r : changed)
        out.AddRegion(std::move(r));
    for (std::size_t i = 0; i < r_in.NumPropertySets(); ++i)
        out.AddPropertySet(r_in.GetPropertySet(i));
    rResult.mMesh = std::move(out);
}

}  // namespace meshioplusplus::detail
