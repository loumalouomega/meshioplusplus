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
// Quadratic boundary layers (roadmap 16.1.3). See boundary_layer_curved.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/bernstein_jacobian.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/typed_view.hpp"
#include "boundary_layer_curved.hpp"

namespace meshioplusplus::detail {

namespace {

/// Point data that carries each output point's surface point through the
/// linear operation.
constexpr const char* kBlcOrigin = "boundary_layer:origin";

using BlcEdge = std::pair<std::int64_t, std::int64_t>;
using BlcFace = std::array<std::int64_t, 4>;

[[noreturn]] void blc_fail(const std::string& rWhy) {
    throw std::invalid_argument("meshio++: boundary_layer: " + rWhy);
}

BlcEdge blc_edge(std::int64_t A, std::int64_t B) {
    return {std::min(A, B), std::max(A, B)};
}

/// The nodes of the surface that are not corners.
struct BlcSurface {
    std::map<BlcEdge, std::int64_t> mMiddle;
    std::map<BlcFace, std::int64_t> mCentre;
    std::vector<std::uint8_t> mOpen;  ///< per point, on an edge of one face
    bool mCentres = false;            ///< quad9: the solids are the full ones
};

/// Read the surface's nodes and make the surface of its corners.
Mesh blc_linear(const Mesh& rSurface, BlcSurface& rOut) {
    const std::size_t np = rSurface.NumPoints();
    Mesh linear;
    linear.AssignPoints(data_owned_copy(rSurface.Points()));
    bool eight = false;
    EdgeUseTable<std::int64_t> uses;
    std::int64_t face = 0;
    for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b) {
        const auto cells = rSurface.Cells(b);
        const std::string& type = cells.Type();
        const std::size_t nc = cells.NumCells();
        const bool tri = type == "triangle6";
        if (type.starts_with("line") || type == "vertex") {
            linear.AddCellBlock(type, data_owned_copy(cells.Conn()));
            continue;
        }
        if (!tri && type != "quad8" && type != "quad9")
            blc_fail("a '" + type +
                     "' block beside quadratic faces: all faces are triangle6, quad8 or quad9, "
                     "or all are linear");
        eight = eight || type == "quad8";
        rOut.mCentres = rOut.mCentres || type == "quad9";
        const std::size_t corners = tri ? 3 : 4;
        const std::size_t n = cells.NodesPerCell();
        const Int64View conn(cells.Conn());
        NDArray low = NDArray::Uninit(DType::Int64, {nc, corners});
        for (std::size_t c = 0; c < nc; ++c, ++face) {
            const auto node = [&](std::size_t I) {
                const std::int64_t p = conn[n * c + I];
                if (p < 0 || static_cast<std::size_t>(p) >= np)
                    blc_fail("a face names a point out of range");
                return p;
            };
            for (std::size_t i = 0; i < corners; ++i) {
                low.As<std::int64_t>()[corners * c + i] = node(i);
                const BlcEdge e = blc_edge(node(i), node((i + 1) % corners));
                const std::int64_t m = node(corners + i);
                if (rOut.mMiddle.emplace(e, m).first->second != m)
                    blc_fail("two faces share an edge but not its middle node");
                uses.Add(e.first, e.second, face);
            }
            if (n == 9) {
                BlcFace key{node(0), node(1), node(2), node(3)};
                std::sort(key.begin(), key.end());
                rOut.mCentre.emplace(key, node(8));
            }
        }
        linear.AddCellBlock(tri ? "triangle" : "quad", std::move(low));
    }
    if (eight && rOut.mCentres)
        blc_fail("quad8 and quad9 faces together: raise or lower one to the other first");
    uses.Build();
    rOut.mOpen.assign(np, 0);
    for (std::size_t e = 0; e < uses.NumEdges(); ++e)
        if (uses.Count(e) == 1) {
            const BlcEdge key = blc_edge(uses.Lo(e), uses.Hi(e));
            for (const std::int64_t p : {key.first, key.second, rOut.mMiddle.at(key)})
                rOut.mOpen[static_cast<std::size_t>(p)] = 1;
        }
    for (const std::string& name : rSurface.CellDataNames()) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b)
            blocks.push_back(data_owned_copy(rSurface.CellData(name, b)));
        linear.AddCellData(name, std::move(blocks));
    }
    for (const std::string& name : rSurface.PointDataNames())
        linear.AddPointData(name, data_owned_copy(rSurface.PointData(name)));
    for (const std::string& name : rSurface.FieldDataNames())
        linear.AddFieldData(name, data_owned_copy(rSurface.FieldData(name)));
    for (std::size_t r = 0; r < rSurface.NumRegions(); ++r)
        linear.AddRegion(rSurface.Region(r));
    NDArray origin = NDArray::Uninit(DType::Int64, {np});
    for (std::size_t p = 0; p < np; ++p)
        origin.As<std::int64_t>()[p] = static_cast<std::int64_t>(p);
    linear.AddPointData(kBlcOrigin, std::move(origin));
    return linear;
}

/// The nodes a quadratic cell adds, each by the corners it lies between, and
/// the cell's type.
struct BlcRaised {
    std::string mType;
    std::vector<std::vector<int>> mBetween;
};

BlcRaised blc_raised(CellType Linear, bool Full) {
    BlcRaised out;
    CellType type = Linear;
    std::size_t nodes = 0;
    const auto is = [&](CellType Raised, std::size_t N) {
        type = Raised;
        nodes = N;
    };
    switch (Linear) {
        case CellType::Triangle:
            is(CellType::Triangle6, 6);
            break;
        case CellType::Quad:
            Full ? is(CellType::Quad9, 9) : is(CellType::Quad8, 8);
            break;
        case CellType::Tetra:
            is(CellType::Tetra10, 10);
            break;
        case CellType::Wedge:
            Full ? is(CellType::Wedge18, 18) : is(CellType::Wedge15, 15);
            break;
        case CellType::Hexahedron:
            Full ? is(CellType::Hexahedron27, 27) : is(CellType::Hexahedron20, 20);
            break;
        default:  // a pyramid
            out.mType = Full ? "pyramid14" : "pyramid13";
            out.mBetween = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {1, 4}, {2, 4}, {3, 4}};
            if (Full)
                out.mBetween.push_back({0, 1, 2, 3});
            return out;
    }
    out.mType = cell_type_name(type);
    const BernsteinElement& e = *bernstein_element(type, nodes);
    for (std::size_t n = e.mNumCorners; n < e.mNumNodes; ++n) {
        out.mBetween.emplace_back();
        for (std::size_t c = 0; c < e.mNumCorners; ++c)
            if (e.Weight(n, c) > 0.0)
                out.mBetween.back().push_back(static_cast<int>(c));
    }
    return out;
}

/// The points of the raised mesh: the linear one's and those added.
class BlcPoints {
public:
    BlcPoints(const Mesh& rLinear, const Mesh& rSurface, const BlcSurface& rNodes)
        : mrNodes(rNodes),
          mSurface(rSurface.Points()),
          mOrigin(rLinear.PointData(kBlcOrigin)),
          mNumLinear(rLinear.NumPoints()) {
        const DoubleView x(rLinear.Points());
        mX.assign(x.Data(), x.Data() + 3 * mNumLinear);
    }
    /// Per point added, the linear mesh's point whose data it takes.
    std::vector<std::int64_t> mFrom;
    std::vector<double> mX;

    std::size_t NumLinear() const { return mNumLinear; }
    /// The surface point a point is a copy of (-1 inside a cell).
    std::int64_t Origin(std::size_t P) const {
        return P < mNumLinear ? mOrigin[P] : mFrom[P - mNumLinear];
    }

    std::int64_t Middle(std::int64_t A, std::int64_t B) {
        const BlcEdge key = blc_edge(A, B);
        const auto found = mEdges.find(key);
        if (found != mEdges.end())
            return found->second;
        const auto on = mrNodes.mMiddle.find(blc_edge(mOrigin[At(A)], mOrigin[At(B)]));
        std::int64_t id = 0;
        if (on == mrNodes.mMiddle.end())
            id = Add(vec3_scale(vec3_add(Point(A), Point(B)), 0.5), mOrigin[At(A)]);
        else
            id = Copy(on->second, {A, B});
        mEdges.emplace(key, id);
        return id;
    }
    std::int64_t Centre(const BlcFace& rCorners) {
        BlcFace key = rCorners;
        std::sort(key.begin(), key.end());
        const auto found = mFaces.find(key);
        if (found != mFaces.end())
            return found->second;
        BlcFace origin{};
        for (std::size_t i = 0; i < 4; ++i)
            origin[i] = mOrigin[At(key[i])];
        std::sort(origin.begin(), origin.end());
        const auto on = mrNodes.mCentre.find(origin);
        std::int64_t id = 0;
        if (on != mrNodes.mCentre.end()) {
            id = Copy(on->second, {rCorners.begin(), rCorners.end()});
        } else {
            // Between the four sides, as a face with eight nodes bends.
            Vec3 x{0.0, 0.0, 0.0};
            std::int64_t from = mOrigin[At(rCorners[0])];
            for (std::size_t i = 0; i < 4; ++i) {
                const std::int64_t m = Middle(rCorners[i], rCorners[(i + 1) % 4]);
                x = vec3_add(
                    x, vec3_sub(vec3_scale(Point(m), 0.5), vec3_scale(Point(rCorners[i]), 0.25)));
                const auto edge = mrNodes.mMiddle.find(
                    blc_edge(mOrigin[At(rCorners[i])], mOrigin[At(rCorners[(i + 1) % 4])]));
                if (edge != mrNodes.mMiddle.end())
                    from = edge->second;
            }
            id = Add(x, from);
        }
        mFaces.emplace(key, id);
        return id;
    }
    /// Halfway between two face centres.
    std::int64_t Inside(std::int64_t A, std::int64_t B) {
        return Add(vec3_scale(vec3_add(Point(A), Point(B)), 0.5), Origin(At(A)));
    }

private:
    const BlcSurface& mrNodes;
    DoubleView mSurface;
    Int64View mOrigin;
    std::size_t mNumLinear;
    std::map<BlcEdge, std::int64_t> mEdges;
    std::map<BlcFace, std::int64_t> mFaces;

    static std::size_t At(std::int64_t P) { return static_cast<std::size_t>(P); }
    Vec3 Point(std::int64_t P) const {
        const std::size_t i = 3 * At(P);
        return {mX[i], mX[i + 1], mX[i + 2]};
    }
    Vec3 OnSurface(std::int64_t P) const {
        const std::size_t i = 3 * At(P);
        return {mSurface[i], mSurface[i + 1], mSurface[i + 2]};
    }
    std::int64_t Add(const Vec3& rX, std::int64_t From) {
        mX.insert(mX.end(), rX.begin(), rX.end());
        mFrom.push_back(From);
        return static_cast<std::int64_t>(mX.size() / 3) - 1;
    }
    /// Surface node M moved as its neighbours were; M itself where they were not.
    std::int64_t Copy(std::int64_t M, const std::vector<std::int64_t>& rOf) {
        bool still = true;
        Vec3 by{0.0, 0.0, 0.0};
        for (const std::int64_t p : rOf) {
            still = still && mOrigin[At(p)] == p;
            by = vec3_add(by, vec3_sub(Point(p), OnSurface(mOrigin[At(p)])));
        }
        if (still)
            return M;
        return Add(vec3_add(OnSurface(M), vec3_scale(by, 1.0 / static_cast<double>(rOf.size()))),
                   M);
    }
};

/// The linear layers raised to quadratic cells.
Mesh blc_raise(const Mesh& rLinear, BlcPoints& rPoints, bool Full) {
    Mesh out;
    std::vector<std::pair<std::string, NDArray>> blocks;
    for (std::size_t b = 0; b < rLinear.NumCellBlocks(); ++b) {
        const auto cells = rLinear.Cells(b);
        const CellType type = cell_type_from_name(cells.Type());
        const BlcRaised raised = blc_raised(type, Full);
        const std::size_t corners = cells.NodesPerCell();
        const std::size_t n = corners + raised.mBetween.size();
        const Int64View conn(cells.Conn());
        NDArray made = NDArray::Uninit(DType::Int64, {cells.NumCells(), n});
        std::int64_t* row = made.As<std::int64_t>();
        for (std::size_t c = 0; c < cells.NumCells(); ++c, row += n) {
            const auto corner = [&](int I) {
                return conn[corners * c + static_cast<std::size_t>(I)];
            };
            for (std::size_t i = 0; i < corners; ++i)
                row[i] = corner(static_cast<int>(i));
            for (std::size_t i = 0; i < raised.mBetween.size(); ++i) {
                const std::vector<int>& r_of = raised.mBetween[i];
                std::int64_t id = 0;
                if (r_of.size() == 2)
                    id = rPoints.Middle(corner(r_of[0]), corner(r_of[1]));
                else if (r_of.size() == 4 && corners == 4)
                    id = rPoints.Centre({corner(0), corner(1), corner(2), corner(3)});
                else if (r_of.size() == 4 && r_of[0] + 1 == r_of[1] && r_of[1] + 1 == r_of[2])
                    id = rPoints.Centre(
                        {corner(r_of[0]), corner(r_of[1]), corner(r_of[2]), corner(r_of[3])});
                else if (r_of.size() == 4)  // a side: {a, b, a', b'}
                    id = rPoints.Centre(
                        {corner(r_of[0]), corner(r_of[1]), corner(r_of[3]), corner(r_of[2])});
                else
                    id = rPoints.Inside(
                        rPoints.Centre({corner(0), corner(1), corner(2), corner(3)}),
                        rPoints.Centre({corner(4), corner(5), corner(6), corner(7)}));
                row[corners + i] = id;
            }
        }
        blocks.emplace_back(raised.mType, std::move(made));
    }
    const std::size_t np = rPoints.mX.size() / 3;
    NDArray points = NDArray::Uninit(DType::Float64, {np, std::size_t{3}});
    std::copy(rPoints.mX.begin(), rPoints.mX.end(), points.As<double>());
    out.AssignPoints(std::move(points));
    for (auto& [type, conn] : blocks)
        out.AddCellBlock(type, std::move(conn));
    return out;
}

/// Everything but points and cells, from the linear layers to the raised ones.
void blc_carry(const Mesh& rLinear, const BlcPoints& rPoints, Mesh& rOut) {
    const std::size_t old = rPoints.NumLinear();
    std::vector<std::int64_t> from(old + rPoints.mFrom.size());
    for (std::size_t p = 0; p < from.size(); ++p)
        from[p] = p < old ? static_cast<std::int64_t>(p) : rPoints.mFrom[p - old];
    for (const std::string& name : rLinear.PointDataNames())
        if (name != kBlcOrigin)
            rOut.AddPointData(name, subset_gather_rows(rLinear.PointData(name), from));
    for (const std::string& name : rLinear.CellDataNames()) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < rLinear.NumCellBlocks(); ++b)
            blocks.push_back(data_owned_copy(rLinear.CellData(name, b)));
        rOut.AddCellData(name, std::move(blocks));
    }
    for (const std::string& name : rLinear.FieldDataNames())
        rOut.AddFieldData(name, data_owned_copy(rLinear.FieldData(name)));
    for (std::size_t r = 0; r < rLinear.NumRegions(); ++r) {
        const Region& r_r = rLinear.Region(r);
        if (r_r.mKind != RegionKind::Point) {
            rOut.AddRegion(r_r);
            continue;
        }
        std::vector<std::uint8_t> in(old, 0);
        for (std::size_t i = 0; i < r_r.NumEntries(); ++i)
            in[static_cast<std::size_t>(read_int(r_r.mEntries, i))] = 1;
        std::vector<std::int64_t> entries;
        for (std::size_t p = 0; p < from.size(); ++p)
            if (in[static_cast<std::size_t>(from[p])])
                entries.push_back(static_cast<std::int64_t>(p));
        NDArray a = NDArray::Uninit(DType::Int64, {entries.size()});
        std::copy(entries.begin(), entries.end(), a.As<std::int64_t>());
        rOut.AddRegion(Region(r_r.mName, r_r.mKind, r_r.mDim, r_r.mTag, std::move(a)));
    }
}

/// The solids of a mesh alone, its points kept.
Mesh blc_solids(const Mesh& rMesh) {
    Mesh out;
    out.AssignPoints(data_owned_copy(rMesh.Points()));
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        if (cell_type_dimension(cell_type_from_name(rMesh.Cells(b).Type())) == 3 &&
            !rMesh.Cells(b).Type().starts_with("pyramid"))
            out.AddCellBlock(std::string(rMesh.Cells(b).Type()),
                             data_owned_copy(rMesh.Cells(b).Conn()));
    return out;
}

}  // namespace

bool boundary_layer_is_curved(const Mesh& rSurface) {
    for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b) {
        const auto type = rSurface.Cells(b).Type();
        if (type == "triangle6" || type == "quad8" || type == "quad9")
            return true;
    }
    return false;
}

BoundaryLayerResult boundary_layer_curved(const Mesh& rSurface,
                                          const BoundaryLayerOptions& rOptions) {
    if (rSurface.PointDim() != 3)
        blc_fail("the surface's points must be three-dimensional");
    BlcSurface nodes;
    BoundaryLayerResult result = boundary_layer(blc_linear(rSurface, nodes), rOptions);
    const Mesh linear = std::move(result.mMesh);
    BlcPoints points(linear, rSurface, nodes);
    Mesh raised = blc_raise(linear, points, nodes.mCentres);

    // Prove the cells, and move what is off the wall where that fails.
    const auto warn = [&](const std::string& rMsg) {
        log::warn("boundary_layer: {}", rMsg);
        result.mWarnings.push_back(rMsg);
    };
    CheckCurvedJacobianOptions judge;
    judge.mAttach = false;
    Mesh solids = blc_solids(raised);
    CheckCurvedJacobianResult check = check_curved_jacobian(solids, judge);
    if (check.mNumValid < check.mNumChecked) {
        const std::size_t np = raised.NumPoints();
        UntangleCurvedOptions untangle;
        untangle.mFixBoundary = false;
        untangle.mMoveCorners = false;
        untangle.mFrozen.assign(np, 0);
        for (std::size_t p = 0; p < np; ++p)
            if (p < rSurface.NumPoints() ||
                nodes.mOpen[static_cast<std::size_t>(points.Origin(p))] != 0)
                untangle.mFrozen[p] = 1;
        const std::int64_t before = check.mNumChecked - check.mNumValid;
        const UntangleCurvedResult mended = untangle_curved(solids, untangle);
        raised.AssignPoints(data_owned_copy(mended.mMesh.Points()));
        check = check_curved_jacobian(mended.mMesh, judge);
        const std::int64_t left = check.mNumChecked - check.mNumValid;
        log::debug("boundary_layer: {} curved cells folded, {} untangled", before, before - left);
        if (left > 0)
            warn(std::to_string(left) +
                 " curved cells are not proved valid: the wall bends too much for its layers; "
                 "refine the surface or grow thinner layers");
    }
    if (check.mNumChecked > 0)
        result.mMinScaledJacobian = std::min(result.mMinScaledJacobian, check.mMinScaled);
    if (result.mNumPyramids > 0)
        warn(std::to_string(result.mNumPyramids) + " quadratic pyramids are not proved valid");
    blc_carry(linear, points, raised);
    result.mMesh = std::move(raised);
    return result;
}

}  // namespace meshioplusplus::detail
