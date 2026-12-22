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

// The defects of a mesh in one report. See operations/diagnose.hpp.
//
// The surface goes through one table of edges, fans, components and loops
// (detail/surface_topology.hpp), built once from the 2-D cells as stored; the
// T-junction and intersection checks then run on the same faces, handed to
// check_conformity and find_intersections as a mesh of their own. Per-cell and
// per-point verdicts are computed in parallel into flags and counted serially in
// index order, so the lists and counts never depend on the thread count.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_edges.hpp"
#include "meshioplusplus/detail/cell_faces.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/polyhedron.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/component_nesting.hpp"
#include "../detail/fem_kernels.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/json_value.hpp"
#include "../detail/slot_runs.hpp"
#include "../detail/surface_rings.hpp"
#include "../detail/surface_topology.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/weld.hpp"

namespace meshioplusplus {

namespace {

using detail::FlatBox;
using detail::JsonValue;
using detail::SurfaceComponent;
using detail::SurfaceRings;
using detail::SurfaceTopology;
using detail::Vec3;

constexpr const char* kDiagPrefix = "meshio++: diagnose: ";

/// A corner whose three edges span less than this (of a cube corner's 1) is flat:
/// it has no sign, so rounding does not make a cell tangled.
constexpr double kDiagFlatCorner = 1e-12;

/// The kinds of the `examples` section, in the order it lists them.
enum DiagKind : std::size_t {
    kUnreferencedPoints,
    kDuplicatePoints,
    kDegenerateCells,
    kZeroAreaCells,
    kNeedles,
    kCaps,
    kDuplicateCells,
    kBoundaryEdges,
    kNonManifoldEdges,
    kNonManifoldVertices,
    kInconsistentEdges,
    kUnorientableComponents,
    kInsideOutComponents,
    kSelfIntersectingPairs,
    kTJunctions,
    kInvertedCells,
    kTangledCells,
    kZeroVolumeCells,
    kHangingNodes,
    kNumDiagKinds,
};

struct DiagKindName {
    const char* mpName;
    std::int64_t mWidth;
};

constexpr DiagKindName kDiagKindNames[kNumDiagKinds] = {
    {"unreferenced_points", 1},
    {"duplicate_points", 1},
    {"degenerate_cells", 1},
    {"zero_area_cells", 1},
    {"needles", 1},
    {"caps", 1},
    {"duplicate_cells", 1},
    {"boundary_edges", 2},
    {"non_manifold_edges", 2},
    {"non_manifold_vertices", 1},
    {"inconsistent_edges", 2},
    {"unorientable_components", 1},
    {"inside_out_components", 1},
    {"self_intersecting_pairs", 2},
    {"t_junctions", 1},
    {"inverted_cells", 1},
    {"tangled_cells", 1},
    {"zero_volume_cells", 1},
    {"hanging_nodes", 1},
};

/// What every part of the examination shares.
struct DiagContext {
    const Mesh& mrMesh;
    const DiagnoseOptions& mrOptions;
    DiagnoseReport& mrReport;
    std::vector<double> mXyz;  ///< the points, padded to 3-D
    std::vector<std::int64_t> mBases;
    std::vector<std::uint8_t> mUsed;  ///< per point: named by some cell
    double mTol = 0.0;                ///< the tolerance as a length

    Vec3 Point(std::int64_t Id) const {
        const double* p = mXyz.data() + 3 * static_cast<std::size_t>(Id);
        return {p[0], p[1], p[2]};
    }
    /// List an entry of @p Kind, unless its list is full.
    void List(DiagKind Kind, std::int64_t A, std::int64_t B = -1) const {
        DiagnoseExamples& r_list = mrReport.mExamples[Kind];
        const auto cap = static_cast<std::size_t>(mrOptions.mMaxListed);
        if (r_list.mIds.size() / static_cast<std::size_t>(r_list.mWidth) >= cap)
            return;
        r_list.mIds.push_back(A);
        if (r_list.mWidth == 2)
            r_list.mIds.push_back(B);
    }
    /// Count the flagged indices and list them as the ids @p rIdOf gives.
    template <class IdOf>
    std::int64_t CountFlags(const std::vector<std::uint8_t>& rFlags, std::uint8_t Value,
                            DiagKind Kind, IdOf&& rIdOf) const {
        std::int64_t count = 0;
        for (std::size_t i = 0; i < rFlags.size(); ++i)
            if (rFlags[i] == Value) {
                ++count;
                List(Kind, rIdOf(i));
            }
        return count;
    }
};

void diag_check_options(const DiagnoseOptions& rOptions) {
    const auto fail = [](const std::string& rWhat) {
        throw std::invalid_argument(kDiagPrefix + rWhat);
    };
    if (!(rOptions.mTolerance >= 0.0) || !std::isfinite(rOptions.mTolerance))
        fail("tolerance must be finite and not negative");
    if (!(rOptions.mNeedleRatio >= 0.0 && rOptions.mNeedleRatio <= 1.0))
        fail("needle_ratio must lie in [0, 1]");
    if (!(rOptions.mCapAngle >= 60.0 && rOptions.mCapAngle <= 180.0))
        fail("cap_angle must lie in [60, 180] degrees");
    if (rOptions.mMaxListed < 0)
        fail("max_listed must not be negative");
}

int diag_block_dimension(const Mesh::CellView& rCells) {
    if (rCells.IsPolyhedron())
        return 3;
    const std::string& type = rCells.Type();
    if (rCells.IsRagged() || type.starts_with("polygon"))
        return 2;
    return cell_type_dimension(cell_type_from_name(type));
}

/// Call `rVisit(point)` for every node of every cell of a block.
template <class Visit>
void diag_for_each_node(const Mesh::CellView& rCells, Visit&& rVisit) {
    if (rCells.IsPolyhedron()) {
        for (std::size_t c = 0; c < rCells.NumCells(); ++c)
            for (std::size_t f = 0; f < rCells.NumFaces(c); ++f) {
                const auto face = rCells.Face(c, f);
                for (std::size_t k = 0; k < static_cast<std::size_t>(face.second); ++k)
                    rVisit(face.first[k]);
            }
    } else if (rCells.IsRagged()) {
        for (std::size_t c = 0; c < rCells.NumCells(); ++c)
            for (std::size_t k = 0; k < rCells.RowSize(c); ++k)
                rVisit(rCells.Row(c)[k]);
    } else {
        const detail::Int64View conn(rCells.Conn());
        const std::size_t n = rCells.NumCells() * rCells.NodesPerCell();
        for (std::size_t i = 0; i < n; ++i)
            rVisit(conn[i]);
    }
}

/// Reject what no check could survive, mark the used points, fix the tolerance.
void diag_prepare(DiagContext& rCtx) {
    const std::size_t n = rCtx.mrMesh.NumPoints();
    rCtx.mXyz = detail::surface_xyz(rCtx.mrMesh);
    for (std::size_t i = 0; i < rCtx.mXyz.size(); ++i)
        if (!std::isfinite(rCtx.mXyz[i]))
            throw std::invalid_argument(std::string(kDiagPrefix) + "point " +
                                        std::to_string(i / 3) + " has a non-finite coordinate");
    rCtx.mBases = detail::block_bases(rCtx.mrMesh);
    rCtx.mUsed.assign(n, 0);
    std::size_t b = 0;
    for (const auto cb : rCtx.mrMesh.CellRange()) {
        const std::size_t block = b++;
        diag_for_each_node(cb, [&](std::int64_t p) {
            if (p < 0 || static_cast<std::size_t>(p) >= n)
                throw std::invalid_argument(std::string(kDiagPrefix) + "a cell of block " +
                                            std::to_string(block) + " names point " +
                                            std::to_string(p) + ", which the mesh does not have");
            rCtx.mUsed[static_cast<std::size_t>(p)] = 1;
        });
    }
    rCtx.mTol = rCtx.mrOptions.mTolerance;
    if (rCtx.mrOptions.mRelative) {
        FlatBox box = detail::BoundingBoxUtils::EmptyFlat();
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t d = 0; rCtx.mUsed[i] != 0 && d < 3; ++d)
                detail::BoundingBoxUtils::ExpandAxis(box, d, rCtx.mXyz[3 * i + d]);
        rCtx.mTol =
            box[0] <= box[3]
                ? rCtx.mTol * detail::vec3_norm({box[3] - box[0], box[4] - box[1], box[5] - box[2]})
                : 0.0;
    }
}

/// Per point, 1 when it lies within @p Tol of an earlier one that `clean` would keep.
std::vector<std::uint8_t> diag_duplicate_points(const std::vector<double>& rXyz, double Tol) {
    const std::size_t n = rXyz.size() / 3;
    std::vector<std::uint8_t> duplicate(n, 0);
    double largest = 0.0;
    for (const double x : rXyz)
        largest = std::max(largest, std::fabs(x));
    // The weld's grid cells are numbered in 64 bits: a tolerance too fine for
    // that is below the spacing of the coordinates, so only equal ones coincide.
    if (Tol > 0.0 && largest / Tol < 1e18) {
        const detail::WeldMap weld = detail::weld_keep_first(rXyz, n, 3, Tol);
        parallel_for_bw(n, [&](std::size_t i) {
            const auto rep = static_cast<std::size_t>(weld.mRepOf[i]);
            duplicate[i] = weld.mRepSource[rep] == static_cast<std::int64_t>(i) ? 0 : 1;
        });
        return duplicate;
    }
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i)
        order[i] = i;
    const auto compare = [&](std::size_t A, std::size_t B) {
        for (std::size_t d = 0; d < 3; ++d)
            if (rXyz[3 * A + d] != rXyz[3 * B + d])
                return rXyz[3 * A + d] < rXyz[3 * B + d] ? -1 : 1;
        return 0;
    };
    parallel_sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        const int c = compare(A, B);
        return c != 0 ? c < 0 : A < B;
    });
    for (std::size_t k = 1; k < n; ++k)
        duplicate[order[k]] = compare(order[k - 1], order[k]) == 0 ? 1 : 0;
    return duplicate;
}

// --- the 2-D cells one by one -------------------------------------------------

enum DiagShape : std::uint8_t { kSound, kDegenerate, kZeroArea, kNeedle, kCap };

DiagShape diag_triangle_shape(const std::array<Vec3, 3>& rP, double Tol,
                              const DiagnoseOptions& rOptions) {
    std::array<double, 3> len = {detail::vec3_norm(detail::vec3_sub(rP[1], rP[0])),
                                 detail::vec3_norm(detail::vec3_sub(rP[2], rP[1])),
                                 detail::vec3_norm(detail::vec3_sub(rP[0], rP[2]))};
    std::sort(len.begin(), len.end());
    // Twice the area over the longest edge: the least height.
    const double twice = detail::GeometryUtils::TriangleTwiceArea(rP[0], rP[1], rP[2]);
    if (twice <= Tol * len[2])
        return kZeroArea;
    if (len[0] < rOptions.mNeedleRatio * len[2])
        return kNeedle;
    // The largest angle faces the longest edge.
    const double cosine =
        (len[0] * len[0] + len[1] * len[1] - len[2] * len[2]) / (2.0 * len[0] * len[1]);
    const double angle = std::acos(std::clamp(cosine, -1.0, 1.0)) * detail::kTetRadToDeg;
    return angle > rOptions.mCapAngle ? kCap : kSound;
}

DiagShape diag_ring_shape(const DiagContext& rCtx, const std::int64_t* pRing, std::size_t Size) {
    static thread_local std::vector<std::int64_t> sorted;
    sorted.assign(pRing, pRing + Size);
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        return kDegenerate;
    if (Size == 3)
        return diag_triangle_shape(
            {rCtx.Point(pRing[0]), rCtx.Point(pRing[1]), rCtx.Point(pRing[2])}, rCtx.mTol,
            rCtx.mrOptions);
    // From the first corner, so that the area keeps its digits far from the origin.
    static thread_local std::vector<Vec3> at;
    at.resize(Size);
    const Vec3 origin = rCtx.Point(pRing[0]);
    FlatBox box = detail::BoundingBoxUtils::EmptyFlat();
    for (std::size_t k = 0; k < Size; ++k) {
        at[k] = detail::vec3_sub(rCtx.Point(pRing[k]), origin);
        for (std::size_t d = 0; d < 3; ++d)
            detail::BoundingBoxUtils::ExpandAxis(box, d, at[k][d]);
    }
    const double diagonal = detail::vec3_norm({box[3] - box[0], box[4] - box[1], box[5] - box[2]});
    return 2.0 * detail::polygon_area(at.data(), Size) <= rCtx.mTol * diagonal ? kZeroArea : kSound;
}

/// Per ring, 1 when an earlier sound ring of the same block has its points.
std::vector<std::uint8_t> diag_duplicate_rings(const DiagContext& rCtx, const SurfaceRings& rRings,
                                               const std::vector<std::uint8_t>& rShape) {
    // The key: the sorted points, then the block (a ring has at least three
    // points, so the key's first value is a point and buckets it).
    const std::size_t n = rRings.NumFaces();
    std::vector<std::uint64_t> offsets(n + 1);
    std::vector<std::size_t> live;
    live.reserve(n);
    offsets[0] = 0;
    for (std::size_t f = 0; f < n; ++f)
        if (rShape[f] != kDegenerate) {
            offsets[live.size() + 1] =
                offsets[live.size()] +
                static_cast<std::uint64_t>(rRings.mStart[f + 1] - rRings.mStart[f] + 1);
            live.push_back(f);
        }
    offsets.resize(live.size() + 1);
    std::vector<std::int64_t> values(offsets.back());
    parallel_for(live.size(), [&](std::size_t j) {
        const std::size_t f = live[j];
        std::int64_t* out = values.data() + offsets[j];
        std::int64_t* end = std::copy(rRings.mNodes.begin() + rRings.mStart[f],
                                      rRings.mNodes.begin() + rRings.mStart[f + 1], out);
        std::sort(out, end);
        *end = static_cast<std::int64_t>(
            detail::global_to_block_row(rCtx.mBases, rRings.mCell[f]).first);
    });
    const std::vector<std::uint8_t> later = detail::later_duplicates(
        detail::group_int_rows(values, offsets, rCtx.mrMesh.NumPoints()), live.size());
    std::vector<std::uint8_t> duplicate(n, 0);
    for (std::size_t j = 0; j < live.size(); ++j)
        duplicate[live[j]] = later[j];
    return duplicate;
}

// --- the surface as a whole ---------------------------------------------------

/// The faces @p rKeep marks, as a mesh of triangles, quads and polygons on the
/// same points, and the original cell of each of its cells.
Mesh diag_faces_mesh(const DiagContext& rCtx, const SurfaceTopology& rTopology,
                     const std::vector<std::uint8_t>& rKeep, std::vector<std::int64_t>& rCellOf) {
    Mesh out;
    const std::size_t n = rCtx.mrMesh.NumPoints();
    NDArray points = NDArray::Uninit(DType::Float64, {n, std::size_t{3}});
    std::copy(rCtx.mXyz.begin(), rCtx.mXyz.end(), points.As<double>());
    out.AssignPoints(std::move(points));
    rCellOf.clear();
    const SurfaceRings& r_faces = rTopology.mFaces;
    const auto size_of = [&](std::size_t f) {
        return static_cast<std::size_t>(r_faces.mStart[f + 1] - r_faces.mStart[f]);
    };
    for (const std::size_t corners : {std::size_t{3}, std::size_t{4}}) {
        std::vector<std::size_t> rows;
        for (std::size_t f = 0; f < r_faces.NumFaces(); ++f)
            if (rKeep[f] != 0 && size_of(f) == corners)
                rows.push_back(f);
        if (rows.empty())
            continue;
        NDArray conn = NDArray::Uninit(DType::Int64, {rows.size(), corners});
        std::int64_t* p = conn.As<std::int64_t>();
        for (const std::size_t f : rows) {
            p = std::copy(r_faces.mNodes.begin() + r_faces.mStart[f],
                          r_faces.mNodes.begin() + r_faces.mStart[f + 1], p);
            rCellOf.push_back(r_faces.mCell[f]);
        }
        out.AddCellBlock(corners == 3 ? "triangle" : "quad", std::move(conn));
    }
    std::vector<std::vector<std::int64_t>> polygons;
    for (std::size_t f = 0; f < r_faces.NumFaces(); ++f)
        if (rKeep[f] != 0 && size_of(f) > 4) {
            polygons.emplace_back(r_faces.mNodes.begin() + r_faces.mStart[f],
                                  r_faces.mNodes.begin() + r_faces.mStart[f + 1]);
            rCellOf.push_back(r_faces.mCell[f]);
        }
    if (!polygons.empty())
        out.AddPolygonBlock("polygon", polygons);
    return out;
}

void diag_edges(const DiagContext& rCtx, const SurfaceTopology& rTopology, DiagnoseSurface& rOut) {
    rOut.mNumEdges = static_cast<std::int64_t>(rTopology.NumEdges());
    for (std::size_t e = 0; e < rTopology.NumEdges(); ++e) {
        const std::size_t uses = rTopology.mEdges.Size(e);
        const bool inconsistent = rTopology.IsInconsistent(e);
        if (uses == 2 && !inconsistent)
            continue;
        const std::int64_t s = rTopology.Use(e, 0);
        const std::int64_t a = rTopology.Node(s), b = rTopology.Node(rTopology.Next(s));
        const std::int64_t lo = std::min(a, b), hi = std::max(a, b);
        if (uses == 1) {
            ++rOut.mNumBoundaryEdges;
            rCtx.List(kBoundaryEdges, lo, hi);
        } else if (inconsistent) {
            ++rOut.mNumInconsistentEdges;
            rCtx.List(kInconsistentEdges, lo, hi);
        } else {
            ++rOut.mNumNonManifoldEdges;
            rCtx.List(kNonManifoldEdges, lo, hi);
        }
    }
}

/// @p Values, largest first, at most @p Cap of them.
std::vector<std::int64_t> diag_largest(std::vector<std::int64_t> Values, std::int64_t Cap) {
    std::sort(Values.begin(), Values.end(), std::greater<>());
    if (Values.size() > static_cast<std::size_t>(Cap))
        Values.resize(static_cast<std::size_t>(Cap));
    return Values;
}

/// The signed volume of the closed, consistently wound components, and which of
/// them face the wrong way.
void diag_closed_components(const DiagContext& rCtx, const SurfaceTopology& rTopology,
                            DiagnoseSurface& rOut) {
    // Their triangles (faces fanned from the first corner), component by component.
    const std::size_t ncomp = rTopology.mComponents.size();
    std::vector<std::size_t> closed;
    std::vector<std::int64_t> index(ncomp, -1);
    for (std::size_t c = 0; c < ncomp; ++c)
        if (rTopology.mComponents[c].IsClosedOriented()) {
            index[c] = static_cast<std::int64_t>(closed.size());
            closed.push_back(c);
        }
    if (closed.empty())
        return;
    const SurfaceRings& r_faces = rTopology.mFaces;
    std::vector<std::int64_t> start(closed.size() + 1, 0);
    for (std::size_t f = 0; f < r_faces.NumFaces(); ++f) {
        const std::int64_t k = index[static_cast<std::size_t>(rTopology.mComponentOf[f])];
        if (k >= 0)
            start[static_cast<std::size_t>(k) + 1] += r_faces.mStart[f + 1] - r_faces.mStart[f] - 2;
    }
    for (std::size_t k = 0; k < closed.size(); ++k)
        start[k + 1] += start[k];
    detail::TriangleSoup soup;
    soup.mCorners.resize(3 * static_cast<std::size_t>(start.back()));
    soup.mSourceCell.resize(static_cast<std::size_t>(start.back()));
    std::vector<std::int64_t> cursor(start.begin(), start.end() - 1);
    for (std::size_t f = 0; f < r_faces.NumFaces(); ++f) {
        const std::int64_t k = index[static_cast<std::size_t>(rTopology.mComponentOf[f])];
        if (k < 0)
            continue;
        const std::int64_t* ring = r_faces.mNodes.data() + r_faces.mStart[f];
        const std::int64_t size = r_faces.mStart[f + 1] - r_faces.mStart[f];
        for (std::int64_t i = 1; i + 1 < size; ++i) {
            const auto t = static_cast<std::size_t>(cursor[static_cast<std::size_t>(k)]++);
            soup.mCorners[3 * t] = rCtx.Point(ring[0]);
            soup.mCorners[3 * t + 1] = rCtx.Point(ring[i]);
            soup.mCorners[3 * t + 2] = rCtx.Point(ring[i + 1]);
            soup.mSourceCell[t] = r_faces.mCell[f];
        }
    }

    std::vector<double> volume(closed.size()), area(closed.size());
    parallel_for(
        closed.size(),
        [&](std::size_t k) {
            const auto first = static_cast<std::size_t>(start[k]);
            const auto count = static_cast<std::size_t>(start[k + 1]) - first;
            const Vec3* p = soup.mCorners.data() + 3 * first;
            volume[k] = detail::GeometryUtils::ClosedSurfaceVolume(
                count,
                [&](std::size_t t) {
                    return std::array<Vec3, 3>{p[3 * t], p[3 * t + 1], p[3 * t + 2]};
                },
                p[0], false);
            double twice = 0.0;
            for (std::size_t t = 0; t < count; ++t)
                twice +=
                    detail::GeometryUtils::TriangleTwiceArea(p[3 * t], p[3 * t + 1], p[3 * t + 2]);
            area[k] = 0.5 * twice;
        },
        1);
    const std::vector<std::uint8_t> cavity = detail::odd_nesting(soup, start);
    double total = 0.0;
    for (std::size_t k = 0; k < closed.size(); ++k) {
        total += volume[k];
        // A component folded flat encloses nothing: it has no inside to face.
        if (2.0 * std::fabs(volume[k]) <= rCtx.mTol * area[k])
            continue;
        if ((volume[k] < 0.0) == (cavity[k] != 0))
            continue;
        ++rOut.mNumInsideOutComponents;
        rCtx.List(
            kInsideOutComponents,
            r_faces.mCell[static_cast<std::size_t>(rTopology.mComponents[closed[k]].mFirstFace)]);
    }
    rOut.mSignedVolume = total;
}

void diag_components(const DiagContext& rCtx, const SurfaceTopology& rTopology,
                     DiagnoseSurface& rOut) {
    std::int64_t vertices = 0;
    for (std::size_t p = 0; p < rTopology.mNumFans.size(); ++p) {
        vertices += rTopology.mNumFans[p] > 0 ? 1 : 0;
        if (rTopology.mNumFans[p] > 1) {
            ++rOut.mNumNonManifoldVertices;
            rCtx.List(kNonManifoldVertices, static_cast<std::int64_t>(p));
        }
    }
    rOut.mEulerCharacteristic =
        vertices - rOut.mNumEdges + static_cast<std::int64_t>(rTopology.NumFaces());
    rOut.mNumComponents = static_cast<std::int64_t>(rTopology.mComponents.size());

    // A component without an inconsistent edge is oriented as it stands.
    if (rOut.mNumInconsistentEdges > 0) {
        const detail::SurfaceOrientation orientation = detail::orient_surface(rTopology);
        for (std::size_t c = 0; c < rTopology.mComponents.size(); ++c)
            if (orientation.mUnorientable[c] != 0) {
                ++rOut.mNumUnorientableComponents;
                rCtx.List(kUnorientableComponents, rTopology.mFaces.mCell[static_cast<std::size_t>(
                                                       rTopology.mComponents[c].mFirstFace)]);
            }
    }

    std::vector<std::int64_t> sizes;
    sizes.reserve(rTopology.mComponents.size());
    bool all_closed = !rTopology.mComponents.empty();
    std::int64_t genus = 0;
    for (const SurfaceComponent& r_component : rTopology.mComponents) {
        sizes.push_back(r_component.mFaces);
        all_closed = all_closed && r_component.IsClosed();
        genus += (2 - r_component.EulerCharacteristic()) / 2;
    }
    rOut.mComponentSizes = diag_largest(std::move(sizes), rCtx.mrOptions.mMaxListed);
    rOut.mNumBoundaryLoops = static_cast<std::int64_t>(rTopology.mLoopSize.size());
    rOut.mBoundaryLoopLengths = diag_largest(rTopology.mLoopSize, rCtx.mrOptions.mMaxListed);
    rOut.mIsManifold = rOut.mNumNonManifoldEdges == 0 && rOut.mNumNonManifoldVertices == 0;
    rOut.mIsOriented = rOut.mNumInconsistentEdges == 0;
    rOut.mIsWatertight = rTopology.NumFaces() > 0 && rOut.mNumBoundaryEdges == 0 &&
                         rOut.mNumNonManifoldEdges == 0 && rOut.mIsOriented;
    if (all_closed && rOut.mIsManifold && rOut.mNumUnorientableComponents == 0)
        rOut.mGenus = genus;
    diag_closed_components(rCtx, rTopology, rOut);
}

/// The tolerance as the fraction `check_conformity` takes: it measures against
/// the box of the unmatched facets, which @p rBox bounds.
double diag_conformity_tolerance(const DiagContext& rCtx, const FlatBox& rBox) {
    const double diagonal =
        detail::vec3_norm({rBox[3] - rBox[0], rBox[4] - rBox[1], rBox[5] - rBox[2]});
    return diagonal > 0.0 ? rCtx.mTol / diagonal : 0.0;
}

/// Points carrying @p Flag in a conformity result, counted and listed.
std::int64_t diag_count_conformity_flags(const DiagContext& rCtx, const Mesh& rFlagged,
                                         ConformityFlag Flag, DiagKind Kind) {
    const detail::Int64View flags(rFlagged.PointData(kConformityHangingName));
    std::int64_t count = 0;
    for (std::size_t p = 0; p < rFlagged.NumPoints(); ++p)
        if (flags[p] == static_cast<std::int64_t>(Flag)) {
            ++count;
            rCtx.List(Kind, static_cast<std::int64_t>(p));
        }
    return count;
}

void diag_t_junctions(const DiagContext& rCtx, const SurfaceTopology& rTopology,
                      DiagnoseSurface& rOut) {
    if (rOut.mNumBoundaryEdges == 0)
        return;  // a point on a manifold edge has no edge of its own there to match
    FlatBox box = detail::BoundingBoxUtils::EmptyFlat();
    for (std::size_t e = 0; e < rTopology.NumEdges(); ++e) {
        if (rTopology.mEdges.Size(e) != 1)
            continue;
        const std::int64_t s = rTopology.Use(e, 0);
        for (const std::int64_t p : {rTopology.Node(s), rTopology.Node(rTopology.Next(s))})
            for (std::size_t d = 0; d < 3; ++d)
                detail::BoundingBoxUtils::ExpandAxis(box, d, rCtx.Point(p)[d]);
    }
    std::vector<std::int64_t> cell_of;
    const std::vector<std::uint8_t> all(rTopology.NumFaces(), 1);
    ConformityOptions options;
    options.mTolerance = diag_conformity_tolerance(rCtx, box);
    const ConformityResult result =
        check_conformity(diag_faces_mesh(rCtx, rTopology, all, cell_of), options);
    rOut.mNumTJunctions =
        diag_count_conformity_flags(rCtx, result.mMesh, ConformityFlag::TJunction, kTJunctions);
}

void diag_intersections(const DiagContext& rCtx, const SurfaceTopology& rTopology,
                        const std::vector<std::uint8_t>& rKeep, DiagnoseSurface& rOut) {
    std::vector<std::int64_t> cell_of;
    const Mesh faces = diag_faces_mesh(rCtx, rTopology, rKeep, cell_of);
    FindIntersectionsOptions options;
    options.mAttachFlags = false;
    options.mSegments = false;
    const FindIntersectionsResult result = find_intersections(faces, options);
    rOut.mNumSelfIntersectingPairs = result.mNumPairs;
    // The faces are numbered by their corner count: back to the mesh's own order.
    std::vector<std::array<std::int64_t, 2>> pairs;
    pairs.reserve(result.mPairs.size());
    for (const auto& r_pair : result.mPairs) {
        const std::int64_t a = cell_of[static_cast<std::size_t>(r_pair[0])];
        const std::int64_t b = cell_of[static_cast<std::size_t>(r_pair[1])];
        pairs.push_back({std::min(a, b), std::max(a, b)});
    }
    std::sort(pairs.begin(), pairs.end());
    for (const auto& r_pair : pairs)
        rCtx.List(kSelfIntersectingPairs, r_pair[0], r_pair[1]);
}

/// What the verdict needs beyond the report: non-manifold edges that dropping the
/// duplicate cells does not mend.
struct DiagSurfaceNotes {
    std::int64_t mLastingNonManifoldEdges = 0;
};

DiagSurfaceNotes diag_surface(const DiagContext& rCtx) {
    const Mesh& r_mesh = rCtx.mrMesh;
    DiagnoseSurface out;
    out.mNumPoints = static_cast<std::int64_t>(r_mesh.NumPoints());
    std::size_t b = 0;
    for (const auto cb : r_mesh.CellRange()) {
        const std::size_t block = b++;
        if (diag_block_dimension(cb) != 2 || cb.NumCells() == 0)
            continue;
        out.mNumCells += static_cast<std::int64_t>(cb.NumCells());
        const std::string& type = cb.Type();
        const bool polygon = type.starts_with("polygon");
        const std::string name = "block " + std::to_string(block) + " ('" + type + "')";
        if (!polygon && (cb.IsRagged() || detail::cell_edges(cell_type_from_name(type)).size() < 3))
            rCtx.mrReport.mSkipped.push_back(
                {name, "the corners of this cell type are not known; its cells are only counted"});
        else if (!polygon &&
                 cell_type_num_nodes(cell_type_from_name(type)) >
                     static_cast<int>(detail::cell_edges(cell_type_from_name(type)).size()))
            rCtx.mrReport.mWarnings.push_back(
                name + ": higher-order cells are examined by their corners, as flat cells");
    }

    out.mNumUnreferencedPoints =
        rCtx.CountFlags(rCtx.mUsed, 0, kUnreferencedPoints,
                        [](std::size_t p) { return static_cast<std::int64_t>(p); });
    out.mNumDuplicatePoints =
        rCtx.CountFlags(diag_duplicate_points(rCtx.mXyz, rCtx.mTol), 1, kDuplicatePoints,
                        [](std::size_t p) { return static_cast<std::int64_t>(p); });

    const SurfaceRings rings = detail::surface_rings(
        r_mesh,
        std::vector<std::uint8_t>(static_cast<std::size_t>(detail::total_cells(rCtx.mBases)), 1),
        kDiagPrefix, detail::VolumeBlocks::Skip);
    std::vector<std::uint8_t> shape(rings.NumFaces());
    parallel_for(rings.NumFaces(), [&](std::size_t f) {
        shape[f] = diag_ring_shape(rCtx, rings.mNodes.data() + rings.mStart[f],
                                   static_cast<std::size_t>(rings.mStart[f + 1] - rings.mStart[f]));
    });
    const auto cell_of = [&](std::size_t f) { return rings.mCell[f]; };
    out.mNumDegenerateCells = rCtx.CountFlags(shape, kDegenerate, kDegenerateCells, cell_of);
    out.mNumZeroAreaCells = rCtx.CountFlags(shape, kZeroArea, kZeroAreaCells, cell_of);
    out.mNumNeedles = rCtx.CountFlags(shape, kNeedle, kNeedles, cell_of);
    out.mNumCaps = rCtx.CountFlags(shape, kCap, kCaps, cell_of);
    const std::vector<std::uint8_t> duplicate = diag_duplicate_rings(rCtx, rings, shape);
    out.mNumDuplicateCells = rCtx.CountFlags(duplicate, 1, kDuplicateCells, cell_of);

    const SurfaceTopology topology = detail::build_surface_topology(rings, r_mesh.NumPoints());
    diag_edges(rCtx, topology, out);
    diag_components(rCtx, topology, out);
    diag_t_junctions(rCtx, topology, out);

    // The faces that are no copy of another: both lists ascend by cell.
    std::vector<std::uint8_t> keep(topology.NumFaces(), 1);
    std::size_t ring = 0;
    for (std::size_t f = 0; f < topology.NumFaces(); ++f) {
        while (rings.mCell[ring] != topology.mFaces.mCell[f])
            ++ring;
        keep[f] = duplicate[ring] != 0 ? 0 : 1;
    }
    DiagSurfaceNotes notes;
    for (std::size_t e = 0; e < topology.NumEdges(); ++e) {
        std::size_t uses = topology.mEdges.Size(e);
        if (uses < 3)
            continue;
        for (std::size_t k = 0, n = uses; k < n; ++k)
            uses -= keep[static_cast<std::size_t>(
                        topology.mFaceOf[static_cast<std::size_t>(topology.Use(e, k))])] == 0
                        ? 1
                        : 0;
        notes.mLastingNonManifoldEdges += uses > 2 ? 1 : 0;
    }
    if (rCtx.mrOptions.mCheckIntersections)
        diag_intersections(rCtx, topology, keep, out);
    else
        rCtx.mrReport.mSkipped.push_back({"self_intersections", "turned off by the caller"});
    rCtx.mrReport.mSurface = std::move(out);
    return notes;
}

// --- the volume cells ----------------------------------------------------------

struct DiagSolid {
    double mMinCorner = 1.0;  ///< the least scaled Jacobian of its corners
    bool mSupported = false;
    bool mHasCorners = false;
    bool mInverted = false;
    bool mTangled = false;
    bool mZeroVolume = false;
};

/// The corner frames of the four linear solids, each scaled so that the ideal
/// cell gives 1 (`compute_quality`'s scaled Jacobian).
void diag_corner_frames(const Vec3* pP, std::size_t Corners, DiagSolid& rOut) {
    double least = 0.0, most = 0.0;
    bool first = true;
    const auto corner = [&](int At, int A, int B, int C, double Scale) {
        const double j =
            Scale * detail::corner_jacobian_ratio(detail::vec3_sub(pP[A], pP[At]),
                                                  detail::vec3_sub(pP[B], pP[At]),
                                                  detail::vec3_sub(pP[C], pP[At]), 0.0);
        least = first ? j : std::min(least, j);
        most = first ? j : std::max(most, j);
        first = false;
    };
    constexpr double root2 = std::numbers::sqrt2;
    constexpr double wedge = 2.0 / std::numbers::sqrt3;
    switch (Corners) {
        case 4:
            corner(0, 1, 2, 3, root2);
            corner(1, 2, 0, 3, root2);
            corner(2, 0, 1, 3, root2);
            corner(3, 0, 2, 1, root2);
            break;
        case 5:  // the base corners; the apex has four edges and no frame
            for (int i = 0; i < 4; ++i)
                corner(i, (i + 1) % 4, (i + 3) % 4, 4, root2);
            break;
        case 6:
            for (int i = 0; i < 6; ++i)
                corner(i, detail::kWedgeCornerEdges[i][0], detail::kWedgeCornerEdges[i][1],
                       detail::kWedgeCornerEdges[i][2], wedge);
            break;
        case 8:
            for (int i = 0; i < 8; ++i)
                corner(i, detail::kHexCornerEdges[i][0], detail::kHexCornerEdges[i][1],
                       detail::kHexCornerEdges[i][2], 1.0);
            break;
        default:
            return;
    }
    rOut.mHasCorners = true;
    rOut.mMinCorner = least;
    rOut.mTangled = least < -kDiagFlatCorner && most > kDiagFlatCorner;
}

DiagSolid diag_solid(const DiagContext& rCtx, const Mesh::CellView& rCells, std::size_t Cell,
                     std::size_t Corners) {
    DiagSolid out;
    static thread_local detail::CellRings rings;
    static thread_local std::vector<Vec3> coords;
    if (!detail::cell_rings(rCells, Cell, rCtx.mrMesh.Points(), rCtx.mrMesh.PointDim(), rings,
                            coords))
        return out;
    out.mSupported = true;
    // A polyhedron's winding is no contract: what it can fail to be is closed.
    if (rCells.IsPolyhedron() &&
        detail::orient_rings(rings, coords.data()) == detail::RingOrientation::Unorientable) {
        out.mInverted = true;
        return out;
    }
    const detail::PolyMeasure measure = detail::poly_measure(rings, coords.data());
    out.mZeroVolume = 2.0 * std::fabs(measure.mVolume) <= rCtx.mTol * measure.mSurfaceArea;
    out.mInverted = !out.mZeroVolume && measure.mVolume < 0.0;
    if (rCells.IsPolyhedron())
        return out;
    // cell_rings numbers the nodes as the faces meet them: read the corners in order.
    std::array<Vec3, 8> corners{};
    if (Corners > corners.size())
        return out;
    for (std::size_t k = 0; k < Corners; ++k)
        corners[k] = rCtx.Point(detail::read_int(rCells.Conn(), Cell * rCells.NodesPerCell() + k));
    diag_corner_frames(corners.data(), Corners, out);
    return out;
}

template <class T>
T& diag_type_entry(DiagnoseByType<T>& rTable, const std::string& rType) {
    for (auto& r_entry : rTable)
        if (r_entry.first == rType)
            return r_entry.second;
    rTable.emplace_back(rType, T{});
    return rTable.back().second;
}

void diag_volume(const DiagContext& rCtx) {
    DiagnoseVolume out;
    FlatBox box = detail::BoundingBoxUtils::EmptyFlat();
    std::size_t b = 0;
    for (const auto cb : rCtx.mrMesh.CellRange()) {
        const std::size_t block = b++;
        const std::size_t nc = cb.NumCells();
        if (diag_block_dimension(cb) != 3 || nc == 0)
            continue;
        out.mNumCells += static_cast<std::int64_t>(nc);
        diag_for_each_node(cb, [&](std::int64_t p) {
            for (std::size_t d = 0; d < 3; ++d)
                detail::BoundingBoxUtils::ExpandAxis(
                    box, d, rCtx.mXyz[3 * static_cast<std::size_t>(p) + d]);
        });
        const std::string& type = cb.Type();
        const std::size_t corners =
            cb.IsPolyhedron()
                ? 0
                : static_cast<std::size_t>(detail::cell_corner_count(cell_type_from_name(type)));
        std::vector<DiagSolid> solids(nc);
        parallel_for(nc, [&](std::size_t c) { solids[c] = diag_solid(rCtx, cb, c, corners); });

        std::int64_t& r_inverted = diag_type_entry(out.mNumInvertedCells, type);
        std::optional<double>& r_least = diag_type_entry(out.mMinScaledJacobian, type);
        std::int64_t unsupported = 0;
        for (std::size_t c = 0; c < nc; ++c) {
            const DiagSolid& r_solid = solids[c];
            const std::int64_t id = rCtx.mBases[block] + static_cast<std::int64_t>(c);
            if (!r_solid.mSupported) {
                ++unsupported;
                continue;
            }
            if (r_solid.mInverted) {
                ++r_inverted;
                rCtx.List(kInvertedCells, id);
            }
            if (r_solid.mTangled) {
                ++out.mNumTangledCells;
                rCtx.List(kTangledCells, id);
            }
            if (r_solid.mZeroVolume) {
                ++out.mNumZeroVolumeCells;
                rCtx.List(kZeroVolumeCells, id);
            }
            if (r_solid.mHasCorners)
                r_least = r_least ? std::min(*r_least, r_solid.mMinCorner) : r_solid.mMinCorner;
        }
        const std::string name = "block " + std::to_string(block) + " ('" + type + "')";
        if (unsupported > 0)
            rCtx.mrReport.mSkipped.push_back(
                {name, "the faces of this cell type are not known; its cells are only counted"});
    }

    ConformityOptions options;
    options.mTolerance = diag_conformity_tolerance(rCtx, box);
    const ConformityResult result = check_conformity(rCtx.mrMesh, options);
    out.mNumNonConformingFaces = result.mNumNonManifoldFacets + result.mNumPartialOverlaps;
    out.mNumUnweldedFaces = result.mNumUnweldedFacets;
    out.mNumHangingNodes =
        diag_count_conformity_flags(rCtx, result.mMesh, ConformityFlag::HangingNode, kHangingNodes);
    for (const std::string& r_warning : result.mWarnings)
        rCtx.mrReport.mWarnings.push_back("check_conformity: " + r_warning);
    rCtx.mrReport.mVolume = std::move(out);
}

// --- the verdict ----------------------------------------------------------------

std::int64_t diag_sum(const DiagnoseByType<std::int64_t>& rCounts) {
    std::int64_t sum = 0;
    for (const auto& r_entry : rCounts)
        sum += r_entry.second;
    return sum;
}

DiagnoseVerdict diag_verdict(const DiagnoseReport& rReport, const DiagSurfaceNotes& rNotes) {
    // Duplicate points are no defect by themselves: `repair` leaves some where it
    // parts two bodies that touch. Where they keep cells apart, the edges are open.
    std::int64_t mendable = 0;  // clean, repair or flip_normals fixes it
    std::int64_t lasting = 0;   // nothing does yet
    if (rReport.mSurface) {
        const DiagnoseSurface& s = *rReport.mSurface;
        mendable += s.mNumDegenerateCells + s.mNumZeroAreaCells + s.mNumDuplicateCells +
                    s.mNumBoundaryEdges + s.mNumNonManifoldVertices + s.mNumInconsistentEdges +
                    s.mNumInsideOutComponents;
        lasting += rNotes.mLastingNonManifoldEdges + s.mNumUnorientableComponents +
                   s.mNumSelfIntersectingPairs.value_or(0) + s.mNumTJunctions;
    }
    if (rReport.mVolume) {
        const DiagnoseVolume& v = *rReport.mVolume;
        mendable += diag_sum(v.mNumInvertedCells) + v.mNumZeroVolumeCells + v.mNumUnweldedFaces;
        lasting += v.mNumTangledCells + v.mNumNonConformingFaces + v.mNumHangingNodes;
    }
    if (lasting > 0)
        return DiagnoseVerdict::Defective;
    return mendable > 0 ? DiagnoseVerdict::Repairable : DiagnoseVerdict::Clean;
}

// --- JSON -------------------------------------------------------------------------

JsonValue diag_json_ids(const std::vector<std::int64_t>& rIds, std::int64_t Width) {
    JsonValue out = JsonValue::Array();
    for (std::size_t i = 0; i < rIds.size(); i += static_cast<std::size_t>(Width)) {
        if (Width == 1) {
            out.Push(JsonValue::Integer(rIds[i]));
            continue;
        }
        JsonValue& r_row = out.Push(JsonValue::Array());
        for (std::int64_t k = 0; k < Width; ++k)
            r_row.Push(JsonValue::Integer(rIds[i + static_cast<std::size_t>(k)]));
    }
    return out;
}

JsonValue diag_json_surface(const DiagnoseSurface& rS) {
    const auto integer = [](std::int64_t v) { return JsonValue::Integer(v); };
    JsonValue o = JsonValue::Object();
    o.Add("num_points", integer(rS.mNumPoints));
    o.Add("num_cells", integer(rS.mNumCells));
    o.Add("num_unreferenced_points", integer(rS.mNumUnreferencedPoints));
    o.Add("num_duplicate_points", integer(rS.mNumDuplicatePoints));
    o.Add("num_degenerate_cells", integer(rS.mNumDegenerateCells));
    o.Add("num_zero_area_cells", integer(rS.mNumZeroAreaCells));
    o.Add("num_needles", integer(rS.mNumNeedles));
    o.Add("num_caps", integer(rS.mNumCaps));
    o.Add("num_duplicate_cells", integer(rS.mNumDuplicateCells));
    o.Add("num_edges", integer(rS.mNumEdges));
    o.Add("num_boundary_edges", integer(rS.mNumBoundaryEdges));
    o.Add("num_boundary_loops", integer(rS.mNumBoundaryLoops));
    o.Add("boundary_loop_lengths", diag_json_ids(rS.mBoundaryLoopLengths, 1));
    o.Add("num_non_manifold_edges", integer(rS.mNumNonManifoldEdges));
    o.Add("num_non_manifold_vertices", integer(rS.mNumNonManifoldVertices));
    o.Add("num_inconsistent_edges", integer(rS.mNumInconsistentEdges));
    o.Add("num_components", integer(rS.mNumComponents));
    o.Add("component_sizes", diag_json_ids(rS.mComponentSizes, 1));
    o.Add("num_unorientable_components", integer(rS.mNumUnorientableComponents));
    o.Add("euler_characteristic", integer(rS.mEulerCharacteristic));
    o.Add("genus", rS.mGenus ? integer(*rS.mGenus) : JsonValue::Null());
    o.Add("is_manifold", JsonValue::Boolean(rS.mIsManifold));
    o.Add("is_oriented", JsonValue::Boolean(rS.mIsOriented));
    o.Add("is_watertight", JsonValue::Boolean(rS.mIsWatertight));
    o.Add("signed_volume",
          rS.mSignedVolume ? JsonValue::Number(*rS.mSignedVolume) : JsonValue::Null());
    o.Add("num_inside_out_components", integer(rS.mNumInsideOutComponents));
    o.Add("num_self_intersecting_pairs", rS.mNumSelfIntersectingPairs
                                             ? integer(*rS.mNumSelfIntersectingPairs)
                                             : JsonValue::Null());
    o.Add("num_t_junctions", integer(rS.mNumTJunctions));
    return o;
}

JsonValue diag_json_volume(const DiagnoseVolume& rV) {
    JsonValue o = JsonValue::Object();
    o.Add("num_cells", JsonValue::Integer(rV.mNumCells));
    JsonValue inverted = JsonValue::Object();
    for (const auto& r_entry : rV.mNumInvertedCells)
        inverted.Add(r_entry.first, JsonValue::Integer(r_entry.second));
    o.Add("num_inverted_cells", std::move(inverted));
    o.Add("num_tangled_cells", JsonValue::Integer(rV.mNumTangledCells));
    o.Add("num_zero_volume_cells", JsonValue::Integer(rV.mNumZeroVolumeCells));
    o.Add("num_non_conforming_faces", JsonValue::Integer(rV.mNumNonConformingFaces));
    o.Add("num_unwelded_faces", JsonValue::Integer(rV.mNumUnweldedFaces));
    o.Add("num_hanging_nodes", JsonValue::Integer(rV.mNumHangingNodes));
    JsonValue least = JsonValue::Object();
    for (const auto& r_entry : rV.mMinScaledJacobian)
        least.Add(r_entry.first,
                  r_entry.second ? JsonValue::Number(*r_entry.second) : JsonValue::Null());
    o.Add("min_scaled_jacobian", std::move(least));
    return o;
}

JsonValue diag_json_quality(const QualityReport& rQ) {
    JsonValue o = JsonValue::Object();
    o.Add("num_cells", JsonValue::Integer(rQ.mNumCells));
    o.Add("num_inverted", JsonValue::Integer(rQ.mNumInverted));
    o.Add("num_degenerate", JsonValue::Integer(rQ.mNumDegenerate));
    JsonValue metrics = JsonValue::Object();
    for (const auto& [name, summary] : rQ.mMetrics) {
        JsonValue m = JsonValue::Object();
        m.Add("min", JsonValue::Number(summary.mMin));
        m.Add("max", JsonValue::Number(summary.mMax));
        m.Add("mean", JsonValue::Number(summary.mMean));
        m.Add("count", JsonValue::Integer(summary.mCount));
        m.Add("histogram",
              diag_json_ids({summary.mHistogram.begin(), summary.mHistogram.end()}, 1));
        metrics.Add(name, std::move(m));
    }
    o.Add("metrics", std::move(metrics));
    return o;
}

/// A count a gate may name: its key, its value, whether its check ran and
/// which section it is of.
struct DiagGate {
    const char* mpKey;
    std::int64_t mCount;
    bool mChecked = true;
    bool mVolume = false;
};

std::vector<DiagGate> diag_gates(const DiagnoseReport& rReport) {
    static const DiagnoseSurface no_surface = [] {
        DiagnoseSurface s;
        s.mNumSelfIntersectingPairs = 0;
        return s;
    }();
    static const DiagnoseVolume no_volume;
    const DiagnoseSurface& s = rReport.mSurface ? *rReport.mSurface : no_surface;
    const DiagnoseVolume& v = rReport.mVolume ? *rReport.mVolume : no_volume;
    return {
        {"num_unreferenced_points", s.mNumUnreferencedPoints},
        {"num_duplicate_points", s.mNumDuplicatePoints},
        {"num_degenerate_cells", s.mNumDegenerateCells},
        {"num_zero_area_cells", s.mNumZeroAreaCells},
        {"num_needles", s.mNumNeedles},
        {"num_caps", s.mNumCaps},
        {"num_duplicate_cells", s.mNumDuplicateCells},
        {"num_boundary_edges", s.mNumBoundaryEdges},
        {"num_boundary_loops", s.mNumBoundaryLoops},
        {"num_non_manifold_edges", s.mNumNonManifoldEdges},
        {"num_non_manifold_vertices", s.mNumNonManifoldVertices},
        {"num_inconsistent_edges", s.mNumInconsistentEdges},
        {"num_unorientable_components", s.mNumUnorientableComponents},
        {"num_inside_out_components", s.mNumInsideOutComponents},
        {"num_self_intersecting_pairs", s.mNumSelfIntersectingPairs.value_or(0),
         s.mNumSelfIntersectingPairs.has_value()},
        {"num_t_junctions", s.mNumTJunctions},
        {"num_inverted_cells", diag_sum(v.mNumInvertedCells), true, true},
        {"num_tangled_cells", v.mNumTangledCells, true, true},
        {"num_zero_volume_cells", v.mNumZeroVolumeCells, true, true},
        {"num_non_conforming_faces", v.mNumNonConformingFaces, true, true},
        {"num_unwelded_faces", v.mNumUnweldedFaces, true, true},
        {"num_hanging_nodes", v.mNumHangingNodes, true, true},
    };
}

}  // namespace

DiagnoseReport diagnose(const Mesh& rMesh, const DiagnoseOptions& rOptions) {
    diag_check_options(rOptions);
    DiagnoseReport report;
    report.mExamples.reserve(kNumDiagKinds);
    for (const DiagKindName& r_kind : kDiagKindNames)
        report.mExamples.push_back({r_kind.mpName, r_kind.mWidth, {}});
    DiagContext ctx{rMesh, rOptions, report, {}, {}, {}, 0.0};
    diag_prepare(ctx);

    bool has_surface = false, has_volume = false;
    for (const auto cb : rMesh.CellRange()) {
        const int dim = cb.NumCells() > 0 ? diag_block_dimension(cb) : 0;
        has_surface = has_surface || dim == 2;
        has_volume = has_volume || dim == 3;
    }
    if (!has_surface && !has_volume)
        report.mWarnings.emplace_back("the mesh has no 2-D or 3-D cells; nothing was examined");
    DiagSurfaceNotes notes;
    if (has_surface)
        notes = diag_surface(ctx);
    if (has_volume)
        diag_volume(ctx);
    if (rOptions.mQuality) {
        QualityReport quality = compute_quality(rMesh);
        quality.mCellArrays.clear();
        report.mQuality = std::move(quality);
    }
    report.mVerdict = diag_verdict(report, notes);
    return report;
}

const char* diagnose_verdict_name(DiagnoseVerdict Verdict) {
    switch (Verdict) {
        case DiagnoseVerdict::Clean:
            return "clean";
        case DiagnoseVerdict::Repairable:
            return "repairable";
        case DiagnoseVerdict::Defective:
            break;
    }
    return "defective";
}

std::string diagnose_report_json(const DiagnoseReport& rReport, int Indent) {
    JsonValue o = JsonValue::Object();
    o.Add("surface", rReport.mSurface ? diag_json_surface(*rReport.mSurface) : JsonValue::Null());
    o.Add("volume", rReport.mVolume ? diag_json_volume(*rReport.mVolume) : JsonValue::Null());
    o.Add("quality", rReport.mQuality ? diag_json_quality(*rReport.mQuality) : JsonValue::Null());
    o.Add("verdict", JsonValue::String(diagnose_verdict_name(rReport.mVerdict)));
    JsonValue examples = JsonValue::Object();
    for (const DiagnoseExamples& r_list : rReport.mExamples)
        examples.Add(r_list.mName, diag_json_ids(r_list.mIds, r_list.mWidth));
    o.Add("examples", std::move(examples));
    JsonValue skipped = JsonValue::Array();
    for (const DiagnoseSkipped& r_skipped : rReport.mSkipped) {
        JsonValue& r_entry = skipped.Push(JsonValue::Object());
        r_entry.Add("what", JsonValue::String(r_skipped.mWhat));
        r_entry.Add("reason", JsonValue::String(r_skipped.mReason));
    }
    o.Add("skipped", std::move(skipped));
    JsonValue warnings = JsonValue::Array();
    for (const std::string& r_warning : rReport.mWarnings)
        warnings.Push(JsonValue::String(r_warning));
    o.Add("warnings", std::move(warnings));
    return detail::write_json(o, Indent);
}

std::string diagnose_summary(const DiagnoseReport& rReport) {
    const std::vector<DiagGate> gates = diag_gates(rReport);
    std::string out = std::string(diagnose_verdict_name(rReport.mVerdict)) + "\n";
    const auto counts = [&](bool Volume) {
        for (const DiagGate& r_gate : gates)
            if (r_gate.mVolume == Volume && r_gate.mCount > 0)
                out +=
                    "  " + std::string(r_gate.mpKey) + ": " + std::to_string(r_gate.mCount) + "\n";
    };
    if (rReport.mSurface) {
        const DiagnoseSurface& s = *rReport.mSurface;
        out += "surface: " + std::to_string(s.mNumCells) + " cells, " +
               std::to_string(s.mNumPoints) + " points, " + std::to_string(s.mNumComponents) +
               " component(s), " + (s.mIsWatertight ? "" : "not ") + "watertight\n";
        counts(false);
    }
    if (rReport.mVolume) {
        out += "volume: " + std::to_string(rReport.mVolume->mNumCells) + " cells\n";
        counts(true);
    }
    for (const DiagnoseSkipped& r_skipped : rReport.mSkipped)
        out += "skipped: " + r_skipped.mWhat + ": " + r_skipped.mReason + "\n";
    for (const std::string& r_warning : rReport.mWarnings)
        out += "warning: " + r_warning + "\n";
    return out;
}

std::vector<std::string> diagnose_failures(const DiagnoseReport& rReport,
                                           const std::vector<std::string>& rKeys) {
    if (rKeys.empty())
        return rReport.mVerdict == DiagnoseVerdict::Clean ? std::vector<std::string>{}
                                                          : std::vector<std::string>{"verdict"};
    const std::vector<DiagGate> gates = diag_gates(rReport);
    std::vector<std::string> failed;
    for (const std::string& r_key : rKeys) {
        const auto gate = std::find_if(gates.begin(), gates.end(),
                                       [&](const DiagGate& rG) { return r_key == rG.mpKey; });
        if (gate == gates.end()) {
            std::string known;
            for (const DiagGate& r_gate : gates)
                known.append(known.empty() ? "" : ", ").append(r_gate.mpKey);
            throw std::invalid_argument(std::string(kDiagPrefix)
                                            .append("unknown defect count '")
                                            .append(r_key)
                                            .append("' (expected one of ")
                                            .append(known)
                                            .append(")"));
        }
        if (!gate->mChecked)
            throw std::invalid_argument(std::string(kDiagPrefix) + "'" + r_key +
                                        "' was not checked, so it cannot be a gate");
        if (gate->mCount > 0)
            failed.push_back(r_key);
    }
    return failed;
}

}  // namespace meshioplusplus
