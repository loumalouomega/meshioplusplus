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
// Isosurfaces / contours: the level set of a scalar point_data field, cut with
// the same marching-tetrahedra machinery as the planar cross-section
// (detail/marching.hpp). This file owns only what is specific to a *field* cut:
// resolving and reducing the array, looping the isovalues, forcing the contoured
// value exact, and concatenating the contours into one tagged mesh. See
// operations/isosurface.hpp for the contract the pure-numpy twin
// (_isosurface.py) replicates expression for expression.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/detail/region_remap.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/marching.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "../detail/dual_contour.hpp"
#include "../detail/reference_element.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

namespace meshioplusplus {

namespace {

// Reduce one row to a scalar: the requested component, or the magnitude.
//
// Deliberately the same arithmetic as face_color.cpp's fc_scalarize (which is
// file-private there) -- the magnitude sums left to right and takes one sqrt at
// the end, so the numpy twin rounds alike rather than using np.linalg.norm.
double iso_scalarize(const NDArray& rArray, std::size_t Row, std::size_t NumComponents,
                     const std::optional<int>& rComponent) {
    const std::size_t base = Row * NumComponents;
    if (rComponent.has_value()) {
        const int c = *rComponent;
        if (c < 0 || static_cast<std::size_t>(c) >= NumComponents)
            throw std::invalid_argument("meshio++: isosurface: component " + std::to_string(c) +
                                        " is out of range for an array with " +
                                        std::to_string(NumComponents) + " component(s)");
        return detail::read_double(rArray, base + static_cast<std::size_t>(c));
    }
    if (NumComponents == 1)
        return detail::read_double(rArray, base);
    double sum = 0.0;
    for (std::size_t k = 0; k < NumComponents; ++k) {
        const double v = detail::read_double(rArray, base + k);
        sum += v * v;
    }
    return std::sqrt(sum);
}

// The index of the block of type `rType` in `rMesh`, if it has one. The cutter
// emits at most one block per type, in the fixed triangle/quad/line order.
std::optional<std::size_t> iso_type_block(const Mesh& rMesh, const std::string& rType) {
    std::size_t bi = 0;
    for (const auto cb : rMesh.CellRange()) {
        if (std::string(cb.Type()) == rType)
            return bi;
        ++bi;
    }
    return std::nullopt;
}

// One kept contour: the section mesh plus the isovalue that produced it.
struct IsoContour {
    Mesh mMesh;
    double mValue;
    std::int64_t mIndex;
};

// Concatenate the contours into one mesh: points and point_data stacked in
// ascending-isovalue order, cell blocks merged by type in the canonical order,
// per-cell cell_data carried alongside, and the two contour tags attached.
//
// `rExactName`/`rExactComponent` name the contoured array whose value must read
// back as exactly the isovalue (empty = leave everything interpolated, which is
// the magnitude case).
Mesh iso_concat_contours(std::vector<IsoContour>& rContours, std::size_t Dim,
                         const std::string& rExactName, const std::optional<int>& rExactComponent) {
    Mesh out;

    // --- points --------------------------------------------------------------
    std::vector<std::size_t> point_base(rContours.size(), 0);
    std::size_t total_points = 0;
    for (std::size_t k = 0; k < rContours.size(); ++k) {
        point_base[k] = total_points;
        total_points += rContours[k].mMesh.NumPoints();
    }
    {
        NDArray points = NDArray::Uninit(DType::Float64, {total_points, Dim});
        double* dst = points.As<double>();
        for (std::size_t k = 0; k < rContours.size(); ++k) {
            const NDArray& src = rContours[k].mMesh.Points();
            const std::size_t n = rContours[k].mMesh.NumPoints();
            if (n != 0)
                std::memcpy(dst + point_base[k] * Dim, src.Data(), n * Dim * sizeof(double));
        }
        out.AssignPoints(std::move(points));
    }

    // --- point_data (every contour carries the same names, from one simp) ----
    for (const std::string& name : rContours[0].mMesh.PointDataNames()) {
        const NDArray& a0 = rContours[0].mMesh.PointData(name);
        const std::size_t rows0 = detail::rows(a0);
        const std::size_t comp = rows0 == 0 ? a0.Size() : a0.Size() / rows0;
        std::vector<std::size_t> shape = a0.Shape();
        if (shape.empty())
            shape = {total_points};
        else
            shape[0] = total_points;
        NDArray dst_arr = NDArray::Uninit(DType::Float64, std::move(shape));
        double* dst = dst_arr.As<double>();
        for (std::size_t k = 0; k < rContours.size(); ++k) {
            const NDArray& src = rContours[k].mMesh.PointData(name);
            const std::size_t n = rContours[k].mMesh.NumPoints();
            if (n != 0)
                std::memcpy(dst + point_base[k] * comp, src.Data(), n * comp * sizeof(double));
            // The contoured field reads back as *exactly* the isovalue: linear
            // interpolation only reaches it to within round-off, and the value
            // is known analytically. Not applied to a magnitude reduction --
            // |lerp(v)| != lerp(|v|) mathematically, so there is nothing exact
            // to write (see isosurface.hpp).
            if (name == rExactName && comp != 0) {
                const double v = rContours[k].mValue;
                if (rExactComponent.has_value()) {
                    const std::size_t c = static_cast<std::size_t>(*rExactComponent);
                    for (std::size_t i = 0; i < n; ++i)
                        dst[(point_base[k] + i) * comp + c] = v;
                } else if (comp == 1) {
                    for (std::size_t i = 0; i < n; ++i)
                        dst[point_base[k] + i] = v;
                }
            }
        }
        out.AddPointData(name, std::move(dst_arr));
    }

    // --- cells: merge by type, in the cutter's canonical order ---------------
    const std::string types[3] = {cell_type_name(CellType::Triangle),
                                  cell_type_name(CellType::Quad), cell_type_name(CellType::Line)};
    // Per output block: the (contour, source block) pairs feeding it.
    std::vector<std::string> out_types;
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> out_sources;
    for (const std::string& type : types) {
        std::vector<std::pair<std::size_t, std::size_t>> src;
        for (std::size_t k = 0; k < rContours.size(); ++k) {
            const std::optional<std::size_t> bi = iso_type_block(rContours[k].mMesh, type);
            if (bi.has_value())
                src.emplace_back(k, *bi);
        }
        if (!src.empty()) {
            out_types.push_back(type);
            out_sources.push_back(std::move(src));
        }
    }

    for (std::size_t ob = 0; ob < out_types.size(); ++ob) {
        std::size_t npc = 0;
        std::size_t ncells = 0;
        for (const auto& s : out_sources[ob]) {
            const auto cb = rContours[s.first].mMesh.Cells(s.second);
            npc = cb.NodesPerCell();
            ncells += cb.NumCells();
        }
        NDArray conn = NDArray::Uninit(DType::Int64, {ncells, npc});
        std::int64_t* dst = conn.As<std::int64_t>();
        std::size_t at = 0;
        for (const auto& s : out_sources[ob]) {
            const auto cb = rContours[s.first].mMesh.Cells(s.second);
            const NDArray& src = cb.Conn();
            const std::int64_t off = static_cast<std::int64_t>(point_base[s.first]);
            const std::size_t n = cb.NumCells() * npc;
            for (std::size_t i = 0; i < n; ++i)
                dst[at + i] = detail::read_int(src, i) + off;
            at += n;
        }
        out.AddCellBlock(out_types[ob], std::move(conn));
    }

    // --- cell_data: concatenate the parents' replicated rows -----------------
    for (const std::string& name : rContours[0].mMesh.CellDataNames()) {
        const NDArray& a0 = rContours[0].mMesh.CellData(name, 0);
        const DType dt = a0.Dtype();
        std::size_t comp = 1;
        for (std::size_t d = 1; d < a0.Shape().size(); ++d)
            comp *= a0.Shape()[d];
        const std::size_t row_bytes = comp * dtype_size(dt);
        std::vector<NDArray> blocks;
        blocks.reserve(out_types.size());
        for (std::size_t ob = 0; ob < out_types.size(); ++ob) {
            std::size_t ncells = 0;
            for (const auto& s : out_sources[ob])
                ncells += rContours[s.first].mMesh.Cells(s.second).NumCells();
            std::vector<std::size_t> shape = a0.Shape();
            if (shape.empty())
                shape = {ncells};
            else
                shape[0] = ncells;
            NDArray dst_arr = NDArray::Uninit(dt, std::move(shape));
            std::byte* dst = dst_arr.Data();
            std::size_t at = 0;
            for (const auto& s : out_sources[ob]) {
                const std::size_t n = rContours[s.first].mMesh.Cells(s.second).NumCells();
                const NDArray& src = rContours[s.first].mMesh.CellData(name, s.second);
                if (n != 0)
                    std::memcpy(dst + at * row_bytes, src.Data(), n * row_bytes);
                at += n;
            }
            blocks.push_back(std::move(dst_arr));
        }
        out.AddCellData(name, std::move(blocks));
    }

    // --- the contour tags ----------------------------------------------------
    // iso:value is the real level; iso:index is its ordinal, and is what
    // split(SplitBy::Tag) needs -- that criterion only accepts an integer array.
    {
        std::vector<NDArray> values;
        std::vector<NDArray> indices;
        values.reserve(out_types.size());
        indices.reserve(out_types.size());
        for (std::size_t ob = 0; ob < out_types.size(); ++ob) {
            std::size_t ncells = 0;
            for (const auto& s : out_sources[ob])
                ncells += rContours[s.first].mMesh.Cells(s.second).NumCells();
            NDArray v = NDArray::Uninit(DType::Float64, {ncells});
            NDArray i = NDArray::Uninit(DType::Int64, {ncells});
            double* vp = v.As<double>();
            std::int64_t* ip = i.As<std::int64_t>();
            std::size_t at = 0;
            for (const auto& s : out_sources[ob]) {
                const std::size_t n = rContours[s.first].mMesh.Cells(s.second).NumCells();
                for (std::size_t c = 0; c < n; ++c) {
                    vp[at + c] = rContours[s.first].mValue;
                    ip[at + c] = rContours[s.first].mIndex;
                }
                at += n;
            }
            values.push_back(std::move(v));
            indices.push_back(std::move(i));
        }
        out.AddCellData("iso:value", std::move(values));
        out.AddCellData("iso:index", std::move(indices));
    }

    return out;
}

// --- dual contouring ---------------------------------------------------------

using detail::Vec3;

// What counts as a crease: a direction whose eigenvalue is above this fraction
// of the largest (detail/quadric_minimiser.hpp). A smooth surface bends the
// normals of one cell by its size over the radius, whose square is far below.
constexpr double kIsoDualRank = 0.02;

// The mesh as the dual contourer reads it, shared by every isovalue.
struct IsoDualInput {
    detail::GlobalFaces mFaces;
    std::vector<Vec3> mPoints;
    std::vector<double> mField;
    std::vector<Vec3> mGradient;  // per point; empty: fitted to the field
    std::vector<std::int64_t> mBases;
};

// A point of a cell as a convex combination of its nodes: the cell is cut into
// tetrahedra from its centre over the centres and edges of its faces, so the
// combination is exact for a linear field. Points outside are drawn in.
std::vector<std::pair<std::int64_t, double>> iso_dual_weights(const IsoDualInput& rIn,
                                                              std::int64_t Cell, const Vec3& rX) {
    const auto cell = static_cast<std::size_t>(Cell);
    std::vector<std::pair<std::int64_t, double>> out;
    std::vector<std::size_t> faces;
    for (std::size_t k = 0; k < rIn.mFaces.NumCellFaces(cell); ++k) {
        const std::int64_t f = rIn.mFaces.CellFaces(cell)[k];
        faces.push_back(static_cast<std::size_t>((f < 0 ? -f : f) - 1));
        for (std::size_t i = 0; i < rIn.mFaces.FaceSize(faces.back()); ++i)
            out.emplace_back(rIn.mFaces.Face(faces.back())[i], 0.0);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    const auto point = [&](std::int64_t V) -> const Vec3& {
        return rIn.mPoints[static_cast<std::size_t>(V)];
    };
    Vec3 centre{0.0, 0.0, 0.0};
    for (const auto& r : out)
        centre = detail::vec3_add(centre, point(r.first));
    centre = detail::vec3_scale(centre, 1.0 / static_cast<double>(out.size()));
    // Barycentric coordinates in every tetrahedron; the one X is deepest in.
    std::array<double, 4> best{1.0, 0.0, 0.0, 0.0};
    double depth = 0.0;
    std::size_t face = 0, edge = 0;
    bool found = false;
    for (const std::size_t f : faces) {
        const std::int64_t* v = rIn.mFaces.Face(f);
        const std::size_t n = rIn.mFaces.FaceSize(f);
        Vec3 mid{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < n; ++i)
            mid = detail::vec3_add(mid, point(v[i]));
        mid = detail::vec3_sub(detail::vec3_scale(mid, 1.0 / static_cast<double>(n)), centre);
        const Vec3 x = detail::vec3_sub(rX, centre);
        for (std::size_t i = 0; i < n; ++i) {
            const Vec3 a = detail::vec3_sub(point(v[i]), centre);
            const Vec3 b = detail::vec3_sub(point(v[(i + 1) % n]), centre);
            const double whole = detail::triple_product(mid, a, b);
            if (whole == 0.0)
                continue;
            std::array<double, 4> w{0.0, detail::triple_product(x, a, b) / whole,
                                    detail::triple_product(mid, x, b) / whole,
                                    detail::triple_product(mid, a, x) / whole};
            w[0] = 1.0 - w[1] - w[2] - w[3];
            const double least = std::min({w[0], w[1], w[2], w[3]});
            if (!found || least > depth) {
                found = true;
                depth = least;
                best = w;
                face = f;
                edge = i;
            }
        }
    }
    double sum = 0.0;
    for (double& w : best) {
        w = std::max(w, 0.0);
        sum += w;
    }
    for (double& w : best)
        w /= sum;
    const auto add = [&](std::int64_t V, double W) {
        std::lower_bound(out.begin(), out.end(), V, [](const auto& rP, std::int64_t N) {
            return rP.first < N;
        })->second += W;
    };
    for (auto& r : out)
        r.second = best[0] / static_cast<double>(out.size());
    if (found) {
        const std::int64_t* v = rIn.mFaces.Face(face);
        const std::size_t n = rIn.mFaces.FaceSize(face);
        for (std::size_t i = 0; i < n; ++i)
            add(v[i], best[1] / static_cast<double>(n));
        add(v[edge], best[2]);
        add(v[(edge + 1) % n], best[3]);  // NOSONAR(cpp:S3518): the face found has an edge
    }
    return out;
}

// The way from one point of a cell toward another, as far as the cell reaches:
// up to the first plane of its faces (each cut into a fan round its centre).
Vec3 iso_dual_clamp(const IsoDualInput& rIn, std::int64_t Cell, const Vec3& rFrom,
                    const Vec3& rTo) {
    const auto cell = static_cast<std::size_t>(Cell);
    const Vec3 step = detail::vec3_sub(rTo, rFrom);
    double reach = 1.0;
    for (std::size_t k = 0; k < rIn.mFaces.NumCellFaces(cell); ++k) {
        const std::int64_t s = rIn.mFaces.CellFaces(cell)[k];
        const auto f = static_cast<std::size_t>((s < 0 ? -s : s) - 1);
        const std::int64_t* v = rIn.mFaces.Face(f);
        const std::size_t n = rIn.mFaces.FaceSize(f);
        const auto point = [&](std::size_t I) -> const Vec3& {
            return rIn.mPoints[static_cast<std::size_t>(v[I % n])];
        };
        Vec3 mid{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < n; ++i)
            mid = detail::vec3_add(mid, point(i));
        mid = detail::vec3_scale(mid, 1.0 / static_cast<double>(n));
        for (std::size_t i = 0; i < n; ++i) {
            Vec3 normal = detail::vec3_cross(detail::vec3_sub(point(i), mid),
                                             detail::vec3_sub(point(i + 1), mid));
            if (s < 0)
                normal = detail::vec3_scale(normal, -1.0);
            const double along = detail::vec3_dot(normal, step);
            if (along > 0.0)
                reach = std::min(
                    reach,
                    std::max(0.0, detail::vec3_dot(normal, detail::vec3_sub(mid, rFrom)) / along));
        }
    }
    return detail::vec3_add(rFrom, detail::vec3_scale(step, reach));
}

IsoDualInput iso_dual_prepare(const Mesh& rMesh, const std::string& rArray,
                              const std::optional<int>& rComponent, const std::string& rGradient) {
    IsoDualInput in;
    in.mFaces = detail::build_global_faces(rMesh);
    if (in.mFaces.NumCells() == 0)
        throw std::invalid_argument(
            "meshio++: isosurface: method \"dual\" needs volume cells; use \"tetra\" for a "
            "surface mesh");
    if (in.mFaces.mNumNonManifold != 0)
        throw std::invalid_argument(
            "meshio++: isosurface: method \"dual\": " + std::to_string(in.mFaces.mNumNonManifold) +
            " faces are shared by three or more cells");
    const std::size_t n = rMesh.NumPoints(), dim = rMesh.PointDim();
    const NDArray& a = rMesh.PointData(rArray);
    const std::size_t rows = detail::rows(a);
    const std::size_t comp = rows == 0 ? 0 : a.Size() / rows;
    if (comp == 0)
        throw std::invalid_argument("meshio++: isosurface: '" + rArray + "' carries no values");
    iso_scalarize(a, 0, comp, rComponent);
    in.mField.resize(n);
    in.mPoints.resize(n);
    parallel_for(n, [&](std::size_t i) {
        in.mField[i] = iso_scalarize(a, i, comp, rComponent);
        in.mPoints[i] = detail::read_point(rMesh.Points(), dim, static_cast<std::int64_t>(i));
    });
    if (!rGradient.empty()) {
        if (!rMesh.HasPointData(rGradient))
            throw std::invalid_argument(
                data_unknown_key_message(rMesh, DataLocation::Point, rGradient));
        const NDArray& g = rMesh.PointData(rGradient);
        if (g.Size() != 3 * n)
            throw std::invalid_argument("meshio++: isosurface: the gradient '" + rGradient +
                                        "' must have three components per point");
        in.mGradient.resize(n);
        parallel_for(n, [&](std::size_t i) {
            for (std::size_t k = 0; k < 3; ++k)
                in.mGradient[i][k] = detail::read_double(g, 3 * i + k);
        });
    }
    in.mBases = detail::block_bases(rMesh);
    return in;
}

// One contour, laid out as marching_cut lays out a section: triangle and quad
// blocks, the point data interpolated, the cell data of the parents. Without a
// face there is no block.
Mesh iso_dual_cut(const Mesh& rMesh, const IsoDualInput& rIn, double Isovalue, bool RecordParents,
                  IsosurfaceReport& rReport) {
    std::vector<double> value(rIn.mField.size());
    parallel_for(value.size(), [&](std::size_t i) { value[i] = rIn.mField[i] - Isovalue; });
    const detail::DualContour contour = detail::dual_contour(rIn.mFaces, value);
    detail::DualContourHermite cut;
    if (rIn.mGradient.empty()) {
        cut.mAt = detail::dual_contour_at_crossings(contour, value, rIn.mPoints);
        cut.mNormals = detail::dual_contour_gradients(contour, rIn.mFaces, rIn.mPoints, value);
    } else {
        cut = detail::dual_contour_hermite(contour, value, rIn.mPoints, rIn.mGradient);
    }
    std::vector<Vec3> creases;
    std::vector<Vec3> points = detail::dual_contour_place(
        contour, cut.mAt, cut.mNormals, kIsoDualRank,
        [&](std::int64_t Cell, const Vec3& rFrom, const Vec3& rTo) {
            return iso_dual_clamp(rIn, Cell, rFrom, rTo);
        },
        !rIn.mGradient.empty(), rIn.mGradient.empty() ? nullptr : &creases);
    detail::DualContourUncrossed uncrossed;
    const detail::DualContourFaces faces =
        detail::dual_contour_uncross(contour, cut.mAt, points, uncrossed, creases);
    rReport.mNumVerticesPulled += uncrossed.mNumPulled;
    rReport.mNumCrossingFaces += uncrossed.mNumCrossingFaces;
    // A vertex no polygon uses lies in a boundary cell: not part of the surface.
    std::vector<std::int64_t> id(points.size(), -1);
    for (const auto& f : faces.mFaces)
        for (const std::int64_t v : f)
            if (v >= 0)
                id[static_cast<std::size_t>(v)] = 0;
    std::vector<std::size_t> kept;
    for (std::size_t v = 0; v < id.size(); ++v)
        if (id[v] == 0) {
            id[v] = static_cast<std::int64_t>(kept.size());
            kept.push_back(v);
        }

    Mesh out;
    const std::size_t np = kept.size();
    NDArray xyz = NDArray::Uninit(DType::Float64, {np, std::size_t{3}});
    parallel_for(np, [&](std::size_t i) {
        for (std::size_t k = 0; k < 3; ++k)
            xyz.As<double>()[3 * i + k] = points[kept[i]][k];
    });
    out.AssignPoints(std::move(xyz));

    // The data of a vertex, from the nodes of its cell; that of a vertex added
    // inside a polygon, from the polygon's corners.
    std::vector<std::vector<std::pair<std::int64_t, double>>> weights(np);
    parallel_for(np, [&](std::size_t i) {
        const std::size_t v = kept[i];
        if (v < contour.NumVertices()) {
            weights[i] = iso_dual_weights(rIn, contour.mVertexCell[v], points[v]);
            return;
        }
        const auto p = static_cast<std::size_t>(faces.mCentreOf[v - contour.NumVertices()]);
        const auto lo = static_cast<std::size_t>(contour.mPolygonStart[p]);
        const auto hi = static_cast<std::size_t>(contour.mPolygonStart[p + 1]);
        for (std::size_t k = lo; k < hi; ++k) {
            const auto c = static_cast<std::size_t>(contour.mPolygonVertices[k]);
            for (auto [node, w] : iso_dual_weights(rIn, contour.mVertexCell[c], points[c]))
                weights[i].emplace_back(node, w / static_cast<double>(hi - lo));
        }
    });
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        const std::size_t rows = detail::rows(a);
        if (rows == 0)
            continue;
        const std::size_t comp = a.Size() / rows;
        std::vector<std::size_t> shape = a.Shape();
        shape[0] = np;
        NDArray to = NDArray::Uninit(DType::Float64, std::move(shape));
        parallel_for(np, [&](std::size_t i) {
            for (std::size_t k = 0; k < comp; ++k) {
                double sum = 0.0;
                for (const auto& [node, w] : weights[i])
                    sum += w * detail::read_double(a, static_cast<std::size_t>(node) * comp + k);
                to.As<double>()[i * comp + k] = sum;
            }
        });
        out.AddPointData(name, std::move(to));
    }

    // The lowest cell around each crossed edge, in the input's numbering.
    std::vector<std::int64_t> parent(contour.mCrossings.size(), -1);
    for (std::size_t p = 0; p < contour.NumPolygons(); ++p) {
        std::int64_t& r_low = parent[static_cast<std::size_t>(contour.mPolygonCrossing[p])];
        for (std::int64_t k = contour.mPolygonStart[p]; k < contour.mPolygonStart[p + 1]; ++k) {
            const std::int64_t c = contour.mVertexCell[static_cast<std::size_t>(
                contour.mPolygonVertices[static_cast<std::size_t>(k)])];
            if (r_low < 0 || c < r_low)
                r_low = c;
        }
    }
    std::vector<std::vector<std::int64_t>> parents;
    for (const std::size_t corners : {std::size_t{3}, std::size_t{4}}) {
        std::vector<std::int64_t> conn;
        std::vector<std::int64_t> from;
        for (std::size_t f = 0; f < faces.mFaces.size(); ++f) {
            if ((faces.mFaces[f][3] < 0) != (corners == 3))
                continue;
            for (std::size_t k = 0; k < corners; ++k)
                conn.push_back(id[static_cast<std::size_t>(faces.mFaces[f][k])]);
            from.push_back(rIn.mFaces.mCellToGlobal[static_cast<std::size_t>(
                parent[static_cast<std::size_t>(faces.mCrossing[f])])]);
        }
        if (from.empty())
            continue;
        NDArray block = NDArray::Uninit(DType::Int64, {from.size(), corners});
        std::copy(conn.begin(), conn.end(), block.As<std::int64_t>());
        out.AddCellBlock(cell_type_name(corners == 3 ? CellType::Triangle : CellType::Quad),
                         std::move(block));
        parents.push_back(std::move(from));
    }
    if (parents.empty())
        return out;
    for (const std::string& name : rMesh.CellDataNames()) {
        // The type and row shape of the first volume block stand for all.
        const std::size_t first =
            detail::global_to_block_row(rIn.mBases, rIn.mFaces.mCellToGlobal[0]).first;
        const NDArray& a0 = rMesh.CellData(name, first);
        const std::size_t rows0 = detail::rows(a0);
        const std::size_t comp = rows0 == 0 ? 0 : a0.Size() / rows0;
        const std::size_t row_bytes = comp * dtype_size(a0.Dtype());
        std::vector<NDArray> blocks;
        for (const std::vector<std::int64_t>& from : parents) {
            std::vector<std::size_t> shape = a0.Shape();
            shape[0] = from.size();
            NDArray to = NDArray::Uninit(a0.Dtype(), std::move(shape));
            for (std::size_t i = 0; i < from.size(); ++i) {
                const auto [b, row] = detail::global_to_block_row(rIn.mBases, from[i]);
                const NDArray& a = rMesh.CellData(name, b);
                if (a.Dtype() != a0.Dtype())
                    throw std::invalid_argument("meshio++: isosurface: the blocks of cell_data '" +
                                                name + "' differ in type");
                std::memcpy(to.Data() + i * row_bytes,
                            a.Data() + static_cast<std::size_t>(row) * row_bytes, row_bytes);
            }
            blocks.push_back(std::move(to));
        }
        out.AddCellData(name, std::move(blocks));
    }
    if (RecordParents) {
        std::vector<NDArray> blocks;
        for (const std::vector<std::int64_t>& from : parents) {
            NDArray to = NDArray::Uninit(DType::Int64, {from.size()});
            std::copy(from.begin(), from.end(), to.As<std::int64_t>());
            blocks.push_back(std::move(to));
        }
        out.AddCellData("iso:parent_cell", std::move(blocks));
    }
    return out;
}

}  // namespace

IsosurfaceMethod isosurface_method_from_name(const std::string& rName) {
    if (rName == "tetra")
        return IsosurfaceMethod::Tetra;
    if (rName == "dual")
        return IsosurfaceMethod::Dual;
    throw std::invalid_argument("meshio++: isosurface: unknown method '" + rName +
                                "'; use 'tetra' or 'dual'");
}

Mesh isosurface(const Mesh& rMesh, const IsosurfaceOptions& rOptions) {
    return isosurface(rMesh, rOptions, IsosurfaceMethod::Tetra);
}

Mesh isosurface(const Mesh& rMesh, const IsosurfaceOptions& rOptions, IsosurfaceMethod Method,
                const std::string& rGradient) {
    IsosurfaceReport report;
    return isosurface(rMesh, rOptions, Method, rGradient, report);
}

Mesh isosurface(const Mesh& rMesh, const IsosurfaceOptions& rOptions, IsosurfaceMethod Method,
                const std::string& rGradient, IsosurfaceReport& rReport) {
    rReport = IsosurfaceReport{};
    if (Method == IsosurfaceMethod::Tetra && !rGradient.empty())
        throw std::invalid_argument(
            "meshio++: isosurface: a gradient needs method 'dual'; 'tetra' does not use it");
    if (rOptions.mArrayName.empty())
        throw std::invalid_argument("meshio++: isosurface: an array name is required");
    if (rOptions.mIsovalues.empty())
        throw std::invalid_argument("meshio++: isosurface: at least one isovalue is required");
    for (double v : rOptions.mIsovalues)
        if (!std::isfinite(v))
            throw std::invalid_argument("meshio++: isosurface: isovalues must be finite");

    // A cell field is piecewise constant: there is no crossing to locate inside
    // a cell, so there is no level set to draw. Say so by name rather than
    // reporting "unknown array", and name the conversion that fixes it.
    if (!rMesh.HasPointData(rOptions.mArrayName)) {
        if (rMesh.HasCellData(rOptions.mArrayName))
            throw std::invalid_argument(
                "meshio++: isosurface: '" + rOptions.mArrayName +
                "' is cell_data, which is piecewise constant and has no level set; convert it "
                "first with cell_data_to_point_data (CLI: meshioplusplus data to-point)");
        throw std::invalid_argument(
            data_unknown_key_message(rMesh, DataLocation::Point, rOptions.mArrayName));
    }

    // Ascending, de-duplicated: contours are emitted in ascending order, and a
    // repeated isovalue would otherwise emit the same contour twice.
    std::vector<double> isovalues = rOptions.mIsovalues;
    std::sort(isovalues.begin(), isovalues.end());
    isovalues.erase(std::unique(isovalues.begin(), isovalues.end()), isovalues.end());

    // High-order field isocontours (roadmap 15.3.4): when the mesh contains
    // order >= 2 cells, subdivide them on a fine reference lattice (sampling
    // geometry and fields via the exact high-order shape functions) so the
    // level set follows the true polynomial field rather than the linear corners.
    bool has_high_order = false;
    int max_ho_order = 1;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        if (cb.NumCells() == 0 || cb.IsRagged())
            continue;
        detail::ReferenceElementInfo info;
        if (detail::reference_element_info(cell_type_from_name(cb.Type()), cb.NodesPerCell(),
                                           info) &&
            info.mOrder >= 2) {
            has_high_order = true;
            max_ho_order = std::max(max_ho_order, info.mOrder);
        }
    }

    if (Method == IsosurfaceMethod::Dual) {
        if (has_high_order)
            throw std::invalid_argument(
                "meshio++: isosurface: method \"dual\" needs linear cells; linearize the mesh "
                "first (convert_cells) or use \"tetra\"");
        const IsoDualInput input =
            iso_dual_prepare(rMesh, rOptions.mArrayName, rOptions.mComponent, rGradient);
        std::vector<IsoContour> contours;
        Mesh empty_like;
        for (std::size_t k = 0; k < isovalues.size(); ++k) {
            Mesh section =
                iso_dual_cut(rMesh, input, isovalues[k], rOptions.mRecordParentIds, rReport);
            if (section.NumCellBlocks() != 0)
                contours.push_back(
                    IsoContour{std::move(section), isovalues[k], static_cast<std::int64_t>(k)});
            else
                empty_like = std::move(section);
        }
        detail::warn_regions_dropped(rMesh, "isosurface");
        if (rReport.mNumCrossingFaces != 0)
            log::warn(
                "meshio++: isosurface: {} faces still pass through others; a finer mesh resolves "
                "them",
                rReport.mNumCrossingFaces);
        if (contours.empty())
            return empty_like;
        const NDArray& a = rMesh.PointData(rOptions.mArrayName);
        const bool exact = rOptions.mComponent.has_value() || a.Size() == rMesh.NumPoints();
        return iso_concat_contours(contours, 3, exact ? rOptions.mArrayName : std::string(),
                                   rOptions.mComponent);
    }

    Mesh ho_work;
    const Mesh* p_source = &rMesh;
    if (has_high_order) {
        // Subdivide every high-order block into linear sub-cells via reference_element.
        const int n_sub = std::max(2 * max_ho_order, 4);
        const NDArray& pts_in = rMesh.Points();
        const std::size_t pdim = rMesh.PointDim();
        const NDArray& arr_in = rMesh.PointData(rOptions.mArrayName);
        const std::size_t arr_rows = detail::rows(arr_in);
        const std::size_t arr_comp = arr_rows == 0 ? 0 : arr_in.Size() / arr_rows;

        std::vector<detail::Vec3> sub_pts;
        std::vector<double> sub_field;
        std::vector<std::int64_t> sub_tris;
        std::vector<std::int64_t> sub_tets;
        const double inv_n = 1.0 / static_cast<double>(n_sub);

        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const auto cb = rMesh.Cells(b);
            if (cb.NumCells() == 0 || cb.IsRagged())
                continue;
            const std::size_t k = cb.NodesPerCell();
            const CellType ct = cell_type_from_name(cb.Type());
            const NDArray& conn = cb.Conn();
            detail::ReferenceElementInfo info;
            if (!detail::reference_element_info(ct, k, info))
                continue;

            for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                std::vector<std::int64_t> nids(k);
                std::vector<detail::Vec3> cpts(k);
                std::vector<double> cvals(k * arr_comp);
                for (std::size_t i = 0; i < k; ++i) {
                    nids[i] = detail::read_int(conn, c * k + i);
                    const auto u = static_cast<std::size_t>(nids[i]);
                    cpts[i] = {detail::read_double(pts_in, u * pdim + 0),
                               pdim > 1 ? detail::read_double(pts_in, u * pdim + 1) : 0.0,
                               pdim > 2 ? detail::read_double(pts_in, u * pdim + 2) : 0.0};
                    for (std::size_t comp = 0; comp < arr_comp; ++comp)
                        cvals[i * arr_comp + comp] =
                            detail::read_double(arr_in, u * arr_comp + comp);
                }

                auto add_node = [&](const std::array<double, 3>& rXi) -> std::int64_t {
                    std::vector<double> nv;
                    std::vector<std::array<double, 3>> ng;
                    detail::eval_reference_shape(ct, k, rXi, nv, ng);
                    detail::Vec3 p{0.0, 0.0, 0.0};
                    for (std::size_t i = 0; i < k; ++i) {
                        p[0] += nv[i] * cpts[i][0];
                        p[1] += nv[i] * cpts[i][1];
                        p[2] += nv[i] * cpts[i][2];
                    }
                    const auto id = static_cast<std::int64_t>(sub_pts.size());
                    sub_pts.push_back(p);
                    for (std::size_t comp = 0; comp < arr_comp; ++comp) {
                        double v = 0.0;
                        for (std::size_t i = 0; i < k; ++i)
                            v += nv[i] * cvals[i * arr_comp + comp];
                        sub_field.push_back(v);
                    }
                    return id;
                };

                if (info.mShape == lagrange::Shape::Quad) {
                    std::vector<std::int64_t> grid(
                        static_cast<std::size_t>((n_sub + 1) * (n_sub + 1)));
                    for (int j = 0; j <= n_sub; ++j)
                        for (int i = 0; i <= n_sub; ++i)
                            grid[static_cast<std::size_t>(j * (n_sub + 1) + i)] =
                                add_node({i * inv_n, j * inv_n, 0.0});
                    for (int j = 0; j < n_sub; ++j) {
                        for (int i = 0; i < n_sub; ++i) {
                            const std::int64_t v00 =
                                grid[static_cast<std::size_t>(j * (n_sub + 1) + i)];
                            const std::int64_t v10 =
                                grid[static_cast<std::size_t>(j * (n_sub + 1) + i + 1)];
                            const std::int64_t v11 =
                                grid[static_cast<std::size_t>((j + 1) * (n_sub + 1) + i + 1)];
                            const std::int64_t v01 =
                                grid[static_cast<std::size_t>((j + 1) * (n_sub + 1) + i)];
                            sub_tris.insert(sub_tris.end(), {v00, v10, v11, v00, v11, v01});
                        }
                    }
                } else if (info.mShape == lagrange::Shape::Triangle) {
                    std::vector<std::vector<std::int64_t>> row_ids(
                        static_cast<std::size_t>(n_sub + 1));
                    for (int j = 0; j <= n_sub; ++j) {
                        row_ids[static_cast<std::size_t>(j)].resize(
                            static_cast<std::size_t>(n_sub - j + 1));
                        for (int i = 0; i <= n_sub - j; ++i)
                            row_ids[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                                add_node({i * inv_n, j * inv_n, 0.0});
                    }
                    for (int j = 0; j < n_sub; ++j) {
                        for (int i = 0; i < n_sub - j; ++i) {
                            const std::int64_t a =
                                row_ids[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
                            const std::int64_t inner_b = row_ids[static_cast<std::size_t>(j)]
                                                                [static_cast<std::size_t>(i + 1)];
                            const std::int64_t d = row_ids[static_cast<std::size_t>(j + 1)]
                                                          [static_cast<std::size_t>(i)];
                            sub_tris.insert(sub_tris.end(), {a, inner_b, d});
                            if (i + 1 < n_sub - j) {
                                const std::int64_t e = row_ids[static_cast<std::size_t>(j + 1)]
                                                              [static_cast<std::size_t>(i + 1)];
                                sub_tris.insert(sub_tris.end(), {inner_b, e, d});
                            }
                        }
                    }
                } else if (info.mShape == lagrange::Shape::Hexahedron) {
                    const int s = n_sub + 1;
                    std::vector<std::int64_t> grid(static_cast<std::size_t>(s * s * s));
                    for (int kk = 0; kk <= n_sub; ++kk)
                        for (int j = 0; j <= n_sub; ++j)
                            for (int i = 0; i <= n_sub; ++i)
                                grid[static_cast<std::size_t>((kk * s + j) * s + i)] =
                                    add_node({i * inv_n, j * inv_n, kk * inv_n});
                    for (int kk = 0; kk < n_sub; ++kk) {
                        for (int j = 0; j < n_sub; ++j) {
                            for (int i = 0; i < n_sub; ++i) {
                                auto at = [&](int di, int dj, int dk) {
                                    return grid[static_cast<std::size_t>(
                                        ((kk + dk) * s + (j + dj)) * s + (i + di))];
                                };
                                const std::int64_t v0 = at(0, 0, 0), v1 = at(1, 0, 0),
                                                   v2 = at(1, 1, 0), v3 = at(0, 1, 0),
                                                   v4 = at(0, 0, 1), v5 = at(1, 0, 1),
                                                   v6 = at(1, 1, 1), v7 = at(0, 1, 1);
                                // Kuhn 6-tet decomposition of the sub-cube.
                                sub_tets.insert(sub_tets.end(),
                                                {v0, v1, v2, v6, v0, v2, v3, v6, v0, v3, v7, v6,
                                                 v0, v7, v4, v6, v0, v4, v5, v6, v0, v5, v1, v6});
                            }
                        }
                    }
                } else if (info.mShape == lagrange::Shape::Tetra) {
                    // Recursive Kuhn subdivision of the reference tet via integer lattice.
                    const int s = n_sub + 1;
                    std::vector<std::int64_t> grid(static_cast<std::size_t>(s * s * s), -1);
                    for (int kk = 0; kk <= n_sub; ++kk)
                        for (int j = 0; j <= n_sub - kk; ++j)
                            for (int i = 0; i <= n_sub - kk - j; ++i)
                                grid[static_cast<std::size_t>((kk * s + j) * s + i)] =
                                    add_node({i * inv_n, j * inv_n, kk * inv_n});
                    auto at = [&](int i, int j, int kk) {
                        return grid[static_cast<std::size_t>((kk * s + j) * s + i)];
                    };
                    for (int kk = 0; kk < n_sub; ++kk) {
                        for (int j = 0; j < n_sub - kk; ++j) {
                            for (int i = 0; i < n_sub - kk - j; ++i) {
                                // Corner upright tet
                                sub_tets.insert(sub_tets.end(),
                                                {at(i, j, kk), at(i + 1, j, kk), at(i, j + 1, kk),
                                                 at(i, j, kk + 1)});
                                // Octahedron inside tet (4 tets) when i+j+kk <= n_sub - 2
                                if (i + j + kk <= n_sub - 2) {
                                    const std::int64_t a = at(i + 1, j, kk);
                                    const std::int64_t b0 = at(i, j + 1, kk);
                                    const std::int64_t c0 = at(i, j, kk + 1);
                                    const std::int64_t d = at(i + 1, j + 1, kk);
                                    const std::int64_t e = at(i + 1, j, kk + 1);
                                    const std::int64_t f = at(i, j + 1, kk + 1);
                                    sub_tets.insert(sub_tets.end(), {a, d, b0, e, b0, d, f, e, b0,
                                                                     f, c0, e, a, b0, c0, e});
                                }
                                // Inverted tet when i+j+kk <= n_sub - 3
                                if (i + j + kk <= n_sub - 3) {
                                    sub_tets.insert(
                                        sub_tets.end(),
                                        {at(i + 1, j + 1, kk), at(i + 1, j, kk + 1),
                                         at(i, j + 1, kk + 1), at(i + 1, j + 1, kk + 1)});
                                }
                            }
                        }
                    }
                }
            }
        }

        if (!sub_pts.empty() && (!sub_tris.empty() || !sub_tets.empty())) {
            NDArray sp(DType::Float64, {sub_pts.size(), pdim});
            double* psp = sp.As<double>();
            for (std::size_t i = 0; i < sub_pts.size(); ++i) {
                psp[i * pdim + 0] = sub_pts[i][0];
                if (pdim > 1)
                    psp[i * pdim + 1] = sub_pts[i][1];
                if (pdim > 2)
                    psp[i * pdim + 2] = sub_pts[i][2];
            }
            ho_work.AssignPoints(std::move(sp));
            if (!sub_tris.empty()) {
                NDArray tc(DType::Int64, {sub_tris.size() / 3, std::size_t{3}});
                std::copy(sub_tris.begin(), sub_tris.end(), tc.As<std::int64_t>());
                ho_work.AddCellBlock(cell_type_name(CellType::Triangle), std::move(tc));
            }
            if (!sub_tets.empty()) {
                NDArray tc(DType::Int64, {sub_tets.size() / 4, std::size_t{4}});
                std::copy(sub_tets.begin(), sub_tets.end(), tc.As<std::int64_t>());
                ho_work.AddCellBlock(cell_type_name(CellType::Tetra), std::move(tc));
            }
            NDArray sf = arr_comp == 1 ? NDArray(DType::Float64, {sub_pts.size()})
                                       : NDArray(DType::Float64, {sub_pts.size(), arr_comp});
            std::copy(sub_field.begin(), sub_field.end(), sf.As<double>());
            ho_work.AddPointData(rOptions.mArrayName, std::move(sf));
            p_source = &ho_work;
        }
    }

    // Simplexify once; every isovalue is cut against the same prepared input.
    const detail::MarchingInput input = detail::marching_prepare(*p_source);
    const Mesh& simp = input.Simp();
    const std::size_t nnodes = simp.NumPoints();
    const std::size_t dim = simp.PointDim();

    // The field rides through simplexify (points are untouched for a linear
    // input; a higher-order one takes the linearization's row subset), so it is
    // resolved against the *simplexified* mesh -- interpolate's rule.
    std::vector<double> field(nnodes, 0.0);
    {
        const NDArray& a = simp.PointData(rOptions.mArrayName);
        const std::size_t src_rows = detail::rows(a);
        const std::size_t comp = src_rows == 0 ? 0 : a.Size() / src_rows;
        if (comp == 0)
            throw std::invalid_argument("meshio++: isosurface: '" + rOptions.mArrayName +
                                        "' carries no values");
        // Validate the component once, outside the loop, so a bad request fails
        // by name rather than n times from inside a parallel region.
        iso_scalarize(a, 0, comp, rOptions.mComponent);
        parallel_for(nnodes, [&](std::size_t g) {
            field[g] = iso_scalarize(a, g, comp, rOptions.mComponent);
        });
    }

    detail::MarchingOptions cut_options;
    cut_options.mProvenanceName = "iso:parent_cell";
    cut_options.mRecordParentIds = rOptions.mRecordParentIds;
    // A level set has no global direction, so faces are wound toward increasing
    // field (slice, which does have one, uses FixedDirection).
    cut_options.mOrientation = detail::MarchingOrientation::FieldGradient;

    std::vector<IsoContour> contours;
    contours.reserve(isovalues.size());
    Mesh empty_like;
    bool have_empty_like = false;
    std::vector<double> dist(nnodes, 0.0);
    for (std::size_t k = 0; k < isovalues.size(); ++k) {
        const double iso = isovalues[k];
        parallel_for(nnodes, [&](std::size_t g) { dist[g] = field[g] - iso; });
        Mesh section = detail::marching_cut(input, dist, cut_options);
        if (section.NumCellBlocks() == 0) {
            // Out of range (or fully collapsed): no contour at this level. Keep
            // the first such result so an all-empty request still returns a mesh
            // carrying the (zero-row) point_data names, exactly like slice.
            if (!have_empty_like) {
                empty_like = std::move(section);
                have_empty_like = true;
            }
            continue;
        }
        contours.push_back(IsoContour{std::move(section), iso, static_cast<std::int64_t>(k)});
    }

    // A level set is newly created geometry: no input point, cell or facet has
    // a counterpart in it, so no named region can be carried across.
    detail::warn_regions_dropped(rMesh, "isosurface");

    if (contours.empty())
        return have_empty_like ? std::move(empty_like) : Mesh{};

    // The contoured array is written exactly, except under a magnitude
    // reduction, where no exact value exists (see isosurface.hpp).
    const std::size_t comp = [&]() {
        const NDArray& a = simp.PointData(rOptions.mArrayName);
        const std::size_t r = detail::rows(a);
        return r == 0 ? std::size_t{0} : a.Size() / r;
    }();
    const bool exact = rOptions.mComponent.has_value() || comp == 1;
    return iso_concat_contours(contours, dim, exact ? rOptions.mArrayName : std::string(),
                               rOptions.mComponent);
}

}  // namespace meshioplusplus
