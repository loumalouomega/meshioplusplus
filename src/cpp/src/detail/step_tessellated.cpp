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

// The AP242 tessellated writer: see detail/step_tessellated.hpp.

// System includes
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

// Project includes
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"

// Project includes (private, not installed)
#include "step_brep.hpp"
#include "step_stream.hpp"
#include "step_tessellated.hpp"
#include "surface_rings.hpp"
#include "union_find.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr const char* kStepTessPrefix = "meshio++: step: ";

/// One use of an edge by a triangle, ordered by the edge.
struct StepTessUse {
    std::int64_t mLo;
    std::int64_t mHi;
    std::size_t mTriangle;
    bool mForward;

    bool operator<(const StepTessUse& rOther) const {
        if (mLo != rOther.mLo)
            return mLo < rOther.mLo;
        return mHi != rOther.mHi ? mHi < rOther.mHi : mTriangle < rOther.mTriangle;
    }
};

/// Per triangle, the face it goes to: its `cad:index`, else its `segment:patch`.
std::vector<std::int64_t> step_tess_faces(const Mesh& rSurface,
                                          const std::vector<std::int64_t>& rCellOf) {
    std::vector<std::int64_t> per_cell, out(rCellOf.size(), 0);
    for (const char* p_name : {"cad:index", "segment:patch"}) {
        if (!rSurface.HasCellData(p_name))
            continue;
        for (std::size_t b = 0; b < rSurface.NumCellBlocks(); ++b) {
            const NDArray& r_values = rSurface.CellData(p_name, b);
            if (r_values.Size() != rSurface.Cells(b).NumCells())
                return out;
            for (std::size_t c = 0; c < r_values.Size(); ++c)
                per_cell.push_back(read_int(r_values, c));
        }
        for (std::size_t t = 0; t < out.size(); ++t)
            out[t] = per_cell[static_cast<std::size_t>(rCellOf[t])];
        break;
    }
    return out;
}

}  // namespace

void write_step_tessellation(const std::string& rPath, const Mesh& rSurface, double LengthUnit) {
    std::size_t total = 0;
    for (const auto cb : rSurface.CellRange())
        total += cb.NumCells();
    SurfaceRings rings;
    try {
        rings = surface_rings(rSurface, std::vector<std::uint8_t>(total, 1), kStepTessPrefix);
    } catch (const std::invalid_argument& r_err) {
        throw WriteError(r_err.what());
    }
    if (rings.NumFaces() < total) {
        log::warn("step: {} cell(s) that are not surface facets (lines, vertices) are dropped",
                  total - rings.NumFaces());
        provenance_note("cells-dropped", "cells that are not surface facets");
    }
    const std::vector<double> xyz = surface_xyz(rSurface);
    // Triangles, a larger ring fanned from its first corner.
    std::vector<std::int64_t> start{0}, nodes, cell_of;
    for (std::size_t f = 0; f < rings.NumFaces(); ++f) {
        const auto first = static_cast<std::size_t>(rings.mStart[f]);
        const auto last = static_cast<std::size_t>(rings.mStart[f + 1]);
        for (std::size_t k = first + 1; k + 1 < last; ++k) {
            const std::int64_t a = rings.mNodes[first], b = rings.mNodes[k],
                               c = rings.mNodes[k + 1];
            if (a == b || b == c || a == c)
                continue;
            nodes.insert(nodes.end(), {a, b, c});
            start.push_back(static_cast<std::int64_t>(nodes.size()));
            cell_of.push_back(rings.mCell[f]);
        }
    }
    const std::size_t nt = cell_of.size();
    if (nt == 0)
        throw WriteError(std::string(kStepTessPrefix) + "no surface facets to write");

    // The pieces joined across edges, and which of them are closed.
    std::vector<StepTessUse> uses;
    uses.reserve(3 * nt);
    for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t u = nodes[3 * t + k], v = nodes[3 * t + (k + 1) % 3];
            uses.push_back({std::min(u, v), std::max(u, v), t, u < v});
        }
    std::sort(uses.begin(), uses.end());
    std::vector<std::size_t> parent(nt);
    for (std::size_t t = 0; t < nt; ++t)
        parent[t] = t;
    std::vector<std::size_t> open;  // a triangle of each edge that closes nothing
    for (std::size_t i = 0, j = 0; i < uses.size(); i = j) {
        for (j = i + 1; j < uses.size() && uses[j].mLo == uses[i].mLo && uses[j].mHi == uses[i].mHi;
             ++j) {
            const std::size_t a = UnionFind<std::size_t>::FindIn(parent, uses[i].mTriangle);
            const std::size_t b = UnionFind<std::size_t>::FindIn(parent, uses[j].mTriangle);
            parent[std::max(a, b)] = std::min(a, b);
        }
        if (j - i != 2 || uses[i].mForward == uses[i + 1].mForward)
            open.push_back(uses[i].mTriangle);
    }
    std::vector<std::size_t> piece_of;
    std::vector<double> volume;
    const std::size_t npieces = step_piece_volumes(
        nt, [&](std::size_t T) { return UnionFind<std::size_t>::FindIn(parent, T); }, start, nodes,
        xyz, piece_of, volume);
    std::vector<std::uint8_t> closed(npieces, 1);
    for (const std::size_t t : open)
        closed[piece_of[t]] = 0;
    std::size_t flipped = 0;
    for (std::size_t p = 0; p < npieces; ++p)
        flipped += closed[p] != 0 && volume[p] < 0.0 ? 1U : 0U;
    if (flipped > 0)
        log::warn("step: {} piece(s) of the surface are wound inwards; written reversed", flipped);

    const std::vector<std::int64_t> face_of = step_tess_faces(rSurface, cell_of);
    std::vector<std::size_t> order(nt);
    for (std::size_t t = 0; t < nt; ++t)
        order[t] = t;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        return piece_of[A] != piece_of[B] ? piece_of[A] < piece_of[B] : face_of[A] < face_of[B];
    });

    StepStream st(rPath, "meshio++ tessellation", LengthUnit, StepSchema::Ap242);
    std::vector<std::int64_t> items;
    // The place of a point in the list written last, looked up by point id.
    std::vector<std::int64_t> place(xyz.size() / 3, 0);
    auto listed = [&](std::size_t First, std::size_t Last) {
        std::vector<std::int64_t> points;
        for (std::size_t i = First; i < Last; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                points.push_back(nodes[3 * order[i] + k]);
        std::sort(points.begin(), points.end());
        points.erase(std::unique(points.begin(), points.end()), points.end());
        return points;
    };
    std::size_t solids = 0, shells = 0;
    for (std::size_t i = 0, end = 0; i < nt; i = end) {
        const std::size_t piece = piece_of[order[i]];
        for (end = i; end < nt && piece_of[order[end]] == piece;)
            ++end;
        const std::vector<std::int64_t> points = listed(i, end);
        std::string text;
        for (const std::int64_t p : points) {
            const double* p_point = &xyz[static_cast<std::size_t>(p) * 3];
            for (int k = 0; k < 3; ++k)
                if (!std::isfinite(p_point[k]))
                    throw WriteError(std::string(kStepTessPrefix) + "a coordinate is not finite");
            text += (text.empty() ? "" : ",") + StepStream::Triple(p_point);
        }
        const std::int64_t coordinates =
            st.Ent("COORDINATES_LIST(''," + std::to_string(points.size()) + ",(" + text + "))");
        const bool reverse = closed[piece] != 0 && volume[piece] < 0.0;
        std::string faces;
        for (std::size_t j = i, stop = i; j < end; j = stop) {
            const std::int64_t face = face_of[order[j]];
            for (stop = j; stop < end && face_of[order[stop]] == face;)
                ++stop;
            // The face's points, as places in the piece's list, then its
            // corners, as places among the face's points.
            const std::vector<std::int64_t> used = listed(j, stop);
            for (std::size_t k = 0; k < points.size(); ++k)
                place[static_cast<std::size_t>(points[k])] = static_cast<std::int64_t>(k + 1);
            std::string index, triangles;
            for (const std::int64_t p : used)
                index +=
                    (index.empty() ? "" : ",") + std::to_string(place[static_cast<std::size_t>(p)]);
            for (std::size_t k = 0; k < used.size(); ++k)
                place[static_cast<std::size_t>(used[k])] = static_cast<std::int64_t>(k + 1);
            for (std::size_t k = j; k < stop; ++k) {
                const std::int64_t* p = &nodes[3 * order[k]];
                triangles += triangles.empty() ? "(" : ",(";
                for (std::size_t c = 0; c < 3; ++c)
                    triangles +=
                        (c ? "," : "") +
                        std::to_string(place[static_cast<std::size_t>(p[reverse ? 2 - c : c])]);
                triangles += ")";
            }
            const std::int64_t id =
                st.Ent("TRIANGULATED_FACE(''," + StepStream::Ref(coordinates) + "," +
                       std::to_string(used.size()) + ",(),$,(" + index + "),(" + triangles + "))");
            faces += (faces.empty() ? "" : ",") + StepStream::Ref(id);
        }
        const bool solid = closed[piece] != 0;
        const std::string name =
            solid ? "solid" + std::to_string(++solids) : "shell" + std::to_string(++shells);
        items.push_back(st.Ent(std::string(solid ? "TESSELLATED_SOLID" : "TESSELLATED_SHELL") +
                               "('" + name + "',(" + faces + "),$)"));
    }
    st.FinishTessellated(items);
}

}  // namespace meshioplusplus::detail
