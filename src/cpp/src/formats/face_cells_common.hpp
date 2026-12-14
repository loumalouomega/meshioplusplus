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

#pragma once

/**
 * @file formats/face_cells_common.hpp
 * @brief Volume cells from their faces: the kernel shared by the readers of
 *        face-based formats (OpenFOAM `polyMesh`, ANSYS Fluent `.msh`).
 *
 * A cell is given as its faces, each a list of point ids wound so that its
 * right-hand normal points out of the cell. Tetrahedra, pyramids, wedges and
 * hexahedra come back in meshio++'s (VTK) node order with a positive volume --
 * the orientation is checked geometrically, so a flipped input face does not
 * invert the cell; anything else is reported as a polyhedron and the caller
 * keeps its outward faces. `polygon_from_edges` does the 2-D counterpart.
 *
 * A **format-private** header (the `gid_common.hpp` precedent): it sits beside
 * the `.cpp` files, is never installed, and lives in a *named* namespace
 * because the amalgamation concatenates every source into one translation
 * unit. Twin of `src/python/meshioplusplus/_face_cells.py`.
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include "meshioplusplus/detail/geometry.hpp"

namespace meshioplusplus {
namespace face_cells {

using Face = std::vector<std::int64_t>;
using P3 = std::vector<std::array<double, 3>>;

inline std::array<double, 3> sub(const std::array<double, 3>& rA, const std::array<double, 3>& rB) {
    return {rA[0] - rB[0], rA[1] - rB[1], rA[2] - rB[2]};
}

inline std::size_t unique_node_count_spans(const std::span<const std::int64_t>* pFaces,
                                           std::size_t NumFaces) {
    std::size_t total = 0;
    for (std::size_t i = 0; i < NumFaces; ++i)
        total += pFaces[i].size();
    std::array<std::int64_t, 64> stack_buf{};
    std::vector<std::int64_t> heap_buf;
    std::int64_t* buf = stack_buf.data();
    if (total > stack_buf.size()) {
        heap_buf.resize(total);
        buf = heap_buf.data();
    }
    std::size_t k = 0;
    for (std::size_t i = 0; i < NumFaces; ++i)
        for (std::int64_t v : pFaces[i])
            buf[k++] = v;
    std::sort(buf, buf + total);
    return static_cast<std::size_t>(std::unique(buf, buf + total) - buf);
}

inline std::size_t unique_node_count(const std::vector<Face>& rFaces) {
    std::size_t total = 0;
    for (const auto& f : rFaces)
        total += f.size();
    std::array<std::int64_t, 64> stack_buf{};
    std::vector<std::int64_t> heap_buf;
    std::int64_t* buf = stack_buf.data();
    if (total > stack_buf.size()) {
        heap_buf.resize(total);
        buf = heap_buf.data();
    }
    std::size_t k = 0;
    for (const auto& f : rFaces)
        for (std::int64_t v : f)
            buf[k++] = v;
    std::sort(buf, buf + total);
    return static_cast<std::size_t>(std::unique(buf, buf + total) - buf);
}

// Returns the ordered top ring, or empty if ambiguous.
inline std::vector<std::int64_t> match_top_spans(std::span<const std::int64_t> rBottom,
                                                 const std::span<const std::int64_t>* pOriented,
                                                 std::size_t NumFaces) {
    auto in_bottom = [&](std::int64_t v) {
        for (std::int64_t b : rBottom)
            if (b == v)
                return true;
        return false;
    };
    std::vector<std::int64_t> top;
    top.reserve(rBottom.size());
    for (std::int64_t b : rBottom) {
        std::int64_t match = -1;
        bool has_match = false;
        for (std::size_t fi = 0; fi < NumFaces; ++fi) {
            const auto f = pOriented[fi];
            const std::size_t m = f.size();
            for (std::size_t i = 0; i < m; ++i) {
                if (f[i] != b)
                    continue;
                const std::int64_t nbrs[2] = {f[(i + m - 1) % m], f[(i + 1) % m]};
                for (std::int64_t x : nbrs) {
                    if (in_bottom(x))
                        continue;
                    if (!has_match) {
                        match = x;
                        has_match = true;
                    } else if (match != x) {
                        return {};
                    }
                }
            }
        }
        if (!has_match)
            return {};
        top.push_back(match);
    }
    return top;
}

inline std::vector<std::int64_t> match_top(const Face& rBottom,
                                           const std::vector<Face>& rOriented) {
    std::array<std::span<const std::int64_t>, 8> spans{};
    std::vector<std::span<const std::int64_t>> heap_spans;
    std::span<const std::int64_t>* sp = spans.data();
    if (rOriented.size() > spans.size()) {
        heap_spans.resize(rOriented.size());
        sp = heap_spans.data();
    }
    for (std::size_t i = 0; i < rOriented.size(); ++i)
        sp[i] = rOriented[i];
    return match_top_spans(rBottom, sp, rOriented.size());
}

inline Face build_tetra_spans(const std::span<const std::int64_t>* pOriented, std::size_t NumFaces,
                              const P3& rP) {
    const auto base = pOriented[0];
    std::int64_t apex = -1;
    bool found = false;
    for (std::size_t fi = 1; fi < NumFaces && !found; ++fi) {
        for (std::int64_t v : pOriented[fi]) {
            if (v != base[0] && v != base[1] && v != base[2]) {
                apex = v;
                found = true;
                break;
            }
        }
    }
    if (!found)
        return {};
    Face n = {base[0], base[1], base[2], apex};
    if (detail::triple_product(
            sub(rP[static_cast<std::size_t>(n[1])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[2])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[3])], rP[static_cast<std::size_t>(n[0])])) < 0)
        n = {base[0], base[2], base[1], apex};
    return n;
}

inline Face build_tetra(const std::vector<Face>& rOriented, const P3& rP) {
    std::array<std::span<const std::int64_t>, 4> spans{};
    for (std::size_t i = 0; i < 4; ++i)
        spans[i] = rOriented[i];
    return build_tetra_spans(spans.data(), 4, rP);
}

inline Face build_pyramid_spans(const std::span<const std::int64_t>* pOriented,
                                std::size_t NumFaces, const P3& rP) {
    std::span<const std::int64_t> quad;
    for (std::size_t fi = 0; fi < NumFaces; ++fi)
        if (pOriented[fi].size() == 4) {
            quad = pOriented[fi];
            break;
        }
    if (quad.size() != 4)
        return {};
    std::int64_t apex = -1;
    bool found = false;
    for (std::size_t fi = 0; fi < NumFaces && !found; ++fi) {
        for (std::int64_t v : pOriented[fi]) {
            if (v != quad[0] && v != quad[1] && v != quad[2] && v != quad[3]) {
                apex = v;
                found = true;
                break;
            }
        }
    }
    if (!found)
        return {};
    Face n = {quad[0], quad[1], quad[2], quad[3], apex};
    if (detail::triple_product(
            sub(rP[static_cast<std::size_t>(n[1])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[3])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[4])], rP[static_cast<std::size_t>(n[0])])) < 0)
        n = {quad[0], quad[3], quad[2], quad[1], apex};
    return n;
}

inline Face build_pyramid(const std::vector<Face>& rOriented, const P3& rP) {
    std::array<std::span<const std::int64_t>, 5> spans{};
    for (std::size_t i = 0; i < 5; ++i)
        spans[i] = rOriented[i];
    return build_pyramid_spans(spans.data(), 5, rP);
}

inline Face build_wedge_spans(const std::span<const std::int64_t>* pOriented, std::size_t NumFaces,
                              const P3& rP) {
    std::span<const std::int64_t> bottom;
    for (std::size_t fi = 0; fi < NumFaces; ++fi)
        if (pOriented[fi].size() == 3) {
            bottom = pOriented[fi];
            break;
        }
    if (bottom.size() != 3)
        return {};
    std::vector<std::int64_t> top = match_top_spans(bottom, pOriented, NumFaces);
    if (top.empty())
        return {};
    Face n = {bottom[0], bottom[1], bottom[2], top[0], top[1], top[2]};
    if (detail::triple_product(
            sub(rP[static_cast<std::size_t>(n[1])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[2])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[3])], rP[static_cast<std::size_t>(n[0])])) < 0)
        n = {bottom[0], bottom[2], bottom[1], top[0], top[2], top[1]};
    return n;
}

inline Face build_wedge(const std::vector<Face>& rOriented, const P3& rP) {
    std::array<std::span<const std::int64_t>, 5> spans{};
    for (std::size_t i = 0; i < 5; ++i)
        spans[i] = rOriented[i];
    return build_wedge_spans(spans.data(), 5, rP);
}

inline Face build_hexahedron_spans(const std::span<const std::int64_t>* pOriented,
                                   std::size_t NumFaces, const P3& rP) {
    std::span<const std::int64_t> bottom;
    for (std::size_t fi = 0; fi < NumFaces; ++fi)
        if (pOriented[fi].size() == 4) {
            bottom = pOriented[fi];
            break;
        }
    if (bottom.size() != 4)
        return {};
    std::vector<std::int64_t> top = match_top_spans(bottom, pOriented, NumFaces);
    if (top.empty())
        return {};
    Face n = {bottom[0], bottom[1], bottom[2], bottom[3], top[0], top[1], top[2], top[3]};
    if (detail::triple_product(
            sub(rP[static_cast<std::size_t>(n[1])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[3])], rP[static_cast<std::size_t>(n[0])]),
            sub(rP[static_cast<std::size_t>(n[4])], rP[static_cast<std::size_t>(n[0])])) < 0)
        n = {bottom[0], bottom[3], bottom[2], bottom[1], top[0], top[3], top[2], top[1]};
    return n;
}

inline Face build_hexahedron(const std::vector<Face>& rOriented, const P3& rP) {
    std::array<std::span<const std::int64_t>, 6> spans{};
    for (std::size_t i = 0; i < 6; ++i)
        spans[i] = rOriented[i];
    return build_hexahedron_spans(spans.data(), 6, rP);
}

inline std::pair<std::string, Face> reconstruct_cell_spans(
    const std::span<const std::int64_t>* pOriented, std::size_t NumFaces, const P3& rP);

// Classify a cell from spans (zero-copy, zero-alloc for standard cells).
inline void reconstruct_cell_inline(const std::span<const std::int64_t>* pOriented,
                                    std::size_t NumFaces, const P3& rP,
                                    std::array<std::int64_t, 8>& rConn, std::uint8_t& rLen,
                                    std::string& rType) {
    rLen = 0;
    for (std::size_t i = 0; i < NumFaces; ++i) {
        if (pOriented[i].size() < 3) {
            rType = "invalid";
            return;
        }
    }
    const std::size_t np = unique_node_count_spans(pOriented, NumFaces);
    if (NumFaces == 4 && np == 4) {
        rType = "tetra";
        const auto base = pOriented[0];
        std::int64_t apex = -1;
        bool found = false;
        for (std::size_t fi = 1; fi < NumFaces && !found; ++fi) {
            for (std::int64_t v : pOriented[fi]) {
                if (v != base[0] && v != base[1] && v != base[2]) {
                    apex = v;
                    found = true;
                    break;
                }
            }
        }
        if (!found)
            return;
        rConn[0] = base[0];
        rConn[1] = base[1];
        rConn[2] = base[2];
        rConn[3] = apex;
        if (detail::triple_product(
                sub(rP[static_cast<std::size_t>(rConn[1])], rP[static_cast<std::size_t>(rConn[0])]),
                sub(rP[static_cast<std::size_t>(rConn[2])], rP[static_cast<std::size_t>(rConn[0])]),
                sub(rP[static_cast<std::size_t>(rConn[3])],
                    rP[static_cast<std::size_t>(rConn[0])])) < 0) {
            std::swap(rConn[1], rConn[2]);
        }
        rLen = 4;
        return;
    }
    auto [t, c] = reconstruct_cell_spans(pOriented, NumFaces, rP);
    rType = std::move(t);
    if (!c.empty() && c.size() <= 8) {
        rLen = static_cast<std::uint8_t>(c.size());
        std::copy_n(c.data(), rLen, rConn.data());
    }
}

// Classify a cell from spans (zero-copy). Returns {meshio type, connectivity}.
inline std::pair<std::string, Face> reconstruct_cell_spans(
    const std::span<const std::int64_t>* pOriented, std::size_t NumFaces, const P3& rP) {
    for (std::size_t i = 0; i < NumFaces; ++i)
        if (pOriented[i].size() < 3)
            return {"invalid", {}};
    const std::size_t np = unique_node_count_spans(pOriented, NumFaces);
    if (NumFaces == 4 && np == 4)
        return {"tetra", build_tetra_spans(pOriented, NumFaces, rP)};
    if (NumFaces == 5 && np == 5)
        return {"pyramid", build_pyramid_spans(pOriented, NumFaces, rP)};
    if (NumFaces == 5 && np == 6)
        return {"wedge", build_wedge_spans(pOriented, NumFaces, rP)};
    if (NumFaces == 6 && np == 8)
        return {"hexahedron", build_hexahedron_spans(pOriented, NumFaces, rP)};
    return {"polyhedron", {}};
}

// Classify a cell. Returns {meshio type, connectivity}. For "polyhedron" the
// connectivity is empty (the caller keeps the oriented faces).
inline std::pair<std::string, Face> reconstruct_cell(const std::vector<Face>& rOriented,
                                                     const P3& rP) {
    std::array<std::span<const std::int64_t>, 16> spans{};
    std::vector<std::span<const std::int64_t>> heap_spans;
    std::span<const std::int64_t>* sp = spans.data();
    if (rOriented.size() > spans.size()) {
        heap_spans.resize(rOriented.size());
        sp = heap_spans.data();
    }
    for (std::size_t i = 0; i < rOriented.size(); ++i)
        sp[i] = rOriented[i];
    return reconstruct_cell_spans(sp, rOriented.size(), rP);
}

// Chain a 2-D cell's boundary edges into one ring of point ids, counter-
// clockwise in the xy plane. Empty when the edges do not close a single loop.
inline Face polygon_from_edges(const std::vector<std::array<std::int64_t, 2>>& rEdges,
                               const P3& rP) {
    if (rEdges.size() < 3)
        return {};
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> next;
    for (const auto& e : rEdges) {
        // Point ids index rP below: one outside it is a malformed face list.
        for (const std::int64_t v : e)
            if (v < 0 || static_cast<std::size_t>(v) >= rP.size())
                return {};
        next[e[0]].push_back(e[1]);
        next[e[1]].push_back(e[0]);
    }
    for (const auto& [node, nbrs] : next)
        if (nbrs.size() != 2)
            return {};
    const std::int64_t start = rEdges[0][0];
    Face ring = {start, rEdges[0][1]};
    while (ring.size() < next.size()) {
        const auto& nbrs = next[ring.back()];
        const std::int64_t c = nbrs[0] != ring[ring.size() - 2] ? nbrs[0] : nbrs[1];
        if (c == start)
            return {};
        ring.push_back(c);
    }
    const auto& last = next[ring.back()];
    if (ring.size() != rEdges.size() || (last[0] != start && last[1] != start))
        return {};
    double area = 0.0;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        const auto& a = rP[static_cast<std::size_t>(ring[i])];
        const auto& b = rP[static_cast<std::size_t>(ring[(i + 1) % ring.size()])];
        area += a[0] * b[1] - b[0] * a[1];
    }
    if (area < 0)
        std::reverse(ring.begin() + 1, ring.end());
    return ring;
}

}  // namespace face_cells
}  // namespace meshioplusplus
