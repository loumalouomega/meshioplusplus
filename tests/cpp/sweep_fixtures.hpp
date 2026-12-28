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

/**
 * @file sweep_fixtures.hpp
 * @brief Profiles and measures shared by the sweep, pillow and quad tests.
 */

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/region.hpp"

namespace sweep_fixtures {

using meshioplusplus::Mesh;
using meshioplusplus::NDArray;

inline void add_cells(Mesh& rMesh, const std::string& rType,
                      const std::vector<std::vector<std::int64_t>>& rRows) {
    rMesh.AddCellBlock(rType, mt::conn_from(rRows));
}

inline NDArray ids(const std::vector<std::int64_t>& rV, std::size_t Cols = 1) {
    std::vector<std::size_t> shape{rV.size() / Cols};
    if (Cols > 1)
        shape.push_back(Cols);
    NDArray a(meshioplusplus::DType::Int64, shape);
    std::copy(rV.begin(), rV.end(), a.As<std::int64_t>());
    return a;
}

/// A disk of N triangles about its centre inside a ring of N quads, in `Cell`
/// regions `core` and `ring`; 2 N + 1 points, the centre first.
inline Mesh disk_with_ring(int N, double Inner, double Outer,
                           const std::array<double, 3>& rCentre = {0.0, 0.0, 0.0}) {
    std::vector<std::vector<double>> pts{{rCentre[0], rCentre[1], rCentre[2]}};
    for (const double r : {Inner, Outer})
        for (int i = 0; i < N; ++i) {
            const double t = 2.0 * std::numbers::pi * i / N;
            pts.push_back({rCentre[0] + r * std::cos(t), rCentre[1] + r * std::sin(t), rCentre[2]});
        }
    std::vector<std::vector<std::int64_t>> tris;
    std::vector<std::vector<std::int64_t>> quads;
    std::vector<std::int64_t> core;
    std::vector<std::int64_t> ring;
    for (std::int64_t i = 0; i < N; ++i) {
        const std::int64_t a = 1 + i;
        const std::int64_t b = 1 + (i + 1) % N;
        tris.push_back({0, a, b});
        quads.push_back({a, a + N, b + N, b});
        core.push_back(i);
        ring.push_back(N + i);
    }
    Mesh m;
    m.AssignPoints(mt::points_from(pts));
    add_cells(m, "triangle", tris);
    add_cells(m, "quad", quads);
    m.AddRegion({"core", meshioplusplus::RegionKind::Cell, ids(core)});
    m.AddRegion({"ring", meshioplusplus::RegionKind::Cell, ids(ring)});
    return m;
}

/// The summed measure of the cells (volume, or area of a surface).
inline double total_volume(const Mesh& rMesh) {
    double sum = 0.0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        for (std::size_t c = 0; c < cells.NumCells(); ++c)
            sum += meshioplusplus::detail::cell_measure(rMesh.Points(), rMesh.PointDim(), cells, c);
    }
    return sum;
}

/// An Nx by Ny grid of unit quads in the plane z = 0, row by row.
inline Mesh quad_grid(std::int64_t Nx, std::int64_t Ny) {
    std::vector<std::vector<double>> pts;
    for (std::int64_t j = 0; j <= Ny; ++j)
        for (std::int64_t i = 0; i <= Nx; ++i)
            pts.push_back({static_cast<double>(i), static_cast<double>(j), 0.0});
    std::vector<std::vector<std::int64_t>> rows;
    for (std::int64_t j = 0; j < Ny; ++j)
        for (std::int64_t i = 0; i < Nx; ++i) {
            const std::int64_t a = j * (Nx + 1) + i;
            rows.push_back({a, a + 1, a + Nx + 2, a + Nx + 1});
        }
    return mt::make_mesh(pts, "quad", rows);
}

/// The cross-section of a C-channel, 8 by 10 cells of about unit size with two
/// bolt holes through its web: quads, with the flanges' last column split into
/// triangles.
struct ChannelProfile {
    std::vector<std::array<double, 2>> mPoints;
    std::vector<std::vector<std::int64_t>> mCells;
};

inline ChannelProfile channel_profile() {
    ChannelProfile c;
    std::map<std::array<int, 2>, std::int64_t> id;
    const auto point = [&](int I, int J) {
        const auto [it, fresh] =
            id.emplace(std::array<int, 2>{I, J}, static_cast<std::int64_t>(c.mPoints.size()));
        if (fresh)
            c.mPoints.push_back({static_cast<double>(I) - 4.0, static_cast<double>(J) - 5.0});
        return it->second;
    };
    const auto in_hole = [](int I, int J) {
        return (I == 1 || I == 2) && (J == 3 || J == 4 || J == 6 || J == 7);
    };
    for (int j = 0; j < 10; ++j)
        for (int i = 0; i < 8; ++i) {
            if ((i >= 4 && j >= 3 && j < 7) || in_hole(i, j))
                continue;
            const std::int64_t a = point(i, j);
            const std::int64_t b = point(i + 1, j);
            const std::int64_t d = point(i, j + 1);
            const std::int64_t e = point(i + 1, j + 1);
            if (i == 7) {
                c.mCells.push_back({a, b, e});
                c.mCells.push_back({a, e, d});
            } else {
                c.mCells.push_back({a, b, e, d});
            }
        }
    for (const int j : {3, 6}) {
        // Eight quads from the square of eight points to the hole.
        const std::array<std::array<int, 2>, 8> ring{
            {{1, j}, {2, j}, {3, j}, {3, j + 1}, {3, j + 2}, {2, j + 2}, {1, j + 2}, {1, j + 1}}};
        const auto first = static_cast<std::int64_t>(c.mPoints.size());
        for (std::int64_t k = 0; k < 8; ++k) {
            const double t = std::numbers::pi * (-0.75 + 0.25 * static_cast<double>(k));
            c.mPoints.push_back({-2.0 + 0.5 * std::cos(t), j - 4.0 + 0.5 * std::sin(t)});
        }
        for (std::int64_t k = 0; k < 8; ++k) {
            const auto& p = ring[static_cast<std::size_t>(k)];
            const auto& q = ring[static_cast<std::size_t>((k + 1) % 8)];
            c.mCells.push_back(
                {point(p[0], p[1]), point(q[0], q[1]), first + (k + 1) % 8, first + k});
        }
    }
    return c;
}

/// Where the profile's point (U, V) is at the part S of the channel's length: a
/// bent axis, 40 degrees of twist, a taper to 0.7 and a tilted, domed end.
inline std::array<double, 3> channel_point(double U, double V, double S) {
    const double scale = 1.0 - 0.3 * S;
    const double turn = 40.0 * std::numbers::pi / 180.0 * S;
    const double x = scale * (U * std::cos(turn) - V * std::sin(turn));
    const double y = scale * (U * std::sin(turn) + V * std::cos(turn));
    return {x + 4.0 * S * S, y, S * (24.0 + 0.3 * x + 0.04 * (x * x + y * y))};
}

/// The skin of the channel in Layers layers, with `Cell` regions `source`,
/// `target` and `wall`. The target's points and cells are numbered backwards
/// and its cells face out; with TargetCells off it is left open.
inline Mesh channel_skin(int Layers, bool TargetCells = true) {
    const ChannelProfile profile = channel_profile();
    const auto n = static_cast<std::int64_t>(profile.mPoints.size());
    std::map<std::array<std::int64_t, 2>, int> uses;
    std::vector<std::array<std::int64_t, 2>> rim;
    for (const auto& c : profile.mCells)
        for (std::size_t i = 0; i < c.size(); ++i) {
            const std::int64_t a = c[i];
            const std::int64_t b = c[(i + 1) % c.size()];
            ++uses[{std::min(a, b), std::max(a, b)}];
        }
    std::map<std::int64_t, std::int64_t> slot;
    for (const auto& [e, count] : uses)
        if (count == 1) {
            rim.push_back(e);
            for (const std::int64_t p : e)
                slot.emplace(p, 0);
        }
    std::int64_t next = 0;
    for (auto& [p, s] : slot)
        s = next++;
    std::vector<std::vector<double>> pts;
    const auto put = [&](std::int64_t P, double S) {
        const auto x = channel_point(profile.mPoints[static_cast<std::size_t>(P)][0],
                                     profile.mPoints[static_cast<std::size_t>(P)][1], S);
        pts.push_back({x[0], x[1], x[2]});
    };
    for (std::int64_t p = 0; p < n; ++p)
        put(p, 0.0);
    for (std::int64_t p = n - 1; p >= 0; --p)
        put(p, 1.0);
    for (int l = 1; l < Layers; ++l)
        for (const auto& [p, s] : slot)
            put(p, static_cast<double>(l) / Layers);
    const auto at = [&](std::int64_t P, int L) {
        if (L == 0)
            return P;
        if (L == Layers)
            return 2 * n - 1 - P;
        return 2 * n + (L - 1) * next + slot.at(P);
    };
    std::vector<std::vector<std::int64_t>> quads;
    std::vector<std::vector<std::int64_t>> tris;
    std::array<std::vector<std::int64_t>, 3> quad_ids;  // source, target, wall
    std::array<std::vector<std::int64_t>, 3> tri_ids;
    const auto add = [&](const std::vector<std::int64_t>& rC, std::size_t Region) {
        auto& cells = rC.size() == 4 ? quads : tris;
        (rC.size() == 4 ? quad_ids : tri_ids)[Region].push_back(
            static_cast<std::int64_t>(cells.size()));
        cells.push_back(rC);
    };
    for (const auto& c : profile.mCells)
        add(std::vector<std::int64_t>(c.rbegin(), c.rend()), 0);
    if (TargetCells)
        for (auto c = profile.mCells.rbegin(); c != profile.mCells.rend(); ++c) {
            std::vector<std::int64_t> top;
            for (const std::int64_t p : *c)
                top.push_back(at(p, Layers));
            std::rotate(top.begin(), top.begin() + 1, top.end());
            add(top, 1);
        }
    for (int l = Layers; l > 0; --l)
        for (const auto& e : rim)
            add({at(e[0], l - 1), at(e[1], l - 1), at(e[1], l), at(e[0], l)}, 2);
    Mesh m;
    m.AssignPoints(mt::points_from(pts));
    add_cells(m, "quad", quads);
    add_cells(m, "triangle", tris);
    const char* names[3] = {"source", "target", "wall"};
    for (std::size_t r = 0; r < 3; ++r) {
        std::vector<std::int64_t> all(quad_ids[r]);
        for (const std::int64_t t : tri_ids[r])
            all.push_back(static_cast<std::int64_t>(quads.size()) + t);
        if (!all.empty())
            m.AddRegion({names[r], meshioplusplus::RegionKind::Cell, ids(all)});
    }
    return m;
}

}  // namespace sweep_fixtures
