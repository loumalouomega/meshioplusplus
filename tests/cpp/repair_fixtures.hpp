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
 * @file repair_fixtures.hpp
 * @brief The defective meshes the repair family's tests share (`diagnose` and
 *        the operations that mend what it reports), T1 to T18, each with one
 *        known defect. `tests/python/repair_meshes.py` builds the same ones.
 *
 * Built from exact arithmetic where the shape allows it; the icosphere uses
 * `sqrt` and the torus the C library's `sin` and `cos`, so digests are pinned for
 * neither of those that involve the latter.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/region.hpp"

#include "mesh_fixtures.hpp"

namespace repair_fixtures {

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::Region;
using meshioplusplus::RegionKind;

/// A triangle surface as plain tables, for a fixture to edit before it is a mesh.
struct TriTable {
    std::vector<std::array<double, 3>> mPoints;
    std::vector<std::array<std::int64_t, 3>> mTriangles;

    /// Append another surface, its points after this one's, moved by @p Offset.
    void Append(const TriTable& rOther, const std::array<double, 3>& rOffset = {0.0, 0.0, 0.0}) {
        const auto base = static_cast<std::int64_t>(mPoints.size());
        for (const auto& p : rOther.mPoints)
            mPoints.push_back({p[0] + rOffset[0], p[1] + rOffset[1], p[2] + rOffset[2]});
        for (const auto& t : rOther.mTriangles)
            mTriangles.push_back({t[0] + base, t[1] + base, t[2] + base});
    }
    /// Turn every triangle.
    void Reverse() {
        for (auto& t : mTriangles)
            std::swap(t[1], t[2]);
    }
    void Scale(double Factor) {
        for (auto& p : mPoints)
            for (double& x : p)
                x *= Factor;
    }
};

inline NDArray points_array(const std::vector<std::array<double, 3>>& rPoints) {
    NDArray a = NDArray::Uninit(DType::Float64, {rPoints.size(), std::size_t{3}});
    double* out = a.As<double>();
    for (const auto& p : rPoints)
        for (const double x : p)
            *out++ = x;
    return a;
}

inline NDArray ids_array(const std::vector<std::int64_t>& rIds) {
    NDArray a = NDArray::Uninit(DType::Int64, {rIds.size()});
    std::copy(rIds.begin(), rIds.end(), a.As<std::int64_t>());
    return a;
}

inline Mesh to_mesh(const TriTable& rTable) {
    Mesh out;
    out.AssignPoints(points_array(rTable.mPoints));
    NDArray conn = NDArray::Uninit(DType::Int64, {rTable.mTriangles.size(), std::size_t{3}});
    std::int64_t* p = conn.As<std::int64_t>();
    for (const auto& t : rTable.mTriangles)
        p = std::copy(t.begin(), t.end(), p);
    out.AddCellBlock("triangle", std::move(conn));
    return out;
}

inline TriTable table_of(const Mesh& rMesh) {
    TriTable out;
    out.mPoints.resize(rMesh.NumPoints());
    const double* x = rMesh.Points().As<double>();
    for (std::size_t i = 0; i < out.mPoints.size(); ++i)
        out.mPoints[i] = {x[3 * i], x[3 * i + 1], x[3 * i + 2]};
    for (const auto cb : rMesh.CellRange()) {
        const std::int64_t* c = cb.Conn().As<std::int64_t>();
        for (std::size_t t = 0; t < cb.NumCells(); ++t)
            out.mTriangles.push_back({c[3 * t], c[3 * t + 1], c[3 * t + 2]});
    }
    return out;
}

/// The unit cube's corners in hexahedron order, and two triangles a side: bottom,
/// top, front (y = 0), right, back, left.
inline TriTable cube_table() {
    return {
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}},
        {{0, 2, 1},
         {0, 3, 2},
         {4, 5, 6},
         {4, 6, 7},
         {0, 1, 5},
         {0, 5, 4},
         {1, 2, 6},
         {1, 6, 5},
         {2, 3, 7},
         {2, 7, 6},
         {3, 0, 4},
         {3, 4, 7}}};
}

/// Every triangle on three points of its own, as an STL file has it.
inline TriTable exploded(const TriTable& rTable) {
    TriTable out;
    for (const auto& t : rTable.mTriangles) {
        const auto base = static_cast<std::int64_t>(out.mPoints.size());
        for (const std::int64_t v : t)
            out.mPoints.push_back(rTable.mPoints[static_cast<std::size_t>(v)]);
        out.mTriangles.push_back({base, base + 1, base + 2});
    }
    return out;
}

/// T1: the unit cube, closed: 8 points, 18 edges, 12 triangles.
inline Mesh t01_cube() {
    return to_mesh(cube_table());
}

/// T2: T1 as an STL soup: 36 points on 8 places.
inline Mesh t02_cube_soup() {
    return to_mesh(exploded(cube_table()));
}

/// T3: T2 with every coordinate moved by up to 1e-10.
inline Mesh t03_jittered_soup() {
    TriTable t = exploded(cube_table());
    std::uint32_t state = 2463534242u;
    for (auto& p : t.mPoints)
        for (double& x : p) {
            state = state * 1664525u + 1013904223u;
            x += 1e-10 * (static_cast<double>(state >> 16) / 32768.0 - 1.0);
        }
    return to_mesh(t);
}

/// T4: T1 without its top: one square hole.
inline Mesh t04_open_box() {
    TriTable t = cube_table();
    t.mTriangles.erase(t.mTriangles.begin() + 2, t.mTriangles.begin() + 4);
    return to_mesh(t);
}

/// T5: a unit icosphere of level 3 without its polar cap.
inline Mesh t05_cut_sphere() {
    TriTable t = table_of(mt::icosphere(3, 1.0));
    std::vector<std::array<std::int64_t, 3>> kept;
    for (const auto& tri : t.mTriangles) {
        double z = 0.0;
        for (const std::int64_t v : tri)
            z += t.mPoints[static_cast<std::size_t>(v)][2] / 3.0;
        if (z < 0.8)
            kept.push_back(tri);
    }
    t.mTriangles = std::move(kept);
    return to_mesh(t);
}

/// T6: T1 with its first triangle turned.
inline Mesh t06_flipped_triangle() {
    TriTable t = cube_table();
    std::swap(t.mTriangles[0][1], t.mTriangles[0][2]);
    return to_mesh(t);
}

/// T7: T1 inside out.
inline Mesh t07_inside_out_cube() {
    TriTable t = cube_table();
    t.Reverse();
    return to_mesh(t);
}

/// T8: spheres of radius 2 and 1 about one centre, the inner one facing outward
/// (the defect) or, with @p CavityInward, inward as a cavity's wall should.
inline Mesh t08_nested_spheres(bool CavityInward = false) {
    TriTable t = table_of(mt::icosphere(3, 2.0));
    TriTable inner = table_of(mt::icosphere(3, 1.0));
    if (CavityInward)
        inner.Reverse();
    t.Append(inner);
    return to_mesh(t);
}

/// T9: two unit cubes that share one vertex.
inline Mesh t09_touching_cubes() {
    TriTable t = cube_table();
    t.Append(cube_table(), {1.0, 1.0, 1.0});
    // The second cube's corner 0 is the first one's corner 6; close the gap in the ids.
    for (auto& tri : t.mTriangles)
        for (std::int64_t& v : tri)
            v = v == 8 ? 6 : (v > 8 ? v - 1 : v);
    t.mPoints.erase(t.mPoints.begin() + 8);
    return to_mesh(t);
}

/// T10a: three triangles on one edge.
inline Mesh t10_fin() {
    return to_mesh({{{0, 0, 0}, {1, 0, 0}, {0.5, 1, 0}, {0.5, -1, 0}, {0.5, 0, 1}},
                    {{0, 1, 2}, {1, 0, 3}, {0, 1, 4}}});
}

/// T10b: the surfaces of two tetrahedra that share one edge.
inline Mesh t10_tetrahedra_on_an_edge() {
    // Outward faces of the tetrahedron (a, b, c, d) of positive volume.
    const auto faces = [](std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) {
        return std::vector<std::array<std::int64_t, 3>>{{a, c, b}, {a, b, d}, {b, c, d}, {c, a, d}};
    };
    TriTable t;
    t.mPoints = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0, -1, 0}, {0, 0, -1}};
    t.mTriangles = faces(0, 1, 2, 3);
    for (const auto& f : faces(0, 1, 4, 5))
        t.mTriangles.push_back(f);
    return to_mesh(t);
}

/// T11: a triangle on the edge from (0, 0) to (2, 0), and two below it that meet
/// at (1, 0).
inline Mesh t11_t_junction() {
    return to_mesh({{{0, 0, 0}, {2, 0, 0}, {1, 1, 0}, {1, 0, 0}, {1, -1, 0}},
                    {{0, 1, 2}, {0, 4, 3}, {3, 4, 1}}});
}

/// T12: a flat patch with one needle (short edge 1/256) and one cap (height 1/1024).
inline Mesh t12_needle_and_cap() {
    return to_mesh({{{0, 0, 0},
                     {1, 0, 0},
                     {0.5, 0.0009765625, 0},
                     {0.5, 1, 0},
                     {0.5, -1, 0},
                     {2, 0, 0},
                     {2, 0.00390625, 0}},
                    {{0, 1, 2}, {1, 3, 2}, {3, 0, 2}, {1, 0, 4}, {1, 5, 6}, {1, 6, 3}, {5, 1, 4}}});
}

/// T13: two unit cubes, one moved by half a side along each axis.
inline Mesh t13_overlapping_cubes() {
    TriTable t = cube_table();
    t.Append(cube_table(), {0.5, 0.5, 0.5});
    return to_mesh(t);
}

/// T14: a torus of radii 1 and 0.25: Euler characteristic 0, genus 1.
inline Mesh t14_torus(int Around = 24, int Tube = 12) {
    TriTable t;
    const double pi = std::acos(-1.0);
    for (int i = 0; i < Around; ++i)
        for (int j = 0; j < Tube; ++j) {
            const double u = 2.0 * pi * i / Around, v = 2.0 * pi * j / Tube;
            const double r = 1.0 + 0.25 * std::cos(v);
            t.mPoints.push_back({r * std::cos(u), r * std::sin(u), 0.25 * std::sin(v)});
        }
    const auto id = [&](int i, int j) {
        return static_cast<std::int64_t>((i % Around) * Tube + j % Tube);
    };
    for (int i = 0; i < Around; ++i)
        for (int j = 0; j < Tube; ++j) {
            t.mTriangles.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
            t.mTriangles.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
        }
    return to_mesh(t);
}

/// T15: a flat grid of N x N squares, two triangles each.
inline Mesh t15_open_grid(int N = 4) {
    TriTable t;
    for (int j = 0; j <= N; ++j)
        for (int i = 0; i <= N; ++i)
            t.mPoints.push_back({static_cast<double>(i), static_cast<double>(j), 0.0});
    const auto id = [&](int i, int j) { return static_cast<std::int64_t>(j * (N + 1) + i); };
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) {
            t.mTriangles.push_back({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
            t.mTriangles.push_back({id(i, j), id(i + 1, j + 1), id(i, j + 1)});
        }
    return to_mesh(t);
}

/// T16: one cell of @p rType (tetra, tetra10, pyramid, wedge, hexahedron),
/// reflected across x = 0 without renumbering its nodes, or as it should be with
/// @p Mirrored false.
inline Mesh t16_solid(const std::string& rType, bool Mirrored = true) {
    static const std::map<std::string, std::vector<std::array<double, 3>>> corners = {
        {"tetra", {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}},
        {"tetra10",
         {{0, 0, 0},
          {1, 0, 0},
          {0, 1, 0},
          {0, 0, 1},
          {0.5, 0, 0},
          {0.5, 0.5, 0},
          {0, 0.5, 0},
          {0, 0, 0.5},
          {0.5, 0, 0.5},
          {0, 0.5, 0.5}}},
        {"pyramid", {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0.5, 0.5, 1}}},
        {"wedge", {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {0, 1, 1}}},
        {"hexahedron",
         {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}},
    };
    std::vector<std::array<double, 3>> points = corners.at(rType);
    if (Mirrored)
        for (auto& p : points)
            p[0] = -p[0];
    Mesh out;
    NDArray conn = NDArray::Uninit(DType::Int64, {std::size_t{1}, points.size()});
    for (std::size_t k = 0; k < points.size(); ++k)
        conn.As<std::int64_t>()[k] = static_cast<std::int64_t>(k);
    out.AssignPoints(points_array(points));
    out.AddCellBlock(rType, std::move(conn));
    return out;
}

/// T17: a hexahedron with one corner pushed through to the far side, so that its
/// corners disagree about the sign of the volume. (A tetrahedron's four corners
/// always agree, so its only tangled form is the mirrored one of T16.)
inline Mesh t17_tangled_hexahedron() {
    std::vector<std::array<double, 3>> points = cube_table().mPoints;
    points[6] = {-0.5, -0.5, -0.5};
    Mesh out;
    NDArray conn = NDArray::Uninit(DType::Int64, {std::size_t{1}, std::size_t{8}});
    for (std::int64_t k = 0; k < 8; ++k)
        conn.As<std::int64_t>()[k] = k;
    out.AssignPoints(points_array(points));
    out.AddCellBlock("hexahedron", std::move(conn));
    return out;
}

/// T18: the unit cube as 12 tetrahedra round its centre, its 12 boundary triangles
/// and 4 lines along its uprights, with point data, cell data and one region of
/// each kind.
inline Mesh t18_mixed() {
    TriTable cube = cube_table();
    cube.mPoints.push_back({0.5, 0.5, 0.5});
    Mesh out;
    out.AssignPoints(points_array(cube.mPoints));
    NDArray tets = NDArray::Uninit(DType::Int64, {cube.mTriangles.size(), std::size_t{4}});
    std::int64_t* p = tets.As<std::int64_t>();
    for (const auto& t : cube.mTriangles)
        for (const std::int64_t v : {t[0], t[2], t[1], std::int64_t{8}})
            *p++ = v;
    out.AddCellBlock("tetra", std::move(tets));
    NDArray tris = NDArray::Uninit(DType::Int64, {cube.mTriangles.size(), std::size_t{3}});
    p = tris.As<std::int64_t>();
    for (const auto& t : cube.mTriangles)
        p = std::copy(t.begin(), t.end(), p);
    out.AddCellBlock("triangle", std::move(tris));
    NDArray lines = NDArray::Uninit(DType::Int64, {std::size_t{4}, std::size_t{2}});
    for (std::int64_t k = 0; k < 4; ++k) {
        lines.As<std::int64_t>()[2 * k] = k;
        lines.As<std::int64_t>()[2 * k + 1] = k + 4;
    }
    out.AddCellBlock("line", std::move(lines));

    std::vector<double> temperature;
    for (const auto& x : cube.mPoints)
        temperature.push_back(x[0] + 2.0 * x[1] + 4.0 * x[2]);
    out.AddPointData("temperature", mt::data_array(temperature));
    std::vector<NDArray> tag;
    std::int32_t next = 0;
    for (const std::size_t n : {std::size_t{12}, std::size_t{12}, std::size_t{4}}) {
        std::vector<std::int32_t> values(n);
        for (std::int32_t& v : values)
            v = next++;
        tag.push_back(mt::int_data_array(values));
    }
    out.AddCellData("tag", std::move(tag));
    out.AddRegion({"top", RegionKind::Point, 0, 1, ids_array({4, 5, 6, 7})});
    out.AddRegion({"walls", RegionKind::Cell, 2, 2, ids_array({12, 13, 14, 15})});
    NDArray sides = NDArray::Uninit(DType::Int64, {std::size_t{2}, std::size_t{2}});
    const std::int64_t entries[4] = {0, 3, 1, 3};  // the outer faces of tetrahedra 0 and 1
    std::copy(entries, entries + 4, sides.As<std::int64_t>());
    out.AddRegion({"inlet", RegionKind::Side, 2, 3, std::move(sides)});
    return out;
}

}  // namespace repair_fixtures
