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

// The `_core` bindings of the generators and the swept, voxelized and layered meshes.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

void bind_core_ops_generate(py::module_& m) {
    // Regular grids. `grid` builds a lattice from nothing -- the library's first
    // mesh *generator* -- and `voxelize` builds one around a mesh, optionally
    // keeping only the cells its surface passes through or encloses.
    core_def_mesh_fn(m, "grid",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
                         const std::array<double, 3>&, std::int64_t)>(&meshioplusplus::grid),
                     py::arg("dims"), py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("spacing") = std::array<double, 3>{{1.0, 1.0, 1.0}},
                     py::arg("max_cells") = 20000000);

    // Parametric generators (operations/primitives.hpp): `grid`'s siblings.
    core_def_mesh_fn(m, "rectangle",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::array<std::int64_t, 2>&, const std::array<double, 2>&,
                         const std::array<double, 3>&, const std::string&, const std::string&, int,
                         std::int64_t, bool)>(&meshioplusplus::rectangle),
                     py::arg("dims") = std::array<std::int64_t, 2>{{1, 1}},
                     py::arg("size") = std::array<double, 2>{{1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("split") = "zigzag",
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "box",
        static_cast<meshioplusplus::Mesh (*)(
            const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
            const std::array<double, 3>&, const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::box),
        py::arg("dims") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "disk",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::disk),
        py::arg("radius") = 1.0, py::arg("n") = 8,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "uv_sphere",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::uv_sphere),
                     py::arg("radius") = 1.0, py::arg("nu") = 16, py::arg("nv") = 8,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "triangle", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "icosa_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::icosa_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 2,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "cylinder",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::cylinder),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("nxy") = 8,
                     py::arg("nz") = 8, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "hexahedron", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "reference_triangle",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 2>&, const std::array<double, 3>&,
                         int, std::int64_t, bool)>(&meshioplusplus::reference_triangle),
                     py::arg("n") = 4, py::arg("size") = std::array<double, 2>{{1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(m, "ngon",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, double, std::int64_t, const std::array<double, 3>&, int,
                         std::int64_t, bool)>(&meshioplusplus::ngon),
                     py::arg("sides") = 6, py::arg("radius") = 1.0, py::arg("rings") = 1,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "annulus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t, double,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::annulus),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("ntheta") = 16,
        py::arg("nr") = 4, py::arg("angle") = 6.283185307179586,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "lshape",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::lshape),
        py::arg("n") = 4, py::arg("size") = 2.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "plate_with_hole",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::plate_with_hole),
        py::arg("radius") = 0.25, py::arg("size") = 1.0, py::arg("nt") = 8, py::arg("nr") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "honeycomb",
        static_cast<meshioplusplus::Mesh (*)(const std::array<std::int64_t, 2>&, double,
                                             const std::array<double, 3>&, std::int64_t)>(
            &meshioplusplus::honeycomb),
        py::arg("dims") = std::array<std::int64_t, 2>{{4, 4}}, py::arg("edge") = 1.0,
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("max_cells") = 20000000);
    core_def_mesh_fn(m, "reference_cells",
                     static_cast<meshioplusplus::Mesh (*)(const std::vector<std::string>&, bool)>(
                         &meshioplusplus::reference_cells),
                     py::arg("types") = std::vector<std::string>{}, py::arg("pairs") = false);
    core_def_mesh_fn(m, "line",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 3>&, const std::array<double, 3>&,
                         int, std::int64_t, bool)>(&meshioplusplus::line),
                     py::arg("n") = 8, py::arg("start") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("end") = std::array<double, 3>{{1.0, 0.0, 0.0}}, py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "circle",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::circle),
        py::arg("radius") = 1.0, py::arg("n") = 16,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "helix",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, double, std::int64_t, const std::array<double, 3>&, int,
                         std::int64_t, bool)>(&meshioplusplus::helix),
                     py::arg("radius") = 1.0, py::arg("pitch") = 1.0, py::arg("turns") = 2.0,
                     py::arg("n") = 32, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("order") = 1, py::arg("max_cells") = 20000000,
                     py::arg("complete") = false);
    core_def_mesh_fn(
        m, "sphere_points",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             std::int64_t)>(&meshioplusplus::sphere_points),
        py::arg("n") = 100, py::arg("radius") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("max_cells") = 20000000);
    core_def_mesh_fn(m, "box_points",
                     static_cast<meshioplusplus::Mesh (*)(
                         std::int64_t, const std::array<double, 3>&, const std::array<double, 3>&,
                         std::uint64_t, std::int64_t)>(&meshioplusplus::box_points),
                     py::arg("n") = 100, py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
                     py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("seed") = 0, py::arg("max_cells") = 20000000);
    core_def_mesh_fn(
        m, "tetra_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::tetra_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 3,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "octa_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(
            &meshioplusplus::octa_sphere),
        py::arg("radius") = 1.0, py::arg("subdivisions") = 2,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "cube_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::cube_sphere),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "geo_sphere",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::geo_sphere),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "torus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, const std::string&, int,
                                             std::int64_t, bool)>(&meshioplusplus::torus),
        py::arg("major_radius") = 1.0, py::arg("minor_radius") = 0.25, py::arg("nu") = 32,
        py::arg("nv") = 16, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "moebius",
        static_cast<meshioplusplus::Mesh (*)(
            double, double, std::int64_t, std::int64_t, std::int64_t, const std::array<double, 3>&,
            const std::string&, int, std::int64_t, bool)>(&meshioplusplus::moebius),
        py::arg("radius") = 1.0, py::arg("width") = 0.5, py::arg("nu") = 32, py::arg("nv") = 4,
        py::arg("num_twists") = 1, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(m, "tube",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::tube),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("ntheta") = 16,
                     py::arg("nz") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "cone",
                     static_cast<meshioplusplus::Mesh (*)(
                         double, double, std::int64_t, std::int64_t, const std::array<double, 3>&,
                         const std::string&, int, std::int64_t, bool)>(&meshioplusplus::cone),
                     py::arg("radius") = 1.0, py::arg("height") = 1.0, py::arg("ntheta") = 16,
                     py::arg("nz") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("cell_type") = "quad", py::arg("order") = 1,
                     py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "capsule",
        static_cast<meshioplusplus::Mesh (*)(
            double, double, std::int64_t, std::int64_t, std::int64_t, const std::array<double, 3>&,
            const std::string&, int, std::int64_t, bool)>(&meshioplusplus::capsule),
        py::arg("radius") = 0.5, py::arg("height") = 1.0, py::arg("ntheta") = 16, py::arg("nz") = 4,
        py::arg("ncap") = 4, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "quad", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "box_surface",
        static_cast<meshioplusplus::Mesh (*)(
            const std::array<std::int64_t, 3>&, const std::array<double, 3>&,
            const std::array<double, 3>&, const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::box_surface),
        py::arg("dims") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("size") = std::array<double, 3>{{1.0, 1.0, 1.0}},
        py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("cell_type") = "quad",
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(m, "platonic",
                     static_cast<meshioplusplus::Mesh (*)(
                         const std::string&, double, const std::array<double, 3>&, std::int64_t)>(
                         &meshioplusplus::platonic),
                     py::arg("name") = "icosahedron", py::arg("radius") = 1.0,
                     py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
                     py::arg("max_cells") = 20000000);
    core_def_mesh_fn(
        m, "ball",
        static_cast<meshioplusplus::Mesh (*)(double, std::int64_t, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::ball),
        py::arg("radius") = 1.0, py::arg("n") = 4,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "spherical_shell",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t, double,
                                             const std::array<double, 3>&, int, std::int64_t,
                                             bool)>(&meshioplusplus::spherical_shell),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("n") = 4,
        py::arg("nr") = 2, py::arg("ratio") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "pipe",
        static_cast<meshioplusplus::Mesh (*)(double, double, double, std::int64_t, std::int64_t,
                                             std::int64_t, double, const std::array<double, 3>&,
                                             int, std::int64_t, bool)>(&meshioplusplus::pipe),
        py::arg("inner_radius") = 0.5, py::arg("outer_radius") = 1.0, py::arg("height") = 1.0,
        py::arg("ntheta") = 16, py::arg("nr") = 2, py::arg("nz") = 4, py::arg("ratio") = 1.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("order") = 1,
        py::arg("max_cells") = 20000000, py::arg("complete") = false);
    core_def_mesh_fn(
        m, "fichera",
        static_cast<meshioplusplus::Mesh (*)(std::int64_t, double, const std::array<double, 3>&,
                                             const std::string&, int, std::int64_t, bool)>(
            &meshioplusplus::fichera),
        py::arg("n") = 2, py::arg("size") = 2.0,
        py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("cell_type") = "hexahedron", py::arg("order") = 1, py::arg("max_cells") = 20000000,
        py::arg("complete") = false);
    core_def_mesh_fn(
        m, "solid_torus",
        static_cast<meshioplusplus::Mesh (*)(double, double, std::int64_t, std::int64_t,
                                             const std::array<double, 3>&, int, std::int64_t,
                                             bool)>(&meshioplusplus::solid_torus),
        py::arg("major_radius") = 1.0, py::arg("minor_radius") = 0.25, py::arg("n") = 4,
        py::arg("nu") = 32, py::arg("center") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("order") = 1, py::arg("max_cells") = 20000000, py::arg("complete") = false);

    m.def(
        "voxelize",
        [](py::object pymesh, py::object resolution, py::object cell_size, py::object bounds,
           double padding, double padding_relative, const std::string& fill, bool attach_occupancy,
           std::int64_t max_cells, const std::string& sign, const std::string& watertight_check,
           const std::string& plane) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::VoxelOptions options;
            options.mPlane = meshioplusplus::detail::planar_plane_from_name(plane);
            core_grid_extent(options, resolution, cell_size, bounds, padding, padding_relative);
            options.mFill = meshioplusplus::voxel_fill_from_name(fill);
            options.mAttachOccupancy = attach_occupancy;
            options.mMaxCells = max_cells;
            options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(sign);
            options.mDistance.mWatertightCheck =
                meshioplusplus::sdf_watertight_check_from_name(watertight_check);
            meshioplusplus::VoxelResult r =
                core_nogil([&] { return meshioplusplus::voxelize(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dims"] = r.mDims;
            out["origin"] = r.mOrigin;
            out["spacing"] = r.mSpacing;
            out["num_occupied"] = r.mNumOccupied;
            return out;
        },
        py::arg("mesh"), py::arg("resolution") = py::none(), py::arg("cell_size") = py::none(),
        py::arg("bounds") = py::none(), py::arg("padding") = 0.0, py::arg("padding_relative") = 0.0,
        py::arg("fill") = "all", py::arg("attach_occupancy") = false,
        py::arg("max_cells") = 20000000, py::arg("sign") = "pseudonormal",
        py::arg("watertight_check") = "warn", py::arg("plane") = "auto");

    // Octree / quadtree leaves around a skin.
    m.def(
        "octree",
        [](py::object pymesh, std::array<std::int64_t, 3> root_cells, std::int64_t min_level,
           std::int64_t max_level, py::object bounds, double padding, double padding_relative,
           std::int64_t dimension, double sample_distance, const std::string& balance,
           const std::string& fill, bool attach_distance, bool even_odd, std::int64_t max_cells,
           const std::string& sign, const std::string& watertight_check,
           const std::string& transition, bool snap, std::int64_t surface_level,
           double curvature_threshold, double feature_angle, const std::string& size_array,
           const std::string& plane) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::OctreeOptions options;
            options.mTransition = meshioplusplus::octree_transition_from_name(transition);
            options.mSnap = snap;
            options.mSurfaceLevel = surface_level;
            options.mCurvatureThreshold = curvature_threshold;
            options.mFeatureAngle = feature_angle;
            options.mSizeArray = size_array;
            options.mPlane = meshioplusplus::detail::planar_plane_from_name(plane);
            options.mRootCells = root_cells;
            options.mMinLevel = min_level;
            options.mMaxLevel = max_level;
            if (!bounds.is_none())
                options.mBounds = bounds.cast<std::array<double, 6>>();
            options.mPadding = padding;
            options.mPaddingRelative = padding_relative;
            options.mDimension = dimension;
            options.mSampleDistance = sample_distance;
            options.mBalance = meshioplusplus::octree_balance_from_name(balance);
            options.mFill = meshioplusplus::voxel_fill_from_name(fill);
            options.mAttachDistance = attach_distance;
            options.mEvenOdd = even_odd;
            options.mMaxCells = max_cells;
            options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(sign);
            options.mDistance.mWatertightCheck =
                meshioplusplus::sdf_watertight_check_from_name(watertight_check);
            meshioplusplus::OctreeResult r =
                core_nogil([&] { return meshioplusplus::octree(cpp, options); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["dimension"] = r.mDimension;
            out["origin"] = r.mOrigin;
            out["root_size"] = r.mRootSize;
            out["num_leaves"] = r.mNumLeaves;
            out["num_hanging"] = r.mNumHanging;
            out["finest_level"] = r.mFinestLevel;
            out["num_snapped"] = r.mNumSnapped;
            out["num_refused"] = r.mNumRefused;
            return out;
        },
        py::arg("mesh"), py::arg("root_cells") = std::array<std::int64_t, 3>{{1, 1, 1}},
        py::arg("min_level") = 0, py::arg("max_level") = 4, py::arg("bounds") = py::none(),
        py::arg("padding") = 0.0, py::arg("padding_relative") = 0.0, py::arg("dimension") = 0,
        py::arg("sample_distance") = 0.0, py::arg("balance") = "face", py::arg("fill") = "all",
        py::arg("attach_distance") = false, py::arg("even_odd") = false,
        py::arg("max_cells") = 20000000, py::arg("sign") = "pseudonormal",
        py::arg("watertight_check") = "warn", py::arg("transition") = "hanging",
        py::arg("snap") = false, py::arg("surface_level") = -1,
        py::arg("curvature_threshold") = 0.0, py::arg("feature_angle") = 0.0,
        py::arg("size_array") = "", py::arg("plane") = "auto");

    // Boundary layers (roadmap 6.9): prisms grown from a surface along its
    // most normal normals. Returns a dict {mesh, num_cells, ...}. See
    // operations/boundary_layer.hpp.
    m.def(
        "boundary_layer",
        [](py::object pymesh, double first_height, double growth, int num_layers, bool reverse,
           double collision_fraction, int smooth_iterations, int max_shrink,
           const std::string& collapse, int normal_smooth_iterations, bool front_check) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::BoundaryLayerOptions o;
            o.mFirstHeight = first_height;
            o.mGrowth = growth;
            o.mNumLayers = num_layers;
            o.mReverse = reverse;
            o.mCollisionFraction = collision_fraction;
            o.mSmoothIterations = smooth_iterations;
            o.mMaxShrink = max_shrink;
            if (collapse == "points")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Points;
            else if (collapse == "layers")
                o.mCollapse = meshioplusplus::BoundaryLayerCollapse::Layers;
            else
                throw py::value_error(
                    "meshio++: boundary_layer: collapse must be 'points' or 'layers', not '" +
                    collapse + "'");
            o.mNormalSmoothIterations = normal_smooth_iterations;
            o.mFrontCheck = front_check;
            meshioplusplus::BoundaryLayerResult r =
                core_nogil([&] { return meshioplusplus::boundary_layer(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_cells"] = r.mNumCells;
            out["num_wedges"] = r.mNumWedges;
            out["num_hexahedra"] = r.mNumHexahedra;
            out["num_pyramids"] = r.mNumPyramids;
            out["num_tetrahedra"] = r.mNumTetrahedra;
            out["num_shrunk"] = r.mNumShrunk;
            out["num_collapsed"] = r.mNumCollapsed;
            out["num_not_visible"] = r.mNumNotVisible;
            out["num_fewer_layers"] = r.mNumFewerLayers;
            out["num_front_crossings"] = r.mNumFrontCrossings;
            out["min_scaled_jacobian"] = r.mMinScaledJacobian;
            out["min_thickness"] = r.mMinThickness;
            out["max_thickness"] = r.mMaxThickness;
            out["cap_closed"] = r.mCapClosed;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("first_height"), py::arg("growth") = 1.2,
        py::arg("num_layers") = 3, py::arg("reverse") = false, py::arg("collision_fraction") = 0.45,
        py::arg("smooth_iterations") = 5, py::arg("max_shrink") = 6, py::arg("collapse") = "points",
        py::arg("normal_smooth_iterations") = 0, py::arg("front_check") = true);

    // extrude / revolve (roadmap 3.1.2, 3.1.3): a surface swept into a volume
    // or a curve into a surface, along a vector or around an axis. Return a
    // dict {mesh, num_cells, ...}. See operations/extrude.hpp.
    const auto sweep_report = [](meshioplusplus::SweepResult& rR) {
        py::dict out;
        out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(rR.mMesh));
        out["num_cells"] = rR.mNumCells;
        out["num_hexahedra"] = rR.mNumHexahedra;
        out["num_wedges"] = rR.mNumWedges;
        out["num_pyramids"] = rR.mNumPyramids;
        out["num_tetrahedra"] = rR.mNumTetrahedra;
        out["num_quads"] = rR.mNumQuads;
        out["num_triangles"] = rR.mNumTriangles;
        out["num_flipped"] = rR.mNumFlipped;
        out["num_on_axis"] = rR.mNumOnAxis;
        out["min_scaled_jacobian"] = rR.mMinScaledJacobian;
        out["full"] = rR.mFull;
        out["warnings"] = rR.mWarnings;
        return out;
    };
    m.def(
        "extrude",
        [sweep_report](py::object pymesh, const std::array<double, 3>& direction, int num_layers,
                       double ratio, const std::vector<double>& offsets, bool record_layers,
                       std::int64_t max_cells) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::ExtrudeOptions o;
            o.mDirection = direction;
            o.mNumLayers = num_layers;
            o.mRatio = ratio;
            o.mOffsets = offsets;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepResult r =
                core_nogil([&] { return meshioplusplus::extrude(mesh, o); });
            return sweep_report(r);
        },
        py::arg("mesh"), py::arg("direction") = std::array<double, 3>{{0.0, 0.0, 1.0}},
        py::arg("num_layers") = 1, py::arg("ratio") = 1.0,
        py::arg("offsets") = std::vector<double>{}, py::arg("record_layers") = false,
        py::arg("max_cells") = 20000000);
    m.def(
        "revolve",
        [sweep_report](py::object pymesh, const std::array<double, 3>& axis,
                       const std::array<double, 3>& axis_point, double angle, int num_layers,
                       double tolerance, bool record_layers, std::int64_t max_cells) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::RevolveOptions o;
            o.mAxis = axis;
            o.mAxisPoint = axis_point;
            o.mAngle = angle;
            o.mNumLayers = num_layers;
            o.mTolerance = tolerance;
            o.mRecordLayers = record_layers;
            o.mMaxCells = max_cells;
            meshioplusplus::SweepResult r =
                core_nogil([&] { return meshioplusplus::revolve(mesh, o); });
            return sweep_report(r);
        },
        py::arg("mesh"), py::arg("axis") = std::array<double, 3>{{0.0, 1.0, 0.0}},
        py::arg("axis_point") = std::array<double, 3>{{0.0, 0.0, 0.0}}, py::arg("angle") = 360.0,
        py::arg("num_layers") = 16, py::arg("tolerance") = 1e-9, py::arg("record_layers") = false,
        py::arg("max_cells") = 20000000);

    // mirror (roadmap 3.2.5): reflect across a plane with every cell right
    // side out. Returns a dict {mesh, num_flipped_cells, ...}. See
    // operations/mirror.hpp.
    m.def(
        "mirror",
        [](py::object pymesh, const std::array<double, 3>& origin,
           const std::array<double, 3>& normal, bool keep_original, bool weld, double tolerance,
           bool reflect_vector_data) {
            auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = mesh_in.mRefs;
            auto& mesh = mesh_in.mMesh;
            meshioplusplus::MirrorOptions o;
            o.mOrigin = origin;
            o.mNormal = normal;
            o.mKeepOriginal = keep_original;
            o.mWeld = weld;
            o.mTolerance = tolerance;
            o.mReflectVectorData = reflect_vector_data;
            meshioplusplus::MirrorResult r =
                core_nogil([&] { return meshioplusplus::mirror(mesh, o); });
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(r.mMesh));
            out["num_flipped_cells"] = r.mNumFlippedCells;
            out["num_points_on_plane"] = r.mNumPointsOnPlane;
            out["num_dropped_cells"] = r.mNumDroppedCells;
            out["num_dropped_sides"] = r.mNumDroppedSides;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("origin") = std::array<double, 3>{{0.0, 0.0, 0.0}},
        py::arg("normal") = std::array<double, 3>{{1.0, 0.0, 0.0}},
        py::arg("keep_original") = false, py::arg("weld") = true, py::arg("tolerance") = 1e-9,
        py::arg("reflect_vector_data") = false);
}

}  // namespace meshioplusplus_py
