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

// The JS API's generators, distances, derivatives, repairs and remeshers.
// System includes
#include <cctype>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#include <emscripten/bind.h>
#include <emscripten/val.h>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/data_common.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "js_bindings_internal.hpp"

namespace meshioplusplus_js {

/**
 * @brief Isosurfaces / contours: the level set of a scalar point_data field,
 * cut with the same marching tetrahedra as slice. `component` is negative for
 * the row magnitude. Returns one mesh holding every contour, tagged per cell
 * with `iso:value` (Float64) and `iso:index` (Int64).
 */
/**
 * @brief A regular hexahedron lattice from nothing -- the only binding here
 * that takes no input mesh. Points run x fastest, then y, then z.
 */
val grid_js(const val& rDims, const val& rOrigin, const val& rSpacing, double maxCells) {
    return with_js_errors([&]() -> val {
        std::array<std::int64_t, 3> dims{{0, 0, 0}};
        std::array<double, 3> origin{{0.0, 0.0, 0.0}};
        std::array<double, 3> spacing{{1.0, 1.0, 1.0}};
        for (unsigned i = 0; i < 3; ++i) {
            dims[i] = static_cast<std::int64_t>(rDims[i].as<double>());
            if (!rOrigin.isUndefined() && !rOrigin.isNull())
                origin[i] = rOrigin[i].as<double>();
            if (!rSpacing.isUndefined() && !rSpacing.isNull())
                spacing[i] = rSpacing[i].as<double>();
        }
        return mesh_to_val(
            meshioplusplus::grid(dims, origin, spacing, static_cast<std::int64_t>(maxCells)));
    });
}

std::array<double, 3> prim_js_vec3(const val& rV, const std::array<double, 3>& rDefault,
                                   bool PadZero) {
    if (rV.isUndefined() || rV.isNull())
        return rDefault;
    const unsigned n = rV["length"].as<unsigned>();
    if (n == 2 && PadZero)
        return {{rV[0].as<double>(), rV[1].as<double>(), 0.0}};
    if (n != 3)
        throw std::invalid_argument("meshio++: expected an array of three numbers");
    return {{rV[0].as<double>(), rV[1].as<double>(), rV[2].as<double>()}};
}

std::vector<std::int64_t> prim_js_counts(const val& rV, std::size_t N, std::int64_t Default) {
    std::vector<std::int64_t> out(N, Default);
    if (rV.isUndefined() || rV.isNull())
        return out;
    if (rV["length"].as<unsigned>() != N)
        throw std::invalid_argument("meshio++: expected an array of " + std::to_string(N) +
                                    " counts");
    for (unsigned i = 0; i < N; ++i)
        out[i] = static_cast<std::int64_t>(rV[i].as<double>());
    return out;
}

std::array<std::int64_t, 3> prim_js_dims3(const val& rV) {
    const auto d = prim_js_counts(rV, 3, 1);
    return {{d[0], d[1], d[2]}};
}

val rectangle_js(const val& rDims, const val& rSize, const val& rOrigin,
                 const std::string& rCellType, const std::string& rSplit, int order,
                 double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 2, 1);
        std::array<double, 2> size{{1.0, 1.0}};
        if (!rSize.isUndefined() && !rSize.isNull()) {
            if (rSize["length"].as<unsigned>() != 2)
                throw std::invalid_argument("meshio++: size expects two numbers");
            size = {{rSize[0].as<double>(), rSize[1].as<double>()}};
        }
        return mesh_to_val(meshioplusplus::rectangle(
            {{d[0], d[1]}}, size, prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true), rCellType, rSplit,
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val box_js(const val& rDims, const val& rSize, const val& rOrigin, const std::string& rCellType,
           int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 3, 1);
        return mesh_to_val(
            meshioplusplus::box({{d[0], d[1], d[2]}}, prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
                                prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), rCellType, order,
                                static_cast<std::int64_t>(maxCells), complete));
    });
}

val disk_js(double radius, double n, const val& rCenter, const std::string& rCellType, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::disk(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val uv_sphere_js(double radius, double nu, double nv, const val& rCenter,
                 const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::uv_sphere(
            radius, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val icosa_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                    double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::icosa_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                         prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                         static_cast<std::int64_t>(maxCells), complete));
    });
}

val cylinder_js(double radius, double height, double nxy, double nz, const val& rCenter,
                const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cylinder(
            radius, height, static_cast<std::int64_t>(nxy), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val reference_triangle_js(double n, const val& rSize, const val& rOrigin, int order,
                          double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        std::array<double, 2> size{{1.0, 1.0}};
        if (!rSize.isUndefined() && !rSize.isNull()) {
            if (rSize["length"].as<unsigned>() != 2)
                throw std::invalid_argument("meshio++: size expects two numbers");
            size = {{rSize[0].as<double>(), rSize[1].as<double>()}};
        }
        return mesh_to_val(meshioplusplus::reference_triangle(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val ngon_js(double sides, double radius, double rings, const val& rCenter, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::ngon(
            static_cast<std::int64_t>(sides), radius, static_cast<std::int64_t>(rings),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val annulus_js(double innerRadius, double outerRadius, double ntheta, double nr, double angle,
               const val& rCenter, const std::string& rCellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::annulus(
            innerRadius, outerRadius, static_cast<std::int64_t>(ntheta),
            static_cast<std::int64_t>(nr), angle, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val lshape_js(double n, double size, const val& rCenter, const std::string& rCellType, int order,
              double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::lshape(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            rCellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val plate_with_hole_js(double radius, double size, double nt, double nr, const val& rCenter,
                       const std::string& rCellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::plate_with_hole(
            radius, size, static_cast<std::int64_t>(nt), static_cast<std::int64_t>(nr),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), rCellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val honeycomb_js(const val& rDims, double edge, const val& rOrigin, double maxCells) {
    return with_js_errors([&]() -> val {
        const auto d = prim_js_counts(rDims, 2, 4);
        return mesh_to_val(meshioplusplus::honeycomb({{d[0], d[1]}}, edge,
                                                     prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, true),
                                                     static_cast<std::int64_t>(maxCells)));
    });
}

val line_js(double n, const val& rStart, const val& rEnd, int order, double maxCells,
            bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::line(static_cast<std::int64_t>(n),
                                                prim_js_vec3(rStart, {{0.0, 0.0, 0.0}}, false),
                                                prim_js_vec3(rEnd, {{1.0, 0.0, 0.0}}, false), order,
                                                static_cast<std::int64_t>(maxCells), complete));
    });
}

val circle_js(double radius, double n, const val& rCenter, int order, double maxCells,
              bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::circle(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val helix_js(double radius, double pitch, double turns, double n, const val& rCenter, int order,
             double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::helix(radius, pitch, turns, static_cast<std::int64_t>(n),
                                                 prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
                                                 order, static_cast<std::int64_t>(maxCells),
                                                 complete));
    });
}

val sphere_points_js(double n, double radius, const val& rCenter, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::sphere_points(
            static_cast<std::int64_t>(n), radius, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            static_cast<std::int64_t>(maxCells)));
    });
}

val box_points_js(double n, const val& rSize, const val& rOrigin, double seed, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::box_points(
            static_cast<std::int64_t>(n), prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
            prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), static_cast<std::uint64_t>(seed),
            static_cast<std::int64_t>(maxCells)));
    });
}

val tetra_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                    double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::tetra_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                         prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                         static_cast<std::int64_t>(maxCells), complete));
    });
}

val octa_sphere_js(double radius, double subdivisions, const val& rCenter, int order,
                   double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(
            meshioplusplus::octa_sphere(radius, static_cast<std::int64_t>(subdivisions),
                                        prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
                                        static_cast<std::int64_t>(maxCells), complete));
    });
}

val cube_sphere_js(double radius, double n, const val& rCenter, const std::string& cellType,
                   int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cube_sphere(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val geo_sphere_js(double radius, double n, const val& rCenter, int order, double maxCells,
                  bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::geo_sphere(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val torus_js(double majorRadius, double minorRadius, double nu, double nv, const val& rCenter,
             const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::torus(
            majorRadius, minorRadius, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val moebius_js(double radius, double width, double nu, double nv, double numTwists,
               const val& rCenter, const std::string& cellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::moebius(
            radius, width, static_cast<std::int64_t>(nu), static_cast<std::int64_t>(nv),
            static_cast<std::int64_t>(numTwists), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val tube_js(double radius, double height, double ntheta, double nz, const val& rCenter,
            const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::tube(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val cone_js(double radius, double height, double ntheta, double nz, const val& rCenter,
            const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::cone(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val capsule_js(double radius, double height, double ntheta, double nz, double ncap,
               const val& rCenter, const std::string& cellType, int order, double maxCells,
               bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::capsule(
            radius, height, static_cast<std::int64_t>(ntheta), static_cast<std::int64_t>(nz),
            static_cast<std::int64_t>(ncap), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val box_surface_js(const val& rDims, const val& rSize, const val& rOrigin,
                   const std::string& cellType, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::box_surface(
            prim_js_dims3(rDims), prim_js_vec3(rSize, {{1.0, 1.0, 1.0}}, false),
            prim_js_vec3(rOrigin, {{0.0, 0.0, 0.0}}, false), cellType, order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val platonic_js(const std::string& name, double radius, const val& rCenter, double maxCells) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::platonic(name, radius,
                                                    prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
                                                    static_cast<std::int64_t>(maxCells)));
    });
}

val ball_js(double radius, double n, const val& rCenter, const std::string& cellType, int order,
            double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::ball(
            radius, static_cast<std::int64_t>(n), prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val spherical_shell_js(double innerRadius, double outerRadius, double n, double nr, double ratio,
                       const val& rCenter, int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::spherical_shell(
            innerRadius, outerRadius, static_cast<std::int64_t>(n), static_cast<std::int64_t>(nr),
            ratio, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val pipe_js(double innerRadius, double outerRadius, double height, double ntheta, double nr,
            double nz, double ratio, const val& rCenter, int order, double maxCells,
            bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::pipe(
            innerRadius, outerRadius, height, static_cast<std::int64_t>(ntheta),
            static_cast<std::int64_t>(nr), static_cast<std::int64_t>(nz), ratio,
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val fichera_js(double n, double size, const val& rCenter, const std::string& cellType, int order,
               double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::fichera(
            static_cast<std::int64_t>(n), size, prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false),
            cellType, order, static_cast<std::int64_t>(maxCells), complete));
    });
}

val solid_torus_js(double majorRadius, double minorRadius, double n, double nu, const val& rCenter,
                   int order, double maxCells, bool complete) {
    return with_js_errors([&]() -> val {
        return mesh_to_val(meshioplusplus::solid_torus(
            majorRadius, minorRadius, static_cast<std::int64_t>(n), static_cast<std::int64_t>(nu),
            prim_js_vec3(rCenter, {{0.0, 0.0, 0.0}}, false), order,
            static_cast<std::int64_t>(maxCells), complete));
    });
}

val reference_cells_js(const val& rTypes, bool pairs) {
    return with_js_errors([&]() -> val {
        std::vector<std::string> types;
        if (!rTypes.isUndefined() && !rTypes.isNull())
            for (unsigned i = 0, n = rTypes["length"].as<unsigned>(); i < n; ++i)
                types.push_back(rTypes[i].as<std::string>());
        return mesh_to_val(meshioplusplus::reference_cells(types, pairs));
    });
}

/**
 * @brief Build a regular grid around a mesh. Returns
 * `{mesh, dims, origin, spacing, numOccupied}`. Exactly one of `resolution` and
 * `cellSize` must be given -- pass an empty array / 0 for the other.
 */
val voxelize_js(const val& rMeshObj, const val& rResolution, double cellSize, const val& rBounds,
                double padding, double paddingRelative, const std::string& rFill,
                const std::string& rSign, bool attachOccupancy, double maxCells,
                const std::string& rWatertightCheck, const std::string& rPlane) {
    return with_js_errors([&]() -> val {
        meshioplusplus::VoxelOptions options;
        options.mPlane = meshioplusplus::detail::planar_plane_from_name(rPlane);
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mFill = meshioplusplus::voxel_fill_from_name(rFill);
        options.mAttachOccupancy = attachOccupancy;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);

        meshioplusplus::VoxelResult r = meshioplusplus::voxelize(val_to_mesh(rMeshObj), options);
        const auto vec3i = [](const std::array<std::int64_t, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", static_cast<double>(a[static_cast<std::size_t>(i)]));
            return out;
        };
        const auto vec3d = [](const std::array<double, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", a[static_cast<std::size_t>(i)]);
            return out;
        };
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dims", vec3i(r.mDims));
        out.set("origin", vec3d(r.mOrigin));
        out.set("spacing", vec3d(r.mSpacing));
        out.set("numOccupied", static_cast<double>(r.mNumOccupied));
        return out;
    });
}

/**
 * @brief Build an octree (quadtree for a planar `line` skin) around a mesh.
 * Returns `{mesh, dimension, numLeaves, numHanging, finestLevel, origin, rootSize}`.
 * Pass an empty array for `rootCells`/`bounds` to take the defaults.
 */
val octree_js(const val& rMeshObj, const val& rRootCells, double minLevel, double maxLevel,
              const val& rBounds, double padding, double paddingRelative, double dimension,
              double sampleDistance, const std::string& rBalance, const std::string& rFill,
              const std::string& rSign, bool attachDistance, bool evenOdd, double maxCells,
              const std::string& rWatertightCheck, const std::string& rTransition, bool snap,
              double surfaceLevel, double curvatureThreshold, double featureAngle,
              const std::string& rSizeArray, const std::string& rPlane) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OctreeOptions options;
        options.mTransition = meshioplusplus::octree_transition_from_name(rTransition);
        options.mSnap = snap;
        options.mSurfaceLevel = static_cast<std::int64_t>(surfaceLevel);
        options.mCurvatureThreshold = curvatureThreshold;
        options.mFeatureAngle = featureAngle;
        options.mSizeArray = rSizeArray;
        options.mPlane = meshioplusplus::detail::planar_plane_from_name(rPlane);
        if (!rRootCells.isUndefined() && !rRootCells.isNull() &&
            rRootCells["length"].as<unsigned>() == 3)
            options.mRootCells = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rRootCells[0].as<double>()),
                 static_cast<std::int64_t>(rRootCells[1].as<double>()),
                 static_cast<std::int64_t>(rRootCells[2].as<double>())}};
        options.mMinLevel = static_cast<std::int64_t>(minLevel);
        options.mMaxLevel = static_cast<std::int64_t>(maxLevel);
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mDimension = static_cast<std::int64_t>(dimension);
        options.mSampleDistance = sampleDistance;
        options.mBalance = meshioplusplus::octree_balance_from_name(rBalance);
        options.mFill = meshioplusplus::voxel_fill_from_name(rFill);
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mAttachDistance = attachDistance;
        options.mEvenOdd = evenOdd;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);

        meshioplusplus::OctreeResult r = meshioplusplus::octree(val_to_mesh(rMeshObj), options);
        val origin = val::array();
        for (int i = 0; i < 3; ++i)
            origin.call<void>("push", r.mOrigin[static_cast<std::size_t>(i)]);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", static_cast<double>(r.mDimension));
        out.set("numLeaves", static_cast<double>(r.mNumLeaves));
        out.set("numHanging", static_cast<double>(r.mNumHanging));
        out.set("finestLevel", static_cast<double>(r.mFinestLevel));
        out.set("origin", origin);
        out.set("rootSize", r.mRootSize);
        out.set("numSnapped", static_cast<double>(r.mNumSnapped));
        out.set("numRefused", static_cast<double>(r.mNumRefused));
        return out;
    });
}

/**
 * @brief Mesh the inside of a skin on a balanced octree: `octree_mesh`. See
 * operations/octree_mesh.hpp and doc/octree_mesh.md.
 *
 * @param rOptions `{output, minSize, maxSize, maxLevel, bounds, padding,
 *   paddingRelative, curvatureAngle, featureAngle, cornerAngle, featureSize,
 *   gapCells, gapOutside, sizeArray, surfaceRegion, gradingLayers,
 *   skinGrading, surfaceSize, windingThreshold, windingBeta, conformity,
 *   alphaLong, alphaShort, preserveFeatures, fitIterations,
 *   dihedralFloorGuard, fill, keepOutside, attachDistance, attachQuality,
 *   pillow, hexGrading, untangleIterations, maxCells, maxTets, volumeFix, zeroVolumeFactor,
 *   capFlatness, crossingMargin, crossingGap, hexRetries, hexBalance}`, every key optional
 *   (an unknown key is an error) and defaulting to `OctreeMeshOptions`;
 *   `output` is `'tet'`, `'castellated'` or `'hex'`, `skinGrading`
 *   `'graded'` or `'uniform'`, `conformity` `'stuffing'` or `'cleaving'`,
 *   `fill` `'inside'`, `'all'` or `'cover'`, `hexGrading` `'uniform'` or
 *   `'graded'`, `bounds` six numbers.
 * @return `mesh` and every scalar `OctreeMeshResult` field in camelCase, plus
 *   `rootCells`, `leavesPerLevel`, `origin`, `timings` (`[stage, seconds]`
 *   pairs) and `warnings` as arrays.
 */
val octree_mesh_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::OctreeMeshOptions options;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the octreeMesh options",
                                {"output",
                                 "minSize",
                                 "maxSize",
                                 "maxLevel",
                                 "bounds",
                                 "padding",
                                 "paddingRelative",
                                 "curvatureAngle",
                                 "featureAngle",
                                 "cornerAngle",
                                 "featureSize",
                                 "gapCells",
                                 "gapOutside",
                                 "sizeArray",
                                 "surfaceRegion",
                                 "gradingLayers",
                                 "skinGrading",
                                 "surfaceSize",
                                 "windingThreshold",
                                 "windingBeta",
                                 "conformity",
                                 "alphaLong",
                                 "alphaShort",
                                 "preserveFeatures",
                                 "fitIterations",
                                 "dihedralFloorGuard",
                                 "fill",
                                 "keepOutside",
                                 "attachDistance",
                                 "attachQuality",
                                 "pillow",
                                 "hexGrading",
                                 "untangleIterations",
                                 "maxCells",
                                 "maxTets",
                                 "volumeFix",
                                 "zeroVolumeFactor",
                                 "capFlatness",
                                 "crossingMargin",
                                 "crossingGap",
                                 "hexRetries",
                                 "hexBalance"});
            const auto has = [&](const char* pKey) {
                return rOptions.hasOwnProperty(pKey) && !rOptions[pKey].isUndefined() &&
                       !rOptions[pKey].isNull();
            };
            const auto number = [&](const char* pKey) { return rOptions[pKey].as<double>(); };
            const auto integer = [&](const char* pKey) {
                return static_cast<std::int64_t>(rOptions[pKey].as<double>());
            };
            const auto flag = [&](const char* pKey) { return rOptions[pKey].as<bool>(); };
            const auto text = [&](const char* pKey) { return rOptions[pKey].as<std::string>(); };
            if (has("output"))
                options.mOutput = meshioplusplus::octree_mesh_output_from_name(text("output"));
            if (has("minSize"))
                options.mMinSize = number("minSize");
            if (has("maxSize"))
                options.mMaxSize = number("maxSize");
            if (has("maxLevel"))
                options.mMaxLevel = integer("maxLevel");
            if (has("bounds")) {
                const val bounds = rOptions["bounds"];
                if (bounds["length"].as<unsigned>() != 6)
                    throw std::invalid_argument(
                        "meshio++: octree_mesh: bounds must be six numbers "
                        "[xmin, ymin, zmin, xmax, ymax, zmax]");
                std::array<double, 6> b{};
                for (unsigned i = 0; i < 6; ++i)
                    b[i] = bounds[i].as<double>();
                options.mBounds = b;
            }
            if (has("padding"))
                options.mPadding = number("padding");
            if (has("paddingRelative"))
                options.mPaddingRelative = number("paddingRelative");
            if (has("curvatureAngle"))
                options.mCurvatureAngle = number("curvatureAngle");
            if (has("featureAngle"))
                options.mFeatureAngle = number("featureAngle");
            if (has("cornerAngle"))
                options.mCornerAngle = number("cornerAngle");
            if (has("featureSize"))
                options.mFeatureSize = number("featureSize");
            if (has("gapCells"))
                options.mGapCells = number("gapCells");
            if (has("gapOutside"))
                options.mGapOutside = flag("gapOutside");
            if (has("sizeArray"))
                options.mSizeArray = text("sizeArray");
            if (has("surfaceRegion"))
                options.mSurfaceRegion = text("surfaceRegion");
            if (has("gradingLayers"))
                options.mGradingLayers = integer("gradingLayers");
            if (has("skinGrading"))
                options.mSkinGrading =
                    meshioplusplus::octree_mesh_skin_grading_from_name(text("skinGrading"));
            if (has("surfaceSize"))
                options.mSurfaceSize = number("surfaceSize");
            if (has("windingThreshold"))
                options.mWindingThreshold = number("windingThreshold");
            if (has("windingBeta"))
                options.mWindingBeta = number("windingBeta");
            if (has("conformity"))
                options.mConformity =
                    meshioplusplus::octree_mesh_conformity_from_name(text("conformity"));
            if (has("alphaLong"))
                options.mAlphaLong = number("alphaLong");
            if (has("alphaShort"))
                options.mAlphaShort = number("alphaShort");
            if (has("preserveFeatures"))
                options.mPreserveFeatures = flag("preserveFeatures");
            if (has("fitIterations"))
                options.mFitIterations = integer("fitIterations");
            if (has("dihedralFloorGuard"))
                options.mDihedralFloorGuard = flag("dihedralFloorGuard");
            if (has("fill"))
                options.mFill = meshioplusplus::octree_mesh_fill_from_name(text("fill"));
            if (has("keepOutside"))
                options.mKeepOutside = flag("keepOutside");
            if (has("attachDistance"))
                options.mAttachDistance = flag("attachDistance");
            if (has("attachQuality"))
                options.mAttachQuality = flag("attachQuality");
            if (has("pillow"))
                options.mPillow = flag("pillow");
            if (has("hexGrading"))
                options.mHexGrading =
                    meshioplusplus::octree_mesh_hex_grading_from_name(text("hexGrading"));
            if (has("untangleIterations"))
                options.mUntangleIterations = integer("untangleIterations");
            if (has("maxCells"))
                options.mMaxCells = integer("maxCells");
            if (has("maxTets"))
                options.mMaxTets = integer("maxTets");
            if (has("volumeFix"))
                options.mVolumeFix = flag("volumeFix");
            if (has("zeroVolumeFactor"))
                options.mZeroVolumeFactor = number("zeroVolumeFactor");
            if (has("capFlatness"))
                options.mCapFlatness = number("capFlatness");
            if (has("crossingMargin"))
                options.mCrossingMargin = number("crossingMargin");
            if (has("crossingGap"))
                options.mCrossingGap = number("crossingGap");
            if (has("hexRetries"))
                options.mHexRetries = integer("hexRetries");
            if (has("hexBalance"))
                options.mHexBalance =
                    meshioplusplus::octree_mesh_hex_balance_from_name(text("hexBalance"));
        }

        meshioplusplus::OctreeMeshResult r =
            meshioplusplus::octree_mesh(val_to_mesh(rMeshObj), options);
        val origin = val::array();
        for (int i = 0; i < 3; ++i)
            origin.call<void>("push", r.mOrigin[static_cast<std::size_t>(i)]);
        val root_cells = val::array();
        for (int i = 0; i < 3; ++i)
            root_cells.call<void>("push",
                                  static_cast<double>(r.mRootCells[static_cast<std::size_t>(i)]));
        val leaves_per_level = val::array();
        for (const std::int64_t n : r.mLeavesPerLevel)
            leaves_per_level.call<void>("push", static_cast<double>(n));
        val timings = val::array();
        for (const auto& [stage, seconds] : r.mTimings) {
            val pair = val::array();
            pair.call<void>("push", stage);
            pair.call<void>("push", seconds);
            timings.call<void>("push", pair);
        }
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);

        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("output", std::string(meshioplusplus::octree_mesh_output_name(r.mOutput)));
        out.set("origin", origin);
        out.set("rootSize", r.mRootSize);
        out.set("rootCells", root_cells);
        out.set("leavesPerLevel", leaves_per_level);
        const std::pair<const char*, std::int64_t> counters[] = {
            {"maxLevel", r.mMaxLevel},
            {"finestLevel", r.mFinestLevel},
            {"surfaceLevel", r.mSurfaceLevel},
            {"numLeaves", r.mNumLeaves},
            {"numPoints", r.mNumPoints},
            {"numCells", r.mNumCells},
            {"numHexahedra", r.mNumHexahedra},
            {"numTetrahedra", r.mNumTetrahedra},
            {"numInside", r.mNumInside},
            {"numBoundaryCells", r.mNumBoundaryCells},
            {"numSurrogateFaces", r.mNumSurrogateFaces},
            {"numHanging", r.mNumHanging},
            {"numCutPoints", r.mNumCutPoints},
            {"numWarped", r.mNumWarped},
            {"numWarpRefused", r.mNumWarpRefused},
            {"numInverted", r.mNumInverted},
            {"numBoundaryEdgesOpen", r.mNumBoundaryEdgesOpen},
            {"numNonManifoldBoundaryEdges", r.mNumNonManifoldBoundaryEdges},
            {"numCorners", r.mNumCorners},
            {"numCornersSnapped", r.mNumCornersSnapped},
            {"numFeatureChains", r.mNumFeatureChains},
            {"numFeatureChainsMissed", r.mNumFeatureChainsMissed},
            {"numFeatureMoves", r.mNumFeatureMoves},
            {"numOptimizedMoves", r.mNumOptimizedMoves},
            {"numFlips", r.mNumFlips},
            {"numWindingRechecks", r.mNumWindingRechecks},
            {"numWindingSkipped", r.mNumWindingSkipped},
            {"numGapsFilled", r.mNumGapsFilled},
            {"numGapsSkipped", r.mNumGapsSkipped},
            {"numCollapsed", r.mNumCollapsed},
            {"numReordered", r.mNumReordered},
            {"numOverlaps", r.mNumOverlaps},
            {"numCapsRemoved", r.mNumCapsRemoved},
            {"numSplit", r.mNumSplit},
            {"numSlivers", r.mNumSlivers},
            {"numUntangled", r.mNumUntangled},
            {"numHexRetries", r.mNumHexRetries},
        };
        for (const auto& [name, value] : counters)
            out.set(name, static_cast<double>(value));
        out.set("minSize", r.mMinSize);
        out.set("maxSize", r.mMaxSize);
        out.set("minDihedral", r.mMinDihedral);
        out.set("maxDihedral", r.mMaxDihedral);
        out.set("minScaledJacobian", r.mMinScaledJacobian);
        out.set("hausdorffToSkin", r.mHausdorffToSkin);
        out.set("guaranteeApplies", r.mGuaranteeApplies);
        out.set("timings", timings);
        out.set("warnings", warnings);
        return out;
    });
}

/// @brief What is wrong with a surface, in numbers.
val surface_watertight_check_js(const val& rMeshObj) {
    return with_js_errors([&]() -> val {
        const meshioplusplus::SurfaceQuality q =
            meshioplusplus::surface_watertight_check(val_to_mesh(rMeshObj));
        val out = val::object();
        out.set("boundaryEdges", static_cast<double>(q.mBoundaryEdges));
        out.set("nonManifoldEdges", static_cast<double>(q.mNonManifoldEdges));
        out.set("inconsistentPairs", static_cast<double>(q.mInconsistentPairs));
        out.set("degenerateTriangles", static_cast<double>(q.mDegenerateTriangles));
        out.set("watertight", q.mWatertight);
        return out;
    });
}

namespace {

meshioplusplus::SurfaceDistanceOptions sdf_options_js(const std::string& rSign,
                                                      const std::string& rLocation, double band,
                                                      bool recordInside,
                                                      const std::string& rWatertightCheck) {
    meshioplusplus::SurfaceDistanceOptions options;
    options.mSign = meshioplusplus::sdf_sign_from_name(rSign);
    options.mLocation = meshioplusplus::sdf_location_from_name(rLocation);
    options.mBand = band;
    options.mRecordInside = recordInside;
    options.mWatertightCheck = meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
    return options;
}

}  // namespace

/**
 * @brief Signed distances from a flat `[x0,y0,z0, x1,y1,z1, ...]` array to a
 * surface. Returns a `Float64Array`; negative is inside.
 */
val sample_distance_js(const val& rSurfaceObj, const val& rPoints, const std::string& rSign,
                       double band, const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        const unsigned n = rPoints["length"].as<unsigned>();
        if (n % 3 != 0)
            throw meshioplusplus::ReadError(
                "sample_distance: points must be a flat array of x, y, z triples");
        std::vector<double> flat(n);
        for (unsigned i = 0; i < n; ++i)
            flat[i] = rPoints[i].as<double>();
        const NDArray query = NDArray::MakeView(meshioplusplus::DType::Float64,
                                                {static_cast<std::size_t>(n / 3), std::size_t{3}},
                                                reinterpret_cast<std::byte*>(flat.data()));
        return ndarray_to_float64_array(meshioplusplus::sample_distance(
            val_to_mesh(rSurfaceObj), query,
            sdf_options_js(rSign, "corner", band, false, rWatertightCheck)));
    });
}

/**
 * @brief Attach the signed distance from a query mesh to a surface. Returns
 * `{mesh, numBanded, quality}`.
 */
val distance_to_surface_js(const val& rQueryObj, const val& rSurfaceObj, const std::string& rSign,
                           const std::string& rLocation, double band, bool recordInside,
                           const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SurfaceDistanceResult r = meshioplusplus::distance_to_surface(
            val_to_mesh(rQueryObj), val_to_mesh(rSurfaceObj),
            sdf_options_js(rSign, rLocation, band, recordInside, rWatertightCheck));
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numBanded", static_cast<double>(r.mNumBanded));
        out.set("quality", quality);
        return out;
    });
}

/**
 * @brief Generate a grid over a surface and fill it with signed distances.
 *
 * Returns `{mesh, dims, origin, spacing, maxDepth, numBanded, quality}`, where
 * `dims` are the ROOT cell counts and `spacing` the FINEST cell size.
 *
 * `structure` is `"voxel"` or `"octree"`; `resolution`/`cellSize` size a voxel
 * grid and are an error with `"octree"`, whose finest cell is
 * `rootResolution / 2^maxDepth` and is therefore already determined.
 */
val compute_sdf_js(const val& rSurfaceObj, const std::string& rStructure, const val& rResolution,
                   double cellSize, const val& rBounds, double padding, double paddingRelative,
                   double rootResolution, double maxDepth, double bandCells, bool recordLevels,
                   double maxCells, const std::string& rSign, const std::string& rLocation,
                   double band, const std::string& rWatertightCheck) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SdfOptions options;
        options.mStructure = meshioplusplus::sdf_structure_from_name(rStructure);
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mRootResolution = static_cast<std::int64_t>(rootResolution);
        options.mMaxDepth = static_cast<std::int64_t>(maxDepth);
        options.mBandCells = bandCells;
        options.mRecordLevels = recordLevels;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mDistance =
            sdf_options_js(rSign, rLocation, band, /*recordInside=*/false, rWatertightCheck);

        meshioplusplus::SdfResult r =
            meshioplusplus::compute_sdf(val_to_mesh(rSurfaceObj), options);
        const auto vec3i = [](const std::array<std::int64_t, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", static_cast<double>(a[static_cast<std::size_t>(i)]));
            return out;
        };
        const auto vec3d = [](const std::array<double, 3>& a) {
            val out = val::array();
            for (int i = 0; i < 3; ++i)
                out.call<void>("push", a[static_cast<std::size_t>(i)]);
            return out;
        };
        val quality = val::object();
        quality.set("boundaryEdges", static_cast<double>(r.mQuality.mBoundaryEdges));
        quality.set("nonManifoldEdges", static_cast<double>(r.mQuality.mNonManifoldEdges));
        quality.set("inconsistentPairs", static_cast<double>(r.mQuality.mInconsistentPairs));
        quality.set("degenerateTriangles", static_cast<double>(r.mQuality.mDegenerateTriangles));
        quality.set("watertight", r.mQuality.mWatertight);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dims", vec3i(r.mDims));
        out.set("origin", vec3d(r.mOrigin));
        out.set("spacing", vec3d(r.mSpacing));
        out.set("maxDepth", static_cast<double>(r.mMaxDepth));
        out.set("numBanded", static_cast<double>(r.mNumBanded));
        out.set("quality", quality);
        return out;
    });
}

val isosurface_js(const val& rMeshObj, const std::string& rArray, const val& rIsovalues,
                  int component, bool recordParentIds, const std::string& rMethod,
                  const std::string& rGradient) {
    return with_js_errors([&]() -> val {
        meshioplusplus::IsosurfaceOptions options;
        options.mArrayName = rArray;
        const unsigned n = rIsovalues["length"].as<unsigned>();
        options.mIsovalues.reserve(n);
        for (unsigned i = 0; i < n; ++i)
            options.mIsovalues.push_back(rIsovalues[i].as<double>());
        if (component >= 0)
            options.mComponent = component;
        options.mRecordParentIds = recordParentIds;
        return mesh_to_val(meshioplusplus::isosurface(
            val_to_mesh(rMeshObj), options, meshioplusplus::isosurface_method_from_name(rMethod),
            rGradient));
    });
}

/**
 * @brief Gradient / divergence / curl of a point_data field.
 *
 * `component` is negative for EVERY component -- deliberately the opposite of
 * `isosurface_js`, where negative means the row magnitude. An empty `output`
 * selects `<array>:<operator>`.
 *
 * The result rides the mesh boundary as an (n, 3) or (n, 9) array, so its width
 * travels in the `point_data_components`/`cell_data_components` sibling maps
 * `mesh_to_val` emits -- without those a gradient would come back flattened to
 * (3n, 1), which is exactly the class of bug v9.9.0 fixed.
 */
val gradient_js(const val& rMeshObj, const std::string& rArray, const std::string& rOperator,
                const std::string& rMethod, const std::string& rLocation,
                const std::string& rOutput, int component, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::GradientOptions options;
        options.mArrayName = rArray;
        options.mOperator = meshioplusplus::gradient_operator_from_name(rOperator);
        options.mMethod = meshioplusplus::gradient_method_from_name(rMethod);
        options.mLocation =
            meshioplusplus::data_location_from_name(rLocation.empty() ? "cell" : rLocation);
        options.mOutputName = rOutput;
        if (component >= 0)
            options.mComponent = component;
        options.mOverwrite = overwrite;
        meshioplusplus::GradientResult r = meshioplusplus::gradient(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numFallback", static_cast<double>(r.mNumFallback));
        return out;
    });
}

/**
 * @brief The Hessian (second derivative) of a scalar point_data field --
 * gradient_js's companion one order further, for curvature-based adaptive
 * refinement.
 *
 * A composition of TWO gradient() calls, not a new numerical kernel: the
 * field is differentiated once (Point location), then that (n,3) gradient
 * is differentiated again with the default "gradient" operator, producing
 * (n,9) -- the flattened row-major 3x3 Hessian. `method` is forwarded to
 * BOTH internal passes. An empty `output` selects `<array>:hessian`.
 *
 * A field that is at most LINEAR has an exactly zero Hessian everywhere --
 * the one mesh-shape-independent guarantee. For a genuinely quadratic field
 * the composition is exact on a structured/symmetric mesh away from its own
 * boundary and a good, standard, but genuinely approximate curvature
 * estimate on an irregular mesh (see doc/hessian.md). Input must have
 * exactly one component.
 *
 * Like gradient_js, the result's (n,9) width travels in the
 * point_data_components/cell_data_components sibling maps mesh_to_val
 * emits.
 */
val hessian_js(const val& rMeshObj, const std::string& rArray, const std::string& rMethod,
               const std::string& rLocation, const std::string& rOutput, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::HessianOptions options;
        options.mArrayName = rArray;
        options.mMethod = meshioplusplus::gradient_method_from_name(rMethod);
        options.mLocation =
            meshioplusplus::data_location_from_name(rLocation.empty() ? "cell" : rLocation);
        options.mOutputName = rOutput;
        options.mOverwrite = overwrite;
        meshioplusplus::HessianResult r = meshioplusplus::hessian(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numFallback", static_cast<double>(r.mNumFallback));
        return out;
    });
}

/**
 * @brief The ZZ recovery-based error indicator plus marking.
 *
 * A composition of `gradient_js` with the measure-weighted point<->cell
 * averaging round trip; see operations/error.hpp for the indicator/marking
 * contract. `marking` "none" (default) attaches only the Float64 `error:zz`
 * indicator; any other policy also attaches an Int64 0/1 `error:marked`
 * array, so `refine`'s own `--where` selector needs no change at all.
 */
val estimate_error_js(const val& rMeshObj, const std::string& rArray, const std::string& rMethod,
                      const std::string& rMarking, double markingValue, const std::string& rOutput,
                      const std::string& rMarked, bool overwrite) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ErrorOptions options;
        options.mArrayName = rArray;
        options.mMethod = meshioplusplus::error_method_from_name(rMethod);
        options.mMarking = meshioplusplus::error_marking_from_name(rMarking);
        options.mMarkingValue = markingValue;
        options.mOutputName = rOutput;
        options.mMarkedName = rMarked;
        options.mOverwrite = overwrite;
        meshioplusplus::ErrorResult r =
            meshioplusplus::estimate_error(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("globalError", r.mGlobalError);
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numMarked", static_cast<double>(r.mNumMarked));
        return out;
    });
}

// error_size (roadmap 6.10.2): a per-point size field from a per-cell error
// indicator (Zienkiewicz and Zhu 1987); options {targetError (required),
// errorArray, order, minSize, maxSize, output, overwrite}.
val error_size_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        if (rOptions.isUndefined() || rOptions.isNull() || !rOptions.hasOwnProperty("targetError"))
            throw std::invalid_argument("meshio++: error_size: the options need 'targetError'");
        check_settings_keys(
            rOptions, "the errorSize options",
            {"targetError", "errorArray", "order", "minSize", "maxSize", "output", "overwrite"});
        meshioplusplus::ErrorSizeOptions o;
        o.mTargetError = rOptions["targetError"].as<double>();
        if (rOptions.hasOwnProperty("errorArray"))
            o.mErrorArray = rOptions["errorArray"].as<std::string>();
        if (rOptions.hasOwnProperty("order"))
            o.mOrder = rOptions["order"].as<double>();
        if (rOptions.hasOwnProperty("minSize"))
            o.mMinSize = rOptions["minSize"].as<double>();
        if (rOptions.hasOwnProperty("maxSize"))
            o.mMaxSize = rOptions["maxSize"].as<double>();
        if (rOptions.hasOwnProperty("output"))
            o.mOutputName = rOptions["output"].as<std::string>();
        if (rOptions.hasOwnProperty("overwrite"))
            o.mOverwrite = rOptions["overwrite"].as<bool>();
        meshioplusplus::ErrorSizeResult r = meshioplusplus::error_size(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numCells", static_cast<double>(r.mNumCells));
        out.set("numSkipped", static_cast<double>(r.mNumSkipped));
        out.set("numClamped", static_cast<double>(r.mNumClamped));
        out.set("minSize", r.mMinSize);
        out.set("maxSize", r.mMaxSize);
        return out;
    });
}

// check_conformity (roadmap 3.2.1): hanging nodes, T-junctions, partly
// overlapping and unwelded facets; options {tolerance, attachFlags}.
val check_conformity_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ConformityOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkConformity options",
                                {"tolerance", "attachFlags"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("attachFlags"))
                o.mAttachFlags = rOptions["attachFlags"].as<bool>();
        }
        meshioplusplus::ConformityResult r =
            meshioplusplus::check_conformity(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("dimension", static_cast<double>(r.mDimension));
        out.set("numHangingNodes", static_cast<double>(r.mNumHangingNodes));
        out.set("numTJunctions", static_cast<double>(r.mNumTJunctions));
        out.set("numPartialOverlaps", static_cast<double>(r.mNumPartialOverlaps));
        out.set("numUnweldedFacets", static_cast<double>(r.mNumUnweldedFacets));
        out.set("numBoundaryFacets", static_cast<double>(r.mNumBoundaryFacets));
        out.set("numNonManifoldFacets", static_cast<double>(r.mNumNonManifoldFacets));
        out.set("conforming", r.mConforming);
        out.set("interfaceMode", r.mInterfaceMode);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

// check_tetrahedra: inverted, degenerate and overlapping tetrahedra; options
// {zeroVolumeFactor}. The mesh is not changed.
val check_tetrahedra_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::TetrahedraCheckOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the checkTetrahedra options", {"zeroVolumeFactor"});
            if (rOptions.hasOwnProperty("zeroVolumeFactor"))
                o.mZeroVolumeFactor = rOptions["zeroVolumeFactor"].as<double>();
        }
        const meshioplusplus::TetrahedraCheckResult r =
            meshioplusplus::check_tetrahedra(val_to_mesh(rMeshObj), o);
        val out = val::object();
        out.set("numTetrahedra", static_cast<double>(r.mNumTetrahedra));
        out.set("numInverted", static_cast<double>(r.mNumInverted));
        out.set("numDegenerate", static_cast<double>(r.mNumDegenerate));
        out.set("numOverlaps", static_cast<double>(r.mNumOverlaps));
        out.set("minVolume", r.mMinVolume);
        out.set("maxVolume", r.mMaxVolume);
        out.set("valid", r.mValid);
        val warnings = val::array();
        for (const std::string& w : r.mWarnings)
            warnings.call<void>("push", w);
        out.set("warnings", warnings);
        return out;
    });
}

/// The outcome of a repair operation: `{ mesh, report }`, the report the object of the
/// JSON every binding returns.
val repair_result_to_val(const Mesh& rMesh, const std::string& rJson) {
    val out = val::object();
    out.set("mesh", mesh_to_val(rMesh));
    out.set("report", val::global("JSON").call<val>("parse", rJson));
    return out;
}

// split_non_manifold: see doc/split_non_manifold.md.
val split_non_manifold_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::SplitNonManifoldOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the splitNonManifold options",
                                {"vertices", "edges", "recordParentIds"});
            if (rOptions.hasOwnProperty("vertices"))
                o.mVertices = rOptions["vertices"].as<bool>();
            if (rOptions.hasOwnProperty("edges"))
                o.mEdges = rOptions["edges"].as<bool>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::split_non_manifold(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// fill_holes: see doc/fill_holes.md.
val fill_holes_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FillHolesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the fillHoles options",
                {"maxHoleEdges", "maxHoleSize", "relative", "fillStyle", "refine", "density",
                 "keepBoundaries", "fillValue", "regionForNewCells", "recordParentIds"});
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mMaxHoleEdges = static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("fillStyle"))
                o.mFillStyle = meshioplusplus::repair_fill_style_from_name(
                    rOptions["fillStyle"].as<std::string>());
            if (rOptions.hasOwnProperty("refine"))
                o.mRefine = rOptions["refine"].as<bool>();
            if (rOptions.hasOwnProperty("density"))
                o.mDensity = rOptions["density"].as<double>();
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::fill_holes(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// fix_cell_orientation: see doc/fix_cell_orientation.md.
val fix_cell_orientation_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::FixCellOrientationOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the fixCellOrientation options", {"types"});
            if (rOptions.hasOwnProperty("types"))
                o.mTypes = emscripten::vecFromJSArray<std::string>(rOptions["types"]);
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::fix_cell_orientation(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// stitch: see doc/stitch.md.
val stitch_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::StitchOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the stitch options",
                {"tolerance", "relative", "tJunctions", "onlyWithinComponent", "recordParentIds"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("tJunctions"))
                o.mTJunctions = rOptions["tJunctions"].as<bool>();
            if (rOptions.hasOwnProperty("onlyWithinComponent"))
                o.mOnlyWithinComponent = rOptions["onlyWithinComponent"].as<bool>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r = meshioplusplus::stitch(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// remove_degenerate_faces: see doc/remove_degenerate_faces.md.
val remove_degenerate_faces_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemoveDegenerateFacesOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the removeDegenerateFaces options",
                                {"needleRatio", "capAngle", "maxIterations", "preserveBoundary",
                                 "preserveFeatures", "featureAngle", "recordParentIds"});
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("preserveBoundary"))
                o.mPreserveBoundary = rOptions["preserveBoundary"].as<bool>();
            if (rOptions.hasOwnProperty("preserveFeatures"))
                o.mPreserveFeatures = rOptions["preserveFeatures"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::remove_degenerate_faces(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// resolve_self_intersections: see doc/resolve_self_intersections.md.
val resolve_self_intersections_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::ResolveSelfIntersectionsOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the resolveSelfIntersections options",
                                {"ring", "maxIterations", "maxHoleEdges", "fillValue",
                                 "regionForNewCells", "recordParentIds"});
            if (rOptions.hasOwnProperty("ring"))
                o.mRing = static_cast<int>(rOptions["ring"].as<double>());
            if (rOptions.hasOwnProperty("maxIterations"))
                o.mMaxIterations = static_cast<int>(rOptions["maxIterations"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mMaxHoleEdges = static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
        }
        const meshioplusplus::RepairStepResult r =
            meshioplusplus::resolve_self_intersections(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// wrap: see doc/wrap.md.
val wrap_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::WrapOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(
                rOptions, "the wrap options",
                {"cellSize", "offset", "relative", "isovalue", "project", "maxCells", "sharpEdges",
                 "featureAngle", "closeGaps", "transferData", "local", "rings", "maxHoleSize",
                 "keepBoundaries"});
            if (rOptions.hasOwnProperty("cellSize"))
                o.mCellSize = rOptions["cellSize"].as<double>();
            if (rOptions.hasOwnProperty("offset"))
                o.mOffset = rOptions["offset"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("isovalue"))
                o.mIsovalue = rOptions["isovalue"].as<double>();
            if (rOptions.hasOwnProperty("project"))
                o.mProject = rOptions["project"].as<bool>();
            if (rOptions.hasOwnProperty("maxCells"))
                o.mMaxCells = static_cast<std::int64_t>(rOptions["maxCells"].as<double>());
            if (rOptions.hasOwnProperty("sharpEdges"))
                o.mSharpEdges = rOptions["sharpEdges"].as<bool>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("closeGaps"))
                o.mCloseGaps = rOptions["closeGaps"].as<double>();
            if (rOptions.hasOwnProperty("transferData"))
                o.mTransferData = rOptions["transferData"].as<bool>();
            if (rOptions.hasOwnProperty("local"))
                o.mLocal = rOptions["local"].as<bool>();
            if (rOptions.hasOwnProperty("rings"))
                o.mRings = static_cast<int>(rOptions["rings"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
        }
        const meshioplusplus::WrapResult r = meshioplusplus::wrap(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_step_report_json(r, 0));
    });
}

// repair_ladder: see doc/repair.md.
val repair_ladder_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RepairLadderOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the repairLadder options",
                                {"steps",
                                 "maxRounds",
                                 "weldTolerance",
                                 "relative",
                                 "checkIntersections",
                                 "resolveSelfIntersections",
                                 "removeIslands",
                                 "stitchTolerance",
                                 "maxHoleEdges",
                                 "maxHoleSize",
                                 "fillStyle",
                                 "keepBoundaries",
                                 "needleRatio",
                                 "capAngle",
                                 "featureAngle",
                                 "ring",
                                 "minIslandDiagonal",
                                 "fillValue",
                                 "regionForNewCells",
                                 "recordParentIds",
                                 "fallback",
                                 "fallbackCellSize",
                                 "fallbackSharpEdges"});
            if (rOptions.hasOwnProperty("steps"))
                o.mSteps = emscripten::vecFromJSArray<std::string>(rOptions["steps"]);
            if (rOptions.hasOwnProperty("maxRounds"))
                o.mMaxRounds = static_cast<int>(rOptions["maxRounds"].as<double>());
            if (rOptions.hasOwnProperty("weldTolerance"))
                o.mWeldTolerance = rOptions["weldTolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("checkIntersections"))
                o.mCheckIntersections = rOptions["checkIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("resolveSelfIntersections"))
                o.mResolveSelfIntersections = rOptions["resolveSelfIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("removeIslands"))
                o.mRemoveIslands = rOptions["removeIslands"].as<bool>();
            if (rOptions.hasOwnProperty("stitchTolerance"))
                o.mStitch.mTolerance = rOptions["stitchTolerance"].as<double>();
            if (rOptions.hasOwnProperty("maxHoleEdges"))
                o.mFillHoles.mMaxHoleEdges =
                    static_cast<std::int64_t>(rOptions["maxHoleEdges"].as<double>());
            if (rOptions.hasOwnProperty("maxHoleSize"))
                o.mFillHoles.mMaxHoleSize = rOptions["maxHoleSize"].as<double>();
            if (rOptions.hasOwnProperty("fillStyle"))
                o.mFillHoles.mFillStyle = meshioplusplus::repair_fill_style_from_name(
                    rOptions["fillStyle"].as<std::string>());
            if (rOptions.hasOwnProperty("keepBoundaries"))
                o.mFillHoles.mKeepBoundaries =
                    emscripten::vecFromJSArray<std::string>(rOptions["keepBoundaries"]);
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mDegenerate.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mDegenerate.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("featureAngle"))
                o.mDegenerate.mFeatureAngle = rOptions["featureAngle"].as<double>();
            if (rOptions.hasOwnProperty("ring"))
                o.mIntersections.mRing = static_cast<int>(rOptions["ring"].as<double>());
            if (rOptions.hasOwnProperty("minIslandDiagonal"))
                o.mIslands.mMinDiagonal = rOptions["minIslandDiagonal"].as<double>();
            if (rOptions.hasOwnProperty("fillValue"))
                o.mFillHoles.mFillValue = rOptions["fillValue"].as<double>();
            if (rOptions.hasOwnProperty("regionForNewCells"))
                o.mFillHoles.mRegionForNewCells = rOptions["regionForNewCells"].as<std::string>();
            if (rOptions.hasOwnProperty("recordParentIds"))
                o.mRecordParentIds = rOptions["recordParentIds"].as<bool>();
            if (rOptions.hasOwnProperty("fallback"))
                o.mFallback = meshioplusplus::repair_fallback_from_name(
                    rOptions["fallback"].as<std::string>());
            if (rOptions.hasOwnProperty("fallbackCellSize"))
                o.mWrap.mCellSize = rOptions["fallbackCellSize"].as<double>();
            if (rOptions.hasOwnProperty("fallbackSharpEdges"))
                o.mWrap.mSharpEdges = rOptions["fallbackSharpEdges"].as<bool>();
        }
        meshioplusplus::RepairLadderResult r =
            meshioplusplus::repair_ladder(val_to_mesh(rMeshObj), o);
        return repair_result_to_val(r.mMesh, meshioplusplus::repair_ladder_report_json(r, 0));
    });
}

// diagnose: every defect of a mesh, as the report object of the JSON every
// binding returns. The mesh is not changed. See doc/diagnose.md.
val diagnose_js(const val& rMeshObj, const val& rOptions) {
    return with_js_errors([&]() -> val {
        meshioplusplus::DiagnoseOptions o;
        if (!rOptions.isUndefined() && !rOptions.isNull()) {
            check_settings_keys(rOptions, "the diagnose options",
                                {"tolerance", "relative", "checkIntersections", "quality",
                                 "needleRatio", "capAngle", "maxListed"});
            if (rOptions.hasOwnProperty("tolerance"))
                o.mTolerance = rOptions["tolerance"].as<double>();
            if (rOptions.hasOwnProperty("relative"))
                o.mRelative = rOptions["relative"].as<bool>();
            if (rOptions.hasOwnProperty("checkIntersections"))
                o.mCheckIntersections = rOptions["checkIntersections"].as<bool>();
            if (rOptions.hasOwnProperty("quality"))
                o.mQuality = rOptions["quality"].as<bool>();
            if (rOptions.hasOwnProperty("needleRatio"))
                o.mNeedleRatio = rOptions["needleRatio"].as<double>();
            if (rOptions.hasOwnProperty("capAngle"))
                o.mCapAngle = rOptions["capAngle"].as<double>();
            if (rOptions.hasOwnProperty("maxListed"))
                o.mMaxListed = static_cast<std::int64_t>(rOptions["maxListed"].as<double>());
        }
        const meshioplusplus::DiagnoseReport r = meshioplusplus::diagnose(val_to_mesh(rMeshObj), o);
        return val::global("JSON").call<val>("parse", meshioplusplus::diagnose_report_json(r, 0));
    });
}

/**
 * Remesh a surface by approximated centroidal Voronoi diagram (ACVD)
 * clustering: replace its triangulation with a new, near-uniformly-sized,
 * well-shaped one at `numClusters` vertices. Unlike every other
 * resolution-changing operation the output has NEW points and NEW
 * connectivity with no correspondence to the input -- point/cell data and
 * named regions are dropped, field data is carried. See doc/remesh.md.
 */
val remesh_js(const val& rMeshObj, std::int64_t numClusters, int subdivide, double subsampleRatio,
              int maxSubdivide, int maxIterations, int maxRepairPasses, const std::string& rMetric,
              double gradation, bool preserveBoundary, double maxAnisotropy) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshOptions options;
        options.mNumClusters = numClusters;
        options.mSubdivide = subdivide;
        options.mSubsampleRatio = subsampleRatio;
        options.mMaxSubdivide = maxSubdivide;
        options.mMaxIterations = maxIterations;
        options.mMaxRepairPasses = maxRepairPasses;
        options.mMetric = meshioplusplus::remesh_metric_from_name(rMetric);
        options.mGradation = gradation;
        options.mPreserveBoundary = preserveBoundary;
        options.mMaxAnisotropy = maxAnisotropy;
        meshioplusplus::RemeshResult r = meshioplusplus::remesh(val_to_mesh(rMeshObj), options);
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numClusters", static_cast<double>(r.mNumClusters));
        out.set("numIterations", static_cast<double>(r.mNumIterations));
        out.set("subdivideApplied", static_cast<double>(r.mSubdivideApplied));
        out.set("numIsolatedClusters", static_cast<double>(r.mNumIsolatedClusters));
        out.set("numNonManifoldVertices", static_cast<double>(r.mNumNonManifoldVertices));
        return out;
    });
}

/**
 * Retetrahedralize a volume mesh (or a closed surface) at a caller-chosen
 * resolution by isosurface stuffing -- remesh's volumetric sibling. Same
 * no-correspondence output contract (new points, new connectivity;
 * point/cell data and named regions are dropped, field data is carried).
 * `resolution`/`cellSize`/`bounds` share `voxelize_js`'s own convention:
 * `resolution` is a length-3 array or undefined/null, `cellSize <= 0` means
 * unset, `bounds` is a length-6 array or undefined/null. See
 * doc/remesh_volume.md.
 */
val remesh_volume_js(const val& rMeshObj, const val& rResolution, double cellSize,
                     const val& rBounds, double padding, double paddingRelative, double maxCells,
                     double maxTets, double warpFraction, const std::string& rSign,
                     const std::string& rWatertightCheck, const std::string& rMethod) {
    return with_js_errors([&]() -> val {
        meshioplusplus::RemeshVolumeOptions options;
        if (!rResolution.isUndefined() && !rResolution.isNull() &&
            rResolution["length"].as<unsigned>() == 3)
            options.mResolution = std::array<std::int64_t, 3>{
                {static_cast<std::int64_t>(rResolution[0].as<double>()),
                 static_cast<std::int64_t>(rResolution[1].as<double>()),
                 static_cast<std::int64_t>(rResolution[2].as<double>())}};
        if (cellSize > 0.0)
            options.mCellSize = cellSize;
        if (!rBounds.isUndefined() && !rBounds.isNull() && rBounds["length"].as<unsigned>() == 6) {
            std::array<double, 6> b{};
            for (unsigned i = 0; i < 6; ++i)
                b[i] = rBounds[i].as<double>();
            options.mBounds = b;
        }
        options.mPadding = padding;
        options.mPaddingRelative = paddingRelative;
        options.mMaxCells = static_cast<std::int64_t>(maxCells);
        options.mMaxTets = static_cast<std::int64_t>(maxTets);
        options.mWarpFraction = warpFraction;
        options.mDistance.mSign = meshioplusplus::sdf_sign_from_name(rSign);
        options.mDistance.mWatertightCheck =
            meshioplusplus::sdf_watertight_check_from_name(rWatertightCheck);
        meshioplusplus::RemeshVolumeResult r =
            meshioplusplus::remesh_volume(val_to_mesh(rMeshObj), options,
                                          meshioplusplus::remesh_volume_method_from_name(rMethod));
        val out = val::object();
        out.set("mesh", mesh_to_val(r.mMesh));
        out.set("numTets", static_cast<double>(r.mNumTets));
        out.set("numVerticesWarped", static_cast<double>(r.mNumVerticesWarped));
        out.set("numTetsRejected", static_cast<double>(r.mNumTetsRejected));
        out.set("numNonManifoldEdges", static_cast<double>(r.mNumNonManifoldEdges));
        out.set("numWarpRefused", static_cast<double>(r.mNumWarpRefused));
        out.set("minDihedral", r.mMinDihedral);
        out.set("maxDihedral", r.mMaxDihedral);
        return out;
    });
}

void init_js_ops_generate() {
    emscripten::function("isosurface", &isosurface_js);
    emscripten::function("grid", &grid_js);
    emscripten::function("rectangle", &rectangle_js);
    emscripten::function("box", &box_js);
    emscripten::function("disk", &disk_js);
    emscripten::function("uvSphere", &uv_sphere_js);
    emscripten::function("icosaSphere", &icosa_sphere_js);
    emscripten::function("cylinder", &cylinder_js);
    emscripten::function("referenceTriangle", &reference_triangle_js);
    emscripten::function("ngon", &ngon_js);
    emscripten::function("annulus", &annulus_js);
    emscripten::function("lshape", &lshape_js);
    emscripten::function("plateWithHole", &plate_with_hole_js);
    emscripten::function("honeycomb", &honeycomb_js);
    emscripten::function("referenceCells", &reference_cells_js);
    emscripten::function("line", &line_js);
    emscripten::function("circle", &circle_js);
    emscripten::function("helix", &helix_js);
    emscripten::function("spherePoints", &sphere_points_js);
    emscripten::function("boxPoints", &box_points_js);
    emscripten::function("tetraSphere", &tetra_sphere_js);
    emscripten::function("octaSphere", &octa_sphere_js);
    emscripten::function("cubeSphere", &cube_sphere_js);
    emscripten::function("geoSphere", &geo_sphere_js);
    emscripten::function("torus", &torus_js);
    emscripten::function("moebius", &moebius_js);
    emscripten::function("tube", &tube_js);
    emscripten::function("cone", &cone_js);
    emscripten::function("capsule", &capsule_js);
    emscripten::function("boxSurface", &box_surface_js);
    emscripten::function("platonic", &platonic_js);
    emscripten::function("ball", &ball_js);
    emscripten::function("sphericalShell", &spherical_shell_js);
    emscripten::function("pipe", &pipe_js);
    emscripten::function("fichera", &fichera_js);
    emscripten::function("solidTorus", &solid_torus_js);
    emscripten::function("voxelize", &voxelize_js);
    emscripten::function("octree", &octree_js);
    emscripten::function("octreeMesh", &octree_mesh_js);
    emscripten::function("surfaceWatertightCheck", &surface_watertight_check_js);
    emscripten::function("sampleDistance", &sample_distance_js);
    emscripten::function("distanceToSurface", &distance_to_surface_js);
    emscripten::function("computeSdf", &compute_sdf_js);
    emscripten::function("gradient", &gradient_js);
    emscripten::function("hessian", &hessian_js);
    emscripten::function("estimateError", &estimate_error_js);
    emscripten::function("errorSize", &error_size_js);
    emscripten::function("checkConformity", &check_conformity_js);
    emscripten::function("checkTetrahedra", &check_tetrahedra_js);
    emscripten::function("splitNonManifold", &split_non_manifold_js);
    emscripten::function("fillHoles", &fill_holes_js);
    emscripten::function("fixCellOrientation", &fix_cell_orientation_js);
    emscripten::function("stitch", &stitch_js);
    emscripten::function("removeDegenerateFaces", &remove_degenerate_faces_js);
    emscripten::function("resolveSelfIntersections", &resolve_self_intersections_js);
    emscripten::function("wrap", &wrap_js);
    emscripten::function("repairLadder", &repair_ladder_js);
    emscripten::function("diagnose", &diagnose_js);
    emscripten::function("remesh", &remesh_js);
    emscripten::function("remeshVolume", &remesh_volume_js);
}

}  // namespace meshioplusplus_js
