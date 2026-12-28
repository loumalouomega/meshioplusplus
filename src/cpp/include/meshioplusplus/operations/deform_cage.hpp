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
 * @file operations/deform_cage.hpp
 * @brief Deformation by a cage: a coarse closed triangle surface around a mesh,
 * whose moved vertices carry everything inside it along, in closed form.
 *
 * `deform_cage(mesh, cage, cage_deformed)` writes every point of `mesh` in
 * coordinates of the undeformed cage and evaluates them on the deformed one, so
 * the target may be of any kind: a surface, a volume, polyhedra, a point cloud.
 * No system is solved; the cost is the points times the cage's triangles.
 *
 * - **Mean value coordinates** (T. Ju, S. Schaefer and J. Warren, "Mean value
 *   coordinates for closed triangular meshes", SIGGRAPH 2005): defined
 *   everywhere, inside the cage and out, continuous across it, linear on its
 *   triangles, and exact for an affine map: a cage scaled, sheared or turned
 *   does the same to the mesh, to rounding.
 * - **Green coordinates** (Y. Lipman, D. Levin and D. Cohen-Or, "Green
 *   coordinates", SIGGRAPH 2008): the cage's face normals take part too, scaled
 *   by each face's stretch, so the deformation is close to conformal: shapes
 *   turn with the cage instead of shearing, and the mesh does not follow the
 *   cage exactly. Exact for a similarity. Defined inside the cage only: a point
 *   outside it is refused.
 *
 * Both reproduce the mesh bit for bit when the cage does not move. The cage is
 * every `triangle` block of its mesh, closed, each edge shared by two triangles
 * that run along it in opposite directions; a cage wound inward is taken as
 * wound outward. Its deformed twin must have the same points and triangles.
 * Points move; connectivity, data and regions pass through. Every point is
 * independent, so the result is the same for any number of threads.
 */

// System includes
#include <cstdint>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// The coordinates `deform_cage` writes the points in.
enum class CageCoordinates : std::int32_t {
    /// Mean value coordinates: everywhere, exact for affine maps.
    MeanValue = 0,
    /// Green coordinates: inside the cage, close to conformal.
    Green = 1,
};

/// Parse `"mean_value"` or `"green"`.
MESHIOPLUSPLUS_API CageCoordinates cage_coordinates_from_name(const std::string& rName);

/// How `deform_cage` deforms.
struct CageOptions {
    CageCoordinates mCoordinates = CageCoordinates::MeanValue;
};

/// What `deform_cage` did.
struct CageResult {
    /// The deformed mesh.
    Mesh mMesh;
    /// Points that moved, and the farthest any did.
    std::int64_t mNumNodesMoved = 0;
    double mMaxDisplacement = 0.0;
    /// Volume cells with a negative signed volume afterwards.
    std::int64_t mNumInverted = 0;
    /// Points outside the cage (mean value coordinates move them too).
    std::int64_t mNumOutside = 0;
};

/**
 * @brief Carry @p rMesh along from @p rCage to @p rCageDeformed (see the file
 *        comment).
 * @throws std::invalid_argument on points without three coordinates, a cage with
 *         cells other than triangles, open, badly wound, flat or holding a
 *         non-finite coordinate, a deformed cage with other points or triangles,
 *         or, for Green coordinates, a point of the mesh outside the cage.
 */
MESHIOPLUSPLUS_API CageResult deform_cage(const Mesh& rMesh, const Mesh& rCage,
                                          const Mesh& rCageDeformed,
                                          const CageOptions& rOptions = {});

}  // namespace meshioplusplus
