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
#pragma once

/**
 * @file operations/fill_holes.hpp
 * @brief Close the holes of a surface with patches that match their rim.
 *
 * ### Which holes
 *
 * The boundary half-edges are walked against the surrounding faces, staying in
 * one fan of faces at every vertex, and a walk that meets a vertex twice is cut
 * into simple loops there, so two holes touching in a point are two holes. A loop
 * is left open, and reported with the reason, when it is longer or wider than the
 * limits, lies on a boundary to keep, has no width (a seam: see `stitch`), or
 * passes faces that disagree about their side or a non-manifold edge.
 *
 * ### The patch
 *
 * After Liepa, "Filling Holes in Meshes", SGP 2003: among the triangulations of
 * the loop the one whose largest dihedral angle, the rim's included, is least, and
 * of those the one of least area (dynamic programming, O(n^3) in the loop's
 * edges); then triangles split to the rim's edge density with Delaunay flips; then
 * the new points faired with the rim fixed. `RepairFillStyle` chooses the
 * fairing: `Curved` a thin plate that continues the surface's curvature, `Flat` a
 * membrane, and `Fan` skips all this for a fan round the rim's centre. An edge
 * that would get a third face is never made; when that rules out every
 * triangulation the hole gets a fan, with a warning.
 *
 * ### Data
 *
 * The new cells are one triangle block at the end, flagged in `repair:created`.
 * Their floating-point data is `mFillValue`, their other data that of the face
 * across their longest rim edge, or of the nearest new cell that has one. A new
 * point blends the point data of the corners it was placed between.
 *
 * @see doc/fill_holes.md
 */

// System includes
#include <cstdint>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `fill_holes`.
struct FillHolesOptions {
    /// Leave holes of more edges open; not positive for no limit.
    std::int64_t mMaxHoleEdges = 100;
    /// Leave holes open whose bounding box has a longer diagonal; not positive for
    /// no limit.
    double mMaxHoleSize = 0.1;
    /// `mMaxHoleSize` is a fraction of the mesh's bounding-box diagonal.
    bool mRelative = true;
    RepairFillStyle mFillStyle = RepairFillStyle::Curved;
    /// Split the patch's triangles to the rim's density. Without it the patch has
    /// no new point, except the centre of a fan.
    bool mRefine = true;
    /// The higher, the finer the patch.
    double mDensity = std::numbers::sqrt2;
    /// Regions whose holes stay open: a loop with an edge in a Side region or in a
    /// Cell region of lines, or with every point in a Point region.
    std::vector<std::string> mKeepBoundaries;
    /// The floating-point data of the new cells.
    double mFillValue = std::numeric_limits<double>::quiet_NaN();
    /// The Cell region the new cells join; empty for none.
    std::string mRegionForNewCells;
    /// Attach `repair:parent_cell` and `repair:source_point`.
    bool mRecordParentIds = false;
};

/**
 * @brief Fill the holes of the 2-D cells of @p rMesh.
 * @return counts: `num_holes`, `num_holes_filled`, `num_holes_skipped`,
 *         `num_faces_added`, `num_points_added`, `num_boundary_edges_before`,
 *         `num_boundary_edges_after`.
 * @throws std::invalid_argument for a higher-order surface cell, an unknown
 *         region, or an option out of range.
 */
MESHIOPLUSPLUS_API RepairStepResult fill_holes(const Mesh& rMesh,
                                               const FillHolesOptions& rOptions = {});

}  // namespace meshioplusplus
