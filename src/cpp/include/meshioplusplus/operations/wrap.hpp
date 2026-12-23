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
 * @file operations/wrap.hpp
 * @brief A new closed manifold surface round whatever a surface mesh encloses.
 *
 * For input that is past mending: triangle soups, overlapping and intersecting
 * parts, holes of any size. The generalised winding number (Jacobson, Kavan and
 * Sorkine-Hornung, SIGGRAPH 2013; Barill et al., SIGGRAPH 2018) says of any point
 * how far the input goes round it; the output is where its absolute value passes
 * `mIsovalue`, taken off a graded tetrahedral lattice that is fine at the input and
 * coarse elsewhere, one vertex per crossed lattice edge. Such a surface is closed
 * and manifold by construction. Its points then move onto the input where it is
 * near, as far as no face turns over. The idea of remeshing a soup over an octree is
 * that of Huang, Zhou and Guibas, "ManifoldPlus" (arXiv:2005.11621), and with an
 * offset that of alpha wrapping; both are followed as published descriptions only.
 *
 * An open sheet encloses nothing: give `mOffset` to wrap at a distance, which turns
 * a sheet into a plate.
 *
 * Edges and corners come out rounded to the cell size; `mSharpEdges` puts points on
 * them (extended marching cubes, Kobbelt et al., SIGGRAPH 2001, with the error
 * function of dual contouring, Ju et al., SIGGRAPH 2002). `mCloseGaps` fills the
 * places where the surface faces itself across no more than that width, by a
 * morphological closing, and leaves the rest where it was. The output is a new mesh without data or
 * regions unless `mTransferData` asks for those of the nearest input.
 *
 * ### Local
 *
 * With `mLocal` the mesh keeps its cells except round its defects: the cells at
 * borders, non-manifold edges and vertices, and intersections, `mRings` rings of them
 * as well, make room for the parts of the wrap that lie there. A strip of least area
 * (Fuchs, Kedem and Uselton, Commun. ACM 20(10), 1977) joins each border of those
 * parts to the border of what was kept. A place where the borders do not match, or
 * where the new faces would intersect others, is tried again with more rings and
 * else left as it was, which the report says. Every other cell, point, value and
 * region entry stays as it was.
 *
 * @see doc/wrap.md
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/repair_step.hpp"

namespace meshioplusplus {

/// Options for `wrap`.
struct WrapOptions {
    /// The size of the lattice cells at the input.
    double mCellSize = 0.01;
    /// Everything within this distance of the input is inside as well; 0 for none.
    double mOffset = 0.0;
    /// `mCellSize` and `mOffset` are fractions of the bounding-box diagonal.
    bool mRelative = true;
    /// The winding number that counts as inside, between 0 and 1.
    double mIsovalue = 0.5;
    /// Move the points onto the input where it is near (not with an offset).
    bool mProject = true;
    /// The most lattice cells to make.
    std::int64_t mMaxCells = 20000000;
    /// Put points on the edges and corners of the input.
    bool mSharpEdges = false;
    /// The least angle between the normals of two faces that makes the edge between
    /// them sharp, in degrees.
    double mFeatureAngle = 30.0;
    /// Close gaps up to this width without making the rest thicker; 0 for none. In
    /// the units of `mCellSize`.
    double mCloseGaps = 0.0;
    /// Give the cells and points the data and the Cell regions of the nearest input,
    /// and flag cells more than one lattice cell from it in `repair:created`. For a
    /// surface mesh only. With `mLocal`: for the new cells.
    bool mTransferData = false;
    /// Rebuild only the places with defects. For a surface mesh, without an offset.
    bool mLocal = false;
    /// With `mLocal`: rings of cells round a defect to rebuild as well.
    int mRings = 1;
    /// With `mLocal`: leave holes open whose bounding box has a longer diagonal; not
    /// positive for no limit. In the units of `mCellSize`.
    double mMaxHoleSize = 0.1;
    /// With `mLocal`: regions whose holes stay open, as in `fill_holes`.
    std::vector<std::string> mKeepBoundaries;
};

/// The outcome of `wrap`: one `triangle` block, without maps from the input, or with
/// `mLocal` the input's blocks, `triangle` blocks of new faces and the maps.
struct WrapResult : RepairStepResult {};

/**
 * @brief Wrap the 2-D cells of @p rMesh.
 * @return counts: `num_points`, `num_faces`, `num_components`, `num_projected`,
 *         `num_projection_refused`, `num_lattice_cells`, with `mSharpEdges`
 *         `num_feature_points` and with `mTransferData` `num_faces_far`; a warning and
 *         an empty mesh when the input encloses nothing. With `mLocal`: `num_places`,
 *         `num_places_left`, `num_faces_removed`, `num_faces_added`,
 *         `num_points_added`, `num_defects_before`, `num_defects_after`, `iterations`.
 * @throws std::invalid_argument when there is no surface cell, an option is out of
 *         range, or the lattice would exceed `mMaxCells`.
 */
MESHIOPLUSPLUS_API WrapResult wrap(const Mesh& rMesh, const WrapOptions& rOptions = {});

}  // namespace meshioplusplus
