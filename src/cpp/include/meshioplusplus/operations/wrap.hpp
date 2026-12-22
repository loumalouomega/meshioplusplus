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
 * a sheet into a plate. Sharp edges are rounded to the cell size. The output is a new
 * mesh without data or regions; `interpolate` brings data over.
 *
 * @see doc/wrap.md
 */

// System includes
#include <cstdint>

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
};

/// The outcome of `wrap`.
struct WrapResult : RepairStepReport {
    Mesh mMesh;  ///< one `triangle` block
};

/**
 * @brief Wrap the 2-D cells of @p rMesh.
 * @return counts: `num_points`, `num_faces`, `num_components`, `num_projected`,
 *         `num_projection_refused`, `num_lattice_cells`; a warning and an empty mesh
 *         when the input encloses nothing.
 * @throws std::invalid_argument when there is no surface cell, an option is out of
 *         range, or the lattice would exceed `mMaxCells`.
 */
MESHIOPLUSPLUS_API WrapResult wrap(const Mesh& rMesh, const WrapOptions& rOptions = {});

}  // namespace meshioplusplus
