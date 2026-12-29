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
 * @file operations/sweep_path.hpp
 * @brief Sweep a surface into a volume, or a curve into a surface, along a
 * curved rail (`sweep_path`, roadmap 16.2.1) or through a series of matching
 * sections (`loft`, 16.2.2).
 *
 * Both take the profiles `extrude` takes and give the cells it gives (a
 * triangle a `wedge` per layer, a quad a `hexahedron`, a line a `quad`), with
 * the same data and regions carried and the same names: `bottom`, `top` and
 * `side` (a closed sweep has only `side`). What differs is where each level's
 * copy of the profile goes.
 *
 * **sweep_path** carries the profile along a polyline of rail points in frames
 * that do not twist: the frame at a station is the one before turned by the
 * least rotation taking the one tangent to the next (discrete parallel
 * transport; A. J. Hanson and H. Ma, "Parallel transport approach to curve
 * framing", Indiana University TR425, 1995, after R. L. Bishop, "There is more
 * than one way to frame a curve", Amer. Math. Monthly 82, 1975), so a straight
 * piece or an inflection, where a Frenet frame is undefined or flips, changes
 * nothing. The tangent at a rail point of a polyline bisects its two segments;
 * with `mSmoothRailBspline` the rail is the C2 cubic spline through the points
 * and the tangent its own. A closed rail comes back turned by an angle (its
 * holonomy, `mHolonomyDeg`); the turn is taken out evenly along the arc length
 * so the last level is the first and the ends weld.
 *
 * The profile's points are read as `x`, `y` along the frame's normal and
 * binormal and `z` along the tangent, so a profile drawn about the origin in
 * the xy plane rides on the rail; with `mInPlace` it already stands at the
 * rail's first point and is carried rigidly from there. `mTwistDeg` turns and
 * `mScaleStart` to `mScaleEnd` scale the profile, both linearly in arc length.
 *
 * **loft** joins `K >= 2` sections of the same connectivity, node by node:
 * straight lines, a Catmull-Rom curve (C1) or a cubic B-spline (C2) through
 * each node's `K` places, `mSubdivisionsPerSpan` layers between two sections.
 * The curve's parameter is the sections' mean distance apart. Sections that
 * are single closed loops of lines need only as many points: the start and the
 * sense of each loop are turned to lie nearest the loop before. Floating-point
 * point data that every section has is interpolated like the points; other
 * data comes from the first section.
 *
 * **Folding.** A profile wider than the rail's radius of curvature sweeps
 * through itself: a cell with a corner of non-positive Jacobian is refused by
 * its layer, or counted in `mNumFolded` with `mAllowFolded`.
 *
 * With `mCapEnds`, an open sweep of a closed loop of lines (a tube) is closed
 * by triangles at both ends, named by the Cell regions `bottom` and `top`.
 *
 * Serial and deterministic: every index is a function of the input's order.
 *
 * @see doc/sweep_path.md
 */

// System includes
#include <array>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/extrude.hpp"

namespace meshioplusplus {

/// Cell data (Int32) naming each swept cell's layer, with `mRecordLayers`.
inline constexpr const char* kSweepPathLayerName = "sweep_path:layer";
/// Cell data (Int32) naming each lofted cell's layer, with `mRecordLayers`.
inline constexpr const char* kLoftLayerName = "loft:layer";

/// Options for `sweep_path`.
struct SweepPathOptions {
    /// The rail, point by point; at least two (three for a closed one). A
    /// closed rail may repeat its first point at its end.
    std::vector<std::array<double, 3>> mRailPoints;
    /// Run the cubic spline through the rail points instead of the polyline.
    bool mSmoothRailBspline = false;
    /// Levels added inside every rail segment; 0 has one layer per segment.
    std::int32_t mSubdivisions = 0;
    /// The profile's scale at the rail's start and end; positive, and equal
    /// for a closed rail.
    double mScaleStart = 1.0;
    double mScaleEnd = 1.0;
    /// The profile's turn about the rail from start to end, in degrees; a
    /// multiple of 360 for a closed rail.
    double mTwistDeg = 0.0;
    /// Join the rail's end to its start.
    bool mClosed = false;
    /// Close the ends of a swept closed loop of lines with triangles.
    bool mCapEnds = true;
    /// The direction the profile's x axis starts out nearest to; zero takes
    /// the x axis, or the y axis for a rail that starts along x.
    std::array<double, 3> mUp{{0.0, 0.0, 0.0}};
    /// The profile already stands at the rail's first point.
    bool mInPlace = false;
    /// Return folded cells, counted, instead of refusing them.
    bool mAllowFolded = false;
    /// Attach `sweep_path:layer`.
    bool mRecordLayers = false;
    /// As `ExtrudeOptions::mMaxCells`.
    std::int64_t mMaxCells = 20000000;
};

/// How `loft` runs between the sections.
enum class LoftInterpolation : std::int32_t {
    Linear = 0,
    CatmullRom = 1,
    Bspline = 2,
};

/// "linear", "catmull-rom" or "bspline".
MESHIOPLUSPLUS_API const char* loft_interpolation_name(LoftInterpolation Interpolation);
/// The reverse. @throws std::invalid_argument on another name.
MESHIOPLUSPLUS_API LoftInterpolation loft_interpolation_from_name(const std::string& rName);

/// Options for `loft`.
struct LoftOptions {
    /// Layers between two consecutive sections; at least 1.
    std::int32_t mSubdivisionsPerSpan = 4;
    LoftInterpolation mInterpolation = LoftInterpolation::CatmullRom;
    /// Join the last section to the first; at least three sections.
    bool mClosed = false;
    /// As `SweepPathOptions`.
    bool mCapEnds = true;
    bool mAllowFolded = false;
    /// Attach `loft:layer`.
    bool mRecordLayers = false;
    std::int64_t mMaxCells = 20000000;
};

/// The swept mesh and what went into it.
struct SweepPathResult {
    /// The mesh, its cell counts, the least scaled Jacobian and the warnings,
    /// as `extrude` reports them.
    SweepResult mSweep;
    /// Layers swept.
    std::int64_t mNumLayers = 0;
    /// Volume cells with a corner of non-positive Jacobian (`mAllowFolded`).
    std::int64_t mNumFolded = 0;
    /// Triangles closing the ends of a tube.
    std::int64_t mNumCapTriangles = 0;
    /// The rail's length; the sections' summed mean distance for `loft`.
    double mLength = 0.0;
    /// The turn parallel transport leaves on a closed rail, in degrees in
    /// (-180, 180], spread along it; 0 on an open one and for `loft`.
    double mHolonomyDeg = 0.0;
};

/**
 * @brief Sweep @p rMesh's surface (or curve) along a rail.
 * @throws std::invalid_argument on a bad option, a rail with fewer points than
 *         it needs, a repeated point or a segment that doubles back, a face
 *         along the rail, a folded cell (unless allowed), or an exceeded budget.
 * @throws Unsupported as `extrude`.
 */
MESHIOPLUSPLUS_API SweepPathResult sweep_path(const Mesh& rMesh, const SweepPathOptions& rOptions);

/**
 * @brief The same along the single chain of `line` cells of @p rRail, walked
 * from its lowest-numbered end (or, for a loop, which closes the sweep, from
 * its lowest point); `mRailPoints` is ignored.
 * @throws std::invalid_argument also when the lines are not one chain.
 */
MESHIOPLUSPLUS_API SweepPathResult sweep_path(const Mesh& rMesh, const Mesh& rRail,
                                              const SweepPathOptions& rOptions = {});

/**
 * @brief Join matching sections into a volume (or curves into a surface).
 * @throws std::invalid_argument on fewer than two sections, sections whose
 *         cells or points do not match, two sections in the same place, a
 *         folded cell (unless allowed), a bad option or an exceeded budget.
 * @throws Unsupported as `extrude`.
 */
MESHIOPLUSPLUS_API SweepPathResult loft(const std::vector<const Mesh*>& rSections,
                                        const LoftOptions& rOptions = {});

}  // namespace meshioplusplus
