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
 * @file detail/sweep_topology.hpp
 * @brief The sweep every profile operation shares (`extrude`, `revolve`,
 * `sweep_path`, `loft`; roadmap 16.2): a surface's triangles and quads, or a
 * curve's lines, copied at `L` levels and joined into wedges, hexahedra or
 * quads on `detail/layer_sweep.hpp`, with the profile's data and regions
 * carried to what they sweep to and the end and side regions named.
 *
 * The caller gathers the profile (`sweep_gather`), turns the faces it wants
 * turned (`sweep_flip_face`), and hands `sweep_layers` a `SweepPlan`: how many
 * layers, whether the last level is the first again, and where point `P` goes
 * at level `K`. Points are the profile's (level 0 stays where it is unless the
 * plan's `mPlaceFirst` moves it), then each level's own copies.
 *
 * A **core-private** header: no installed header names it. Serial and
 * deterministic: every index is a function of the input's order.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/extrude.hpp"

namespace meshioplusplus::detail {

/// The profile: the cells that are swept, and what else the mesh holds.
struct SweepProfile {
    bool mCurve = false;                              // lines sweep to quads
    std::vector<std::array<std::int64_t, 4>> mFaces;  // a triangle has -1 last
    std::vector<std::array<std::int64_t, 2>> mLines;
    std::vector<std::size_t> mSourceBlock;              // per element
    std::vector<std::int64_t> mSourceRow;               // per element
    std::vector<std::vector<std::int64_t>> mElementOf;  // per input block and row, or -1
    std::vector<char> mIsProfileBlock;                  // per input block
    std::vector<char> mIsLowerBlock;                    // per input block
    std::vector<double> mXyz;                           // three coordinates per point
    std::vector<char> mUsed;                            // per point, used by an element
    std::size_t NumElements() const { return mCurve ? mLines.size() : mFaces.size(); }
    Vec3 Point(std::int64_t P) const {
        const auto p = static_cast<std::size_t>(P);
        return {mXyz[3 * p], mXyz[3 * p + 1], mXyz[3 * p + 2]};
    }
};

/// The top-dimensional cells of @p rMesh as a profile.
/// @throws std::invalid_argument when there is nothing to sweep or a cell names
///         a missing point; Unsupported for a cell that cannot be swept. The
///         messages name @p rOp.
SweepProfile sweep_gather(const Mesh& rMesh, const std::string& rOp);

/// A face's Newell normal (twice its area vector).
Vec3 sweep_face_normal(const SweepProfile& rPr, const std::array<std::int64_t, 4>& rF);

/// Wind a face the other way, its first corner kept.
void sweep_flip_face(std::array<std::int64_t, 4>& rF);

/// How the sweep is laid out: the offsets the collapse rule reads, where each
/// new point goes, and the names.
struct SweepPlan {
    std::string mOp;
    int mLayers = 1;
    std::vector<double> mOffsets;  // point-major, n * L
    bool mPeriodic = false;
    bool mCollapsedEdgeWedges = false;
    std::function<void(std::size_t, int, double*)> mPlace;  // (point, level, out xyz)
    bool mPlaceFirst = false;                               // level 0 is placed by mPlace too
    std::string mLayerName;
    bool mRecordLayers = false;
    std::string mFirstName, mLastName;
    std::int64_t mMaxCells = 0;
};

/// Sweep @p rPr (gathered from @p rMesh) as @p rPlan says into @p rRes.
/// @throws std::invalid_argument when the cells exceed the plan's budget.
void sweep_layers(const Mesh& rMesh, const SweepProfile& rPr, const SweepPlan& rPlan,
                  SweepResult& rRes);

}  // namespace meshioplusplus::detail
