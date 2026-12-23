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
 * @file detail/surface_classify.hpp
 * @brief The patches, ridges and corners of a triangle surface: what
 * `adapt_volume` keeps of a volume's boundary and `adapt_surface` of a surface.
 *
 * An edge is a ridge when it does not have exactly two faces, when its two
 * faces differ in label, when the caller says so, or (with
 * `mPreserveFeatures`) when their normals turn by more than the feature angle.
 * Patches are what the faces form across the other edges. A vertex is a
 * *corner* where the ridge graph branches, ends or turns by more than the
 * corner angle, where chains between different patches meet, and where patches
 * touch without a ridge; the other ridge vertices lie on a *chain*.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"

// Project includes (private, not installed)
#include "tet_remesh.hpp"

namespace meshioplusplus {
namespace detail {

/// The surface `classify_surface` reads.
struct SurfaceClassifyInput {
    std::vector<Vec3> mPoints;
    std::vector<std::array<std::int64_t, 3>> mFaces;  ///< wound triangles
    std::vector<std::int32_t> mLabel;                 ///< per face; a change of label is a ridge
    std::vector<std::uint64_t> mForcedRidges;         ///< sorted `edge_key64`s
    std::vector<std::uint8_t> mForcedCorners;         ///< per point, or empty
    double mFeatureAngleDeg = 30.0;
    double mCornerAngleDeg = 30.0;
    bool mPreserveFeatures = true;
    /// A face no higher than this over its longest edge has a normal that says
    /// little (a scan's needles): it takes a neighbour's. 0: every face its own.
    double mThinHeight = 0.0;
    /// Folds in a connected run shorter than this in all are no features, unless
    /// a label or a forced ridge is among them. 0: every fold is one.
    double mLeastFeature = 0.0;
};

/// What `classify_surface` found.
struct SurfaceClassification {
    std::vector<std::int32_t> mPatch;  ///< per face, numbered by first face
    std::int32_t mNumPatches = 0;
    std::vector<std::uint8_t> mKind;     ///< per point, a `TetVertexKind` (Interior: on no face)
    std::vector<std::int32_t> mFeature;  ///< patch (Surface) or chain (Ridge), else -1
    std::vector<double> mChainParam;     ///< arc length on the chain (Ridge)
    std::unordered_map<std::uint64_t, std::int32_t> mRidgeEdges;  ///< edge -> chain
    std::vector<TetRidgeChain> mChains;
};

SurfaceClassification classify_surface(const SurfaceClassifyInput& rInput);

}  // namespace detail
}  // namespace meshioplusplus
