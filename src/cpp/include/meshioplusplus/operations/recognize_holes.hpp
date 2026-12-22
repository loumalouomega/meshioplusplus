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
 * @file operations/recognize_holes.hpp
 * @brief The drilled holes of a fitted plate and the patterns they make
 * (roadmap 17.5.1, 17.5.2).
 *
 * `fit_primitives` finds cylinders, and `fit_cad` builds faces from them, but a
 * cylinder may be a bore, a boss or one step of a counterbore.
 * `recognize_holes(skin)` reads the features back off the annotated skin
 * (`segment:patch` and the `fit:patch_*` table), without changing it.
 *
 * ### Holes
 *
 * A **wall** is a set of cylinder patches that touch, share an axis and have one
 * radius, so a wall a seam splits is one, with every source triangle. Its
 * facets' normals say on which side the material is: towards the axis it is a
 * hole, away from it a boss (counted, not listed). Its two rims are then traced
 * to what lies across them:
 *
 *  - a plane across the axis facing **out** of the bore is an opening, unless
 *    all it touches is a wider coaxial wall, when it is a shoulder;
 *  - one facing **back** into it is a floor when it touches nothing else, and a
 *    shoulder when all else it touches is one narrower coaxial wall.
 *
 * Walls joined by shoulders are one hole. Two openings make it `Through`, one
 * and a floor `Blind`, and more than one wall `Counterbore`. Anything else is
 * left `Unclassified` with a `HoleReason`: an open scan, a wall that does not go
 * all the way round, a conical floor, a patch `fit_cad` demoted to facets, a
 * face `face_support` found no scan behind.
 *
 * ### Patterns
 *
 * Holes with one direction, one opening plane and the same steps are projected
 * onto that plane and searched for rectangular grids (at least 2 x 2, or a row
 * of 3) and equally spaced circles. Every member is on a site of its own, within
 * the tolerance of where the other members put it; missing sites and the holes
 * beside them are reported, and no hole is invented. When a grid and a circle
 * explain the same holes (a square of four), the pattern is `Ambiguous` and
 * carries both.
 *
 * Holes, and the members of a pattern, are ordered by position, so shuffling
 * the skin's cells changes nothing. Serial.
 */

// System includes
#include <array>
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/// Cell data (Int64): the hole a cell bounds (its walls, floor and shoulders), or -1.
inline constexpr const char* kHoleIdName = "hole:id";
/// Cell data (Int64): the `HoleKind` of that hole, or -1.
inline constexpr const char* kHoleKindName = "hole:kind";
/// Cell data (Int64): the pattern that hole belongs to, or -1.
inline constexpr const char* kHolePatternName = "hole:pattern";

/// What a hole is.
enum class HoleKind : std::int32_t { Unclassified = 0, Through = 1, Blind = 2, Counterbore = 3 };

/// Why a hole is `Unclassified`.
enum class HoleReason : std::int32_t {
    None = 0,
    OpenBoundary = 1,      ///< the wall borders the edge of an open surface
    AmbiguousWall = 2,     ///< the wall's normals or edges do not say which side is material
    PartialWall = 3,       ///< the wall does not go all the way round its axis
    InterruptedWall = 4,   ///< another face cuts through the wall
    DemotedWall = 5,       ///< `fit_cad` left the wall as facets
    DemotedNeighbour = 6,  ///< `fit_cad` left the face across a rim as facets
    NonPlanarRim = 7,      ///< the face across a rim is not a plane (a drill point, a chamfer)
    ObliqueRim = 8,        ///< the plane across a rim is not square to the axis
    FloorFeatures = 9,     ///< the floor carries something other than one narrower step
    InferredFace = 10,     ///< `face_support` found no scan behind one of its faces
    Undercut = 11,         ///< a step wider than one nearer the opening
    Enclosed = 12          ///< a cavity with a floor at both ends
};

/// The scan behind a hole's faces (`face_support`'s classes, the worst of them).
enum class HoleSupport : std::int32_t { Unknown = -1, Measured = 0, Partial = 1, Inferred = 2 };

/// How a pattern places its holes.
enum class HolePatternModel : std::int32_t {
    Grid = 1,
    Circle = 2,
    Ambiguous = 3  ///< a grid and a circle both explain the same holes
};

/// `"unclassified"`, `"through"`, `"blind"` or `"counterbore"`.
MESHIOPLUSPLUS_API const char* hole_kind_name(HoleKind Kind) noexcept;
/// The snake_case name of a reason (`"open_boundary"`); `""` for `None`.
MESHIOPLUSPLUS_API const char* hole_reason_name(HoleReason Reason) noexcept;
/// `"unknown"`, `"measured"`, `"partial"` or `"inferred"`.
MESHIOPLUSPLUS_API const char* hole_support_name(HoleSupport Support) noexcept;
/// `"grid"`, `"circle"` or `"ambiguous"`.
MESHIOPLUSPLUS_API const char* hole_pattern_model_name(HolePatternModel Model) noexcept;

struct RecognizeHolesOptions {
    /// The largest distance, in the mesh's units, between what counts as one
    /// position, radius, depth or plane; at most 0 takes three times the largest
    /// `fit:patch_tolerance`, as `fit_cad` does.
    double mTolerance = 0.0;
    /// The largest angle, in degrees, between directions that count as parallel.
    double mAngleToleranceDeg = 1.0;
    /// The name of the mesh's length unit, copied to the report.
    std::string mUnits;
};

/// One wall of a hole.
struct HoleStep {
    double mDiameter = 0.0;
    double mDepth = 0.0;
};

struct RecognizedHole {
    HoleKind mKind = HoleKind::Unclassified;
    HoleReason mReason = HoleReason::None;
    bool mThrough = false;  ///< open at both ends (a counterbore may be either)
    /// The unit axis, from the opening into the material. A through hole of one
    /// diameter has two openings: its first component of any size is positive.
    std::array<double, 3> mAxis{0.0, 0.0, 0.0};
    /// Where the axis meets the opening; for an unclassified hole, a point of
    /// the axis beside the wall.
    std::array<double, 3> mCentre{0.0, 0.0, 0.0};
    double mDiameter = 0.0;        ///< of the narrowest step
    double mDepth = 0.0;           ///< of all the steps together
    std::vector<HoleStep> mSteps;  ///< from the opening inwards
    /// The largest distance of a wall's points from its cylinder.
    double mResidual = 0.0;
    HoleSupport mSupport = HoleSupport::Unknown;
    std::int64_t mPattern = -1;          ///< index into `mPatterns`
    std::vector<std::int64_t> mPatches;  ///< `segment:patch` labels: walls, shoulders, floor
    std::vector<std::int64_t> mFaces;    ///< the solid's `fit_cad:face` numbers, when known
};

/// A hole that is no member of a pattern but lies beside one of its empty sites.
struct HoleOutlier {
    std::int64_t mHole = -1;
    double mDistance = 0.0;                      ///< from that site
    std::array<double, 3> mSite{0.0, 0.0, 0.0};  ///< that site
};

struct HolePattern {
    HolePatternModel mModel = HolePatternModel::Grid;
    std::array<double, 3> mAxis{0.0, 0.0, 0.0};  ///< the members' shared direction
    double mDiameter = 0.0;                      ///< the members' mean `mDiameter`
    double mDepth = 0.0;                         ///< the members' mean `mDepth`
    double mResidual = 0.0;                      ///< the largest distance of a member from its site
    /// Indices into `mHoles`, by site: along the first grid direction, then
    /// the second; counter-clockwise about `mAxis` for a circle.
    std::vector<std::int64_t> mMembers;
    std::vector<std::array<double, 3>> mMissing;  ///< sites with no hole
    std::vector<HoleOutlier> mOutliers;

    ///@name The grid (`Grid` and `Ambiguous`)
    ///@{
    std::array<std::int64_t, 2> mGridCount{0, 0};   ///< the second is 1 for a row
    std::array<double, 2> mGridPitch{0.0, 0.0};     ///< the second is 0 for a row
    std::array<double, 3> mGridOrigin{0, 0, 0};     ///< the first site
    std::array<double, 3> mGridDirection{0, 0, 0};  ///< of the first pitch, a unit vector
    ///@}

    ///@name The circle (`Circle` and `Ambiguous`)
    ///@{
    std::int64_t mCircleCount = 0;  ///< sites
    double mCircleRadius = 0.0;     ///< through the hole centres
    std::array<double, 3> mCircleCentre{0, 0, 0};
    std::array<double, 3> mCircleStart{0, 0, 0};  ///< the first site
    ///@}
};

struct RecognizeHolesResult {
    Mesh mMesh;  ///< the skin with `hole:id`, `hole:kind` and `hole:pattern`
    std::vector<RecognizedHole> mHoles;
    std::vector<HolePattern> mPatterns;
    std::int64_t mNumClassified = 0;
    std::int64_t mNumBosses = 0;  ///< walls with their material inside
    double mTolerance = 0.0;      ///< the distance tolerance used
    std::string mUnits;
};

/**
 * @brief The holes of a fitted skin and their patterns (see the file comment).
 *
 * @p rSkin may be the mesh `fit_cad`'s native backend returns, which carries the
 * fit table and its faces: demoted patches are then read off it.
 *
 * @throws std::invalid_argument on a mesh without `segment:patch` or the
 * `fit:patch_*` table, a volume mesh, or a tolerance that is not finite.
 */
MESHIOPLUSPLUS_API RecognizeHolesResult recognize_holes(const Mesh& rSkin,
                                                        const RecognizeHolesOptions& rOptions = {});

/**
 * @brief The same, with the solid `fit_cad` built from @p rSkin.
 *
 * The OpenCASCADE backend returns a new mesh of the solid without the fit
 * table. Its `fit_cad:patch`, `fit_cad:face` and `fit_cad:type` cell data say
 * which patches became analytic faces, and `fit_cad:face_support`, when
 * `face_support` added it, which of those the scan supports.
 *
 * @throws std::invalid_argument also on a solid without those cell data.
 */
MESHIOPLUSPLUS_API RecognizeHolesResult recognize_holes(const Mesh& rSkin, const Mesh& rSolid,
                                                        const RecognizeHolesOptions& rOptions = {});

}  // namespace meshioplusplus
