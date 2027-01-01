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
 * @file operations/octree_mesh_internal.hpp
 * @brief What the stages of `octree_mesh` share: the prepared skin, its trees,
 * the frame and the balanced octree, and one entry point per output.
 *
 * A **core-private** header: nothing installed names it.
 */

// System includes
#include <array>
#include <chrono>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "../detail/feature_snap.hpp"
#include "../detail/linear_octree.hpp"
#include "../detail/octree_size_field.hpp"
#include "../detail/tri_bvh.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"

namespace meshioplusplus {
namespace detail {

/// The prefix of every `octree_mesh` message.
inline constexpr const char* kOctreeMeshPrefix = "meshio++: octree_mesh: ";

/// Everything the outputs are built from. Not movable once built: the trees
/// point into the skin's soup.
/**
 * @brief The inside test's shortcut for a closed skin.
 *
 * The winding number of a closed, consistently oriented skin is an integer
 * that only changes across the skin. The leaves the skin does not cut join
 * into regions through their shared faces, and one region has one winding
 * number, evaluated at a few of its leaves. A point in a *deep* leaf -- one
 * neither it nor any of its 26 neighbours is cut -- takes that integer instead
 * of a winding-number evaluation: its closed box is skin-free with a margin of
 * a leaf, so a cut flag rounded the wrong way at a shared face cannot reach it.
 * Points beside the skin are evaluated as before, so every decision that uses a
 * winding number's value rather than its side (the snapping, the cuts, the
 * manifold repair's scores) sees the same numbers.
 */
struct OctreeMeshFlood {
    static constexpr std::int32_t kUnknown = std::numeric_limits<std::int32_t>::min();
    /// The tree the flood was computed on, kept as it was: a later split of a
    /// leaf does not move the skin.
    LinearOctree mTree;
    /// Per leaf of `mTree`, its region's winding number, or `kUnknown`.
    std::vector<std::int32_t> mValue;
    std::array<double, 3> mOrigin{{0.0, 0.0, 0.0}};
    double mFine = 0.0;
    bool mActive = false;
};

struct OctreeMeshSetup {
    OctreeSkin mSkin;
    TriBvh mBvh;
    DistanceQuery mQuery;
    OctreeFrame mFrame;
    std::vector<OctreeFeatureEdge> mFeatures;
    SizeField mField;
    /// The balanced octree, with per-leaf candidates and cut flags.
    AdaptiveOctree mOctree;
    /// The skin's bounding-box diagonal.
    double mDiagonal = 0.0;
    /// -1 when the skin is wound inside out (its winding numbers are negated).
    double mWindingSign = 1.0;
    /// Points at most this far from the skin are on it.
    double mOnSkin = 0.0;
    /// The flooded winding numbers of a closed skin (inactive otherwise).
    OctreeMeshFlood mFlood;
};

/// A stopwatch that records each stage's seconds in the result.
struct OctreeMeshClock {
    std::chrono::steady_clock::time_point mStart = std::chrono::steady_clock::now();
    void Lap(OctreeMeshResult& rResult, const char* pStage);
};

/// Log a warning and keep it in the result.
void octree_mesh_warn(OctreeMeshResult& rResult, const std::string& rMessage);

/// The neighbours the 2:1 rule covers for the output: all of them, but only
/// those across faces for weakly balanced graded hexahedra.
OctreeAdjacency octree_mesh_adjacency(const OctreeMeshOptions& rOptions);

/// Build the setup's octree over its frame: refined by the size field (and to
/// @p SurfaceLevel at the skin when that is not negative), the leaves the skin
/// cuts dilated by the grading layers, and balanced.
void octree_mesh_build_tree(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                            std::int32_t SurfaceLevel);

/// Flood the winding numbers of a closed skin through the leaves of the
/// setup's octree it does not cut; a skin that is not closed, a winding
/// threshold within 0.1 of an integer, or `MESHIOPLUSPLUS_OCTREE_MESH_FLOOD=0`
/// in the environment (a test hook) leaves it inactive.
void octree_mesh_flood(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions);

/// The winding number at every point (the skin's orientation applied), with
/// the values near the threshold re-evaluated more accurately.
std::vector<double> octree_mesh_winding(const OctreeMeshSetup& rSetup,
                                        const std::vector<Vec3>& rPoints,
                                        const OctreeMeshOptions& rOptions,
                                        OctreeMeshResult& rResult);

/// The centre of every leaf of a tree.
std::vector<Vec3> octree_mesh_leaf_centres(const OctreeFrame& rFrame, const LinearOctree& rTree);

/// The signed distance (negative inside, 0 on the skin) and the closest skin
/// point of every point.
void octree_mesh_signed_distance(const OctreeMeshSetup& rSetup, const std::vector<Vec3>& rPoints,
                                 const OctreeMeshOptions& rOptions, OctreeMeshResult& rResult,
                                 std::vector<double>& rDistance, std::vector<Vec3>& rClosest);

/// Fill the report's octree counters (leaves per level, finest level).
void octree_mesh_report_tree(const LinearOctree& rTree, OctreeMeshResult& rResult);

/// The castellated output.
void octree_mesh_castellated(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                             OctreeMeshResult& rResult);

/// A tetrahedral mesh between the stages of the tetrahedral output.
struct OctreeMeshTets {
    std::vector<Vec3> mPoints;
    std::vector<std::array<std::int64_t, 4>> mTets;
    /// Per tetrahedron, its material (0 outside, 1 inside, higher for nested shells).
    std::vector<std::int32_t> mMaterial;
    /// Per tetrahedron, 1 when stuffing or optimisation changed it.
    std::vector<std::uint8_t> mCut;
    /// Per tetrahedron, the level of the leaf it lies in.
    std::vector<std::int64_t> mLevel;
    /// Per tetrahedron, its lattice shape class (0 when cut).
    std::vector<std::int64_t> mShape;
    /// Per point, 1 when it lies on the skin or an interface.
    std::vector<std::uint8_t> mOnSkin;
    /// Per point, 1 on a feature corner, 2 on a feature chain.
    std::vector<std::uint8_t> mFeature;
    /// Pairs of consecutive feature chain points that share no boundary edge.
    std::vector<std::array<std::int64_t, 2>> mChainGaps;
    std::int32_t mNumMaterials = 2;
};

/// The lattice of the balanced octree, stuffed (or cleaved) to the skin.
void octree_mesh_stuffed_lattice(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                                 OctreeMeshResult& rResult, OctreeMeshTets& rOut);

/// The material of a winding number @p W: 1 inside the skin, L inside the
/// (L-1)-th nested shell, at most @p Levels.
std::int32_t octree_mesh_material(double W, double Threshold, std::int32_t Levels);

/// The point just beside the centroid of a triangle of the skin, a thousandth of
/// its shortest edge inside the solid (@p Inward 1) or outside it (-1); the
/// centroid of a triangle without a normal.
Vec3 octree_mesh_beside(const OctreeMeshSetup& rSetup, std::size_t Triangle, double Inward);

/// Per triangle of the skin its shell under cleaving: the material just inside
/// it (the winding number a thousandth of its shortest edge inside its
/// centroid), so 1 is the outer skin and L the interface between the
/// materials L-1 and L.
std::vector<std::int32_t> octree_mesh_triangle_shells(const OctreeMeshSetup& rSetup,
                                                      const OctreeMeshOptions& rOptions,
                                                      std::int32_t Levels);

/// Per skin point the shell of its triangles (0: no triangle uses it).
std::vector<std::int32_t> octree_mesh_point_shells(const OctreeMeshSetup& rSetup,
                                                   const std::vector<std::int32_t>& rTriShell);

/// Snap the tetrahedra's boundary onto the skin's feature corners and chains.
void octree_mesh_snap_features(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                               OctreeMeshResult& rResult, OctreeMeshTets& rTets);

/// After the optimisation: the feature corners of every kept tetrahedron whose
/// least dihedral angle is under the sliver bound (15 degrees) are released
/// (they still slide on the skin) and the optimisation runs again, twice at
/// most. On a scan the corners the boundary was snapped to are mostly noise
/// and pin the flat cells beside them; chain nodes stay, since releasing one
/// rounds a real edge. Returns the corners released.
std::int64_t octree_mesh_release_features(OctreeMeshSetup& rSetup,
                                          const OctreeMeshOptions& rOptions,
                                          OctreeMeshResult& rResult, OctreeMeshTets& rTets);

/// Fit the skin's nodes along it and optimise the tetrahedra (ODT relocation,
/// flips) under the dihedral-floor guard.
void octree_mesh_optimize(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                          OctreeMeshResult& rResult, OctreeMeshTets& rTets);

/// Fill with tetrahedra the notches the feature snap left on its chains: the
/// pyramid from an apex over the planar polygon the boundary fan walks between
/// two consecutive chain nodes that share no boundary edge. A gap whose fan is
/// not planar, not single-material or would invert a tetrahedron is skipped.
/// Nothing is added when the output keeps the outside tetrahedra.
void octree_mesh_fill_chain_gaps(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                                 OctreeMeshResult& rResult, OctreeMeshTets& rTets);

/// The signed volume of the tetrahedron @p rTet over @p rPoints, and the
/// tolerance under which it counts as zero: @p ZeroVolumeFactor times the cube of its
/// longest edge, plus the effect of the six significant digits of written coordinates.
std::pair<double, double> octree_mesh_volume_and_tolerance(const std::vector<Vec3>& rPoints,
                                                           const std::array<std::int64_t, 4>& rTet,
                                                           double ZeroVolumeFactor = 1.0e-6);

/// Remove the degenerate and the inverted tetrahedra: one whose volume is zero
/// relative to its longest edge is collapsed (its nodes merge onto one,
/// preferably a feature node, then a skin node, and the tetrahedra which become
/// degenerate are dropped); one whose volume is negative beyond that tolerance
/// has two nodes swapped to be positive. A collapse moves one node of a
/// tetrahedron's edge onto the other, shortest edge first, never a feature node,
/// and only when no tetrahedron around the moved node is inverted or made
/// degenerate by it. The pairs of tetrahedra left overlapping are counted.
void octree_mesh_fix_volumes(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                             OctreeMeshResult& rResult, OctreeMeshTets& rTets);

/// The two-sided distance between the triangles @p rFaces over @p rPoints (an output's
/// boundary) and the skin, in @p rResult, with a warning for what is lost of the skin:
/// parts thinner than the cells, walls that were joined (`lost_detail.hpp`). @p pBetween
/// has the interfaces that stand for nested shells and are not in @p rFaces; null when
/// that is not known, and then there is no warning.
void octree_mesh_measure_skin(const OctreeMeshSetup& rSetup, const std::vector<Vec3>& rPoints,
                              const std::vector<std::array<std::int64_t, 3>>& rFaces,
                              const std::vector<std::array<std::int64_t, 3>>* pBetween,
                              OctreeMeshResult& rResult);

/// The hexahedral output.
void octree_mesh_hexahedra(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                           OctreeMeshResult& rResult);

/// The edge of the leaf holding @p rP (clamped into the forest).
double octree_mesh_local_size(const OctreeMeshSetup& rSetup, const Vec3& rP);

/// The point at arc length @p At along the polyline through the skin points @p rChain (clamped
/// to its ends).
Vec3 octree_mesh_along_chain(const std::vector<Vec3>& rSkin,
                             const std::vector<std::int64_t>& rChain, double At);

/// The feature graph without the chains shorter than a cell (both outputs): on a scanned skin
/// a short crease is noise the boundary cannot follow, and pinning it leaves the cells around
/// it flat. A corner is kept when a kept chain ends at it. @p Uniform is the grid's edge (0:
/// the local leaf at the chain's midpoint). @p rDropped counts the chains dropped.
FeatureGraph octree_mesh_drop_short_chains(const OctreeMeshSetup& rSetup,
                                           const FeatureGraph& rGraph, double Uniform,
                                           std::int64_t& rDropped);

/// Write the tetrahedra (the inside materials, and the outside on request) to
/// the result's mesh, with their regions and data.
void octree_mesh_emit_tets(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions,
                           OctreeMeshResult& rResult, const OctreeMeshTets& rIn);

}  // namespace detail
}  // namespace meshioplusplus
