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
 * @file tetrahedralize.hpp
 * @brief Tetrahedra filling a closed triangle surface, its triangles kept
 * (roadmap 6.7), through an optional backend.
 *
 * The input is a closed, manifold, consistently oriented triangle surface,
 * such as a `mesh_cad_surface` result or a boundary layer's cap: an open,
 * non-manifold, misoriented or degenerate one is refused by name, with the
 * counts of `surface_watertight_check`. Its connected shells are oriented
 * outward (a shell whose triangles face in is turned), and each shell bounds
 * a region: the inside of the shell minus the shells directly inside it
 * (found by the winding number of one of their points). A box inside a box
 * gives two regions, the shell between them and the inner box. Each region
 * is meshed on its own, from its shell and its inner shells turned inward,
 * so neighbouring regions share the inner shell's triangles exactly and the
 * tetrahedra conform across it.
 *
 * Three built-in backends. Netgen's nglib (J. Schöberl, "NETGEN: an advancing front
 * 2D/3D-mesh generator based on abstract rules", Comput. Visual. Sci. 1,
 * 1997; LGPL-2.1, built with `MESHIOPLUSPLUS_WITH_NETGEN`, linked
 * dynamically, never vendored) keeps the surface's triangles and points
 * exactly, which is checked, and `mOptimizeSteps` passes of its volume
 * optimisation follow; calls into nglib are serialised (its state is
 * global). The native octree backend, always built, is `octree_mesh`'s
 * isosurface stuffing at the surface's own size (F. Labelle and J. R.
 * Shewchuk, "Isosurface stuffing", ACM TOG 26, 2007): its boundary is fitted
 * to the surface within the reported Hausdorff distance rather than kept,
 * its dihedral angles bounded where the stuffing's guarantee holds. `Auto` takes
 * Netgen when it is built in and the octree backend otherwise, with a
 * warning; asking for Netgen without it throws `Unsupported` naming the
 * flag. Each region is meshed in one thread, so the result is
 * deterministic.
 *
 * A third backend, `Native` (unreleased), is built in and keeps the surface:
 * a constrained Delaunay tetrahedralization (L. Diazzi, D. Panozzo,
 * A. Vaxman and M. Attene, "Constrained Delaunay Tetrahedrization: A Robust
 * and Practical Approach", ACM TOG 42(6), 2023) of all shells at once, with
 * graded points inside, then `optimize_volume`, three sweeps for each of
 * `mOptimizeSteps`.
 * Where the surface cannot be kept without points on its edges, which is
 * rare, these are moved inside; any that has to stay splits the triangles
 * around it, which the result says (`mBoundarySubdivided`) and
 * `mStrictBoundary` refuses. `Auto` does not choose it.
 *
 * The result holds the points, then a `tetra` block (positively oriented,
 * region by region) and a `triangle` block: with Netgen the input's points
 * first (unchanged, at their indices) and the surface's triangles as given;
 * with the octree backend new points and the tetrahedra's boundary facets,
 * outward. The cell data `tetrahedralize:region` gives the region of each
 * tetrahedron (-1 on the triangles) and, when the surface carries
 * `mFaceArray` (`cad:face`), that array is on the triangles (-1 on the
 * tetrahedra; a boundary facet of the octree backend takes the value of the
 * surface triangle nearest its centroid); Cell regions `region:<k>` and, per
 * value of `mFaceArray`, Side regions `face:<v>` on the tetrahedra facets
 * the triangles are.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

inline constexpr const char* kTetrahedralizeRegion = "tetrahedralize:region";

enum class TetrahedralizeBackend : std::int32_t {
    Auto = 0,    ///< Netgen when built in, else the octree backend
    Netgen = 1,  ///< Netgen's nglib (MESHIOPLUSPLUS_WITH_NETGEN): the surface kept
    Octree = 2,  ///< native isosurface stuffing (always built): the surface fitted
    /// The tetrahedral mesher registered under `TetrahedralizeOptions::mProvider`
    /// (`tet_mesher_names()`: the installed `tetgen` and `gmsh`, a plugin's), the
    /// surface kept (roadmap 7.7.2).
    Named = 3,
    /// Built-in constrained Delaunay tetrahedra (unreleased): the surface kept.
    Native = 4,
};

struct TetrahedralizeOptions {
    TetrahedralizeBackend mBackend = TetrahedralizeBackend::Auto;
    /// The largest edge asked of the tetrahedra (0: none; the surface's
    /// triangles then size the inside).
    double mMaxSize = 0.0;
    /// The largest volume asked of a tetrahedron (0: none): a regular
    /// tetrahedron's edge for it, `(6 sqrt 2 V)^(1/3)`, joins `mMaxSize`.
    double mMaxVolume = 0.0;
    /// How fast the size grows away from the surface, in [0, 1] (Netgen).
    double mGrading = 0.3;
    /// Passes of the backend's volume optimisation (0 to 100).
    std::int32_t mOptimizeSteps = 3;
    /// After the backend, run `optimize_volume` (the worst-element objective,
    /// the boundary pinned) on each region's tetrahedra: the points and the
    /// boundary stay exactly as the backend left them, so a mesher that keeps
    /// the skin still does, and the regions still conform (ABI 47, in the
    /// padding after `mOptimizeSteps`).
    bool mPostOptimize = false;
    /// Refuse a result of more tetrahedra (by `std::length_error`).
    std::int64_t mMaxCells = 50000000;
    /// The cell data naming each triangle's CAD face, carried to the
    /// triangles and made Side regions when present.
    std::string mFaceArray = "cad:face";
    /// `TetrahedralizeBackend::Named` only: the mesher's name.
    std::string mProvider;
    /// `Native` only: refuse (by `std::runtime_error`) a surface whose
    /// triangles would have to be split, instead of reporting it (ABI 51).
    bool mStrictBoundary = false;
    /// Mend a surface that crosses itself first
    /// (`resolve_self_intersections`), instead of refusing it; the result then
    /// keeps the surface that comes out, and says so in `mSurfaceChanged` (ABI
    /// 52). A surface that does not cross itself is not touched.
    bool mResolveIntersections = false;
    /// `Native` only: last, put points on the surface's edges where that clears
    /// tetrahedra that are still flat. It splits the surface's triangles, which
    /// `mBoundarySubdivided` and `mNumBoundaryPointsAdded` then say; its shape and
    /// its faces stay. Not with `mStrictBoundary` (ABI 52).
    bool mSplitSurface = false;
};

struct TetrahedralizeResult {
    Mesh mMesh;
    std::int64_t mNumTetrahedra = 0;
    std::int64_t mNumPoints = 0;     ///< every point of the result
    std::int64_t mNumNewPoints = 0;  ///< of those, inside the surface
    std::int64_t mNumRegions = 0;    ///< enclosed regions, one per shell
    std::int64_t mNumBoundaryTriangles = 0;
    /// Every surface triangle and its points kept exactly (checked).
    bool mBoundaryPreserved = false;
    /// The two-sided distance between the result's boundary and the surface:
    /// zero when the boundary is preserved (Netgen), measured by the octree
    /// backend.
    double mHausdorffToSurface = 0.0;
    double mMinDihedralDeg = 0.0;
    double mMaxDihedralDeg = 0.0;
    double mVolume = 0.0;  ///< the tetrahedra's total
    std::string mBackend;  ///< the backend that ran
    std::vector<std::string> mWarnings;
    /// `Native` only: some of the surface's triangles are split by points on
    /// their edges. The boundary is still the surface, and the regions
    /// conform, but `mBoundaryPreserved` is false (ABI 51).
    bool mBoundarySubdivided = false;
    /// The number of points added on the surface's edges (ABI 51).
    std::int64_t mNumBoundaryPointsAdded = 0;
    // The rest is ABI 52.
    /// `mResolveIntersections` changed the surface: `mBoundaryPreserved` and
    /// `mHausdorffToSurface` then speak of the surface it made.
    bool mSurfaceChanged = false;
    /// Pairs of triangles that crossed before it.
    std::int64_t mNumIntersectionsResolved = 0;
    /// The largest distance between the surface given and the one meshed.
    double mSurfaceDeviation = 0.0;
    /// Tetrahedra with a dihedral angle under 1 degree, and those of them that
    /// the surface provably forces: its own triangles, or the interface's, meet
    /// at one of their edges at less than that, or leave no room above one of
    /// them for a tetrahedron that is not flat.
    std::int64_t mNumFlatTetrahedra = 0;
    std::int64_t mNumForcedFlatTetrahedra = 0;
};

/// Whether the Netgen backend is built in (the octree backend always is).
MESHIOPLUSPLUS_API bool tetrahedralize_has_netgen();

/// The backend names `tetrahedralize` accepts besides `auto`: `octree`, then
/// every registered tetrahedral mesher (`netgen` when built in, the installed
/// `tetgen` and `gmsh`, a plugin's), sorted.
MESHIOPLUSPLUS_API std::vector<std::string> tetrahedralize_backends();

/**
 * @brief Fill the closed triangle surface `rSurface` with tetrahedra (see
 * the file comment).
 * @throws std::invalid_argument for an option out of range, a surface with
 * no triangle, a quad, polygon, higher-order or volume block (lines and
 * vertices are skipped), or a surface that is open, non-manifold,
 * misoriented or has degenerate triangles; `Unsupported` for Netgen when it
 * is not built in;
 * `std::length_error` past `mMaxCells`; `std::runtime_error` when the
 * backend fails (a self-intersecting surface, for one).
 */
MESHIOPLUSPLUS_API TetrahedralizeResult tetrahedralize(const Mesh& rSurface,
                                                       const TetrahedralizeOptions& rOptions = {});

}  // namespace meshioplusplus
