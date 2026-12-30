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
//  Attribution:     Implemented from the PUBLISHED DESCRIPTION of Labelle &
//                   Shewchuk, "Isosurface Stuffing: Fast Tetrahedral Meshes
//                   with Good Dihedral Angles" (SIGGRAPH 2007) only. Neither
//                   the paper's reference implementation (Stellar,
//                   non-commercial) nor TetGen (AGPL-3.0, also by Shewchuk)
//                   is read or vendored here. See doc/remesh_volume.md.
//
#pragma once

/**
 * @file remesh_volume.hpp
 * @brief Retetrahedralize a volume (or a closed surface) at a caller-chosen
 * resolution by isosurface stuffing: a body-centered cubic (BCC) lattice,
 * warped onto the surface, then cut.
 *
 * The volumetric sibling of `remesh` -- the same relationship `decimate_volume`
 * has to `decimate`, and the roadmap's own framing of this bullet. Nothing
 * else in this repo can *raise* the quality of a tetrahedral mesh at a chosen
 * target resolution: `refine` subdivides the input's own (possibly bad) cells,
 * `decimate_volume` can only remove elements, `smooth` (see
 * `SmoothMethod::Odt`) only moves points. `remesh_volume` instead discards the
 * input's own tetrahedra entirely and generates a fresh lattice-based mesh,
 * so output element quality is a property of the lattice construction, not of
 * the input.
 *
 * ### Why a lattice rather than Delaunay/CVD/ODT remeshing
 *
 * The roadmap bullet this closes names "optimal Delaunay triangulation / CVD
 * in 3D" -- the literal 3D counterpart of `remesh.hpp`'s own surface
 * clustering. That method needs robust orientation/in-sphere predicates,
 * which is exactly where this project's dependency-free posture stops paying
 * (the same trade `doc/roadmap.md`'s Delaunay-meshing bullet already
 * records): the permissive candidates are large new dependencies (Geogram),
 * and the smaller ones (TetGen, CGAL's `Mesh_3`) are AGPL/GPL, a poor fit for
 * an MIT project even as an optional dependency. Isosurface stuffing needs no
 * predicate at all -- only a signed-distance field, which this repo already
 * has (`sample_distance`/`distance_to_surface`, `operations/sdf.hpp`) -- and
 * gives every uncut lattice tet a dihedral angle from a small FIXED set
 * (below) rather than an unbounded, mesh-dependent one, so it closes the
 * bullet's *capability* (retetrahedralize at a chosen resolution with good
 * element quality) even though it is not the named method.
 * `SmoothMethod::Odt` (`operations/smooth.hpp`) closes the "ODT" half of the
 * bullet's name honestly and separately: ODT *smoothing* on an existing tet
 * mesh's fixed connectivity, not ODT *remeshing*.
 *
 * ### The algorithm
 *
 * 1. **Lattice.** A body-centered cubic (BCC) lattice -- two interleaved
 *    simple cubic lattices, the second offset by half a cell on every axis --
 *    over the (padded) bounding box, sized by `SdfOptions`' own
 *    `mResolution`/`mCellSize`/`mBounds`/`mPadding`/`mPaddingRelative`
 *    vocabulary. A per-axis resolution that would give non-cubic cells is
 *    refused by name.
 * 2. **Sign.** Every lattice vertex is inside (-1), outside (+1) or on the
 *    surface (0), by its signed distance.
 * 3. **Warp, then cut**, by the method:
 *
 *  - `RemeshVolumeMethod::Stuffing` (the default) is Labelle and Shewchuk's:
 *    the lattice's tetrahedra are the BCC ones (60 and 90 degrees); a cut
 *    point nearer a vertex than a fixed fraction of its edge (0.24799 on a
 *    long edge, 0.40173 on a short one) draws the vertex onto the surface,
 *    where its sign becomes 0 and its edges are no longer cut; and each
 *    tetrahedron is filled by the stencil of its counts of negative, zero and
 *    positive vertices. A tetrahedron with all four vertices on the surface
 *    lies along it and keeps no lattice shape: one whose angles miss the bound
 *    is left outside. Every dihedral angle then lies in [10.7, 164.8]
 *    degrees, and the boundary is a closed surface. The stencils are
 *    `octree_mesh`'s (`detail/isosurface_stuffing.hpp`).
 *  - `RemeshVolumeMethod::Cut` is this operation's construction
 *    up to v22.0.0, with its output: a 12-tetrahedra-per-cell
 *    lattice (45, 60, 90 and 120 degrees), vertices within `mWarpFraction` of
 *    a cell of the surface moved onto it while keeping their inside or outside
 *    label, and a marching-tetrahedra cut in which a cut edge reuses a moved
 *    end's position. That reuse leaves some boundary edges non-manifold when
 *    `mWarpFraction > 0` (`RemeshVolumeResult::mNumNonManifoldEdges`).
 *
 * The bound of `Stuffing` holds while no warp is refused (`mNumWarpRefused`: a part thinner
 * than the cells) and the surface stays off the lattice's own box; what misses
 * it is named in `RemeshVolumeResult::mWarnings`.
 *
 * Determinism follows the repo's standard phase split: distances and cut
 * points are computed in parallel into disjoint slots, and cut points are
 * keyed by their edge, so two tetrahedra sharing a face agree bit for bit on
 * it and the output does not depend on the thread count.
 *
 * ### What does NOT survive
 *
 * Identical to `remesh`: the output has entirely new points and new
 * connectivity, so there is no point or cell map, and `point_data`/
 * `cell_data`/regions are dropped (`warn_regions_dropped`, never silent);
 * `field_data` carries through. Compose with `interpolate`/
 * `conservative_interpolate` to transfer a field onto the result.
 *
 * ### Scope
 *
 * Accepts a volume mesh (its boundary is extracted internally via
 * `extract_surface`, which is closed by construction) OR a closed surface
 * directly (triangle/quad/rectangular-polygon, exactly `build_triangle_soup`'s
 * own scope) -- unlike plain `remesh`, which only ever works on a surface and
 * throws on a volume input. The BOUNDARY of the result is therefore only ever
 * as good as the lattice resolution and the warp step can make it; a caller
 * wanting a genuinely high-quality boundary composes with `extract_surface`
 * + `remesh` on the result rather than expecting this operation to build one
 * in.
 *
 * Standard C++ and the uniform mesh API only, so it compiles under every mesh
 * backend. This is an operation, not a file format -- it is deliberately not
 * in the format registry.
 */

// System includes
#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/sdf.hpp"

namespace meshioplusplus {

/// How `remesh_volume` fits the lattice to the surface.
enum class RemeshVolumeMethod {
    /// The warp and cut of v22.0.0 and before, unchanged (the default before
    /// v24.0.0).
    Cut = 0,
    /// Isosurface stuffing (Labelle and Shewchuk 2007): dihedral angles in
    /// [10.7, 164.8] degrees and a manifold boundary (the default).
    Stuffing = 1,
};

/// Parse a `RemeshVolumeMethod` name (`cut`, `stuffing`).
MESHIOPLUSPLUS_API RemeshVolumeMethod remesh_volume_method_from_name(const std::string& rName);

/// Options for `remesh_volume`. Mirrors `SdfOptions`' lattice-sizing
/// vocabulary field-for-field (this operation, like `compute_sdf`, is a
/// lattice generator) but never embeds `SdfOptions` itself: `SdfOptions`
/// carries octree-specific fields (`mRootResolution`, `mMaxDepth`,
/// `mBandCells`, `mRecordLevels`) this operation has no use for -- there is
/// no adaptive refinement here, only one fixed-resolution BCC lattice.
struct RemeshVolumeOptions {
    /// Cell counts per axis of the ROOT (pre-cut) BCC lattice; unset derives
    /// them from `mCellSize`. Exactly one of `mResolution`/`mCellSize` must be
    /// set, `SdfOptions`' own rule.
    std::optional<std::array<std::int64_t, 3>> mResolution;
    /// Cubic cell size of the root lattice; unset derives it from `mResolution`.
    std::optional<double> mCellSize;
    /// Explicit bounds `{lo[3], hi[3]}`; unset uses the surface's bounding box.
    std::optional<std::array<double, 6>> mBounds;
    /// Padding added to every side, in world units.
    double mPadding = 0.0;
    /// Padding added to every side, as a fraction of the bounding-box
    /// diagonal. A lattice that stops exactly at the surface leaves nowhere
    /// for a fully-outside cell to exist, hence the non-zero default -- the
    /// same reasoning `SdfOptions::mPaddingRelative` states.
    double mPaddingRelative = 0.1;
    /// Refuse to generate a root lattice with more cells than this, naming
    /// the option -- checked BEFORE any lattice is built, `SdfOptions::mMaxCells`'s
    /// own contract.
    std::int64_t mMaxCells = 20000000;
    /// Refuse an output with more tets than this, naming the option --
    /// checked AFTER cutting, since the true output count (unlike the root
    /// lattice's) depends on how much of the lattice the surface excludes and
    /// cannot be bounded in advance without doing the work.
    std::int64_t mMaxTets = 20000000;

    /// `RemeshVolumeMethod::Cut` only (another value than the default is refused
    /// under `Stuffing`, whose thresholds are fixed): the fraction of a cell
    /// within which a lattice vertex is warped onto the surface. `0` disables
    /// warping entirely
    /// (a plain, unwarped marching-tetrahedra cut of the BCC lattice --
    /// watertight and correctly oriented, but with arbitrarily bad boundary
    /// dihedral angles); see `doc/remesh_volume.md` for the measured
    /// sweep this default was chosen from.
    double mWarpFraction = 0.35;

    /// Sign, region restriction and watertight-check policy for every surface
    /// query this operation makes. Embedded by value on purpose, and the
    /// reason this whole header ships complete: growing
    /// `SurfaceDistanceOptions` later would move everything after it here
    /// (`SdfOptions::mDistance`'s own documented ABI caveat).
    SurfaceDistanceOptions mDistance;
};

/// The result of `remesh_volume`: the generated tet mesh and what was found.
struct RemeshVolumeResult {
    Mesh mMesh;                           ///< The output mesh, a single `tetra` block.
    SurfaceQuality mQuality;              ///< The surface verdict (see `surface_watertight_check`).
    std::int64_t mNumTets = 0;            ///< Tets emitted.
    std::int64_t mNumVerticesWarped = 0;  ///< Lattice vertices moved onto the surface.
    /// Tetrahedra left out: cut pieces with no volume (`Cut`), or tetrahedra
    /// whose four vertices all moved onto the surface and whose angles miss the
    /// bound (`Stuffing`).
    std::int64_t mNumTetsRejected = 0;
    /// Non-manifold edges of the OUTPUT tet mesh's own boundary, measured on
    /// `mMesh` itself (`mQuality` reports on the input). 0 under `Stuffing`
    /// unless parts of the surface come closer than the cells (then a warning
    /// says so); some under `Cut` with a nonzero `mWarpFraction`
    /// (doc/remesh_volume.md).
    std::int64_t mNumNonManifoldEdges = 0;
    /// Warps refused because they would invert a tetrahedron (`Stuffing`).
    std::int64_t mNumWarpRefused = 0;
    double mMinDihedral = 0.0;  ///< Least dihedral angle, degrees (0 when empty).
    double mMaxDihedral = 0.0;  ///< Greatest dihedral angle, degrees (0 when empty).
    /// Everything that did not meet the method's promise, in order.
    std::vector<std::string> mWarnings;
};

/**
 * @note A shell that lies inside the solid and faces outwards bounds nothing: it
 * is left out, with a warning. One that faces inwards is a cavity.
 *
 * @brief Retetrahedralize @p rMesh at a caller-chosen resolution by isosurface
 *        stuffing.
 * @param rMesh a volume mesh (its boundary is extracted via `extract_surface`)
 *        or a closed surface (`build_triangle_soup`'s own scope: triangle,
 *        quad, rectangular polygon).
 * @param rOptions the lattice to generate, the warp fraction, and the surface
 *        query policy.
 * @return the output tet mesh plus the surface verdict and counters.
 * @throws std::invalid_argument when neither or both of `mResolution` and
 *         `mCellSize` are set, on a non-positive resolution/cell size, on a
 *         negative `mWarpFraction` or, under `Stuffing`, one that is not the
 *         default, when the root lattice would exceed
 *         `mMaxCells`, when the cut output would exceed `mMaxTets`, and on
 *         any input `build_triangle_soup`/`extract_surface` itself refuses
 *         (a higher-order or ragged surface block, an empty surface).
 */
MESHIOPLUSPLUS_API RemeshVolumeResult remesh_volume(const Mesh& rMesh,
                                                    const RemeshVolumeOptions& rOptions = {});

/// The same, by @p Method; the overload above is `RemeshVolumeMethod::Stuffing`.
MESHIOPLUSPLUS_API RemeshVolumeResult remesh_volume(const Mesh& rMesh,
                                                    const RemeshVolumeOptions& rOptions,
                                                    RemeshVolumeMethod Method);

}  // namespace meshioplusplus
