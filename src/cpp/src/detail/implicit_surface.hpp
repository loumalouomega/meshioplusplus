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
#pragma once

/**
 * @file detail/implicit_surface.hpp
 * @brief The engine of `wrap`: a graded tetrahedral lattice round a surface, an
 * inside test on its points, and the closed manifold surface between.
 *
 * A **core-private** header (the `crease_edges.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI.
 *
 * ### Inside
 *
 * A point is inside where the absolute winding number passes the isovalue, within
 * `mOffset` of the surface, or, with `mClose` > 0, where the morphological closing
 * fills a gap: the body is grown by `r = mClose / 2`, its surface is contoured the
 * same way, and points of the grown body deeper than `r` below that contour are
 * inside too. Growing and shrinking by the same distance gives a body back except
 * where a ball of radius `r` does not fit outside it: in gaps narrower than `mClose`,
 * and in inner corners, which it would round. So only what was filled near a place
 * where the input faces itself across at most `mClose` stays filled.
 *
 * ### Sharp edges
 *
 * One vertex per crossed lattice edge cuts edges and corners off. With `mSharp` a
 * tetrahedron whose crossings lie on faces of the input that differ by more than
 * `mFeatureAngle` gets one more point, where the planes of those faces meet: the
 * minimiser of the summed squared distances to them (Ju, Losasso, Schaefer and
 * Warren, "Dual Contouring of Hermite Data", SIGGRAPH 2002), small eigenvalues cut
 * off so that it slides neither along an edge nor away. Its patch becomes a fan
 * round that point, and edges that join two faces across the crease are flipped so
 * that they run along it (Kobbelt, Botsch, Schwanecke and Seidel, "Feature Sensitive
 * Surface Extraction from Volume Data", SIGGRAPH 2001). A point that would fold its
 * fan is not made and a flip that would fold the surface or give an edge a third
 * face is not done, so the surface stays closed and manifold.
 *
 * Every number is a function of the input alone, whatever the backend or thread
 * count.
 */

// System includes
#include <array>
#include <cstdint>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/mesh.hpp"

// Project includes (private, not installed)
#include "octree_size_field.hpp"
#include "tri_bvh.hpp"

namespace meshioplusplus::detail {

/// A surface prepared for `implicit_surface`. Its parts point into each other, so it
/// is neither copied nor moved.
class ImplicitInput {
public:
    /// @throws std::invalid_argument, prefixed @p pPrefix, when @p rMesh has no
    ///         surface cell or no extent.
    ImplicitInput(const Mesh& rMesh, const char* pPrefix);
    ImplicitInput(const ImplicitInput&) = delete;
    ImplicitInput& operator=(const ImplicitInput&) = delete;

    const OctreeSkin& Skin() const { return mSkin; }
    const DistanceQuery& Query() const { return mQuery; }
    const TriBvh& Tree() const { return mTree; }
    /// The diagonal of the bounding box of the triangles.
    double Diagonal() const { return mDiagonal; }
    /// The absolute winding number at each point.
    std::vector<double> Windings(const std::vector<Vec3>& rPoints) const;

private:
    OctreeSkin mSkin;
    TriBvh mTree;
    DistanceQuery mQuery;
    double mDiagonal = 0.0;
};

/// Lengths in the units of the mesh.
struct ImplicitOptions {
    double mCellSize = 0.0;
    double mOffset = 0.0;
    double mClose = 0.0;  ///< the widest gap to close
    double mIsovalue = 0.5;
    bool mProject = true;  ///< move the points onto the input (not with an offset)
    bool mSharp = false;
    double mFeatureAngle = 30.0;  ///< degrees
    std::int64_t mMaxCells = 20000000;
    /// Per soup triangle, whether the lattice is fine there; null for everywhere.
    const std::vector<std::uint8_t>* pFine = nullptr;
};

struct ImplicitSurface {
    std::vector<Vec3> mPoints;
    std::vector<std::array<std::int64_t, 3>> mTris;  ///< wound outward
    std::int64_t mNumProjected = 0;
    std::int64_t mNumProjectionRefused = 0;
    std::int64_t mNumFeaturePoints = 0;
    std::int64_t mNumLatticeCells = 0;
};

/**
 * @brief Contour the body round @p rInput.
 * @throws std::invalid_argument, prefixed @p pPrefix, when the lattice would exceed
 *         `mMaxCells` or 2^20 cells on an axis.
 */
ImplicitSurface implicit_surface(const ImplicitInput& rInput, const ImplicitOptions& rOptions,
                                 const char* pPrefix);

/// The cells a lattice is fine for beyond the input, for the limit callers put on it.
double implicit_surface_rings(const ImplicitOptions& rOptions);

}  // namespace meshioplusplus::detail
