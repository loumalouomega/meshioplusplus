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
// octree_mesh: option checks, the shared preparation (skin, winding-number
// tree, distance query, size field, balanced octree) and the dispatch to the
// outputs. See operations/octree_mesh.hpp for the contract. Anonymous-namespace
// helpers are prefixed `octm_` (the amalgamation concatenates every
// translation unit into one).

// System includes
#include <algorithm>
#include <atomic>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "octree_mesh_internal.hpp"
#include "meshioplusplus/detail/tri_box.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/progress.hpp"
#include "meshioplusplus/parallel.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/isosurface_stuffing.hpp"
#include "../detail/union_find.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void octm_fail(const std::string& rWhat) {
    throw std::invalid_argument(std::string(detail::kOctreeMeshPrefix) + rWhat);
}

void octm_check_options(const OctreeMeshOptions& rO) {
    auto finite_nonneg = [](double v) { return std::isfinite(v) && v >= 0.0; };
    if (!finite_nonneg(rO.mMinSize))
        octm_fail("min_size must be finite and not negative");
    if (!finite_nonneg(rO.mMaxSize))
        octm_fail("max_size must be finite and not negative");
    if (rO.mMinSize > 0.0 && rO.mMaxSize > 0.0 && rO.mMinSize > rO.mMaxSize)
        octm_fail("min_size must not exceed max_size");
    if (rO.mMaxLevel < -1 || rO.mMaxLevel > 19)
        octm_fail("max_level must be -1 (automatic) or in [0, 19]");
    if (!finite_nonneg(rO.mPadding) || !finite_nonneg(rO.mPaddingRelative))
        octm_fail("padding and padding_relative must be finite and not negative");
    if (!(rO.mCurvatureAngle >= 0.0 && rO.mCurvatureAngle < 180.0))
        octm_fail("curvature_angle must be in [0, 180) degrees");
    if (!(rO.mFeatureAngle >= 0.0 && rO.mFeatureAngle <= 180.0))
        octm_fail("feature_angle must be in [0, 180] degrees");
    if (!(rO.mCornerAngle >= 0.0 && rO.mCornerAngle <= 180.0))
        octm_fail("corner_angle must be in [0, 180] degrees");
    if (!finite_nonneg(rO.mFeatureSize))
        octm_fail("feature_size must be finite and not negative");
    if (!finite_nonneg(rO.mGapCells))
        octm_fail("gap_cells must be finite and not negative");
    if (rO.mGradingLayers < 0 || rO.mGradingLayers > 8)
        octm_fail("grading_layers must be in [0, 8]");
    if (!finite_nonneg(rO.mSurfaceSize))
        octm_fail("surface_size must be finite and not negative");
    if (!(rO.mWindingThreshold > 0.0 && rO.mWindingThreshold < 1.0))
        octm_fail("winding_threshold must be in (0, 1)");
    if (!finite_nonneg(rO.mWindingBeta))
        octm_fail("winding_beta must be finite and not negative");
    if (!(rO.mAlphaLong > 0.0 && rO.mAlphaLong < 0.5) ||
        !(rO.mAlphaShort > 0.0 && rO.mAlphaShort < 0.5))
        octm_fail("alpha_long and alpha_short must be in (0, 0.5)");
    if (rO.mFitIterations < 0)
        octm_fail("fit_iterations must not be negative");
    if (rO.mUntangleIterations < 0)
        octm_fail("untangle_iterations must not be negative");
    if (rO.mHexRetries < 0)
        octm_fail("hex_retries must not be negative");
    if (rO.mMaxCells < 1 || rO.mMaxTets < 1)
        octm_fail("max_cells and max_tets must be positive");
    if (!finite_nonneg(rO.mZeroVolumeFactor) || !finite_nonneg(rO.mCapFlatness) ||
        !finite_nonneg(rO.mCrossingGap))
        octm_fail(
            "zero_volume_factor, cap_flatness and crossing_gap must be finite and not "
            "negative");
    if (!(rO.mCrossingMargin >= 0.0 && rO.mCrossingMargin < 0.5))
        octm_fail("crossing_margin must be in [0, 0.5)");
    if (rO.mBounds) {
        const auto& b = *rO.mBounds;
        for (std::size_t k = 0; k < 3; ++k)
            if (!(std::isfinite(b[k]) && std::isfinite(b[k + 3]) && b[k] < b[k + 3]))
                octm_fail("bounds must be finite with lo < hi on every axis");
    }
}

// Without cleaving, take out of the skin the shells the solid holds on both
// sides (a shell inside another one that faces the same way, and what such a
// shell holds): they bound nothing, but their features and their triangles would
// pull the boundary to them. A shell with one triangle that has the outside on a
// side stays whole, so a cavity does, and so does one of two equal shells.
void octm_drop_buried_shells(const OctreeMeshOptions& rO, detail::OctreeMeshSetup& rS,
                             OctreeMeshResult& rResult) {
    using namespace detail;
    if (rO.mOutput == OctreeMeshOutput::Castellated ||
        rO.mConformity == OctreeMeshConformity::Cleaving)
        return;
    OctreeSkin& skin = rS.mSkin;
    const std::size_t nt = skin.mTris.size(), np = skin.mPoints.size();
    UnionFind<std::int64_t> shells(np);
    for (const auto& t : skin.mTris) {
        shells.Unite(t[0], t[1]);
        shells.Unite(t[0], t[2]);
    }
    std::vector<std::size_t> shell(nt);
    parallel_for_bw(nt, [&](std::size_t t) {
        std::int64_t at = skin.mTris[t][0];
        while (shells.Parent(static_cast<std::size_t>(at)) != at)
            at = shells.Parent(static_cast<std::size_t>(at));
        shell[t] = static_cast<std::size_t>(at);
    });
    if (std::all_of(shell.begin(), shell.end(), [&](std::size_t s) { return s == shell[0]; }))
        return;
    // One triangle of each shell first: most have the outside beside it.
    std::vector<std::uint8_t> buried(np, 1), seen(np, 0);
    const auto probe = [&](const std::vector<std::size_t>& rOf) {
        std::vector<Vec3> beside(2 * rOf.size());
        for (std::size_t k = 0; k < rOf.size(); ++k) {
            beside[2 * k] = octree_mesh_beside(rS, rOf[k], 1.0);
            beside[2 * k + 1] = octree_mesh_beside(rS, rOf[k], -1.0);
        }
        const std::vector<double> w = fast_windings(rS.mBvh, beside, rO.mWindingBeta);
        for (std::size_t k = 0; k < w.size(); ++k)
            if (!(rS.mWindingSign * w[k] > rO.mWindingThreshold))
                buried[shell[rOf[k / 2]]] = 0;
    };
    std::vector<std::size_t> of;
    for (std::size_t t = 0; t < nt; ++t)
        if (seen[shell[t]] == 0) {
            seen[shell[t]] = 1;
            of.push_back(t);
        }
    probe(of);
    of.clear();
    for (std::size_t t = 0; t < nt; ++t)
        if (buried[shell[t]])
            of.push_back(t);
    if (of.empty())
        return;
    probe(of);
    // The skin without them, points included.
    std::vector<std::int64_t> id(np, -1);
    std::size_t to = 0;
    for (std::size_t t = 0; t < nt; ++t) {
        if (buried[shell[t]])
            continue;
        for (std::size_t k = 0; k < 3; ++k) {
            skin.mSoup.mCorners[3 * to + k] = skin.mSoup.mCorners[3 * t + k];
            id[static_cast<std::size_t>(skin.mTris[t][k])] = 0;
        }
        skin.mSoup.mSourceCell[to] = skin.mSoup.mSourceCell[t];
        skin.mSoup.mVertices[to] = skin.mSoup.mVertices[t];
        skin.mTris[to++] = skin.mTris[t];
    }
    if (to == nt)
        return;
    std::size_t left = 0;
    for (std::size_t p = 0; p < np; ++p) {
        if (id[p] < 0)
            continue;
        id[p] = static_cast<std::int64_t>(left);
        skin.mPoints[left] = skin.mPoints[p];
        skin.mSourcePoint[left] = skin.mSourcePoint[p];
        skin.mNormal[left++] = skin.mNormal[p];
    }
    skin.mPoints.resize(left);
    skin.mSourcePoint.resize(left);
    skin.mNormal.resize(left);
    skin.mSoup.mCorners.resize(3 * to);
    skin.mSoup.mSourceCell.resize(to);
    skin.mSoup.mVertices.resize(to);
    skin.mTris.resize(to);
    for (auto& t : skin.mTris)
        for (std::int64_t& v : t)
            v = id[static_cast<std::size_t>(v)];
    rS.mBvh = build_tri_bvh(skin.mSoup);
    SurfaceDistanceOptions dopt;
    dopt.mWatertightCheck = SdfWatertightCheck::Off;
    rS.mQuery = build_distance_query(skin.mSoup, dopt);
    octree_mesh_warn(rResult, std::string(kOctreeMeshPrefix) + std::to_string(nt - to) +
                                  " triangles of the skin lie inside the solid and bound "
                                  "nothing: they are left out (conformity=\"cleaving\" makes "
                                  "them an interface)");
}

// Prepare everything the outputs share, in place (the trees point into the skin).
void octm_prepare(const Mesh& rMesh, const OctreeMeshOptions& rO, detail::OctreeMeshSetup& rS,
                  OctreeMeshResult& rResult, detail::OctreeMeshClock& rClock) {
    using namespace detail;
    rS.mSkin = octree_skin(rMesh, rO.mSurfaceRegion, kOctreeMeshPrefix);
    const OctreeSkin& skin = rS.mSkin;
    rS.mDiagonal = vec3_norm(vec3_sub(skin.mHi, skin.mLo));
    if (!(rS.mDiagonal > 0.0))
        octm_fail("the skin has no extent");
    rS.mOnSkin = 1e-12 * rS.mDiagonal;
    rS.mBvh = build_tri_bvh(skin.mSoup);
    SurfaceDistanceOptions dopt;
    dopt.mWatertightCheck = SdfWatertightCheck::Off;
    rS.mQuery = build_distance_query(skin.mSoup, dopt);
    // A skin wound inside out has negative volume: its winding numbers are -1
    // inside, so they are negated.
    const double volume = detail::GeometryUtils::ClosedSurfaceVolume(
        skin.mSoup.NumTriangles(),
        [&](std::size_t T) {
            const Vec3* c = &skin.mSoup.mCorners[3 * T];
            return std::array<Vec3, 3>{c[0], c[1], c[2]};
        },
        Vec3{0.0, 0.0, 0.0}, true);
    if (volume < 0.0) {
        rS.mWindingSign = -1.0;
        octree_mesh_warn(rResult, std::string(kOctreeMeshPrefix) +
                                      "the skin is wound inside out (negative volume); its "
                                      "winding numbers are negated");
    }
    octm_drop_buried_shells(rO, rS, rResult);
    rClock.Lap(rResult, "skin");

    // Sizes.
    const double hmax = rO.mMaxSize > 0.0 ? rO.mMaxSize : rS.mDiagonal / 8.0;
    const double hmin = rO.mMinSize > 0.0 ? rO.mMinSize : hmax / 32.0;
    if (hmin > hmax)
        octm_fail(
            "min_size must not exceed max_size (max_size defaults to an eighth of the "
            "skin's diagonal)");
    rS.mFeatures = octree_skin_features(
        skin, rO.mPreserveFeatures || rO.mFeatureSize > 0.0 ? rO.mFeatureAngle : 0.0);
    SizeFieldSpec spec;
    spec.mMinSize = hmin;
    spec.mMaxSize = hmax;
    spec.mCurvatureAngleDeg = rO.mCurvatureAngle;
    spec.mFeatureSize =
        rO.mFeatureAngle > 0.0 ? (rO.mFeatureSize > 0.0 ? rO.mFeatureSize : hmin) : 0.0;
    spec.mGapCells = rO.mGapCells;
    spec.mGapOutside = rO.mGapOutside;
    std::vector<double> user;
    if (!rO.mSizeArray.empty()) {
        const Mesh& surface = skin.Surface(rMesh);
        if (!surface.HasPointData(rO.mSizeArray))
            octm_fail("size_array '" + rO.mSizeArray + "' is not a point_data array");
        const NDArray& a = surface.PointData(rO.mSizeArray);
        if (a.Size() != surface.NumPoints())
            octm_fail("size_array '" + rO.mSizeArray + "' must have one value per point");
        user.resize(a.Size());
        for (std::size_t i = 0; i < a.Size(); ++i)
            user[i] = read_double(a, i);
        spec.pUserSize = user.data();
    }
    rS.mField = octree_size_field(skin, rS.mBvh, rS.mFeatures, spec);
    rClock.Lap(rResult, "size_field");

    // The frame, over the padded box.
    const bool uniform = rO.mSkinGrading == OctreeMeshSkinGrading::Uniform;
    const double hs =
        rO.mSurfaceSize > 0.0 ? std::clamp(rO.mSurfaceSize, hmin, hmax) : rS.mField.mSkinMinSize;
    double pad = rO.mPadding + rO.mPaddingRelative * rS.mDiagonal;
    Vec3 lo = skin.mLo, hi = skin.mHi;
    if (rO.mBounds) {
        for (std::size_t k = 0; k < 3; ++k) {
            lo[k] = (*rO.mBounds)[k];
            hi[k] = (*rO.mBounds)[k + 3];
        }
    } else {
        if (uniform && pad < 3.0 * hs) {
            log::info("{}padding raised to {} (three skin sizes) for uniform skin grading",
                      kOctreeMeshPrefix, 3.0 * hs);
            pad = 3.0 * hs;
        }
        for (std::size_t k = 0; k < 3; ++k) {
            lo[k] -= pad;
            hi[k] += pad;
        }
    }
    rS.mFrame = octree_frame(lo, hi, hmin, hmax, rO.mMaxLevel, kOctreeMeshPrefix);
    if (rS.mFrame.mMinSize > hmin * (1.0 + 1e-12))
        octree_mesh_warn(rResult, std::string(kOctreeMeshPrefix) + "max_level " +
                                      std::to_string(rO.mMaxLevel) + " coarsens min_size to " +
                                      std::to_string(rS.mFrame.mMinSize));
    const std::int32_t surface_level = uniform ? rS.mFrame.LevelFor(hs) : -1;
    if (uniform && rS.mFrame.mRootSize / static_cast<double>(std::int64_t{1} << surface_level) >
                       hs * (1.0 + 1e-9))
        octree_mesh_warn(rResult, std::string(kOctreeMeshPrefix) +
                                      "uniform skin grading: the skin size is coarser than asked");

    // The octree: refined by the size field, the cut leaves dilated, balanced.
    rS.mOctree = octree_adaptive_build(rS.mFrame, rS.mField.mPrims, surface_level, rO.mMaxCells);
    const std::int32_t rings =
        uniform ? std::max<std::int32_t>(2, static_cast<std::int32_t>(rO.mGradingLayers))
                : static_cast<std::int32_t>(rO.mGradingLayers);
    if (rings > 0) {
        std::vector<std::int64_t> origin;
        linear_octree_dilate(rS.mOctree.mTree, rS.mOctree.mCut, rings, rO.mMaxCells, &origin);
        octree_adaptive_refresh(rS.mOctree, rS.mFrame, rS.mField.mPrims, origin,
                                std::move(rS.mOctree.mCand));
    }
    std::vector<std::int64_t> origin;
    linear_octree_balance(rS.mOctree.mTree, detail::octree_mesh_adjacency(rO), rO.mMaxCells,
                          &origin);
    octree_adaptive_refresh(rS.mOctree, rS.mFrame, rS.mField.mPrims, origin,
                            std::move(rS.mOctree.mCand));
    rResult.mOrigin = rS.mFrame.mOrigin;
    rResult.mRootSize = rS.mFrame.mRootSize;
    rResult.mRootCells = rS.mFrame.mRoots;
    rResult.mMaxLevel = rS.mFrame.mMaxLevel;
    rResult.mSurfaceLevel = surface_level;
    rResult.mMinSize = rS.mFrame.mMinSize;
    rResult.mMaxSize = hmax;
    octree_mesh_flood(rS, rO);
    rClock.Lap(rResult, "octree");
}

// Whether every edge of the welded skin is walked as often one way as the
// other: a closed, consistently oriented cycle, whose winding number is an
// integer everywhere off the skin.
bool octm_skin_closed(const detail::OctreeSkin& rSkin) {
    std::vector<std::array<std::int64_t, 3>> edges;
    edges.reserve(3 * rSkin.mTris.size());
    for (const auto& t : rSkin.mTris)
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t a = t[k], b = t[(k + 1) % 3];
            if (a != b)
                edges.push_back({std::min(a, b), std::max(a, b), a < b ? 1 : -1});
        }
    std::sort(edges.begin(), edges.end());
    for (std::size_t i = 0; i < edges.size();) {
        std::int64_t sum = 0;
        std::size_t j = i;
        for (; j < edges.size() && edges[j][0] == edges[i][0] && edges[j][1] == edges[i][1]; ++j)
            sum += edges[j][2];
        if (sum != 0)
            return false;
        i = j;
    }
    return !edges.empty();
}

// Per leaf, 1 when the skin reaches its box grown by a margin. The cut flags'
// closed-box test can miss a triangle that lies exactly in the face between
// two leaves (a cap on a lattice plane), and a flood through that face would
// cross the skin; this test cannot, and it sees every skin triangle, not the
// candidates a leaf inherited.
std::vector<std::uint8_t> octm_blocked(const detail::OctreeMeshSetup& rS,
                                       const detail::LinearOctree& rTree) {
    using namespace detail;
    const OctreeSkin& skin = rS.mSkin;
    const double fine = rS.mFrame.Fine();
    const double margin = 1e-6 * fine;
    const std::size_t nl = rTree.Size();
    if (nl == 0)
        return {};
    // std::atomic<uint8_t> rather than std::atomic_ref: libc++ only has the latter from
    // version 19; the array is value-initialised to 0.
    std::vector<std::atomic<std::uint8_t>> blocked(nl);
    const std::int64_t root_span = std::int64_t{1} << rTree.mMaxLevel;
    const std::uint64_t root_vol = static_cast<std::uint64_t>(root_span) *
                                   static_cast<std::uint64_t>(root_span) *
                                   static_cast<std::uint64_t>(root_span);
    parallel_for(
        skin.mTris.size(),
        [&](std::size_t t) {
            const Vec3& a = skin.mPoints[static_cast<std::size_t>(skin.mTris[t][0])];
            const Vec3& b = skin.mPoints[static_cast<std::size_t>(skin.mTris[t][1])];
            const Vec3& c = skin.mPoints[static_cast<std::size_t>(skin.mTris[t][2])];
            std::array<std::int64_t, 3> lo{}, hi{};
            for (std::size_t k = 0; k < 3; ++k) {
                const double x0 = std::min({a[k], b[k], c[k]}) - 2.0 * margin;
                const double x1 = std::max({a[k], b[k], c[k]}) + 2.0 * margin;
                lo[k] = std::max<std::int64_t>(
                    0, static_cast<std::int64_t>(std::floor((x0 - rS.mFrame.mOrigin[k]) / fine)));
                hi[k] = std::min<std::int64_t>(
                    rTree.Extent(k) - 1,
                    static_cast<std::int64_t>(std::floor((x1 - rS.mFrame.mOrigin[k]) / fine)));
            }
            struct Cube {
                std::int64_t mX, mY, mZ;
                std::int64_t mSpan;
                std::size_t mBegin, mEnd;
            };
            thread_local std::vector<Cube> stack;
            stack.clear();
            const std::int64_t rx0 = lo[0] / root_span;
            const std::int64_t rx1 = hi[0] / root_span;
            const std::int64_t ry0 = lo[1] / root_span;
            const std::int64_t ry1 = hi[1] / root_span;
            const std::int64_t rz0 = lo[2] / root_span;
            const std::int64_t rz1 = hi[2] / root_span;
            for (std::int64_t rz = rz0; rz <= rz1; ++rz)
                for (std::int64_t ry = ry0; ry <= ry1; ++ry)
                    for (std::int64_t rx = rx0; rx <= rx1; ++rx) {
                        const std::int64_t x = rx * root_span;
                        const std::int64_t y = ry * root_span;
                        const std::int64_t z = rz * root_span;
                        const std::uint64_t k0 = linoct_key(x, y, z);
                        const std::uint64_t k1 = k0 + root_vol;
                        const auto b_it =
                            std::lower_bound(rTree.mKey.begin(), rTree.mKey.end(), k0);
                        const auto e_it = std::lower_bound(b_it, rTree.mKey.end(), k1);
                        if (b_it != e_it)
                            stack.push_back({x, y, z, root_span,
                                             static_cast<std::size_t>(b_it - rTree.mKey.begin()),
                                             static_cast<std::size_t>(e_it - rTree.mKey.begin())});
                    }
            while (!stack.empty()) {
                const Cube cube = stack.back();
                stack.pop_back();
                if (cube.mEnd - cube.mBegin == 1) {
                    const std::size_t j = cube.mBegin;
                    if (blocked[j].load(std::memory_order_relaxed) != 0)
                        continue;
                    const auto jl = rTree.Lo(j);
                    const std::int64_t span = rTree.Span(j);
                    Vec3 centre, half;
                    for (std::size_t k = 0; k < 3; ++k) {
                        half[k] = 0.5 * static_cast<double>(span) * fine + margin;
                        centre[k] =
                            rS.mFrame.mOrigin[k] +
                            (static_cast<double>(jl[k]) + 0.5 * static_cast<double>(span)) * fine;
                    }
                    if (tri_box_overlap(centre, half, a, b, c))
                        blocked[j].fetch_or(std::uint8_t{1}, std::memory_order_relaxed);
                    continue;
                }
                const std::int64_t hs = cube.mSpan / 2;
                const std::uint64_t hvol = static_cast<std::uint64_t>(hs) *
                                           static_cast<std::uint64_t>(hs) *
                                           static_cast<std::uint64_t>(hs);
                for (int oct = 0; oct < 8; ++oct) {
                    const std::int64_t cx = cube.mX + ((oct & 1) ? hs : 0);
                    const std::int64_t cy = cube.mY + ((oct & 2) ? hs : 0);
                    const std::int64_t cz = cube.mZ + ((oct & 4) ? hs : 0);
                    if (cx + hs - 1 < lo[0] || cx > hi[0] || cy + hs - 1 < lo[1] || cy > hi[1] ||
                        cz + hs - 1 < lo[2] || cz > hi[2])
                        continue;
                    const std::uint64_t ck0 = linoct_key(cx, cy, cz);
                    const std::uint64_t ck1 = ck0 + hvol;
                    const auto b_it = std::lower_bound(
                        rTree.mKey.begin() + static_cast<std::ptrdiff_t>(cube.mBegin),
                        rTree.mKey.begin() + static_cast<std::ptrdiff_t>(cube.mEnd), ck0);
                    const auto e_it = std::lower_bound(
                        b_it, rTree.mKey.begin() + static_cast<std::ptrdiff_t>(cube.mEnd), ck1);
                    if (b_it != e_it)
                        stack.push_back({cx, cy, cz, hs,
                                         static_cast<std::size_t>(b_it - rTree.mKey.begin()),
                                         static_cast<std::size_t>(e_it - rTree.mKey.begin())});
                }
            }
        },
        16);
    std::vector<std::uint8_t> out(nl);
    for (std::size_t j = 0; j < nl; ++j)
        out[j] = blocked[j].load(std::memory_order_relaxed);
    return out;
}

// The union-find root of leaf `I`, compressing the path.
std::size_t octm_root(std::vector<std::size_t>& rParent, std::size_t I) {
    while (rParent[I] != I) {
        rParent[I] = rParent[rParent[I]];
        I = rParent[I];
    }
    return I;
}

// The output-independent part of the report.
void octm_report_mesh(const OctreeMeshOptions& rO, OctreeMeshResult& rResult) {
    const Mesh& m = rResult.mMesh;
    rResult.mNumPoints = static_cast<std::int64_t>(m.NumPoints());
    rResult.mNumCells = 0;
    rResult.mNumHexahedra = 0;
    rResult.mNumTetrahedra = 0;
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
        const auto block = m.Cells(b);
        const auto n = static_cast<std::int64_t>(block.NumCells());
        rResult.mNumCells += n;
        if (block.Type() == "hexahedron")
            rResult.mNumHexahedra += n;
        else if (block.Type() == "tetra")
            rResult.mNumTetrahedra += n;
    }
    rResult.mQuality = compute_quality(m);
    rResult.mNumInverted = rResult.mQuality.mNumInverted;
    for (const auto& [name, summary] : rResult.mQuality.mMetrics) {
        if (summary.mCount == 0)
            continue;
        if (name == "quality:scaled_jacobian")
            rResult.mMinScaledJacobian = summary.mMin;
        else if (name == "quality:min_dihedral")
            rResult.mMinDihedral = summary.mMin;
        else if (name == "quality:max_dihedral")
            rResult.mMaxDihedral = summary.mMax;
    }
    // The bound is a statement about this mesh: never one its own angles belie.
    if (rResult.mMinDihedral < detail::kStuffLeastDihedral ||
        rResult.mMaxDihedral > detail::kStuffGreatestDihedral)
        rResult.mGuaranteeApplies = false;
    if (rResult.mNumTetrahedra > 0 && rResult.mMinDihedral < 5.0)
        detail::octree_mesh_warn(rResult, std::string(detail::kOctreeMeshPrefix) +
                                              "the smallest dihedral angle is " +
                                              std::to_string(rResult.mMinDihedral) + " degrees");
    if (rResult.mNumBoundaryEdgesOpen > 0 || rResult.mNumNonManifoldBoundaryEdges > 0)
        detail::octree_mesh_warn(rResult,
                                 std::string(detail::kOctreeMeshPrefix) + "the boundary has " +
                                     std::to_string(rResult.mNumBoundaryEdgesOpen) + " open and " +
                                     std::to_string(rResult.mNumNonManifoldBoundaryEdges) +
                                     " non-manifold edges");
    if (rResult.mNumInverted > 0)
        detail::octree_mesh_warn(rResult, std::string(detail::kOctreeMeshPrefix) +
                                              std::to_string(rResult.mNumInverted) +
                                              " cells have a non-positive volume");
    if (rO.mAttachQuality)
        rResult.mMesh = attach_quality(rResult.mMesh);
}

}  // namespace

namespace detail {

void OctreeMeshClock::Lap(OctreeMeshResult& rResult, const char* pStage) {
    const auto now = std::chrono::steady_clock::now();
    rResult.mTimings.emplace_back(pStage, std::chrono::duration<double>(now - mStart).count());
    mStart = now;
}

void octree_mesh_warn(OctreeMeshResult& rResult, const std::string& rMessage) {
    log::warn("{}", rMessage);
    rResult.mWarnings.push_back(rMessage);
}

OctreeAdjacency octree_mesh_adjacency(const OctreeMeshOptions& rOptions) {
    return rOptions.mOutput == OctreeMeshOutput::Hexa &&
                   rOptions.mHexGrading == OctreeMeshHexGrading::Graded &&
                   rOptions.mHexBalance == OctreeMeshHexBalance::Weak
               ? OctreeAdjacency::Face
               : OctreeAdjacency::Full;
}

void octree_mesh_flood(OctreeMeshSetup& rSetup, const OctreeMeshOptions& rOptions) {
    OctreeMeshFlood& flood = rSetup.mFlood;
    flood = OctreeMeshFlood{};
    const char* p_env = std::getenv("MESHIOPLUSPLUS_OCTREE_MESH_FLOOD");
    if (p_env != nullptr && std::string(p_env) == "0")
        return;
    // A threshold near an integer would put a flooded value near the cleaving
    // levels and the near-threshold rechecks, where its exactness would show.
    const double frac = rOptions.mWindingThreshold - std::floor(rOptions.mWindingThreshold);
    if (frac < 0.1 || frac > 0.9 || !octm_skin_closed(rSetup.mSkin))
        return;
    const LinearOctree& tree = rSetup.mOctree.mTree;
    const std::size_t n = tree.Size();
    std::vector<std::uint8_t> cut = octm_blocked(rSetup, tree);
    for (std::size_t i = 0; i < n; ++i)
        cut[i] = cut[i] || rSetup.mOctree.mCut[i];

    // Deep leaves: neither they nor any of their 26 neighbours is cut, and
    // none of those neighbours lies outside the forest.
    const std::vector<std::array<int, 3>> around = linear_octree_directions(OctreeAdjacency::Full);
    std::vector<std::uint8_t> deep(n, 0);
    parallel_for(n, [&](std::size_t i) {
        if (cut[i])
            return;
        thread_local std::vector<std::int64_t> nb;
        const auto lo = tree.Lo(i);
        const std::int64_t s = tree.Span(i);
        for (const auto& d : around) {
            if (!tree.Contains(lo[0] + d[0] * s, lo[1] + d[1] * s, lo[2] + d[2] * s))
                return;
            linear_octree_neighbours_into(tree, i, d[0], d[1], d[2], nb);
            for (std::int64_t j : nb)
                if (cut[static_cast<std::size_t>(j)])
                    return;
        }
        deep[i] = 1;
    });

    // The regions of uncut leaves joined through their faces, each rooted at
    // its lowest leaf; one pass in leaf order, so the roots do not depend on
    // the thread count.
    std::vector<std::size_t> parent(n);
    for (std::size_t i = 0; i < n; ++i)
        parent[i] = i;
    const int up[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    std::vector<std::int64_t> up_nb;
    for (std::size_t i = 0; i < n; ++i) {
        if (cut[i])
            continue;
        for (const auto& d : up) {
            linear_octree_neighbours_into(tree, i, d[0], d[1], d[2], up_nb);
            for (std::int64_t j : up_nb) {
                if (cut[static_cast<std::size_t>(j)])
                    continue;
                const std::size_t a = octm_root(parent, i);
                const std::size_t b = octm_root(parent, static_cast<std::size_t>(j));
                if (a != b)
                    parent[std::max(a, b)] = std::min(a, b);
            }
        }
    }

    // Each region's winding number, from up to three of its deep leaves (the
    // lowest): they must agree on one integer, each within 0.1 of it.
    std::vector<std::size_t> root(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        root[i] = octm_root(parent, i);
    std::vector<std::vector<std::size_t>> probes(n);
    for (std::size_t i = 0; i < n; ++i)
        if (deep[i] && probes[root[i]].size() < 3)
            probes[root[i]].push_back(i);
    std::vector<std::size_t> regions, probe_leaf;
    for (std::size_t r = 0; r < n; ++r)
        if (!probes[r].empty()) {
            regions.push_back(r);
            probe_leaf.insert(probe_leaf.end(), probes[r].begin(), probes[r].end());
        }
    if (regions.empty())
        return;
    const std::vector<Vec3> centres = octree_mesh_leaf_centres(rSetup.mFrame, tree);
    std::vector<Vec3> at(probe_leaf.size());
    for (std::size_t k = 0; k < probe_leaf.size(); ++k)
        at[k] = centres[probe_leaf[k]];
    const double beta =
        rOptions.mWindingBeta > 0.0 ? std::max(8.0, 4.0 * rOptions.mWindingBeta) : 0.0;
    const std::vector<double> w = fast_windings(rSetup.mBvh, at, beta);
    std::vector<std::int32_t> value(n, OctreeMeshFlood::kUnknown);
    std::size_t k = 0;
    for (std::size_t r : regions) {
        std::int32_t v = OctreeMeshFlood::kUnknown;
        bool agree = true;
        for (std::size_t q = 0; q < probes[r].size(); ++q, ++k) {
            const double x = rSetup.mWindingSign * w[k];
            const double rounded = std::round(x);
            if (!(std::abs(x - rounded) < 0.1) || std::abs(rounded) > 1e6)
                agree = false;
            else if (q == 0)
                v = static_cast<std::int32_t>(rounded);
            else if (static_cast<std::int32_t>(rounded) != v)
                agree = false;
        }
        if (agree)
            value[r] = v;
    }
    flood.mValue.assign(n, OctreeMeshFlood::kUnknown);
    for (std::size_t i = 0; i < n; ++i)
        if (deep[i] && value[root[i]] != OctreeMeshFlood::kUnknown) {
            flood.mValue[i] = value[root[i]];
            flood.mActive = true;
        }
    if (!flood.mActive)
        return;
    flood.mTree = tree;
    flood.mOrigin = rSetup.mFrame.mOrigin;
    flood.mFine = rSetup.mFrame.Fine();
}

std::vector<double> octree_mesh_winding(const OctreeMeshSetup& rSetup,
                                        const std::vector<Vec3>& rPoints,
                                        const OctreeMeshOptions& rOptions,
                                        OctreeMeshResult& rResult) {
    // The flooded value where the point lies in a deep leaf, else NaN.
    const OctreeMeshFlood& flood = rSetup.mFlood;
    std::vector<double> w(rPoints.size(), std::numeric_limits<double>::quiet_NaN());
    if (flood.mActive)
        parallel_for(rPoints.size(), [&](std::size_t i) {
            std::array<std::int64_t, 3> cell{};
            for (std::size_t a = 0; a < 3; ++a) {
                const double x = std::floor((rPoints[i][a] - flood.mOrigin[a]) / flood.mFine);
                if (!(x >= 0.0 && x < 4.0e18))
                    return;
                cell[a] = static_cast<std::int64_t>(x);
            }
            if (!flood.mTree.Contains(cell[0], cell[1], cell[2]))
                return;
            const std::int64_t leaf = flood.mTree.Locate(cell[0], cell[1], cell[2]);
            if (leaf >= 0 &&
                flood.mValue[static_cast<std::size_t>(leaf)] != OctreeMeshFlood::kUnknown)
                w[i] = static_cast<double>(flood.mValue[static_cast<std::size_t>(leaf)]);
        });
    std::vector<std::size_t> todo;
    for (std::size_t i = 0; i < w.size(); ++i)
        if (std::isnan(w[i]))
            todo.push_back(i);
    rResult.mNumWindingSkipped += static_cast<std::int64_t>(w.size() - todo.size());

    std::vector<Vec3> pts(todo.size());
    for (std::size_t k = 0; k < todo.size(); ++k)
        pts[k] = rPoints[todo[k]];
    std::vector<double> sub = fast_windings(rSetup.mBvh, pts, rOptions.mWindingBeta);
    for (double& v : sub)
        v *= rSetup.mWindingSign;
    if (rOptions.mWindingBeta > 0.0) {
        std::vector<std::size_t> near;
        for (std::size_t i = 0; i < sub.size(); ++i)
            if (std::abs(sub[i] - rOptions.mWindingThreshold) < 0.1)
                near.push_back(i);
        const double beta = std::max(8.0, 4.0 * rOptions.mWindingBeta);
        parallel_for(
            near.size(),
            [&](std::size_t k) {
                sub[near[k]] = rSetup.mWindingSign * fast_winding(rSetup.mBvh, pts[near[k]], beta);
            },
            64);
        rResult.mNumWindingRechecks += static_cast<std::int64_t>(near.size());
    }
    for (std::size_t k = 0; k < todo.size(); ++k)
        w[todo[k]] = sub[k];
    return w;
}

std::vector<Vec3> octree_mesh_leaf_centres(const OctreeFrame& rFrame, const LinearOctree& rTree) {
    std::vector<Vec3> c(rTree.Size());
    const double half_fine = 0.5 * rFrame.Fine();
    parallel_for(rTree.Size(), [&](std::size_t i) {
        const auto lo = rTree.Lo(i);
        const std::int64_t s = rTree.Span(i);
        for (std::size_t k = 0; k < 3; ++k)
            c[i][k] = rFrame.mOrigin[k] + static_cast<double>(2 * lo[k] + s) * half_fine;
    });
    return c;
}

void octree_mesh_signed_distance(const OctreeMeshSetup& rSetup, const std::vector<Vec3>& rPoints,
                                 const OctreeMeshOptions& rOptions, OctreeMeshResult& rResult,
                                 std::vector<double>& rDistance, std::vector<Vec3>& rClosest) {
    const std::vector<ClosestPointHit> hits = query_closest_points(rSetup.mQuery, rPoints);
    const std::vector<double> w = octree_mesh_winding(rSetup, rPoints, rOptions, rResult);
    rDistance.resize(rPoints.size());
    rClosest.resize(rPoints.size());
    for (std::size_t i = 0; i < rPoints.size(); ++i) {
        rClosest[i] = hits[i].mPoint;
        const double d = hits[i].mDistance;
        rDistance[i] = d <= rSetup.mOnSkin ? 0.0 : (w[i] > rOptions.mWindingThreshold ? -d : d);
    }
}

void octree_mesh_report_tree(const LinearOctree& rTree, OctreeMeshResult& rResult) {
    rResult.mNumLeaves = static_cast<std::int64_t>(rTree.Size());
    rResult.mLeavesPerLevel.assign(static_cast<std::size_t>(rTree.mMaxLevel) + 1, 0);
    rResult.mFinestLevel = 0;
    for (std::uint8_t l : rTree.mLevel) {
        ++rResult.mLeavesPerLevel[l];
        rResult.mFinestLevel = std::max<std::int64_t>(rResult.mFinestLevel, l);
    }
}

}  // namespace detail

OctreeMeshOutput octree_mesh_output_from_name(const std::string& rName) {
    if (rName == "castellated")
        return OctreeMeshOutput::Castellated;
    if (rName == "tet" || rName == "tetra")
        return OctreeMeshOutput::Tetra;
    if (rName == "hex" || rName == "hexa")
        return OctreeMeshOutput::Hexa;
    octm_fail("unknown output '" + rName + "' (expected 'castellated', 'tet' or 'hex')");
}

const char* octree_mesh_output_name(OctreeMeshOutput Output) {
    switch (Output) {
        case OctreeMeshOutput::Castellated:
            return "castellated";
        case OctreeMeshOutput::Tetra:
            return "tet";
        case OctreeMeshOutput::Hexa:
            return "hex";
    }
    return "tet";
}

OctreeMeshConformity octree_mesh_conformity_from_name(const std::string& rName) {
    if (rName == "stuffing")
        return OctreeMeshConformity::Stuffing;
    if (rName == "cleaving")
        return OctreeMeshConformity::Cleaving;
    octm_fail("unknown conformity '" + rName + "' (expected 'stuffing' or 'cleaving')");
}

OctreeMeshSkinGrading octree_mesh_skin_grading_from_name(const std::string& rName) {
    if (rName == "graded")
        return OctreeMeshSkinGrading::Graded;
    if (rName == "uniform")
        return OctreeMeshSkinGrading::Uniform;
    octm_fail("unknown skin_grading '" + rName + "' (expected 'graded' or 'uniform')");
}

OctreeMeshHexGrading octree_mesh_hex_grading_from_name(const std::string& rName) {
    if (rName == "uniform")
        return OctreeMeshHexGrading::Uniform;
    if (rName == "graded")
        return OctreeMeshHexGrading::Graded;
    octm_fail("unknown hex_grading '" + rName + "' (expected 'uniform' or 'graded')");
}

OctreeMeshHexBalance octree_mesh_hex_balance_from_name(const std::string& rName) {
    if (rName == "strong")
        return OctreeMeshHexBalance::Strong;
    if (rName == "weak")
        return OctreeMeshHexBalance::Weak;
    octm_fail("unknown hex_balance '" + rName + "' (expected 'strong' or 'weak')");
}

OctreeMeshFill octree_mesh_fill_from_name(const std::string& rName) {
    if (rName == "all")
        return OctreeMeshFill::All;
    if (rName == "inside")
        return OctreeMeshFill::Inside;
    if (rName == "cover")
        return OctreeMeshFill::Cover;
    octm_fail("unknown fill '" + rName + "' (expected 'all', 'inside' or 'cover')");
}

namespace {

// The opt-in post-stage: adapt_volume on the tetrahedra, then the measures
// the emit took of the boundary, taken again (against the skin itself).
void octm_post_adapt(const detail::OctreeMeshSetup& rSetup, const OctreeMeshOptions& rO,
                     OctreeMeshResult& rResult) {
    AdaptVolumeResult r = adapt_volume(rResult.mMesh, rO.mAdapt);
    rResult.mMesh = std::move(r.mMesh);
    r.mMesh = Mesh();
    for (const std::string& w : r.mWarnings)
        detail::octree_mesh_warn(rResult, std::string(detail::kOctreeMeshPrefix) + "adapt: " + w);
    rResult.mAdapt = std::move(r);
    rResult.mAdapted = true;
    rResult.mGuaranteeApplies = false;  // the lattice's angle bound no longer holds
    const Mesh& m = rResult.mMesh;
    if (m.HasRegion(kOctreeMeshInsideRegion, RegionKind::Cell))
        rResult.mNumInside = static_cast<std::int64_t>(
            m.Region(m.FindRegion(kOctreeMeshInsideRegion, RegionKind::Cell)).NumEntries());
    // the boundary: faces used once
    std::vector<detail::Vec3> pts(m.NumPoints());
    for (std::size_t i = 0; i < m.NumPoints(); ++i)
        for (std::size_t d = 0; d < 3; ++d)
            pts[i][d] = detail::read_double(m.Points(), i * 3 + d);
    std::vector<std::pair<std::array<std::int64_t, 3>, std::array<std::int64_t, 3>>> faces;
    constexpr int kFacet[4][3] = {{0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {0, 2, 1}};
    for (std::size_t b = 0; b < m.NumCellBlocks(); ++b) {
        const NDArray& c = m.Cells(b).Conn();
        for (std::size_t t = 0; t < m.Cells(b).NumCells(); ++t)
            for (const auto& f : kFacet) {
                std::array<std::int64_t, 3> o{};
                for (int k = 0; k < 3; ++k)
                    o[static_cast<std::size_t>(k)] =
                        detail::read_int(c, t * 4 + static_cast<std::size_t>(f[k]));
                std::array<std::int64_t, 3> key = o;
                std::sort(key.begin(), key.end());
                faces.emplace_back(key, o);
            }
    }
    std::sort(faces.begin(), faces.end());
    std::vector<std::array<std::int64_t, 3>> skin;
    for (std::size_t i = 0; i < faces.size();) {
        std::size_t j = i;
        while (j < faces.size() && faces[j].first == faces[i].first)
            ++j;
        if (j - i == 1)
            skin.push_back(faces[i].second);
        i = j;
    }
    std::vector<std::array<std::int64_t, 2>> edges;
    for (const auto& f : skin)
        for (int e = 0; e < 3; ++e)
            edges.push_back(
                {std::min(f[static_cast<std::size_t>(e)], f[static_cast<std::size_t>((e + 1) % 3)]),
                 std::max(f[static_cast<std::size_t>(e)],
                          f[static_cast<std::size_t>((e + 1) % 3)])});
    std::sort(edges.begin(), edges.end());
    rResult.mNumBoundaryEdgesOpen = 0;
    rResult.mNumNonManifoldBoundaryEdges = 0;
    for (std::size_t i = 0; i < edges.size();) {
        std::size_t j = i;
        while (j < edges.size() && edges[j] == edges[i])
            ++j;
        if (j - i == 1)
            ++rResult.mNumBoundaryEdgesOpen;
        else if (j - i > 2)
            ++rResult.mNumNonManifoldBoundaryEdges;
        i = j;
    }
    if (!skin.empty())
        rResult.mHausdorffToSkin = detail::octree_mesh_hausdorff_to_skin(rSetup, pts, skin);
}

}  // namespace

OctreeMeshResult octree_mesh(const Mesh& rSkin, const OctreeMeshOptions& rOptions) {
    octm_check_options(rOptions);
    OctreeMeshResult result;
    result.mOutput = rOptions.mOutput;
    detail::OctreeMeshClock clock;
    auto setup = std::make_unique<detail::OctreeMeshSetup>();
    progress_checkpoint(0.0, "octree_mesh:prepare");
    octm_prepare(rSkin, rOptions, *setup, result, clock);
    progress_checkpoint(0.15, "octree_mesh:build");
    switch (rOptions.mOutput) {
        case OctreeMeshOutput::Castellated:
            detail::octree_mesh_castellated(*setup, rOptions, result);
            break;
        case OctreeMeshOutput::Tetra: {
            detail::OctreeMeshTets tets;
            detail::octree_mesh_stuffed_lattice(*setup, rOptions, result, tets);
            clock.Lap(result, "stuffing");
            progress_checkpoint(0.35, "octree_mesh:features");
            detail::octree_mesh_snap_features(*setup, rOptions, result, tets);
            clock.Lap(result, "features");
            progress_checkpoint(0.50, "octree_mesh:optimize");
            detail::octree_mesh_optimize(*setup, rOptions, result, tets);
            if (rOptions.mPreserveFeatures && rOptions.mFitIterations > 0)
                detail::octree_mesh_release_features(*setup, rOptions, result, tets);
            clock.Lap(result, "optimize");
            progress_checkpoint(0.70, "octree_mesh:emit");
            detail::octree_mesh_fill_chain_gaps(*setup, rOptions, result, tets);
            if (rOptions.mVolumeFix)
                detail::octree_mesh_fix_volumes(*setup, rOptions, result, tets);
            detail::octree_mesh_emit_tets(*setup, rOptions, result, tets);
            result.mGuaranteeApplies = rOptions.mSkinGrading == OctreeMeshSkinGrading::Uniform &&
                                       result.mNumWarpRefused == 0 &&
                                       result.mNumFeatureMoves == 0 &&
                                       (result.mNumFlips == 0 || rOptions.mDihedralFloorGuard);
            break;
        }
        case OctreeMeshOutput::Hexa:
            detail::octree_mesh_hexahedra(*setup, rOptions, result);
            break;
    }
    clock.Lap(result, "output");
    if (rOptions.mPostAdapt && rOptions.mOutput == OctreeMeshOutput::Tetra) {
        progress_checkpoint(0.80, "octree_mesh:adapt");
        octm_post_adapt(*setup, rOptions, result);
        clock.Lap(result, "adapt");
    }
    progress_checkpoint(0.95, "octree_mesh:quality");
    octm_report_mesh(rOptions, result);
    clock.Lap(result, "quality");
    progress_checkpoint(1.0, "octree_mesh:done");
    return result;
}

}  // namespace meshioplusplus
