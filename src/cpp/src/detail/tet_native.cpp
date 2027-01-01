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

// The native tetrahedral mesher; see the header.

// Project includes (private, not installed)
#include "geometry_utils.hpp"
#include "tet_native.hpp"
#include "fem_kernels.hpp"
#include "hash_utils.hpp"
#include "parallel_workers.hpp"
#include "polygon_clip.hpp"
#include "predicates.hpp"
#include "tet_facets.hpp"
#include "splitmix.hpp"
#include "tet_fan.hpp"
#include "tet_lift.hpp"
#include "tet_peel.hpp"
#include "tet_unflatten.hpp"
#include "tri_pairs.hpp"

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/progress.hpp"

namespace meshioplusplus::detail {

namespace {

// How far a point put in stays from the surface and the other points, in units
// of the size asked for there.
constexpr double kTetNativeClearance = 0.6;

// How often it is tried to have no point left on the surface, and how often
// before giving up on flips when no try gave a mesh at all.
constexpr int kTetNativeAttempts = 8;
constexpr int kTetNativeUnfound = 3;
// Of the 300 models of the plan's gate, those with more points left than this and
// no mesh never came to one with flips; the others had 44 at most.
constexpr std::int64_t kTetNativeHopeless = 100;

// The sweeps of `optimize_volume` in a step: the slivers between the lattice
// and the surface take about nine to go.
constexpr int kTetNativeSweeps = 3;

// The later steps go over the cells around those with a dihedral angle below
// this one alone.
constexpr double kTetNativePoorDeg = 30.0;

// Clearing flat tetrahedra by turns: `optimize_volume` puts points in around them,
// so many rings wide, until every dihedral angle there is so large or no point
// helps, and `tet_unflatten` clears what is flat then, with its chains, which take
// longest, only after a turn that left no fewer.
constexpr int kTetNativeClearRings = 2;
constexpr double kTetNativeClearDeg = 2.0;
// It ends after so many turns, after so many in a row that left no fewer, or with so
// many tetrahedra: where turns bring nothing the mesh only grows.
constexpr int kTetNativeClearTurns = 24;
// With few left a turn costs little and often one of the later ones clears another. In a
// mesh of fewer tetrahedra than the last a turn takes as long as all that was before it, so
// there it ends after so many in vain: later ones hardly ever clear one.
constexpr std::ptrdiff_t kTetNativeClearFew = 8;
constexpr int kTetNativeClearTurnsFew = 48;
constexpr int kTetNativeClearDryFew = 10;
constexpr int kTetNativeClearDrySmall = 7;
constexpr std::size_t kTetNativeClearSmall = 20000;
constexpr int kTetNativeClearDry = 2;
constexpr std::size_t kTetNativeClearGrowth = 4;
constexpr std::size_t kTetNativeClearCells = 20000;
// The chains alone are tried too unless one in so many is left at most.
constexpr int kTetNativeClearChains = 3;

// How the surface is peeled where flat tetrahedra are left, one way after another
// until none is: which way serves a surface best is not known beforehand. A mesh of
// more tetrahedra than `kTetNativePeelCells` gets the first alone.
constexpr std::array<TetPeelOptions, 4> kTetNativePeels{{{8.0, 2.2, 0.03, 20.0},
                                                         {8.0, 3.0, 0.06, 30.0},
                                                         {10.0, 2.2, 0.1, 25.0},
                                                         {10.0, 3.0, 0.03, 20.0}}};
constexpr std::size_t kTetNativePeelCells = 200000;
// What is left of the surface may take so many times the tetrahedra of the whole one:
// where the caps leave thin triangles, it takes many times as many, and flat ones too.
constexpr double kTetNativePeelGrowth = 1.25;
constexpr std::size_t kTetNativePeelMore = 1000;  // and so many beside, for a small one

// A mesh of no more tetrahedra than that is made once more with flat ones left, with the
// grading so many times what it is: another lattice inside, about as fine. Where the first
// leaves as many, so does the second.
constexpr std::size_t kTetNativeAgainCells = 20000;
constexpr std::array<double, 2> kTetNativeAgain{1.02, 0.97};

// What is around flat tetrahedra, so many rings, is meshed anew by itself so many times,
// but only until so many tetrahedra were made in all: each time around other points
// inside, that many at most, and every other time with one of so many caps on a triangle
// of the surface there. The inside is graded this coarsely: a fine one leaves the flat
// tetrahedra where they are. The best so many of these meshes are cleared, and the best of
// those is put in when it has fewer flat ones.
//
// A piece has no more than so many tetrahedra, and a mesh of it no more than
// `kTetNativeRenewGrowth` times as many and `kTetNativeRenewMore` more. After so many
// rounds it ends, and with more groups than that it is not tried. Nor is a piece that is
// flat for the most part: there it is the surface.
constexpr int kTetNativeRenewRings = 1;
constexpr std::size_t kTetNativeRenewTries = 40;
constexpr std::size_t kTetNativeRenewWork = 3000;
constexpr std::size_t kTetNativeRenewPoints = 3;
constexpr std::size_t kTetNativeRenewCaps = 10;
constexpr double kTetNativeRenewGrading = 1.0;
constexpr std::size_t kTetNativeRenewBest = 2;
constexpr std::size_t kTetNativeRenewCells = 400;
constexpr std::size_t kTetNativeRenewGrowth = 3;
constexpr std::size_t kTetNativeRenewMore = 1000;
constexpr int kTetNativeRenewRounds = 3;
constexpr std::size_t kTetNativeRenewGroups = 8;

// How flat tetrahedra are lifted: to that angle, in so many steps at most, moving the
// points within so many rings of tetrahedra, no more than so many. After a lift the mesh
// is cleared again, and so on, so many times.
constexpr double kTetNativeLiftDeg = 1.02 * kTetFlatDeg;
constexpr int kTetNativeLiftSteps = 300;
constexpr std::array<int, 3> kTetNativeLiftRings{1, 2, 3};
constexpr std::int64_t kTetNativeLiftCells = 3000;
constexpr int kTetNativeLifts = 3;
// The work of one, which is a second or less, and of all the flat ones of a mesh. Those
// that came to something took a quarter of the first.
constexpr std::int64_t kTetNativeLiftWork = 100000000;
constexpr std::int64_t kTetNativeLiftsWork = 300000000;
// With more flat ones than that in the whole mesh none is lifted there.
constexpr std::ptrdiff_t kTetNativeLiftMost = 100;

// The work on narrow edges, in steps from box to box: for one edge, and for all. And how
// many flat tetrahedra are looked at for triangles that face theirs.
constexpr std::int64_t kTetNativeFanWork = 1500000000;
constexpr std::int64_t kTetNativeFansWork = 3000000000;
constexpr std::size_t kTetNativeFacing = 1000;

using TetNativeCell = std::array<std::int64_t, 4>;

bool tet_native_keep = false;

// Where the size comes from: a vertex of the surface and the size there.
struct TetNativeSource {
    Vec3 mAt;
    double mSize;
};

std::vector<TetNativeSource> tet_native_sources(
    const std::vector<Vec3>& rX, const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    std::vector<double> sum(rX.size(), 0.0);
    std::vector<std::int64_t> count(rX.size(), 0);
    for (const auto& t : rTriangles)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto a = static_cast<std::size_t>(t[k]);
            const auto b = static_cast<std::size_t>(t[(k + 1) % 3]);
            const Vec3 e = vec3_sub(rX[b], rX[a]);
            const double length = std::sqrt(vec3_dot(e, e));
            sum[a] += length;
            sum[b] += length;
            ++count[a];
            ++count[b];
        }
    std::vector<TetNativeSource> out;
    for (std::size_t i = 0; i < rX.size(); ++i)
        if (count[i] > 0)
            out.push_back({rX[i], sum[i] / static_cast<double>(count[i])});
    return out;
}

// The points of the octree, each with its size.
class TetNativeLattice {
public:
    TetNativeLattice(std::vector<TetNativeSource> Sources, const TetNativeOptions& rOptions)
        : mSources(std::move(Sources)), mOptions(rOptions) {
        Vec3 lo = mSources[0].mAt, hi = lo;
        for (const TetNativeSource& s : mSources)
            for (std::size_t k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], s.mAt[k]);
                hi[k] = std::max(hi[k], s.mAt[k]);
            }
        mEdge = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
        mOrigin = lo;
        std::vector<std::int32_t> all(mSources.size());
        for (std::size_t i = 0; i < all.size(); ++i)
            all[i] = static_cast<std::int32_t>(i);
        Split({0, 0, 0}, kLevels, all);
    }

    void Points(std::vector<Vec3>& rPoints, std::vector<double>& rSizes) const {
        for (const auto& [key, size] : mFound) {
            rPoints.push_back(At(key));
            rSizes.push_back(size);
        }
    }

private:
    static constexpr int kLevels = 20;
    using Key = std::array<std::int32_t, 3>;

    Vec3 At(const Key& rKey) const {
        Vec3 p = mOrigin;
        for (std::size_t k = 0; k < 3; ++k)
            p[k] += std::ldexp(mEdge * rKey[k], -kLevels);
        return p;
    }

    void Split(const Key& rLo, int Level, const std::vector<std::int32_t>& rNear) {
        const std::int32_t half = Level > 0 ? 1 << (Level - 1) : 0;
        const double edge = std::ldexp(mEdge, Level - kLevels);
        const Vec3 centre = At({rLo[0] + half, rLo[1] + half, rLo[2] + half});
        // Only sources that can have the least size somewhere in the leaf go
        // on to its children.
        const double reach = edge * 0.5 * std::numbers::sqrt3;
        double size = mOptions.mMaxSize > 0.0 ? mOptions.mMaxSize : 1e300;
        std::vector<double> here(rNear.size());
        for (std::size_t i = 0; i < rNear.size(); ++i) {
            const TetNativeSource& r_s = mSources[static_cast<std::size_t>(rNear[i])];
            const Vec3 d = vec3_sub(r_s.mAt, centre);
            here[i] = r_s.mSize + mOptions.mGrading * std::sqrt(vec3_dot(d, d));
            size = std::min(size, here[i]);
        }
        if (edge <= size * 4.0 / 3.0 || Level < 2) {
            for (std::int32_t c = 0; c < 8; ++c)
                Add({rLo[0] + (c & 1) * 2 * half, rLo[1] + (c >> 1 & 1) * 2 * half,
                     rLo[2] + (c >> 2) * 2 * half},
                    size);
            Add({rLo[0] + half, rLo[1] + half, rLo[2] + half}, size);
            return;
        }
        std::vector<std::int32_t> next;
        for (std::size_t i = 0; i < rNear.size(); ++i)
            if (here[i] - mOptions.mGrading * reach <= size + mOptions.mGrading * reach)
                next.push_back(rNear[i]);
        for (std::int32_t c = 0; c < 8; ++c)
            Split({rLo[0] + (c & 1) * half, rLo[1] + (c >> 1 & 1) * half, rLo[2] + (c >> 2) * half},
                  Level - 1, next);
    }

    void Add(const Key& rKey, double Size) {
        const auto [it, fresh] = mFound.emplace(rKey, Size);
        if (!fresh)
            it->second = std::min(it->second, Size);
        // Each point makes about six cells.
        if (mOptions.mMaxCells > 0 &&
            static_cast<std::int64_t>(mFound.size()) > 100000 + 2 * mOptions.mMaxCells)
            throw std::length_error("the mesh would have more than " +
                                    std::to_string(mOptions.mMaxCells) + " tetrahedra (max_cells)");
    }

    std::vector<TetNativeSource> mSources;
    TetNativeOptions mOptions;
    double mEdge = 0.0;
    Vec3 mOrigin{};
    std::map<Key, double> mFound;
};

// `optimize_volume` on these cells of one component, whose boundary it holds
// still; they are replaced by what it makes of them. With @p InsertBelow it also
// puts points in where an angle is under that, after `rPoints`'s.
void tet_native_improve(std::vector<Vec3>& rPoints, std::vector<TetNativeCell>& rCells, int Sweeps,
                        double InsertBelow = 0.0) {
    std::vector<std::int64_t> used, conn;
    for (const TetNativeCell& t : rCells)
        conn.insert(conn.end(), t.begin(), t.end());
    std::vector<std::int64_t> index(rPoints.size(), -1);
    for (const std::int64_t v : conn)
        index[static_cast<std::size_t>(v)] = 0;
    for (std::size_t v = 0; v < index.size(); ++v)
        if (index[v] == 0) {
            index[v] = static_cast<std::int64_t>(used.size());
            used.push_back(static_cast<std::int64_t>(v));
        }
    Mesh mesh;
    NDArray x = NDArray::Uninit(DType::Float64, {used.size(), std::size_t{3}});
    for (std::size_t i = 0; i < used.size(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            x.As<double>()[3 * i + k] = rPoints[static_cast<std::size_t>(used[i])][k];
    mesh.AssignPoints(std::move(x));
    NDArray cells = NDArray::Uninit(DType::Int64, {rCells.size(), std::size_t{4}});
    std::transform(conn.begin(), conn.end(), cells.As<std::int64_t>(),
                   [&](std::int64_t V) { return index[static_cast<std::size_t>(V)]; });
    mesh.AddCellBlock("tetra", std::move(cells));
    OptimizeVolumeOptions options;
    options.mMaxIterations = Sweeps;
    options.mInsertVertices = InsertBelow > 0.0;
    options.mImproveBelow = InsertBelow;
    const OptimizeVolumeResult better = optimize_volume(mesh, options);
    const NDArray& r_x = better.mMesh.Points();
    for (std::size_t i = used.size(); i < better.mMesh.NumPoints(); ++i) {
        used.push_back(static_cast<std::int64_t>(rPoints.size()));
        rPoints.emplace_back();
    }
    for (std::size_t i = 0; i < used.size(); ++i)
        rPoints[static_cast<std::size_t>(used[i])] = {
            read_double(r_x, 3 * i), read_double(r_x, 3 * i + 1), read_double(r_x, 3 * i + 2)};
    const auto block = better.mMesh.Cells(0);
    rCells.assign(block.NumCells(), {});
    for (std::size_t t = 0; t < rCells.size(); ++t)
        for (std::size_t k = 0; k < 4; ++k)
            rCells[t][k] = used[static_cast<std::size_t>(read_int(block.Conn(), 4 * t + k))];
}

// Moves the cells that share a point with a poor one to the end; the index of
// the first of them.
std::size_t tet_native_poor(const std::vector<Vec3>& rPoints, std::vector<TetNativeCell>& rCells) {
    std::vector<std::uint8_t> near(rPoints.size(), 0);
    const auto at = [&](std::int64_t V) { return rPoints[static_cast<std::size_t>(V)]; };
    for (const TetNativeCell& t : rCells)
        if (tet_min_dihedral(at(t[0]), at(t[1]), at(t[2]), at(t[3])) < kTetNativePoorDeg)
            for (const std::int64_t v : t)
                near[static_cast<std::size_t>(v)] = 1;
    const auto first =
        std::stable_partition(rCells.begin(), rCells.end(), [&](const TetNativeCell& rT) {
            return std::none_of(rT.begin(), rT.end(), [&](std::int64_t V) {
                return near[static_cast<std::size_t>(V)] != 0;
            });
        });
    return static_cast<std::size_t>(first - rCells.begin());
}

// Each component on its own: whole in the first step, then around what is
// still poor.
void tet_native_optimize(TetPlc::Result& rCells, int Steps) {
    std::int32_t components = 0;
    for (const std::int32_t c : rCells.mComponent)
        components = std::max(components, c + 1);
    std::vector<std::vector<TetNativeCell>> parts(static_cast<std::size_t>(components));
    for (std::size_t t = 0; t < rCells.mTets.size(); ++t)
        parts[static_cast<std::size_t>(rCells.mComponent[t])].push_back(rCells.mTets[t]);
    rCells.mTets.clear();
    rCells.mComponent.clear();
    for (std::int32_t c = 0; c < components; ++c) {
        std::vector<TetNativeCell>& r_part = parts[static_cast<std::size_t>(c)];
        for (int step = 0; step < Steps && !r_part.empty(); ++step) {
            const std::size_t first = step == 0 ? 0 : tet_native_poor(rCells.mPoints, r_part);
            std::vector<TetNativeCell> poor(r_part.begin() + static_cast<std::ptrdiff_t>(first),
                                            r_part.end());
            if (poor.empty())
                break;
            tet_native_improve(rCells.mPoints, poor, kTetNativeSweeps);
            r_part.resize(first);
            r_part.insert(r_part.end(), poor.begin(), poor.end());
        }
        rCells.mTets.insert(rCells.mTets.end(), r_part.begin(), r_part.end());
        rCells.mComponent.resize(rCells.mTets.size(), c);
    }
}

// Points put in around the flat cells of @p rFlat, one component at a time.
void tet_native_loosen(TetPlc::Result& rCells, const std::vector<std::uint8_t>& rFlat) {
    const std::size_t n = rCells.mTets.size();
    std::vector<std::uint8_t> in(n, 0);
    std::vector<std::int32_t> components;
    for (std::size_t t = 0; t < n; ++t)
        if (rFlat[t] == 1) {
            in[t] = 1;
            components.push_back(rCells.mComponent[t]);
        }
    std::sort(components.begin(), components.end());
    components.erase(std::unique(components.begin(), components.end()), components.end());
    tet_grow(rCells.mTets, rCells.mPoints.size(), kTetNativeClearRings, in);
    std::vector<std::vector<TetNativeCell>> parts(components.size());
    std::size_t kept = 0;
    for (std::size_t t = 0; t < n; ++t) {
        const auto c = std::lower_bound(components.begin(), components.end(), rCells.mComponent[t]);
        if (in[t] != 0 && c != components.end() && *c == rCells.mComponent[t]) {
            parts[static_cast<std::size_t>(c - components.begin())].push_back(rCells.mTets[t]);
        } else {
            rCells.mTets[kept] = rCells.mTets[t];
            rCells.mComponent[kept++] = rCells.mComponent[t];
        }
    }
    rCells.mTets.resize(kept);
    rCells.mComponent.resize(kept);
    for (std::size_t c = 0; c < parts.size(); ++c) {
        tet_native_improve(rCells.mPoints, parts[c], kTetNativeSweeps, kTetNativeClearDeg);
        rCells.mTets.insert(rCells.mTets.end(), parts[c].begin(), parts[c].end());
        rCells.mComponent.resize(rCells.mTets.size(), components[c]);
    }
}

// Clears the flat cells that the surface does not force, by turns, and keeps what
// has the fewest, with no more than @p MaxCells unless there were (0: any number).
// Nothing changes where there are none. When not @p Thorough it does without chains and
// ends with the first turn that leaves no fewer.
void tet_native_clear(TetPlc::Result& rCells, std::size_t NumKept, std::int64_t MaxCells,
                      bool Thorough = true) {
    std::vector<std::uint8_t> flat;
    const auto count = [&](const TetPlc::Result& rOf) {
        flat = tet_flat_cells(rOf.mPoints, rOf.mTets, rOf.mComponent, rOf.mTriangles);
        return std::count(flat.begin(), flat.end(), std::uint8_t{1});
    };
    if (count(rCells) == 0)
        return;
    const auto limit = static_cast<std::size_t>(std::max<std::int64_t>(MaxCells, 0));
    TetPlc::Result now = rCells, first = rCells;
    tet_unflatten(now, NumKept, 0.0, limit);
    auto fewest = count(now);
    const auto plain = fewest;
    std::size_t most = kTetNativeClearGrowth * now.mTets.size() + kTetNativeClearCells;
    if (limit > 0)
        most = std::min(most, limit);
    rCells = now;
    const int dry_few =
        now.mTets.size() < kTetNativeClearSmall ? kTetNativeClearDrySmall : kTetNativeClearDryFew;
    const auto go_on = [&](int Turn, int Dry) {
        const bool few = fewest <= kTetNativeClearFew;
        return Turn < (few ? kTetNativeClearTurnsFew : kTetNativeClearTurns) &&
               Dry < (!Thorough ? 1 : (few ? dry_few : kTetNativeClearDry)) && fewest > 0 &&
               now.mTets.size() <= most;
    };
    for (int turn = 0, dry = 0; go_on(turn, dry); ++turn) {
        progress_checkpoint(0.9, "tetrahedralize:optimize");
        tet_native_loosen(now, flat);
        tet_unflatten(now, NumKept, dry == 0 ? 0.0 : 1.0);
        const auto left = count(now);
        dry = left < fewest ? 0 : dry + 1;
        if (left < fewest && (limit == 0 || now.mTets.size() <= most)) {
            fewest = left;
            rCells = now;
        }
    }
    if (!Thorough || kTetNativeClearChains * fewest <= plain)
        return;
    // Where the turns left some, the chains alone may have left fewer.
    tet_unflatten(first, NumKept, 1.0, limit);
    if (count(first) < fewest)
        rCells = std::move(first);
}

// Refuses a surface that crosses itself, which takes a moment here, where the
// mesher would find out by trying. Points at one place count as one, and
// triangles on the same three points too.
void tet_native_check(const std::vector<Vec3>& rPoints,
                      const std::vector<std::array<std::int64_t, 3>>& rTriangles) {
    std::map<Vec3, std::int64_t> first;
    std::vector<std::array<std::int64_t, 3>> unique;
    std::vector<std::int64_t> kept;
    std::set<std::array<std::int64_t, 3>> known;
    for (std::size_t t = 0; t < rTriangles.size(); ++t) {
        std::array<std::int64_t, 3> now{};
        for (std::size_t k = 0; k < 3; ++k)
            now[k] = first
                         .try_emplace(rPoints[static_cast<std::size_t>(rTriangles[t][k])],
                                      rTriangles[t][k])
                         .first->second;
        std::array<std::int64_t, 3> key = now;
        std::sort(key.begin(), key.end());
        if (!known.insert(key).second)
            continue;
        unique.push_back(now);
        kept.push_back(static_cast<std::int64_t>(t));
    }
    const auto found = tet_crossings(rPoints, unique, 1);
    if (!found.empty())
        throw std::runtime_error(
            "triangle " + std::to_string(kept[static_cast<std::size_t>(found[0][0])]) +
            " and triangle " + std::to_string(kept[static_cast<std::size_t>(found[0][1])]) +
            " cross");
}

// The low pyramid that a tetrahedron on `rA rB rC`, wound to show its front to
// it, holds when its angles there are `kTetFlatDeg` or more (the header has why):
// the top, and whether a triangle runs through its inside. A little lower than it
// could be, and only what is well inside counts, so that rounding claims nothing.
struct TetNativePyramid {
    std::array<Vec3, 3> mBase;
    Vec3 mTop{};
    std::array<Vec3, 4> mOut{};  // the unit normals of the sides, then of the base
    double mMargin = 0.0;

    TetNativePyramid(const Vec3& rA, const Vec3& rB, const Vec3& rC) : mBase{rA, rB, rC}, mTop(rA) {
        const Vec3 normal = vec3_cross(vec3_sub(rB, rA), vec3_sub(rC, rA));
        const double twice = std::sqrt(vec3_dot(normal, normal));
        std::array<double, 3> side{};
        double around = 0.0, size = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            const Vec3 e = vec3_sub(mBase[(k + 2) % 3], mBase[(k + 1) % 3]);
            around += side[k] = std::sqrt(vec3_dot(e, e));
            for (const double x : mBase[k])
                size = std::max(size, std::fabs(x));
        }
        if (!(twice > 0.0))
            return;
        constexpr double less = 0.99;
        const double height =
            twice / around * std::tan(less * kTetFlatDeg * std::numbers::pi / 180.0);
        for (std::size_t c = 0; c < 3; ++c)
            mTop[c] = (side[0] * rA[c] + side[1] * rB[c] + side[2] * rC[c]) / around +
                      height / twice * normal[c];
        const auto outward = [&](const Vec3& rP, const Vec3& rQ, const Vec3& rR) {
            const Vec3 n = vec3_cross(vec3_sub(rQ, rP), vec3_sub(rR, rP));
            const double length = std::sqrt(vec3_dot(n, n));
            return length > 0.0 ? vec3_scale(n, 1.0 / length) : n;
        };
        for (std::size_t k = 0; k < 3; ++k)
            mOut[k] = outward(mBase[k], mBase[(k + 1) % 3], mTop);
        mOut[3] = vec3_scale(normal, -1.0 / twice);
        mMargin = 0.01 * height;
        if (mMargin < 1e-13 * size)
            mMargin = 0.0;  // too low to say anything
    }

    bool RunThroughBy(const Vec3& rA, const Vec3& rB, const Vec3& rC) const {
        if (!(mMargin > 0.0))
            return false;
        std::vector<Vec3> now{rA, rB, rC}, next;
        for (std::size_t k = 0; k < 4 && !now.empty(); ++k) {
            const Vec3 at = vec3_sub(mBase[k % 3], vec3_scale(mOut[k], mMargin));
            clip_ring(now.data(), now.size(), at, mOut[k], next, nullptr);
            now.swap(next);
        }
        return !now.empty();
    }
};

// Marks 2 the flat tetrahedra on a triangle of the surface with the surface in
// the low pyramid on it.
void tet_native_low_pyramids(const std::vector<Vec3>& rPoints,
                             const std::vector<TetNativeCell>& rTets,
                             const std::vector<std::array<std::int64_t, 3>>& rSurface,
                             std::vector<std::uint8_t>& rFlat) {
    const auto at = [&](std::int64_t V) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(V)];
    };
    std::vector<std::array<std::int64_t, 3>> known = rSurface;
    for (auto& r_t : known)
        std::sort(r_t.begin(), r_t.end());
    std::sort(known.begin(), known.end());
    std::vector<std::size_t> cells;
    std::vector<TetNativePyramid> pyramids;
    TriangleSoup boxes;
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (rFlat[t] != 1)
            continue;
        for (std::size_t s = 4 * t; s < 4 * t + 4; ++s) {
            const std::array<std::int64_t, 3> key = tet_facet_key(rTets, s);
            if (!std::binary_search(known.begin(), known.end(), key))
                continue;
            const Vec3 &a = at(key[0]), &b = at(key[1]), &c = at(key[2]);
            // `orient3d` is positive behind the triangle.
            const bool behind =
                orient3d(a.data(), b.data(), c.data(), at(rTets[t][s % 4]).data()) > 0.0;
            pyramids.emplace_back(a, behind ? c : b, behind ? b : c);
            cells.push_back(t);
            Vec3 lo = a, hi = a;
            for (const Vec3& r_p : {b, c, pyramids.back().mTop})
                for (std::size_t k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], r_p[k]);
                    hi[k] = std::max(hi[k], r_p[k]);
                }
            boxes.mCorners.insert(boxes.mCorners.end(), {lo, hi, hi});  // a triangle with its box
            boxes.mSourceCell.push_back(static_cast<std::int64_t>(t));
        }
    }
    if (cells.empty())
        return;
    TriangleSoup soup;
    for (const auto& r_t : rSurface) {
        soup.mCorners.insert(soup.mCorners.end(), {at(r_t[0]), at(r_t[1]), at(r_t[2])});
        soup.mSourceCell.push_back(static_cast<std::int64_t>(soup.mSourceCell.size()));
    }
    std::vector<std::uint8_t> blocked(cells.size(), 0);
    soup_box_pairs(boxes, &soup, [&](std::size_t I, const std::vector<std::int64_t>& rJs) {
        for (const std::int64_t j : rJs) {
            const auto& r_t = rSurface[static_cast<std::size_t>(j)];
            if (pyramids[I].RunThroughBy(at(r_t[0]), at(r_t[1]), at(r_t[2]))) {
                blocked[I] = 1;
                return;
            }
        }
    });
    for (std::size_t i = 0; i < cells.size(); ++i)
        if (blocked[i] != 0)
            rFlat[cells[i]] = 2;
}

}  // namespace

template <class TComponent>
std::vector<std::uint8_t> tet_flat_cells(const std::vector<Vec3>& rPoints,
                                         const std::vector<std::array<std::int64_t, 4>>& rTets,
                                         const std::vector<TComponent>& rComponent,
                                         const std::vector<std::array<std::int64_t, 3>>& rSurface) {
    // The edges in the order of `TetDihedralAnglesDeg`.
    static constexpr std::size_t edges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    const auto angles = [&](std::size_t T) {
        const auto at = [&](std::size_t K) {
            return rPoints[static_cast<std::size_t>(rTets[T][K])];
        };
        return GeometryUtils::TetDihedralAnglesDeg(at(0), at(1), at(2), at(3));
    };
    const auto key = [&](std::size_t T, std::size_t E) {
        const auto [a, b] = std::minmax(rTets[T][edges[E][0]], rTets[T][edges[E][1]]);
        return std::array<std::int64_t, 3>{static_cast<std::int64_t>(rComponent[T]), a, b};
    };
    std::vector<std::uint8_t> out(rTets.size(), 0);
    parallel_for(rTets.size(), [&](std::size_t T) {
        const auto a = angles(T);
        out[T] = *std::min_element(a.begin(), a.end()) < kTetFlatDeg;
    });
    // The component's whole angle at every sharp edge of a flat tetrahedron.
    std::map<std::array<std::int64_t, 3>, double> whole;
    std::vector<std::uint8_t> ends(rPoints.size(), 0);
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (out[t] == 0)
            continue;
        const auto a = angles(t);
        for (std::size_t e = 0; e < 6; ++e)
            if (a[e] < kTetFlatDeg) {
                const auto k = key(t, e);
                whole.emplace(k, 0.0);
                ends[static_cast<std::size_t>(k[1])] = ends[static_cast<std::size_t>(k[2])] = 1;
            }
    }
    if (whole.empty())
        return out;
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        int n = 0;
        for (const std::int64_t v : rTets[t])
            n += ends[static_cast<std::size_t>(v)];
        if (n < 2)
            continue;
        const auto a = angles(t);
        for (std::size_t e = 0; e < 6; ++e) {
            const auto it = whole.find(key(t, e));
            if (it != whole.end())
                it->second += a[e];
        }
    }
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        if (out[t] == 0)
            continue;
        const auto a = angles(t);
        for (std::size_t e = 0; e < 6; ++e)
            if (a[e] < kTetFlatDeg && whole.at(key(t, e)) < kTetFlatDeg)
                out[t] = 2;
    }
    tet_native_low_pyramids(rPoints, rTets, rSurface, out);
    return out;
}

namespace {

// Marks 2 one flat tetrahedron at each edge of the surface that forces one.
template <class TComponent>
void tet_native_fans(const std::vector<Vec3>& rPoints, const std::vector<TetNativeCell>& rTets,
                     const std::vector<TComponent>& rComponent,
                     const std::vector<std::array<std::int64_t, 3>>& rKnown, std::size_t NumGiven,
                     std::vector<std::uint8_t>& rFlat) {
    static constexpr std::size_t edges[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    const auto given = [&](std::int64_t V) { return static_cast<std::size_t>(V) < NumGiven; };
    const auto at = [&](std::int64_t V) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(V)];
    };
    // An edge and the component it is seen from, and what is on it there.
    using Key = std::array<std::int64_t, 3>;
    struct Fan {
        double mAngle = 0.0;
        std::vector<std::int64_t> mBeside;  // the third corners of the surface's triangles
        std::vector<std::size_t> mCells;    // the flat ones
    };
    std::map<Key, Fan> fans;
    std::vector<std::uint8_t> ends(rPoints.size(), 0);
    const auto key = [&](std::size_t T, std::size_t E) {
        const auto [a, b] = std::minmax(rTets[T][edges[E][0]], rTets[T][edges[E][1]]);
        return Key{static_cast<std::int64_t>(rComponent[T]), a, b};
    };
    for (std::size_t t = 0; t < rTets.size(); ++t)
        for (std::size_t e = 0; e < 6 && rFlat[t] == 1; ++e)
            if (const Key k = key(t, e); given(k[1]) && given(k[2])) {
                fans.try_emplace(k);
                ends[static_cast<std::size_t>(k[1])] = ends[static_cast<std::size_t>(k[2])] = 1;
            }
    if (fans.empty())
        return;
    for (std::size_t t = 0; t < rTets.size(); ++t) {
        int n = 0;
        for (const std::int64_t v : rTets[t])
            n += ends[static_cast<std::size_t>(v)];
        for (std::size_t e = 0; e < 6 && n >= 2; ++e) {
            const auto it = fans.find(key(t, e));
            if (it == fans.end())
                continue;
            Fan& r_fan = it->second;
            const TetNativeCell& r_t = rTets[t];
            r_fan.mAngle += GeometryUtils::TetDihedralAngleDeg(at(r_t[0]), at(r_t[1]), at(r_t[2]),
                                                               at(r_t[3]), e);
            if (rFlat[t] != 0)
                r_fan.mCells.push_back(t);
            for (const std::int64_t v : r_t) {
                Key facet{it->first[1], it->first[2], v};
                std::sort(facet.begin(), facet.end());
                if (v != it->first[1] && v != it->first[2] &&
                    std::binary_search(rKnown.begin(), rKnown.end(), facet))
                    r_fan.mBeside.push_back(v);
            }
        }
    }
    std::int64_t left = kTetNativeFansWork;
    for (const auto& [k, r_fan] : fans) {
        if (r_fan.mBeside.size() != 2 || !given(r_fan.mBeside[0]) || !given(r_fan.mBeside[1]) ||
            left <= 0 || std::any_of(r_fan.mCells.begin(), r_fan.mCells.end(), [&](std::size_t T) {
                return rFlat[T] == 2;
            }))
            continue;
        std::int64_t work = std::min(left, kTetNativeFanWork);
        left -= work;
        if (tet_fan_is_flat(at(k[1]), at(k[2]), at(r_fan.mBeside[0]), at(r_fan.mBeside[1]),
                            r_fan.mAngle / kTetRadToDeg, kTetFlatDeg, work))
            rFlat[r_fan.mCells[0]] = 2;
        left += std::max(work, std::int64_t{0});
    }
}

// Marks 2 one flat tetrahedron for two triangles of the surface that cannot both do
// without one.
template <class TComponent>
void tet_native_facing(const std::vector<Vec3>& rPoints, const std::vector<TetNativeCell>& rTets,
                       const std::vector<TComponent>& rComponent,
                       const std::vector<std::array<std::int64_t, 3>>& rKnown,
                       std::vector<std::uint8_t>& rFlat) {
    using Facet = std::array<std::int64_t, 3>;
    const auto at = [&](std::int64_t V) -> const Vec3& {
        return rPoints[static_cast<std::size_t>(V)];
    };
    // The pyramid on a facet of a tetrahedron, on its side.
    const auto pyramid = [&](const Facet& rF, std::int64_t Apex) {
        const Vec3 &a = at(rF[0]), &b = at(rF[1]), &c = at(rF[2]);
        const bool behind = orient3d(a.data(), b.data(), c.data(), at(Apex).data()) > 0.0;
        return TetNativePyramid(a, behind ? c : b, behind ? b : c);
    };
    struct Side {
        std::size_t mCell = 0;
        Facet mFacet{};
        TetNativePyramid mPyramid;
        std::vector<Facet> mOthers;
    };
    std::vector<Side> sides;
    for (std::size_t t = 0; t < rTets.size() && sides.size() < kTetNativeFacing; ++t)
        for (std::size_t s = 4 * t; s < 4 * t + 4 && rFlat[t] == 1; ++s)
            if (const Facet f = tet_facet_key(rTets, s);
                std::binary_search(rKnown.begin(), rKnown.end(), f))
                sides.push_back({t, f, pyramid(f, rTets[t][s % 4]), {}});
    // The triangles that are near enough: a pyramid is lower than its triangle is wide.
    std::vector<Facet> near;
    for (Side& r_side : sides) {
        std::array<double, 3> lo{}, hi{};
        for (std::size_t d = 0; d < 3; ++d) {
            const double top = r_side.mPyramid.mTop[d];
            lo[d] = std::min(
                {at(r_side.mFacet[0])[d], at(r_side.mFacet[1])[d], at(r_side.mFacet[2])[d], top});
            hi[d] = std::max(
                {at(r_side.mFacet[0])[d], at(r_side.mFacet[1])[d], at(r_side.mFacet[2])[d], top});
        }
        for (const Facet& f : rKnown) {
            double wide = 0.0;
            for (std::size_t d = 0; d < 3; ++d)
                wide = std::max(wide, std::max({at(f[0])[d], at(f[1])[d], at(f[2])[d]}) -
                                          std::min({at(f[0])[d], at(f[1])[d], at(f[2])[d]}));
            bool meets = true;
            for (std::size_t d = 0; d < 3 && meets; ++d)
                meets = std::min({at(f[0])[d], at(f[1])[d], at(f[2])[d]}) <= hi[d] + wide &&
                        std::max({at(f[0])[d], at(f[1])[d], at(f[2])[d]}) >= lo[d] - wide;
            const auto shared = std::count_if(f.begin(), f.end(), [&](std::int64_t V) {
                return std::find(r_side.mFacet.begin(), r_side.mFacet.end(), V) !=
                       r_side.mFacet.end();
            });
            if (meets && shared < 2)
                r_side.mOthers.push_back(f);
        }
        near.insert(near.end(), r_side.mOthers.begin(), r_side.mOthers.end());
    }
    std::sort(near.begin(), near.end());
    near.erase(std::unique(near.begin(), near.end()), near.end());
    // The tetrahedra on those, by facet slot.
    std::map<Facet, std::vector<std::size_t>> on;
    for (std::size_t s = 0; s < 4 * rTets.size() && !near.empty(); ++s)
        if (const Facet f = tet_facet_key(rTets, s);
            std::binary_search(near.begin(), near.end(), f))
            on[f].push_back(s);
    std::set<std::pair<Facet, TComponent>> taken;
    for (const Side& r_side : sides) {
        const TComponent component = rComponent[r_side.mCell];
        for (const Facet& f : r_side.mOthers) {
            if (rFlat[r_side.mCell] == 2 || taken.count({r_side.mFacet, component}) != 0)
                break;
            for (const std::size_t s : on[f]) {
                if (rComponent[s / 4] != component || rFlat[s / 4] == 2 ||
                    taken.count({f, component}) != 0)
                    continue;
                const TetNativePyramid other = pyramid(f, rTets[s / 4][s % 4]);
                bool share = false;
                for (std::size_t k = 0; k < 3 && !share && other.mMargin > 0.0; ++k)
                    share = r_side.mPyramid.RunThroughBy(other.mBase[k], other.mBase[(k + 1) % 3],
                                                         other.mTop);
                if (!share)
                    continue;
                rFlat[r_side.mCell] = 2;
                taken.insert({r_side.mFacet, component});
                taken.insert({f, component});
                break;
            }
        }
    }
}

}  // namespace

template <class TComponent>
void tet_flat_forced(const std::vector<Vec3>& rPoints,
                     const std::vector<std::array<std::int64_t, 4>>& rTets,
                     const std::vector<TComponent>& rComponent,
                     const std::vector<std::array<std::int64_t, 3>>& rSurface, std::size_t NumGiven,
                     std::vector<std::uint8_t>& rFlat) {
    if (std::find(rFlat.begin(), rFlat.end(), std::uint8_t{1}) == rFlat.end())
        return;
    std::vector<std::array<std::int64_t, 3>> known = rSurface;
    for (auto& r_t : known)
        std::sort(r_t.begin(), r_t.end());
    std::sort(known.begin(), known.end());
    tet_native_fans(rPoints, rTets, rComponent, known, NumGiven, rFlat);
    tet_native_facing(rPoints, rTets, rComponent, known, rFlat);
}

template void tet_flat_forced(const std::vector<Vec3>&,
                              const std::vector<std::array<std::int64_t, 4>>&,
                              const std::vector<std::int32_t>&,
                              const std::vector<std::array<std::int64_t, 3>>&, std::size_t,
                              std::vector<std::uint8_t>&);
template void tet_flat_forced(const std::vector<Vec3>&,
                              const std::vector<std::array<std::int64_t, 4>>&,
                              const std::vector<std::int64_t>&,
                              const std::vector<std::array<std::int64_t, 3>>&, std::size_t,
                              std::vector<std::uint8_t>&);

template std::vector<std::uint8_t> tet_flat_cells(const std::vector<Vec3>&,
                                                  const std::vector<std::array<std::int64_t, 4>>&,
                                                  const std::vector<std::int32_t>&,
                                                  const std::vector<std::array<std::int64_t, 3>>&);
template std::vector<std::uint8_t> tet_flat_cells(const std::vector<Vec3>&,
                                                  const std::vector<std::array<std::int64_t, 4>>&,
                                                  const std::vector<std::int64_t>&,
                                                  const std::vector<std::array<std::int64_t, 3>>&);

namespace {

// The surface's tetrahedra, cleared of flat ones, before its edges are split.
struct TetNativeRun {
    TetPlc mPlc;
    TetPlc::Result mCells;
    std::size_t mMeshed = 0;  ///< how many tetrahedra there were before any was changed
    std::uint64_t mHash = 0;  ///< of the mesh as it was then
};

// With more tetrahedra than that it is refused.
void tet_native_refuse_more(const TetPlc::Result& rCells, const TetNativeOptions& rOptions) {
    if (rOptions.mMaxCells > 0 &&
        static_cast<std::int64_t>(rCells.mTets.size()) > rOptions.mMaxCells)
        throw std::length_error("the mesh would have more than " +
                                std::to_string(rOptions.mMaxCells) + " tetrahedra (max_cells)");
}

// The mesh before any tetrahedron is changed for a better one. With more than @p Most
// (0: any number), none.
TetNativeRun tet_native_make(const std::vector<Vec3>& rPoints,
                             const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                             const TetNativeOptions& rOptions, std::size_t Most,
                             const std::vector<Vec3>& rInside = {}) {
    tet_native_check(rPoints, rTriangles);

    std::vector<Vec3> points;
    std::vector<double> sizes;
    TetNativeLattice(tet_native_sources(rPoints, rTriangles), rOptions).Points(points, sizes);
    // These go before the lattice's, however close to the surface.
    points.insert(points.begin(), rInside.begin(), rInside.end());
    sizes.insert(sizes.begin(), rInside.size(), 0.0);
    // Now and then a point is stuck on the surface. Then again, with one more
    // point on each such edge and the lattice further from the surface. When not
    // even a mesh with split triangles comes of that, by splitting edges alone,
    // without the lattice, which always leaves room but takes many points.
    TetNativeRun out;
    TetPlc& plc = out.mPlc;
    std::vector<std::int32_t> stuck;
    bool found = false, untangled = false;
    TetPlc::Result& r_cells = out.mCells;
    for (int attempt = 0; attempt < kTetNativeAttempts; ++attempt) {
        const bool split = !found && attempt == kTetNativeUnfound;
        TetPlc made;
        progress_checkpoint(0.0, "tetrahedralize:surface");
        if (split)
            made.BuildBySplitting(rPoints, rTriangles);
        else
            made.Build(rPoints, rTriangles, stuck);
        progress_checkpoint(0.4, "tetrahedralize:interior");
        if (!split) {
            std::vector<double> clear = sizes;
            for (double& r_s : clear)
                r_s *= kTetNativeClearance * (1 << std::min(attempt, 2));
            made.InsertInterior(points, clear);
        }
        std::string trouble;
        try {
            made.Finish(!tet_native_keep);
        } catch (const std::runtime_error& error) {
            trouble = error.what();  // points left whose rounding turns a cell over
        }
        stuck.insert(stuck.end(), made.Stuck().begin(), made.Stuck().end());
        const std::int64_t left = made.GetCounts().mPointsLeft;
        const bool last = split || made.Stalled();  // splitting edges alone runs away then
        if (trouble.empty() && (!found || left < plc.GetCounts().mPointsLeft)) {
            plc = std::move(made);
            found = true;
        }
        if (found && (left == 0 || tet_native_keep || plc.Stalled()))
            break;
        if (!found && (last || left > kTetNativeHopeless)) {
            // One more attempt like this one gives no mesh either. But other cells,
            // around other points inside, may not be turned over.
            // NOLINTNEXTLINE(bugprone-use-after-move): `found` is set where it is moved
            r_cells = made.Take();
            if (tet_untangle(r_cells, rPoints.size()) == 0) {
                plc = std::move(made);
                untangled = true;
                break;
            }
            if (last)
                throw std::runtime_error(trouble);
            attempt = kTetNativeUnfound - 1;  // by splitting edges, next
            continue;
        }
        if (split)
            break;
    }
    if (!untangled)
        r_cells = plc.Take();
    tet_native_refuse_more(r_cells, rOptions);
    out.mMeshed = r_cells.mTets.size();
    if (Most > 0 && out.mMeshed > Most)
        throw std::length_error("what is left of the surface takes too many tetrahedra");
    for (const Vec3& r_x : r_cells.mPoints)
        for (const double x : r_x)
            out.mHash = HashUtils::Combine(out.mHash, std::bit_cast<std::uint64_t>(x));
    return out;
}

// Makes its tetrahedra better and clears the flat ones; when not @p Thorough only as far as
// that is quick.
void tet_native_finish(TetNativeRun& rRun, std::size_t NumPoints, const TetNativeOptions& rOptions,
                       bool Thorough = true) {
    progress_checkpoint(0.7, "tetrahedralize:optimize");
    if (rOptions.mOptimizeSteps <= 0)
        return;
    tet_native_optimize(rRun.mCells, rOptions.mOptimizeSteps);
    tet_native_refuse_more(rRun.mCells, rOptions);  // an edge taken out can leave more
    tet_native_clear(rRun.mCells, NumPoints, rOptions.mMaxCells, Thorough);
}

TetNativeRun tet_native_run(const std::vector<Vec3>& rPoints,
                            const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                            const TetNativeOptions& rOptions, std::size_t Most) {
    TetNativeRun out = tet_native_make(rPoints, rTriangles, rOptions, Most);
    tet_native_finish(out, rPoints.size(), rOptions);
    return out;
}

// Where flat tetrahedra are left that the surface does not force, puts caps on the
// triangles there (`tet_peel`), meshes what is left of the surface, and keeps that
// with the caps when it has fewer. @p rCounts then become that run's. Whether some may be
// left.
bool tet_native_peel(TetNativeRun& rRun, const std::vector<Vec3>& rPoints,
                     const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                     const TetNativeOptions& rOptions, TetPlc::Counts& rCounts) {
    TetPlc::Result& r_cells = rRun.mCells;
    const auto flat_of = [](const TetPlc::Result& rOf) {
        return tet_flat_cells(rOf.mPoints, rOf.mTets, rOf.mComponent, rOf.mTriangles);
    };
    const auto count = [](const std::vector<std::uint8_t>& rFlat) {
        return std::count(rFlat.begin(), rFlat.end(), std::uint8_t{1});
    };
    const std::vector<std::uint8_t> flat = flat_of(r_cells);
    auto fewest = count(flat);
    if (fewest == 0)
        return false;
    // Each triangle once, on the first of the points at one place, and wound with its
    // normal away from the inside where it has one side there alone.
    std::vector<std::array<std::int64_t, 3>> surface;
    std::vector<std::int64_t> parent;
    std::vector<std::array<std::int32_t, 2>> sides;  // behind, and before it
    for (std::size_t t = 0; t < rTriangles.size(); ++t) {
        if (rRun.mPlc.StandsFor(t).first != static_cast<std::int64_t>(t))
            continue;
        auto corners = rTriangles[t];
        for (std::int64_t& r_v : corners)
            r_v = rRun.mPlc.Canonical(static_cast<std::size_t>(r_v));
        auto [front, behind] = rRun.mPlc.Sides(t);
        if (behind == 0) {
            std::swap(corners[1], corners[2]);
            std::swap(front, behind);
        }
        surface.push_back(corners);
        parent.push_back(static_cast<std::int64_t>(t));
        sides.push_back({behind, front});
    }
    std::vector<std::uint8_t> wanted =
        tet_peel_wanted(r_cells.mPoints, r_cells.mTets, flat, surface);
    for (std::size_t t = 0; t < wanted.size(); ++t)
        if (sides[t][0] == 0 || sides[t][1] != 0)
            wanted[t] = 0;  // an interface stays whole for its other side
    const std::size_t most =
        kTetNativePeelMore +
        static_cast<std::size_t>(kTetNativePeelGrowth * static_cast<double>(rRun.mMeshed));
    std::vector<std::array<std::int64_t, 4>> caps;  // of the way before
    bool better = false, clean = false;
    const std::size_t ways =
        r_cells.mTets.size() > kTetNativePeelCells ? 1 : kTetNativePeels.size();
    for (std::size_t way = 0; way < ways && fewest > 0 && !clean; ++way) {
        progress_checkpoint(0.95, "tetrahedralize:optimize");
        TetPeel peel;
        if (!tet_peel(rPoints, surface, wanted, kTetNativePeels[way], peel) || peel.mCaps == caps)
            continue;
        caps = peel.mCaps;
        // Those given up as flat stay so; one that is only just flat may yet go.
        const auto given_up = std::count_if(caps.begin(), caps.end(), [&](const auto& rCap) {
            const auto at = [&](std::size_t K) -> const Vec3& {
                return peel.mPoints[static_cast<std::size_t>(rCap[K])];
            };
            return tet_min_dihedral(at(0), at(1), at(2), at(3)) < 0.1 * kTetFlatDeg;
        });
        if (given_up >= fewest)
            continue;
        TetNativeRun run;
        try {
            run = tet_native_run(peel.mPoints, peel.mTriangles, rOptions, most);
        } catch (const std::runtime_error&) {
            continue;  // no mesh this way
        } catch (const std::length_error&) {
            continue;
        }
        if (run.mPlc.GetCounts().mPointsLeft > 0)
            continue;
        // Its components by the numbers they have here.
        std::vector<std::int32_t> number(static_cast<std::size_t>(run.mPlc.NumComponents()), 0);
        bool fits = true;
        for (std::size_t t = 0; t < peel.mTriangles.size(); ++t) {
            if (peel.mSource[t] < 0)
                continue;
            const auto there = run.mPlc.Sides(t);
            const auto& r_here = sides[static_cast<std::size_t>(peel.mSource[t])];
            for (std::size_t k = 0; k < 2; ++k) {
                std::int32_t& r_n = number[static_cast<std::size_t>(there[1 - k])];
                fits = fits && (r_n == 0 || r_n == r_here[k]);
                r_n = r_here[k];
            }
        }
        TetPlc::Result& r_now = run.mCells;
        // Then the caps given up as flat are all that is left: other ways need as many.
        clean = count(flat_of(r_now)) == 0;
        for (std::int32_t& r_c : r_now.mComponent) {
            r_c = number[static_cast<std::size_t>(r_c)];
            fits = fits && r_c != 0;
        }
        if (!fits)
            continue;
        for (std::size_t c = 0; c < peel.mCaps.size(); ++c) {
            r_now.mTets.push_back(peel.mCaps[c]);
            r_now.mComponent.push_back(sides[static_cast<std::size_t>(peel.mCapOf[c])][0]);
        }
        r_now.mTriangles.clear();
        for (const std::int64_t t : parent) {
            r_now.mTriangles.push_back(rTriangles[static_cast<std::size_t>(t)]);
            for (std::int64_t& r_v : r_now.mTriangles.back())
                r_v = rRun.mPlc.Canonical(static_cast<std::size_t>(r_v));
        }
        r_now.mParent = parent;
        // The caps can go too now. What counts there is not the number alone.
        if (TetPlc::Result cleared = r_now; tet_unflatten(cleared, rPoints.size(), 1.0) &&
                                            count(flat_of(cleared)) < count(flat_of(r_now)))
            r_now = std::move(cleared);
        if (rOptions.mMaxCells > 0 &&
            static_cast<std::int64_t>(r_now.mTets.size()) > rOptions.mMaxCells)
            continue;
        const auto left = count(flat_of(r_now));
        if (left >= fewest)
            break;  // the other ways are much like this one
        fewest = left;
        rCounts = run.mPlc.GetCounts();
        r_cells = std::move(r_now);
        better = true;
    }
    if (better && !clean && fewest > 0)
        tet_native_clear(r_cells, rPoints.size(), rOptions.mMaxCells);
    return fewest > 0;
}

// The tetrahedra around the flat ones that `tet_native_renew` works on, with points of
// their own.
struct TetNativePart {
    std::vector<Vec3> mPoints;
    std::vector<std::int64_t> mWhole;  // of each point: which it is in the mesh
    std::vector<TetNativeCell> mTets;
    std::vector<std::size_t> mOld;  // of each tetrahedron: the same
    std::vector<std::int32_t> mComponent;
    std::vector<std::uint8_t> mFlat;
    std::vector<std::int64_t> mMates;
};

TetNativePart tet_native_part(const TetPlc::Result& rCells, const std::vector<std::uint8_t>& rFlat,
                              int Rings) {
    TetNativePart out;
    std::vector<std::uint8_t> in(rCells.mTets.size(), 0);
    for (std::size_t t = 0; t < in.size(); ++t)
        in[t] = rFlat[t] == 1 ? 1 : 0;
    tet_grow(rCells.mTets, rCells.mPoints.size(), Rings, in);
    std::vector<std::int64_t> local(rCells.mPoints.size(), -1);
    for (std::size_t t = 0; t < in.size(); ++t) {
        if (in[t] == 0)
            continue;
        TetNativeCell cell = rCells.mTets[t];
        for (std::int64_t& r_v : cell) {
            const auto v = static_cast<std::size_t>(r_v);
            if (local[v] < 0) {
                local[v] = static_cast<std::int64_t>(out.mPoints.size());
                out.mPoints.push_back(rCells.mPoints[v]);
                out.mWhole.push_back(r_v);
            }
            r_v = local[v];
        }
        out.mTets.push_back(cell);
        out.mOld.push_back(t);
        out.mComponent.push_back(rCells.mComponent[t]);
        out.mFlat.push_back(rFlat[t]);
    }
    out.mMates = tet_facet_mates(out.mTets, out.mPoints.size());
    for (std::size_t s = 0; s < out.mMates.size(); ++s)
        if (const std::int64_t o = out.mMates[s];
            o >= 0 && out.mComponent[static_cast<std::size_t>(o / 4)] != out.mComponent[s / 4])
            out.mMates[s] = -1;
    return out;
}

// What takes the place of some of a part's tetrahedra.
struct TetNativePatch {
    std::vector<std::size_t> mGone;  // of the part
    std::vector<Vec3> mPoints;       // first `mKept`'s, then new ones
    std::vector<std::int64_t> mKept;
    std::vector<TetNativeCell> mTets;
    std::size_t mFlat = 0;  // in it
    std::size_t mWas = 0;   // in what it replaces
};

std::size_t tet_native_flat(const std::vector<Vec3>& rPoints,
                            const std::vector<TetNativeCell>& rTets) {
    return static_cast<std::size_t>(
        std::count_if(rTets.begin(), rTets.end(), [&](const TetNativeCell& rT) {
            const auto at = [&](std::size_t K) -> const Vec3& {
                return rPoints[static_cast<std::size_t>(rT[K])];
            };
            return tet_min_dihedral(at(0), at(1), at(2), at(3)) < kTetFlatDeg;
        }));
}

double tet_native_volume(const std::vector<Vec3>& rPoints,
                         const std::vector<TetNativeCell>& rTets) {
    double sum = 0.0;
    for (const TetNativeCell& t : rTets)
        sum += tet_volume6(
            rPoints[static_cast<std::size_t>(t[0])], rPoints[static_cast<std::size_t>(t[1])],
            rPoints[static_cast<std::size_t>(t[2])], rPoints[static_cast<std::size_t>(t[3])]);
    return sum;
}

// The tetrahedra `rIn` as a patch to lift `One` in, `rStays` telling the points that do not
// move. `rWhole` gets the points it is of and `rCells` the tetrahedra.
TetLiftPatch tet_native_lift_patch(const TetPlc::Result& rCells, std::size_t One,
                                   const std::vector<std::uint8_t>& rIn,
                                   const std::vector<std::uint8_t>& rFlat,
                                   std::vector<std::uint8_t> Stays,
                                   std::vector<std::int64_t>& rWhole,
                                   std::vector<std::size_t>& rOnes) {
    for (std::size_t t = 0; t < rIn.size(); ++t)
        if (rIn[t] == 0)
            for (const std::int64_t v : rCells.mTets[t])
                Stays[static_cast<std::size_t>(v)] = 1;
    TetLiftPatch patch;
    std::vector<std::int64_t> local(rCells.mPoints.size(), -1);
    rWhole.clear();
    rOnes.clear();
    for (std::size_t t = 0; t < rIn.size(); ++t) {
        if (rIn[t] == 0)
            continue;
        TetNativeCell cell = rCells.mTets[t];
        for (std::int64_t& r_v : cell) {
            const auto v = static_cast<std::size_t>(r_v);
            if (local[v] < 0) {
                local[v] = static_cast<std::int64_t>(rWhole.size());
                rWhole.push_back(r_v);
                patch.mPoints.push_back(rCells.mPoints[v]);
                patch.mFree.push_back(Stays[v] == 0 ? 1 : 0);
            }
            r_v = local[v];
        }
        patch.mTets.push_back(cell);
        // Another flat one would hold this one down.
        patch.mCounts.push_back(rFlat[t] == 0 || t == One ? 1 : 0);
        rOnes.push_back(t);
    }
    return patch;
}

// Lifts the flat tetrahedra, one after another, by moving the points around each together
// (`tet_lift`), where that leaves fewer of them; with `pForced` not those that are 2 in it.
// The first `NumKept` points stay, and so do those of the triangles. Returns whether
// anything moved.
bool tet_native_lift(TetPlc::Result& rCells, std::size_t NumKept,
                     const std::vector<std::uint8_t>* pForced = nullptr) {
    const std::size_t n = rCells.mTets.size();
    const auto is_flat = [](const std::vector<Vec3>& rX, const TetNativeCell& rT) {
        return tet_min_dihedral(rX[static_cast<std::size_t>(rT[0])],
                                rX[static_cast<std::size_t>(rT[1])],
                                rX[static_cast<std::size_t>(rT[2])],
                                rX[static_cast<std::size_t>(rT[3])]) < kTetFlatDeg;
    };
    std::vector<std::uint8_t> flat(n, 0);
    parallel_for(
        n, [&](std::size_t t) { flat[t] = is_flat(rCells.mPoints, rCells.mTets[t]) ? 1 : 0; });
    if (std::count(flat.begin(), flat.end(), std::uint8_t{1}) == 0)
        return false;
    std::vector<std::uint8_t> stays(rCells.mPoints.size(), 0);
    std::fill(stays.begin(), stays.begin() + static_cast<std::ptrdiff_t>(NumKept), std::uint8_t{1});
    for (const auto& r_t : rCells.mTriangles)
        for (const std::int64_t v : r_t)
            stays[static_cast<std::size_t>(v)] = 1;
    std::int64_t work = kTetNativeLiftsWork;
    // Whether one is left flat, better, with this many rings around it.
    enum class Lift { Done, No, TooLarge };
    const auto lift = [&](std::size_t One, int Rings) {
        std::vector<std::uint8_t> in(n, 0);
        in[One] = 1;
        tet_grow(rCells.mTets, rCells.mPoints.size(), Rings, in);
        if (std::count(in.begin(), in.end(), std::uint8_t{1}) > kTetNativeLiftCells)
            return Lift::TooLarge;
        std::vector<std::int64_t> whole;
        std::vector<std::size_t> cells;
        TetLiftPatch patch = tet_native_lift_patch(rCells, One, in, flat, stays, whole, cells);
        std::int64_t left = std::min(work, kTetNativeLiftWork);
        work -= left;
        tet_lift(patch, kTetNativeLiftDeg, kTetNativeLiftSteps, left);
        work += left;
        std::vector<std::uint8_t> now;
        std::size_t before = 0;
        for (std::size_t c = 0; c < cells.size(); ++c) {
            now.push_back(is_flat(patch.mPoints, patch.mTets[c]) ? 1 : 0);
            before += flat[cells[c]];
        }
        if (static_cast<std::size_t>(std::count(now.begin(), now.end(), std::uint8_t{1})) >= before)
            return Lift::No;
        for (std::size_t v = 0; v < whole.size(); ++v)
            rCells.mPoints[static_cast<std::size_t>(whole[v])] = patch.mPoints[v];
        for (std::size_t c = 0; c < cells.size(); ++c)
            flat[cells[c]] = now[c];
        return Lift::Done;
    };
    bool any = false;
    for (std::size_t one = 0; one < n; ++one)
        for (const int rings : kTetNativeLiftRings) {
            const TetNativeCell& r_t = rCells.mTets[one];
            if (flat[one] == 0 || (pForced != nullptr && (*pForced)[one] == 2) ||
                std::all_of(r_t.begin(), r_t.end(), [&](std::int64_t V) {
                    return stays[static_cast<std::size_t>(V)] != 0;
                }))
                break;
            const Lift how = lift(one, rings);
            any = any || how == Lift::Done;
            if (how != Lift::No)
                break;
        }
    return any;
}

// A few points in the tetrahedra `rIn`.
std::vector<Vec3> tet_native_draw(const TetNativePart& rPart, const std::vector<std::size_t>& rIn,
                                  SplitMix64& rRandom) {
    const auto below = [&](std::size_t N) {
        return std::min(N - 1,
                        static_cast<std::size_t>(rRandom.NextUnit() * static_cast<double>(N)));
    };
    std::vector<Vec3> out(1 + below(kTetNativeRenewPoints));
    for (Vec3& r_x : out) {
        const TetNativeCell& r_t = rPart.mTets[rIn[below(rIn.size())]];
        // Even over the tetrahedron.
        std::array<double, 4> weight{};
        double sum = 0.0;
        for (double& r_w : weight) {
            r_w = -std::log(1.0 - rRandom.NextUnit());
            sum += r_w;
        }
        r_x = {};
        for (std::size_t k = 0; k < 4 && sum > 0.0; ++k)
            r_x = vec3_add(
                r_x, vec3_scale(rPart.mPoints[static_cast<std::size_t>(r_t[k])], weight[k] / sum));
    }
    return out;
}

// A mesh of a piece that is not cleared thoroughly yet.
struct TetNativeTry {
    TetNativePatch mPiece;  // but for its new points and tetrahedra
    TetPlc::Result mCells;
    std::size_t mNumGiven = 0;  // the first points: its boundary's
    std::int64_t mMaxCells = 0;
};

// What is around flat tetrahedra, to be meshed anew.
struct TetNativePiece {
    TetNativePatch mPiece;      // but for its new points and tetrahedra
    std::vector<Vec3> mPoints;  // of what bounds it, wound with the normal away from it
    std::vector<std::array<std::int64_t, 3>> mTriangles;
    std::vector<std::size_t> mUnder;  // the triangles of the surface that are flat ones' too
    double mVolume = 0.0;
    TetNativeOptions mOptions;
};

TetNativePiece tet_native_piece(const TetNativePart& rPart, const std::vector<std::size_t>& rGroup,
                                const TetNativeOptions& rOptions) {
    std::vector<std::uint8_t> in(rPart.mTets.size(), 0);
    for (const std::size_t t : rGroup)
        in[t] = 1;
    tet_grow(rPart.mTets, rPart.mPoints.size(), kTetNativeRenewRings, in);
    TetNativePiece out;
    TetNativePatch& r_piece = out.mPiece;
    std::vector<TetNativeCell> old;
    for (std::size_t t = 0; t < in.size(); ++t) {
        in[t] = in[t] != 0 && rPart.mComponent[t] == rPart.mComponent[rGroup[0]] ? 1 : 0;
        if (in[t] == 0)
            continue;
        r_piece.mGone.push_back(t);
        old.push_back(rPart.mTets[t]);
        r_piece.mWas += rPart.mFlat[t] != 0 ? 1U : 0U;
    }
    std::vector<std::int64_t> local(rPart.mPoints.size(), -1);
    for (const std::size_t t : r_piece.mGone)
        for (std::size_t k = 0; k < 4; ++k) {
            const std::int64_t mate = rPart.mMates[4 * t + k];
            if (mate >= 0 && in[static_cast<std::size_t>(mate / 4)] != 0)
                continue;
            if (mate < 0 && std::find(rGroup.begin(), rGroup.end(), t) != rGroup.end())
                out.mUnder.push_back(out.mTriangles.size());
            std::array<std::int64_t, 3> f{};
            for (std::size_t c = 0; c < 3; ++c) {
                const std::int64_t v = rPart.mTets[t][kTetFacetCorners[k][c]];
                std::int64_t& r_l = local[static_cast<std::size_t>(v)];
                if (r_l < 0) {
                    r_l = static_cast<std::int64_t>(out.mPoints.size());
                    out.mPoints.push_back(rPart.mPoints[static_cast<std::size_t>(v)]);
                    r_piece.mKept.push_back(v);
                }
                f[c] = r_l;
            }
            out.mTriangles.push_back(f);
        }
    out.mVolume = tet_native_volume(rPart.mPoints, old);
    out.mOptions = rOptions;
    out.mOptions.mSplitSurface = false;
    out.mOptions.mGrading = kTetNativeRenewGrading;
    out.mOptions.mMaxCells =
        static_cast<std::int64_t>(kTetNativeRenewGrowth * old.size() + kTetNativeRenewMore);
    return out;
}

// Meshes a piece, with a cap on triangle `Of` when there is a top for it, and around the
// points `rInside`; without tetrahedra when that comes to nothing.
TetNativeTry tet_native_renew_try(const TetNativePiece& rPiece, const Vec3* pTop, std::size_t Of,
                                  const std::vector<Vec3>& rInside) {
    TetNativeTry now;
    std::vector<Vec3> x = rPiece.mPoints;
    std::vector<std::array<std::int64_t, 3>> f = rPiece.mTriangles;
    std::vector<TetNativeCell> caps;
    if (pTop != nullptr) {
        const auto top = static_cast<std::int64_t>(x.size());
        const std::array<std::int64_t, 3> base = f[Of];
        x.push_back(*pTop);
        f[Of] = {base[0], base[1], top};
        f.push_back({base[1], base[2], top});
        f.push_back({base[2], base[0], top});
        caps.push_back({base[0], base[2], base[1], top});
    }
    TetNativeRun run;
    try {
        run = tet_native_make(x, f, rPiece.mOptions, 0, rInside);
        tet_native_finish(run, x.size(), rPiece.mOptions, false);
    } catch (const std::runtime_error&) {
        return now;  // no mesh this way
    } catch (const std::length_error&) {
        return now;
    }
    // A piece that goes around something could be meshed with it.
    const double filled =
        tet_native_volume(run.mCells.mPoints, run.mCells.mTets) + tet_native_volume(x, caps);
    if (run.mPlc.GetCounts().mPointsLeft > 0 ||
        !(std::fabs(filled - rPiece.mVolume) <= 1e-9 * rPiece.mVolume))
        return now;
    now.mCells = std::move(run.mCells);
    // From here on the cap is one of them, and its top a point like any other inside.
    now.mCells.mTets.insert(now.mCells.mTets.end(), caps.begin(), caps.end());
    now.mCells.mComponent.assign(now.mCells.mTets.size(), 1);
    now.mCells.mTriangles = rPiece.mTriangles;
    now.mCells.mParent.clear();
    now.mNumGiven = rPiece.mPoints.size();
    now.mMaxCells = rPiece.mOptions.mMaxCells;
    tet_native_lift(now.mCells, now.mNumGiven);
    now.mPiece = rPiece.mPiece;
    now.mPiece.mFlat = tet_native_flat(now.mCells.mPoints, now.mCells.mTets);
    return now;
}

// Does `rDo` for 0, 1 and so on below `N`, several at a time where there are threads, and
// hands what each returns to `rTake` in that order until that says no more. What was done
// beyond is thrown away, so it comes to the same as one after another.
template <class TDo, class TTake>
void tet_native_ahead(std::size_t N, const TDo& rDo, const TTake& rTake) {
    // What is done has loops in parallel itself, which every backend but Kokkos lets it.
    const bool nests = std::string_view(parallel_backend_name()) != "kokkos";
    const std::size_t together = nests ? parallel_workers() : 1;
    for (std::size_t from = 0; from < N; from += together) {
        progress_checkpoint(0.97, "tetrahedralize:optimize");
        std::vector<decltype(rDo(from))> done(std::min(together, N - from));
        parallel_for(
            done.size(),
            [&](std::size_t K) {
                const ParallelOneWorker one;
                done[K] = rDo(from + K);
            },
            1);
        for (std::size_t k = 0; k < done.size(); ++k)
            if (!rTake(std::move(done[k])))
                return;
    }
}

// The mesh with the fewest flat tetrahedra for a group's surroundings; `mGone` is empty
// when none has fewer than there are.
TetNativePatch tet_native_renew_group(const TetNativePart& rPart,
                                      const std::vector<std::size_t>& rGroup,
                                      const TetNativeOptions& rOptions) {
    const TetNativePiece piece = tet_native_piece(rPart, rGroup, rOptions);
    const std::size_t old = piece.mPiece.mGone.size();
    if (old > kTetNativeRenewCells || 2 * piece.mPiece.mWas > old)
        return {};
    std::vector<std::pair<std::size_t, Vec3>> tops;
    for (const std::size_t t : piece.mUnder)
        for (const Vec3& r_top :
             tet_cap_tops(piece.mPoints, piece.mTriangles, t, kTetNativeRenewCaps))
            tops.emplace_back(t, r_top);
    // Always the same draws.
    SplitMix64 random(1);
    std::vector<std::vector<Vec3>> inside(kTetNativeRenewTries);
    for (std::vector<Vec3>& r_x : inside)
        r_x = tet_native_draw(rPart, piece.mPiece.mGone, random);
    std::vector<TetNativeTry> tries;  // those with the fewest flat ones, first the best
    std::size_t made = 0;
    tet_native_ahead(
        inside.size(),
        [&](std::size_t K) {
            const bool capped = K % 2 == 1 && !tops.empty();
            const auto [of, top] =
                capped ? tops[K / 2 % tops.size()] : std::pair<std::size_t, Vec3>{};
            return tet_native_renew_try(piece, capped ? &top : nullptr, of, inside[K]);
        },
        [&](TetNativeTry&& rTry) {
            const std::size_t size = rTry.mCells.mTets.size();
            made += size > 0 ? size : old;
            if (size > 0) {
                const auto at =
                    std::upper_bound(tries.begin(), tries.end(), rTry,
                                     [](const TetNativeTry& rA, const TetNativeTry& rB) {
                                         return rA.mPiece.mFlat < rB.mPiece.mFlat;
                                     });
                tries.insert(at, std::move(rTry));
                if (tries.size() > kTetNativeRenewBest)
                    tries.pop_back();
            }
            return made < kTetNativeRenewWork &&
                   (tries.empty() || tries[0].mPiece.mFlat + rGroup.size() > piece.mPiece.mWas);
        });
    TetNativePatch best;
    tet_native_ahead(
        tries.size(),
        [&](std::size_t K) {
            TetNativeTry& r_try = tries[K];
            TetPlc::Result& r_cells = r_try.mCells;
            for (int k = 0; k < kTetNativeLifts; ++k) {
                tet_native_clear(r_cells, r_try.mNumGiven, r_try.mMaxCells);
                if (!tet_native_lift(r_cells, r_try.mNumGiven))
                    break;
            }
            r_try.mPiece.mFlat = tet_native_flat(r_cells.mPoints, r_cells.mTets);
            r_try.mPiece.mPoints = std::move(r_cells.mPoints);
            r_try.mPiece.mTets = std::move(r_cells.mTets);
            return std::move(r_try.mPiece);
        },
        [&](TetNativePatch&& rNow) {
            if (rNow.mFlat + best.mWas < rNow.mWas + best.mFlat)
                best = std::move(rNow);
            return best.mWas - best.mFlat < rGroup.size();
        });
    return best;
}

}  // namespace

bool tet_native_renew(TetPlc::Result& rCells, std::size_t NumKept,
                      const TetNativeOptions& rOptions) {
    const auto flat_of = [&]() {
        std::vector<std::uint8_t> out =
            tet_flat_cells(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles);
        tet_flat_forced(rCells.mPoints, rCells.mTets, rCells.mComponent, rCells.mTriangles, NumKept,
                        out);
        return out;
    };
    std::vector<std::uint8_t> flat = flat_of();
    bool any = false;
    if (const auto left = std::count(flat.begin(), flat.end(), std::uint8_t{1});
        left > 0 && left <= kTetNativeLiftMost && tet_native_lift(rCells, NumKept, &flat)) {
        any = true;
        flat = flat_of();
    }
    // Of each tetrahedron: the round it was made in. A group is tried again only when
    // something around it is new.
    std::vector<int> born(rCells.mTets.size(), 0);
    for (int round = 0; round < kTetNativeRenewRounds; ++round) {
        if (std::count(flat.begin(), flat.end(), std::uint8_t{1}) == 0)
            break;
        progress_checkpoint(0.97, "tetrahedralize:optimize");
        const TetNativePart part = tet_native_part(rCells, flat, kTetNativeRenewRings);
        std::vector<std::vector<std::size_t>> groups;
        std::vector<std::uint8_t> seen(part.mTets.size(), 0);
        for (std::size_t t = 0; t < seen.size(); ++t) {
            if (part.mFlat[t] != 1 || seen[t] != 0)
                continue;
            std::vector<std::size_t> group{t};
            seen[t] = 1;
            for (std::size_t i = 0; i < group.size(); ++i)
                for (std::size_t k = 0; k < 4; ++k)
                    if (const std::int64_t mate = part.mMates[4 * group[i] + k]; mate >= 0) {
                        const auto u = static_cast<std::size_t>(mate / 4);
                        if (part.mFlat[u] == 1 && seen[u] == 0) {
                            seen[u] = 1;
                            group.push_back(u);
                        }
                    }
            std::vector<std::uint8_t> in(part.mTets.size(), 0);
            for (const std::size_t u : group)
                in[u] = 1;
            tet_grow(part.mTets, part.mPoints.size(), kTetNativeRenewRings, in);
            bool fresh = round == 0;
            for (std::size_t u = 0; u < in.size() && !fresh; ++u)
                fresh = in[u] != 0 && born[part.mOld[u]] == round;
            if (fresh)
                groups.push_back(std::move(group));
        }
        if (groups.size() > kTetNativeRenewGroups)
            break;
        std::vector<TetNativePatch> patches(groups.size());
        for (std::size_t g = 0; g < groups.size(); ++g)
            patches[g] = tet_native_renew_group(part, groups[g], rOptions);

        std::vector<std::uint8_t> gone(rCells.mTets.size(), 0);
        std::vector<TetNativeCell> made;
        std::vector<std::int32_t> components;
        std::size_t total = rCells.mTets.size();
        for (const TetNativePatch& r_patch : patches) {
            const std::size_t then = total + r_patch.mTets.size() - r_patch.mGone.size();
            if (r_patch.mGone.empty() ||
                (rOptions.mMaxCells > 0 && then > static_cast<std::size_t>(rOptions.mMaxCells)) ||
                std::any_of(r_patch.mGone.begin(), r_patch.mGone.end(),
                            [&](std::size_t T) { return gone[part.mOld[T]] != 0; }))
                continue;  // none, too many, or another one was there first
            total = then;
            for (const std::size_t t : r_patch.mGone)
                gone[part.mOld[t]] = 1;
            const auto first = static_cast<std::int64_t>(rCells.mPoints.size());
            const auto kept = static_cast<std::int64_t>(r_patch.mKept.size());
            rCells.mPoints.insert(rCells.mPoints.end(), r_patch.mPoints.begin() + kept,
                                  r_patch.mPoints.end());
            for (TetNativeCell t : r_patch.mTets) {
                for (std::int64_t& r_v : t)
                    r_v = r_v < kept ? part.mWhole[static_cast<std::size_t>(
                                           r_patch.mKept[static_cast<std::size_t>(r_v)])]
                                     : first + r_v - kept;
                made.push_back(t);
                components.push_back(part.mComponent[r_patch.mGone[0]]);
            }
        }
        if (made.empty())
            break;
        any = true;
        std::size_t left = 0;
        for (std::size_t t = 0; t < gone.size(); ++t)
            if (gone[t] == 0) {
                rCells.mTets[left] = rCells.mTets[t];
                rCells.mComponent[left] = rCells.mComponent[t];
                born[left++] = born[t];
            }
        rCells.mTets.resize(left);
        rCells.mComponent.resize(left);
        born.resize(left);
        rCells.mTets.insert(rCells.mTets.end(), made.begin(), made.end());
        rCells.mComponent.insert(rCells.mComponent.end(), components.begin(), components.end());
        born.resize(rCells.mTets.size(), round + 1);
        flat = flat_of();
    }
    if (any)
        tet_drop_unused(rCells, NumKept);
    return any;
}

void tet_native_keep_edge_points(bool Keep) {
    tet_native_keep = Keep;
}

namespace {

// Where flat tetrahedra are left in a small mesh that the surface does not force, meshes
// it all with other gradings, and keeps the one with the fewest. Whether some may be left.
bool tet_native_again(TetNativeRun& rRun, const std::vector<Vec3>& rPoints,
                      const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                      const TetNativeOptions& rOptions, TetPlc::Counts& rCounts) {
    const auto left_of = [&](const TetPlc::Result& rOf) {
        std::vector<std::uint8_t> flat =
            tet_flat_cells(rOf.mPoints, rOf.mTets, rOf.mComponent, rOf.mTriangles);
        tet_flat_forced(rOf.mPoints, rOf.mTets, rOf.mComponent, rOf.mTriangles, rPoints.size(),
                        flat);
        return std::count(flat.begin(), flat.end(), std::uint8_t{1});
    };
    if (rRun.mCells.mTets.size() > kTetNativeAgainCells || !(rOptions.mGrading > 0.0))
        return true;
    auto fewest = left_of(rRun.mCells);
    for (std::size_t k = 0; k < kTetNativeAgain.size() && fewest > 0; ++k) {
        progress_checkpoint(0.96, "tetrahedralize:optimize");
        TetNativeOptions options = rOptions;
        options.mGrading *= kTetNativeAgain[k];
        TetNativeRun run;
        try {
            run = tet_native_make(rPoints, rTriangles, options, 0);
            if (run.mHash == rRun.mHash)
                continue;  // a thin one may have no room for the points that differ
            tet_native_finish(run, rPoints.size(), options);
        } catch (const std::runtime_error&) {
            continue;  // no mesh this way
        } catch (const std::length_error&) {
            continue;
        }
        const auto left = left_of(run.mCells);
        if (left >= fewest || run.mPlc.GetCounts().mPointsLeft > rCounts.mPointsLeft)
            break;
        fewest = left;
        rCounts = run.mPlc.GetCounts();
        rRun = std::move(run);
    }
    return fewest > 0;
}

}  // namespace

TetNativeResult tet_native_mesh(const std::vector<Vec3>& rPoints,
                                const std::vector<std::array<std::int64_t, 3>>& rTriangles,
                                const TetNativeOptions& rOptions) {
    // The points that the triangles use, in their order.
    std::vector<std::int64_t> index(rPoints.size(), -1), used;
    for (const auto& r_t : rTriangles)
        for (const std::int64_t v : r_t)
            index[static_cast<std::size_t>(v)] = 0;
    std::vector<Vec3> x;
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        if (index[i] == 0) {
            index[i] = static_cast<std::int64_t>(used.size());
            used.push_back(static_cast<std::int64_t>(i));
            x.push_back(rPoints[i]);
        }
    std::vector<std::array<std::int64_t, 3>> triangles = rTriangles;
    for (auto& r_t : triangles)
        for (std::int64_t& r_v : r_t)
            r_v = index[static_cast<std::size_t>(r_v)];

    TetNativeRun run = tet_native_run(x, triangles, rOptions, 0);
    const TetPlc& plc = run.mPlc;
    TetNativeResult out;
    out.mCounts = plc.GetCounts();
    if (rOptions.mOptimizeSteps > 0 && !tet_native_keep) {
        if (tet_native_peel(run, x, triangles, rOptions, out.mCounts) &&
            tet_native_again(run, x, triangles, rOptions, out.mCounts))
            tet_native_renew(run.mCells, x.size(), rOptions);
    }
    out.mCells = std::move(run.mCells);
    TetPlc::Result& r_cells = out.mCells;
    const auto limit = static_cast<std::size_t>(std::max<std::int64_t>(rOptions.mMaxCells, 0));
    if (rOptions.mSplitSurface) {
        out.mCounts.mPointsLeft += tet_split_surface(r_cells, used.size(), limit);
        // Another surface: what it forces no longer may go now.
        if (rOptions.mOptimizeSteps > 0 && !tet_native_keep)
            tet_native_renew(r_cells, used.size(), rOptions);
    }
    if (rOptions.mOptimizeSteps > 0 && !tet_native_keep) {
        progress_checkpoint(0.98, "tetrahedralize:optimize");
        tet_raise_angles(r_cells, used.size(), limit);
    }

    for (std::size_t t = 0; t < triangles.size(); ++t) {
        out.mSides.push_back(plc.Sides(t));
        out.mStandsFor.push_back(plc.StandsFor(t));
    }
    // Back to all the points: the input's first, then the new ones.
    const std::size_t n = used.size();
    const auto whole = [&](std::int64_t V) {
        const auto v = static_cast<std::size_t>(V);
        return v < n ? used[v] : static_cast<std::int64_t>(rPoints.size() + v - n);
    };
    for (std::size_t i = 0; i < rPoints.size(); ++i)
        out.mCanonical.push_back(index[i] < 0
                                     ? static_cast<std::int64_t>(i)
                                     : whole(plc.Canonical(static_cast<std::size_t>(index[i]))));
    std::vector<Vec3> all = rPoints;
    all.insert(all.end(), r_cells.mPoints.begin() + static_cast<std::ptrdiff_t>(n),
               r_cells.mPoints.end());
    r_cells.mPoints = std::move(all);
    for (auto& r_t : r_cells.mTets)
        for (std::int64_t& r_v : r_t)
            r_v = whole(r_v);
    for (auto& r_t : r_cells.mTriangles)
        for (std::int64_t& r_v : r_t)
            r_v = whole(r_v);
    return out;
}

}  // namespace meshioplusplus::detail
