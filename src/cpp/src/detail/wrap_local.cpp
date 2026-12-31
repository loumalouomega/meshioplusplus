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
// Rebuilding a surface round its defects. See wrap_local.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"

// Project includes (private, not installed)
#include "boundary_loops.hpp"
#include "bounding_box_utils.hpp"
#include "edge_use_table.hpp"
#include "exact_weld.hpp"
#include "geometry_utils.hpp"
#include "hole_fill.hpp"
#include "loop_strip.hpp"
#include "repair_chain.hpp"
#include "surface_edit.hpp"
#include "surface_intersections.hpp"
#include "surface_topology.hpp"
#include "union_find.hpp"
#include "wrap_local.hpp"

namespace meshioplusplus::detail {

namespace {

using WlcTri = std::array<std::int64_t, 3>;

constexpr const char* kWlcPrefix = "meshio++: wrap: ";
/// Rounds at most, and how many of them may fail; after one that did, the next takes one
/// more ring.
constexpr int kWlcRounds = 8;
constexpr int kWlcFailures = 3;
/// The longest hole left between the new faces and the old ones that is filled.
constexpr std::int64_t kWlcMaxHoleEdges = 200;
/// New faces keep this far from the cells that stay, in lattice cells, so that the
/// strip between has room.
constexpr double kWlcRoom = 0.35;
/// The same in lengths of the edges of the cells that stay.
constexpr double kWlcRoomBesideEdge = 0.35;
/// Points this close to where the new faces are cut off lie on the cut, in lattice cells.
constexpr double kWlcSnap = 0.1;
/// How much longer the borders of the holes that stay open may become in a round.
constexpr double kWlcLonger = 1.1;
/// The two sides of a face are looked at this far from it, in lattice cells.
constexpr double kWlcBeside = 0.01;
/// The farthest apart, on average, that two borders joined by a strip may be: in lattice
/// cells, or in edges of the kept one if longer. On 160 pairs of boxes, borders that belong
/// together were at most 0.8 apart and others at least 1.2.
constexpr double kWlcReach = 1.0;
/// The widest border without a counterpart that is closed with a flat patch, in the same
/// measure. A wider one is a sign that the wrap runs elsewhere there.
constexpr double kWlcPatch = 4.0;

std::size_t wlc_at(std::int64_t I) {
    return static_cast<std::size_t>(I);
}

// What is wrong with a surface that this can mend, as places in its topology.
struct WlcDefects {
    std::vector<std::uint8_t> mFace;  // per topology face: it has or touches a defect
    std::vector<std::uint8_t> mOpen;  // per point: on a hole that stays open
    CellPairs mPairs;
    std::int64_t mCount = 0;
    std::int64_t mWide = 0;    // holes too wide to close
    double mWideLength = 0.0;  // of their borders
};

// Two bodies that cross along edges of both have no pair of cells that cross there, so a
// seam can come in pieces. Follow such edges, shared by position, from the cells marked.
void wlc_follow_seams(const SurfaceEdit& rEdit, const SurfaceTopology& rTop,
                      std::vector<std::uint8_t>& rFace) {
    std::vector<double> xyz;
    xyz.reserve(3 * rEdit.NumPoints());
    for (std::size_t p = 0; p < rEdit.NumPoints(); ++p)
        for (const double x : rEdit.Point(static_cast<std::int64_t>(p)))
            xyz.push_back(x);
    const ExactWeld weld = exact_weld(xyz.data(), rEdit.NumPoints(), 3, ExactWeldMode::Values);
    if (weld.NumIds() == rEdit.NumPoints())
        return;
    const auto at = [&](std::int64_t Slot) { return weld.mIdOfRow[wlc_at(rTop.Node(Slot))]; };
    EdgeUseTable<std::int64_t> table;
    std::vector<std::uint8_t> marked(weld.NumIds(), 0);
    for (std::size_t f = 0; f < rTop.NumFaces(); ++f)
        for (std::int64_t s = rTop.mFaces.mStart[f]; s < rTop.mFaces.mStart[f + 1]; ++s) {
            table.Add(at(s), at(rTop.Next(s)), static_cast<std::int64_t>(f));
            if (rFace[f])
                marked[wlc_at(at(s))] = 1;
        }
    table.Build();
    // The points of each seam as one set, and whether a marked cell is at it.
    UnionFind<std::size_t> seams(weld.NumIds());
    for (std::size_t e = 0; e < table.NumEdges(); ++e)
        if (table.Count(e) > 2)
            seams.Unite(wlc_at(table.Lo(e)), wlc_at(table.Hi(e)));
    for (std::size_t p = 0; p < marked.size(); ++p)
        if (marked[p])
            marked[seams.Find(p)] = 1;
    for (std::size_t e = 0; e < table.NumEdges(); ++e)
        if (table.Count(e) > 2 && marked[seams.Find(wlc_at(table.Lo(e)))])
            for (std::size_t k = 0; k < table.Count(e); ++k)
                rFace[wlc_at(table.At(e, k).mFace)] = 1;
}

// Holes that stay open are no defects.
WlcDefects wlc_defects(const Mesh& rMesh, const SurfaceEdit& rEdit, const SurfaceTopology& rTop,
                       const WrapOptions& rOptions, double Unit) {
    WlcDefects out;
    out.mFace.assign(rTop.NumFaces(), 0);
    out.mOpen.assign(rEdit.NumPoints(), 0);
    const KeptBoundaries kept = kept_boundaries(rMesh, rOptions.mKeepBoundaries, "wrap");
    std::vector<std::uint8_t> open_edge(rTop.NumEdges(), 0);
    for (const BoundaryLoop& r_loop : trace_boundary_loops(rTop).mSimple) {
        std::vector<Vec3> xyz;
        xyz.reserve(r_loop.mPoints.size());
        for (const std::int64_t v : r_loop.mPoints)
            xyz.push_back(rEdit.Point(v));
        const bool wide = rOptions.mMaxHoleSize > 0.0 &&
                          BoundingBoxUtils::Diagonal(BoundingBoxUtils::FromPoints(xyz)) >
                              rOptions.mMaxHoleSize * Unit;
        const bool stays = is_kept_boundary(kept, r_loop);
        if (!wide && !stays)
            continue;
        if (!stays) {
            ++out.mWide;
            for (std::size_t k = 0; k < xyz.size(); ++k)
                out.mWideLength += vec3_norm(vec3_sub(xyz[k], xyz[(k + 1) % xyz.size()]));
        }
        for (const std::int64_t s : r_loop.mSlots)
            open_edge[wlc_at(rTop.mEdgeOf[wlc_at(s)])] = 1;
        for (const std::int64_t v : r_loop.mPoints)
            out.mOpen[wlc_at(v)] = 1;
    }
    for (std::size_t e = 0; e < rTop.NumEdges(); ++e) {
        const std::size_t uses = rTop.mEdges.Size(e);
        if (uses == 2 || open_edge[e])
            continue;
        ++out.mCount;
        for (std::size_t k = 0; k < uses; ++k)
            out.mFace[wlc_at(rTop.mFaceOf[wlc_at(rTop.Use(e, k))])] = 1;
    }
    out.mCount += std::count_if(rTop.mNumFans.begin(), rTop.mNumFans.end(),
                                [](auto Fans) { return Fans > 1; });
    out.mPairs = intersecting_surface_cells(rMesh);
    out.mCount += static_cast<std::int64_t>(out.mPairs.size());
    std::vector<std::int64_t> cells;
    for (const auto& [a, b] : out.mPairs) {
        cells.push_back(a);
        cells.push_back(b);
    }
    std::sort(cells.begin(), cells.end());
    for (std::size_t f = 0; f < rTop.NumFaces(); ++f) {
        if (std::binary_search(cells.begin(), cells.end(), rEdit.CellOf(rTop.mFaces.mCell[f])))
            out.mFace[f] = 1;
        for (std::int64_t s = rTop.mFaces.mStart[f]; s < rTop.mFaces.mStart[f + 1]; ++s)
            if (rTop.mNumFans[wlc_at(rTop.Node(s))] > 1)
                out.mFace[f] = 1;
    }
    if (!out.mPairs.empty())
        wlc_follow_seams(rEdit, rTop, out.mFace);
    return out;
}

// A border loop of the kept surface or of the new part, and the place it belongs to.
struct WlcLoop {
    std::vector<std::int64_t> mPoints;  // of the edit, or of the wrap
    std::vector<Vec3> mXyz;
    std::int64_t mPart = -1;  // of a new part: its component
};

struct WlcPlace {
    std::vector<std::int64_t> mFaces;  // the faces taken out: topology faces
    std::vector<WlcLoop> mKept, mNew;
    std::vector<std::int64_t> mTris;  // of the wrap
    bool mFails = false;
};

double wlc_distance(const WlcLoop& rFrom, const WlcLoop& rTo) {
    double sum = 0.0;
    for (const Vec3& r_p : rFrom.mXyz) {
        double least = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < rTo.mXyz.size(); ++k) {
            const Vec3& r_a = rTo.mXyz[k];
            const Vec3 edge = vec3_sub(rTo.mXyz[(k + 1) % rTo.mXyz.size()], r_a);
            const double len = vec3_norm_sq(edge);
            const double t =
                len > 0.0 ? std::clamp(vec3_dot(vec3_sub(r_p, r_a), edge) / len, 0.0, 1.0) : 0.0;
            least =
                std::min(least, vec3_norm_sq(vec3_sub(r_p, vec3_add(r_a, vec3_scale(edge, t)))));
        }
        sum += std::sqrt(least);
    }
    return sum / static_cast<double>(rFrom.mXyz.size());
}

class WlcRound {
public:
    WlcRound(const Mesh& rMesh, const WrapOptions& rOptions, const ImplicitOptions& rEngine,
             double Unit, int Rings)
        : mrOptions(rOptions),
          mrEngine(rEngine),
          mRings(Rings),
          mInput(rMesh, kWlcPrefix),
          mEdit(rMesh, "wrap", SurfaceFaces::AsStored),
          mTop(build_surface_topology(mEdit.Rings(), mEdit.NumPoints())),
          mDefects(wlc_defects(rMesh, mEdit, mTop, rOptions, Unit)) {}

    std::int64_t NumDefects() const { return mDefects.mCount; }
    std::int64_t NumWideHoles() const { return mDefects.mWide; }

    /// Whether this is @p rFrom with fewer defects. A hole that was cut and not closed
    /// may be too wide to be one, so there must be no more of these, nor longer ones.
    bool Improves(const WlcRound& rFrom) const {
        return mDefects.mCount < rFrom.mDefects.mCount && mDefects.mWide <= rFrom.mDefects.mWide &&
               mDefects.mWideLength <= kWlcLonger * rFrom.mDefects.mWideLength;
    }
    /// The cells with defects, by their ids in the mesh.
    std::vector<std::int64_t> Cells() const {
        std::vector<std::int64_t> out;
        for (std::size_t f = 0; f < mTop.NumFaces(); ++f)
            if (mDefects.mFace[f])
                out.push_back(mEdit.CellOf(mTop.mFaces.mCell[f]));
        std::sort(out.begin(), out.end());
        return out;
    }

    /// How many places the defects make.
    std::size_t NumPlaces() {
        if (mPlaces.empty())
            FindPlaces();
        return mPlaces.size();
    }

    /// Rebuild what can be; false when nothing was.
    bool Run(RepairStepResult& rResult) {
        if (NumPlaces() == 0)
            return false;
        Wrap();
        // New faces that cross what is there take their place out of the round. When that
        // leaves none, all are tried as they came, unless one has a wide border left over:
        // the caller sees whether they are worth it, and the crossings are places of their
        // own in the next round.
        RepairStepResult first;
        for (int attempt = 0; attempt < 3 && AnyLeft(); ++attempt) {
            RepairStepResult next;
            const std::vector<std::int64_t> place_of = Build(next);
            if (Verify(next.mMesh, place_of)) {
                rResult = std::move(next);
                return true;
            }
            if (attempt == 0)
                first = std::move(next);
        }
        if (mUnmatched)
            return false;
        rResult = std::move(first);
        return rResult.mPointMap.Size() > 0;
    }

private:
    bool AnyLeft() const {
        return std::any_of(mPlaces.begin(), mPlaces.end(),
                           [](const WlcPlace& rP) { return !rP.mFails; });
    }

    template <class F>
    void OverPoints(std::size_t Face, F&& rVisit) const {
        for (std::int64_t s = mTop.mFaces.mStart[Face]; s < mTop.mFaces.mStart[Face + 1]; ++s)
            rVisit(wlc_at(mTop.Node(s)));
    }

    // Take out the faces with defects and their rings, and the pieces of surface that
    // then hang inside or outside the body; group them into places.
    void FindPlaces() {
        const std::size_t nf = mTop.NumFaces();
        std::vector<std::uint8_t> out = mDefects.mFace;
        for (int r = 0; r < mRings; ++r) {
            std::vector<std::uint8_t> near(mEdit.NumPoints(), 0);
            for (std::size_t f = 0; f < nf; ++f)
                if (out[f])
                    OverPoints(f, [&](std::size_t P) { near[P] = 1; });
            for (std::size_t f = 0; f < nf; ++f) {
                bool touches = false, open = false;
                OverPoints(f, [&](std::size_t P) {
                    touches = touches || near[P];
                    open = open || mDefects.mOpen[P];
                });
                out[f] = out[f] || (touches && !open) ? 1 : 0;
            }
        }
        DropLoosePieces(out);
        UnionFind<std::size_t> parts(nf);
        std::vector<std::int64_t> first(mEdit.NumPoints(), -1);
        for (std::size_t f = 0; f < nf; ++f) {
            if (!out[f])
                continue;
            OverPoints(f, [&](std::size_t P) {
                if (first[P] < 0)
                    first[P] = static_cast<std::int64_t>(f);
                parts.Unite(wlc_at(first[P]), f);
            });
        }
        // Cells that cross belong together.
        std::vector<std::array<std::int64_t, 2>> by_cell;
        for (std::size_t f = 0; f < nf; ++f)
            by_cell.push_back({mEdit.CellOf(mTop.mFaces.mCell[f]), static_cast<std::int64_t>(f)});
        std::sort(by_cell.begin(), by_cell.end());
        const auto find = [&](std::int64_t Cell) {
            const auto it = std::lower_bound(by_cell.begin(), by_cell.end(),
                                             std::array<std::int64_t, 2>{Cell, -1});
            return it != by_cell.end() && (*it)[0] == Cell ? (*it)[1] : std::int64_t{-1};
        };
        for (const auto& [a, b] : mDefects.mPairs)
            if (const std::int64_t f = find(a), g = find(b); f >= 0 && g >= 0)
                parts.Unite(wlc_at(f), wlc_at(g));
        std::vector<std::int64_t> number(nf, -1);
        mPlaceOfCell.clear();
        for (std::size_t f = 0; f < nf; ++f) {
            if (!out[f])
                continue;
            std::int64_t& r_number = number[parts.Find(f)];
            if (r_number < 0) {
                r_number = static_cast<std::int64_t>(mPlaces.size());
                mPlaces.emplace_back();
            }
            mPlaces[wlc_at(r_number)].mFaces.push_back(static_cast<std::int64_t>(f));
            mPlaceOfCell.push_back({mEdit.CellOf(mTop.mFaces.mCell[f]), r_number});
        }
        std::sort(mPlaceOfCell.begin(), mPlaceOfCell.end());
    }

    // The pieces left over that do not have the body on one side and the outside on the
    // other over most of their area go too, unless they end at a hole that stays open.
    void DropLoosePieces(std::vector<std::uint8_t>& rOut) {
        const std::size_t nf = mTop.NumFaces();
        UnionFind<std::size_t> parts(nf);
        for (std::size_t e = 0; e < mTop.NumEdges(); ++e) {
            if (mTop.mEdges.Size(e) != 2)
                continue;
            const std::size_t f = wlc_at(mTop.mFaceOf[wlc_at(mTop.Use(e, 0))]);
            const std::size_t g = wlc_at(mTop.mFaceOf[wlc_at(mTop.Use(e, 1))]);
            if (!rOut[f] && !rOut[g])
                parts.Unite(f, g);
        }
        std::vector<std::uint8_t> cut(mEdit.NumPoints(), 0);
        for (std::size_t f = 0; f < nf; ++f)
            if (rOut[f])
                OverPoints(f, [&](std::size_t P) { cut[P] = 1; });
        std::vector<std::uint8_t> touched(nf, 0), open(nf, 0);
        for (std::size_t f = 0; f < nf; ++f)
            if (!rOut[f])
                OverPoints(f, [&](std::size_t P) {
                    touched[parts.Find(f)] = touched[parts.Find(f)] || cut[P] ? 1 : 0;
                    open[parts.Find(f)] = open[parts.Find(f)] || mDefects.mOpen[P] ? 1 : 0;
                });
        std::vector<std::size_t> faces;
        std::vector<double> area;
        std::vector<Vec3> sides;
        for (std::size_t f = 0; f < nf; ++f) {
            const std::size_t root = parts.Find(f);
            if (rOut[f] || !touched[root] || open[root])
                continue;
            Vec3 normal{0.0, 0.0, 0.0}, middle{0.0, 0.0, 0.0};
            const std::int64_t s0 = mTop.mFaces.mStart[f], s1 = mTop.mFaces.mStart[f + 1];
            const Vec3& r_first = mEdit.Point(mTop.Node(s0));
            for (std::int64_t s = s0; s < s1; ++s) {
                middle = vec3_add(middle, mEdit.Point(mTop.Node(s)));
                normal = vec3_add(
                    normal, GeometryUtils::TriangleNormal(r_first, mEdit.Point(mTop.Node(s)),
                                                          mEdit.Point(mTop.Node(mTop.Next(s)))));
            }
            middle = vec3_scale(middle, 1.0 / static_cast<double>(s1 - s0));
            const Vec3 step = vec3_scale(vec3_normalize(normal), kWlcBeside * mrEngine.mCellSize);
            faces.push_back(f);
            area.push_back(vec3_norm(normal));
            sides.push_back(vec3_add(middle, step));
            sides.push_back(vec3_sub(middle, step));
        }
        if (faces.empty())
            return;
        const std::vector<double> w = mInput.Windings(sides);
        std::vector<double> all(nf, 0.0), good(nf, 0.0);
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const std::size_t root = parts.Find(faces[i]);
            all[root] += area[i];
            if ((w[2 * i] >= mrEngine.mIsovalue) != (w[2 * i + 1] >= mrEngine.mIsovalue))
                good[root] += area[i];
        }
        for (const std::size_t f : faces)
            if (const std::size_t root = parts.Find(f); 2.0 * good[root] < all[root])
                rOut[f] = 1;
    }

    // The place whose faces cell Cell is among; -1 for a cell that stays.
    std::int64_t PlaceOfCell(std::int64_t Cell) const {
        const auto it = std::lower_bound(mPlaceOfCell.begin(), mPlaceOfCell.end(),
                                         std::array<std::int64_t, 2>{Cell, -1});
        return it != mPlaceOfCell.end() && (*it)[0] == Cell ? (*it)[1] : std::int64_t{-1};
    }

    // Wrap the input, fine where faces were taken out, and keep what lies there.
    void Wrap() {
        const TriangleSoup& r_soup = mInput.Skin().mSoup;
        std::vector<std::uint8_t> fine(r_soup.NumTriangles(), 0);
        for (std::size_t t = 0; t < fine.size(); ++t)
            fine[t] = PlaceOfCell(r_soup.mSourceCell[t]) >= 0 ? 1 : 0;
        ImplicitOptions engine = mrEngine;
        engine.pFine = &fine;
        mWrap = implicit_surface(mInput, engine, kWlcPrefix);
        if (mWrap.mTris.empty())
            return;
        // How far each point is from what stays.
        TriangleSoup stays;
        for (std::size_t t = 0; t < fine.size(); ++t)
            if (!fine[t]) {
                stays.mCorners.insert(
                    stays.mCorners.end(),
                    r_soup.mCorners.begin() + static_cast<std::ptrdiff_t>(3 * t),
                    r_soup.mCorners.begin() + static_cast<std::ptrdiff_t>(3 * t + 3));
                stays.mSourceCell.push_back(r_soup.mSourceCell[t]);
                stays.mVertices.push_back(r_soup.mVertices[t]);
            }
        stays.mPoints = r_soup.mPoints;
        if (stays.NumTriangles() > 0) {
            const auto near =
                query_surface_projections(build_distance_query(stays, {}), mWrap.mPoints);
            std::vector<double> room(mWrap.mPoints.size());
            for (std::size_t p = 0; p < room.size(); ++p)
                room[p] = near[p].mDistance - RoomBeside(stays, near[p].mTriangle);
            Cut(room);
        }
        mAtPoint = query_surface_projections(mInput.Query(), mWrap.mPoints);
        std::vector<Vec3> middle(mWrap.mTris.size(), Vec3{0.0, 0.0, 0.0});
        for (std::size_t t = 0; t < middle.size(); ++t)
            for (const std::int64_t v : mWrap.mTris[t])
                middle[t] = vec3_add(middle[t], vec3_scale(mWrap.mPoints[wlc_at(v)], 1.0 / 3.0));
        mAtTri = query_closest_points(mInput.Query(), middle);
        Turn();
        std::vector<std::uint8_t> use(mWrap.mTris.size(), 0);
        for (std::size_t t = 0; t < use.size(); ++t)
            use[t] =
                PlaceOfCell(mAtTri[t].mSourceCell) >= 0 &&
                        std::all_of(mWrap.mTris[t].begin(), mWrap.mTris[t].end(),
                                    [&](std::int64_t V) {
                                        return PlaceOfCell(mAtPoint[wlc_at(V)].mSourceCell) >= 0;
                                    })
                    ? 1
                    : 0;
        TakeParts(use);
    }

    // The wrap faces outwards. Turn it when the input faces inwards.
    void Turn() {
        double same = 0.0;
        for (const WlcTri& r_t : mWrap.mTris) {
            const Vec3 normal = GeometryUtils::TriangleNormal(mWrap.mPoints[wlc_at(r_t[0])],
                                                              mWrap.mPoints[wlc_at(r_t[1])],
                                                              mWrap.mPoints[wlc_at(r_t[2])]);
            same += vec3_dot(normal, mAtPoint[wlc_at(r_t[0])].mNormal);
        }
        if (same < 0.0)
            for (WlcTri& r_t : mWrap.mTris)
                std::swap(r_t[1], r_t[2]);
    }

    // How far new faces keep from a face that stays. Next to long edges it takes more than
    // a part of a cell: from their ends the strip has to see the jagged border.
    double RoomBeside(const TriangleSoup& rStays, std::int64_t Triangle) const {
        const Vec3* p = &rStays.mCorners[3 * wlc_at(Triangle)];
        const double longest =
            std::max({vec3_norm(vec3_sub(p[1], p[0])), vec3_norm(vec3_sub(p[2], p[1])),
                      vec3_norm(vec3_sub(p[0], p[2]))});
        return std::max(kWlcRoom * mrEngine.mCellSize, kWlcRoomBesideEdge * longest);
    }

    // Cut the wrap where rRoom, given per point, is 0 and keep what is above: the border
    // then runs beside the surface that stays instead of in steps along the lattice.
    // Points close to the cut are taken to lie on it, so that no slivers come out.
    void Cut(std::vector<double>& rRoom) {
        for (double& r_room : rRoom)
            if (std::abs(r_room) < kWlcSnap * mrEngine.mCellSize)
                r_room = 0.0;
        std::vector<std::array<std::int64_t, 2>> edges;  // from above to below
        for (const WlcTri& r_t : mWrap.mTris)
            for (std::size_t e = 0; e < 3; ++e)
                if (rRoom[wlc_at(r_t[e])] > 0.0 && rRoom[wlc_at(r_t[(e + 1) % 3])] < 0.0)
                    edges.push_back({r_t[e], r_t[(e + 1) % 3]});
        // Each edge has a triangle on both sides, so each crossed one was met this way.
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        const auto base = static_cast<std::int64_t>(mWrap.mPoints.size());
        for (const auto& [above, below] : edges) {
            const double t = rRoom[wlc_at(above)] / (rRoom[wlc_at(above)] - rRoom[wlc_at(below)]);
            mWrap.mPoints.push_back(vec3_add(vec3_scale(mWrap.mPoints[wlc_at(above)], 1.0 - t),
                                             vec3_scale(mWrap.mPoints[wlc_at(below)], t)));
        }
        const auto on = [&](std::int64_t Above, std::int64_t Below) {
            return base + (std::lower_bound(edges.begin(), edges.end(),
                                            std::array<std::int64_t, 2>{Above, Below}) -
                           edges.begin());
        };
        std::vector<WlcTri> tris;
        for (const WlcTri& r_t : mWrap.mTris) {
            std::vector<std::int64_t> ring;
            bool above = false;
            for (std::size_t e = 0; e < 3; ++e) {
                const std::int64_t a = r_t[e], b = r_t[(e + 1) % 3];
                const double ra = rRoom[wlc_at(a)], rb = rRoom[wlc_at(b)];
                above = above || ra > 0.0;
                if (ra >= 0.0)
                    ring.push_back(a);
                if (ra > 0.0 && rb < 0.0)
                    ring.push_back(on(a, b));
                else if (ra < 0.0 && rb > 0.0)
                    ring.push_back(on(b, a));
            }
            if (!above)
                continue;
            for (std::size_t k = 2; k < ring.size(); ++k)
                tris.push_back({ring[0], ring[k - 1], ring[k]});
        }
        mWrap.mTris = std::move(tris);
    }

    // Sort the usable triangles of the wrap into places, places that share a part of it
    // becoming one, and find its borders and those of the kept surface.
    void TakeParts(std::vector<std::uint8_t>& rUse) {
        const auto topology = [&] {
            SurfaceRings rings;
            for (std::size_t t = 0; t < rUse.size(); ++t) {
                if (!rUse[t])
                    continue;
                rings.mNodes.insert(rings.mNodes.end(), mWrap.mTris[t].begin(),
                                    mWrap.mTris[t].end());
                rings.mStart.push_back(static_cast<std::int64_t>(rings.mNodes.size()));
                rings.mCell.push_back(static_cast<std::int64_t>(t));
            }
            return build_surface_topology(rings, mWrap.mPoints.size());
        };
        SurfaceTopology top = topology();
        // Where parts touch at a point only, wear them away.
        while (std::any_of(top.mNumFans.begin(), top.mNumFans.end(),
                           [](std::int64_t N) { return N > 1; })) {
            for (std::size_t t = 0; t < rUse.size(); ++t)
                if (rUse[t] &&
                    std::any_of(mWrap.mTris[t].begin(), mWrap.mTris[t].end(),
                                [&](std::int64_t V) { return top.mNumFans[wlc_at(V)] > 1; }))
                    rUse[t] = 0;
            top = topology();
        }
        UnionFind<std::size_t> joined(mPlaces.size());
        std::vector<std::int64_t> part_place(top.mComponents.size(), -1);
        for (std::size_t f = 0; f < top.NumFaces(); ++f) {
            const std::int64_t place = PlaceOfCell(mAtTri[wlc_at(top.mFaces.mCell[f])].mSourceCell);
            std::int64_t& r_place = part_place[wlc_at(top.mComponentOf[f])];
            if (r_place < 0)
                r_place = place;
            joined.Unite(wlc_at(r_place), wlc_at(place));
        }
        std::vector<WlcPlace> places;
        std::vector<std::int64_t> number(mPlaces.size(), -1);
        for (std::size_t p = 0; p < mPlaces.size(); ++p) {
            std::int64_t& r_number = number[joined.Find(p)];
            if (r_number < 0) {
                r_number = static_cast<std::int64_t>(places.size());
                places.emplace_back();
            }
            auto& r_faces = places[wlc_at(r_number)].mFaces;
            r_faces.insert(r_faces.end(), mPlaces[p].mFaces.begin(), mPlaces[p].mFaces.end());
        }
        mPlaces = std::move(places);
        for (std::int64_t& r_place : part_place)
            r_place = number[joined.Find(wlc_at(r_place))];
        for (std::size_t f = 0; f < top.NumFaces(); ++f)
            mPlaces[wlc_at(part_place[wlc_at(top.mComponentOf[f])])].mTris.push_back(
                top.mFaces.mCell[f]);
        mTriPart.assign(mWrap.mTris.size(), -1);
        for (std::size_t f = 0; f < top.NumFaces(); ++f)
            mTriPart[wlc_at(top.mFaces.mCell[f])] = top.mComponentOf[f];
        for (const BoundaryLoop& r_loop : trace_boundary_loops(top).mSimple) {
            WlcLoop loop;
            loop.mPoints = r_loop.mPoints;
            for (const std::int64_t v : loop.mPoints)
                loop.mXyz.push_back(mWrap.mPoints[wlc_at(v)]);
            loop.mPart = top.mComponentOf[wlc_at(top.mFaceOf[wlc_at(r_loop.mSlots[0])])];
            mPlaces[wlc_at(part_place[wlc_at(loop.mPart)])].mNew.push_back(std::move(loop));
        }
    }

    void Fail(WlcPlace& rSpot) {
        rSpot.mFails = true;
        mStuck = true;
    }

    // The borders the kept surface has once the places not failed are taken out.
    void FindKeptLoops(const SurfaceEdit& rEdit) {
        for (WlcPlace& r_place : mPlaces)
            r_place.mKept.clear();
        std::vector<std::int64_t> place_at(rEdit.NumPoints(), -1);
        for (std::size_t p = 0; p < mPlaces.size(); ++p)
            if (!mPlaces[p].mFails)
                for (const std::int64_t f : mPlaces[p].mFaces)
                    OverPoints(wlc_at(f),
                               [&](std::size_t P) { place_at[P] = static_cast<std::int64_t>(p); });
        const SurfaceTopology top = build_surface_topology(rEdit.Rings(), rEdit.NumPoints());
        for (const BoundaryLoop& r_loop : trace_boundary_loops(top).mSimple) {
            WlcLoop loop;
            loop.mPoints = r_loop.mPoints;
            std::int64_t place = -1;
            for (const std::int64_t v : loop.mPoints) {
                loop.mXyz.push_back(rEdit.Point(v));
                place = std::max(place, place_at[wlc_at(v)]);
            }
            if (place < 0)
                continue;
            if (std::any_of(loop.mPoints.begin(), loop.mPoints.end(),
                            [&](std::int64_t V) { return mDefects.mOpen[wlc_at(V)]; })) {
                // It opened into a hole that stays.
                Fail(mPlaces[wlc_at(place)]);
                continue;
            }
            mPlaces[wlc_at(place)].mKept.push_back(std::move(loop));
        }
    }

    // The cell size, or the longest edge of rLoop when that is longer.
    double UnitOf(const WlcLoop& rLoop) const {
        double unit = mrEngine.mCellSize;
        for (std::size_t i = 0; i < rLoop.mXyz.size(); ++i)
            unit = std::max(
                unit, vec3_norm(vec3_sub(rLoop.mXyz[i], rLoop.mXyz[(i + 1) % rLoop.mXyz.size()])));
        return unit;
    }

    // The new part's border for each border of the kept surface; what has none stays a
    // hole for fill_holes. Parts that reach no border are left out.
    std::vector<std::array<std::size_t, 2>> Match(WlcPlace& rSpot) const {
        std::vector<std::pair<double, std::array<std::size_t, 2>>> costs;
        for (std::size_t k = 0; k < rSpot.mKept.size(); ++k) {
            const double unit = UnitOf(rSpot.mKept[k]);
            for (std::size_t n = 0; n < rSpot.mNew.size(); ++n) {
                const double there = wlc_distance(rSpot.mNew[n], rSpot.mKept[k]);
                const double back = wlc_distance(rSpot.mKept[k], rSpot.mNew[n]);
                if (std::max(there, back) <= kWlcReach * unit)
                    costs.push_back({there + back, {k, n}});
            }
        }
        std::sort(costs.begin(), costs.end());
        std::vector<std::uint8_t> kept(rSpot.mKept.size(), 0), made(rSpot.mNew.size(), 0);
        std::vector<std::array<std::size_t, 2>> out;
        for (const auto& [cost, pair] : costs) {
            if (kept[pair[0]] || made[pair[1]])
                continue;
            kept[pair[0]] = made[pair[1]] = 1;
            out.push_back(pair);
        }
        return out;
    }

    /// Returns the place of every new cell, in order.
    std::vector<std::int64_t> Build(RepairStepResult& rResult) {
        mStuck = false;
        SurfaceEdit edit = mEdit;
        for (const WlcPlace& r_place : mPlaces)
            if (!r_place.mFails)
                for (const std::int64_t f : r_place.mFaces)
                    edit.Drop(mTop.mFaces.mCell[wlc_at(f)]);
        FindKeptLoops(edit);
        std::vector<std::int64_t> place_of;
        std::vector<std::int64_t> id(mWrap.mPoints.size(), -1);
        const auto point = [&](std::int64_t V) {
            std::int64_t& r_id = id[wlc_at(V)];
            if (r_id < 0)
                r_id = edit.AddPoint(mWrap.mPoints[wlc_at(V)], SourcesOf(V));
            return r_id;
        };
        for (std::size_t p = 0; p < mPlaces.size(); ++p) {
            WlcPlace& r_place = mPlaces[p];
            if (r_place.mFails)
                continue;
            const std::vector<std::array<std::size_t, 2>> pairs = Match(r_place);
            for (std::size_t k = 0; k < r_place.mKept.size(); ++k)
                if (const WlcLoop& r_loop = r_place.mKept[k];
                    std::none_of(pairs.begin(), pairs.end(),
                                 [&](const auto& rPair) { return rPair[0] == k; }) &&
                    BoundingBoxUtils::Diagonal(BoundingBoxUtils::FromPoints(r_loop.mXyz)) >
                        kWlcPatch * UnitOf(r_loop)) {
                    Fail(r_place);
                    mUnmatched = true;
                }
            std::vector<std::int64_t> parts;
            parts.reserve(pairs.size());
            for (const auto& r_pair : pairs)
                parts.push_back(r_place.mNew[r_pair[1]].mPart);
            const auto loose = [&](std::int64_t Part) {
                return std::find(parts.begin(), parts.end(), Part) == parts.end() &&
                       std::any_of(r_place.mNew.begin(), r_place.mNew.end(),
                                   [&](const WlcLoop& rL) { return rL.mPart == Part; });
            };
            for (const std::int64_t t : r_place.mTris) {
                if (loose(mTriPart[wlc_at(t)]))
                    continue;
                const WlcTri& r_t = mWrap.mTris[wlc_at(t)];
                // Braces, not arguments: `point` numbers a new point, and the order of a
                // call's arguments is the compiler's.
                const WlcTri made{point(r_t[0]), point(r_t[1]), point(r_t[2])};
                edit.AddTriangle(made[0], made[1], made[2], -1, mAtTri[wlc_at(t)].mSourceCell);
                place_of.push_back(static_cast<std::int64_t>(p));
            }
            for (const auto& [k, n] : pairs) {
                const WlcLoop &r_kept = r_place.mKept[k], &r_new = r_place.mNew[n];
                const auto strip = loop_strip(r_kept.mXyz, r_new.mXyz);
                if (strip.empty())
                    Fail(r_place);
                const auto num_kept = static_cast<std::int64_t>(r_kept.mPoints.size());
                for (const WlcTri& r_t : strip) {
                    WlcTri tri{};
                    std::int64_t donor = -1;
                    for (std::size_t c = 0; c < 3; ++c) {
                        const std::int64_t v = r_t[c];
                        const bool kept = v < num_kept;
                        const std::int64_t q =
                            kept ? r_kept.mPoints[wlc_at(v)] : r_new.mPoints[wlc_at(v - num_kept)];
                        tri[c] = kept ? q : point(q);
                        if (!kept)
                            donor = mAtPoint[wlc_at(q)].mSourceCell;
                    }
                    edit.AddTriangle(tri[0], tri[1], tri[2], -1, donor);
                    place_of.push_back(static_cast<std::int64_t>(p));
                }
            }
        }
        SurfaceEmitOptions emit;
        emit.mDropOrphans = true;
        emit.mDonorData = mrOptions.mTransferData;
        edit.Emit(emit, rResult);
        return place_of;
    }

    // The corners of the input triangle a point of the wrap is nearest to.
    SurfaceEdit::Sources SourcesOf(std::int64_t V) const {
        const std::size_t t = wlc_at(mAtPoint[wlc_at(V)].mTriangle);
        const TriangleSoup& r_soup = mInput.Skin().mSoup;
        const Vec3* p_corner = &r_soup.mCorners[3 * t];
        const std::array<double, 3> w = GeometryUtils::TriangleWeights(
            mAtPoint[wlc_at(V)].mPoint, p_corner[0], p_corner[1], p_corner[2]);
        SurfaceEdit::Sources out;
        for (std::size_t k = 0; k < 3; ++k)
            if (w[k] > 0.0)
                out.emplace_back(r_soup.mVertices[t][k], w[k]);
        return out;
    }

    /// Marks the places whose new faces cross or overlap others; whether there are none.
    bool Verify(const Mesh& rNext, const std::vector<std::int64_t>& rPlaceOf) {
        std::int64_t base = 0;
        for (const auto cb : rNext.CellRange())
            base += static_cast<std::int64_t>(cb.NumCells());
        base -= static_cast<std::int64_t>(rPlaceOf.size());
        bool good = !mStuck;
        const auto fail = [&](std::int64_t Cell) {
            if (Cell < base)
                return;
            WlcPlace& r_place = mPlaces[wlc_at(rPlaceOf[wlc_at(Cell - base)])];
            r_place.mFails = true;
            good = false;
        };
        for (const auto& [a, b] : intersecting_surface_cells(rNext)) {
            fail(a);
            fail(b);
        }
        const SurfaceEdit edit(rNext, "wrap", SurfaceFaces::AsStored);
        const SurfaceTopology top = build_surface_topology(edit.Rings(), edit.NumPoints());
        for (std::size_t e = 0; e < top.NumEdges(); ++e)
            if (top.mEdges.Size(e) > 2 || top.IsInconsistent(e))
                for (std::size_t k = 0; k < top.mEdges.Size(e); ++k)
                    fail(edit.CellOf(top.mFaces.mCell[wlc_at(top.mFaceOf[wlc_at(top.Use(e, k))])]));
        return good;
    }

    const WrapOptions& mrOptions;
    const ImplicitOptions& mrEngine;
    int mRings;
    ImplicitInput mInput;
    SurfaceEdit mEdit;
    SurfaceTopology mTop;
    WlcDefects mDefects;
    std::vector<WlcPlace> mPlaces;
    std::vector<std::array<std::int64_t, 2>> mPlaceOfCell;  // cell, place; ascending
    bool mStuck = false;      // a place failed while the round was built
    bool mUnmatched = false;  // a wide border of the kept surface has no counterpart
    ImplicitSurface mWrap;
    std::vector<SurfaceProjection> mAtPoint;  // per point of the wrap
    std::vector<ClosestPointHit> mAtTri;      // per triangle of the wrap
    std::vector<std::int64_t> mTriPart;       // per triangle: its part of the wrap
};

}  // namespace

WrapResult wrap_local(const Mesh& rMesh, const WrapOptions& rOptions,
                      const ImplicitOptions& rEngine) {
    constexpr std::size_t most_listed = 100;
    const double unit = rOptions.mRelative ? rEngine.mCellSize / rOptions.mCellSize : 1.0;
    FillHolesOptions fill;
    fill.mMaxHoleEdges = kWlcMaxHoleEdges;
    fill.mMaxHoleSize = rOptions.mMaxHoleSize * unit;
    fill.mRelative = false;
    fill.mFillStyle = RepairFillStyle::Flat;
    fill.mKeepBoundaries = rOptions.mKeepBoundaries;

    WrapResult out;
    RepairChain chain(rMesh);
    std::int64_t before = -1, places = 0, iterations = 0, left = 0, wide = 0;
    std::size_t places_left = 0;
    std::vector<std::int64_t> cells_left;
    for (int round = 0, failures = 0;; ++round) {
        WlcRound attempt(chain.Current(), rOptions, rEngine, unit, rOptions.mRings + failures);
        left = attempt.NumDefects();
        wide = attempt.NumWideHoles();
        cells_left = attempt.Cells();
        places_left = attempt.NumPlaces();
        if (before < 0) {
            before = left;
            places = static_cast<std::int64_t>(places_left);
        }
        if (left == 0 || round == kWlcRounds || failures == kWlcFailures)
            break;
        ++iterations;
        ++failures;  // unless it turns out well
        RepairStepResult next;
        if (!attempt.Run(next))
            continue;
        // On a chain of its own, so that a round that does not help leaves nothing.
        RepairChain trial(chain.Current());
        trial.Take(std::move(next));
        trial.Take(fill_holes_from_rim(trial.Current(), fill, rOptions.mTransferData));
        if (!WlcRound(trial.Current(), rOptions, rEngine, unit, 0).Improves(attempt))
            continue;
        --failures;
        RepairStepResult step;
        trial.Finish(step, false);
        chain.Take(std::move(step.mMesh), step.mPointMap, step.mCellMaps);
    }
    out.mSkipped = SurfaceEdit(rMesh, "wrap", SurfaceFaces::AsStored).PassedThrough();
    out.mUnchanged = !chain.HasChanged();
    chain.Finish(out, false);

    std::int64_t removed = 0, cells = 0, points_kept = 0;
    for (const NDArray& r_map : out.mCellMaps)
        for (std::size_t c = 0; c < r_map.Size(); ++c) {
            ++cells;
            removed += r_map.As<std::int64_t>()[c] < 0 ? 1 : 0;
        }
    for (std::size_t p = 0; p < out.mPointMap.Size(); ++p)
        points_kept += out.mPointMap.As<std::int64_t>()[p] >= 0 ? 1 : 0;
    std::int64_t cells_out = 0;
    for (const auto cb : out.mMesh.CellRange())
        cells_out += static_cast<std::int64_t>(cb.NumCells());
    out.mCounts = {
        {"num_places", places},
        {"num_places_left", static_cast<std::int64_t>(places_left)},
        {"num_faces_removed", removed},
        {"num_faces_added", cells_out - (cells - removed)},
        {"num_points_added", static_cast<std::int64_t>(out.mMesh.NumPoints()) - points_kept},
        {"num_defects_before", before},
        {"num_defects_after", left},
        {"iterations", iterations}};
    out.mDefectsRemain = left > 0 || wide > 0;
    if (wide > 0)
        out.mSkipped.push_back(
            {std::to_string(wide) + (wide == 1 ? " hole" : " holes"), "wider than max_hole_size"});
    if (left > 0) {
        out.mSkipped.push_back(
            {std::to_string(places_left) + (places_left == 1 ? " place" : " places"),
             "the new part did not fit the surface round it; more rings, another cell_size, or "
             "a wrap of the whole surface can help"});
        cells_left.resize(std::min(cells_left.size(), most_listed));
        out.mExamples.push_back({"remaining_cells", 1, std::move(cells_left)});
    }
    return out;
}

}  // namespace meshioplusplus::detail
