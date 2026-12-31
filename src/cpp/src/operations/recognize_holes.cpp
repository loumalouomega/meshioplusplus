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
// Holes and hole patterns read off a fitted skin (roadmap 17.5.1, 17.5.2). See
// operations/recognize_holes.hpp.

// System includes
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>

// Project includes
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "../detail/bounding_box_utils.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/point_patterns.hpp"
#include "../detail/surface_rings.hpp"
#include "../detail/union_find.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/segment.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr double kRhPi = std::numbers::pi;
constexpr std::size_t kRhParams = 10;
// The most holes one pattern search takes: it tries every hole's neighbours.
constexpr std::size_t kRhMaxGroup = 256;
// Two components of a unit vector this close are tied.
constexpr double kRhSlack = 1e-6;

[[noreturn]] void rh_fail(const std::string& rWhy) {
    throw std::invalid_argument("meshio++: recognize_holes: " + rWhy);
}

// One fitted patch, by row of the `fit:patch_*` table.
struct RhPatch {
    std::int64_t mLabel = -1;
    std::int64_t mType = 0;  // 0 when unfitted, or its parameters are not finite
    std::array<double, kRhParams> mParams{};
    bool mDemoted = false;
    int mSupport = -1;                 // the worst HoleSupport of its faces
    std::vector<std::int64_t> mFaces;  // ascending

    Vec3 Point() const { return {mParams[0], mParams[1], mParams[2]}; }
    Vec3 Axis() const { return detail::vec3_normalize(Vec3{mParams[3], mParams[4], mParams[5]}); }
};

// A connected piece of one patch. A label normally has one; a hand-made or
// merged labelling may give two holes the same.
struct RhRegion {
    std::size_t mPatch = 0;
    std::vector<std::size_t> mFacets;
    double mArea = 0.0;
    Vec3 mNormal{0.0, 0.0, 0.0};  // area-weighted, out of the material
};

// A closed run of a wall's boundary that goes once round its axis.
struct RhRim {
    double mHeight = 0.0;               // along the wall's axis, from its point
    std::set<std::size_t> mNeighbours;  // the regions across it
};

// What lies at one end of a wall.
enum class RhEnd { Bad, Opening, Floor, Step };

// A cylinder with material on one side: one or more touching regions.
struct RhWall {
    std::vector<std::size_t> mRegions;
    Vec3 mPoint{0.0, 0.0, 0.0};
    Vec3 mAxis{0.0, 0.0, 1.0};
    double mRadius = 0.0;
    double mResidual = 0.0;
    double mLow = 0.0, mHigh = 0.0;  // its extent along the axis
    bool mHole = false;
    HoleReason mReason = HoleReason::None;
    std::array<RhRim, 2> mRims;  // the lower one first
    std::array<RhEnd, 2> mEnds{RhEnd::Bad, RhEnd::Bad};
    std::array<std::size_t, 2> mNext{0, 0};    // the wall across a Step
    std::array<std::size_t, 2> mPlanes{0, 0};  // the plane group at each end

    Vec3 At(double Height) const {
        return detail::vec3_add(mPoint, detail::vec3_scale(mAxis, Height));
    }
    double Depth() const { return mRims[1].mHeight - mRims[0].mHeight; }
};

// Coplanar plane regions that touch, and what else they touch.
struct RhPlaneGroup {
    std::vector<std::size_t> mRegions;
    std::set<std::size_t> mRims;  // 2 * wall + end
    bool mOther = false;          // an edge shared with anything but a rim
};

// The first of the components of `rV` within the slack of the largest, so that
// rounding does not choose between two equal ones.
std::size_t rh_main_axis(const Vec3& rV) {
    const double most = std::max({std::fabs(rV[0]), std::fabs(rV[1]), std::fabs(rV[2])});
    for (std::size_t k = 0; k < 2; ++k)
        if (std::fabs(rV[k]) >= most - kRhSlack)
            return k;
    return 2;
}

// Two unit vectors spanning the plane across `rAxis`, right-handed with it: the
// first the projection of the coordinate axis furthest from it.
std::pair<Vec3, Vec3> rh_frame(const Vec3& rAxis) {
    const double least = std::min({std::fabs(rAxis[0]), std::fabs(rAxis[1]), std::fabs(rAxis[2])});
    std::size_t k = 0;
    while (std::fabs(rAxis[k]) > least + kRhSlack)
        ++k;
    Vec3 e{0.0, 0.0, 0.0};
    e[k] = 1.0;
    const Vec3 u = detail::vec3_normalize(
        detail::vec3_sub(e, detail::vec3_scale(rAxis, detail::vec3_dot(e, rAxis))));
    return {u, detail::vec3_cross(rAxis, u)};
}

// Points ordered by x, then y, then z, positions within the tolerance of each
// other counting as equal, so rounding and the input order do not matter.
void rh_position_order(const std::vector<Vec3>& rPts, double Tol, std::size_t Axis,
                       std::vector<std::size_t>::iterator Begin,
                       std::vector<std::size_t>::iterator End) {
    std::stable_sort(Begin, End,
                     [&](std::size_t A, std::size_t B) { return rPts[A][Axis] < rPts[B][Axis]; });
    if (Axis == 2)
        return;
    for (auto from = Begin; from != End;) {
        auto to = from + 1;
        while (to != End && rPts[*to][Axis] - rPts[*(to - 1)][Axis] <= Tol)
            ++to;
        rh_position_order(rPts, Tol, Axis + 1, from, to);
        from = to;
    }
}

// The whole recognition, stage by stage.
class RhRun {
public:
    RhRun(const Mesh& rSkin, const Mesh* pSolid, const RecognizeHolesOptions& rOptions)
        : mrSkin(rSkin), mrOptions(rOptions) {
        for (const double v : {rOptions.mTolerance, rOptions.mAngleToleranceDeg})
            if (!std::isfinite(v))
                rh_fail("a tolerance is not finite");
        if (rOptions.mAngleToleranceDeg < 0.0 || rOptions.mAngleToleranceDeg > 45.0)
            rh_fail("angle_tolerance is 0 to 45 degrees");
        ReadPatches();
        ReadFacets();
        SetTolerance();
        ReadSolid(pSolid);
        MakeRegions();
    }

    RecognizeHolesResult Run() {
        MakeWalls();
        for (std::size_t w = 0; w < mWalls.size(); ++w)
            if (mWalls[w].mHole && mWalls[w].mReason == HoleReason::None)
                TraceRims(w);
        MakePlaneGroups();
        for (std::size_t w = 0; w < mWalls.size(); ++w)
            if (mWalls[w].mHole && mWalls[w].mReason == HoleReason::None)
                ReadEnds(w);
        MakeHoles();
        MakePatterns();
        WriteData();
        mResult.mTolerance = mTol;
        mResult.mUnits = mrOptions.mUnits;
        return std::move(mResult);
    }

private:
    void ReadPatches();
    void ReadFacets();
    void SetTolerance();
    void ReadSolid(const Mesh* pSolid);
    void MakeRegions();
    void MakeWalls();
    void MeasureWall(RhWall& rWall) const;
    void TraceRims(std::size_t W);
    void MakePlaneGroups();
    void ReadEnds(std::size_t W);
    RhEnd ReadEnd(std::size_t W, std::size_t End);
    void MakeHoles();
    RecognizedHole MakeHole(std::vector<std::size_t> Chain, std::vector<std::size_t>& rRegions);
    void MakePatterns();
    void AddPatterns(const std::vector<std::size_t>& rGroup);
    void WriteData();

    const RhPatch& PatchOf(std::size_t Region) const { return mPatches[mRegions[Region].mPatch]; }
    // Whether two directions agree, up to sign: within the angle tolerance, or
    // closer than the distance tolerance can tell over `Length`.
    bool Parallel(const Vec3& rA, const Vec3& rB, double Length) const {
        const double sine = detail::vec3_norm(detail::vec3_cross(rA, rB));
        return sine <= std::sin(mrOptions.mAngleToleranceDeg * kRhPi / 180.0) ||
               sine * Length <= mTol;
    }
    double AxisDistance(const Vec3& rPoint, const Vec3& rOn, const Vec3& rAxis) const {
        return detail::vec3_norm(detail::vec3_cross(detail::vec3_sub(rPoint, rOn), rAxis));
    }
    Vec3 PointAt(std::int64_t V) const {
        const auto v = 3 * static_cast<std::size_t>(V);
        return {mXyz[v], mXyz[v + 1], mXyz[v + 2]};
    }

    const Mesh& mrSkin;
    const RecognizeHolesOptions& mrOptions;
    double mTol = 0.0;
    std::vector<RhPatch> mPatches;
    std::unordered_map<std::int64_t, std::size_t> mPatchOfLabel;
    double mLargestPatchTolerance = 0.0;

    std::vector<double> mXyz;
    detail::SurfaceRings mRings;
    std::vector<Vec3> mNormal;  // per facet: twice its area, out of the material
    detail::EdgeUseTable<std::int64_t> mEdges;
    std::vector<std::int64_t> mFacetPatch;  // per facet: its patch, or -1

    std::vector<RhRegion> mRegions;
    std::vector<std::int64_t> mRegionOf;  // per facet, or -1
    std::vector<RhWall> mWalls;
    std::vector<std::int64_t> mWallOf;                        // per region, or -1
    std::unordered_map<std::size_t, std::size_t> mRimOfEdge;  // edge -> 2 * wall + end
    std::vector<RhPlaneGroup> mPlanes;
    std::vector<std::int64_t> mPlaneOf;  // per region, or -1
    std::vector<std::vector<std::size_t>> mHoleRegions;
    RecognizeHolesResult mResult;
};

void RhRun::ReadPatches() {
    for (const char* name :
         {"fit:patch_id", "fit:patch_type", "fit:patch_params", "fit:patch_tolerance"})
        if (!mrSkin.HasFieldData(name))
            rh_fail(std::string("the mesh has no '") + name +
                    "' field data (run fit_primitives first)");
    if (!mrSkin.HasCellData(kSegmentPatchName))
        rh_fail("the mesh has no segment:patch cell data (run segment first)");
    const NDArray& ids = mrSkin.FieldData("fit:patch_id");
    const NDArray& types = mrSkin.FieldData("fit:patch_type");
    const NDArray& params = mrSkin.FieldData("fit:patch_params");
    const NDArray& tols = mrSkin.FieldData("fit:patch_tolerance");
    const std::size_t n = ids.Size();
    if (types.Size() != n || tols.Size() != n || params.Size() != n * kRhParams)
        rh_fail("the fit:patch_* arrays disagree on the number of patches");
    mPatches.resize(n);
    for (std::size_t r = 0; r < n; ++r) {
        RhPatch& p = mPatches[r];
        p.mLabel = detail::read_int(ids, r);
        p.mType = detail::read_int(types, r);
        for (std::size_t k = 0; k < kRhParams; ++k) {
            p.mParams[k] = detail::read_double(params, r * kRhParams + k);
            if (!std::isfinite(p.mParams[k]))
                p.mType = 0;
        }
        mPatchOfLabel.emplace(p.mLabel, r);
        const double tol = detail::read_double(tols, r);
        if (p.mType != 0 && std::isfinite(tol))
            mLargestPatchTolerance = std::max(mLargestPatchTolerance, tol);
    }
}

void RhRun::ReadFacets() {
    const std::vector<std::int64_t> bases = detail::block_bases(mrSkin);
    const auto cells = static_cast<std::size_t>(detail::total_cells(bases));
    mRings = detail::surface_rings(mrSkin, std::vector<std::uint8_t>(cells, 1),
                                   "meshio++: recognize_holes: ");
    mXyz = detail::surface_xyz(mrSkin);
    std::vector<std::int64_t> patch(cells, -1);
    for (std::size_t b = 0; b < mrSkin.NumCellBlocks(); ++b) {
        const NDArray& a = mrSkin.CellData(kSegmentPatchName, b);
        const std::size_t nc = mrSkin.Cells(b).NumCells();
        if (a.Size() != nc)
            rh_fail("cell data 'segment:patch' must hold one label per cell");
        for (std::size_t c = 0; c < nc; ++c) {
            const auto it = mPatchOfLabel.find(detail::read_int(a, c));
            if (it != mPatchOfLabel.end())
                patch[static_cast<std::size_t>(bases[b]) + c] =
                    static_cast<std::int64_t>(it->second);
        }
    }
    const std::size_t nf = mRings.NumFaces();
    mNormal.assign(nf, Vec3{0.0, 0.0, 0.0});
    mFacetPatch.assign(nf, -1);
    mEdges.Reserve(mRings.mNodes.size());
    double volume = 0.0;
    for (std::size_t f = 0; f < nf; ++f) {
        mFacetPatch[f] = patch[static_cast<std::size_t>(mRings.mCell[f])];
        const auto b = static_cast<std::size_t>(mRings.mStart[f]);
        const auto e = static_cast<std::size_t>(mRings.mStart[f + 1]);
        const Vec3 p0 = PointAt(mRings.mNodes[b]);
        for (std::size_t k = b; k < e; ++k) {
            const std::int64_t u = mRings.mNodes[k], v = mRings.mNodes[k + 1 < e ? k + 1 : b];
            mEdges.Add(u, v, static_cast<std::int64_t>(f));
            const Vec3 pu = detail::vec3_sub(PointAt(u), p0), pv = detail::vec3_sub(PointAt(v), p0);
            mNormal[f] = detail::vec3_add(mNormal[f], detail::vec3_cross(pu, pv));
        }
        volume += detail::vec3_dot(p0, mNormal[f]);
    }
    mEdges.Build();
    // A closed skin wound inside out: its normals are turned round.
    bool closed = nf > 0;
    for (std::size_t e = 0; e < mEdges.NumEdges() && closed; ++e)
        closed = mEdges.Count(e) == 2;
    if (closed && volume < 0.0)
        for (Vec3& n : mNormal)
            n = detail::vec3_scale(n, -1.0);
}

void RhRun::SetTolerance() {
    mTol = mrOptions.mTolerance;
    if (!(mTol > 0.0))
        mTol = 3.0 * mLargestPatchTolerance;
    if (mTol > 0.0)
        return;
    std::vector<Vec3> pts(mXyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i)
        pts[i] = PointAt(static_cast<std::int64_t>(i));
    if (!pts.empty())
        mTol = 1e-3 * detail::BoundingBoxUtils::Diagonal(detail::BoundingBoxUtils::FromPoints(pts));
    if (!(mTol > 0.0))
        rh_fail("the skin has no extent to take a tolerance from; give tolerance");
}

// Which patches the solid holds as facets, which faces each became, and how
// well a scan supports them.
void RhRun::ReadSolid(const Mesh* pSolid) {
    if (pSolid == nullptr) {
        if (!mrSkin.HasCellData(kFitCadPatchName) || !mrSkin.HasCellData(kFitCadTypeName) ||
            !mrSkin.HasCellData(kFitCadFaceName))
            return;
        pSolid = &mrSkin;
    }
    const Mesh& solid = *pSolid;
    for (const char* name : {kFitCadPatchName, kFitCadTypeName, kFitCadFaceName})
        if (!solid.HasCellData(name))
            rh_fail(std::string("the solid has no ") + name + " cell data (a fit_cad result)");
    const NDArray* p_support = solid.HasFieldData(kFitCadFaceSupportName)
                                   ? &solid.FieldData(kFitCadFaceSupportName)
                                   : nullptr;
    // A merged face carries one of its patches' labels, so a patch absent from
    // the solid is no sign of a demotion; one present only as facets is.
    std::vector<char> facets(mPatches.size(), 0), analytic(mPatches.size(), 0);
    std::vector<std::set<std::int64_t>> faces(mPatches.size());
    for (std::size_t b = 0; b < solid.NumCellBlocks(); ++b) {
        const NDArray& patch = solid.CellData(kFitCadPatchName, b);
        const NDArray& type = solid.CellData(kFitCadTypeName, b);
        const NDArray& face = solid.CellData(kFitCadFaceName, b);
        const std::size_t nc = solid.Cells(b).NumCells();
        if (patch.Size() != nc || type.Size() != nc || face.Size() != nc)
            rh_fail("the solid's fit_cad: cell data must hold one value per cell");
        for (std::size_t c = 0; c < nc; ++c) {
            const auto it = mPatchOfLabel.find(detail::read_int(patch, c));
            if (it == mPatchOfLabel.end())
                continue;
            (detail::read_int(type, c) == 0 ? facets : analytic)[it->second] = 1;
            faces[it->second].insert(detail::read_int(face, c));
        }
    }
    for (std::size_t r = 0; r < mPatches.size(); ++r) {
        RhPatch& p = mPatches[r];
        p.mDemoted = facets[r] && !analytic[r];
        p.mFaces.assign(faces[r].begin(), faces[r].end());
        for (std::int64_t f : p.mFaces)
            if (p_support != nullptr && f >= 0 && static_cast<std::size_t>(f) < p_support->Size())
                p.mSupport = std::max(p.mSupport, static_cast<int>(detail::read_int(
                                                      *p_support, static_cast<std::size_t>(f))));
    }
}

void RhRun::MakeRegions() {
    const std::size_t nf = mRings.NumFaces();
    detail::UnionFind<std::int64_t> sets(nf);
    for (std::size_t e = 0; e < mEdges.NumEdges(); ++e) {
        if (mEdges.Count(e) != 2)
            continue;
        const std::int64_t a = mEdges.At(e, 0).mFace, b = mEdges.At(e, 1).mFace;
        if (mFacetPatch[static_cast<std::size_t>(a)] == mFacetPatch[static_cast<std::size_t>(b)])
            sets.Unite(a, b);
    }
    mRegionOf.assign(nf, -1);
    for (std::size_t f = 0; f < nf; ++f) {
        if (mFacetPatch[f] < 0)
            continue;
        const auto root = static_cast<std::size_t>(sets.Find(static_cast<std::int64_t>(f)));
        if (root == f) {
            mRegionOf[f] = static_cast<std::int64_t>(mRegions.size());
            mRegions.emplace_back();
            mRegions.back().mPatch = static_cast<std::size_t>(mFacetPatch[f]);
        }
        mRegionOf[f] = mRegionOf[root];
        RhRegion& r = mRegions[static_cast<std::size_t>(mRegionOf[f])];
        r.mFacets.push_back(f);
        r.mArea += 0.5 * detail::vec3_norm(mNormal[f]);
        r.mNormal = detail::vec3_add(r.mNormal, mNormal[f]);
    }
}

// Cylinder regions that touch on one axis with one radius, joined into walls.
void RhRun::MakeWalls() {
    const std::size_t nr = mRegions.size();
    const auto cylinder = [&](std::size_t R) {
        return PatchOf(R).mType == 3 && PatchOf(R).mParams[6] > 0.0;
    };
    detail::UnionFind<std::int64_t> sets(nr);
    for (std::size_t e = 0; e < mEdges.NumEdges(); ++e) {
        if (mEdges.Count(e) != 2)
            continue;
        const std::int64_t a = mRegionOf[static_cast<std::size_t>(mEdges.At(e, 0).mFace)];
        const std::int64_t b = mRegionOf[static_cast<std::size_t>(mEdges.At(e, 1).mFace)];
        if (a < 0 || b < 0 || a == b || sets.Find(a) == sets.Find(b))
            continue;
        const auto ra = static_cast<std::size_t>(a), rb = static_cast<std::size_t>(b);
        if (!cylinder(ra) || !cylinder(rb))
            continue;
        const RhPatch &pa = PatchOf(ra), &pb = PatchOf(rb);
        if (std::fabs(pa.mParams[6] - pb.mParams[6]) <= mTol &&
            Parallel(pa.Axis(), pb.Axis(), 2.0 * pa.mParams[6]) &&
            AxisDistance(pb.Point(), pa.Point(), pa.Axis()) <= mTol)
            sets.Unite(a, b);
    }
    mWallOf.assign(nr, -1);
    for (std::size_t r = 0; r < nr; ++r) {
        if (!cylinder(r))
            continue;
        const auto root = static_cast<std::size_t>(sets.Find(static_cast<std::int64_t>(r)));
        if (root == r) {
            mWallOf[r] = static_cast<std::int64_t>(mWalls.size());
            mWalls.emplace_back();
        }
        mWallOf[r] = mWallOf[root];
        mWalls[static_cast<std::size_t>(mWallOf[r])].mRegions.push_back(r);
    }
    for (RhWall& w : mWalls) {
        MeasureWall(w);
        mResult.mNumBosses += w.mHole || w.mReason != HoleReason::None ? 0 : 1;
    }
}

// The wall's cylinder (its regions' by area), the side its material is on, its
// extent and how far its points lie from it.
void RhRun::MeasureWall(RhWall& rWall) const {
    const Vec3 along = PatchOf(rWall.mRegions.front()).Axis();
    double area = 0.0;
    Vec3 point{0.0, 0.0, 0.0}, axis{0.0, 0.0, 0.0};
    for (std::size_t r : rWall.mRegions) {
        const RhPatch& p = PatchOf(r);
        const double a = mRegions[r].mArea;
        const Vec3 d = p.Axis();
        axis = detail::vec3_add(axis,
                                detail::vec3_scale(d, detail::vec3_dot(d, along) < 0.0 ? -a : a));
        point = detail::vec3_add(point, detail::vec3_scale(p.Point(), a));
        rWall.mRadius += a * p.mParams[6];
        area += a;
        if (p.mDemoted)
            rWall.mReason = HoleReason::DemotedWall;
    }
    if (!(area > 0.0)) {
        rWall.mReason = HoleReason::AmbiguousWall;
        return;
    }
    rWall.mAxis = detail::vec3_normalize(axis);
    if (rWall.mAxis[rh_main_axis(rWall.mAxis)] < 0.0)
        rWall.mAxis = detail::vec3_scale(rWall.mAxis, -1.0);
    rWall.mPoint = detail::vec3_scale(point, 1.0 / area);
    rWall.mRadius /= area;

    double outward = 0.0;
    bool first = true;
    for (std::size_t r : rWall.mRegions)
        for (std::size_t f : mRegions[r].mFacets) {
            const auto b = static_cast<std::size_t>(mRings.mStart[f]);
            const auto e = static_cast<std::size_t>(mRings.mStart[f + 1]);
            Vec3 centre{0.0, 0.0, 0.0};
            for (std::size_t k = b; k < e; ++k) {
                const Vec3 d = detail::vec3_sub(PointAt(mRings.mNodes[k]), rWall.mPoint);
                const double h = detail::vec3_dot(d, rWall.mAxis);
                const Vec3 radial = detail::vec3_sub(d, detail::vec3_scale(rWall.mAxis, h));
                rWall.mResidual =
                    std::max(rWall.mResidual, std::fabs(detail::vec3_norm(radial) - rWall.mRadius));
                rWall.mLow = first ? h : std::min(rWall.mLow, h);
                rWall.mHigh = first ? h : std::max(rWall.mHigh, h);
                first = false;
                centre = detail::vec3_add(centre, radial);
            }
            outward += 0.5 * detail::vec3_dot(mNormal[f], detail::vec3_normalize(centre));
        }
    // A facet's normal and the direction from the axis agree or oppose; a
    // wall wound both ways averages out.
    const double side = outward / area;
    rWall.mHole = side < 0.0;
    if (std::fabs(side) < 0.5) {
        rWall.mHole = true;
        rWall.mReason = HoleReason::AmbiguousWall;
    }
}

// The wall's boundary as closed runs: two that go once round the axis are its
// rims, and anything else leaves it unclassified.
void RhRun::TraceRims(std::size_t W) {
    RhWall& wall = mWalls[W];
    struct Side {
        std::int64_t mTo, mRegion;
        std::size_t mEdge;
    };
    std::map<std::int64_t, Side> next;
    for (std::size_t r : wall.mRegions)
        for (std::size_t f : mRegions[r].mFacets) {
            const auto b = static_cast<std::size_t>(mRings.mStart[f]);
            const auto e = static_cast<std::size_t>(mRings.mStart[f + 1]);
            for (std::size_t k = b; k < e; ++k) {
                const std::int64_t u = mRings.mNodes[k], v = mRings.mNodes[k + 1 < e ? k + 1 : b];
                const std::size_t edge = mEdges.Find(u, v);
                if (mEdges.Count(edge) < 2) {
                    wall.mReason = HoleReason::OpenBoundary;
                    return;
                }
                const auto one = mEdges.At(edge, 0), two = mEdges.At(edge, 1);
                if (mEdges.Count(edge) > 2 || one.mForward == two.mForward) {
                    wall.mReason = HoleReason::AmbiguousWall;
                    return;
                }
                const std::int64_t other =
                    one.mFace == static_cast<std::int64_t>(f) ? two.mFace : one.mFace;
                const std::int64_t region = mRegionOf[static_cast<std::size_t>(other)];
                if (region >= 0 &&
                    mWallOf[static_cast<std::size_t>(region)] == static_cast<std::int64_t>(W))
                    continue;
                if (!next.emplace(u, Side{v, region, edge}).second) {
                    wall.mReason = HoleReason::InterruptedWall;  // the boundary touches itself
                    return;
                }
            }
        }
    const auto frame = rh_frame(wall.mAxis);
    const Vec3 &e1 = frame.first, &e2 = frame.second;
    std::vector<RhRim> rims;
    std::vector<std::vector<std::size_t>> edges;
    std::size_t runs = 0;
    while (!next.empty()) {
        const std::int64_t start = next.begin()->first;
        RhRim rim;
        std::vector<std::size_t> run;
        double turn = 0.0, low = 0.0, high = 0.0, previous = 0.0;
        std::int64_t v = start;
        do {
            const auto it = next.find(v);
            if (it == next.end()) {
                wall.mReason = HoleReason::AmbiguousWall;
                return;
            }
            const auto angle = [&](std::int64_t P, double& rHeight) {
                const Vec3 d = detail::vec3_sub(PointAt(P), wall.mPoint);
                rHeight = detail::vec3_dot(d, wall.mAxis);
                return std::atan2(detail::vec3_dot(d, e2), detail::vec3_dot(d, e1));
            };
            double h = 0.0;
            if (run.empty()) {
                previous = angle(v, h);
                low = high = h;
            }
            const double at = angle(it->second.mTo, h);
            turn += std::remainder(at - previous, 2.0 * kRhPi);
            previous = at;
            low = std::min(low, h);
            high = std::max(high, h);
            rim.mHeight += h;
            run.push_back(it->second.mEdge);
            // An unlabelled facet across the rim is no face at all.
            rim.mNeighbours.insert(it->second.mRegion < 0
                                       ? mRegions.size()
                                       : static_cast<std::size_t>(it->second.mRegion));
            v = it->second.mTo;
            next.erase(it);
        } while (v != start);
        ++runs;
        if (std::fabs(turn) < kRhPi)
            continue;
        rim.mHeight /= static_cast<double>(run.size());
        if (high - low > mTol)
            wall.mReason = HoleReason::ObliqueRim;
        rims.push_back(std::move(rim));
        edges.push_back(std::move(run));
    }
    if (rims.size() != 2 || runs != 2) {
        wall.mReason = rims.empty() ? HoleReason::PartialWall : HoleReason::InterruptedWall;
        return;
    }
    const std::size_t lower = rims[0].mHeight <= rims[1].mHeight ? 0 : 1;
    for (std::size_t end = 0; end < 2; ++end) {
        const std::size_t k = end == 0 ? lower : 1 - lower;
        wall.mRims[end] = rims[k];
        for (std::size_t edge : edges[k])
            mRimOfEdge[edge * 2 + end] = 2 * W + end;
    }
}

// Touching plane regions on one plane, and the rims and other faces each
// group borders. An edge between two walls' rims is keyed once per wall.
void RhRun::MakePlaneGroups() {
    const std::size_t nr = mRegions.size();
    const auto normal = [&](std::size_t R) {
        const Vec3 n = PatchOf(R).Axis();
        return detail::vec3_dot(n, mRegions[R].mNormal) < 0.0 ? detail::vec3_scale(n, -1.0) : n;
    };
    const auto plane = [&](std::int64_t R) {
        return R >= 0 && PatchOf(static_cast<std::size_t>(R)).mType == 1;
    };
    detail::UnionFind<std::int64_t> sets(nr);
    const auto pair_of = [&](std::size_t E) {
        return std::make_pair(mRegionOf[static_cast<std::size_t>(mEdges.At(E, 0).mFace)],
                              mRegionOf[static_cast<std::size_t>(mEdges.At(E, 1).mFace)]);
    };
    for (std::size_t e = 0; e < mEdges.NumEdges(); ++e) {
        if (mEdges.Count(e) != 2)
            continue;
        const auto [a, b] = pair_of(e);
        if (!plane(a) || !plane(b) || a == b || sets.Find(a) == sets.Find(b))
            continue;
        const auto ra = static_cast<std::size_t>(a), rb = static_cast<std::size_t>(b);
        const Vec3 na = normal(ra), nb = normal(rb);
        const Vec3 between = detail::vec3_sub(PatchOf(rb).Point(), PatchOf(ra).Point());
        if (detail::vec3_dot(na, nb) > 0.0 && Parallel(na, nb, 0.0) &&
            std::fabs(detail::vec3_dot(between, na)) <= mTol)
            sets.Unite(a, b);
    }
    mPlaneOf.assign(nr, -1);
    for (std::size_t r = 0; r < nr; ++r) {
        if (!plane(static_cast<std::int64_t>(r)))
            continue;
        const auto root = static_cast<std::size_t>(sets.Find(static_cast<std::int64_t>(r)));
        if (root == r) {
            mPlaneOf[r] = static_cast<std::int64_t>(mPlanes.size());
            mPlanes.emplace_back();
        }
        mPlaneOf[r] = mPlaneOf[root];
        mPlanes[static_cast<std::size_t>(mPlaneOf[r])].mRegions.push_back(r);
    }
    for (std::size_t e = 0; e < mEdges.NumEdges(); ++e) {
        std::int64_t groups[2] = {-1, -1};
        for (std::size_t k = 0; k < std::min<std::size_t>(2, mEdges.Count(e)); ++k) {
            const std::int64_t r = mRegionOf[static_cast<std::size_t>(mEdges.At(e, k).mFace)];
            groups[k] = r < 0 ? -1 : mPlaneOf[static_cast<std::size_t>(r)];
        }
        if (groups[0] == groups[1] && mEdges.Count(e) == 2)
            continue;
        for (std::int64_t g : groups) {
            if (g < 0)
                continue;
            RhPlaneGroup& r_group = mPlanes[static_cast<std::size_t>(g)];
            bool rim = false;
            for (std::size_t end = 0; end < 2; ++end) {
                const auto it = mRimOfEdge.find(e * 2 + end);
                if (it != mRimOfEdge.end()) {
                    r_group.mRims.insert(it->second);
                    rim = true;
                }
            }
            r_group.mOther = r_group.mOther || !rim;
        }
    }
}

void RhRun::ReadEnds(std::size_t W) {
    RhWall& wall = mWalls[W];
    for (std::size_t end = 0; end < 2; ++end) {
        wall.mEnds[end] = ReadEnd(W, end);
        if (wall.mReason != HoleReason::None)
            return;
    }
    for (std::size_t r : wall.mRegions)
        if (PatchOf(r).mSupport == static_cast<int>(HoleSupport::Inferred))
            wall.mReason = HoleReason::InferredFace;
}

RhEnd RhRun::ReadEnd(std::size_t W, std::size_t End) {
    RhWall& wall = mWalls[W];
    const auto bad = [&](HoleReason Why) {
        wall.mReason = Why;
        return RhEnd::Bad;
    };
    const Vec3 outward = detail::vec3_scale(wall.mAxis, End == 0 ? -1.0 : 1.0);
    std::int64_t group = -1;
    int facing = 0;
    for (std::size_t r : wall.mRims[End].mNeighbours) {
        if (r >= mRegions.size())
            return bad(HoleReason::NonPlanarRim);
        const RhPatch& p = PatchOf(r);
        if (p.mDemoted)
            return bad(HoleReason::DemotedNeighbour);
        if (p.mType != 1)
            return bad(HoleReason::NonPlanarRim);
        if (!Parallel(p.Axis(), wall.mAxis, std::max(2.0 * wall.mRadius, wall.Depth())))
            return bad(HoleReason::ObliqueRim);
        if (p.mSupport == static_cast<int>(HoleSupport::Inferred))
            return bad(HoleReason::InferredFace);
        const int way = detail::vec3_dot(mRegions[r].mNormal, outward) > 0.0 ? 1 : -1;
        if ((group >= 0 && group != mPlaneOf[r]) || (facing != 0 && facing != way))
            return bad(HoleReason::NonPlanarRim);
        group = mPlaneOf[r];
        facing = way;
    }
    const RhPlaneGroup& plane = mPlanes[static_cast<std::size_t>(group)];
    wall.mPlanes[End] = static_cast<std::size_t>(group);
    // The one other rim the plane borders, when that is all it borders.
    if (!plane.mOther && plane.mRims.size() == 2 && plane.mRims.count(2 * W + End)) {
        const std::size_t rim =
            *plane.mRims.begin() == 2 * W + End ? *plane.mRims.rbegin() : *plane.mRims.begin();
        const RhWall& next = mWalls[rim / 2];
        const bool coaxial = rim / 2 != W && Parallel(next.mAxis, wall.mAxis, wall.Depth()) &&
                             AxisDistance(next.mPoint, wall.mPoint, wall.mAxis) <= mTol;
        const bool wider = next.mRadius > wall.mRadius;
        if (coaxial && wider == (facing > 0)) {
            wall.mNext[End] = rim / 2;
            return RhEnd::Step;
        }
    }
    if (facing > 0)
        return RhEnd::Opening;
    if (!plane.mOther && plane.mRims.size() == 1)
        return RhEnd::Floor;
    return bad(HoleReason::FloorFeatures);
}

// The walls joined by shoulders, as holes, in the order of their positions.
void RhRun::MakeHoles() {
    detail::UnionFind<std::int64_t> sets(mWalls.size());
    for (std::size_t w = 0; w < mWalls.size(); ++w)
        for (std::size_t end = 0; end < 2; ++end)
            if (mWalls[w].mEnds[end] == RhEnd::Step)
                sets.Unite(static_cast<std::int64_t>(w),
                           static_cast<std::int64_t>(mWalls[w].mNext[end]));
    std::map<std::int64_t, std::vector<std::size_t>> chains;
    for (std::size_t w = 0; w < mWalls.size(); ++w)
        if (mWalls[w].mHole)
            chains[sets.Find(static_cast<std::int64_t>(w))].push_back(w);
    std::vector<RecognizedHole> holes;
    std::vector<std::vector<std::size_t>> regions;
    std::vector<Vec3> at;
    for (auto& r_chain : chains) {
        std::vector<std::size_t> own;
        holes.push_back(MakeHole(std::move(r_chain.second), own));
        regions.push_back(std::move(own));
        at.push_back(holes.back().mCentre);
    }
    std::vector<std::size_t> order(holes.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    rh_position_order(at, mTol, 0, order.begin(), order.end());
    for (std::size_t k : order) {
        mResult.mNumClassified += holes[k].mKind != HoleKind::Unclassified ? 1 : 0;
        mResult.mHoles.push_back(std::move(holes[k]));
        mHoleRegions.push_back(std::move(regions[k]));
    }
}

RecognizedHole RhRun::MakeHole(std::vector<std::size_t> Chain, std::vector<std::size_t>& rRegions) {
    RecognizedHole hole;
    // The walls from one end of the chain to the other, and which end of
    // each is met first.
    std::vector<std::pair<std::size_t, std::size_t>> walk;
    HoleReason why = HoleReason::None;
    for (std::size_t w : Chain) {
        const HoleReason r = mWalls[w].mReason;
        if (r != HoleReason::None && (why == HoleReason::None || r < why))
            why = r;
    }
    if (why == HoleReason::None) {
        std::size_t w = Chain.front(), enter = 0;
        for (std::size_t c : Chain)
            for (std::size_t end = 0; end < 2; ++end)
                if (mWalls[c].mEnds[end] != RhEnd::Step) {
                    w = c;
                    enter = end;
                }
        while (walk.size() < Chain.size()) {
            walk.emplace_back(w, enter);
            const std::size_t leave = 1 - enter;
            if (mWalls[w].mEnds[leave] != RhEnd::Step)
                break;
            const std::size_t next = mWalls[w].mNext[leave];
            enter = mWalls[next].mEnds[0] == RhEnd::Step && mWalls[next].mNext[0] == w ? 0 : 1;
            w = next;
        }
        if (walk.size() != Chain.size())
            why = HoleReason::AmbiguousWall;
    }
    const auto turn_round = [&] {
        std::reverse(walk.begin(), walk.end());
        for (auto& r_step : walk)
            r_step.second = 1 - r_step.second;
    };
    if (why == HoleReason::None) {
        const auto last_end = [&] {
            return mWalls[walk.back().first].mEnds[1 - walk.back().second];
        };
        if (mWalls[walk.front().first].mEnds[walk.front().second] == RhEnd::Floor)
            turn_round();
        const RhEnd from = mWalls[walk.front().first].mEnds[walk.front().second];
        hole.mThrough = from == RhEnd::Opening && last_end() == RhEnd::Opening;
        if (from != RhEnd::Opening)
            why = HoleReason::Enclosed;
        // Down to the narrowest step and, for a through hole, up again.
        bool widening = false;
        for (std::size_t k = 1; k < walk.size(); ++k) {
            const bool up = mWalls[walk[k].first].mRadius > mWalls[walk[k - 1].first].mRadius;
            if (why == HoleReason::None && ((widening && !up) || (up && !hole.mThrough)))
                why = HoleReason::Undercut;
            widening = widening || up;
        }
    }
    if (why == HoleReason::None) {
        // A through hole is entered at its wider end, or along its axis.
        const double a = mWalls[walk.front().first].mRadius, b = mWalls[walk.back().first].mRadius;
        if (hole.mThrough && (std::fabs(a - b) > mTol ? b > a : walk.front().second == 1))
            turn_round();
    }

    double area = 0.0;
    const RhWall& lead = mWalls[why == HoleReason::None ? walk.front().first : Chain.front()];
    const double lead_way = why == HoleReason::None && walk.front().second == 1 ? -1.0 : 1.0;
    const Vec3 ahead = detail::vec3_scale(lead.mAxis, lead_way);
    Vec3 axis{0.0, 0.0, 0.0};
    std::set<std::int64_t> patches, faces;
    std::set<std::size_t> planes;
    int support = -1;
    const auto take = [&](std::size_t R) {
        rRegions.push_back(R);
        patches.insert(PatchOf(R).mLabel);
        faces.insert(PatchOf(R).mFaces.begin(), PatchOf(R).mFaces.end());
        support = std::max(support, PatchOf(R).mSupport);
    };
    for (std::size_t w : Chain) {
        const RhWall& wall = mWalls[w];
        double own = 0.0;
        for (std::size_t r : wall.mRegions) {
            take(r);
            own += mRegions[r].mArea;
        }
        axis = detail::vec3_add(
            axis,
            detail::vec3_scale(wall.mAxis, detail::vec3_dot(wall.mAxis, ahead) < 0.0 ? -own : own));
        area += own;
        hole.mResidual = std::max(hole.mResidual, wall.mResidual);
        for (std::size_t end = 0; end < 2; ++end)
            if (wall.mEnds[end] == RhEnd::Step || wall.mEnds[end] == RhEnd::Floor)
                planes.insert(wall.mPlanes[end]);
    }
    for (std::size_t p : planes)
        for (std::size_t r : mPlanes[p].mRegions)
            take(r);
    hole.mAxis = area > 0.0 ? detail::vec3_normalize(axis) : ahead;
    hole.mPatches.assign(patches.begin(), patches.end());
    hole.mFaces.assign(faces.begin(), faces.end());
    hole.mSupport = static_cast<HoleSupport>(std::clamp(support, -1, 2));
    hole.mReason = why;
    if (why != HoleReason::None) {
        hole.mThrough = false;
        hole.mCentre = lead.At(0.5 * (lead.mLow + lead.mHigh));
        double least = lead.mRadius;
        for (std::size_t w : Chain) {
            least = std::min(least, mWalls[w].mRadius);
            const HoleStep step{2.0 * mWalls[w].mRadius, mWalls[w].mHigh - mWalls[w].mLow};
            if (Chain.size() == 1)
                hole.mSteps.push_back(step);
        }
        hole.mDiameter = 2.0 * least;
        hole.mDepth = Chain.size() == 1 ? hole.mSteps.front().mDepth : 0.0;
        return hole;
    }
    hole.mKind = walk.size() > 1 ? HoleKind::Counterbore
                 : hole.mThrough ? HoleKind::Through
                                 : HoleKind::Blind;
    hole.mCentre = lead.At(lead.mRims[walk.front().second].mHeight);
    hole.mDiameter = 2.0 * lead.mRadius;
    for (const auto& r_step : walk) {
        const RhWall& wall = mWalls[r_step.first];
        hole.mSteps.push_back({2.0 * wall.mRadius, wall.Depth()});
        hole.mDiameter = std::min(hole.mDiameter, 2.0 * wall.mRadius);
        hole.mDepth += wall.Depth();
    }
    return hole;
}

// The classified holes gathered by direction, opening plane and steps, each
// gathering searched for patterns.
void RhRun::MakePatterns() {
    const std::vector<RecognizedHole>& holes = mResult.mHoles;
    std::vector<std::vector<std::size_t>> groups;
    for (std::size_t h = 0; h < holes.size(); ++h) {
        const RecognizedHole& a = holes[h];
        if (a.mKind == HoleKind::Unclassified)
            continue;
        bool placed = false;
        for (std::vector<std::size_t>& r_group : groups) {
            const RecognizedHole& b = holes[r_group.front()];
            bool same =
                a.mKind == b.mKind && a.mThrough == b.mThrough &&
                a.mSteps.size() == b.mSteps.size() && detail::vec3_dot(a.mAxis, b.mAxis) > 0.0 &&
                Parallel(a.mAxis, b.mAxis, std::max(a.mDepth, a.mDiameter)) &&
                std::fabs(detail::vec3_dot(detail::vec3_sub(a.mCentre, b.mCentre), b.mAxis)) <=
                    mTol;
            for (std::size_t s = 0; same && s < a.mSteps.size(); ++s)
                same = 0.5 * std::fabs(a.mSteps[s].mDiameter - b.mSteps[s].mDiameter) <= mTol &&
                       std::fabs(a.mSteps[s].mDepth - b.mSteps[s].mDepth) <= mTol;
            if (same) {
                r_group.push_back(h);
                placed = true;
                break;
            }
        }
        if (!placed)
            groups.push_back({h});
    }
    for (const std::vector<std::size_t>& r_group : groups) {
        if (r_group.size() > kRhMaxGroup)
            log::warn(
                "recognize_holes: {} alike holes on one plane are not searched for patterns (at "
                "most {})",
                r_group.size(), kRhMaxGroup);
        else if (r_group.size() >= 3)
            AddPatterns(r_group);
    }
}

void RhRun::AddPatterns(const std::vector<std::size_t>& rGroup) {
    std::vector<RecognizedHole>& holes = mResult.mHoles;
    Vec3 sum{0.0, 0.0, 0.0};
    for (std::size_t h : rGroup)
        sum = detail::vec3_add(sum, holes[h].mAxis);
    const Vec3 axis = detail::vec3_normalize(sum);
    const auto frame = rh_frame(axis);
    const Vec3 e1 = frame.first, e2 = frame.second;
    const Vec3 origin = holes[rGroup.front()].mCentre;
    std::vector<detail::PatternPoint> pts;
    for (std::size_t h : rGroup) {
        const Vec3 d = detail::vec3_sub(holes[h].mCentre, origin);
        pts.push_back({detail::vec3_dot(d, e1), detail::vec3_dot(d, e2)});
    }
    const auto turn = [&](const detail::PatternPoint& rP) {
        return detail::vec3_add(detail::vec3_scale(e1, rP[0]), detail::vec3_scale(e2, rP[1]));
    };
    const auto lift = [&](const detail::PatternPoint& rP) {
        return detail::vec3_add(origin, turn(rP));
    };
    for (const detail::PointPattern& p : detail::find_point_patterns(pts, mTol)) {
        const auto id = static_cast<std::int64_t>(mResult.mPatterns.size());
        HolePattern out;
        out.mModel = p.mIsGrid && p.mIsCircle ? HolePatternModel::Ambiguous
                     : p.mIsGrid              ? HolePatternModel::Grid
                                              : HolePatternModel::Circle;
        out.mAxis = axis;
        out.mResidual = p.mResidual;
        for (std::size_t m : p.mMembers) {
            RecognizedHole& hole = holes[rGroup[m]];
            hole.mPattern = id;
            out.mMembers.push_back(static_cast<std::int64_t>(rGroup[m]));
            out.mDiameter += hole.mDiameter;
            out.mDepth += hole.mDepth;
        }
        out.mDiameter /= static_cast<double>(p.mMembers.size());
        out.mDepth /= static_cast<double>(p.mMembers.size());
        for (std::size_t s : p.mMissing)
            out.mMissing.push_back(lift(p.SitePoint(s)));
        for (const detail::PatternOutlier& o : p.mOutliers)
            out.mOutliers.push_back({static_cast<std::int64_t>(rGroup[o.mPoint]), o.mDistance,
                                     lift(p.SitePoint(o.mSite))});
        if (p.mIsGrid) {
            out.mGridCount = {p.mGrid.mCount[0], p.mGrid.mCount[1]};
            out.mGridPitch = p.mGrid.mPitch;
            out.mGridOrigin = lift(p.mGrid.mOrigin);
            out.mGridDirection = turn(p.mGrid.mU);
        }
        if (p.mIsCircle) {
            const detail::PointCircle& c = p.mCircle;
            out.mCircleCount = c.mCount;
            out.mCircleRadius = c.mRadius;
            out.mCircleCentre = lift(c.mCentre);
            out.mCircleStart = lift({c.mCentre[0] + c.mRadius * std::cos(c.mPhase),
                                     c.mCentre[1] + c.mRadius * std::sin(c.mPhase)});
        }
        mResult.mPatterns.push_back(std::move(out));
    }
}

void RhRun::WriteData() {
    mResult.mMesh = detail::clone_mesh(mrSkin);
    const std::vector<std::int64_t> bases = detail::block_bases(mrSkin);
    std::vector<std::int64_t> of(static_cast<std::size_t>(detail::total_cells(bases)), -1);
    for (std::size_t h = 0; h < mHoleRegions.size(); ++h)
        for (std::size_t r : mHoleRegions[h])
            for (std::size_t f : mRegions[r].mFacets)
                of[static_cast<std::size_t>(mRings.mCell[f])] = static_cast<std::int64_t>(h);
    std::vector<NDArray> ids, kinds, patterns;
    for (std::size_t b = 0; b < mrSkin.NumCellBlocks(); ++b) {
        const std::size_t nc = mrSkin.Cells(b).NumCells();
        NDArray id = NDArray::Uninit(DType::Int64, {nc});
        NDArray kind = NDArray::Uninit(DType::Int64, {nc});
        NDArray pattern = NDArray::Uninit(DType::Int64, {nc});
        for (std::size_t c = 0; c < nc; ++c) {
            const std::int64_t h = of[static_cast<std::size_t>(bases[b]) + c];
            const RecognizedHole* p_hole =
                h < 0 ? nullptr : &mResult.mHoles[static_cast<std::size_t>(h)];
            id.As<std::int64_t>()[c] = h;
            kind.As<std::int64_t>()[c] =
                p_hole == nullptr ? -1 : static_cast<std::int64_t>(p_hole->mKind);
            pattern.As<std::int64_t>()[c] = p_hole == nullptr ? -1 : p_hole->mPattern;
        }
        ids.push_back(std::move(id));
        kinds.push_back(std::move(kind));
        patterns.push_back(std::move(pattern));
    }
    mResult.mMesh.AddCellData(kHoleIdName, std::move(ids));
    mResult.mMesh.AddCellData(kHoleKindName, std::move(kinds));
    mResult.mMesh.AddCellData(kHolePatternName, std::move(patterns));
}

}  // namespace

const char* hole_kind_name(HoleKind Kind) noexcept {
    switch (Kind) {
        case HoleKind::Unclassified:
            return "unclassified";
        case HoleKind::Through:
            return "through";
        case HoleKind::Blind:
            return "blind";
        case HoleKind::Counterbore:
            return "counterbore";
    }
    return "";
}

const char* hole_reason_name(HoleReason Reason) noexcept {
    switch (Reason) {
        case HoleReason::None:
            return "";
        case HoleReason::OpenBoundary:
            return "open_boundary";
        case HoleReason::AmbiguousWall:
            return "ambiguous_wall";
        case HoleReason::PartialWall:
            return "partial_wall";
        case HoleReason::InterruptedWall:
            return "interrupted_wall";
        case HoleReason::DemotedWall:
            return "demoted_wall";
        case HoleReason::DemotedNeighbour:
            return "demoted_neighbour";
        case HoleReason::NonPlanarRim:
            return "non_planar_rim";
        case HoleReason::ObliqueRim:
            return "oblique_rim";
        case HoleReason::FloorFeatures:
            return "floor_features";
        case HoleReason::InferredFace:
            return "inferred_face";
        case HoleReason::Undercut:
            return "undercut";
        case HoleReason::Enclosed:
            return "enclosed";
    }
    return "";
}

const char* hole_support_name(HoleSupport Support) noexcept {
    switch (Support) {
        case HoleSupport::Unknown:
            return "unknown";
        case HoleSupport::Measured:
            return "measured";
        case HoleSupport::Partial:
            return "partial";
        case HoleSupport::Inferred:
            return "inferred";
    }
    return "";
}

const char* hole_pattern_model_name(HolePatternModel Model) noexcept {
    switch (Model) {
        case HolePatternModel::Grid:
            return "grid";
        case HolePatternModel::Circle:
            return "circle";
        case HolePatternModel::Ambiguous:
            return "ambiguous";
    }
    return "";
}

RecognizeHolesResult recognize_holes(const Mesh& rSkin, const RecognizeHolesOptions& rOptions) {
    return RhRun(rSkin, nullptr, rOptions).Run();
}

RecognizeHolesResult recognize_holes(const Mesh& rSkin, const Mesh& rSolid,
                                     const RecognizeHolesOptions& rOptions) {
    return RhRun(rSkin, &rSolid, rOptions).Run();
}

}  // namespace meshioplusplus
