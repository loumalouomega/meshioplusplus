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
// Sweep a profile along a rail in parallel-transport frames (sweep_path,
// roadmap 16.2.1) or through matching sections (loft, 16.2.2), on the sweep
// `extrude` uses. See operations/sweep_path.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "../detail/cdt2d.hpp"
#include "../detail/hermite_spline.hpp"
#include "../detail/layer_sweep.hpp"
#include "../detail/polyline_chain.hpp"
#include "../detail/sweep_topology.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr double kSpRadians = std::numbers::pi / 180.0;

[[noreturn]] void sp_fail(const std::string& rOp, const std::string& rWhat) {
    throw std::invalid_argument("meshio++: " + rOp + ": " + rWhat);
}

Vec3 sp_unit(const Vec3& rV) {
    return detail::vec3_scale(rV, 1.0 / detail::vec3_norm(rV));
}

/// rV turned by the least rotation taking the unit vector rA to rB. The two are
/// not opposite.
Vec3 sp_transport(const Vec3& rV, const Vec3& rA, const Vec3& rB) {
    const Vec3 axis = detail::vec3_cross(rA, rB);
    const double c = detail::vec3_dot(rA, rB);
    // Rodrigues with sin times the unit axis = axis, 1 - cos = |axis|^2 / (1 + cos).
    const Vec3 v1 = detail::vec3_cross(axis, rV);
    const Vec3 v2 = detail::vec3_cross(axis, v1);
    return detail::vec3_add(detail::vec3_add(rV, v1), detail::vec3_scale(v2, 1.0 / (1.0 + c)));
}

/// rV turned about the unit axis by an angle.
Vec3 sp_turn(const Vec3& rV, const Vec3& rAxis, double Angle) {
    if (Angle == 0.0)
        return rV;
    const double c = std::cos(Angle), s = std::sin(Angle);
    const Vec3 k = detail::vec3_cross(rAxis, rV);
    return detail::vec3_add(detail::vec3_add(detail::vec3_scale(rV, c), detail::vec3_scale(k, s)),
                            detail::vec3_scale(rAxis, detail::vec3_dot(rAxis, rV) * (1.0 - c)));
}

/// A place on the rail: where, the profile's axes there and the arc length so
/// far as a fraction.
struct SpStation {
    Vec3 mX{};
    Vec3 mT{}, mN{}, mB{};
    double mS = 0.0;
};

struct SpRail {
    std::vector<SpStation> mStations;  ///< L + 1 of them; the last of a closed one is the first
    double mLength = 0.0;
    double mHolonomyDeg = 0.0;
};

// The stations and their tangents.
SpRail sp_stations(const std::vector<Vec3>& rP, bool Closed, bool Smooth, int Subdivisions) {
    const std::size_t k = rP.size();
    const std::size_t segments = Closed ? k : k - 1;
    const auto per = static_cast<std::size_t>(Subdivisions) + 1;
    std::vector<Vec3> dir(segments);
    std::vector<double> t(segments + 1, 0.0);
    for (std::size_t s = 0; s < segments; ++s) {
        const Vec3 d = detail::vec3_sub(rP[(s + 1) % k], rP[s]);
        const double len = detail::vec3_norm(d);
        t[s + 1] = t[s] + len;
        dir[s] = detail::vec3_scale(d, 1.0 / len);
    }
    SpRail rail;
    std::vector<double> y, slopes;
    if (Smooth) {
        y.reserve(3 * k);
        for (const Vec3& r_p : rP)
            y.insert(y.end(), r_p.begin(), r_p.end());
        slopes = detail::hermite_slopes(detail::HermiteKind::Cubic, t, y, 3, Closed);
    }
    const auto corner = [&](std::size_t I) {
        if (!Closed && (I == 0 || I == segments))
            return dir[I == 0 ? 0 : segments - 1];
        const Vec3 sum = detail::vec3_add(dir[(I + segments - 1) % segments], dir[I % segments]);
        if (!(detail::vec3_norm(sum) > 1e-6))
            sp_fail("sweep_path", "the rail doubles back at point " + std::to_string(I % k));
        return sp_unit(sum);
    };
    for (std::size_t s = 0; s <= segments; ++s) {
        const std::size_t inner = s == segments ? 1 : per;
        for (std::size_t j = 0; j < inner; ++j) {
            SpStation st;
            if (s == segments && Closed) {
                rail.mStations.push_back(rail.mStations.front());
                continue;
            }
            const std::size_t span = std::min(s, segments - 1);
            const double u = t[s] + (s == segments ? 0.0
                                                   : (t[s + 1] - t[s]) * static_cast<double>(j) /
                                                         static_cast<double>(per));
            if (Smooth) {
                Vec3 d{};
                detail::hermite_eval(t, y, slopes, 3, span, u, st.mX.data(), d.data());
                if (!(detail::vec3_norm(d) > 0.0))
                    sp_fail("sweep_path",
                            "the smoothed rail has no direction near point " + std::to_string(s));
                st.mT = sp_unit(d);
            } else {
                st.mT = j == 0 ? corner(s) : dir[s];
                st.mX = rP[s % k];
                if (j > 0)
                    st.mX = detail::vec3_add(rP[s], detail::vec3_scale(dir[s], u - t[s]));
            }
            if (s == segments)
                st.mX = rP[s % k];
            rail.mStations.push_back(st);
        }
    }
    double length = 0.0;
    for (std::size_t i = 1; i < rail.mStations.size(); ++i) {
        length +=
            detail::vec3_norm(detail::vec3_sub(rail.mStations[i].mX, rail.mStations[i - 1].mX));
        rail.mStations[i].mS = length;
    }
    for (SpStation& r_s : rail.mStations)
        r_s.mS /= length;
    rail.mStations.back().mS = 1.0;
    rail.mLength = length;
    return rail;
}

// The frames: transported, then the holonomy of a closed rail and the twist
// spread along the arc length.
void sp_frames(SpRail& rRail, const SweepPathOptions& rO) {
    std::vector<SpStation>& r_st = rRail.mStations;
    const Vec3 t0 = r_st[0].mT;
    Vec3 up = rO.mUp;
    if (!(detail::vec3_norm(up) > 0.0)) {
        up = {1.0, 0.0, 0.0};
        if (std::abs(t0[0]) > 0.9)
            up = {0.0, 1.0, 0.0};
    }
    Vec3 n = detail::vec3_sub(up, detail::vec3_scale(t0, detail::vec3_dot(up, t0)));
    if (!(detail::vec3_norm(n) > 1e-9 * detail::vec3_norm(up)))
        sp_fail("sweep_path", "up runs along the rail's start");
    n = sp_unit(n);
    r_st[0].mN = n;
    for (std::size_t i = 1; i < r_st.size(); ++i) {
        const Vec3& a = r_st[i - 1].mT;
        const Vec3& b = r_st[i].mT;
        if (detail::vec3_dot(a, b) < -1.0 + 1e-9)
            sp_fail("sweep_path", "the rail doubles back at station " + std::to_string(i));
        n = sp_transport(n, a, b);
        // Rounding must not tilt the frame along a long rail.
        n = sp_unit(detail::vec3_sub(n, detail::vec3_scale(b, detail::vec3_dot(n, b))));
        r_st[i].mN = n;
    }
    double defect = 0.0;
    if (rO.mClosed) {
        const Vec3 b0 = detail::vec3_cross(t0, r_st[0].mN);
        defect = std::atan2(detail::vec3_dot(n, b0), detail::vec3_dot(n, r_st[0].mN));
        rRail.mHolonomyDeg = defect / kSpRadians;
    }
    for (SpStation& r_s : r_st) {
        r_s.mN = sp_turn(r_s.mN, r_s.mT, (rO.mTwistDeg * kSpRadians - defect) * r_s.mS);
        r_s.mB = detail::vec3_cross(r_s.mT, r_s.mN);
    }
}

// Count the folded volume cells and refuse them unless allowed.
void sp_check_folded(const std::string& rOp, bool Allow, SweepPathResult& rRes) {
    const Mesh& r_mesh = rRes.mSweep.mMesh;
    if (rRes.mSweep.mMinScaledJacobian > 0.0)
        return;
    const detail::DoubleView pts(r_mesh.Points());
    std::int64_t first_layer = std::numeric_limits<std::int64_t>::max();
    for (const auto cb : r_mesh.CellRange()) {
        const std::size_t k = cb.NodesPerCell(), nc = cb.NumCells();
        if (cb.Type() != "wedge" && cb.Type() != "hexahedron")
            continue;
        const detail::Int64View conn(cb.Conn());
        const std::size_t per_layer = nc / static_cast<std::size_t>(rRes.mNumLayers);
        for (std::size_t c = 0; c < nc; ++c) {
            detail::LayerSweepCell cell;
            for (std::size_t i = 0; i < k; ++i)
                cell.mNodes[i] = conn[c * k + i];
            if (detail::layer_cell_scaled_jacobian(pts.Data(), cell, static_cast<int>(k)) > 0.0)
                continue;
            ++rRes.mNumFolded;
            first_layer = std::min(first_layer, static_cast<std::int64_t>(c / per_layer) + 1);
        }
    }
    if (rRes.mNumFolded == 0)
        return;
    const std::string what = std::to_string(rRes.mNumFolded) +
                             " cell(s) fold, the first in layer " + std::to_string(first_layer);
    if (!Allow)
        sp_fail(rOp, what +
                         ": the profile is wider than the path's radius of curvature there "
                         "(thin the profile, smooth the path, or allow folded cells)");
    rRes.mSweep.mWarnings.push_back(what);
}

// The triangles closing one end of a tube: the loops of lines, whose points
// stand at rId of the output, triangulated in their best plane. Wound against
// (or, at the top, along) the lines.
std::vector<std::array<std::int64_t, 3>> sp_cap(
    const std::vector<detail::PolylineChain>& rLoops, const std::vector<std::int64_t>& rId,
    const double* pX, const std::vector<std::array<std::int64_t, 2>>& rLines, bool Top,
    std::string& rWhy) {
    const auto at = [&](std::int64_t P) {
        const auto i = static_cast<std::size_t>(rId[static_cast<std::size_t>(P)]);
        return Vec3{pX[3 * i], pX[3 * i + 1], pX[3 * i + 2]};
    };
    Vec3 normal{0.0, 0.0, 0.0};
    double best = 0.0;
    for (const auto& r_l : rLoops) {
        Vec3 nrm{0.0, 0.0, 0.0};
        const Vec3 o = at(r_l.mPoints[0]);
        for (std::size_t i = 0; i + 1 < r_l.mPoints.size(); ++i)
            nrm = detail::vec3_add(nrm,
                                   detail::vec3_cross(detail::vec3_sub(at(r_l.mPoints[i]), o),
                                                      detail::vec3_sub(at(r_l.mPoints[i + 1]), o)));
        if (detail::vec3_norm(nrm) > best) {
            best = detail::vec3_norm(nrm);
            normal = nrm;
        }
    }
    std::vector<std::array<std::int64_t, 3>> out;
    if (!(best > 0.0)) {
        rWhy = "the loop has no area";
        return out;
    }
    normal = sp_unit(normal);
    std::size_t axis = 0;
    for (std::size_t c = 1; c < 3; ++c)
        if (std::abs(normal[c]) < std::abs(normal[axis]))
            axis = c;
    Vec3 e{0.0, 0.0, 0.0};
    e[axis] = 1.0;
    const Vec3 u = sp_unit(detail::vec3_cross(e, normal));
    const Vec3 v = detail::vec3_cross(normal, u);
    const Vec3 origin = at(rLoops[0].mPoints[0]);
    std::vector<std::vector<detail::Cdt2d::Vec2>> loops;
    std::map<std::array<double, 2>, std::int64_t> id_of;
    for (const auto& r_l : rLoops) {
        std::vector<detail::Cdt2d::Vec2> loop;
        for (std::size_t i = 0; i + 1 < r_l.mPoints.size(); ++i) {
            const Vec3 d = detail::vec3_sub(at(r_l.mPoints[i]), origin);
            loop.push_back({detail::vec3_dot(d, u), detail::vec3_dot(d, v)});
            id_of.emplace(std::array<double, 2>{loop.back()[0], loop.back()[1]}, r_l.mPoints[i]);
        }
        loops.push_back(std::move(loop));
    }
    const detail::Cdt2dPolygon poly = detail::cdt2d_triangulate_polygon(loops, 0.0, 0.0);
    if (poly.mStatus != detail::Cdt2dStatus::Ok) {
        rWhy = std::string(detail::cdt2d_status_name(poly.mStatus)) + ": " + poly.mWhy;
        return out;
    }
    // Which way the lines run along the triangulation: +1 when a counter-
    // clockwise triangle walks a line its own way.
    std::map<std::array<std::int64_t, 2>, int> along;
    for (const auto& r_l : rLines)
        along.emplace(r_l, 1);
    std::int64_t with = 0;
    for (const auto& r_t : poly.mTriangles) {
        std::array<std::int64_t, 3> tri{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& r_p = poly.mPoints[static_cast<std::size_t>(r_t[i])];
            const auto it = id_of.find({r_p[0], r_p[1]});
            if (it == id_of.end()) {
                rWhy = "its triangulation added points";
                return {};
            }
            tri[i] = it->second;
        }
        for (std::size_t i = 0; i < 3; ++i) {
            with += along.count({tri[i], tri[(i + 1) % 3]}) > 0 ? 1 : 0;
            with -= along.count({tri[(i + 1) % 3], tri[i]}) > 0 ? 1 : 0;
        }
        out.push_back(tri);
    }
    const bool flip = Top ? with < 0 : with > 0;
    for (auto& r_t : out) {
        if (flip)
            std::swap(r_t[1], r_t[2]);
        for (std::int64_t& r_p : r_t)
            r_p = rId[static_cast<std::size_t>(r_p)];
    }
    return out;
}

// Close the ends of a swept closed curve: triangles appended as one block, with
// the data of the first cell and named by the Cell regions `bottom` and `top`
// in place of the Side regions of those names.
void sp_cap_ends(const Mesh& rMesh, const detail::SweepProfile& rPr, const std::string& rOp,
                 SweepPathResult& rRes) {
    const std::size_t n = rMesh.NumPoints();
    const std::vector<detail::PolylineChain> chains = detail::polyline_chains(rPr.mLines, n);
    for (const auto& r_c : chains)
        if (!r_c.mClosed)
            return;
    if (chains.empty())
        return;
    Mesh& r_in = rRes.mSweep.mMesh;
    const auto quads = r_in.Cells(0);
    const std::size_t nc = quads.NumCells(), nl = rPr.mLines.size();
    std::vector<std::int64_t> bottom(n), top(n);
    for (std::size_t p = 0; p < n; ++p)
        bottom[p] = top[p] = static_cast<std::int64_t>(p);
    {
        const detail::Int64View conn(quads.Conn());
        for (std::size_t l = 0; l < nl; ++l) {
            // [a, b, b', a'] of the last layer, in the lines' order.
            const std::size_t c = nc - nl + l;
            top[static_cast<std::size_t>(rPr.mLines[l][0])] = conn[4 * c + 3];
            top[static_cast<std::size_t>(rPr.mLines[l][1])] = conn[4 * c + 2];
        }
    }
    const detail::DoubleView pts(r_in.Points());
    std::string why;
    std::vector<std::array<std::int64_t, 3>> first =
        sp_cap(chains, bottom, pts.Data(), rPr.mLines, false, why);
    std::vector<std::array<std::int64_t, 3>> last;
    if (!first.empty())
        last = sp_cap(chains, top, pts.Data(), rPr.mLines, true, why);
    if (first.empty() || last.empty()) {
        rRes.mSweep.mWarnings.push_back("the ends are left open (" + why + ")");
        return;
    }
    const std::size_t nt = first.size() + last.size();
    Mesh out;
    out.AssignPoints(detail::data_owned_copy(r_in.Points()));
    out.AddCellBlock("quad", detail::data_owned_copy(quads.Conn()));
    NDArray conn(DType::Int64, {nt, std::size_t{3}});
    std::int64_t* q = conn.As<std::int64_t>();
    for (const auto* p_list : {&first, &last})
        for (const auto& r_t : *p_list)
            q = std::copy(r_t.begin(), r_t.end(), q);
    out.AddCellBlock("triangle", std::move(conn));
    for (const std::string& name : r_in.PointDataNames())
        out.AddPointData(name, detail::data_owned_copy(r_in.PointData(name)));
    // Cell data: the first cell's at the bottom, the last layer's first at the top.
    std::vector<std::int64_t> from(nt, 0);
    for (std::size_t i = first.size(); i < nt; ++i)
        from[i] = static_cast<std::int64_t>(nc - nl);
    for (const std::string& name : r_in.CellDataNames()) {
        std::vector<NDArray> arrays;
        arrays.push_back(detail::data_owned_copy(r_in.CellData(name, 0)));
        arrays.push_back(detail::subset_gather_rows(r_in.CellData(name, 0), from));
        out.AddCellData(name, std::move(arrays));
    }
    for (const std::string& name : r_in.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(r_in.FieldData(name)));
    for (std::size_t i = 0; i < r_in.NumRegions(); ++i) {
        const Region& r_r = r_in.Region(i);
        const bool from_input = [&] {
            for (std::size_t j = 0; j < rMesh.NumRegions(); ++j)
                if (rMesh.Region(j).mName == r_r.mName)
                    return true;
            return false;
        }();
        if (!from_input && (r_r.mName == "bottom" || r_r.mName == "top"))
            continue;
        out.AddRegion(Region(r_r.mName, r_r.mKind, r_r.mDim, r_r.mTag,
                             detail::data_owned_copy(r_r.mEntries)));
    }
    for (const bool is_top : {false, true}) {
        const std::string name = is_top ? "top" : "bottom";
        bool taken = false;
        for (std::size_t j = 0; j < rMesh.NumRegions(); ++j)
            taken = taken || rMesh.Region(j).mName == name;
        if (taken)
            continue;  // sweep_layers has warned
        const std::size_t count = is_top ? last.size() : first.size();
        NDArray e(DType::Int64, {count});
        for (std::size_t i = 0; i < count; ++i)
            e.As<std::int64_t>()[i] =
                static_cast<std::int64_t>(nc + i + (is_top ? first.size() : 0));
        out.AddRegion(Region(name, RegionKind::Cell, 2, -1, std::move(e)));
    }
    rRes.mNumCapTriangles = static_cast<std::int64_t>(nt);
    rRes.mSweep.mNumTriangles += static_cast<std::int64_t>(nt);
    rRes.mSweep.mNumCells += static_cast<std::int64_t>(nt);
    rRes.mSweep.mMesh = std::move(out);
    (void)rOp;
}

// Every used point grows at every level.
std::vector<double> sp_offsets(const detail::SweepProfile& rPr, int Layers) {
    const auto l = static_cast<std::size_t>(Layers);
    std::vector<double> offsets(rPr.mUsed.size() * l, 0.0);
    for (std::size_t p = 0; p < rPr.mUsed.size(); ++p)
        if (rPr.mUsed[p])
            for (std::size_t k = 0; k < l; ++k)
                offsets[p * l + k] = static_cast<double>(k + 1);
    return offsets;
}

std::vector<Vec3> sp_check_rail(const SweepPathOptions& rO) {
    std::vector<Vec3> rail(rO.mRailPoints.begin(), rO.mRailPoints.end());
    Vec3 lo{}, hi{};
    for (std::size_t i = 0; i < rail.size(); ++i)
        for (std::size_t c = 0; c < 3; ++c) {
            if (!std::isfinite(rail[i][c]))
                sp_fail("sweep_path", "the rail must be finite");
            lo[c] = i == 0 ? rail[i][c] : std::min(lo[c], rail[i][c]);
            hi[c] = i == 0 ? rail[i][c] : std::max(hi[c], rail[i][c]);
        }
    const double tol = 1e-12 * detail::vec3_norm(detail::vec3_sub(hi, lo));
    const auto apart = [&](std::size_t A, std::size_t B) {
        return detail::vec3_norm(detail::vec3_sub(rail[A], rail[B])) > tol;
    };
    if (rO.mClosed && rail.size() > 1 && !apart(0, rail.size() - 1))
        rail.pop_back();
    if (rail.size() < (rO.mClosed ? 3u : 2u))
        sp_fail("sweep_path", std::string("the rail needs at least ") +
                                  (rO.mClosed ? "three points to close" : "two points"));
    for (std::size_t i = 0; i + 1 < rail.size(); ++i)
        if (!apart(i, i + 1))
            sp_fail("sweep_path", "the rail repeats point " + std::to_string(i));
    return rail;
}

}  // namespace

SweepPathResult sweep_path(const Mesh& rMesh, const SweepPathOptions& rOptions) {
    const SweepPathOptions& o = rOptions;
    const std::string op = "sweep_path";
    if (o.mSubdivisions < 0)
        sp_fail(op, "subdivisions must not be negative");
    for (const double s : {o.mScaleStart, o.mScaleEnd})
        if (!std::isfinite(s) || !(s > 0.0))
            sp_fail(op, "the scales must be positive and finite");
    if (!std::isfinite(o.mTwistDeg))
        sp_fail(op, "the twist must be finite");
    for (const double c : o.mUp)
        if (!std::isfinite(c))
            sp_fail(op, "up must be finite");
    if (o.mClosed && o.mScaleStart != o.mScaleEnd)
        sp_fail(op, "a closed rail needs the same scale at both ends");
    if (o.mClosed && std::remainder(o.mTwistDeg, 360.0) != 0.0)
        sp_fail(op, "a closed rail needs a twist that is a multiple of 360 degrees");
    const std::vector<Vec3> points = sp_check_rail(o);
    SpRail rail = sp_stations(points, o.mClosed, o.mSmoothRailBspline, o.mSubdivisions);
    sp_frames(rail, o);
    const int layers = static_cast<int>(rail.mStations.size()) - 1;

    SweepPathResult res;
    res.mNumLayers = layers;
    res.mLength = rail.mLength;
    res.mHolonomyDeg = rail.mHolonomyDeg;
    detail::SweepProfile pr = detail::sweep_gather(rMesh, op);
    const std::size_t n = rMesh.NumPoints();
    // The profile in the first frame's axes.
    std::vector<Vec3> local(n);
    const SpStation& s0 = rail.mStations[0];
    for (std::size_t p = 0; p < n; ++p) {
        local[p] = pr.Point(static_cast<std::int64_t>(p));
        if (o.mInPlace) {
            const Vec3 d = detail::vec3_sub(local[p], s0.mX);
            local[p] = {detail::vec3_dot(d, s0.mN), detail::vec3_dot(d, s0.mB),
                        detail::vec3_dot(d, s0.mT)};
        }
    }
    const auto along = [&](const Vec3& rNormal) {
        return o.mInPlace ? detail::vec3_dot(rNormal, s0.mT) : rNormal[2];
    };
    if (!pr.mCurve)
        for (std::size_t f = 0; f < pr.mFaces.size(); ++f) {
            const Vec3 nrm = detail::sweep_face_normal(pr, pr.mFaces[f]);
            const double s = along(nrm);
            if (std::abs(s) <= 1e-9 * detail::vec3_norm(nrm))
                sp_fail(op, "face " + std::to_string(f) +
                                " runs along the rail's start (or has no area)" +
                                (o.mInPlace ? ""
                                            : "; a profile is drawn in the xy plane unless "
                                              "it is in place"));
            if (s < 0.0) {
                detail::sweep_flip_face(pr.mFaces[f]);
                ++res.mSweep.mNumFlipped;
            }
        }
    detail::SweepPlan plan;
    plan.mOp = op;
    plan.mLayers = layers;
    plan.mPeriodic = o.mClosed;
    plan.mOffsets = sp_offsets(pr, layers);
    plan.mPlaceFirst = true;
    plan.mPlace = [&](std::size_t P, int K, double* pOut) {
        const SpStation& r_s = rail.mStations[static_cast<std::size_t>(K)];
        const double scale = o.mScaleStart + (o.mScaleEnd - o.mScaleStart) * r_s.mS;
        for (std::size_t c = 0; c < 3; ++c)
            pOut[c] = r_s.mX[c] + scale * (local[P][0] * r_s.mN[c] + local[P][1] * r_s.mB[c] +
                                           local[P][2] * r_s.mT[c]);
    };
    plan.mLayerName = kSweepPathLayerName;
    plan.mRecordLayers = o.mRecordLayers;
    plan.mFirstName = "bottom";
    plan.mLastName = "top";
    plan.mMaxCells = o.mMaxCells;
    detail::sweep_layers(rMesh, pr, plan, res.mSweep);
    res.mSweep.mFull = o.mClosed;
    if (!pr.mCurve)
        sp_check_folded(op, o.mAllowFolded, res);
    else if (o.mCapEnds && !o.mClosed)
        sp_cap_ends(rMesh, pr, op, res);
    return res;
}

SweepPathResult sweep_path(const Mesh& rMesh, const Mesh& rRail, const SweepPathOptions& rOptions) {
    std::vector<std::array<std::int64_t, 2>> segments;
    const std::size_t n = rRail.NumPoints(), dim = rRail.PointDim();
    for (const auto cb : rRail.CellRange()) {
        if (cb.Type() != "line")
            continue;
        const detail::Int64View conn(cb.Conn());
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            for (std::size_t k = 0; k < 2; ++k)
                if (conn[2 * c + k] < 0 || static_cast<std::size_t>(conn[2 * c + k]) >= n)
                    sp_fail("sweep_path",
                            "the rail's line " + std::to_string(c) + " names a missing point");
            segments.push_back({conn[2 * c], conn[2 * c + 1]});
        }
    }
    const std::vector<detail::PolylineChain> chains = detail::polyline_chains(segments, n);
    if (chains.size() != 1)
        sp_fail("sweep_path", "the rail's lines form " + std::to_string(chains.size()) +
                                  " chains; one is needed");
    SweepPathOptions o = rOptions;
    o.mRailPoints.clear();
    for (const std::int64_t p : chains[0].mPoints) {
        std::array<double, 3> x{0.0, 0.0, 0.0};
        for (std::size_t c = 0; c < std::min<std::size_t>(dim, 3); ++c)
            x[c] = detail::read_double(rRail.Points(), static_cast<std::size_t>(p) * dim + c);
        o.mRailPoints.push_back(x);
    }
    o.mClosed = o.mClosed || chains[0].mClosed;
    return sweep_path(rMesh, o);
}

namespace {

// The points of a section that is one closed loop of lines, in order.
std::vector<std::int64_t> sp_loop(const detail::SweepProfile& rPr) {
    if (!rPr.mCurve)
        return {};
    const auto chains = detail::polyline_chains(rPr.mLines, rPr.mUsed.size());
    if (chains.size() != 1 || !chains[0].mClosed)
        return {};
    return {chains[0].mPoints.begin(), chains[0].mPoints.end() - 1};
}

bool sp_same_cells(const detail::SweepProfile& rA, const detail::SweepProfile& rB) {
    return rA.mUsed.size() == rB.mUsed.size() && rA.mFaces == rB.mFaces && rA.mLines == rB.mLines;
}

}  // namespace

const char* loft_interpolation_name(LoftInterpolation Interpolation) {
    switch (Interpolation) {
        case LoftInterpolation::Linear:
            return "linear";
        case LoftInterpolation::Bspline:
            return "bspline";
        default:
            return "catmull-rom";
    }
}

LoftInterpolation loft_interpolation_from_name(const std::string& rName) {
    for (const LoftInterpolation i :
         {LoftInterpolation::Linear, LoftInterpolation::CatmullRom, LoftInterpolation::Bspline})
        if (rName == loft_interpolation_name(i))
            return i;
    throw std::invalid_argument(
        "meshio++: loft: interpolation must be linear, catmull-rom or bspline, not '" + rName +
        "'");
}

SweepPathResult loft(const std::vector<const Mesh*>& rSections, const LoftOptions& rOptions) {
    const LoftOptions& o = rOptions;
    const std::string op = "loft";
    const std::size_t k = rSections.size();
    if (o.mSubdivisionsPerSpan < 1)
        sp_fail(op, "subdivisions_per_span must be at least 1");
    if (o.mInterpolation != LoftInterpolation::Linear &&
        o.mInterpolation != LoftInterpolation::CatmullRom &&
        o.mInterpolation != LoftInterpolation::Bspline)
        sp_fail(op, "the interpolation must be linear, catmull_rom or bspline");
    if (k < (o.mClosed ? 3u : 2u))
        sp_fail(op, o.mClosed ? "a closed loft needs at least three sections"
                              : "at least two sections are needed");
    for (const Mesh* p_m : rSections)
        if (p_m == nullptr)
            sp_fail(op, "a section is missing");
    const Mesh& first = *rSections[0];
    detail::SweepProfile pr = detail::sweep_gather(first, op);
    const std::size_t n = first.NumPoints();
    const std::vector<std::int64_t> loop0 = sp_loop(pr);
    // The sections' points as the first one numbers them, section by section.
    std::vector<double> y(3 * n * k, 0.0);
    std::copy(pr.mXyz.begin(), pr.mXyz.end(), y.begin());
    std::vector<std::vector<std::int64_t>> match(k);  // point of section s for each of the first's
    for (std::size_t s = 0; s < k; ++s) {
        match[s].resize(n);
        for (std::size_t p = 0; p < n; ++p)
            match[s][p] = static_cast<std::int64_t>(p);
        if (s == 0)
            continue;
        const detail::SweepProfile other = detail::sweep_gather(*rSections[s], op);
        double* p_y = y.data() + 3 * n * s;
        const std::vector<std::int64_t> loop = sp_loop(other);
        if (!loop0.empty() && loop.size() == loop0.size()) {
            // Loops: the start and sense that lie nearest the section before.
            const double* p_prev = y.data() + 3 * n * (s - 1);
            const std::size_t m = loop.size();
            double best = std::numeric_limits<double>::infinity();
            std::size_t best_shift = 0;
            bool best_back = false;
            // Compared about each loop's centre, so a step sideways does not decide.
            Vec3 ca{0.0, 0.0, 0.0}, cb{0.0, 0.0, 0.0};
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t c = 0; c < 3; ++c) {
                    ca[c] +=
                        p_prev[3 * static_cast<std::size_t>(loop0[i]) + c] / static_cast<double>(m);
                    cb[c] += other.mXyz[3 * static_cast<std::size_t>(loop[i]) + c] /
                             static_cast<double>(m);
                }
            const auto pick = [&](std::size_t I, std::size_t Shift, bool Back) {
                return static_cast<std::size_t>(loop[(Shift + (Back ? m - I : I)) % m]);
            };
            for (const bool back : {false, true})
                for (std::size_t shift = 0; shift < m; ++shift) {
                    double sum = 0.0;
                    for (std::size_t i = 0; i < m && sum < best; ++i)
                        for (std::size_t c = 0; c < 3; ++c) {
                            const double d =
                                (p_prev[3 * static_cast<std::size_t>(loop0[i]) + c] - ca[c]) -
                                (other.mXyz[3 * pick(i, shift, back) + c] - cb[c]);
                            sum += d * d;
                        }
                    if (sum < best * (1.0 - 1e-12)) {
                        best = sum;
                        best_shift = shift;
                        best_back = back;
                    }
                }
            for (std::size_t i = 0; i < m; ++i) {
                const std::size_t q = pick(i, best_shift, best_back);
                const auto p = static_cast<std::size_t>(loop0[i]);
                match[s][p] = static_cast<std::int64_t>(q);
                std::copy_n(other.mXyz.begin() + static_cast<std::ptrdiff_t>(3 * q), 3,
                            p_y + 3 * p);
            }
            continue;
        }
        if (!sp_same_cells(pr, other))
            sp_fail(op, "section " + std::to_string(s) +
                            " has other cells or points than the first; sections need the same "
                            "connectivity (or be single closed loops of as many points)");
        std::copy(other.mXyz.begin(), other.mXyz.end(), p_y);
    }
    // The parameter: the used points' mean distance between sections.
    std::size_t used = 0;
    for (const char u : pr.mUsed)
        used += u ? 1 : 0;
    const std::size_t spans = o.mClosed ? k : k - 1;
    std::vector<double> t(spans + 1, 0.0);
    for (std::size_t s = 0; s < spans; ++s) {
        double sum = 0.0;
        const double* pa = y.data() + 3 * n * s;
        const double* pb = y.data() + 3 * n * ((s + 1) % k);
        for (std::size_t p = 0; p < n; ++p)
            if (pr.mUsed[p])
                sum += std::sqrt((pb[3 * p] - pa[3 * p]) * (pb[3 * p] - pa[3 * p]) +
                                 (pb[3 * p + 1] - pa[3 * p + 1]) * (pb[3 * p + 1] - pa[3 * p + 1]) +
                                 (pb[3 * p + 2] - pa[3 * p + 2]) * (pb[3 * p + 2] - pa[3 * p + 2]));
        if (!(sum > 0.0))
            sp_fail(op, "sections " + std::to_string(s) + " and " + std::to_string((s + 1) % k) +
                            " stand in the same place");
        t[s + 1] = t[s] + sum / static_cast<double>(used);
    }
    const auto per = static_cast<std::size_t>(o.mSubdivisionsPerSpan);
    const std::size_t layers = spans * per;
    if (layers > 1000000)
        sp_fail(op, "too many layers");
    const bool linear = o.mInterpolation == LoftInterpolation::Linear;
    const auto kind = o.mInterpolation == LoftInterpolation::Bspline
                          ? detail::HermiteKind::Cubic
                          : detail::HermiteKind::CatmullRom;
    // Every column at every level.
    const auto levels = [&](const std::vector<double>& rY, std::size_t Columns) {
        std::vector<double> slopes;
        if (!linear)
            slopes = detail::hermite_slopes(kind, t, rY, Columns, o.mClosed);
        std::vector<double> out((layers + 1) * Columns);
        for (std::size_t l = 0; l <= layers; ++l) {
            const std::size_t s = l / per, j = l % per;
            double* p_out = out.data() + l * Columns;
            if (j == 0) {  // a section itself
                std::copy_n(rY.begin() + static_cast<std::ptrdiff_t>((s % k) * Columns), Columns,
                            p_out);
                continue;
            }
            const double f = static_cast<double>(j) / static_cast<double>(per);
            if (linear) {
                const double* pa = rY.data() + s * Columns;
                const double* pb = rY.data() + ((s + 1) % k) * Columns;
                for (std::size_t c = 0; c < Columns; ++c)
                    p_out[c] = pa[c] + f * (pb[c] - pa[c]);
            } else {
                detail::hermite_eval(t, rY, slopes, Columns, s, t[s] + f * (t[s + 1] - t[s]),
                                     p_out);
            }
        }
        return out;
    };
    const std::vector<double> place = levels(y, 3 * n);

    SweepPathResult res;
    res.mNumLayers = static_cast<std::int64_t>(layers);
    res.mLength = t.back();
    if (!pr.mCurve)
        for (std::size_t f = 0; f < pr.mFaces.size(); ++f) {
            const Vec3 nrm = detail::sweep_face_normal(pr, pr.mFaces[f]);
            const int m = pr.mFaces[f][3] >= 0 ? 4 : 3;
            Vec3 d{0.0, 0.0, 0.0};
            for (int i = 0; i < m; ++i) {
                const auto p = static_cast<std::size_t>(pr.mFaces[f][static_cast<std::size_t>(i)]);
                for (std::size_t c = 0; c < 3; ++c)
                    d[c] += place[3 * n + 3 * p + c] - place[3 * p + c];
            }
            const double s = detail::vec3_dot(nrm, d);
            if (std::abs(s) <= 1e-9 * detail::vec3_norm(nrm) * detail::vec3_norm(d))
                sp_fail(op,
                        "face " + std::to_string(f) +
                            " of the first section moves within its own plane (or has no area)");
            if (s < 0.0) {
                detail::sweep_flip_face(pr.mFaces[f]);
                ++res.mSweep.mNumFlipped;
            }
        }
    detail::SweepPlan plan;
    plan.mOp = op;
    plan.mLayers = static_cast<int>(layers);
    plan.mPeriodic = o.mClosed;
    plan.mOffsets = sp_offsets(pr, plan.mLayers);
    plan.mPlace = [&](std::size_t P, int K, double* pOut) {
        std::copy_n(
            place.begin() + static_cast<std::ptrdiff_t>(3 * (static_cast<std::size_t>(K) * n + P)),
            3, pOut);
    };
    plan.mLayerName = kLoftLayerName;
    plan.mRecordLayers = o.mRecordLayers;
    plan.mFirstName = "bottom";
    plan.mLastName = "top";
    plan.mMaxCells = o.mMaxCells;
    detail::sweep_layers(first, pr, plan, res.mSweep);
    res.mSweep.mFull = o.mClosed;

    // Point data every section has, in floating point: interpolated like the points.
    std::vector<std::int64_t> used_points;  // the order each level's own copies are numbered in
    for (std::size_t p = 0; p < n; ++p)
        if (pr.mUsed[p])
            used_points.push_back(static_cast<std::int64_t>(p));
    Mesh& r_out = res.mSweep.mMesh;
    for (const std::string& name : first.PointDataNames()) {
        const NDArray& r_a = first.PointData(name);
        const bool real = r_a.Dtype() == DType::Float64 || r_a.Dtype() == DType::Float32;
        bool all = real;
        for (const Mesh* p_m : rSections)
            all = all && p_m->HasPointData(name) && p_m->PointData(name).Dtype() == r_a.Dtype() &&
                  p_m->PointData(name).Shape() == r_a.Shape();
        if (!all) {
            if (real)
                res.mSweep.mWarnings.push_back("point data '" + name +
                                               "' is not on every section alike; the first "
                                               "section's is carried");
            continue;
        }
        const std::size_t cols = n == 0 ? 0 : r_a.Size() / n;
        std::vector<double> v(k * n * cols);
        for (std::size_t s = 0; s < k; ++s)
            for (std::size_t p = 0; p < n; ++p)
                for (std::size_t c = 0; c < cols; ++c)
                    v[(s * n + p) * cols + c] =
                        detail::read_double(rSections[s]->PointData(name),
                                            static_cast<std::size_t>(match[s][p]) * cols + c);
        const std::vector<double> at = levels(v, n * cols);
        std::vector<std::size_t> shape = r_a.Shape();
        shape[0] = r_out.NumPoints();
        NDArray a = NDArray::Uninit(r_a.Dtype(), shape);
        const auto put = [&](std::size_t Row, std::size_t Level, std::size_t P) {
            for (std::size_t c = 0; c < cols; ++c) {
                const double value = at[(Level * n + P) * cols + c];
                if (a.Dtype() == DType::Float64)
                    a.As<double>()[Row * cols + c] = value;
                else
                    a.As<float>()[Row * cols + c] = static_cast<float>(value);
            }
        };
        for (std::size_t p = 0; p < n; ++p)
            put(p, 0, p);
        for (std::size_t r = n; r < shape[0]; ++r) {
            const std::size_t i = r - n;
            put(r, i / used_points.size() + 1,
                static_cast<std::size_t>(used_points[i % used_points.size()]));
        }
        r_out.AddPointData(name, std::move(a));
    }
    if (!pr.mCurve)
        sp_check_folded(op, o.mAllowFolded, res);
    else if (o.mCapEnds && !o.mClosed)
        sp_cap_ends(first, pr, op, res);
    return res;
}

}  // namespace meshioplusplus
