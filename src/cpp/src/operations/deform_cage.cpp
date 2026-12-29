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

// Cage deformation in closed form: mean value and Green coordinates of a closed
// triangle surface. See operations/deform_cage.hpp for the contract.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/point_triangle.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/deform_common.hpp"
#include "../detail/edge_use_table.hpp"
#include "../detail/geometry_utils.hpp"
#include "../detail/math_utils.hpp"

namespace meshioplusplus {

namespace {

using detail::Vec3;

constexpr const char* kCagePrefix = "meshio++: deform_cage: ";
constexpr double kCagePi = detail::MathUtils::kPi;
/// A point this near a face, as a fraction of the cage's diagonal, is on it.
constexpr double kCageOnFace = 1e-13;
/// One this near has its Green coordinates made up to a sum of 1 there.
constexpr double kCageNearFace = 1e-4;

[[noreturn]] void cage_fail(const std::string& rWhat) {
    throw std::invalid_argument(kCagePrefix + rWhat);
}

using CageTri = std::array<std::size_t, 3>;

/// The cage's triangles in input order.
std::vector<CageTri> cage_triangles(const Mesh& rCage, const char* pWhich) {
    std::vector<CageTri> out;
    for (const auto cb : rCage.CellRange()) {
        const std::string& type = cb.Type();
        if (type == "line" || type == "vertex" || cb.NumCells() == 0)
            continue;
        if (type != "triangle" || cb.IsRagged() || cb.IsPolyhedron())
            cage_fail(std::string(pWhich) + " has '" + type +
                      "' cells; a cage is made of triangles (extract_surface gives a volume's "
                      "surface, convert_cells(mode=\"simplexify\") cuts quads)");
        for (std::size_t c = 0; c < cb.NumCells(); ++c) {
            CageTri t{};
            for (std::size_t k = 0; k < 3; ++k) {
                const std::int64_t v = detail::read_int(cb.Conn(), 3 * c + k);
                if (v < 0 || static_cast<std::size_t>(v) >= rCage.NumPoints())
                    cage_fail(std::string(pWhich) + " names a point outside itself");
                t[k] = static_cast<std::size_t>(v);
            }
            out.push_back(t);
        }
    }
    if (out.empty())
        cage_fail(std::string(pWhich) + " has no triangle");
    return out;
}

/// The cage ready to evaluate: its faces wound outward, each edge once.
struct Cage {
    std::vector<Vec3> mPoints;
    std::vector<Vec3> mShift;  ///< per vertex, how far it moves
    std::vector<CageTri> mTris;
    std::vector<Vec3> mNormal;       ///< unit, outward
    std::vector<Vec3> mNormalShift;  ///< Green: `s' n' - n`
    std::vector<std::array<std::size_t, 2>> mEdges;
    /// Per face the edges opposite its corners, and whether the face runs along
    /// them from `mEdges[e][0]` to `mEdges[e][1]`.
    std::vector<std::array<std::size_t, 3>> mFaceEdge;
    std::vector<std::array<double, 3>> mFaceSign;
    double mSize = 0.0;
};

/// Lipman et al.'s stretch of a face: 1 when it moves rigidly, `s` when it is
/// scaled by `s`.
double cage_stretch(const Vec3& rU, const Vec3& rV, const Vec3& rU1, const Vec3& rV1,
                    double TwiceArea) {
    const double q = detail::vec3_norm_sq(rU1) * detail::vec3_norm_sq(rV) -
                     2.0 * detail::vec3_dot(rU1, rV1) * detail::vec3_dot(rU, rV) +
                     detail::vec3_norm_sq(rV1) * detail::vec3_norm_sq(rU);
    return std::sqrt(std::max(0.0, 0.5 * q)) / TwiceArea;
}

Cage cage_build(const Mesh& rCage, const Mesh& rDeformed) {
    if (rCage.PointDim() != 3 || rDeformed.PointDim() != 3)
        cage_fail("the cages' points must have three coordinates");
    Cage out;
    out.mTris = cage_triangles(rCage, "the cage");
    const std::vector<CageTri> twin = cage_triangles(rDeformed, "the deformed cage");
    if (rCage.NumPoints() != rDeformed.NumPoints() || twin != out.mTris)
        cage_fail("the deformed cage must have the points and triangles of the cage, only moved");
    out.mPoints = detail::deform_read_xyz(rCage);
    const std::vector<Vec3> moved = detail::deform_read_xyz(rDeformed);
    const auto finite = [](const Vec3& rP) {
        return std::isfinite(rP[0]) && std::isfinite(rP[1]) && std::isfinite(rP[2]);
    };
    if (!std::all_of(out.mPoints.begin(), out.mPoints.end(), finite) ||
        !std::all_of(moved.begin(), moved.end(), finite))
        cage_fail("the cage has a non-finite coordinate");
    out.mSize =
        detail::BoundingBoxUtils::Diagonal(detail::BoundingBoxUtils::FromPoints(out.mPoints));

    const double volume = detail::GeometryUtils::ClosedSurfaceVolume(
        out.mTris.size(),
        [&](std::size_t T) {
            const CageTri& t = out.mTris[T];
            return std::array<Vec3, 3>{out.mPoints[t[0]], out.mPoints[t[1]], out.mPoints[t[2]]};
        },
        out.mPoints[out.mTris[0][0]], false);
    if (volume < 0.0)
        for (CageTri& t : out.mTris)
            std::swap(t[1], t[2]);

    detail::EdgeUseTable<std::size_t> table;
    table.Reserve(3 * out.mTris.size());
    for (std::size_t f = 0; f < out.mTris.size(); ++f)
        for (std::size_t k = 0; k < 3; ++k)
            table.Add(out.mTris[f][(k + 1) % 3], out.mTris[f][(k + 2) % 3], f);
    table.Build();
    for (std::size_t e = 0; e < table.NumEdges(); ++e) {
        if (table.Count(e) != 2 || table.At(e, 0).mForward == table.At(e, 1).mForward)
            cage_fail(
                "the cage is not a closed surface with one winding: the edge between points " +
                std::to_string(table.Lo(e)) + " and " + std::to_string(table.Hi(e)) +
                (table.Count(e) == 2
                     ? " is run along twice in one direction"
                     : " is used by " + std::to_string(table.Count(e)) + " triangles, not 2"));
        out.mEdges.push_back({table.Lo(e), table.Hi(e)});
    }

    out.mShift.resize(moved.size());
    for (std::size_t i = 0; i < moved.size(); ++i)
        out.mShift[i] = detail::vec3_sub(moved[i], out.mPoints[i]);
    for (const CageTri& t : out.mTris) {
        std::array<std::size_t, 3> edge{};
        std::array<double, 3> sign{};
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
            edge[k] = table.Find(a, b);
            sign[k] = a < b ? 1.0 : -1.0;
        }
        out.mFaceEdge.push_back(edge);
        out.mFaceSign.push_back(sign);
        const Vec3 u = detail::vec3_sub(out.mPoints[t[1]], out.mPoints[t[0]]);
        const Vec3 v = detail::vec3_sub(out.mPoints[t[2]], out.mPoints[t[0]]);
        const Vec3 u1 = detail::vec3_sub(moved[t[1]], moved[t[0]]);
        const Vec3 v1 = detail::vec3_sub(moved[t[2]], moved[t[0]]);
        const Vec3 n = detail::vec3_cross(u, v);
        const double twice = detail::vec3_norm(n);
        if (!(twice > 0.0))
            cage_fail("the cage has a flat triangle");
        const Vec3 unit = detail::MathUtils::UnitByDivision(n);
        out.mNormal.push_back(unit);
        // Exactly zero for a face that does not move.
        const Vec3 turned = detail::MathUtils::UnitByDivision(detail::vec3_cross(u1, v1));
        out.mNormalShift.push_back(
            u == u1 && v == v1
                ? Vec3{0.0, 0.0, 0.0}
                : detail::vec3_sub(detail::vec3_scale(turned, cage_stretch(u, v, u1, v1, twice)),
                                   unit));
    }
    return out;
}

/// One thread's scratch: the point seen from every cage vertex and edge.
struct CageScratch {
    std::vector<Vec3> mTo;     ///< vertex minus point
    std::vector<double> mR;    ///< its length
    std::vector<Vec3> mEdge;   ///< mean value: half the edge's angle times its plane's normal
    std::vector<double> mLog;  ///< Green: `int 1/r` along the edge
    std::vector<double> mWeight;
};

/// The face within @p Within of @p rX (a fraction of the cage's diagonal) that is
/// nearest, and the barycentric coordinates of the point nearest on it.
struct CageNear {
    std::int64_t mFace = -1;
    double mDistanceSq = 0.0;
    std::array<double, 3> mAt{};
};

CageNear cage_near(const Cage& rCage, const CageScratch& rS, const Vec3& rX, double Within) {
    const double tol = Within * rCage.mSize;
    CageNear out;
    Vec3 point{};
    double best = tol * tol;
    for (std::size_t f = 0; f < rCage.mTris.size(); ++f) {
        const CageTri& t = rCage.mTris[f];
        if (std::fabs(detail::vec3_dot(rS.mTo[t[0]], rCage.mNormal[f])) > tol)
            continue;
        const auto hit = detail::closest_point_on_triangle(
            rX, rCage.mPoints[t[0]], rCage.mPoints[t[1]], rCage.mPoints[t[2]]);
        if (hit.mDistanceSq < best || (out.mFace < 0 && hit.mDistanceSq <= best)) {
            best = hit.mDistanceSq;
            point = hit.mPoint;
            out.mFace = static_cast<std::int64_t>(f);
        }
    }
    if (out.mFace >= 0) {
        const CageTri& t = rCage.mTris[static_cast<std::size_t>(out.mFace)];
        out.mDistanceSq = best;
        out.mAt = detail::GeometryUtils::TriangleWeights(point, rCage.mPoints[t[0]],
                                                         rCage.mPoints[t[1]], rCage.mPoints[t[2]]);
    }
    return out;
}

/// The shift of @p rX by mean value coordinates; @p rInside whether the cage
/// holds it. Not for a point on the cage.
Vec3 cage_mean_value(const Cage& rCage, CageScratch& rS, bool& rInside) {
    // The integral of the unit vectors over the spherical triangle a face is
    // seen as is the sum over its edges of half the edge's angle times the
    // normal of the edge's plane. Written in the directions of the face's
    // corners it gives the corners' weights. Over a closed cage the integrals
    // cancel, which is why the coordinates are exact for a linear field.
    for (std::size_t e = 0; e < rCage.mEdges.size(); ++e) {
        const auto [a, b] = rCage.mEdges[e];
        const Vec3 n = detail::vec3_cross(rS.mTo[a], rS.mTo[b]);
        const double l = detail::vec3_norm(n);
        const double angle = std::atan2(l, detail::vec3_dot(rS.mTo[a], rS.mTo[b]));
        rS.mEdge[e] = l > 0.0 ? detail::vec3_scale(n, 0.5 * angle / l) : Vec3{0.0, 0.0, 0.0};
    }
    std::fill(rS.mWeight.begin(), rS.mWeight.end(), 0.0);
    double solid = 0.0;
    for (std::size_t f = 0; f < rCage.mTris.size(); ++f) {
        const CageTri& t = rCage.mTris[f];
        const Vec3 &p0 = rS.mTo[t[0]], &p1 = rS.mTo[t[1]], &p2 = rS.mTo[t[2]];
        const double r0 = rS.mR[t[0]], r1 = rS.mR[t[1]], r2 = rS.mR[t[2]];
        const double det = detail::triple_product(p0, p1, p2);
        solid += std::atan2(det, r0 * r1 * r2 + detail::vec3_dot(p0, p1) * r2 +
                                     detail::vec3_dot(p1, p2) * r0 + detail::vec3_dot(p2, p0) * r1);
        if (std::fabs(det) <= 1e-14 * r0 * r1 * r2)
            continue;  // in the face's plane, off the face: it subtends nothing
        Vec3 m{0.0, 0.0, 0.0};
        for (std::size_t k = 0; k < 3; ++k)
            m = detail::vec3_add(
                m, detail::vec3_scale(rS.mEdge[rCage.mFaceEdge[f][k]], rCage.mFaceSign[f][k]));
        for (std::size_t k = 0; k < 3; ++k)
            rS.mWeight[t[k]] +=
                detail::triple_product(m, rS.mTo[t[(k + 1) % 3]], rS.mTo[t[(k + 2) % 3]]) / det;
    }
    rInside = solid > kCagePi;  // half the solid angle: 2 pi inside, 0 outside

    // The weights reproduce the point itself but for rounding, which near the
    // plane of a face is large; the least change that restores it does so for
    // every affine map.
    Vec3 off{0.0, 0.0, 0.0};
    double m00 = 0.0, m01 = 0.0, m02 = 0.0, m11 = 0.0, m12 = 0.0, m22 = 0.0;
    for (std::size_t i = 0; i < rS.mWeight.size(); ++i) {
        const double w = rS.mWeight[i], a = std::fabs(w);
        const Vec3& p = rS.mTo[i];
        off = detail::vec3_add(off, detail::vec3_scale(p, w));
        m00 += a * p[0] * p[0];
        m01 += a * p[0] * p[1];
        m02 += a * p[0] * p[2];
        m11 += a * p[1] * p[1];
        m12 += a * p[1] * p[2];
        m22 += a * p[2] * p[2];
    }
    Vec3 y{0.0, 0.0, 0.0};
    if (!detail::MathUtils::SolveSymmetric3(m00, m01, m02, m11, m12, m22, off.data(), y.data()))
        y = {0.0, 0.0, 0.0};
    Vec3 shift{0.0, 0.0, 0.0};
    double sum = 0.0;
    for (std::size_t i = 0; i < rS.mWeight.size(); ++i) {
        const double w = rS.mWeight[i] - std::fabs(rS.mWeight[i]) * detail::vec3_dot(y, rS.mTo[i]);
        sum += w;
        shift = detail::vec3_add(shift, detail::vec3_scale(rCage.mShift[i], w));
    }
    return sum != 0.0 ? detail::vec3_scale(shift, 1.0 / sum) : Vec3{0.0, 0.0, 0.0};
}

/// The shift of @p rX by Green coordinates; @p rNear the face it is on or near.
Vec3 cage_green(const Cage& rCage, CageScratch& rS, const CageNear& rNear, bool OnFace,
                bool& rInside) {
    // Green's third identity for the coordinate functions, over flat faces: the
    // single layer of a constant and the double layer of a linear density, both
    // in the solid angle and the integrals of 1/r along the edges.
    for (std::size_t e = 0; e < rCage.mEdges.size(); ++e) {
        const auto [a, b] = rCage.mEdges[e];
        const double l = detail::vec3_norm(detail::vec3_sub(rCage.mPoints[b], rCage.mPoints[a]));
        const double r = rS.mR[a] + rS.mR[b];
        // r - l cancels beside the edge: r^2 - l^2 is twice this.
        const double dot = detail::vec3_dot(rS.mTo[a], rS.mTo[b]), rr = rS.mR[a] * rS.mR[b];
        const Vec3 cross = detail::vec3_cross(rS.mTo[a], rS.mTo[b]);
        const double excess = dot > 0.0 ? rr + dot : detail::vec3_dot(cross, cross) / (rr - dot);
        rS.mLog[e] = excess > 1e-30 * r * r ? std::log((r + l) * (r + l) / (2.0 * excess)) : 0.0;
    }
    Vec3 shift{0.0, 0.0, 0.0};
    double sum = 0.0;
    for (std::size_t f = 0; f < rCage.mTris.size(); ++f) {
        const CageTri& t = rCage.mTris[f];
        const Vec3& n = rCage.mNormal[f];
        const double height = detail::vec3_dot(rS.mTo[t[0]], n);
        const bool flat = std::fabs(height) <= kCageOnFace * rCage.mSize;
        double solid = 0.0;
        if (!flat) {
            const Vec3 &p0 = rS.mTo[t[0]], &p1 = rS.mTo[t[1]], &p2 = rS.mTo[t[2]];
            const double r0 = rS.mR[t[0]], r1 = rS.mR[t[1]], r2 = rS.mR[t[2]];
            solid =
                2.0 * std::atan2(detail::triple_product(p0, p1, p2),
                                 r0 * r1 * r2 + detail::vec3_dot(p0, p1) * r2 +
                                     detail::vec3_dot(p1, p2) * r0 + detail::vec3_dot(p2, p0) * r1);
        }
        // `around` is the integral of the in-plane unit normal over r along the
        // boundary; `layer` the integral of 1/r over the face.
        Vec3 around{0.0, 0.0, 0.0};
        double layer = -height * solid;
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
            const Vec3 out = detail::MathUtils::UnitByDivision(
                detail::vec3_cross(detail::vec3_sub(rCage.mPoints[b], rCage.mPoints[a]), n));
            const double log = rS.mLog[rCage.mFaceEdge[f][k]];
            around = detail::vec3_add(around, detail::vec3_scale(out, log));
            layer += detail::vec3_dot(rS.mTo[a], out) * log;
        }
        const Vec3 foot = detail::vec3_scale(n, height);  // the point's foot, seen from it
        const double inv = 1.0 / detail::GeometryUtils::TriangleTwiceArea(
                                     rCage.mPoints[t[0]], rCage.mPoints[t[1]], rCage.mPoints[t[2]]);
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = t[(k + 1) % 3], b = t[(k + 2) % 3];
            // The corner's hat function: its gradient, and its value at the foot.
            const Vec3 grad = detail::vec3_scale(
                detail::vec3_cross(n, detail::vec3_sub(rCage.mPoints[b], rCage.mPoints[a])), inv);
            const double value = detail::vec3_dot(grad, detail::vec3_sub(foot, rS.mTo[a]));
            const double w =
                flat ? 0.0
                     : (value * solid - height * detail::vec3_dot(grad, around)) / (4.0 * kCagePi);
            sum += w;
            shift = detail::vec3_add(shift, detail::vec3_scale(rCage.mShift[t[k]], w));
        }
        shift = detail::vec3_add(
            shift, detail::vec3_scale(rCage.mNormalShift[f], layer / (4.0 * kCagePi)));
    }
    rInside = OnFace || sum > 0.5;
    if (rInside && rNear.mFace >= 0) {
        // On the cage the double layer jumps, and beside it the solid angle of
        // the nearest face loses digits; what is missing sits at the point.
        const CageTri& t = rCage.mTris[static_cast<std::size_t>(rNear.mFace)];
        for (std::size_t k = 0; k < 3; ++k)
            shift = detail::vec3_add(
                shift, detail::vec3_scale(rCage.mShift[t[k]], (1.0 - sum) * rNear.mAt[k]));
    }
    return shift;
}

}  // namespace

CageCoordinates cage_coordinates_from_name(const std::string& rName) {
    if (rName == "mean_value")
        return CageCoordinates::MeanValue;
    if (rName == "green")
        return CageCoordinates::Green;
    cage_fail("unknown coordinates '" + rName + "' (mean_value or green)");
}

CageResult deform_cage(const Mesh& rMesh, const Mesh& rCage, const Mesh& rCageDeformed,
                       const CageOptions& rOptions) {
    if (rMesh.NumPoints() > 0 && rMesh.PointDim() != 3)
        cage_fail("the mesh's points must have three coordinates");
    if (rOptions.mCoordinates != CageCoordinates::MeanValue &&
        rOptions.mCoordinates != CageCoordinates::Green)
        cage_fail("unknown coordinates " + std::to_string(static_cast<int>(rOptions.mCoordinates)));
    const Cage cage = cage_build(rCage, rCageDeformed);
    const std::vector<Vec3> xyz = detail::deform_read_xyz(rMesh);
    const std::size_t n = xyz.size(), nv = cage.mPoints.size();
    // Vertices no triangle uses take no part, but may be anywhere.
    std::vector<Vec3> moved(n);
    std::vector<char> outside(n, 0);
    constexpr std::size_t chunk = 64;
    parallel_for((n + chunk - 1) / chunk,
                 [&](std::size_t c) {
                     CageScratch s;
                     s.mTo.resize(nv);
                     s.mR.resize(nv);
                     s.mWeight.resize(nv);
                     s.mEdge.resize(cage.mEdges.size());
                     s.mLog.resize(cage.mEdges.size());
                     for (std::size_t i = c * chunk; i < std::min(n, (c + 1) * chunk); ++i) {
                         const Vec3& x = xyz[i];
                         for (std::size_t v = 0; v < nv; ++v) {
                             s.mTo[v] = detail::vec3_sub(cage.mPoints[v], x);
                             s.mR[v] = detail::vec3_norm(s.mTo[v]);
                         }
                         const bool green = rOptions.mCoordinates == CageCoordinates::Green;
                         const CageNear near =
                             cage_near(cage, s, x, green ? kCageNearFace : kCageOnFace);
                         const double tol = kCageOnFace * cage.mSize;
                         const bool on_face = near.mFace >= 0 && near.mDistanceSq <= tol * tol;
                         bool inside = true;
                         Vec3 shift{0.0, 0.0, 0.0};
                         if (green) {
                             shift = cage_green(cage, s, near, on_face, inside);
                         } else if (on_face) {
                             const CageTri& t = cage.mTris[static_cast<std::size_t>(near.mFace)];
                             for (std::size_t k = 0; k < 3; ++k)
                                 shift = detail::vec3_add(
                                     shift, detail::vec3_scale(cage.mShift[t[k]], near.mAt[k]));
                         } else {
                             shift = cage_mean_value(cage, s, inside);
                         }
                         outside[i] = inside ? 0 : 1;
                         moved[i] = detail::vec3_add(x, shift);
                     }
                 },
                 1);
    const std::int64_t num_outside = std::count(outside.begin(), outside.end(), char{1});
    if (rOptions.mCoordinates == CageCoordinates::Green && num_outside > 0)
        cage_fail(
            "Green coordinates are defined inside the cage, and " + std::to_string(num_outside) +
            " points, the first of them " +
            std::to_string(std::find(outside.begin(), outside.end(), char{1}) - outside.begin()) +
            ", lie outside it; enlarge the cage or use mean_value");
    auto out = detail::deform_finalize<CageResult>(rMesh, xyz, moved);
    out.mNumOutside = num_outside;
    return out;
}

}  // namespace meshioplusplus
