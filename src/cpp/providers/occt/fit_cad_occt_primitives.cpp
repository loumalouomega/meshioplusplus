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
// The surfaces of the OpenCASCADE fit_cad backend that a patch's shape names:
// analytic, kinematic, fillet, thread, chamfer and blend faces. See
// fit_cad_occt_internal.hpp.

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"

// Project includes (private, not installed)
#include "detail/closed_facets.hpp"
#include "detail/cut_graph.hpp"
#include "detail/feature_fit.hpp"
#include "detail/kinematic_fit.hpp"
#include "detail/patch_flatten.hpp"
#include "fit_cad_occt_internal.hpp"

// External includes (OpenCASCADE)
#include <Approx_ParametrizationType.hxx>
#include <GeomAPI_IntSS.hxx>
#include <GeomAPI_PointsToBSplineSurface.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomConvert.hxx>
#include <GeomFill_Pipe.hxx>
#include <GeomLProp_SLProps.hxx>
#include <GeomPlate_BuildPlateSurface.hxx>
#include <GeomPlate_MakeApprox.hxx>
#include <GeomPlate_PointConstraint.hxx>
#include <GeomPlate_Surface.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_Curve.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_OffsetSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_RectangularTrimmedSurface.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_Surface.hxx>
#include <Geom_SurfaceOfLinearExtrusion.hxx>
#include <Geom_SurfaceOfRevolution.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <TColgp_Array2OfPnt.hxx>
#include <gp_Ax3.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Sphere.hxx>
#include <gp_Torus.hxx>

namespace meshioplusplus::detail::fco_detail {

namespace {

// One projector per surface for the length of a fit_cad call: building one
// samples the surface, which on a B-spline costs far more than a projection,
// and the edge builder projects the same few surfaces tens of thousands of
// times. Keyed by handle, so a surface lives as long as its entry; cleared by
// `FcProjectorScope` when fit_cad returns.
struct FcProjector {
    FcHandle<Geom_Surface> mSurface;
    std::unique_ptr<GeomAPI_ProjectPointOnSurf> mProj;
};
thread_local std::vector<FcProjector> tFcProjectors;

}  // namespace

void fc_clear_projectors() {
    tFcProjectors.clear();
}

namespace {

GeomAPI_ProjectPointOnSurf& fc_projector(const FcHandle<Geom_Surface>& rS) {
    for (FcProjector& p : tFcProjectors)
        if (p.mSurface == rS)
            return *p.mProj;
    double u0 = 0.0, u1 = 0.0, v0 = 0.0, v1 = 0.0;
    rS->Bounds(u0, u1, v0, v1);
    auto proj = std::make_unique<GeomAPI_ProjectPointOnSurf>();
    proj->Init(rS, u0, u1, v0, v1);
    tFcProjectors.push_back({rS, std::move(proj)});
    return *tFcProjectors.back().mProj;
}

}  // namespace

bool fc_project(const FcHandle<Geom_Surface>& rS, const gp_Pnt& rP, gp_Pnt& rOut, double* pU,
                double* pV) {
    GeomAPI_ProjectPointOnSurf& proj = fc_projector(rS);
    proj.Perform(rP);
    if (!proj.IsDone() || proj.NbPoints() == 0)
        return false;
    rOut = proj.NearestPoint();
    if (pU && pV)
        proj.LowerDistanceParameters(*pU, *pV);
    return true;
}

// Move @p rP onto every surface of @p rSurfaces at once, by averaged
// alternating projection; returns the largest remaining distance to any of
// them, or +inf when a projection fails. With @p Close, it also stops once
// the point lies within that distance of every surface: between tangent
// surfaces the averaging creeps, and a fillet's or a thread's edge needs no
// more than a small fraction of the tolerance.
double fc_onto_all(const std::vector<FcHandle<Geom_Surface>>& rSurfaces, gp_Pnt& rP, double Scale,
                   double Close) {
    const double inf = std::numeric_limits<double>::infinity();
    if (rSurfaces.empty())
        return 0.0;
    for (int it = 0; it < 200; ++it) {
        gp_XYZ sum(0.0, 0.0, 0.0);
        double max_dist = 0.0;
        for (const auto& s : rSurfaces) {
            gp_Pnt q;
            if (!fc_project(s, rP, q))
                return inf;
            sum += q.XYZ();
            max_dist = std::max(max_dist, q.Distance(rP));
        }
        if (Close > 0.0 && max_dist <= Close)
            break;
        const gp_Pnt next(sum / static_cast<double>(rSurfaces.size()));
        const double moved = next.Distance(rP);
        rP = next;
        if (moved <= 1e-13 * Scale)
            break;
    }
    double worst = 0.0;
    for (const auto& s : rSurfaces) {
        gp_Pnt q;
        if (!fc_project(s, rP, q))
            return inf;
        worst = std::max(worst, q.Distance(rP));
    }
    return worst;
}

// The fitted surface of a patch, or a null handle when the parameters do not
// make one (a cone whose patch lies behind its apex, a degenerate torus).
FcHandle<Geom_Surface> fc_surface(const FcPatch& rPatch, const std::vector<gp_Pnt>& rPts) {
    const double* p = rPatch.mParams.data();
    const gp_Pnt o(p[0], p[1], p[2]);
    const gp_Vec a(p[3], p[4], p[5]);
    if (rPatch.mType != 2 && a.Magnitude() < 1e-12)
        return {};
    switch (rPatch.mType) {
        case 1:
            return new Geom_Plane(gp_Pln(o, gp_Dir(a)));
        case 2: {
            // The pole axis is the one, of 64 spread over the sphere, whose
            // poles stay furthest from the patch: a patch smaller than a
            // hemisphere then has loops that close in parameter space and need
            // no seam, and no pole sits in a hole the face does not cover.
            if (!(p[6] > 0.0))
                return {};
            gp_Dir best(0.0, 0.0, 1.0);
            double best_score = -1.0;
            constexpr int kAxes = 64;
            for (int k = 0; k < kAxes; ++k) {
                const double z = 1.0 - (k + 0.5) / kAxes;  // a hemisphere suffices: +-axis
                const double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
                const double phi = k * 2.399963229728653;  // the golden angle
                const gp_Vec ax(rr * std::cos(phi), rr * std::sin(phi), z);
                double worst = 0.0;
                for (const gp_Pnt& q : rPts) {
                    const gp_Vec d(o, q);
                    const double len = d.Magnitude();
                    if (len > 0.0)
                        worst = std::max(worst, std::fabs(d.Dot(ax)) / len);
                }
                if (1.0 - worst > best_score) {
                    best_score = 1.0 - worst;
                    best = gp_Dir(ax);
                }
            }
            return new Geom_SphericalSurface(gp_Sphere(gp_Ax3(o, best), p[6]));
        }
        case 3:
            if (!(p[6] > 0.0))
                return {};
            return new Geom_CylindricalSurface(gp_Cylinder(gp_Ax3(o, gp_Dir(a)), p[6]));
        case 4: {
            // OpenCASCADE's cone is a reference circle and a half-angle: take the
            // circle at the patch's mean height above the apex.
            const double ang = p[8] * kFcPi / 180.0;
            if (!(ang > 0.0 && ang < kFcPi / 2) || rPts.empty())
                return {};
            const gp_Dir ax(a);
            double h = 0.0;
            for (const gp_Pnt& q : rPts)
                h += gp_Vec(o, q).Dot(gp_Vec(ax));
            h /= static_cast<double>(rPts.size());
            if (!(h > 0.0))
                return {};
            const gp_Pnt at = o.Translated(gp_Vec(ax) * h);
            return new Geom_ConicalSurface(gp_Cone(gp_Ax3(at, ax), ang, h * std::tan(ang)));
        }
        case 5:
            if (!(p[6] > 0.0 && p[7] > 0.0 && p[7] < p[6]))
                return {};
            return new Geom_ToroidalSurface(gp_Torus(gp_Ax3(o, gp_Dir(a)), p[6], p[7]));
        default:
            return {};
    }
}

// The surface's own unit normal at the projection of @p rP, or a zero vector.
gp_Vec fc_normal_at(const FcHandle<Geom_Surface>& rS, const gp_Pnt& rP) {
    gp_Pnt q;
    double u = 0.0, v = 0.0;
    if (!fc_project(rS, rP, q, &u, &v))
        return gp_Vec(0.0, 0.0, 0.0);
    GeomLProp_SLProps props(rS, u, v, 1, Precision::Confusion());
    if (!props.IsNormalDefined())
        return gp_Vec(0.0, 0.0, 0.0);
    return gp_Vec(props.Normal());
}

// Whether @p rS lies within half the tolerance of every vertex of a patch and
// within the tolerance of every facet centre, by projection: the test a
// fillet or thread face passes before it replaces a freeform fit. With
// @p LooseBoundary, a vertex on the patch's boundary may lie the whole
// tolerance away: a blend stays tangent to fitted neighbours, which are
// themselves held only to half of it, and the edge it shares with them is
// moved onto both and checked there. @p Cached projects through the
// surface's cached projector, which a long helical face needs: building a
// projector samples the whole surface.
bool fc_surface_fits(const FcHandle<Geom_Surface>& rS, const std::vector<gp_Pnt>& rPts,
                     const std::vector<std::array<std::size_t, 3>>& rTris, double Tol,
                     bool LooseBoundary, bool Cached) {
    auto within = [&](const gp_Pnt& rP, double Allowance) {
        if (Cached) {
            gp_Pnt foot;
            return fc_project(rS, rP, foot) && foot.Distance(rP) <= Allowance;
        }
        GeomAPI_ProjectPointOnSurf proj(rP, rS);
        return proj.IsDone() && proj.NbPoints() > 0 && proj.LowerDistance() <= Allowance;
    };
    std::vector<std::uint8_t> boundary(rPts.size(), 0);
    if (LooseBoundary) {
        std::map<std::pair<std::size_t, std::size_t>, int> uses;
        for (const auto& t : rTris)
            for (int k = 0; k < 3; ++k) {
                const std::size_t a = t[static_cast<std::size_t>(k)];
                const std::size_t b = t[static_cast<std::size_t>((k + 1) % 3)];
                ++uses[{std::min(a, b), std::max(a, b)}];
            }
        for (const auto& kv : uses)
            if (kv.second == 1)
                boundary[kv.first.first] = boundary[kv.first.second] = 1;
    }
    for (std::size_t i = 0; i < rPts.size(); ++i)
        if (!within(rPts[i], boundary[i] ? Tol : 0.5 * Tol))
            return false;
    for (const auto& t : rTris)
        if (!within(gp_Pnt((rPts[t[0]].XYZ() + rPts[t[1]].XYZ() + rPts[t[2]].XYZ()) / 3.0), Tol))
            return false;
    return true;
}

namespace {

// @p rS moved by @p Offset along its normal, as the equivalent elementary
// surface when there is one (a plane, or a cylinder of another radius), so
// two offsets of primitives intersect exactly.
FcHandle<Geom_Surface> fc_offset(const FcHandle<Geom_Surface>& rS, double Offset) {
    FcHandle<Geom_OffsetSurface> off = new Geom_OffsetSurface(rS, Offset);
    FcHandle<Geom_Surface> plain = off->Surface();
    return plain.IsNull() ? FcHandle<Geom_Surface>(off) : plain;
}

// The rolling-ball fillet of radius `rFit.mRadius` between @p rS1 and @p rS2,
// whose ball centres `rFit.mCentres` the patch says it rolls through: the pipe
// of that radius around the spine where the two surfaces, each offset by the
// radius towards the centres, meet. Null when no spine branch runs through
// the centres.
FcHandle<Geom_Surface> fc_fillet_surface(const FcHandle<Geom_Surface>& rS1,
                                         const FcHandle<Geom_Surface>& rS2,
                                         const detail::FilletFit& rFit, double Tol) {
    const double r = rFit.mRadius;
    if (rFit.mCentres.empty())
        return {};
    // The side of each surface the centres lie on, by majority.
    auto side = [&](const FcHandle<Geom_Surface>& rS) {
        int votes = 0;
        const std::size_t step = std::max<std::size_t>(1, rFit.mCentres.size() / 16);
        for (std::size_t i = 0; i < rFit.mCentres.size(); i += step) {
            const auto& c = rFit.mCentres[i];
            const gp_Pnt pc(c[0], c[1], c[2]);
            gp_Pnt foot;
            if (!fc_project(rS, pc, foot))
                continue;
            const gp_Vec n = fc_normal_at(rS, foot);
            votes += gp_Vec(foot, pc).Dot(n) >= 0.0 ? 1 : -1;
        }
        return votes >= 0 ? 1.0 : -1.0;
    };
    const FcHandle<Geom_Surface> o1 = fc_offset(rS1, side(rS1) * r);
    const FcHandle<Geom_Surface> o2 = fc_offset(rS2, side(rS2) * r);
    GeomAPI_IntSS inter(o1, o2, 1e-6 * Tol);
    if (!inter.IsDone() || inter.NbLines() == 0)
        return {};
    // The branch the centres lie closest to.
    FcHandle<Geom_Curve> spine;
    double best = std::numeric_limits<double>::infinity();
    std::vector<double> params;
    for (int i = 1; i <= inter.NbLines(); ++i) {
        const FcHandle<Geom_Curve> line = inter.Line(i);
        double sum = 0.0;
        std::vector<double> at;
        bool ok = true;
        for (const auto& c : rFit.mCentres) {
            GeomAPI_ProjectPointOnCurve proj(gp_Pnt(c[0], c[1], c[2]), line);
            if (proj.NbPoints() == 0) {
                ok = false;
                break;
            }
            sum += proj.LowerDistance();
            at.push_back(proj.LowerDistanceParameter());
        }
        const double mean = ok ? sum / static_cast<double>(rFit.mCentres.size()) : best;
        if (ok && mean < best) {
            best = mean;
            spine = line;
            params = std::move(at);
        }
    }
    if (spine.IsNull() || !(best <= Tol))
        return {};
    // The intersection comes back trimmed (an arc of an ellipse that only
    // nearly closes, between fitted surfaces) or as a closed B-spline: take the
    // periodic curve underneath, so a ring of a fillet is seen as one.
    FcHandle<Geom_Curve> periodic;
    if (!spine->IsPeriodic() || !spine->IsClosed()) {
        FcHandle<Geom_TrimmedCurve> tc = FcHandle<Geom_TrimmedCurve>::DownCast(spine);
        if (!tc.IsNull() && tc->BasisCurve()->IsPeriodic()) {
            periodic = tc->BasisCurve();
        } else if (spine->IsClosed()) {
            FcHandle<Geom_BSplineCurve> bc = FcHandle<Geom_BSplineCurve>::DownCast(spine->Copy());
            if (!bc.IsNull()) {
                bc->SetPeriodic();
                periodic = bc;
            }
        }
    }
    if (!periodic.IsNull()) {
        spine = periodic;
        params.clear();
        for (const auto& c : rFit.mCentres) {
            GeomAPI_ProjectPointOnCurve proj(gp_Pnt(c[0], c[1], c[2]), spine);
            if (proj.NbPoints() > 0)
                params.push_back(proj.LowerDistanceParameter());
        }
        if (params.empty())
            return {};
    }
    // Trim the spine to the centres, with a margin; a closed spine they go
    // most of the way round is kept whole.
    std::sort(params.begin(), params.end());
    const double f = spine->FirstParameter(), l = spine->LastParameter();
    bool whole = false;
    double u0 = params.front(), u1 = params.back();
    if (spine->IsPeriodic()) {
        const double per = spine->Period();
        double gap = params.front() + per - params.back(), gap_end = params.front();
        for (std::size_t i = 1; i < params.size(); ++i)
            if (params[i] - params[i - 1] > gap) {
                gap = params[i] - params[i - 1];
                gap_end = params[i];
            }
        if (gap < 0.25 * per) {
            whole = true;
        } else {
            u0 = gap_end;
            u1 = gap_end + per - gap;
        }
    }
    if (!whole) {
        const double margin = 0.1 * (u1 - u0) + 1e-9;
        u0 -= margin;
        u1 += margin;
        if (!spine->IsPeriodic()) {
            u0 = std::max(u0, f);
            u1 = std::min(u1, l);
        }
        if (!(u1 > u0))
            return {};
        spine = new Geom_TrimmedCurve(spine, u0, u1);
    }
    GeomFill_Pipe pipe(spine, r);
    pipe.Perform(0.1 * Tol, Standard_False);
    if (!pipe.IsDone())
        return {};
    FcHandle<Geom_Surface> out = pipe.Surface();
    // Around a whole closed spine the pipe comes back closed along it but not
    // periodic, which would cut a ring-shaped fillet's loops at the seam.
    FcHandle<Geom_BSplineSurface> bs = FcHandle<Geom_BSplineSurface>::DownCast(out);
    if (whole && !bs.IsNull() && bs->IsVClosed() && !bs->IsVPeriodic())
        bs->SetVPeriodic();
    if (whole && !bs.IsNull() && bs->IsUClosed() && !bs->IsUPeriodic())
        bs->SetUPeriodic();
    return out;
}

// The ruled helicoid of a thread flank, as a B-spline through a grid over the
// patch's radial and angular extent, slightly widened so the face trims inside it.
FcHandle<Geom_Surface> fc_helicoid_surface(const detail::HelicoidFit& rH, double Tol) {
    const double span = rH.mThetaMax - rH.mThetaMin;
    const double drho = 0.05 * (rH.mRhoMax - rH.mRhoMin), dth = 0.02 * span;
    const double rho0 = rH.mRhoMin - drho, rho1 = rH.mRhoMax + drho;
    const double th0 = rH.mThetaMin - dth, th1 = rH.mThetaMax + dth;
    const int nrho = 4;
    const int nth =
        std::clamp(static_cast<int>(std::ceil((th1 - th0) / (2.0 * kFcPi) * 48.0)) + 1, 8, 2048);
    TColgp_Array2OfPnt grid(1, nrho, 1, nth);
    for (int j = 0; j < nth; ++j)
        for (int i = 0; i < nrho; ++i) {
            const double rho = rho0 + (rho1 - rho0) * i / (nrho - 1);
            const double th = th0 + (th1 - th0) * j / (nth - 1);
            const detail::PatchVec p = rH.At(rho, th);
            grid.SetValue(i + 1, j + 1, gp_Pnt(p[0], p[1], p[2]));
        }
    GeomAPI_PointsToBSplineSurface fit(grid, Approx_IsoParametric, 1, 3, GeomAbs_C2, 0.1 * Tol);
    if (!fit.IsDone())
        return {};
    return FcHandle<Geom_Surface>(fit.Surface());
}

}  // namespace

// The closest point of @p rS, through its cached projector, for the
// OpenCASCADE-free fits of `detail/feature_fit`.
detail::ClosestPoint fc_closest(const FcHandle<Geom_Surface>& rS) {
    return [rS](const detail::PatchVec& rX, detail::PatchVec& rFoot) {
        gp_Pnt f;
        if (!fc_project(rS, gp_Pnt(rX[0], rX[1], rX[2]), f))
            return false;
        rFoot = {f.X(), f.Y(), f.Z()};
        return true;
    };
}

// The unit normal of @p rS at the point of it nearest a point, for the
// OpenCASCADE-free fits of `detail/feature_fit`.
detail::NormalAt fc_normal(const FcHandle<Geom_Surface>& rS) {
    return [rS](const detail::PatchVec& rX, detail::PatchVec& rN) {
        const gp_Vec n = fc_normal_at(rS, gp_Pnt(rX[0], rX[1], rX[2]));
        const double len = n.Magnitude();
        if (!(len > 0.0))
            return false;
        rN = {n.X() / len, n.Y() / len, n.Z() / len};
        return true;
    };
}

namespace {

// A chamfer or conic blend (roadmap 6.3.2), as a B-spline interpolating its
// cross-sections along the first rail -- straight chords, or the conic arcs
// of its weight law -- each widened by 15% at both ends and the rail carried
// a tenth of its length past the ends of an open one, so the face trims
// inside its surface. A closed rail gives a surface periodic along it. Null
// when a section misses.
FcHandle<Geom_Surface> fc_section_blend_surface(const detail::SectionBlendFit& rFit) {
    const double len = rFit.mLength;
    const bool closed = rFit.mClosed;
    const double t0 = closed ? 0.0 : -0.1 * len, t1 = closed ? len : 1.1 * len;
    const int n = std::clamp(static_cast<int>(2 * rFit.mRail1.size()) + 1, 8, 256);
    const int na = rFit.mChamfer ? 4 : 13;
    TColgp_Array2OfPnt grid(1, n, 1, na);
    for (int i = 0; i < n; ++i) {
        const double t = closed ? len * i / n : t0 + (t1 - t0) * i / (n - 1);
        for (int j = 0; j < na; ++j) {
            detail::PatchVec p{};
            if (!rFit.At(t, -0.15 + 1.3 * j / (na - 1), p))
                return {};
            grid.SetValue(i + 1, j + 1, gp_Pnt(p[0], p[1], p[2]));
        }
    }
    GeomAPI_PointsToBSplineSurface fit;
    fit.Interpolate(grid, Approx_IsoParametric, closed);
    if (!fit.IsDone())
        return {};
    return FcHandle<Geom_Surface>(fit.Surface());
}

// A vertex blend (roadmap 6.3.1): a plate surface through the patch's
// vertices that meets each neighbour tangentially along the boundary loop,
// approximated by a B-spline (widened by a tenth, so the face trims inside
// it). @p rLoop and @p rAcross are the loop's vertices and the neighbour
// across the edge leaving each; @p rSurface the neighbours' surfaces. Null
// when the plate cannot be built or a boundary point does not project.
FcHandle<Geom_Surface> fc_vertex_blend_surface(const std::vector<gp_Pnt>& rPts,
                                               const std::vector<std::size_t>& rLoop,
                                               const std::vector<std::int64_t>& rAcross,
                                               const std::vector<std::uint8_t>& rOnLoop,
                                               const std::vector<FcHandle<Geom_Surface>>& rSurface,
                                               double Tol) {
    GeomPlate_BuildPlateSurface plate(3, 15, 2, 1e-5, 0.1 * Tol, 0.01, 0.1);
    const std::size_t loop_step = std::max<std::size_t>(1, rLoop.size() / 96);
    for (std::size_t i = 0; i < rLoop.size(); i += loop_step) {
        const FcHandle<Geom_Surface>& s = rSurface[static_cast<std::size_t>(rAcross[i])];
        GeomAPI_ProjectPointOnSurf proj(rPts[rLoop[i]], s);
        if (!proj.IsDone() || proj.NbPoints() == 0)
            return {};
        double u = 0.0, v = 0.0;
        proj.LowerDistanceParameters(u, v);
        plate.Add(new GeomPlate_PointConstraint(u, v, s, 1, 0.1 * Tol, 0.01, 0.1));
    }
    std::vector<std::size_t> inner;
    for (std::size_t i = 0; i < rPts.size(); ++i)
        if (!rOnLoop[i])
            inner.push_back(i);
    const std::size_t inner_step = std::max<std::size_t>(1, inner.size() / 256);
    for (std::size_t i = 0; i < inner.size(); i += inner_step)
        plate.Add(new GeomPlate_PointConstraint(rPts[inner[i]], 0, 0.1 * Tol));
    plate.Perform();
    if (!plate.IsDone())
        return {};
    const FcHandle<GeomPlate_Surface> ps = plate.Surface();
    GeomPlate_MakeApprox approx(ps, 0.1 * Tol, 16, 8, 10.0 * Tol, 0, GeomAbs_C1, 1.1);
    const FcHandle<Geom_BSplineSurface> bs = approx.Surface();
    if (bs.IsNull())
        return {};
    return FcHandle<Geom_Surface>(bs);
}

// A rolling-ball blend of the radius `rFit.mRadius` gives along its rail, as
// a B-spline through its cross-sections. The balls touching both surfaces are
// solved along the rail (one that does not solve, where a neighbour ends, is
// left out), and smooth laws of the rail parameter are fitted through their
// centres and the directions to their feet, which irons out where a fitted
// neighbour wavers and carries the sections past the ends of an open rail (by
// a tenth of it, continuing the laws linearly) so the face trims inside its
// surface. Each grid row is the
// arc of the ball's characteristic circle from one foot to the other, widened
// by 15% at each end. A closed rail gives a surface periodic along it. Null
// when too few balls solve or no law follows them.
FcHandle<Geom_Surface> fc_rolling_ball_surface(const detail::RollingBallFit& rFit,
                                               const detail::ClosestPoint& rS1,
                                               const detail::ClosestPoint& rS2, double Tol,
                                               double Scale) {
    using detail::PatchVec;
    const double len = rFit.mLength;
    const bool closed = rFit.mClosed;
    double rmin = std::numeric_limits<double>::infinity();
    for (int i = 0; i <= 16; ++i)
        rmin = std::min(rmin, rFit.mRadius.At(len * i / 16.0));
    if (!(rmin > 0.0) || rFit.mT.empty())
        return {};
    // The balls.
    const int ns = std::clamp(static_cast<int>(std::ceil(len / (0.25 * rmin))) + 1, 16, 256);
    std::vector<double> at;
    std::array<std::vector<double>, 10> val;  // centre, foot directions 1 and 2, radius
    for (int i = 0; i < ns; ++i) {
        const double t = closed ? len * i / ns : len * i / (ns - 1);
        const detail::RollingBallSection s =
            detail::rolling_ball_section(rFit, rS1, rS2, t, rFit.RailTangent(t), Scale);
        if (!s.mOk)
            continue;
        at.push_back(t);
        for (int k = 0; k < 3; ++k) {
            val[static_cast<std::size_t>(k)].push_back(s.mCentre[static_cast<std::size_t>(k)]);
            val[static_cast<std::size_t>(3 + k)].push_back(
                (s.mFoot1[static_cast<std::size_t>(k)] - s.mCentre[static_cast<std::size_t>(k)]) /
                s.mRadius);
            val[static_cast<std::size_t>(6 + k)].push_back(
                (s.mFoot2[static_cast<std::size_t>(k)] - s.mCentre[static_cast<std::size_t>(k)]) /
                s.mRadius);
        }
        val[9].push_back(s.mRadius);
    }
    if (4 * at.size() < 3 * static_cast<std::size_t>(ns) || at.size() < 8)
        return {};
    // The laws: the lowest degree that follows every ball's centre and radius
    // within a quarter of the tolerance (a fitted neighbour, within half of
    // it, moves the balls that much). The directions to the feet only ride
    // along, smoothed: a ball resting on a nearly flat stretch of a fitted
    // face touches it where its normal happens to point, which wanders far
    // more than the face does, and the arcs are widened past their feet.
    const double l0 = closed ? 0.0 : at.front(), l1 = closed ? len : at.back();
    std::array<detail::FeatureLaw, 10> law;
    bool found = false;
    const int max_degree = std::min(closed ? 12 : 16, static_cast<int>(at.size()) / 3);
    for (int d = 1; d <= max_degree && !found; ++d) {
        bool ok = true;
        for (std::size_t q = 0; q < 10 && ok; ++q)
            ok = detail::feature_law_fit(at, val[q], closed, l0, l1, d, law[q]);
        if (!ok)
            break;
        // Across the spine only: along it, a ball's place is the rail's
        // arc length, which a wavering rail stretches, not geometry.
        double worst = 0.0;
        for (std::size_t i = 0; i < at.size(); ++i) {
            gp_Vec e(val[0][i] - law[0].At(at[i]), val[1][i] - law[1].At(at[i]),
                     val[2][i] - law[2].At(at[i]));
            gp_Vec tan(law[0].Slope(at[i]), law[1].Slope(at[i]), law[2].Slope(at[i]));
            if (tan.Magnitude() > 0.0) {
                tan.Normalize();
                e -= tan * e.Dot(tan);
            }
            worst = std::max({worst, e.Magnitude(), std::fabs(law[9].At(at[i]) - val[9][i])});
        }
        found = worst <= 0.25 * Tol;
    }
    if (!found)
        return {};
    // A law at T, continued linearly past the ends of an open rail.
    auto eval = [&](std::size_t Q, double T, double* pSlope) {
        const double c = closed ? T : std::clamp(T, l0, l1);
        const double slope = law[Q].Slope(c);
        if (pSlope)
            *pSlope = slope;
        return law[Q].At(c) + (T - c) * slope;
    };
    const double t0 = closed ? 0.0 : -0.1 * len, t1 = closed ? len : 1.1 * len;
    const int n = std::clamp(static_cast<int>(std::ceil((t1 - t0) / (0.25 * rmin))) + 1, 8, 256);
    const int na = 13;
    TColgp_Array2OfPnt grid(1, n, 1, na);
    for (int i = 0; i < n; ++i) {
        const double t = closed ? len * i / n : t0 + (t1 - t0) * i / (n - 1);
        double dc[3];
        const gp_Pnt c(eval(0, t, &dc[0]), eval(1, t, &dc[1]), eval(2, t, &dc[2]));
        const double r = eval(9, t, nullptr);
        gp_Vec u1(eval(3, t, nullptr), eval(4, t, nullptr), eval(5, t, nullptr));
        gp_Vec u2(eval(6, t, nullptr), eval(7, t, nullptr), eval(8, t, nullptr));
        const gp_Vec tan(dc[0], dc[1], dc[2]);
        if (!(r > 0.0) || u1.Magnitude() <= 0.0 || u2.Magnitude() <= 0.0 || tan.Magnitude() <= 0.0)
            return {};
        u1.Normalize();
        u2.Normalize();
        const gp_Pnt f1 = c.Translated(u1 * r), f2 = c.Translated(u2 * r);
        gp_Vec d(f1, f2);
        if (d.Magnitude() <= 0.0)
            return {};
        d.Normalize();
        // The characteristic circle: the ball cut by the plane through both
        // feet most nearly normal to the spine.
        gp_Vec nrm = tan - d * tan.Dot(d);
        if (nrm.Magnitude() <= 1e-12 * tan.Magnitude())
            return {};
        nrm.Normalize();
        const double delta = gp_Vec(c, f1).Dot(nrm);
        const double rho2 = r * r - delta * delta;
        if (!(rho2 > 0.0))
            return {};
        const double rho = std::sqrt(rho2);
        const gp_Pnt cc = c.Translated(nrm * delta);
        gp_Vec a(cc, f1);
        if (a.Magnitude() <= 0.0)
            return {};
        a.Normalize();
        const gp_Vec b2(cc, f2);
        gp_Vec b = b2 - a * b2.Dot(a);
        if (b.Magnitude() <= 1e-12 * rho)
            return {};
        b.Normalize();
        const double w = std::atan2(b2.Dot(b), b2.Dot(a));
        for (int j = 0; j < na; ++j) {
            const double phi = -0.15 * w + 1.3 * w * j / (na - 1);
            grid.SetValue(i + 1, j + 1,
                          cc.Translated(a * (rho * std::cos(phi)) + b * (rho * std::sin(phi))));
        }
    }
    // Interpolated rather than approximated: the grid points lie on the ball
    // family exactly, and a knot at every row and column keeps OpenCASCADE's
    // mesher (7.6 meshes a long, thin approximated surface with few spans far
    // coarser than the deflection asked of it) dense enough across the arcs.
    GeomAPI_PointsToBSplineSurface fit;
    fit.Interpolate(grid, Approx_IsoParametric, closed);
    if (!fit.IsDone())
        return {};
    return FcHandle<Geom_Surface>(fit.Surface());
}

// A helical surface of any profile, as a B-spline through a grid over the
// patch's profile and angular extent, slightly widened so the face trims
// inside it.
FcHandle<Geom_Surface> fc_helical_surface(const detail::HelicalFit& rH, double Tol) {
    const double span = rH.mThetaMax - rH.mThetaMin;
    const double ds = 0.05 * (rH.mS1 - rH.mS0), dth = 0.02 * span;
    const double s0 = rH.mS0 - ds, s1 = rH.mS1 + ds;
    const double th0 = rH.mThetaMin - dth, th1 = rH.mThetaMax + dth;
    const int ns = rH.mStraight ? 4 : 13;
    const int nth =
        std::clamp(static_cast<int>(std::ceil((th1 - th0) / (2.0 * kFcPi) * 48.0)) + 1, 8, 2048);
    TColgp_Array2OfPnt grid(1, ns, 1, nth);
    for (int j = 0; j < nth; ++j)
        for (int i = 0; i < ns; ++i) {
            const detail::PatchVec p =
                rH.At(s0 + (s1 - s0) * i / (ns - 1), th0 + (th1 - th0) * j / (nth - 1));
            grid.SetValue(i + 1, j + 1, gp_Pnt(p[0], p[1], p[2]));
        }
    GeomAPI_PointsToBSplineSurface fit(grid, Approx_IsoParametric, rH.mStraight ? 1 : 3,
                                       rH.mStraight ? 3 : 5, GeomAbs_C2, 0.1 * Tol);
    if (!fit.IsDone())
        return {};
    return FcHandle<Geom_Surface>(fit.Surface());
}

}  // namespace

// The fitted surfaces, each oriented so its normal points out of the skin.
void FcRun::FitAnalytic() {
    mFacetsOf.assign(mNumRows, {});
    for (std::size_t f = 0; f < mNumFacets; ++f)
        if (mSkin.mRow[f] >= 0)
            mFacetsOf[static_cast<std::size_t>(mSkin.mRow[f])].push_back(f);
    for (std::size_t r = 0; r < mNumRows; ++r)
        log::debug("fit_cad: patch {}: fitted type {}, {} facet(s)", mSkin.mPatches[r].mLabel,
                   mSkin.mPatches[r].mType, mFacetsOf[r].size());
    mSurfaces.assign(mNumRows, {});
    mAnalytic.assign(mNumRows, 0);
    // What each row went through, for `FitCadResult::mFaces` (v17.12.0).
    mRowInfo.assign(mNumRows, {});
    mFeature.assign(mNumRows, 0);
    for (std::size_t r = 0; r < mNumRows; ++r) {
        if (!mSkin.mPatches[r].mAccepted || mFacetsOf[r].empty())
            continue;
        std::vector<std::int64_t> verts;
        for (std::size_t f : mFacetsOf[r])
            for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k)
                verts.push_back(mrFacets.mNodes[static_cast<std::size_t>(k)]);
        std::sort(verts.begin(), verts.end());
        verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
        std::vector<gp_Pnt> pts;
        for (std::int64_t v : verts)
            pts.push_back(fc_point(mrFacets.mXyz, v));
        try {
            FcHandle<Geom_Surface> s = fc_surface(mSkin.mPatches[r], pts);
            if (s.IsNull())
                continue;
            mSurfaces[r] = Orient(r, s);
            mAnalytic[r] = 1;
        } catch (const Standard_Failure&) {
        }
    }
}

// Row R as local triangles, its points numbered as they are first seen, and the
// points again for the OpenCASCADE-free fits.
void FcRun::PatchMesh(std::size_t R, std::vector<gp_Pnt>& rPts,
                      std::vector<std::array<std::size_t, 3>>& rTris,
                      std::vector<detail::PatchVec>& rFlat) const {
    std::unordered_map<std::int64_t, std::size_t> local;
    rPts.clear();
    rTris.clear();
    auto vid = [&](std::int64_t V) {
        auto ins = local.emplace(V, rPts.size());
        if (ins.second)
            rPts.push_back(fc_point(mrFacets.mXyz, V));
        return ins.first->second;
    };
    for (std::size_t f : mFacetsOf[R]) {
        const std::int64_t b = mrFacets.mStart[f], n = mrFacets.mStart[f + 1] - b;
        const std::size_t a0 = vid(mrFacets.mNodes[static_cast<std::size_t>(b)]);
        for (std::int64_t k = 1; k + 1 < n; ++k)
            rTris.push_back({a0, vid(mrFacets.mNodes[static_cast<std::size_t>(b + k)]),
                             vid(mrFacets.mNodes[static_cast<std::size_t>(b + k + 1)])});
    }
    rFlat.resize(rPts.size());
    for (std::size_t i = 0; i < rPts.size(); ++i)
        rFlat[i] = {rPts[i].X(), rPts[i].Y(), rPts[i].Z()};
}

// The global vertex of each local one of PatchMesh, in its first-seen order.
std::vector<std::int64_t> FcRun::PatchGlobals(std::size_t R) const {
    std::vector<std::int64_t> global;
    std::unordered_map<std::int64_t, std::size_t> seen;
    for (std::size_t f : mFacetsOf[R])
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k) {
            const std::int64_t g = mrFacets.mNodes[static_cast<std::size_t>(k)];
            if (seen.emplace(g, global.size()).second)
                global.push_back(g);
        }
    return global;
}

// Across the mesh edge (Ga, Gb) from patch R: the other row, or -1, and
// that facet and R's own (-1 where there is none).
std::int64_t FcRun::RowAcross(std::size_t R, std::int64_t Ga, std::int64_t Gb, std::int64_t* pMine,
                              std::int64_t* pTheirs) const {
    auto it = mSkin.mEdgeFacets.find({std::min(Ga, Gb), std::max(Ga, Gb)});
    std::int64_t mine = -1, theirs = -1, row = -1;
    if (it != mSkin.mEdgeFacets.end())
        for (std::int64_t g : it->second) {
            if (g < 0)
                continue;
            const std::int64_t q = mSkin.mRow[static_cast<std::size_t>(g)];
            if (q == static_cast<std::int64_t>(R)) {
                mine = g;
            } else if (q >= 0) {
                theirs = g;
                row = q;
            }
        }
    if (pMine)
        *pMine = mine;
    if (pTheirs)
        *pTheirs = theirs;
    return row;
}

// @p S, or its reverse, so that its normal points out of row R's facets.
FcHandle<Geom_Surface> FcRun::Orient(std::size_t R, FcHandle<Geom_Surface> S) const {
    const std::size_t step = std::max<std::size_t>(1, mFacetsOf[R].size() / 64);
    double agree = 0.0;
    for (std::size_t i = 0; i < mFacetsOf[R].size(); i += step) {
        const std::size_t f = mFacetsOf[R][i];
        gp_XYZ c(0.0, 0.0, 0.0);
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k)
            c += fc_point(mrFacets.mXyz, mrFacets.mNodes[static_cast<std::size_t>(k)]).XYZ();
        c /= static_cast<double>(mrFacets.mStart[f + 1] - mrFacets.mStart[f]);
        const gp_Vec nrm = fc_normal_at(S, gp_Pnt(c));
        agree += nrm.X() * mrFacets.mNormals[f * 3] + nrm.Y() * mrFacets.mNormals[f * 3 + 1] +
                 nrm.Z() * mrFacets.mNormals[f * 3 + 2];
    }
    return agree < 0.0 ? FcHandle<Geom_Surface>(S->UReversed()) : S;
}

bool FcRun::ParamsFinite(std::size_t R) const {
    const auto& r_params = mSkin.mPatches[R].mParams;
    return std::all_of(r_params.begin(), r_params.end(), [](double X) { return std::isfinite(X); });
}

// A patch still without a face, that no accepted primitive explains.
bool FcRun::Unexplained(std::size_t R) const {
    const std::int32_t type = mSkin.mPatches[R].mType;
    return !mAnalytic[R] && !(type >= 1 && type <= 5 && ParamsFinite(R));
}

// A new row owning @p Facets, with no surface yet; its index.
std::size_t FcRun::AppendRow(std::vector<std::size_t> Facets, double Tolerance) {
    const std::size_t row = mSkin.mPatches.size();
    FcPatch piece;
    piece.mLabel = mNextLabel++;
    piece.mType = 0;
    piece.mParams.fill(std::numeric_limits<double>::quiet_NaN());
    piece.mTolerance = Tolerance;
    for (std::size_t f : Facets)
        mSkin.mRow[f] = static_cast<std::int64_t>(row);
    mSkin.mPatches.push_back(piece);
    mFacetsOf.push_back(std::move(Facets));
    mSurfaces.emplace_back();
    mAnalytic.push_back(0);
    return row;
}

bool FcRun::IsPrimitive(std::size_t R) const {
    const std::int32_t t = mSkin.mPatches[R].mType;
    return mAnalytic[R] && t >= 1 && t <= 5;
}

// The rows across a patch's boundary, by the length they share (longest
// first), and the patch's perimeter.
std::vector<std::pair<double, std::int64_t>> FcRun::Neighbours(std::size_t R,
                                                               double& rPerimeter) const {
    std::map<std::int64_t, double> shared;
    rPerimeter = 0.0;
    for (std::size_t f : mFacetsOf[R])
        for (std::int64_t k = mrFacets.mStart[f]; k < mrFacets.mStart[f + 1]; ++k) {
            const std::int64_t a = mrFacets.mNodes[static_cast<std::size_t>(k)];
            const std::int64_t b = mrFacets.mNodes[static_cast<std::size_t>(
                k + 1 < mrFacets.mStart[f + 1] ? k + 1 : mrFacets.mStart[f])];
            auto it = mSkin.mEdgeFacets.find({std::min(a, b), std::max(a, b)});
            if (it == mSkin.mEdgeFacets.end())
                continue;
            for (std::int64_t g : it->second) {
                if (g < 0 || static_cast<std::size_t>(g) == f)
                    continue;
                const std::int64_t q = mSkin.mRow[static_cast<std::size_t>(g)];
                if (q == static_cast<std::int64_t>(R))
                    continue;
                const double len = fc_point(mrFacets.mXyz, a).Distance(fc_point(mrFacets.mXyz, b));
                rPerimeter += len;
                if (q >= 0)
                    shared[q] += len;
            }
        }
    std::vector<std::pair<double, std::int64_t>> by_length;
    for (const auto& kv : shared)
        by_length.emplace_back(-kv.second, kv.first);
    std::sort(by_length.begin(), by_length.end());
    return by_length;
}

// Row R becomes the face @p rS of type @p Type.
void FcRun::Accept(std::size_t R, const FcHandle<Geom_Surface>& rS, std::int64_t Type,
                   std::uint8_t Feature) {
    mSurfaces[R] = Orient(R, rS);
    mAnalytic[R] = 1;
    mSkin.mPatches[R].mType = static_cast<std::int32_t>(Type);
    mSkin.mPatches[R].mAccepted = true;
    mFeature[R] = Feature;
}

// Whether row R runs between two primitives along most of its boundary, other
// than two parallel planes.
bool FcRun::BlendLike(std::size_t R) const {
    double perimeter = 0.0;
    const std::vector<std::pair<double, std::int64_t>> by_length = Neighbours(R, perimeter);
    if (by_length.size() < 2)
        return false;
    const std::size_t q1 = static_cast<std::size_t>(by_length[0].second);
    const std::size_t q2 = static_cast<std::size_t>(by_length[1].second);
    if (!IsPrimitive(q1) || !IsPrimitive(q2) ||
        -(by_length[0].first + by_length[1].first) < 0.6 * perimeter)
        return false;
    const FcPatch& a = mSkin.mPatches[q1];
    const FcPatch& b = mSkin.mPatches[q2];
    if (a.mType != 1 || b.mType != 1)
        return true;
    const gp_Vec na(a.mParams[3], a.mParams[4], a.mParams[5]);
    const gp_Vec nb(b.mParams[3], b.mParams[4], b.mParams[5]);
    return na.Crossed(nb).Magnitude() > 1e-6 * na.Magnitude() * nb.Magnitude();
}

// Kinematic surfaces (`mKinematicSurfaces`), by `detail::kinematic_fit`
// as the native backend does. Before the fillets and threads, a patch no
// primitive explains is tried as a surface of linear extrusion or of
// revolution unless it is a blend's: between two primitives along most
// of its boundary, other than two parallel planes, which meet nowhere (a
// chamfer's straight sections would claim the wall between them and
// fail). A band (a wall closed round) is cut into two discs, appended as
// rows, both of which must fit. After the threads (whose own fit knows
// their neighbours), what is left is tried as any of the three.
void FcRun::FitKinematicEarly() {
    if (!mrOptions.mKinematicSurfaces)
        return;
    KinematicPass(false);
    // The halves are rows from here on.
    mNumRows = mSkin.mPatches.size();
}

void FcRun::FitKinematicLate() {
    if (mrOptions.mKinematicSurfaces)
        KinematicPass(true);
}

void FcRun::KinematicPass(bool Late) {
    detail::KinematicOptions ko;
    ko.mTolerance = mTol;
    ko.mHelical = Late;
    // The patch's triangles and the facet each came from.
    const auto tri_facets = [&](std::size_t R) {
        std::vector<std::size_t> out;
        for (std::size_t f : mFacetsOf[R])
            for (std::int64_t k = 1; k + 1 < mrFacets.mStart[f + 1] - mrFacets.mStart[f]; ++k)
                out.push_back(f);
        return out;
    };
    // The OpenCASCADE surface of a fit, or null.
    const auto occt_surface = [&](const detail::KinematicFit& rFit) -> FcHandle<Geom_Surface> {
        if (rFit.mKind == detail::KinematicKind::Helical)
            return fc_occt_bspline(rFit.mSurface);
        const detail::BsplineCurve& c = rFit.mProfile;
        const FcHandle<Geom_Curve> curve = fc_occt_bspline_curve(rFit.SweptCurve());
        const gp_Dir axis(rFit.mAxis[0], rFit.mAxis[1], rFit.mAxis[2]);
        if (rFit.mKind == detail::KinematicKind::Extrusion) {
            const FcHandle<Geom_Surface> ext = new Geom_SurfaceOfLinearExtrusion(curve, axis);
            return FcHandle<Geom_Surface>(
                new Geom_RectangularTrimmedSurface(ext, rFit.mV0, rFit.mV1, Standard_False));
        }
        // A surface of revolution, as its exact rational B-spline over the
        // angles and the whole profile: the NURBS form is then the
        // surface itself, its trims inside its domain.
        const FcHandle<Geom_Surface> rev = new Geom_SurfaceOfRevolution(
            curve, gp_Ax1(gp_Pnt(rFit.mOrigin[0], rFit.mOrigin[1], rFit.mOrigin[2]), axis));
        const FcHandle<Geom_Surface> exact = GeomConvert::SurfaceToBSplineSurface(
            new Geom_RectangularTrimmedSurface(rev, rFit.mV0, rFit.mV1, c.T0(), c.T1()));
        return exact;
    };
    // Fit row R's facets; its surface and record when it is a face.
    struct Kin {
        FcHandle<Geom_Surface> mSurface;
        std::int64_t mType = 0;
        FcRowInfo mInfo;
    };
    const auto fit_facets =
        [&](const std::vector<gp_Pnt>& rPts, const std::vector<std::array<std::size_t, 3>>& rTris,
            const std::vector<detail::PatchVec>& rFlat, std::int64_t Label) -> Kin {
        Kin k;
        const detail::KinematicFit fit = detail::kinematic_fit(rFlat, rTris, ko);
        log::debug("fit_cad: kinematic fit of patch {} ({} triangles): {}", Label, rTris.size(),
                   fit.mOk ? "type " + std::to_string(static_cast<int>(fit.mKind)) : fit.mWhy);
        if (!fit.mOk)
            return k;
        try {
            FcHandle<Geom_Surface> srf = occt_surface(fit);
            if (!srf.IsNull() && fc_surface_fits(srf, rPts, rTris, mTol, false, true)) {
                k.mSurface = srf;
                k.mType = static_cast<std::int64_t>(fit.mKind);
                k.mInfo.mTried = true;
                k.mInfo.mNumControl = static_cast<std::int64_t>(
                    fit.mKind == detail::KinematicKind::Helical ? fit.mSurface.NumPoles()
                                                                : fit.mProfile.mPoles.size());
                k.mInfo.mMaxDist = fit.mMaxDist;
                k.mInfo.mRmsDist = fit.mRmsDist;
                k.mInfo.mReverseMaxDist = fit.mReverseMaxDist;
            } else {
                log::debug("fit_cad: patch {}: the kinematic surface strays from it", Label);
            }
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: patch {} has no kinematic surface: {}", Label,
                       rErr.GetMessageString());
        }
        return k;
    };
    const auto take = [&](std::size_t R, const Kin& rK) {
        Accept(R, rK.mSurface, rK.mType, 0);
        fc_row(mRowInfo, R) = rK.mInfo;
        mKinematicRow.resize(std::max(mKinematicRow.size(), R + 1), 0);
        mKinematicRow[R] = 1;
    };
    const std::size_t rows = mSkin.mPatches.size();
    for (std::size_t r = 0; r < rows; ++r) {
        const bool finite = ParamsFinite(r);
        const std::int32_t type = mSkin.mPatches[r].mType;
        if (mFacetsOf[r].empty() || mAnalytic[r] || (type >= 1 && type <= 5 && finite) ||
            (!Late && BlendLike(r)))
            continue;
        std::vector<gp_Pnt> pts;
        std::vector<std::array<std::size_t, 3>> tris;
        std::vector<detail::PatchVec> flat;
        PatchMesh(r, pts, tris, flat);
        if (!detail::kinematic_is_band(tris)) {
            const Kin k = fit_facets(pts, tris, flat, mSkin.mPatches[r].mLabel);
            if (!k.mSurface.IsNull())
                take(r, k);
            continue;
        }
        if (Late)
            continue;  // a band was cut before the threads
        std::size_t num = 0;
        const std::vector<std::int64_t> piece = detail::patch_split_to_discs(flat, tris, 24, num);
        if (num != 2)
            continue;
        const std::vector<std::size_t> tf = tri_facets(r);
        std::vector<std::vector<std::size_t>> pf(2);
        for (std::size_t t = 0; t < tris.size(); ++t) {
            if (t > 0 && tf[t] == tf[t - 1])
                continue;
            pf[static_cast<std::size_t>(piece[t])].push_back(tf[t]);
        }
        // Both halves fitted before either becomes a row.
        Kin halves[2];
        bool ok = true;
        const std::vector<std::size_t> whole = mFacetsOf[r];
        for (std::size_t h = 0; h < 2 && ok; ++h) {
            mFacetsOf[r] = pf[h];
            std::vector<gp_Pnt> hp;
            std::vector<std::array<std::size_t, 3>> ht;
            std::vector<detail::PatchVec> hf;
            PatchMesh(r, hp, ht, hf);
            halves[h] = fit_facets(hp, ht, hf, mSkin.mPatches[r].mLabel);
            ok = !halves[h].mSurface.IsNull();
        }
        mFacetsOf[r] = whole;
        if (!ok)
            continue;
        mFacetsOf[r].clear();
        for (std::size_t h = 0; h < 2; ++h) {
            const std::size_t row = AppendRow(pf[h], mSkin.mPatches[r].mTolerance);
            mFeature.resize(row + 1, 0);
            take(row, halves[h]);
        }
    }
}

// A patch between two analytic faces as a rolling-ball fillet, of one radius or
// of a radius varying along its rail; true when it is one.
bool FcRun::TryFillet(std::size_t r, const FcPatchGeometry& rP) {
    const std::vector<std::pair<double, std::int64_t>>& by_length = rP.mByLength;
    const std::vector<gp_Pnt>& pts = rP.mPts;
    const std::vector<std::array<std::size_t, 3>>& tris = rP.mTris;
    const std::vector<detail::PatchVec>& flat = rP.mFlat;
    const double perimeter = rP.mPerimeter;
    const std::size_t q1 = static_cast<std::size_t>(by_length[0].second);
    const std::size_t q2 = static_cast<std::size_t>(by_length[1].second);
    const double along = -(by_length[0].first + by_length[1].first);
    if (IsPrimitive(q1) && IsPrimitive(q2) && along >= 0.6 * perimeter) {
        const detail::FilletFit ff = detail::fillet_fit(
            flat, tris, mSkin.mPatches[q1].mType, mSkin.mPatches[q1].mParams.data(),
            mSkin.mPatches[q2].mType, mSkin.mPatches[q2].mParams.data(), 0.5 * mTol, mSkin.mScale);
        if (ff.mOk && ff.mRms <= mTol) {
            FcHandle<Geom_Surface> fs = fc_fillet_surface(mSurfaces[q1], mSurfaces[q2], ff, mTol);
            if (!fs.IsNull() && fc_surface_fits(fs, pts, tris, mTol)) {
                Accept(r, fs, kFitCadFilletType, 0);
                log::debug("fit_cad: patch {} is a fillet of radius {}", mSkin.mPatches[r].mLabel,
                           ff.mRadius);
                return true;
            }
        }
        log::debug("fit_cad: patch {} is not a rolling-ball fillet (rms {})",
                   mSkin.mPatches[r].mLabel, ff.mRms);
        // No one radius explains it: a radius varying along the
        // rail, the face built through its cross-sections.
        const detail::ClosestPoint s1 = fc_closest(mSurfaces[q1]);
        const detail::ClosestPoint s2 = fc_closest(mSurfaces[q2]);
        const detail::RollingBallFit rb =
            detail::rolling_ball_fit(flat, tris, s1, s2, 0.5 * mTol, mSkin.mScale, mTol);
        if (rb.mOk) {
            FcHandle<Geom_Surface> fs = fc_rolling_ball_surface(rb, s1, s2, mTol, mSkin.mScale);
            if (!fs.IsNull() && fc_surface_fits(fs, pts, tris, mTol, false, true)) {
                Accept(r, fs, kFitCadFilletType, rb.mVariable ? kFcVariable : 0);
                log::debug("fit_cad: patch {} is a fillet of radius {} to {}",
                           mSkin.mPatches[r].mLabel, rb.mRadius.At(0.0), rb.mRadius.At(rb.mLength));
                return true;
            }
            log::debug("fit_cad: patch {}: the fillet of varying radius {}",
                       mSkin.mPatches[r].mLabel,
                       fs.IsNull() ? "has no cross-section" : "strays from it");
        } else {
            log::debug("fit_cad: patch {} is no fillet of varying radius",
                       mSkin.mPatches[r].mLabel);
        }
    }
    return false;
}

// A patch as a thread face: a straight flank, then any profile, then one of
// varying pitch or on a taper.
void FcRun::TryThread(std::size_t r, const FcPatchGeometry& rP) {
    const std::vector<std::pair<double, std::int64_t>>& by_length = rP.mByLength;
    const std::vector<gp_Pnt>& pts = rP.mPts;
    const std::vector<std::array<std::size_t, 3>>& tris = rP.mTris;
    const std::vector<detail::PatchVec>& flat = rP.mFlat;
    // The axis of a neighbouring cylinder or cone, the one sharing
    // the most boundary first: the first whose axis the flank
    // winds about wins (a neighbour can be a cone of the end cap).
    const double* seed = nullptr;
    std::int32_t seed_type = 0;
    bool threaded = false;
    std::vector<std::pair<const double*, std::int32_t>> axes;
    for (const auto& nb : by_length) {
        const std::size_t q = static_cast<std::size_t>(nb.second);
        const std::int32_t t = mSkin.mPatches[q].mType;
        if (!IsPrimitive(q) || (t != 3 && t != 4))
            continue;
        const double* pp = mSkin.mPatches[q].mParams.data();
        axes.emplace_back(pp, t);
        if (threaded)
            continue;
        if (seed == nullptr) {
            seed = pp;
            seed_type = t;
        }
        const detail::HelicoidFit hf =
            detail::helicoid_fit(flat, tris, {pp[0], pp[1], pp[2]}, {pp[3], pp[4], pp[5]});
        if (hf.mOk && hf.mMax <= 0.5 * mTol) {
            FcHandle<Geom_Surface> hs = fc_helicoid_surface(hf, mTol);
            if (!hs.IsNull() && fc_surface_fits(hs, pts, tris, mTol)) {
                // A straight flank beside a cone is cut on its taper:
                // the same ruled helicoid, of an apparent pitch.
                Accept(r, hs, kFitCadHelicalType, t == 4 ? kFcTapered : 0);
                threaded = true;
                log::debug("fit_cad: patch {} is a thread flank of pitch {}",
                           mSkin.mPatches[r].mLabel, hf.Pitch());
            }
        } else {
            log::debug("fit_cad: patch {} is not a thread flank (max {})", mSkin.mPatches[r].mLabel,
                       hf.mMax);
        }
        if (threaded) {
            seed = pp;
            seed_type = t;
        }
    }
    // Any profile, about one of those axes or the screw the patch fits.
    if (!threaded) {
        detail::HelicalFit hf;
        for (const auto& ax : axes) {
            const double* pp = ax.first;
            const detail::PatchVec o{pp[0], pp[1], pp[2]};
            const detail::PatchVec a{pp[3], pp[4], pp[5]};
            hf = detail::helical_fit(flat, tris, &o, &a, mTol);
            if (hf.mOk) {
                seed = pp;
                seed_type = ax.second;
                break;
            }
        }
        if (!hf.mOk)
            hf = detail::helical_fit(flat, tris, nullptr, nullptr, mTol);
        if (hf.mOk) {
            FcHandle<Geom_Surface> hs = fc_helical_surface(hf, mTol);
            if (!hs.IsNull() && fc_surface_fits(hs, pts, tris, mTol, false, true)) {
                Accept(r, hs, kFitCadHelicalType, hf.mStraight ? 0 : kFcRounded);
                log::debug("fit_cad: patch {} is a helical face of pitch {}{}",
                           mSkin.mPatches[r].mLabel, hf.Pitch(), hf.mStraight ? "" : ", rounded");
            } else {
                log::debug("fit_cad: patch {}: the helical face strays from it",
                           mSkin.mPatches[r].mLabel);
            }
        }
    }
    // Tapered and variable-pitch threads (roadmap 6.3.3), tried
    // only where every constant screw failed: a straight flank
    // whose pitch changes along it, then any profile on a screw
    // whose pitch changes and that moves out along a taper.
    if (!mAnalytic[r] && seed != nullptr) {
        const detail::HelicoidFit hv = detail::helicoid_fit(flat, tris, {seed[0], seed[1], seed[2]},
                                                            {seed[3], seed[4], seed[5]}, true);
        if (hv.mOk && hv.mMax <= 0.5 * mTol &&
            std::fabs(hv.PitchAt(hv.mThetaMax) - hv.PitchAt(hv.mThetaMin)) > mTol) {
            FcHandle<Geom_Surface> hs = fc_helicoid_surface(hv, mTol);
            if (!hs.IsNull() && fc_surface_fits(hs, pts, tris, mTol)) {
                Accept(r, hs, kFitCadHelicalType,
                       static_cast<std::uint8_t>(kFcVariablePitch |
                                                 (seed_type == 4 ? kFcTapered : 0)));
                log::debug("fit_cad: patch {} is a thread flank of pitch {} to {}",
                           mSkin.mPatches[r].mLabel, hv.PitchAt(hv.mThetaMin),
                           hv.PitchAt(hv.mThetaMax));
            }
        }
    }
    if (!mAnalytic[r]) {
        // The taper starts at the neighbouring cone's, if any: its
        // axis points into the cone, where the radius grows.
        const double taper0 = seed_type == 4 ? std::tan(seed[8] * kFcPi / 180.0) : 0.0;
        detail::HelicalFit hg;
        if (seed != nullptr) {
            const detail::PatchVec o{seed[0], seed[1], seed[2]};
            const detail::PatchVec a{seed[3], seed[4], seed[5]};
            hg = detail::helical_fit(flat, tris, &o, &a, mTol, true, taper0);
        } else {
            hg = detail::helical_fit(flat, tris, nullptr, nullptr, mTol, true, 0.0);
        }
        if (hg.mOk) {
            const double g0 = hg.Advance(hg.mThetaMin), g1 = hg.Advance(hg.mThetaMax);
            const bool tapered = std::fabs(hg.mTaper * (g1 - g0)) > mTol;
            const bool varying =
                std::fabs(hg.PitchAt(hg.mThetaMax) - hg.PitchAt(hg.mThetaMin)) > mTol;
            FcHandle<Geom_Surface> hs;
            if (tapered || varying)
                hs = fc_helical_surface(hg, mTol);
            if (!hs.IsNull() && fc_surface_fits(hs, pts, tris, mTol, false, true)) {
                Accept(r, hs, kFitCadHelicalType,
                       static_cast<std::uint8_t>((hg.mStraight ? 0 : kFcRounded) |
                                                 (tapered ? kFcTapered : 0) |
                                                 (varying ? kFcVariablePitch : 0)));
                log::debug(
                    "fit_cad: patch {} is a helical face of pitch {} to {}, "
                    "taper {}{}",
                    mSkin.mPatches[r].mLabel, hg.PitchAt(hg.mThetaMin), hg.PitchAt(hg.mThetaMax),
                    hg.mTaper, hg.mStraight ? "" : ", rounded");
            }
        }
    }
}

// Chamfers and conic blends (roadmap 6.3.2): a patch between two
// analytic faces that no rolling ball and no thread explains,
// its cross-sections straight or conic arcs tangent to both.
void FcRun::TrySectionBlend(std::size_t r, const FcPatchGeometry& rP) {
    const std::vector<std::pair<double, std::int64_t>>& by_length = rP.mByLength;
    const std::vector<gp_Pnt>& pts = rP.mPts;
    const std::vector<std::array<std::size_t, 3>>& tris = rP.mTris;
    const std::vector<detail::PatchVec>& flat = rP.mFlat;
    const double perimeter = rP.mPerimeter;
    const std::size_t q1 = static_cast<std::size_t>(by_length[0].second);
    const std::size_t q2 = static_cast<std::size_t>(by_length[1].second);
    const double along = -(by_length[0].first + by_length[1].first);
    const std::vector<std::int64_t> global = PatchGlobals(r);
    if (mAnalytic[q1] && mAnalytic[q2] && along >= 0.6 * perimeter &&
        global.size() == flat.size()) {
        // The rails are the boundary edges across from each neighbour.
        const auto side = [&](std::size_t A, std::size_t B) {
            const std::int64_t q = RowAcross(r, global[A], global[B], nullptr, nullptr);
            return q == static_cast<std::int64_t>(q1)   ? 1
                   : q == static_cast<std::int64_t>(q2) ? 2
                                                        : 0;
        };
        const detail::SectionBlendFit sb = detail::section_blend_fit(
            flat, tris, fc_closest(mSurfaces[q1]), fc_normal(mSurfaces[q1]),
            fc_closest(mSurfaces[q2]), fc_normal(mSurfaces[q2]), mTol, side);
        if (!sb.mOk)
            log::debug(
                "fit_cad: patch {} is no chamfer or conic blend (rails of {} "
                "and {} points)",
                mSkin.mPatches[r].mLabel, sb.mRail1.size(), sb.mRail2.size());
        if (sb.mOk) {
            FcHandle<Geom_Surface> fs = fc_section_blend_surface(sb);
            if (!fs.IsNull() && fc_surface_fits(fs, pts, tris, mTol, !sb.mChamfer, true)) {
                if (sb.mChamfer)
                    Accept(r, fs, kFitCadChamferType, 0);
                else
                    Accept(r, fs, kFitCadFilletType, kFcConic);
                log::debug("fit_cad: patch {} is a {}", mSkin.mPatches[r].mLabel,
                           sb.mChamfer ? "chamfer" : "conic blend");
            } else {
                log::debug("fit_cad: patch {}: the {} {}", mSkin.mPatches[r].mLabel,
                           sb.mChamfer ? "chamfer" : "conic blend",
                           fs.IsNull() ? "has no surface" : "strays from it");
            }
        }
    }
}

// Fillets and threads (roadmap 6.3.1): a patch no primitive explains that
// runs between two analytic faces is tried as a constant-radius
// rolling-ball fillet, then as one whose radius varies along it, and a
// patch as a straight-flank thread about the axis of a cylinder or cone
// beside it, then as a helical face of any profile about that axis or the
// screw it fits itself, before the freeform fallback.
void FcRun::FitFeatures() {
    for (std::size_t r = 0; (mrOptions.mFillets || mrOptions.mThreads) && r < mNumRows; ++r) {
        if (mFacetsOf[r].empty() || !Unexplained(r))
            continue;
        FcPatchGeometry p;
        p.mByLength = Neighbours(r, p.mPerimeter);
        PatchMesh(r, p.mPts, p.mTris, p.mFlat);
        try {
            if (mrOptions.mFillets && p.mByLength.size() >= 2 && TryFillet(r, p))
                continue;
            if (mrOptions.mThreads)
                TryThread(r, p);
            if (!mAnalytic[r] && mrOptions.mFillets && p.mByLength.size() >= 2)
                TrySectionBlend(r, p);
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: no fillet or thread face for patch {}: {}",
                       mSkin.mPatches[r].mLabel, rErr.GetMessageString());
        }
    }
}

// Blends (roadmap 6.3.1): a patch between two fitted faces, one of them a
// freeform B-spline, tried as a rolling-ball blend of constant or varying
// radius. The neighbours are taken as the freeform stage left them, so
// the result does not depend on the order the patches are tried in.
void FcRun::FitBlends() {
    if (!mrOptions.mFillets)
        return;
    const std::vector<FcHandle<Geom_Surface>> before = mSurfaces;
    const std::vector<std::uint8_t> analytic_before = mAnalytic;
    std::vector<std::int32_t> type_before(mNumRows);
    for (std::size_t r = 0; r < mNumRows; ++r)
        type_before[r] = mSkin.mPatches[r].mType;
    auto fitted = [&](std::size_t Q) {
        return analytic_before[Q] &&
               ((type_before[Q] >= 1 &&
                 type_before[Q] <= static_cast<std::int32_t>(kFitCadBsplineType)) ||
                type_before[Q] == kFitCadExtrusionType || type_before[Q] == kFitCadRevolutionType);
    };
    for (std::size_t r = 0; r < mNumRows; ++r) {
        const bool finite = ParamsFinite(r);
        const std::int32_t type = type_before[r];
        const bool freeform =
            analytic_before[r] && type == static_cast<std::int32_t>(kFitCadBsplineType);
        const bool unexplained = !analytic_before[r] && !(type >= 1 && type <= 5 && finite);
        // A network patch is a face of its own network, not a blend.
        if (mFacetsOf[r].empty() || (!freeform && !unexplained) || mNetworkRow[r])
            continue;
        double perimeter = 0.0;
        const std::vector<std::pair<double, std::int64_t>> by_length = Neighbours(r, perimeter);
        if (by_length.size() < 2)
            continue;
        const std::size_t q1 = static_cast<std::size_t>(by_length[0].second);
        const std::size_t q2 = static_cast<std::size_t>(by_length[1].second);
        const double along = -(by_length[0].first + by_length[1].first);
        const std::int32_t bs = static_cast<std::int32_t>(kFitCadBsplineType);
        if (!fitted(q1) || !fitted(q2) || along < 0.6 * perimeter ||
            (type_before[q1] != bs && type_before[q2] != bs))
            continue;
        // Nor is a gap left inside a network, between two of its patches.
        if (mNetworkRow[q1] && mNetworkRow[q2])
            continue;
        std::vector<gp_Pnt> pts;
        std::vector<std::array<std::size_t, 3>> tris;
        std::vector<detail::PatchVec> flat;
        PatchMesh(r, pts, tris, flat);
        try {
            const detail::ClosestPoint s1 = fc_closest(before[q1]);
            const detail::ClosestPoint s2 = fc_closest(before[q2]);
            const detail::RollingBallFit rb =
                detail::rolling_ball_fit(flat, tris, s1, s2, 0.5 * mTol, mSkin.mScale, mTol);
            if (!rb.mOk) {
                log::debug("fit_cad: patch {} is no rolling-ball blend", mSkin.mPatches[r].mLabel);
                continue;
            }
            FcHandle<Geom_Surface> fs = fc_rolling_ball_surface(rb, s1, s2, mTol, mSkin.mScale);
            if (fs.IsNull() || !fc_surface_fits(fs, pts, tris, mTol, true, true)) {
                log::debug("fit_cad: patch {}: the blend {}", mSkin.mPatches[r].mLabel,
                           fs.IsNull() ? "has no cross-section" : "strays from it");
                continue;
            }
            Accept(r, fs, kFitCadFilletType,
                   static_cast<std::uint8_t>(kFcBlend | (rb.mVariable ? kFcVariable : 0)));
            log::debug("fit_cad: patch {} is a blend of radius {} to {}", mSkin.mPatches[r].mLabel,
                       rb.mRadius.At(0.0), rb.mRadius.At(rb.mLength));
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: no blend face for patch {}: {}", mSkin.mPatches[r].mLabel,
                       rErr.GetMessageString());
        }
    }
}

// Vertex blends (roadmap 6.3.1): a patch no primitive explains (or only
// a freeform face does) whose boundary is one loop around three or more
// fitted faces, meeting each along one run without a crease -- the
// corner where blends meet, set back from each other -- tried as a plate
// surface tangent to every one of them. A neighbour at a crease (a cap,
// a wall the patch merely ends at) rules it out, so a freeform face
// between such faces is left as it was.
void FcRun::FitVertexBlends() {
    if (!mrOptions.mFillets)
        return;
    const double crease = std::cos(20.0 * kFcPi / 180.0);
    for (std::size_t r = 0; r < mNumRows; ++r) {
        const bool finite = ParamsFinite(r);
        const std::int32_t type = mSkin.mPatches[r].mType;
        const bool freeform = mAnalytic[r] && type == static_cast<std::int32_t>(kFitCadBsplineType);
        const bool unexplained = !mAnalytic[r] && !(type >= 1 && type <= 5 && finite);
        // A network patch is a face of its own network, not a blend.
        if (mFacetsOf[r].empty() || (!freeform && !unexplained) ||
            (r < mNetworkRow.size() && mNetworkRow[r]))
            continue;
        std::vector<gp_Pnt> pts;
        std::vector<std::array<std::size_t, 3>> tris;
        std::vector<detail::PatchVec> flat;
        PatchMesh(r, pts, tris, flat);
        const std::vector<std::int64_t> global = PatchGlobals(r);
        if (global.size() != pts.size())
            continue;
        bool creased = false;
        auto across = [&](std::size_t A, std::size_t B) -> std::int64_t {
            std::int64_t mine = -1, theirs = -1;
            const std::int64_t row = RowAcross(r, global[A], global[B], &mine, &theirs);
            if (mine >= 0 && theirs >= 0) {
                const std::size_t a = static_cast<std::size_t>(mine) * 3;
                const std::size_t b = static_cast<std::size_t>(theirs) * 3;
                const double c = mrFacets.mNormals[a] * mrFacets.mNormals[b] +
                                 mrFacets.mNormals[a + 1] * mrFacets.mNormals[b + 1] +
                                 mrFacets.mNormals[a + 2] * mrFacets.mNormals[b + 2];
                creased = creased || c < crease;
            }
            return row;
        };
        const detail::VertexBlendBoundary vb = detail::vertex_blend_boundary(tris, across);
        if (!vb.mOk || creased)
            continue;
        bool fitted_all = true;
        for (std::int64_t q : vb.mNeighbours)
            fitted_all = fitted_all && mAnalytic[static_cast<std::size_t>(q)] &&
                         !mSurfaces[static_cast<std::size_t>(q)].IsNull();
        if (!fitted_all)
            continue;
        try {
            std::vector<std::uint8_t> on_loop(pts.size(), 0);
            for (std::size_t v : vb.mLoop)
                on_loop[v] = 1;
            FcHandle<Geom_Surface> vs =
                fc_vertex_blend_surface(pts, vb.mLoop, vb.mAcross, on_loop, mSurfaces, mTol);
            if (vs.IsNull() || !fc_surface_fits(vs, pts, tris, mTol, true, true)) {
                log::debug("fit_cad: patch {}: the vertex blend {}", mSkin.mPatches[r].mLabel,
                           vs.IsNull() ? "has no plate" : "strays from it");
                continue;
            }
            // Tangent to every neighbour along the loop, within 3 degrees.
            bool tangent = true;
            const double tol_angle = std::cos(3.0 * kFcPi / 180.0);
            for (std::size_t i = 0; i < vb.mLoop.size() && tangent; ++i) {
                const gp_Vec a = fc_normal_at(vs, pts[vb.mLoop[i]]);
                const gp_Vec b = fc_normal_at(mSurfaces[static_cast<std::size_t>(vb.mAcross[i])],
                                              pts[vb.mLoop[i]]);
                if (a.Magnitude() <= 0.0 || b.Magnitude() <= 0.0)
                    continue;
                tangent = std::fabs(a.Dot(b)) >= tol_angle * a.Magnitude() * b.Magnitude();
            }
            if (!tangent) {
                log::debug(
                    "fit_cad: patch {}: the vertex blend is not tangent to its "
                    "neighbours",
                    mSkin.mPatches[r].mLabel);
                continue;
            }
            Accept(r, vs, kFitCadVertexBlendType, 0);
            log::debug("fit_cad: patch {} is a vertex blend among {} faces",
                       mSkin.mPatches[r].mLabel, vb.mNeighbours.size());
        } catch (const Standard_Failure& rErr) {
            log::debug("fit_cad: no vertex blend for patch {}: {}", mSkin.mPatches[r].mLabel,
                       rErr.GetMessageString());
        }
    }
}

}  // namespace meshioplusplus::detail::fco_detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
