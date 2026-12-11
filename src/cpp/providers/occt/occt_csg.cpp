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
// OpenCASCADE B-rep builder for OpenSCAD `.csg` trees. See occt_csg.hpp.
// Anonymous-namespace helpers are prefixed `ocsg_` for amalgamation safety.

#ifdef MESHIOPLUSPLUS_HAS_OCCT

#include "occt_csg.hpp"

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// External includes (OpenCASCADE)
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_GTransform.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeRevol.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRep_Builder.hxx>
#include <GProp_GProps.hxx>
#include <Standard_Failure.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_GTrsf.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>

// Project includes
#include "meshioplusplus/exceptions.hpp"

// Project includes (private, not installed)
#include "detail/csg_parser.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr double kOcsgPi = 3.1415926535897932384626433832795;
constexpr double kOcsgTwoPi = 6.283185307179586476925286766559;
constexpr double kOcsgDegToRad = kOcsgPi / 180.0;
constexpr double kOcsgSewTol = 1e-6;

using OcsgMat4 = std::array<double, 16>;
using OcsgVec3 = std::array<double, 3>;
using OcsgVec2 = std::array<double, 2>;

const CsgValue* ocsg_param(const CsgNode& rNode, const char* pKey) {
    const auto it = rNode.mParams.find(pKey);
    return it == rNode.mParams.end() ? nullptr : &it->second;
}

std::optional<double> ocsg_num(const CsgNode& rNode, const char* pKey) {
    const CsgValue* p = ocsg_param(rNode, pKey);
    if (p == nullptr)
        return std::nullopt;
    const auto v = p->AsNumber();
    if (v.has_value() && std::isfinite(*v))
        return v;
    return std::nullopt;
}

bool ocsg_bool(const CsgNode& rNode, const char* pKey, bool Default = false) {
    const CsgValue* p = ocsg_param(rNode, pKey);
    return p != nullptr ? p->AsBool(Default) : Default;
}

std::optional<OcsgVec3> ocsg_vec3(const CsgValue* pVal) {
    if (pVal == nullptr)
        return std::nullopt;
    const auto* p_vec = pVal->AsVector();
    if (p_vec == nullptr || p_vec->size() != 3)
        return std::nullopt;
    for (double x : *p_vec) {
        if (!std::isfinite(x))
            return std::nullopt;
    }
    return OcsgVec3{(*p_vec)[0], (*p_vec)[1], (*p_vec)[2]};
}

TopoDS_Shape ocsg_orient_positive(const TopoDS_Shape& rSolid) {
    GProp_GProps props;
    BRepGProp::VolumeProperties(rSolid, props);
    const double v = props.Mass();
    if (!std::isfinite(v) || std::abs(v) < 1e-9)
        return TopoDS_Shape();
    return v < 0.0 ? rSolid.Reversed() : rSolid;
}

TopoDS_Compound ocsg_compound(const std::vector<TopoDS_Shape>& rShapes) {
    TopoDS_Compound comp;
    BRep_Builder builder;
    builder.MakeCompound(comp);
    for (const TopoDS_Shape& r_s : rShapes) {
        if (!r_s.IsNull())
            builder.Add(comp, r_s);
    }
    return comp;
}

TopoDS_Face ocsg_make_flat_face(const std::vector<gp_Pnt>& rPts) {
    if (rPts.size() < 3)
        return TopoDS_Face();
    BRepBuilderAPI_MakeWire wire_mk;
    for (std::size_t i = 0; i < rPts.size(); ++i) {
        const gp_Pnt& r_a = rPts[i];
        const gp_Pnt& r_b = rPts[(i + 1) % rPts.size()];
        if (r_a.Distance(r_b) <= 1e-12)
            continue;
        BRepBuilderAPI_MakeEdge e(r_a, r_b);
        if (!e.IsDone())
            return TopoDS_Face();
        wire_mk.Add(e.Edge());
    }
    if (!wire_mk.IsDone())
        return TopoDS_Face();
    BRepBuilderAPI_MakeFace face_mk(wire_mk.Wire(), Standard_True);
    if (!face_mk.IsDone())
        return TopoDS_Face();
    return face_mk.Face();
}

OcsgMat4 ocsg_translate_mat(const OcsgVec3& rV) {
    return {1.0, 0.0, 0.0, rV[0], 0.0, 1.0, 0.0, rV[1], 0.0, 0.0, 1.0, rV[2], 0.0, 0.0, 0.0, 1.0};
}

OcsgMat4 ocsg_scale_mat(const OcsgVec3& rV) {
    return {rV[0], 0.0, 0.0, 0.0, 0.0, rV[1], 0.0, 0.0, 0.0, 0.0, rV[2], 0.0, 0.0, 0.0, 0.0, 1.0};
}

OcsgMat4 ocsg_mirror_mat(const OcsgVec3& rN) {
    const double len = std::sqrt(rN[0] * rN[0] + rN[1] * rN[1] + rN[2] * rN[2]);
    const double nx = rN[0] / len;
    const double ny = rN[1] / len;
    const double nz = rN[2] / len;
    return {1.0 - 2.0 * nx * nx,
            -2.0 * nx * ny,
            -2.0 * nx * nz,
            0.0,
            -2.0 * ny * nx,
            1.0 - 2.0 * ny * ny,
            -2.0 * ny * nz,
            0.0,
            -2.0 * nz * nx,
            -2.0 * nz * ny,
            1.0 - 2.0 * nz * nz,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0};
}

OcsgMat4 ocsg_mat_mul(const OcsgMat4& rA, const OcsgMat4& rB) {
    OcsgMat4 out{};
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            double s = 0.0;
            for (int k = 0; k < 4; ++k)
                s += rA[static_cast<std::size_t>(r * 4 + k)] *
                     rB[static_cast<std::size_t>(k * 4 + c)];
            out[static_cast<std::size_t>(r * 4 + c)] = s;
        }
    }
    return out;
}

std::optional<OcsgMat4> ocsg_rotate_mat(const CsgNode& rNode) {
    const CsgValue* p_a = ocsg_param(rNode, "a");
    if (p_a == nullptr)
        p_a = ocsg_param(rNode, "#0");
    if (p_a == nullptr)
        return std::nullopt;

    if (const auto a_deg = p_a->AsNumber()) {
        if (!std::isfinite(*a_deg))
            return std::nullopt;
        OcsgVec3 axis{0.0, 0.0, 1.0};
        const CsgValue* p_v = ocsg_param(rNode, "v");
        if (p_v == nullptr)
            p_v = ocsg_param(rNode, "#1");
        if (p_v != nullptr) {
            if (const auto v = ocsg_vec3(p_v))
                axis = *v;
            else
                return std::nullopt;
        }
        const double len = std::sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
        if (!(len > 0.0))
            return std::nullopt;
        const double ux = axis[0] / len;
        const double uy = axis[1] / len;
        const double uz = axis[2] / len;
        const double rad = *a_deg * kOcsgDegToRad;
        const double c = std::cos(rad);
        const double s = std::sin(rad);
        const double t = 1.0 - c;
        return OcsgMat4{t * ux * ux + c,
                        t * ux * uy - s * uz,
                        t * ux * uz + s * uy,
                        0.0,
                        t * uy * ux + s * uz,
                        t * uy * uy + c,
                        t * uy * uz - s * ux,
                        0.0,
                        t * uz * ux - s * uy,
                        t * uz * uy + s * ux,
                        t * uz * uz + c,
                        0.0,
                        0.0,
                        0.0,
                        0.0,
                        1.0};
    }
    if (const auto eul = ocsg_vec3(p_a)) {
        const double rx = (*eul)[0] * kOcsgDegToRad;
        const double ry = (*eul)[1] * kOcsgDegToRad;
        const double rz = (*eul)[2] * kOcsgDegToRad;
        const double cx = std::cos(rx), sx = std::sin(rx);
        const double cy = std::cos(ry), sy = std::sin(ry);
        const double cz = std::cos(rz), sz = std::sin(rz);
        const OcsgMat4 mx{1, 0, 0, 0, 0, cx, -sx, 0, 0, sx, cx, 0, 0, 0, 0, 1};
        const OcsgMat4 my{cy, 0, sy, 0, 0, 1, 0, 0, -sy, 0, cy, 0, 0, 0, 0, 1};
        const OcsgMat4 mz{cz, -sz, 0, 0, sz, cz, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
        return ocsg_mat_mul(mz, ocsg_mat_mul(my, mx));
    }
    return std::nullopt;
}

bool ocsg_is_proper_rigid(const OcsgMat4& rM) {
    // Check R^T * R == I and det(R) == +1 within 1e-6.
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (int k = 0; k < 3; ++k)
                dot += rM[static_cast<std::size_t>(k * 4 + i)] *
                       rM[static_cast<std::size_t>(k * 4 + j)];
            const double target = (i == j) ? 1.0 : 0.0;
            if (std::abs(dot - target) > 1e-6)
                return false;
        }
    }
    const double det = rM[0] * (rM[5] * rM[10] - rM[6] * rM[9]) -
                       rM[1] * (rM[4] * rM[10] - rM[6] * rM[8]) +
                       rM[2] * (rM[4] * rM[9] - rM[5] * rM[8]);
    return std::abs(det - 1.0) <= 1e-6;
}

std::optional<std::vector<TopoDS_Shape>> ocsg_apply_matrix(const std::vector<TopoDS_Shape>& rShapes,
                                                           const OcsgMat4& rM,
                                                           std::vector<std::string>& rWarnings) {
    constexpr std::array<double, 4> kAffine{0.0, 0.0, 0.0, 1.0};
    for (std::size_t i = 0; i < 4; ++i) {
        if (std::abs(rM[12 + i] - kAffine[i]) > 1e-9) {
            rWarnings.push_back(
                "transform with projective last row -- dropping children (affine only)");
            return std::nullopt;
        }
    }
    const bool rigid = ocsg_is_proper_rigid(rM);
    std::vector<TopoDS_Shape> out;
    out.reserve(rShapes.size());
    for (const TopoDS_Shape& r_s : rShapes) {
        try {
            if (rigid) {
                gp_Trsf trsf;
                trsf.SetValues(rM[0], rM[1], rM[2], rM[3], rM[4], rM[5], rM[6], rM[7], rM[8], rM[9],
                               rM[10], rM[11]);
                BRepBuilderAPI_Transform op(r_s, trsf, Standard_True);
                if (!op.IsDone()) {
                    rWarnings.push_back("rigid transform did not complete -- dropping child");
                    return std::nullopt;
                }
                out.push_back(op.Shape());
            } else {
                gp_GTrsf g;
                for (int r = 1; r <= 3; ++r) {
                    for (int c = 1; c <= 4; ++c)
                        g.SetValue(r, c, rM[static_cast<std::size_t>((r - 1) * 4 + (c - 1))]);
                }
                BRepBuilderAPI_GTransform op(r_s, g, Standard_True);
                if (!op.IsDone()) {
                    rWarnings.push_back("general transform did not complete -- dropping child");
                    return std::nullopt;
                }
                out.push_back(op.Shape());
            }
        } catch (const Standard_Failure& rErr) {
            rWarnings.push_back(std::string("transform build threw (") + rErr.GetMessageString() +
                                ") -- dropping child");
            return std::nullopt;
        }
    }
    return out;
}

TopoDS_Shape ocsg_build_box(const CsgNode& rNode, std::vector<std::string>& rWarnings) {
    const CsgValue* p_s = ocsg_param(rNode, "size");
    if (p_s == nullptr)
        p_s = ocsg_param(rNode, "#0");
    std::optional<OcsgVec3> size;
    if (p_s != nullptr) {
        if (const auto scalar = p_s->AsNumber(); scalar.has_value() && std::isfinite(*scalar))
            size = OcsgVec3{*scalar, *scalar, *scalar};
        else
            size = ocsg_vec3(p_s);
    }
    if (!size.has_value() || !((*size)[0] > 0.0 && (*size)[1] > 0.0 && (*size)[2] > 0.0)) {
        rWarnings.push_back("cube with non-positive/unparseable size -- skipping");
        return TopoDS_Shape();
    }
    const bool center = ocsg_bool(rNode, "center", false);
    const OcsgVec3 lo = center ? OcsgVec3{-(*size)[0] * 0.5, -(*size)[1] * 0.5, -(*size)[2] * 0.5}
                               : OcsgVec3{0.0, 0.0, 0.0};
    const OcsgVec3 hi =
        center ? OcsgVec3{(*size)[0] * 0.5, (*size)[1] * 0.5, (*size)[2] * 0.5} : *size;
    return BRepPrimAPI_MakeBox(gp_Pnt(lo[0], lo[1], lo[2]), gp_Pnt(hi[0], hi[1], hi[2])).Shape();
}

TopoDS_Shape ocsg_build_sphere(const CsgNode& rNode, std::int32_t UseMaxFn,
                               std::vector<std::string>& rWarnings) {
    std::optional<double> r = ocsg_num(rNode, "r");
    if (!r.has_value()) {
        if (const auto d = ocsg_num(rNode, "d"))
            r = *d * 0.5;
    }
    if (!r.has_value() || !(*r > 0.0)) {
        rWarnings.push_back("sphere with unparseable radius -- skipping");
        return TopoDS_Shape();
    }
    const std::int32_t n = csg_resolve_segments(*r, ocsg_num(rNode, "$fn"), ocsg_num(rNode, "$fa"),
                                                ocsg_num(rNode, "$fs"));
    if (n <= UseMaxFn) {
        rWarnings.push_back("sphere(r=" + std::to_string(*r) + ", segments=" + std::to_string(n) +
                            ") is faceted in OpenSCAD -- importing analytic");
    }
    return BRepPrimAPI_MakeSphere(gp_Pnt(0.0, 0.0, 0.0), *r).Shape();
}

TopoDS_Shape ocsg_build_ngon_prism(const OcsgVec3& rBase, double Radius, std::int32_t Sides,
                                   double Height) {
    std::vector<gp_Pnt> pts;
    pts.reserve(static_cast<std::size_t>(Sides));
    for (std::int32_t i = 0; i < Sides; ++i) {
        const double a = (kOcsgTwoPi * static_cast<double>(i)) / static_cast<double>(Sides);
        pts.emplace_back(rBase[0] + Radius * std::cos(a), rBase[1] + Radius * std::sin(a),
                         rBase[2]);
    }
    const TopoDS_Face face = ocsg_make_flat_face(pts);
    if (face.IsNull())
        return TopoDS_Shape();
    return BRepPrimAPI_MakePrism(face, gp_Vec(0.0, 0.0, Height), Standard_False, Standard_True)
        .Shape();
}

TopoDS_Shape ocsg_build_cylinder(const CsgNode& rNode, std::int32_t UseMaxFn,
                                 std::vector<std::string>& rWarnings) {
    std::optional<double> h = ocsg_num(rNode, "h");
    if (!h.has_value())
        h = ocsg_num(rNode, "height");
    if (!h.has_value() || !(*h > 0.0)) {
        rWarnings.push_back("cylinder with unparseable height -- skipping");
        return TopoDS_Shape();
    }
    std::optional<double> r1 = ocsg_num(rNode, "r1");
    if (!r1.has_value()) {
        if (const auto d1 = ocsg_num(rNode, "d1"))
            r1 = *d1 * 0.5;
    }
    std::optional<double> r2 = ocsg_num(rNode, "r2");
    if (!r2.has_value()) {
        if (const auto d2 = ocsg_num(rNode, "d2"))
            r2 = *d2 * 0.5;
    }
    std::optional<double> r = ocsg_num(rNode, "r");
    if (!r.has_value()) {
        if (const auto d = ocsg_num(rNode, "d"))
            r = *d * 0.5;
    }
    if (r.has_value()) {
        r1 = r;
        r2 = r;
    }
    if (!r1.has_value() || !r2.has_value() || *r1 < 0.0 || *r2 < 0.0 || !(*r1 > 0.0 || *r2 > 0.0)) {
        rWarnings.push_back("cylinder with unparseable radii -- skipping");
        return TopoDS_Shape();
    }
    const bool center = ocsg_bool(rNode, "center", false);
    const OcsgVec3 base{0.0, 0.0, center ? -(*h) * 0.5 : 0.0};
    const gp_Ax2 ax2(gp_Pnt(base[0], base[1], base[2]), gp_Dir(0.0, 0.0, 1.0));
    const double r_max = std::max(*r1, *r2);
    const std::int32_t n = csg_resolve_segments(r_max, ocsg_num(rNode, "$fn"),
                                                ocsg_num(rNode, "$fa"), ocsg_num(rNode, "$fs"));
    if (*r1 == *r2 && n <= UseMaxFn)
        return ocsg_build_ngon_prism(base, *r1, n, *h);
    if (*r1 == *r2)
        return BRepPrimAPI_MakeCylinder(ax2, *r1, *h).Shape();
    if (n <= UseMaxFn) {
        rWarnings.push_back("tapered cylinder with " + std::to_string(n) +
                            " segments is faceted in OpenSCAD -- importing analytic frustum");
    }
    return BRepPrimAPI_MakeCone(ax2, *r1, *r2, *h).Shape();
}

std::optional<std::vector<OcsgVec2>> ocsg_profile_2d(const CsgNode& rNode,
                                                     std::vector<std::string>& rWarnings) {
    if (rNode.mName == "polygon") {
        if (ocsg_param(rNode, "paths") != nullptr) {
            rWarnings.push_back("polygon() with paths= (holes) is not supported -- skipping");
            return std::nullopt;
        }
        const CsgValue* p_pts = ocsg_param(rNode, "points");
        const auto* p_raw = p_pts != nullptr ? p_pts->AsVector() : nullptr;
        if (p_raw == nullptr || p_raw->size() < 6 || (p_raw->size() % 2) != 0) {
            rWarnings.push_back("polygon() with <3 points -- skipping");
            return std::nullopt;
        }
        std::vector<OcsgVec2> out;
        out.reserve(p_raw->size() / 2);
        for (std::size_t i = 0; i + 1 < p_raw->size(); i += 2) {
            if (!std::isfinite((*p_raw)[i]) || !std::isfinite((*p_raw)[i + 1])) {
                rWarnings.push_back("polygon() with non-finite points -- skipping");
                return std::nullopt;
            }
            out.push_back({(*p_raw)[i], (*p_raw)[i + 1]});
        }
        return out;
    }
    if (rNode.mName == "square") {
        const CsgValue* p_s = ocsg_param(rNode, "size");
        if (p_s == nullptr)
            p_s = ocsg_param(rNode, "#0");
        double w = 0.0, h = 0.0;
        if (p_s != nullptr) {
            if (const auto scalar = p_s->AsNumber(); scalar.has_value() && std::isfinite(*scalar)) {
                w = *scalar;
                h = *scalar;
            } else if (const auto* p_vec = p_s->AsVector();
                       p_vec != nullptr && p_vec->size() == 2) {
                w = (*p_vec)[0];
                h = (*p_vec)[1];
            }
        }
        if (!(w > 0.0 && h > 0.0 && std::isfinite(w) && std::isfinite(h))) {
            rWarnings.push_back("square() with non-positive/unparseable size -- skipping");
            return std::nullopt;
        }
        const bool center = ocsg_bool(rNode, "center", false);
        const double x0 = center ? -w * 0.5 : 0.0;
        const double y0 = center ? -h * 0.5 : 0.0;
        return std::vector<OcsgVec2>{{x0, y0}, {x0 + w, y0}, {x0 + w, y0 + h}, {x0, y0 + h}};
    }
    if (rNode.mName == "circle") {
        std::optional<double> r = ocsg_num(rNode, "r");
        if (!r.has_value()) {
            if (const auto d = ocsg_num(rNode, "d"))
                r = *d * 0.5;
        }
        if (!r.has_value() || !(*r > 0.0)) {
            rWarnings.push_back("circle() with non-positive/unparseable radius -- skipping");
            return std::nullopt;
        }
        const std::int32_t n = csg_resolve_segments(*r, ocsg_num(rNode, "$fn"),
                                                    ocsg_num(rNode, "$fa"), ocsg_num(rNode, "$fs"));
        std::vector<OcsgVec2> out;
        out.reserve(static_cast<std::size_t>(n));
        for (std::int32_t i = 0; i < n; ++i) {
            const double a = (kOcsgTwoPi * static_cast<double>(i)) / static_cast<double>(n);
            out.push_back({(*r) * std::cos(a), (*r) * std::sin(a)});
        }
        return out;
    }
    return std::nullopt;
}

const CsgNode* ocsg_extrude_child(const CsgNode& rNode, const char* pOp,
                                  std::vector<std::string>& rWarnings) {
    if (rNode.mChildren.size() != 1) {
        rWarnings.push_back(std::string(pOp) + "() with " + std::to_string(rNode.mChildren.size()) +
                            " children (expected 1 2D profile) -- skipping");
        return nullptr;
    }
    const CsgNode* p_child = &rNode.mChildren[0];
    while ((p_child->mName == "group" || p_child->mName == "color") &&
           p_child->mChildren.size() == 1) {
        p_child = &p_child->mChildren[0];
    }
    if (p_child->mName != "polygon" && p_child->mName != "square" && p_child->mName != "circle") {
        rWarnings.push_back(std::string(pOp) + "() of " + p_child->mName +
                            "() (only polygon/square/circle supported) -- skipping");
        return nullptr;
    }
    return p_child;
}

bool ocsg_is_identity_scale(const CsgValue* pVal) {
    if (pVal == nullptr || pVal->IsNull())
        return true;
    if (const auto s = pVal->AsNumber())
        return *s == 1.0;
    if (const auto* p_vec = pVal->AsVector()) {
        return !p_vec->empty() &&
               std::all_of(p_vec->begin(), p_vec->end(), [](double X) { return X == 1.0; });
    }
    return false;
}

TopoDS_Shape ocsg_build_linear_extrude(const CsgNode& rNode, std::vector<std::string>& rWarnings) {
    const CsgNode* p_child = ocsg_extrude_child(rNode, "linear_extrude", rWarnings);
    if (p_child == nullptr)
        return TopoDS_Shape();
    std::optional<double> h = ocsg_num(rNode, "height");
    if (!h.has_value())
        h = ocsg_num(rNode, "h");
    if (!h.has_value() || !(*h > 0.0)) {
        rWarnings.push_back("linear_extrude() with non-positive/unparseable height -- skipping");
        return TopoDS_Shape();
    }
    if (const auto tw = ocsg_num(rNode, "twist"); tw.has_value() && *tw != 0.0) {
        rWarnings.push_back("linear_extrude() with twist is not supported -- skipping");
        return TopoDS_Shape();
    }
    if (!ocsg_is_identity_scale(ocsg_param(rNode, "scale"))) {
        rWarnings.push_back(
            "linear_extrude() with non-identity scale is not supported -- skipping");
        return TopoDS_Shape();
    }
    const auto pts2d = ocsg_profile_2d(*p_child, rWarnings);
    if (!pts2d.has_value())
        return TopoDS_Shape();
    std::vector<gp_Pnt> pts3d;
    pts3d.reserve(pts2d->size());
    for (const OcsgVec2& r_p : *pts2d)
        pts3d.emplace_back(r_p[0], r_p[1], 0.0);
    const TopoDS_Face face = ocsg_make_flat_face(pts3d);
    if (face.IsNull()) {
        rWarnings.push_back("linear_extrude() profile failed to face -- skipping");
        return TopoDS_Shape();
    }
    TopoDS_Shape solid =
        BRepPrimAPI_MakePrism(face, gp_Vec(0.0, 0.0, *h), Standard_False, Standard_True).Shape();
    if (ocsg_bool(rNode, "center", false)) {
        const auto moved =
            ocsg_apply_matrix({solid}, ocsg_translate_mat({0.0, 0.0, -(*h) * 0.5}), rWarnings);
        if (!moved.has_value() || moved->empty())
            return TopoDS_Shape();
        solid = (*moved)[0];
    }
    solid = ocsg_orient_positive(solid);
    if (solid.IsNull())
        rWarnings.push_back("linear_extrude() collapsed to zero volume -- skipping");
    return solid;
}

TopoDS_Shape ocsg_build_rotate_extrude(const CsgNode& rNode, std::vector<std::string>& rWarnings) {
    const CsgNode* p_child = ocsg_extrude_child(rNode, "rotate_extrude", rWarnings);
    if (p_child == nullptr)
        return TopoDS_Shape();
    const double angle_deg = ocsg_num(rNode, "angle").value_or(360.0);
    if (!std::isfinite(angle_deg) || angle_deg == 0.0) {
        rWarnings.push_back("rotate_extrude() with non-finite/zero angle -- skipping");
        return TopoDS_Shape();
    }
    const auto pts2d = ocsg_profile_2d(*p_child, rWarnings);
    if (!pts2d.has_value())
        return TopoDS_Shape();
    // OpenSCAD maps profile (x, y) to (radius, height) = (x, 0, y) revolved about +Z.
    std::vector<gp_Pnt> pts3d;
    pts3d.reserve(pts2d->size());
    for (const OcsgVec2& r_p : *pts2d)
        pts3d.emplace_back(r_p[0], 0.0, r_p[1]);
    const TopoDS_Face face = ocsg_make_flat_face(pts3d);
    if (face.IsNull()) {
        rWarnings.push_back("rotate_extrude() profile failed to face -- skipping");
        return TopoDS_Shape();
    }
    const gp_Ax1 ax(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0));
    TopoDS_Shape solid =
        BRepPrimAPI_MakeRevol(face, ax, angle_deg * kOcsgDegToRad, Standard_False).Shape();
    solid = ocsg_orient_positive(solid);
    if (solid.IsNull())
        rWarnings.push_back("rotate_extrude() collapsed to zero volume -- skipping");
    return solid;
}

TopoDS_Shape ocsg_build_polyhedron(const CsgNode& rNode, std::vector<std::string>& rWarnings) {
    const CsgValue* p_pts = ocsg_param(rNode, "points");
    const auto* p_flat = p_pts != nullptr ? p_pts->AsVector() : nullptr;
    if (p_flat == nullptr || p_flat->size() < 12 || (p_flat->size() % 3) != 0) {
        rWarnings.push_back("polyhedron with <4 points -- skipping");
        return TopoDS_Shape();
    }
    std::vector<gp_Pnt> pts;
    pts.reserve(p_flat->size() / 3);
    for (std::size_t i = 0; i + 2 < p_flat->size(); i += 3) {
        const double x = (*p_flat)[i];
        const double y = (*p_flat)[i + 1];
        const double z = (*p_flat)[i + 2];
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) {
            rWarnings.push_back("polyhedron with non-finite points -- skipping");
            return TopoDS_Shape();
        }
        pts.emplace_back(x, y, z);
    }
    if (rNode.mFaces.size() < 4) {
        rWarnings.push_back("polyhedron with <4 faces -- skipping");
        return TopoDS_Shape();
    }
    BRepBuilderAPI_Sewing sew(kOcsgSewTol, Standard_True, Standard_True, Standard_True,
                              Standard_False);
    const std::int64_t n_pts = static_cast<std::int64_t>(pts.size());
    for (const auto& r_f : rNode.mFaces) {
        if (r_f.size() < 3) {
            rWarnings.push_back("polyhedron with degenerate face -- skipping");
            return TopoDS_Shape();
        }
        for (std::int64_t idx : r_f) {
            if (idx < 0 || idx >= n_pts) {
                rWarnings.push_back("polyhedron with out-of-range face index -- skipping");
                return TopoDS_Shape();
            }
        }
        for (std::size_t i = 1; i + 1 < r_f.size(); ++i) {
            const TopoDS_Face f = ocsg_make_flat_face({pts[static_cast<std::size_t>(r_f[0])],
                                                       pts[static_cast<std::size_t>(r_f[i])],
                                                       pts[static_cast<std::size_t>(r_f[i + 1])]});
            if (f.IsNull()) {
                rWarnings.push_back("polyhedron face failed to build -- skipping");
                return TopoDS_Shape();
            }
            sew.Add(f);
        }
    }
    sew.Perform();
    if (sew.NbFreeEdges() > 0) {
        rWarnings.push_back("polyhedron did not close (" + std::to_string(sew.NbFreeEdges()) +
                            " free edges) -- skipping");
        return TopoDS_Shape();
    }
    TopExp_Explorer exp(sew.SewedShape(), TopAbs_SHELL);
    if (!exp.More()) {
        rWarnings.push_back("polyhedron produced no shell -- skipping");
        return TopoDS_Shape();
    }
    TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(exp.Current())).Solid();
    TopoDS_Shape oriented = ocsg_orient_positive(solid);
    if (oriented.IsNull())
        rWarnings.push_back("polyhedron collapsed to zero volume -- skipping");
    return oriented;
}

TopoDS_Shape ocsg_boolean(int Kind, const TopoDS_Shape& rA, const TopoDS_Shape& rB) {
    if (Kind == 0) {
        BRepAlgoAPI_Fuse op(rA, rB);
        return op.IsDone() ? op.Shape() : TopoDS_Shape();
    }
    if (Kind == 1) {
        BRepAlgoAPI_Cut op(rA, rB);
        return op.IsDone() ? op.Shape() : TopoDS_Shape();
    }
    BRepAlgoAPI_Common op(rA, rB);
    return op.IsDone() ? op.Shape() : TopoDS_Shape();
}

std::vector<TopoDS_Shape> ocsg_eval(const CsgNode& rNode, std::int32_t UseMaxFn,
                                    std::vector<std::string>& rWarnings) {
    if (rNode.mModifier == '*') {
        rWarnings.push_back("disabled (*" + rNode.mName + ") subtree -- skipping");
        return {};
    }
    if (rNode.mModifier == '!') {
        rWarnings.push_back("show-only (!" + rNode.mName +
                            ") treated as transparent -- siblings are not hidden");
    }

    const std::string& r_name = rNode.mName;
    if (r_name == "group" || r_name == "color" || r_name == "render") {
        std::vector<TopoDS_Shape> out;
        for (const CsgNode& r_c : rNode.mChildren) {
            auto sub = ocsg_eval(r_c, UseMaxFn, rWarnings);
            out.insert(out.end(), sub.begin(), sub.end());
        }
        return out;
    }
    if (r_name == "union" || r_name == "intersection") {
        const int kind = (r_name == "union") ? 0 : 2;
        std::vector<TopoDS_Shape> all;
        for (const CsgNode& r_c : rNode.mChildren) {
            auto sub = ocsg_eval(r_c, UseMaxFn, rWarnings);
            all.insert(all.end(), sub.begin(), sub.end());
        }
        if (all.empty()) {
            rWarnings.push_back(r_name + "() -- every child was skipped, nothing to combine");
            return {};
        }
        if (all.size() == 1)
            return all;
        TopoDS_Shape acc = all[0];
        for (std::size_t i = 1; i < all.size(); ++i) {
            TopoDS_Shape next = ocsg_boolean(kind, acc, all[i]);
            if (next.IsNull()) {
                rWarnings.push_back(r_name +
                                    "() boolean did not complete -- keeping operands uncombined");
                return all;
            }
            acc = next;
        }
        return {acc};
    }
    if (r_name == "difference") {
        if (rNode.mChildren.empty()) {
            rWarnings.push_back("difference() with no children -- skipping");
            return {};
        }
        auto first = ocsg_eval(rNode.mChildren[0], UseMaxFn, rWarnings);
        std::vector<TopoDS_Shape> rest;
        for (std::size_t i = 1; i < rNode.mChildren.size(); ++i) {
            auto sub = ocsg_eval(rNode.mChildren[i], UseMaxFn, rWarnings);
            rest.insert(rest.end(), sub.begin(), sub.end());
        }
        if (first.empty()) {
            rWarnings.push_back("difference() base child was skipped -- skipping");
            return {};
        }
        if (rest.empty())
            return first;
        TopoDS_Shape acc = first.size() == 1 ? first[0] : TopoDS_Shape(ocsg_compound(first));
        for (const TopoDS_Shape& r_tool : rest) {
            TopoDS_Shape next = ocsg_boolean(1, acc, r_tool);
            if (next.IsNull()) {
                rWarnings.push_back("difference() boolean did not complete -- keeping base");
                return {acc};
            }
            acc = next;
        }
        return {acc};
    }
    if (r_name == "multmatrix" || r_name == "translate" || r_name == "scale" ||
        r_name == "mirror" || r_name == "rotate") {
        std::vector<TopoDS_Shape> kids;
        for (const CsgNode& r_c : rNode.mChildren) {
            auto sub = ocsg_eval(r_c, UseMaxFn, rWarnings);
            kids.insert(kids.end(), sub.begin(), sub.end());
        }
        if (kids.empty())
            return {};
        std::optional<OcsgMat4> mat;
        if (r_name == "multmatrix") {
            const CsgValue* p_m = ocsg_param(rNode, "m");
            if (p_m == nullptr)
                p_m = ocsg_param(rNode, "#0");
            const auto* p_vec = p_m != nullptr ? p_m->AsVector() : nullptr;
            if (p_vec != nullptr && p_vec->size() == 16 &&
                std::all_of(p_vec->begin(), p_vec->end(),
                            [](double X) { return std::isfinite(X); })) {
                OcsgMat4 m{};
                std::copy(p_vec->begin(), p_vec->end(), m.begin());
                mat = m;
            }
        } else if (r_name == "translate") {
            const CsgValue* p_v = ocsg_param(rNode, "v");
            if (p_v == nullptr)
                p_v = ocsg_param(rNode, "#0");
            if (const auto v = ocsg_vec3(p_v))
                mat = ocsg_translate_mat(*v);
        } else if (r_name == "scale") {
            const CsgValue* p_v = ocsg_param(rNode, "v");
            if (p_v == nullptr)
                p_v = ocsg_param(rNode, "#0");
            if (p_v != nullptr) {
                if (const auto s = p_v->AsNumber(); s.has_value() && std::isfinite(*s))
                    mat = ocsg_scale_mat({*s, *s, *s});
                else if (const auto v = ocsg_vec3(p_v))
                    mat = ocsg_scale_mat(*v);
            }
        } else if (r_name == "mirror") {
            const CsgValue* p_v = ocsg_param(rNode, "v");
            if (p_v == nullptr)
                p_v = ocsg_param(rNode, "#0");
            if (p_v == nullptr)
                p_v = ocsg_param(rNode, "vec");
            if (const auto v = ocsg_vec3(p_v)) {
                if ((*v)[0] * (*v)[0] + (*v)[1] * (*v)[1] + (*v)[2] * (*v)[2] > 0.0)
                    mat = ocsg_mirror_mat(*v);
            }
        } else if (r_name == "rotate") {
            mat = ocsg_rotate_mat(rNode);
        }
        if (!mat.has_value()) {
            rWarnings.push_back(r_name + " with unparseable parameters -- dropping children");
            return {};
        }
        auto moved = ocsg_apply_matrix(kids, *mat, rWarnings);
        return moved.has_value() ? std::move(*moved) : std::vector<TopoDS_Shape>{};
    }

    TopoDS_Shape leaf;
    if (r_name == "cube")
        leaf = ocsg_build_box(rNode, rWarnings);
    else if (r_name == "sphere")
        leaf = ocsg_build_sphere(rNode, UseMaxFn, rWarnings);
    else if (r_name == "cylinder")
        leaf = ocsg_build_cylinder(rNode, UseMaxFn, rWarnings);
    else if (r_name == "polyhedron")
        leaf = ocsg_build_polyhedron(rNode, rWarnings);
    else if (r_name == "linear_extrude")
        leaf = ocsg_build_linear_extrude(rNode, rWarnings);
    else if (r_name == "rotate_extrude")
        leaf = ocsg_build_rotate_extrude(rNode, rWarnings);
    else {
        rWarnings.push_back(r_name + "() is not supported for B-rep import -- skipping");
        return {};
    }
    if (leaf.IsNull())
        return {};
    return {leaf};
}

}  // namespace

TopoDS_Shape occt_build_csg_shape(std::string_view rCsgText, std::int32_t UseMaxFn,
                                  std::vector<std::string>& rWarnings) {
    CsgParseResult parsed = parse_csg(rCsgText);
    rWarnings.insert(rWarnings.end(), parsed.mWarnings.begin(), parsed.mWarnings.end());
    std::vector<TopoDS_Shape> shapes;
    for (const CsgNode& r_root : parsed.mRoots) {
        auto built = ocsg_eval(r_root, UseMaxFn, rWarnings);
        shapes.insert(shapes.end(), built.begin(), built.end());
    }
    if (shapes.empty())
        throw ReadError("meshio++: openscad: no solid geometry could be built from .csg");
    if (shapes.size() == 1)
        return shapes[0];
    return ocsg_compound(shapes);
}

}  // namespace meshioplusplus::detail

#endif  // MESHIOPLUSPLUS_HAS_OCCT
