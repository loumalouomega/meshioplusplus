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

// The OpenCASCADE CAD kernel as a provider: STEP and IGES reading and the
// OpenCASCADE backend of fit_cad. Compiled into the core in a monolithic
// build, and into the meshioplusplus-occt add-on in a split one. See
// providers.hpp.

#ifdef MESHIOPLUSPLUS_HAS_OCCT

// System includes
#include <cmath>
#include <stdexcept>
#include <string>

// External includes (OpenCASCADE)
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <TopoDS_Shape.hxx>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (private, not installed)
#include "detail/fit_cad_native.hpp"
#include "detail/library_lock.hpp"
#include "occt_brep.hpp"
#include "occt_csg.hpp"
#include "occt_provider.hpp"

namespace meshioplusplus {

namespace {

void occt_check_read_options(const char* pFmt, const CadReadOptions& rOptions) {
    if (!std::isfinite(rOptions.mDeflection) || !(rOptions.mAngularDeflection > 0.0) ||
        !std::isfinite(rOptions.mAngularDeflection))
        throw std::invalid_argument(std::string("meshio++: ") + pFmt +
                                    ": the deflection must be finite and the angular "
                                    "deflection positive");
    if (!std::isfinite(rOptions.mSewTolerance) || rOptions.mSewTolerance < 0.0)
        throw std::invalid_argument(std::string("meshio++: ") + pFmt +
                                    ": the sewing tolerance must be finite and at least 0");
}

/// @p pFaces: the STEP faces of the shape as read, or null.
Mesh occt_finalize_shape(TopoDS_Shape Shape, BrepInfo& rInfo, const CadReadOptions& rOptions,
                         const detail::OcctStepFaces* pFaces = nullptr) {
    const bool heal = rOptions.mHeal || rOptions.mSewTolerance > 0.0;
    detail::OcctHealReport report;
    if (heal)
        Shape = detail::occt_heal_shape(Shape, rOptions, report);
    detail::OcctNurbs nurbs = detail::occt_nurbs(Shape);
    if (heal) {
        // The report joins the file's top-level members, `{"version_number":1}`.
        std::string& r_extra = nurbs.mInfo.mExtra;
        const std::size_t close = r_extra.rfind('}');
        if (close == std::string::npos)
            r_extra = "{\"heal\":" + report.ToJson() + "}";
        else
            r_extra.insert(close,
                           std::string(close > 1 ? "," : "") + "\"heal\":" + report.ToJson());
    }
    Mesh mesh = detail::occt_tessellate(nurbs.mShape, nurbs.mInfo, rOptions.mDeflection,
                                        rOptions.mAngularDeflection);
    if (pFaces)
        detail::occt_add_step_faces(Shape, nurbs.mShape, *pFaces, mesh);
    rInfo = std::move(nurbs.mInfo);
    return mesh;
}

Mesh occt_read_shape(const std::string& rPath, bool Iges, BrepInfo& rInfo,
                     const CadReadOptions& rOptions) {
    const char* fmt = Iges ? "iges" : "step";
    occt_check_read_options(fmt, rOptions);
    detail::LibraryLock lock;
    detail::OcctQuiet quiet;
    try {
        // Healing replaces faces: only an untouched one is still the file's, by
        // its TShape.
        detail::OcctStepFaces faces;
        TopoDS_Shape shape = detail::occt_read_cad_file(rPath, Iges, fmt, Iges ? nullptr : &faces);
        return occt_finalize_shape(std::move(shape), rInfo, rOptions, Iges ? nullptr : &faces);
    } catch (const Standard_Failure& rErr) {
        // Never OpenCASCADE's own exception, which is no std::exception.
        throw ReadError(std::string("meshio++: ") + fmt + ": OpenCASCADE failed converting '" +
                        rPath + "': " + rErr.GetMessageString());
    }
}

Mesh occt_read_csg(const std::string& rCsgText, std::int32_t UseMaxFn, BrepInfo& rInfo,
                   const CadReadOptions& rOptions, std::vector<std::string>& rWarnings) {
    occt_check_read_options("openscad", rOptions);
    detail::LibraryLock lock;
    detail::OcctQuiet quiet;
    try {
        TopoDS_Shape shape = detail::occt_build_csg_shape(rCsgText, UseMaxFn, rWarnings);
        return occt_finalize_shape(std::move(shape), rInfo, rOptions);
    } catch (const Standard_Failure& rErr) {
        throw ReadError(std::string("meshio++: openscad: OpenCASCADE failed building CSG: ") +
                        rErr.GetMessageString());
    }
}

}  // namespace

namespace providers {

CadKernelProvider make_occt_provider() {
    CadKernelProvider provider;
    provider.mName = "occt";
    provider.mVersion = OCC_VERSION_COMPLETE;
    provider.mReadStep = [](const std::string& rPath, BrepInfo& rInfo,
                            const CadReadOptions& rOptions) {
        return occt_read_shape(rPath, false, rInfo, rOptions);
    };
    provider.mReadIges = [](const std::string& rPath, BrepInfo& rInfo,
                            const CadReadOptions& rOptions) {
        return occt_read_shape(rPath, true, rInfo, rOptions);
    };
    provider.mFitCad = detail::occt_fit_cad;
    provider.mCheckStep = detail::occt_check_step;
    provider.mReadCsg = occt_read_csg;
    return provider;
}

void register_occt() {
    register_cad_kernel(make_occt_provider());
    add_profile_solid_provider(make_occt_profile_provider());
}

}  // namespace providers

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_OCCT
