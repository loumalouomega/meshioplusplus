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

// STEP and IGES reading through the registered CAD kernel (OpenCASCADE). See
// formats/step.hpp, formats/iges.hpp and providers.hpp; the OpenCASCADE kernel
// is providers/occt/.

// System includes
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>

// Project includes
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (private, not installed)
#include "../detail/step_ap242.hpp"
#include "../detail/step_part21.hpp"
#include "../detail/step_pmi.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void cad_read_unsupported(const char* pFormat) {
    throw Unsupported(
        std::string("meshio++: ") + pFormat +
        ": reading a B-rep needs a CAD kernel (OpenCASCADE), which the release binaries "
        "carry and the Python wheels provide through the meshioplusplus-occt "
        "package (pip install meshioplusplus[occt]); a source build needs "
        "-DMESHIOPLUSPLUS_WITH_OCCT=ON (OpenCASCADE 7.6 or later, "
        "build/build-occt.sh builds one)");
}

Mesh cad_read(const char* pFormat, bool Iges, const std::string& rPath, BrepInfo& rInfo,
              const CadReadOptions& rOptions) {
    const auto p_kernel = cad_kernel();
    if (!p_kernel || !(Iges ? p_kernel->mReadIges : p_kernel->mReadStep))
        cad_read_unsupported(pFormat);
    Mesh mesh = (Iges ? p_kernel->mReadIges : p_kernel->mReadStep)(rPath, rInfo, rOptions);
    // The kernel converts the file's unit to millimetres (OpenCASCADE's
    // xstep.cad.unit, which the provider pins), so the mesh says so.
    detail::set_mesh_length_unit(mesh, 1e-3);
    return mesh;
}

}  // namespace

CadGeometry cad_geometry_from_name(const std::string& rName) {
    if (rName == "auto")
        return CadGeometry::Auto;
    if (rName == "brep")
        return CadGeometry::Brep;
    if (rName == "tessellated")
        return CadGeometry::Tessellated;
    throw std::invalid_argument("meshio++: step: geometry must be 'auto', 'brep' or 'tessellated'");
}

bool cad_read_has_occt() noexcept {
    return cad_kernel() != nullptr;
}

Mesh read_step(const std::string& rPath) {
    BrepInfo info;
    return read_step(rPath, info);
}

Mesh read_step(const std::string& rPath, BrepInfo& rInfo, const CadReadOptions& rOptions) {
    const auto p_kernel = cad_kernel();
    const bool kernel = p_kernel && p_kernel->mReadStep;
    if (rOptions.mGeometry == CadGeometry::Brep && !kernel)
        return cad_read("step", false, rPath, rInfo, rOptions);  // refuses, saying why
    // The scan costs a few passes over the text; a kernel takes far longer.
    std::optional<detail::StepFile> file;
    try {
        file.emplace(rPath);
    } catch (const ReadError&) {
        if (!kernel || rOptions.mGeometry == CadGeometry::Tessellated)
            throw;
        return cad_read("step", false, rPath, rInfo, rOptions);
    }
    const detail::StepContent content = detail::step_content(*file);
    auto read_brep = [&] {
        Mesh mesh = cad_read("step", false, rPath, rInfo, rOptions);
        detail::attach_step_pmi(mesh, *file);
        return mesh;
    };
    if (rOptions.mGeometry == CadGeometry::Tessellated && !content.mTessellated)
        throw ReadError("meshio++: step: '" + rPath + "' stores no triangles");
    if (rOptions.mGeometry == CadGeometry::Tessellated ||
        (rOptions.mGeometry == CadGeometry::Auto && content.mTessellated &&
         (!kernel || !content.mBrep))) {
        if (content.mBrep && rOptions.mGeometry == CadGeometry::Auto)
            log::info("step: no CAD kernel: the triangles the file stores are read, not its B-rep");
        if (rOptions.mHeal || rOptions.mSewTolerance > 0.0)
            log::warn("step: stored triangles are read as they are: healing is for a B-rep");
        rInfo = BrepInfo{};
        Mesh mesh = detail::read_step_tessellation(*file);
        detail::attach_step_pmi(mesh, *file);
        return mesh;
    }
    return read_brep();
}

Mesh read_iges(const std::string& rPath) {
    BrepInfo info;
    return read_iges(rPath, info);
}

Mesh read_iges(const std::string& rPath, BrepInfo& rInfo, const CadReadOptions& rOptions) {
    return cad_read("iges", true, rPath, rInfo, rOptions);
}

}  // namespace meshioplusplus
