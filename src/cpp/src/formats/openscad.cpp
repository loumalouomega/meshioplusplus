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
// OpenSCAD (.scad / .csg) CAD reader. See formats/openscad.hpp.
// Anonymous-namespace helpers are prefixed `oscad_` for amalgamation safety.

#include "meshioplusplus/formats/openscad.hpp"

// System includes
#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/providers.hpp"

// Project includes (private, not installed)
#include "../detail/csg_parser.hpp"
#include "../detail/subprocess.hpp"

namespace meshioplusplus {

namespace {

constexpr std::size_t kOscadMaxStderrDiagnostics = 8;

struct OscadWorkDir {
    std::string mPath;
    explicit OscadWorkDir(const std::string& rTag) : mPath(detail::make_temp_dir(rTag)) {}
    OscadWorkDir(const OscadWorkDir&) = delete;
    OscadWorkDir& operator=(const OscadWorkDir&) = delete;
    ~OscadWorkDir() {
        const char* p_keep = std::getenv("MESHIOPLUSPLUS_KEEP_TEMP");
        if (p_keep != nullptr && *p_keep != '\0' && std::string_view(p_keep) != "0")
            return;
        std::error_code ec;
        std::filesystem::remove_all(mPath, ec);
    }
    std::string File(const std::string& rName) const {
        return (std::filesystem::path(mPath) / rName).string();
    }
};

std::string oscad_lower_ext(const std::string& rPath) {
    std::string ext = std::filesystem::path(rPath).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char C) { return static_cast<char>(std::tolower(C)); });
    return ext;
}

std::string oscad_read_file_text(const std::string& rPath) {
    auto in = detail::make_classic_ifstream(rPath);
    if (!in)
        throw ReadError("meshio++: openscad: cannot open '" + rPath + "'");
    auto ss = detail::make_classic_ostringstream();
    ss << in.rdbuf();
    return ss.str();
}

std::string oscad_resolve_binary(const std::string& rExplicit) {
    if (!rExplicit.empty()) {
        std::error_code ec;
        if (std::filesystem::is_regular_file(rExplicit, ec))
            return rExplicit;
        return detail::find_executable(rExplicit, nullptr);
    }
    if (std::string p = detail::find_executable("openscad", "OPENSCAD_BINARY"); !p.empty())
        return p;
    return detail::find_executable("openscad", "MESHIOPLUSPLUS_OPENSCAD");
}

std::string oscad_resolve_backend(const std::string& rExplicit) {
    std::string raw = rExplicit;
    if (raw.empty()) {
        if (const char* p_env = std::getenv("OPENSCAD_BACKEND"); p_env != nullptr && *p_env != '\0')
            raw = p_env;
    }
    std::string low = raw;
    std::transform(low.begin(), low.end(), low.begin(),
                   [](unsigned char C) { return static_cast<char>(std::tolower(C)); });
    if (low.empty() || low == "auto")
        return {};
    if (low == "cgal" || low == "manifold")
        return low;
    throw std::invalid_argument(
        "meshio++: openscad: backend must be 'auto', 'cgal' or 'manifold', got '" + raw + "'");
}

std::string oscad_json_escape(std::string_view rS) {
    std::string out;
    out.reserve(rS.size() + 8);
    for (char ch : rS) {
        const auto c = static_cast<unsigned char>(ch);
        if (c == '"')
            out += "\\\"";
        else if (c == '\\')
            out += "\\\\";
        else if (c == '\n')
            out += "\\n";
        else if (c == '\r')
            out += "\\r";
        else if (c == '\t')
            out += "\\t";
        else if (c >= 0x20)
            out.push_back(static_cast<char>(c));
    }
    return out;
}

void oscad_attach_warnings(BrepInfo& rInfo, const std::vector<std::string>& rWarnings) {
    if (rWarnings.empty())
        return;
    std::string arr = "[";
    for (std::size_t i = 0; i < rWarnings.size(); ++i) {
        if (i > 0)
            arr.push_back(',');
        arr.push_back('"');
        arr += oscad_json_escape(rWarnings[i]);
        arr.push_back('"');
    }
    arr.push_back(']');
    std::string& r_extra = rInfo.mExtra;
    const std::size_t close = r_extra.rfind('}');
    if (close == std::string::npos)
        r_extra = "{\"warnings\":" + arr + "}";
    else
        r_extra.insert(close, std::string(close > 1 ? "," : "") + "\"warnings\":" + arr);
}

std::string oscad_convert_scad_to_csg(const std::string& rPath, const OpenScadReadOptions& rOptions,
                                      std::vector<std::string>& rWarnings) {
    if (!detail::subprocess_available()) {
        throw Unsupported(
            "meshio++: openscad: evaluating .scad scripts requires an external openscad "
            "process (not available in WebAssembly; pass an evaluated .csg file instead)");
    }
    const std::string bin = oscad_resolve_binary(rOptions.mBinary);
    if (bin.empty()) {
        throw Unsupported(
            "meshio++: openscad: cannot find the 'openscad' executable to evaluate '" + rPath +
            "' (install OpenSCAD, set OPENSCAD_BINARY / MESHIOPLUSPLUS_OPENSCAD, or pass an "
            "evaluated .csg file)");
    }

    std::error_code ec;
    const std::filesystem::path abs_src = std::filesystem::absolute(rPath, ec);
    if (ec || !std::filesystem::is_regular_file(abs_src, ec))
        throw ReadError("meshio++: openscad: cannot open '" + rPath + "'");

    const std::string backend = oscad_resolve_backend(rOptions.mBackend);
    std::vector<std::string> argv;
    argv.push_back(bin);
    if (!backend.empty())
        argv.push_back("--backend=" + backend);
    for (const auto& [name, expr] : rOptions.mDefines) {
        if (!detail::scad_is_valid_name(name)) {
            throw std::invalid_argument("meshio++: openscad: invalid -D variable name '" + name +
                                        "'");
        }
        argv.emplace_back("-D");
        argv.emplace_back(name);
        argv.back() += '=';
        argv.back() += expr;
    }

    OscadWorkDir tmp("openscad");
    const std::string out_csg = tmp.File("model.csg");
    const std::string log_path = tmp.File("openscad.log");
    argv.emplace_back("-o");
    argv.push_back(out_csg);
    argv.push_back(abs_src.string());

    detail::ProcessOptions proc_opts;
    proc_opts.mTimeoutMs = rOptions.mTimeoutMs;
    if (!rOptions.mLibraryPaths.empty()) {
#if defined(_WIN32)
        constexpr char sep = ';';
#else
        constexpr char sep = ':';
#endif
        std::string joined;
        for (const std::string& r_dir : rOptions.mLibraryPaths) {
            if (!r_dir.empty()) {
                if (!joined.empty())
                    joined.push_back(sep);
                joined += r_dir;
            }
        }
        if (const char* p_old = std::getenv("OPENSCADPATH"); p_old != nullptr && *p_old != '\0') {
            if (!joined.empty())
                joined.push_back(sep);
            joined += p_old;
        }
        if (!joined.empty())
            proc_opts.mEnvOverrides.emplace_back("OPENSCADPATH", std::move(joined));
    }

    const std::string work_dir =
        abs_src.has_parent_path() ? abs_src.parent_path().string() : std::string(".");
    const detail::ProcessResult res = detail::run_process_ex(argv, work_dir, log_path, proc_opts);

    std::string log_text;
    {
        auto in = detail::make_classic_ifstream(log_path);
        if (in) {
            auto ss = detail::make_classic_ostringstream();
            ss << in.rdbuf();
            log_text = ss.str();
        }
    }

    if (res.mTimedOut) {
        throw ReadError("meshio++: openscad: evaluation of '" + rPath + "' timed out after " +
                        std::to_string(rOptions.mTimeoutMs) + " ms");
    }
    if (res.mExitCode != 0) {
        std::string tail = log_text;
        if (tail.size() > 1024)
            tail = tail.substr(tail.size() - 1024);
        throw ReadError("meshio++: openscad: openscad exited with code " +
                        std::to_string(res.mExitCode) + " evaluating '" + rPath + "'" +
                        (tail.empty() ? "" : ": " + tail));
    }

    std::size_t dropped = 0;
    const auto diags = detail::scad_parse_stderr(log_text, kOscadMaxStderrDiagnostics, dropped);
    for (const auto& r_d : diags)
        rWarnings.push_back("openscad " + r_d.mSeverityName + ": " + r_d.mMessage);
    if (dropped > 0) {
        rWarnings.push_back("openscad: " + std::to_string(dropped) +
                            " more diagnostic(s) not shown");
    }

    return oscad_read_file_text(out_csg);
}

}  // namespace

bool openscad_available(const std::string& rBinary) noexcept {
    if (!detail::subprocess_available())
        return false;
    try {
        return !oscad_resolve_binary(rBinary).empty();
    } catch (...) {
        return false;
    }
}

Mesh read_openscad(const std::string& rPath) {
    BrepInfo info;
    return read_openscad(rPath, info);
}

Mesh read_openscad(const std::string& rPath, BrepInfo& rInfo, const OpenScadReadOptions& rOptions) {
    if (rOptions.mUseMaxFn < 0)
        throw std::invalid_argument("meshio++: openscad: use_max_fn must be at least 0");
    const auto p_kernel = cad_kernel();
    if (!p_kernel || !p_kernel->mReadCsg) {
        throw Unsupported(
            "meshio++: openscad: reading needs a CAD kernel (OpenCASCADE), which the release "
            "binaries carry and the Python wheels provide through the meshioplusplus-occt "
            "package (pip install meshioplusplus[occt]); a source build needs "
            "-DMESHIOPLUSPLUS_WITH_OCCT=ON (OpenCASCADE 7.6 or later, build/build-occt.sh builds "
            "one)");
    }

    std::vector<std::string> warnings;
    const std::string csg_text = (oscad_lower_ext(rPath) == ".csg")
                                     ? oscad_read_file_text(rPath)
                                     : oscad_convert_scad_to_csg(rPath, rOptions, warnings);

    Mesh mesh = p_kernel->mReadCsg(csg_text, rOptions.mUseMaxFn, rInfo, rOptions.mCad, warnings);
    for (const std::string& r_w : warnings)
        log::warn("openscad: {}", r_w);
    oscad_attach_warnings(rInfo, warnings);
    // OpenSCAD models are conventionally authored in millimetres, matching STEP/IGES.
    detail::set_mesh_length_unit(mesh, 1e-3);
    return mesh;
}

}  // namespace meshioplusplus
