//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

/**
 * @file fuzz_ops_mesh.cpp
 * @brief libFuzzer harness for core mesh operations on untrusted meshes
 * (roadmap 3.12.4): decodes an OFF input into a bounded mesh and exercises
 * `clean`, `repair`, `convert_cells`, `decimate`, `diagnose`,
 * `extract_surface`, and native `tetrahedralize`.
 */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include <unistd.h>

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

std::string gOpName;
std::filesystem::path gOpDir;
std::filesystem::path gOpPath;

std::string fuzz_ops_name_from_args(int argc, char** argv) {
    for (const char* var : {"MIO_FUZZ_TARGET", "MIO_FUZZ_FORMAT"}) {
        if (const char* env = std::getenv(var); env && *env) {
            return env;
        }
    }
    for (int i = 1; i < argc; ++i) {
        for (const char* flag : {"-format=", "-target="}) {
            if (std::strncmp(argv[i], flag, std::strlen(flag)) == 0) {
                return argv[i] + std::strlen(flag);
            }
        }
    }
    if (argc > 0) {
        const std::string name = std::filesystem::path(argv[0]).filename().string();
        const std::string prefix = "meshioplusplus_fuzz_op_";
        if (name.rfind(prefix, 0) == 0) {
            return name.substr(prefix.size());
        }
    }
    return "clean";
}

void fuzz_ops_cleanup() {
    std::error_code ec;
    if (!gOpDir.empty()) {
        std::filesystem::remove_all(gOpDir, ec);
    }
}

[[noreturn]] void fuzz_ops_finding(const char* pDetail) {
    std::fprintf(stderr, "meshio++ op fuzz finding (%s): %s\n", gOpName.c_str(), pDetail);
    std::abort();
}

}  // namespace

extern "C" int LLVMFuzzerInitialize(int* pArgc, char*** pArgv) {
    gOpName = fuzz_ops_name_from_args(*pArgc, *pArgv);
    gOpDir = std::filesystem::temp_directory_path() /
             ("mio_fuzz_op_" + std::to_string(static_cast<long>(::getpid())));
    std::filesystem::create_directories(gOpDir);
    gOpPath = gOpDir / "input.off";
    std::atexit(fuzz_ops_cleanup);
    return 0;
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t* pData, size_t Size) {
    if (Size == 0 || Size > (1U << 17)) {
        return 0;
    }
    {
        std::ofstream out(gOpPath, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<const char*>(pData), static_cast<std::streamsize>(Size));
    }

    const auto& readers = meshioplusplus::registry_readers();
    auto it = readers.find("off");
    if (it == readers.end()) {
        return 0;
    }

    meshioplusplus::Mesh mesh;
    try {
        mesh = it->second(gOpPath.string());
    } catch (const meshioplusplus::ReadError&) {
        return 0;
    } catch (const std::exception&) {
        return 0;
    }

    if (meshioplusplus::MeshApi::NumPoints(mesh) > 2000 ||
        meshioplusplus::MeshApi::NumCells(mesh) > 4000) {
        return 0;
    }

    try {
        if (gOpName == "clean") {
            meshioplusplus::CleanOptions opts;
            (void)meshioplusplus::clean(mesh, opts);
        } else if (gOpName == "repair") {
            meshioplusplus::RepairOptions opts;
            (void)meshioplusplus::repair(mesh, opts);
        } else if (gOpName == "convert_cells") {
            meshioplusplus::ConvertCellsOptions opts;
            opts.mTargetType = "triangle";
            (void)meshioplusplus::convert_cells(mesh, opts);
        } else if (gOpName == "decimate") {
            meshioplusplus::DecimateOptions opts;
            opts.mTargetRatio = 0.5;
            (void)meshioplusplus::decimate(mesh, opts);
        } else if (gOpName == "diagnose") {
            const meshioplusplus::DiagnoseReport report = meshioplusplus::diagnose(mesh);
            (void)meshioplusplus::diagnose_report_json(report);
            (void)meshioplusplus::diagnose_failures(report);
        } else if (gOpName == "extract_surface") {
            meshioplusplus::ExtractSurfaceOptions opts;
            (void)meshioplusplus::extract_surface(mesh, opts);
        } else if (gOpName == "tetrahedralize") {
            meshioplusplus::TetrahedralizeOptions opts;
            opts.mBackend = "native";
            opts.mMaxDepth = 4;
            (void)meshioplusplus::tetrahedralize(mesh, opts);
        }
    } catch (const std::invalid_argument&) {
    } catch (const std::length_error&) {
    } catch (const std::runtime_error&) {
    } catch (const meshioplusplus::ReadError&) {
    } catch (const std::exception& exc) {
        fuzz_ops_finding(exc.what());
    }
    return 0;
}
