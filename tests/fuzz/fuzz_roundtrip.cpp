//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

/**
 * @file fuzz_roundtrip.cpp
 * @brief libFuzzer round-trip harness (roadmap 3.12.1): reads arbitrary bytes
 * as format F; if the read succeeds with a bounded mesh, writes it back with
 * `registry_writers().at(F)` and reads the written file back. Crashes,
 * sanitizer reports, unexpected exceptions, or a second read throwing an
 * unexpected exception are findings.
 */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

std::string gRtFormat;
std::filesystem::path gRtDir;
std::filesystem::path gRtInPath;
std::filesystem::path gRtOutPath;

std::string fuzz_rt_file_name(const std::string& rFormat, const char* pStem) {
    static const std::map<std::string, std::string> fixed = {
        {"z88", "z88i1.txt"},        {"lsdyna_d3plot", "d3plot"}, {"lsdyna_binout", "binout"},
        {"radioss_anim", "runA001"}, {"radioss_th", "runT01"},
    };
    if (auto it = fixed.find(rFormat); it != fixed.end()) {
        return std::string(pStem) + "_" + it->second;
    }
    for (const auto& [ext, fmt] : meshioplusplus::registry_extension_defaults()) {
        if (fmt == rFormat) {
            return std::string(pStem) + ext;
        }
    }
    return std::string(pStem) + ".dat";
}

std::string fuzz_rt_format_from_args(int argc, char** argv) {
    if (const char* env = std::getenv("MIO_FUZZ_FORMAT"); env && *env) {
        return env;
    }
    for (int i = 1; i < argc; ++i) {
        if (std::strncmp(argv[i], "-format=", 8) == 0) {
            return argv[i] + 8;
        }
    }
    if (argc > 0) {
        const std::string name = std::filesystem::path(argv[0]).filename().string();
        const std::string prefix = "meshioplusplus_fuzz_roundtrip_";
        if (name.rfind(prefix, 0) == 0) {
            return name.substr(prefix.size());
        }
    }
    return "off";
}

void fuzz_rt_cleanup() {
    std::error_code ec;
    if (!gRtDir.empty()) {
        std::filesystem::remove_all(gRtDir, ec);
    }
}

[[noreturn]] void fuzz_rt_finding(const char* pWhat, const char* pDetail) {
    std::fprintf(stderr, "meshio++ roundtrip fuzz finding (%s): %s: %s\n", gRtFormat.c_str(), pWhat,
                 pDetail);
    std::abort();
}

}  // namespace

extern "C" int LLVMFuzzerInitialize(int* pArgc, char*** pArgv) {
    gRtFormat = fuzz_rt_format_from_args(*pArgc, *pArgv);
    gRtDir = std::filesystem::temp_directory_path() /
             ("mio_fuzz_rt_" + std::to_string(static_cast<long>(::getpid())));
    std::filesystem::create_directories(gRtDir);
    gRtInPath = gRtDir / fuzz_rt_file_name(gRtFormat, "in");
    gRtOutPath = gRtDir / fuzz_rt_file_name(gRtFormat, "out");
    std::atexit(fuzz_rt_cleanup);
    return 0;
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t* pData, size_t Size) {
    if (Size == 0 || Size > (1U << 20)) {
        return 0;
    }
    const auto& readers = meshioplusplus::registry_readers();
    const auto& writers = meshioplusplus::registry_writers();
    auto rIt = readers.find(gRtFormat);
    auto wIt = writers.find(gRtFormat);
    if (rIt == readers.end() || wIt == writers.end()) {
        return 0;
    }

    {
        std::ofstream out(gRtInPath, std::ios::binary | std::ios::trunc);
        out.write(reinterpret_cast<const char*>(pData), static_cast<std::streamsize>(Size));
    }

    meshioplusplus::Mesh mesh;
    try {
        mesh = rIt->second(gRtInPath.string());
    } catch (const meshioplusplus::ReadError&) {
        return 0;
    } catch (const std::exception& exc) {
        fuzz_rt_finding("unexpected exception on first read", exc.what());
    }

    // Bound size so pathological readers cannot OOM the writer.
    if (meshioplusplus::MeshApi::NumPoints(mesh) > 100000 ||
        meshioplusplus::MeshApi::NumCells(mesh) > 100000) {
        return 0;
    }

    try {
        wIt->second(gRtOutPath.string(), mesh);
    } catch (const meshioplusplus::WriteError&) {
        return 0;
    } catch (const std::invalid_argument&) {
        return 0;
    } catch (const std::exception& exc) {
        fuzz_rt_finding("unexpected exception on write", exc.what());
    }

    try {
        const auto mesh2 = rIt->second(gRtOutPath.string());
        (void)meshioplusplus::MeshApi::NumPoints(mesh2);
        (void)meshioplusplus::MeshApi::NumCells(mesh2);
    } catch (const meshioplusplus::ReadError& exc) {
        fuzz_rt_finding("second read rejected our own writer output", exc.what());
    } catch (const std::exception& exc) {
        fuzz_rt_finding("unexpected exception on second read", exc.what());
    }
    return 0;
}
