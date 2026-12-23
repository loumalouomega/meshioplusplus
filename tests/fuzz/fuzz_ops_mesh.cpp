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
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/wrap.hpp"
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
    // The regression directories are named op_<name>.
    if (gOpName.rfind("op_", 0) == 0) {
        gOpName.erase(0, 3);
    }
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

    std::size_t num_cells = 0;
    for (const auto block : mesh.CellRange())
        num_cells += block.NumCells();
    if (mesh.NumPoints() > 2000 || num_cells > 4000) {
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
            opts.mMode = meshioplusplus::ConvertCellsMode::Simplexify;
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
            (void)meshioplusplus::extract_surface(mesh, true);
        } else if (gOpName == "tetrahedralize") {
            meshioplusplus::TetrahedralizeOptions opts;
            opts.mBackend = meshioplusplus::TetrahedralizeBackend::Octree;
            opts.mMaxCells = 200000;
            (void)meshioplusplus::tetrahedralize(mesh, opts);
        } else if (gOpName == "split_non_manifold") {
            (void)meshioplusplus::split_non_manifold(mesh);
        } else if (gOpName == "fill_holes") {
            (void)meshioplusplus::fill_holes(mesh);
        } else if (gOpName == "fix_cell_orientation") {
            (void)meshioplusplus::fix_cell_orientation(mesh);
        } else if (gOpName == "stitch") {
            (void)meshioplusplus::stitch(mesh);
        } else if (gOpName == "remove_degenerate_faces") {
            (void)meshioplusplus::remove_degenerate_faces(mesh);
        } else if (gOpName == "repair_ladder") {
            meshioplusplus::RepairLadderOptions opts;
            opts.mResolveSelfIntersections = true;
            opts.mRemoveIslands = true;
            opts.mRecordParentIds = true;
            // The mesh decides about the rest, so that a finding repeats.
            opts.mFallback = static_cast<meshioplusplus::RepairFallback>(num_cells % 3);
            opts.mWrap.mCellSize = 0.1;
            opts.mWrap.mMaxCells = 200000;
            (void)meshioplusplus::repair_ladder_report_json(
                meshioplusplus::repair_ladder(mesh, opts));
        } else if (gOpName == "wrap") {
            meshioplusplus::WrapOptions opts;
            opts.mCellSize = 0.1;
            opts.mMaxCells = 200000;
            opts.mSharpEdges = (num_cells & 1U) != 0;
            opts.mTransferData = (num_cells & 2U) != 0;
            opts.mLocal = (num_cells & 4U) != 0;
            opts.mCloseGaps = mesh.NumPoints() % 3 == 0 ? 0.3 : 0.0;
            (void)meshioplusplus::wrap(mesh, opts);
        } else {
            fuzz_ops_finding("unknown operation");
        }
    } catch (const std::invalid_argument&) {
    } catch (const std::length_error&) {
    } catch (const std::runtime_error&) {
    } catch (const std::exception& exc) {
        fuzz_ops_finding(exc.what());
    }
    return 0;
}
