//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE

/**
 * @file fuzz_c_api.cpp
 * @brief libFuzzer harness for the C API (roadmap 3.12.3): byte-driven
 * sequence of `mio_mesh_*` builders, getters after mutation (borrow windows),
 * option structs with random reserved tails, and `mio_read` on remaining bytes.
 */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "meshioplusplus/meshioplusplus.h"

namespace {

std::filesystem::path gCapiDir;
std::filesystem::path gCapiPath;

void fuzz_capi_cleanup() {
    std::error_code ec;
    if (!gCapiDir.empty()) {
        std::filesystem::remove_all(gCapiDir, ec);
    }
}

}  // namespace

extern "C" int LLVMFuzzerInitialize(int* /*pArgc*/, char*** /*pArgv*/) {
    gCapiDir = std::filesystem::temp_directory_path() /
               ("mio_fuzz_capi_" + std::to_string(static_cast<long>(::getpid())));
    std::filesystem::create_directories(gCapiDir);
    gCapiPath = gCapiDir / "input.off";
    std::atexit(fuzz_capi_cleanup);
    return 0;
}

extern "C" int LLVMFuzzerTestOneInput(const uint8_t* pData, size_t Size) {
    if (Size < 2 || Size > (1U << 18)) {
        return 0;
    }

    mio_mesh* pMesh = mio_mesh_create();
    if (!pMesh) {
        std::abort();
    }

    size_t pos = 0;
    const size_t nOps = pData[pos++] % 16;
    for (size_t step = 0; step < nOps && pos < Size; ++step) {
        const uint8_t op = pData[pos++] % 6;
        if (op == 0) {
            const int64_t nPts = static_cast<int64_t>(pData[pos % Size] % 16);
            std::vector<double> coords(static_cast<size_t>(nPts * 3), 0.0);
            for (size_t i = 0; i < coords.size() && pos < Size; ++i) {
                coords[i] = static_cast<double>(static_cast<int8_t>(pData[pos++])) * 0.25;
            }
            (void)mio_mesh_set_points(pMesh, MIO_FLOAT64, nPts, 3,
                                      coords.empty() ? nullptr : coords.data());
            (void)mio_mesh_num_points(pMesh);
        } else if (op == 1) {
            const int64_t nPts = mio_mesh_num_points(pMesh);
            if (nPts >= 3) {
                const int64_t nCells = static_cast<int64_t>(1 + (pData[pos % Size] % 8));
                std::vector<int64_t> conn(static_cast<size_t>(nCells * 3), 0);
                for (size_t i = 0; i < conn.size() && pos < Size; ++i) {
                    conn[i] = static_cast<int64_t>(pData[pos++] % static_cast<uint8_t>(nPts));
                }
                (void)mio_mesh_add_cell_block(pMesh, "triangle", nCells, 3, MIO_INT64, conn.data());
            }
        } else if (op == 2) {
            // Exercise borrow getters immediately after mutation.
            const double* pPts = nullptr;
            int64_t nPts = 0;
            int64_t dim = 0;
            if (mio_mesh_points_f64(pMesh, &pPts, &nPts, &dim) == MIO_OK && pPts && nPts > 0) {
                volatile double sink = pPts[0];
                (void)sink;
            }
        } else if (op == 3) {
            // Exercise mio_clean on the built mesh.
            mio_mesh* pCleaned = mio_clean(pMesh, 1, 1e-6, 1, 1, 1, nullptr);
            if (pCleaned) {
                mio_mesh_free(pCleaned);
            }
        } else if (op == 4) {
            // Exercise an option struct with random reserved tail bytes.
            mio_repair_opts opts;
            std::memset(&opts, 0xA5, sizeof(opts));
            mio_repair_opts_init(&opts);
            mio_repair_report report{};
            mio_mesh* pRepairedMesh = mio_repair(pMesh, &opts, &report);
            if (pRepairedMesh) {
                mio_mesh_free(pRepairedMesh);
            }
        } else if (op == 5 && pos < Size) {
            // Feed remaining bytes to mio_read as OFF.
            {
                std::ofstream out(gCapiPath, std::ios::binary | std::ios::trunc);
                out.write(reinterpret_cast<const char*>(pData + pos),
                          static_cast<std::streamsize>(Size - pos));
            }
            mio_mesh* pRead = mio_read(gCapiPath.string().c_str(), "off");
            if (pRead) {
                mio_mesh_free(pRead);
            }
            break;
        }
    }

    mio_mesh_free(pMesh);
    return 0;
}
