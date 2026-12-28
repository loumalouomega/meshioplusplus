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

/**
 * @file bench_block_writer.cpp
 * @brief Streams a tetrahedral cube of any size through `BlockWriter`, or
 * writes it whole, and prints the time and the process's peak resident memory
 * (roadmap 5.16).
 *
 *     meshioplusplus_bench_block_writer PATH [--n 256] [--chunk 1000000]
 *         [--codec none|zlib] [--gzip -1] [--data-format HDF] [--whole]
 *
 * The cube has `(n + 1)^3` points and `6 n^3` tetrahedra (n = 256: 100.7 million),
 * a point array and a cell array; the format is the extension's. `--whole` builds
 * the mesh and calls the one-shot writer, whose file must be the same.
 */

// System includes
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <string>
#include <utility>
#include <vector>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

// Project includes
#include "meshioplusplus/formats/block_writer.hpp"
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/registry.hpp"

namespace {

using meshioplusplus::BlockWriter;
using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;

/// Row generators of the cube: any slice of any array, from the index alone.
struct BbwCube {
    std::size_t mN;
    std::size_t NumPoints() const { return (mN + 1) * (mN + 1) * (mN + 1); }
    std::size_t NumCells() const { return 6 * mN * mN * mN; }

    NDArray Points(std::size_t First, std::size_t Count) const {
        NDArray out = NDArray::Uninit(DType::Float64, {Count, 3});
        const std::size_t np = mN + 1;
        const double h = 1.0 / static_cast<double>(mN);
        for (std::size_t r = 0; r < Count; ++r) {
            const std::size_t p = First + r;
            double* x = out.As<double>() + 3 * r;
            x[0] = h * static_cast<double>(p % np);
            x[1] = h * static_cast<double>(p / np % np);
            x[2] = h * static_cast<double>(p / np / np);
        }
        return out;
    }

    NDArray Cells(std::size_t First, std::size_t Count) const {
        // The six Kuhn tetrahedra of a cube, corners as x + 2y + 4z.
        static constexpr std::array<std::array<int, 4>, 6> kTets{
            {{0, 1, 3, 7}, {0, 1, 7, 5}, {0, 2, 7, 3}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 7, 6}}};
        NDArray out = NDArray::Uninit(DType::Int64, {Count, 4});
        const std::size_t np = mN + 1;
        for (std::size_t r = 0; r < Count; ++r) {
            const std::size_t box = (First + r) / 6;
            const std::size_t i = box % mN, j = box / mN % mN, k = box / mN / mN;
            for (std::size_t v = 0; v < 4; ++v) {
                const auto c = static_cast<std::size_t>(kTets[(First + r) % 6][v]);
                out.As<std::int64_t>()[4 * r + v] = static_cast<std::int64_t>(
                    ((k + (c >> 2)) * np + j + (c >> 1 & 1)) * np + i + (c & 1));
            }
        }
        return out;
    }

    static NDArray Values(std::size_t First, std::size_t Count) {
        NDArray out = NDArray::Uninit(DType::Float64, {Count});
        for (std::size_t r = 0; r < Count; ++r)
            out.As<double>()[r] = static_cast<double>((First + r) * 2654435761u % 1000003);
        return out;
    }
};

double bbw_peak_mb() {
#if defined(__unix__) || defined(__APPLE__)
    struct rusage u {};
    getrusage(RUSAGE_SELF, &u);
#if defined(__APPLE__)
    return static_cast<double>(u.ru_maxrss) / 1e6;
#else
    return static_cast<double>(u.ru_maxrss) * 1024.0 / 1e6;
#endif
#else
    return 0.0;
#endif
}

void bbw_whole(const std::string& rPath, const std::string& rFormat, const BbwCube& rCube,
               const meshioplusplus::BlockWriterOptions& rOptions) {
    Mesh mesh;
    mesh.AssignPoints(rCube.Points(0, rCube.NumPoints()));
    mesh.AddCellBlock("tetra", rCube.Cells(0, rCube.NumCells()));
    mesh.AddPointData("u", BbwCube::Values(0, rCube.NumPoints()));
    mesh.AppendCellData("p", BbwCube::Values(0, rCube.NumCells()));
    if (rFormat == "vtu") {
        meshioplusplus::write_vtu_appended(rPath, mesh, rOptions.mCodec);
        return;
    }
    if (rFormat == "xdmf") {
        meshioplusplus::write_xdmf(rPath, mesh,
                                   rOptions.mDataFormat.empty() ? "HDF" : rOptions.mDataFormat,
                                   std::max(-1, rOptions.mGzipLevel));
        return;
    }
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    if (rFormat == "vtkhdf") {
        // The format's own default, as BlockWriter takes it.
        const bool unset = rOptions.mGzipLevel == meshioplusplus::BlockWriterOptions::kDefaultGzip;
        meshioplusplus::write_vtkhdf(rPath, mesh, unset ? 4 : rOptions.mGzipLevel);
        return;
    }
#endif
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    if (rFormat == "exodus")
        meshioplusplus::write_exodus(rPath, mesh);
#endif
}

void bbw_stream(const std::string& rPath, const std::string& rFormat, const BbwCube& rCube,
                std::size_t Chunk, const meshioplusplus::BlockWriterOptions& rOptions) {
    meshioplusplus::BlockWriterHeader header;
    header.mNumPoints = rCube.NumPoints();
    header.mBlocks = {{"tetra", rCube.NumCells()}};
    header.mPointData = {{"u"}};
    header.mCellData = {{"p"}};
    BlockWriter writer(rPath, rFormat, header, rOptions);
    const auto slices = [&](std::size_t Rows, const auto& rPut) {
        for (std::size_t r = 0; r < Rows; r += Chunk)
            rPut(r, std::min(Chunk, Rows - r));
    };
    slices(rCube.NumPoints(),
           [&](std::size_t r, std::size_t n) { writer.WritePoints(rCube.Points(r, n)); });
    slices(rCube.NumCells(),
           [&](std::size_t r, std::size_t n) { writer.WriteCells(0, rCube.Cells(r, n)); });
    slices(rCube.NumPoints(), [&](std::size_t r, std::size_t n) {
        writer.WritePointData("u", BbwCube::Values(r, n));
    });
    slices(rCube.NumCells(), [&](std::size_t r, std::size_t n) {
        writer.WriteCellData("p", 0, BbwCube::Values(r, n));
    });
    writer.Finish();
}

}  // namespace

int main(int argc, char** argv) {
    std::string path;
    BbwCube cube{256};
    std::size_t chunk = 1000000;
    bool whole = false;
    meshioplusplus::BlockWriterOptions options;
    options.mGzipLevel = meshioplusplus::BlockWriterOptions::kDefaultGzip;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        const char* p_value = i + 1 < argc ? argv[i + 1] : "";
        if (arg == "--whole") {
            whole = true;
        } else if (arg == "--n") {
            cube.mN = std::strtoull(p_value, nullptr, 10), ++i;
        } else if (arg == "--chunk") {
            chunk = std::strtoull(p_value, nullptr, 10), ++i;
        } else if (arg == "--gzip") {
            options.mGzipLevel = std::atoi(p_value), ++i;
        } else if (arg == "--data-format") {
            options.mDataFormat = p_value, ++i;
        } else if (arg == "--codec") {
            options.mCodec = std::strcmp(p_value, "zlib") == 0
                                 ? meshioplusplus::detail::VtkCodec::Zlib
                                 : meshioplusplus::detail::VtkCodec::None;
            ++i;
        } else {
            path = arg;
        }
    }
    if (path.empty() || cube.mN == 0 || chunk == 0) {
        std::fprintf(stderr,
                     "usage: %s PATH [--n N] [--chunk ROWS] [--codec none|zlib] "
                     "[--gzip LEVEL] [--data-format HDF|Binary] [--whole]\n",
                     argv[0]);
        return 2;
    }
    try {
        const std::string format = meshioplusplus::resolve_write_format(path, "");
        const auto t0 = std::chrono::steady_clock::now();
        if (whole)
            bbw_whole(path, format, cube, options);
        else
            bbw_stream(path, format, cube, chunk, options);
        const std::chrono::duration<double> dt = std::chrono::steady_clock::now() - t0;
        std::printf("format,mode,cells,chunk,seconds,peak_mb\n%s,%s,%zu,%zu,%.3f,%.1f\n",
                    format.c_str(), whole ? "whole" : "stream", cube.NumCells(), chunk, dt.count(),
                    bbw_peak_mb());
    } catch (const std::exception& rErr) {
        std::fprintf(stderr, "%s\n", rErr.what());
        return 1;
    }
    return 0;
}
