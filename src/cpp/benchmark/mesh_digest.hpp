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

#pragma once

/**
 * @file mesh_digest.hpp
 * @brief A byte-level digest of a mesh, for determinism checks.
 *
 * Private to the benchmark and the C++ tests: not installed, not part of the
 * API or the ABI.
 */

// System includes
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/detail/value_io.hpp"

namespace meshioplusplus::bench {

/**
 * @brief 64-bit FNV-1a over everything a mesh (or an operation result)
 * carries, in a fixed order: points, every block's type and connectivity
 * (ragged rows and polyhedron faces included), point/cell/field data in
 * sorted-name order, and regions. Feed index maps and counters through
 * `Array`/`Arrays`/`U64` after `Of`.
 *
 * Two results with equal digests are byte-identical for every practical
 * purpose; this is what `meshioplusplus_bench_ops --hash` prints and what the
 * C++ determinism tests compare (roadmap §3).
 */
class MeshDigest {
public:
    /**
     * @param Canonical Hash every number as `double` or `int64_t`, whatever width
     * holds it. The `NATIVE` and `KRATOS` mesh backends store no other, so results
     * are compared across mesh backends this way; a change of width goes unseen, so
     * everything else hashes the array as it is.
     */
    explicit MeshDigest(bool Canonical = false) : mCanonical(Canonical) {}

    /**
     * Also write what is hashed to @p pFile, for `tools/compare_digests.py` to say how
     * far apart two platforms' results are: records of a kind byte (0 anything else, 1
     * the doubles of a floating array with `Canonical`), a 64-bit size and the bytes.
     */
    void DumpTo(std::FILE* pFile) { mpDump = pFile; }

    void Bytes(const void* pData, std::size_t n) { Record(0, pData, n); }
    void U64(std::uint64_t v) { Bytes(&v, sizeof v); }
    void Str(const std::string& rS) {
        U64(rS.size());
        Bytes(rS.data(), rS.size());
    }
    void Array(const meshioplusplus::NDArray& rA) {
        if (mCanonical) {
            Widened(rA);
            return;
        }
        U64(static_cast<std::uint64_t>(rA.Dtype()));
        U64(rA.Shape().size());
        for (std::size_t d : rA.Shape())
            U64(d);
        Bytes(rA.Data(), rA.Nbytes());
    }
    void Arrays(const std::vector<meshioplusplus::NDArray>& rAs) {
        U64(rAs.size());
        for (const meshioplusplus::NDArray& a : rAs)
            Array(a);
    }
    void Of(const meshioplusplus::Mesh& rM) {
        Array(rM.Points());
        U64(rM.NumCellBlocks());
        for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b) {
            const auto cb = rM.Cells(b);
            Str(cb.Type());
            U64(cb.NumCells());
            if (cb.IsPolyhedron()) {
                for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                    U64(cb.NumFaces(c));
                    for (std::size_t f = 0; f < cb.NumFaces(c); ++f) {
                        const auto face = cb.Face(c, f);
                        U64(face.second);
                        Bytes(face.first, face.second * sizeof(std::int64_t));
                    }
                }
            } else if (cb.IsRagged()) {
                for (std::size_t c = 0; c < cb.NumCells(); ++c) {
                    U64(cb.RowSize(c));
                    Bytes(cb.Row(c), cb.RowSize(c) * sizeof(std::int64_t));
                }
            } else {
                Array(cb.Conn());
            }
        }
        for (const std::string& n : rM.PointDataNames()) {
            Str(n);
            Array(rM.PointData(n));
        }
        for (const std::string& n : rM.CellDataNames()) {
            Str(n);
            for (std::size_t b = 0; b < rM.NumCellBlocks(); ++b)
                Array(rM.CellData(n, b));
        }
        for (const std::string& n : rM.FieldDataNames()) {
            Str(n);
            Array(rM.FieldData(n));
        }
        U64(rM.NumRegions());
        for (std::size_t r = 0; r < rM.NumRegions(); ++r) {
            const meshioplusplus::Region& rg = rM.Region(r);
            Str(rg.mName);
            U64(static_cast<std::uint64_t>(rg.mKind));
            U64(static_cast<std::uint64_t>(static_cast<std::int64_t>(rg.mDim)));
            U64(static_cast<std::uint64_t>(static_cast<std::int64_t>(rg.mTag)));
            Array(rg.mEntries);
        }
    }
    std::uint64_t Value() const { return mH; }

private:
    void Hash(const void* pData, std::size_t n) {
        const auto* b = static_cast<const unsigned char*>(pData);
        for (std::size_t i = 0; i < n; ++i) {
            mH ^= b[i];
            mH *= 1099511628211ull;
        }
    }
    void Record(unsigned char Kind, const void* pData, std::size_t n) {
        Hash(pData, n);
        if (mpDump != nullptr) {
            const std::uint64_t size = n;
            std::fwrite(&Kind, 1, 1, mpDump);
            std::fwrite(&size, sizeof size, 1, mpDump);
            if (n > 0)
                std::fwrite(pData, 1, n, mpDump);
        }
    }
    void Widened(const meshioplusplus::NDArray& rA) {
        const bool floating = rA.Dtype() == meshioplusplus::DType::Float32 ||
                              rA.Dtype() == meshioplusplus::DType::Float64;
        U64(floating ? 1 : 0);
        U64(rA.Shape().size());
        for (std::size_t d : rA.Shape())
            U64(d);
        if (floating) {
            std::vector<double> values(rA.Size());
            for (std::size_t i = 0; i < values.size(); ++i)
                values[i] = meshioplusplus::detail::read_double(rA, i);
            Record(1, values.data(), values.size() * sizeof(double));
        } else {
            std::vector<std::int64_t> values(rA.Size());
            for (std::size_t i = 0; i < values.size(); ++i)
                values[i] = meshioplusplus::detail::read_int(rA, i);
            Record(0, values.data(), values.size() * sizeof(std::int64_t));
        }
    }

    bool mCanonical;
    std::FILE* mpDump = nullptr;
    std::uint64_t mH = 14695981039346656037ull;
};

}  // namespace meshioplusplus::bench
