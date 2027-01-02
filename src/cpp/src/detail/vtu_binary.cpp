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

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <limits>
#include <ostream>
#include <string>

// External includes
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
#include <zlib.h>
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
#include <zstd.h>
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZ4
#include <lz4.h>
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZMA
#include <lzma.h>
#endif

// Project includes
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/parallel.hpp"

// Project includes (private, not installed)
#include "read_limits.hpp"
#include "vtu_decode.hpp"

namespace meshioplusplus::detail {

const char* b64_table() {
    return "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
}

namespace {

// The full 3-byte groups of pData[0 .. 3 * NGroups) as 4 characters each at
// pOut[0 .. 4 * NGroups): every group's text sits at a fixed offset, so the
// groups encode in parallel.
void vtub_b64_groups(const unsigned char* pData, std::size_t NGroups, char* pOut) {
    const char* tbl = b64_table();
    parallel_for(NGroups, [&](std::size_t g) {
        const std::size_t i = g * 3;
        unsigned n =
            (unsigned(pData[i]) << 16) | (unsigned(pData[i + 1]) << 8) | unsigned(pData[i + 2]);
        char* o = pOut + g * 4;
        o[0] = tbl[(n >> 18) & 63];
        o[1] = tbl[(n >> 12) & 63];
        o[2] = tbl[(n >> 6) & 63];
        o[3] = tbl[n & 63];
    });
}

// The trailing 1- or 2-byte group, with '=' padding, as 4 characters at pOut.
void vtub_b64_tail(const unsigned char* pData, std::size_t N, char* pOut) {
    const char* tbl = b64_table();
    const bool two = N > 1;
    unsigned n = unsigned(pData[0]) << 16;
    if (two)
        n |= unsigned(pData[1]) << 8;
    pOut[0] = tbl[(n >> 18) & 63];
    pOut[1] = tbl[(n >> 12) & 63];
    pOut[2] = two ? tbl[(n >> 6) & 63] : '=';
    pOut[3] = '=';
}

}  // namespace

std::string b64encode(const unsigned char* pData, std::size_t len) {
    // Every 3-byte group maps to 4 output chars at a deterministic offset:
    // pre-size the output and write by index -> parallel over groups.
    const std::size_t ngroups = len / 3;  // full groups
    std::string out(((len + 2) / 3) * 4, '\0');
    vtub_b64_groups(pData, ngroups, out.data());
    if (ngroups * 3 < len)
        vtub_b64_tail(pData + ngroups * 3, len - ngroups * 3, out.data() + ngroups * 4);
    return out;
}

namespace {

/** @brief The inverse alphabet: a character's 6-bit value, or -1 when it is skipped. */
const std::array<int8_t, 256>& vtub_b64_inverse() {
    // A magic static, initialised once and thread-safely ([stmt.dcl]/4): the
    // hand-rolled "static bool init" it replaces was a data race when two
    // threads decoded at once (C, Fortran, Julia or R callers).
    static const std::array<int8_t, 256> inv = [] {
        std::array<int8_t, 256> t{};
        t.fill(-1);
        const char* tbl = b64_table();
        for (int i = 0; i < 64; ++i)
            t[static_cast<unsigned char>(tbl[i])] = static_cast<int8_t>(i);
        return t;
    }();
    return inv;
}

/// Text bytes per decode chunk: a constant, so the chunking never depends on
/// the thread count (the output does not either -- each chunk writes its own
/// byte range -- but a constant keeps the work split reproducible).
constexpr std::size_t kVtubDecodeChunk = std::size_t(1) << 20;

// Decodes the 4-character groups [first, last) of the valid-character stream,
// reading the text from position `from`, and stores only the decoded bytes
// [Lo, Hi) of the stream, at pOut[0 .. Hi - Lo): a group wholly inside the
// window stores its bytes directly, a group across either end byte by byte.
void vtub_decode_groups_window(const std::array<int8_t, 256>& rInv, const char* pS, std::size_t len,
                               std::size_t from, std::size_t first, std::size_t last,
                               std::size_t Lo, std::size_t Hi, unsigned char* pOut) {
    std::size_t at = from;
    for (std::size_t k = first; k < last; k += 4) {
        unsigned n = 0;
        int got = 0;
        while (got < 4 && at < len) {
            // a small signed code, never a character
            // NOLINTNEXTLINE(bugprone-signed-char-misuse,cert-str34-c)
            const int v = rInv[static_cast<unsigned char>(pS[at++])];
            if (v < 0)
                continue;
            n = (n << 6) | static_cast<unsigned>(v);
            ++got;
        }
        const std::size_t o = k / 4 * 3;
        unsigned char b[3];
        std::size_t nb = 0;
        if (got == 4) {
            b[0] = static_cast<unsigned char>(n >> 16);
            b[1] = static_cast<unsigned char>(n >> 8);
            b[2] = static_cast<unsigned char>(n);
            nb = 3;
        } else if (got == 3) {
            b[0] = static_cast<unsigned char>(n >> 10);
            b[1] = static_cast<unsigned char>(n >> 2);
            nb = 2;
        } else if (got == 2) {
            b[0] = static_cast<unsigned char>(n >> 4);
            nb = 1;
        }
        if (o >= Lo && o + nb <= Hi) {
            std::memcpy(pOut + (o - Lo), b, nb);
        } else {
            for (std::size_t i = 0; i < nb; ++i)
                if (o + i >= Lo && o + i < Hi)
                    pOut[o + i - Lo] = b[i];
        }
    }
}

}  // namespace

VtubB64::VtubB64(const char* pS, std::size_t len) : mpS(pS), mLen(len) {
    // Every character outside the alphabet -- '=' padding, whitespace, line
    // breaks, anything else -- is skipped, and the valid characters form one
    // bit stream: m of them decode to floor(6m / 8) bytes. Line-wrapped base64
    // relies on that. The text is cut into fixed chunks and each chunk's valid
    // characters counted (in parallel); the prefix sum tells every chunk which
    // 4-character groups start inside it and where their bytes go.
    const std::array<int8_t, 256>& inv = vtub_b64_inverse();
    const std::size_t nchunks = (len + kVtubDecodeChunk - 1) / kVtubDecodeChunk;
    mValid.assign(nchunks + 1, 0);
    parallel_for(
        nchunks,
        [&](std::size_t c) {
            const std::size_t lo = c * kVtubDecodeChunk;
            const std::size_t hi = std::min(len, lo + kVtubDecodeChunk);
            std::size_t cnt = 0;
            for (std::size_t i = lo; i < hi; ++i)
                cnt += inv[static_cast<unsigned char>(pS[i])] >= 0;
            mValid[c + 1] = cnt;
        },
        1);
    for (std::size_t c = 0; c < nchunks; ++c)
        mValid[c + 1] += mValid[c];
    const std::size_t m = mValid[nchunks];
    mSize = m / 4 * 3 + (m % 4 == 3 ? 2 : m % 4 == 2 ? 1 : 0);
}

void VtubB64::Decode(std::size_t Lo, std::size_t Hi, unsigned char* pOut) const {
    Hi = std::min(Hi, mSize);
    if (Lo >= Hi)
        return;
    const std::array<int8_t, 256>& inv = vtub_b64_inverse();
    const std::size_t nchunks = mValid.size() - 1;
    const std::size_t m = mValid[nchunks];
    parallel_for(
        nchunks,
        [&](std::size_t c) {
            // The first group starting in this chunk is the first multiple of
            // four at or after its first valid character; skip the valid
            // characters before it (they finish the previous chunk's group).
            const std::size_t first = (mValid[c] + 3) / 4 * 4;
            const std::size_t last = std::min(m, mValid[c + 1]);
            if (first >= last)
                return;
            // The chunk's groups decode bytes [first/4*3, ceil(last/4)*3).
            if ((last + 3) / 4 * 3 <= Lo || first / 4 * 3 >= Hi)
                return;
            std::size_t at = c * kVtubDecodeChunk;
            for (std::size_t skip = first - mValid[c]; skip > 0; ++at)
                skip -= inv[static_cast<unsigned char>(mpS[at])] >= 0;
            vtub_decode_groups_window(inv, mpS, mLen, at, first, last, Lo, Hi, pOut);
        },
        1);
}

std::vector<unsigned char> b64decode(const char* pS, std::size_t len) {
    const VtubB64 stream(pS, len);
    std::vector<unsigned char> out(stream.Size());
    stream.Decode(0, out.size(), out.data());
    return out;
}

const char* vtk_codec_compressor(VtkCodec codec) {
    switch (codec) {
        case VtkCodec::Zlib:
            return "vtkZLibDataCompressor";
        case VtkCodec::LZ4:
            return "vtkLZ4DataCompressor";
        case VtkCodec::ZSTD:
            return "vtkZSTDDataCompressor";
        case VtkCodec::LZMA:
            return "vtkLZMADataCompressor";
        default:
            return "";
    }
}

const char* vtk_codec_name(VtkCodec codec) {
    switch (codec) {
        case VtkCodec::Zlib:
            return "zlib";
        case VtkCodec::LZ4:
            return "lz4";
        case VtkCodec::ZSTD:
            return "zstd";
        case VtkCodec::LZMA:
            return "lzma";
        case VtkCodec::LZF:
            return "lzf";
        default:
            return "none";
    }
}

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
/**
 * @brief Compresses one block with zlib's default `compress()` (a single
 * deflate call, no streaming).
 * @throws WriteError if zlib does not return `Z_OK`.
 */
std::vector<unsigned char> zlib_compress_block(const unsigned char* pSrc, std::size_t n) {
    uLongf bound = compressBound(static_cast<uLong>(n));
    std::vector<unsigned char> out(bound);
    uLongf dest_len = bound;
    int r = compress(out.data(), &dest_len, pSrc, static_cast<uLong>(n));
    if (r != Z_OK)
        throw WriteError("zlib compression failed");
    out.resize(dest_len);
    return out;
}

/**
 * @brief Decompresses one zlib-compressed block whose decompressed size is
 * already known.
 * @throws ReadError if zlib does not return `Z_OK`.
 */
std::vector<unsigned char> zlib_decompress(const unsigned char* pSrc, std::size_t n,
                                           std::size_t expected) {
    std::vector<unsigned char> out(expected);
    uLongf dest_len = static_cast<uLongf>(expected);
    int r = uncompress(out.data(), &dest_len, pSrc, static_cast<uLong>(n));
    if (r != Z_OK)
        throw ReadError("zlib decompression failed");
    out.resize(dest_len);
    return out;
}
#endif  // MESHIOPLUSPLUS_HAS_ZLIB

#ifdef MESHIOPLUSPLUS_HAS_ZSTD
/**
 * @brief Compresses one block as a single raw zstd frame.
 *
 * One frame per block, matching the zlib path: VTU's own header already records
 * each block's compressed and decompressed size, so no zstd framing metadata is
 * needed on top.
 * @throws WriteError if zstd reports an error.
 */
std::vector<unsigned char> zstd_compress_block(const unsigned char* pSrc, std::size_t n) {
    const std::size_t bound = ZSTD_compressBound(n);
    std::vector<unsigned char> out(bound);
    const std::size_t written = ZSTD_compress(out.data(), bound, pSrc, n, ZSTD_CLEVEL_DEFAULT);
    if (ZSTD_isError(written))
        throw WriteError(std::string("zstd compression failed: ") + ZSTD_getErrorName(written));
    out.resize(written);
    return out;
}

/**
 * @brief Decompresses one zstd block whose decompressed size is already known.
 * @param expected Exact size from the VTU block header -- so the frame's own
 *        content-size field is never consulted.
 * @throws ReadError if zstd reports an error or the size disagrees.
 */
std::vector<unsigned char> zstd_decompress(const unsigned char* pSrc, std::size_t n,
                                           std::size_t expected) {
    std::vector<unsigned char> out(expected);
    const std::size_t written = ZSTD_decompress(out.data(), expected, pSrc, n);
    if (ZSTD_isError(written))
        throw ReadError(std::string("zstd decompression failed: ") + ZSTD_getErrorName(written));
    out.resize(written);
    return out;
}
#endif  // MESHIOPLUSPLUS_HAS_ZSTD

#ifdef MESHIOPLUSPLUS_HAS_LZ4
/**
 * @brief Compresses one block in LZ4's **raw block** format.
 *
 * Raw block, not the LZ4 *frame* format -- this is what `vtkLZ4DataCompressor`
 * emits (its `SetAccelerationLevel` knob is the tell that it calls
 * `LZ4_compress_fast`), so files written here stay readable by VTK/ParaView.
 * Acceleration 1 is LZ4's default.
 * @throws WriteError if lz4 reports an error.
 */
std::vector<unsigned char> lz4_compress_block(const unsigned char* pSrc, std::size_t n) {
    const int src_size = static_cast<int>(n);
    const int bound = LZ4_compressBound(src_size);
    if (bound <= 0)
        throw WriteError("lz4 compression failed: block too large");
    std::vector<unsigned char> out(static_cast<std::size_t>(bound));
    const int written =
        LZ4_compress_fast(reinterpret_cast<const char*>(pSrc), reinterpret_cast<char*>(out.data()),
                          src_size, bound, /*acceleration=*/1);
    if (written <= 0)
        throw WriteError("lz4 compression failed");
    out.resize(static_cast<std::size_t>(written));
    return out;
}

/**
 * @brief Decompresses one raw-block-format LZ4 block.
 * @param expected Exact decompressed size from the VTU block header. Passing it
 *        as the output capacity is what makes `LZ4_decompress_safe` bounded --
 *        a corrupt block cannot overrun the buffer.
 * @throws ReadError if lz4 reports an error.
 */
std::vector<unsigned char> lz4_decompress(const unsigned char* pSrc, std::size_t n,
                                          std::size_t expected) {
    std::vector<unsigned char> out(expected);
    const int written = LZ4_decompress_safe(reinterpret_cast<const char*>(pSrc),
                                            reinterpret_cast<char*>(out.data()),
                                            static_cast<int>(n), static_cast<int>(expected));
    if (written < 0)
        throw ReadError("lz4 decompression failed");
    out.resize(static_cast<std::size_t>(written));
    return out;
}
#endif  // MESHIOPLUSPLUS_HAS_LZ4

#ifdef MESHIOPLUSPLUS_HAS_LZMA
/**
 * @brief Compresses one block as an .xz stream (preset 6, CRC64), which is what
 * `vtkLZMADataCompressor` emits and Python's `lzma.compress` reads.
 * @throws WriteError if liblzma reports an error.
 */
std::vector<unsigned char> lzma_compress_block(const unsigned char* pSrc, std::size_t n) {
    std::vector<unsigned char> out(lzma_stream_buffer_bound(n));
    std::size_t out_pos = 0;
    const lzma_ret rc = lzma_easy_buffer_encode(6, LZMA_CHECK_CRC64, nullptr, pSrc, n, out.data(),
                                                &out_pos, out.size());
    if (rc != LZMA_OK)
        throw WriteError("lzma compression failed (liblzma code " + std::to_string(rc) + ")");
    out.resize(out_pos);
    return out;
}

/**
 * @brief Decompresses one .xz block into exactly the size its VTU header gives.
 * @throws ReadError if the stream is corrupt, or does not fill @p expected.
 */
std::vector<unsigned char> lzma_decompress(const unsigned char* pSrc, std::size_t n,
                                           std::size_t expected) {
    std::vector<unsigned char> out(expected);
    std::uint64_t memlimit = UINT64_MAX;
    std::size_t in_pos = 0, out_pos = 0;
    const lzma_ret rc = lzma_stream_buffer_decode(&memlimit, 0, nullptr, pSrc, &in_pos, n,
                                                  out.data(), &out_pos, out.size());
    if (rc != LZMA_OK)
        throw ReadError("lzma decompression failed (liblzma code " + std::to_string(rc) + ")");
    out.resize(out_pos);
    return out;
}
#endif  // MESHIOPLUSPLUS_HAS_LZMA

bool vtk_codec_available(VtkCodec codec) {
    switch (codec) {
        // NOLINTNEXTLINE(bugprone-branch-clone): one build option each
        case VtkCodec::None:
            return true;
        case VtkCodec::Zlib:
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
            return true;
#else
            return false;
#endif
        // NOLINTNEXTLINE(bugprone-branch-clone): one build option each
        case VtkCodec::LZ4:
#ifdef MESHIOPLUSPLUS_HAS_LZ4
            return true;
#else
            return false;
#endif
        case VtkCodec::ZSTD:
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
            return true;
#else
            return false;
#endif
        case VtkCodec::LZMA:
#ifdef MESHIOPLUSPLUS_HAS_LZMA
            return true;
#else
            return false;
#endif
        default:
            return false;
    }
}

std::string vtk_codec_build_option(VtkCodec codec) {
    switch (codec) {
        case VtkCodec::Zlib:
            return "MESHIOPLUSPLUS_WITH_ZLIB=ON";
        case VtkCodec::LZ4:
            return "MESHIOPLUSPLUS_WITH_LZ4=ON";
        case VtkCodec::ZSTD:
            return "MESHIOPLUSPLUS_WITH_ZSTD=ON";
        case VtkCodec::LZMA:
            return "MESHIOPLUSPLUS_WITH_LZMA=ON";
        default:
            return "";
    }
}

std::string vtk_codec_missing_message(VtkCodec codec, bool for_write) {
    const std::string what = for_write ? "compression" : "decompression";
    return "VTK XML " + std::string(vtk_codec_name(codec)) + " " + what +
           " requires a build with -D" + vtk_codec_build_option(codec);
}

void vtk_codec_require_read(VtkCodec codec) {
    if (!vtk_codec_available(codec))
        throw ReadError(vtk_codec_missing_message(codec, /*for_write=*/false));
}

void vtk_codec_require_write(VtkCodec codec) {
    if (!vtk_codec_available(codec))
        throw WriteError(vtk_codec_missing_message(codec, /*for_write=*/true));
}

std::vector<unsigned char> vtk_codec_compress_block(VtkCodec codec, const unsigned char* pSrc,
                                                    std::size_t n) {
    switch (codec) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        case VtkCodec::Zlib:
            return zlib_compress_block(pSrc, n);
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
        case VtkCodec::ZSTD:
            return zstd_compress_block(pSrc, n);
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZ4
        case VtkCodec::LZ4:
            return lz4_compress_block(pSrc, n);
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZMA
        case VtkCodec::LZMA:
            return lzma_compress_block(pSrc, n);
#endif
        case VtkCodec::None:
        default:
            break;
    }
    (void)pSrc;
    (void)n;
    throw WriteError(vtk_codec_missing_message(codec, /*for_write=*/true));
}

std::vector<unsigned char> vtk_codec_decompress_block(VtkCodec codec, const unsigned char* pSrc,
                                                      std::size_t n, std::size_t expected) {
    // The expected size comes from the file's block header and sizes the
    // output buffer. No codec expands a block by more than about 2^16 (zlib's
    // ceiling is ~1032:1), so a larger claim is corruption, not an allocation.
    if (expected > (std::size_t{1} << 16) * (n + 1) + (std::size_t{1} << 20))
        throw ReadError("VTK compressed block declares an implausible decompressed size");
    switch (codec) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        case VtkCodec::Zlib:
            return zlib_decompress(pSrc, n, expected);
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
        case VtkCodec::ZSTD:
            return zstd_decompress(pSrc, n, expected);
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZ4
        case VtkCodec::LZ4:
            return lz4_decompress(pSrc, n, expected);
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZMA
        case VtkCodec::LZMA:
            return lzma_decompress(pSrc, n, expected);
#endif
        case VtkCodec::None:
        default:
            break;
    }
    (void)pSrc;
    (void)n;
    (void)expected;
    throw ReadError(vtk_codec_missing_message(codec, /*for_write=*/false));
}

/// The size of the last block a compressed array's header gives. VTK writes 0 when the
/// data fill it, its "no partial block" (so an array of exactly 32768 bytes does).
std::uint64_t vtub_last_block(std::uint64_t Declared, std::uint64_t MaxBlock) {
    return Declared == 0 ? MaxBlock : Declared;
}

std::uint64_t read_uint_le(const unsigned char* pP, std::size_t isz) {
    std::uint64_t v = 0;
    for (std::size_t i = 0; i < isz; ++i)
        v |= static_cast<std::uint64_t>(pP[i]) << (8 * i);
    return v;
}

namespace {

/// A block-header item of `Hsz` bytes in this machine's byte order, which is also the
/// payload's: a file of the other order is decoded by `vtu_read_data_array`.
std::uint64_t vtub_get(const unsigned char* pP, std::size_t Hsz) {
    if constexpr (std::endian::native == std::endian::little) {
        return read_uint_le(pP, Hsz);
    } else {
        std::uint64_t v = 0;
        for (std::size_t i = 0; i < Hsz; ++i)
            v = (v << 8) | pP[i];
        return v;
    }
}

}  // namespace

std::vector<unsigned char> vtu_decode_uncompressed(const char* pText, std::size_t len,
                                                   std::size_t hsz) {
    // One stream, or (VTK) a separately padded header chunk: see
    // vtub_uncompressed_ndarray, which this matches.
    const std::size_t head_chars = ((hsz + 2) / 3) * 4;
    if (hsz % 3 != 0 && len > head_chars && pText[head_chars - 1] == '=') {
        const std::vector<unsigned char> head = b64decode(pText, head_chars);
        if (head.size() < hsz)
            throw ReadError("VTU binary data too short");
        const std::uint64_t total = vtub_get(head.data(), hsz);
        std::vector<unsigned char> body = b64decode(pText + head_chars, len - head_chars);
        if (body.size() < total)
            throw ReadError("VTU binary data truncated");
        body.resize(static_cast<std::size_t>(total));
        return body;
    }
    std::vector<unsigned char> all = b64decode(pText, len);
    if (all.size() < hsz)
        throw ReadError("VTU binary data too short");
    std::uint64_t total = vtub_get(all.data(), hsz);
    if (all.size() < hsz + total)
        throw ReadError("VTU binary data truncated");
    // the type names the byte element
    // NOLINTNEXTLINE(modernize-return-braced-init-list)
    return std::vector<unsigned char>(
        all.begin() + static_cast<std::int64_t>(hsz),
        all.begin() + static_cast<std::int64_t>(hsz) + static_cast<std::int64_t>(total));
}

namespace {

/**
 * The compressed blocks of an inline "binary" array whose block header takes
 * @p NumHeaderBytes bytes (@p NumHeaderChars base64 characters when encoded on
 * its own). VTK encodes the header and the blocks as two separately padded
 * chunks; other writers (GiD's VTU export, issue #229) encode them as one
 * stream. The two differ only when the header is not a whole number of base64
 * groups: then a separate header chunk ends in '=', and a joint one does not.
 */
std::vector<unsigned char> vtub_block_data(const char* pText, std::size_t len,
                                           std::size_t NumHeaderBytes, std::size_t NumHeaderChars) {
    // A text that ends with the header chunk is one stream either way.
    const bool joint =
        NumHeaderBytes % 3 != 0 && (len == NumHeaderChars || pText[NumHeaderChars - 1] != '=');
    if (!joint)
        return b64decode(pText + NumHeaderChars, len - NumHeaderChars);
    std::vector<unsigned char> all = b64decode(pText, len);
    if (all.size() < NumHeaderBytes)
        throw ReadError("VTU compressed-block header truncated");
    all.erase(all.begin(), all.begin() + static_cast<std::ptrdiff_t>(NumHeaderBytes));
    return all;
}

}  // namespace

std::vector<unsigned char> vtu_decode_blocks(const char* pText, std::size_t len, std::size_t hsz,
                                             VtkCodec codec) {
    // Every codec is checked here rather than at the per-block call so an
    // absent one is reported before any work is done -- and as a ReadError,
    // never a link error, which is what keeps the Python fallback reachable.
    vtk_codec_require_read(codec);

    std::size_t first_chars = ((hsz + 2) / 3) * 4;
    if (len < first_chars)
        throw ReadError("VTU compressed-block header too short");
    std::vector<unsigned char> hb = b64decode(pText, first_chars);
    if (hb.size() < hsz)
        throw ReadError("VTU compressed-block header too short");
    std::uint64_t num_blocks = vtub_get(hb.data(), hsz);
    // Every block has an hsz-byte size in the header, so the count is bounded
    // by the text (and the header size below cannot wrap).
    if (num_blocks > len / hsz)
        throw ReadError("VTU compressed-block header declares more blocks than it holds");

    std::size_t num_header_bytes = hsz * (3 + static_cast<std::size_t>(num_blocks));
    std::size_t num_header_chars = ((num_header_bytes + 2) / 3) * 4;
    if (len < num_header_chars)
        throw ReadError("VTU compressed-block header truncated");
    std::vector<unsigned char> header = b64decode(pText, num_header_chars);
    if (header.size() < num_header_bytes)
        throw ReadError("VTU compressed-block header truncated");

    std::uint64_t max_block = vtub_get(header.data() + hsz, hsz);
    std::uint64_t last_block = vtub_last_block(vtub_get(header.data() + 2 * hsz, hsz), max_block);
    std::vector<std::uint64_t> comp_sizes(num_blocks);
    for (std::uint64_t k = 0; k < num_blocks; ++k)
        comp_sizes[k] = vtub_get(header.data() + (3 + k) * hsz, hsz);

    std::vector<unsigned char> blockdata =
        vtub_block_data(pText, len, num_header_bytes, num_header_chars);

    // Input offsets are a (cheap, sequential) prefix sum of comp_sizes; the
    // output offset of block k is k*max_block per the VTU block scheme -> the
    // per-block inflate runs in parallel into a pre-sized buffer.
    std::vector<std::size_t> in_off(static_cast<std::size_t>(num_blocks) + 1, 0);
    for (std::uint64_t k = 0; k < num_blocks; ++k) {
        const std::size_t at = in_off[static_cast<std::size_t>(k)];
        if (comp_sizes[k] > blockdata.size() - at)  // not at + size: that can wrap
            throw ReadError("VTU compressed blocks are larger than the data that follows");
        in_off[static_cast<std::size_t>(k) + 1] = at + static_cast<std::size_t>(comp_sizes[k]);
    }

    // No codec expands a block by more than about 2^16 (zlib's ceiling is
    // ~1032:1); a header claiming more is corrupt, and would size `out`.
    const std::uint64_t ceiling = (std::uint64_t{1} << 16) * (blockdata.size() + 1) + (1u << 20);
    if (num_blocks && (max_block > ceiling || last_block > ceiling ||
                       (num_blocks - 1) > ceiling / std::max<std::uint64_t>(max_block, 1)))
        throw ReadError("VTU compressed-block header declares an implausible size");
    const std::size_t total = num_blocks ? static_cast<std::size_t>(num_blocks - 1) *
                                                   static_cast<std::size_t>(max_block) +
                                               static_cast<std::size_t>(last_block)
                                         : 0;
    if (total > ceiling)
        throw ReadError("VTU compressed-block header declares an implausible size");
    check_expansion(total, blockdata.size(), "a VTK compressed array");
    std::vector<unsigned char> out(total);
    parallel_for(
        static_cast<std::size_t>(num_blocks),
        [&](std::size_t k) {
            std::size_t expected = (k + 1 == num_blocks) ? static_cast<std::size_t>(last_block)
                                                         : static_cast<std::size_t>(max_block);
            auto dec =
                vtk_codec_decompress_block(codec, blockdata.data() + in_off[k],
                                           static_cast<std::size_t>(comp_sizes[k]), expected);
            std::memcpy(out.data() + k * static_cast<std::size_t>(max_block), dec.data(),
                        std::min(dec.size(), expected));
        },
        /*grain=*/1);  // each block is 32 KB of inflate work
    return out;
}

namespace {

// b64encode of the concatenation `pHead[0..nHead) + pData[0..n)` without
// building it: the byte stream is read in place, groups wholly inside the data
// straight from it (the uncompressed DataArray's header and payload are one
// base64 unit). The same text as encoding the concatenation.
std::string vtub_b64encode_pair(const unsigned char* pHead, std::size_t nHead,
                                const unsigned char* pData, std::size_t n) {
    const char* tbl = b64_table();
    const std::size_t len = nHead + n;
    const auto at = [&](std::size_t i) -> unsigned {
        return i < nHead ? pHead[i] : pData[i - nHead];
    };
    const std::size_t ngroups = len / 3;
    std::string out(((len + 2) / 3) * 4, '\0');
    parallel_for(ngroups, [&](std::size_t g) {
        const std::size_t i = g * 3;
        unsigned v = 0;
        if (i >= nHead) {
            const unsigned char* d = pData + (i - nHead);
            v = (unsigned(d[0]) << 16) | (unsigned(d[1]) << 8) | unsigned(d[2]);
        } else {
            v = (at(i) << 16) | (at(i + 1) << 8) | at(i + 2);
        }
        char* o = out.data() + g * 4;
        o[0] = tbl[(v >> 18) & 63];
        o[1] = tbl[(v >> 12) & 63];
        o[2] = tbl[(v >> 6) & 63];
        o[3] = tbl[v & 63];
    });
    const std::size_t i = ngroups * 3;
    if (i < len) {  // trailing 1- or 2-byte group with '=' padding
        const bool two = (i + 1 < len);
        unsigned v = at(i) << 16;
        if (two)
            v |= at(i + 1) << 8;
        char* o = out.data() + ngroups * 4;
        o[0] = tbl[(v >> 18) & 63];
        o[1] = tbl[(v >> 12) & 63];
        o[2] = two ? tbl[(v >> 6) & 63] : '=';
        o[3] = '=';
    }
    return out;
}

}  // namespace

std::string vtu_encode_binary(const unsigned char* pData, std::size_t nbytes, VtkCodec codec) {
    return vtu_encode_binary(pData, nbytes, codec, 4);
}

std::size_t vtu_header_bytes_for(std::uint64_t maxArrayBytes) {
    return maxArrayBytes > std::numeric_limits<std::uint32_t>::max() ? 8 : 4;
}

namespace {

// One header item of `Hsz` bytes, in the byte order of the payload. A size that does not fit is
// refused: a UInt32 header silently truncated a 4 GiB array's byte count.
void vtub_put(std::vector<unsigned char>& rOut, std::uint64_t Value, std::size_t Hsz) {
    if (Hsz == 4 && Value > std::numeric_limits<std::uint32_t>::max())
        throw WriteError("VTK XML: a size of " + std::to_string(Value) +
                         " does not fit a UInt32 header_type (the writer must choose UInt64)");
    for (std::size_t b = 0; b < Hsz; ++b) {
        const std::size_t place = std::endian::native == std::endian::little ? b : Hsz - 1 - b;
        rOut.push_back(static_cast<unsigned char>((Value >> (8 * place)) & 0xFF));
    }
}

// The VTK block scheme: `pData` cut into 32 KiB blocks, each compressed with
// `Codec` (in parallel), and the header -- block count, block size, last block
// size, each compressed size, as `Hsz`-byte items.
struct VtubBlocks {
    std::vector<unsigned char> mHeader;
    std::vector<std::vector<unsigned char>> mBlocks;
    std::size_t mTotal = 0;  ///< compressed bytes over every block
};

VtubBlocks vtub_compress(const unsigned char* pData, std::size_t nbytes, VtkCodec Codec,
                         std::size_t Hsz) {
    vtk_codec_require_write(Codec);
    const std::size_t max_block = 32768;
    const std::size_t num_blocks = (nbytes + max_block - 1) / max_block;
    const std::size_t last_block_size =
        num_blocks ? nbytes - (num_blocks - 1) * max_block : max_block;

    VtubBlocks out;
    // Blocks are independent -> compress in parallel into pre-sized slots.
    out.mBlocks.resize(num_blocks);
    parallel_for(
        num_blocks,
        [&](std::size_t b) {
            std::size_t off = b * max_block;
            std::size_t len = std::min<std::size_t>(max_block, nbytes - off);
            out.mBlocks[b] = vtk_codec_compress_block(Codec, pData + off, len);
        },
        /*grain=*/1);  // each block is 32 KB of deflate work

    out.mHeader.reserve((3 + num_blocks) * Hsz);
    vtub_put(out.mHeader, num_blocks, Hsz);
    vtub_put(out.mHeader, max_block, Hsz);
    vtub_put(out.mHeader, last_block_size, Hsz);
    for (const auto& b : out.mBlocks) {
        vtub_put(out.mHeader, b.size(), Hsz);
        out.mTotal += b.size();
    }
    return out;
}

void vtub_check_hsz(std::size_t Hsz) {
    if (Hsz != 4 && Hsz != 8)
        throw WriteError("VTK XML: header_type must be 4 or 8 bytes, got " + std::to_string(Hsz));
}

}  // namespace

std::string vtu_encode_binary(const unsigned char* pData, std::size_t nbytes, VtkCodec codec,
                              std::size_t hsz) {
    vtub_check_hsz(hsz);
    if (codec == VtkCodec::None) {
        std::vector<unsigned char> head;
        vtub_put(head, nbytes, hsz);  // refuses before anything is allocated
        return vtub_b64encode_pair(head.data(), head.size(), pData, nbytes);
    }
    const VtubBlocks blocks = vtub_compress(pData, nbytes, codec, hsz);
    std::string out = b64encode(blocks.mHeader.data(), blocks.mHeader.size());
    std::vector<unsigned char> concat;
    concat.reserve(blocks.mTotal);
    for (const auto& b : blocks.mBlocks)
        concat.insert(concat.end(), b.begin(), b.end());
    out += b64encode(concat.data(), concat.size());
    return out;
}

void vtu_encode_raw(const unsigned char* pData, std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                    std::vector<unsigned char>& rOut) {
    vtub_check_hsz(hsz);
    if (codec == VtkCodec::None) {
        vtub_put(rOut, nbytes, hsz);
        rOut.insert(rOut.end(), pData, pData + nbytes);
        return;
    }
    const VtubBlocks blocks = vtub_compress(pData, nbytes, codec, hsz);
    rOut.reserve(rOut.size() + blocks.mHeader.size() + blocks.mTotal);
    rOut.insert(rOut.end(), blocks.mHeader.begin(), blocks.mHeader.end());
    for (const auto& b : blocks.mBlocks)
        rOut.insert(rOut.end(), b.begin(), b.end());
}

namespace {

/// Raw bytes generated and encoded per batch by the streaming encoders: a
/// whole number of 32 KiB compression blocks, so batch and block boundaries
/// agree, and a constant, so the work split never depends on the thread count.
constexpr std::size_t kVtubBlock = kVtuBlockBytes;
constexpr std::size_t kVtubBatch = 256 * kVtubBlock;

// base64 text written to a stream in pieces: the bytes `Put` in any number of
// calls encode exactly as their concatenation would through `b64encode` (up
// to two bytes wait in `mCarry` for the rest of their group).
class VtubB64Writer {
public:
    explicit VtubB64Writer(std::ostream& rOs) : mrOs(rOs) {}

    void Put(const unsigned char* pData, std::size_t N) {
        if (mNCarry) {  // finish the group the previous piece started
            while (mNCarry < 3 && N) {
                mCarry[mNCarry++] = *pData++;
                --N;
            }
            if (mNCarry < 3)
                return;
            char o[4];
            vtub_b64_groups(mCarry, 1, o);
            mrOs.write(o, 4);
            mNCarry = 0;
        }
        const std::size_t ngroups = N / 3;
        if (ngroups) {
            mText.resize(ngroups * 4);
            vtub_b64_groups(pData, ngroups, mText.data());
            mrOs.write(mText.data(), static_cast<std::streamsize>(mText.size()));
        }
        for (std::size_t i = ngroups * 3; i < N; ++i)
            mCarry[mNCarry++] = pData[i];
    }

    /// Writes the padded trailing group, if any.
    void Finish() {
        if (!mNCarry)
            return;
        char o[4];
        vtub_b64_tail(mCarry, mNCarry, o);
        mrOs.write(o, 4);
        mNCarry = 0;
    }

private:
    std::ostream& mrOs;
    unsigned char mCarry[3] = {0, 0, 0};
    std::size_t mNCarry = 0;
    std::string mText;
};

// vtub_compress over generated bytes: the payload is filled a batch at a time
// and its blocks compressed (in parallel) into one contiguous buffer, so only
// the compressed bytes are ever held. `rSizes` gets each block's compressed
// size; `rHeader` the block header vtub_compress builds.
void vtub_compress_stream(std::size_t nbytes, VtkCodec Codec, std::size_t Hsz, const VtuFill& rFill,
                          std::vector<unsigned char>& rHeader, std::vector<unsigned char>& rOut) {
    vtk_codec_require_write(Codec);
    std::vector<std::size_t> sizes;
    sizes.reserve((nbytes + kVtubBlock - 1) / kVtubBlock);
    std::vector<unsigned char> raw(std::min(nbytes, kVtubBatch));
    for (std::size_t lo = 0; lo < nbytes; lo += kVtubBatch) {
        const std::size_t n = std::min(kVtubBatch, nbytes - lo);
        rFill(lo, n, raw.data());
        vtu_compress_blocks(raw.data(), n, Codec, sizes, rOut);
    }
    vtu_put_blocks_header(nbytes, sizes, Hsz, rHeader);
}

}  // namespace

void vtu_compress_blocks(const unsigned char* pData, std::size_t N, VtkCodec Codec,
                         std::vector<std::size_t>& rSizes, std::vector<unsigned char>& rOut) {
    const std::size_t nb = (N + kVtuBlockBytes - 1) / kVtuBlockBytes;
    std::vector<std::vector<unsigned char>> blocks(nb);
    parallel_for(
        nb,
        [&](std::size_t b) {
            const std::size_t off = b * kVtuBlockBytes;
            blocks[b] =
                vtk_codec_compress_block(Codec, pData + off, std::min(kVtuBlockBytes, N - off));
        },
        /*grain=*/1);  // each block is 32 KB of deflate work
    for (std::vector<unsigned char>& r_block : blocks) {
        rOut.insert(rOut.end(), r_block.begin(), r_block.end());
        rSizes.push_back(r_block.size());
        std::vector<unsigned char>().swap(r_block);
    }
}

void vtu_put_blocks_header(std::size_t nbytes, const std::vector<std::size_t>& rSizes,
                           std::size_t hsz, std::vector<unsigned char>& rOut) {
    const std::size_t nb = rSizes.size();
    rOut.reserve(rOut.size() + (3 + nb) * hsz);
    vtub_put(rOut, nb, hsz);
    vtub_put(rOut, kVtuBlockBytes, hsz);
    vtub_put(rOut, nb ? nbytes - (nb - 1) * kVtuBlockBytes : kVtuBlockBytes, hsz);
    for (const std::size_t sz : rSizes)
        vtub_put(rOut, sz, hsz);
}

void vtu_put_size_header(std::size_t nbytes, std::size_t hsz, std::vector<unsigned char>& rOut) {
    vtub_put(rOut, nbytes, hsz);
}

void vtu_write_binary_stream(std::ostream& rOs, std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                             const VtuFill& rFill) {
    vtub_check_hsz(hsz);
    if (codec == VtkCodec::None) {
        // One base64 unit: the size header, then the payload batch by batch.
        std::vector<unsigned char> head;
        vtub_put(head, nbytes, hsz);  // refuses before anything is written
        std::vector<unsigned char> raw(std::min(nbytes, kVtubBatch));
        VtubB64Writer b64(rOs);
        b64.Put(head.data(), head.size());
        for (std::size_t lo = 0; lo < nbytes; lo += kVtubBatch) {
            const std::size_t n = std::min(kVtubBatch, nbytes - lo);
            rFill(lo, n, raw.data());
            b64.Put(raw.data(), n);
        }
        b64.Finish();
        return;
    }
    // Two units, as vtu_encode_binary writes them: the block header, then the
    // concatenated compressed blocks.
    std::vector<unsigned char> header, compressed;
    vtub_compress_stream(nbytes, codec, hsz, rFill, header, compressed);
    VtubB64Writer head(rOs);
    head.Put(header.data(), header.size());
    head.Finish();
    VtubB64Writer body(rOs);
    body.Put(compressed.data(), compressed.size());
    body.Finish();
}

void vtu_encode_raw_stream(std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                           const VtuFill& rFill, std::vector<unsigned char>& rOut) {
    vtub_check_hsz(hsz);
    if (codec == VtkCodec::None) {
        vtub_put(rOut, nbytes, hsz);
        const std::size_t at = rOut.size();
        rOut.resize(at + nbytes);
        for (std::size_t lo = 0; lo < nbytes; lo += kVtubBatch)
            rFill(lo, std::min(kVtubBatch, nbytes - lo), rOut.data() + at + lo);
        return;
    }
    std::vector<unsigned char> header, compressed;
    vtub_compress_stream(nbytes, codec, hsz, rFill, header, compressed);
    rOut.reserve(rOut.size() + header.size() + compressed.size());
    rOut.insert(rOut.end(), header.begin(), header.end());
    rOut.insert(rOut.end(), compressed.begin(), compressed.end());
}

namespace {

// Decompresses one block into `pDst` (capacity `Expected`, the size the VTU
// block header gives), with the same checks and messages as
// vtk_codec_decompress_block; returns the bytes written.
[[maybe_unused]] std::size_t vtub_decompress_into(VtkCodec codec, const unsigned char* pSrc,
                                                  std::size_t n, unsigned char* pDst,
                                                  std::size_t Expected) {
    if (Expected > (std::size_t{1} << 16) * (n + 1) + (std::size_t{1} << 20))
        throw ReadError("VTK compressed block declares an implausible decompressed size");
    switch (codec) {
#ifdef MESHIOPLUSPLUS_HAS_ZLIB
        case VtkCodec::Zlib: {
            uLongf dest_len = static_cast<uLongf>(Expected);
            if (uncompress(pDst, &dest_len, pSrc, static_cast<uLong>(n)) != Z_OK)
                throw ReadError("zlib decompression failed");
            return static_cast<std::size_t>(dest_len);
        }
#endif
#ifdef MESHIOPLUSPLUS_HAS_ZSTD
        case VtkCodec::ZSTD: {
            const std::size_t written = ZSTD_decompress(pDst, Expected, pSrc, n);
            if (ZSTD_isError(written))
                throw ReadError(std::string("zstd decompression failed: ") +
                                ZSTD_getErrorName(written));
            return written;
        }
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZ4
        case VtkCodec::LZ4: {
            const int written = LZ4_decompress_safe(
                reinterpret_cast<const char*>(pSrc), reinterpret_cast<char*>(pDst),
                static_cast<int>(n), static_cast<int>(Expected));
            if (written < 0)
                throw ReadError("lz4 decompression failed");
            return static_cast<std::size_t>(written);
        }
#endif
#ifdef MESHIOPLUSPLUS_HAS_LZMA
        case VtkCodec::LZMA: {
            const std::vector<unsigned char> dec = lzma_decompress(pSrc, n, Expected);
            std::copy(dec.begin(), dec.end(), pDst);
            return dec.size();
        }
#endif
        case VtkCodec::None:
        default:
            break;
    }
    (void)pSrc;
    (void)n;
    (void)pDst;
    throw ReadError(vtk_codec_missing_message(codec, /*for_write=*/false));
}

// The payload of an uncompressed DataArray, straight into a fresh array:
// vtu_decode_uncompressed's checks, without its two intermediate buffers.
NDArray vtub_uncompressed_ndarray(const char* pText, std::size_t len, std::size_t hsz, DType dt) {
    // The size header and the payload may be one base64 stream, or (VTK's own
    // writer) two separately padded chunks: then the header's chunk ends in '='
    // and the payload starts after it (issue #229). hsz (4 or 8) is never a
    // whole number of base64 groups, so a joint header chunk has no '=' unless
    // the whole array ends there -- one stream either way.
    const std::size_t head_chars = ((hsz + 2) / 3) * 4;
    const bool separate = hsz % 3 != 0 && len > head_chars && pText[head_chars - 1] == '=';
    const VtubB64 head_stream(pText, separate ? head_chars : len);
    if (head_stream.Size() < hsz)
        throw ReadError("VTU binary data too short");
    unsigned char head[8] = {0};
    head_stream.Decode(0, hsz, head);
    const std::uint64_t total = vtub_get(head, hsz);
    const std::size_t skip = separate ? 0 : hsz;
    const VtubB64 body = separate ? VtubB64(pText + head_chars, len - head_chars) : head_stream;
    if (total > body.Size() - skip)
        throw ReadError("VTU binary data truncated");
    const std::size_t isz = dtype_size(dt);
    const std::size_t n = isz ? static_cast<std::size_t>(total) / isz : 0;
    NDArray a = NDArray::Uninit(dt, {n});
    if (n)
        body.Decode(skip, skip + n * isz, reinterpret_cast<unsigned char*>(a.Data()));
    return a;
}

}  // namespace

NDArray vtu_decode_ndarray(const char* pText, std::size_t len, std::size_t hsz, VtkCodec codec,
                           DType dt) {
    if (codec == VtkCodec::None)
        return vtub_uncompressed_ndarray(pText, len, hsz, dt);

    // vtu_decode_blocks, decompressing each block straight into the array.
    vtk_codec_require_read(codec);
#if defined(MESHIOPLUSPLUS_HAS_ZLIB) || defined(MESHIOPLUSPLUS_HAS_ZSTD) || \
    defined(MESHIOPLUSPLUS_HAS_LZ4) || defined(MESHIOPLUSPLUS_HAS_LZMA)
    const std::size_t first_chars = ((hsz + 2) / 3) * 4;
    if (len < first_chars)
        throw ReadError("VTU compressed-block header too short");
    const std::vector<unsigned char> hb = b64decode(pText, first_chars);
    if (hb.size() < hsz)
        throw ReadError("VTU compressed-block header too short");
    const std::uint64_t num_blocks = vtub_get(hb.data(), hsz);
    if (num_blocks > len / hsz)
        throw ReadError("VTU compressed-block header declares more blocks than it holds");
    const std::size_t num_header_bytes = hsz * (3 + static_cast<std::size_t>(num_blocks));
    const std::size_t num_header_chars = ((num_header_bytes + 2) / 3) * 4;
    if (len < num_header_chars)
        throw ReadError("VTU compressed-block header truncated");
    const std::vector<unsigned char> header = b64decode(pText, num_header_chars);
    if (header.size() < num_header_bytes)
        throw ReadError("VTU compressed-block header truncated");
    const std::uint64_t max_block = vtub_get(header.data() + hsz, hsz);
    const std::uint64_t last_block =
        vtub_last_block(vtub_get(header.data() + 2 * hsz, hsz), max_block);
    std::vector<std::uint64_t> comp_sizes(num_blocks);
    for (std::uint64_t k = 0; k < num_blocks; ++k)
        comp_sizes[k] = vtub_get(header.data() + (3 + k) * hsz, hsz);
    const std::vector<unsigned char> blockdata =
        vtub_block_data(pText, len, num_header_bytes, num_header_chars);
    std::vector<std::size_t> in_off(static_cast<std::size_t>(num_blocks) + 1, 0);
    for (std::uint64_t k = 0; k < num_blocks; ++k) {
        const std::size_t at = in_off[static_cast<std::size_t>(k)];
        if (comp_sizes[k] > blockdata.size() - at)
            throw ReadError("VTU compressed blocks are larger than the data that follows");
        in_off[static_cast<std::size_t>(k) + 1] = at + static_cast<std::size_t>(comp_sizes[k]);
    }
    const std::uint64_t ceiling = (std::uint64_t{1} << 16) * (blockdata.size() + 1) + (1u << 20);
    if (num_blocks && (max_block > ceiling || last_block > ceiling ||
                       (num_blocks - 1) > ceiling / std::max<std::uint64_t>(max_block, 1)))
        throw ReadError("VTU compressed-block header declares an implausible size");
    const std::size_t total = num_blocks ? static_cast<std::size_t>(num_blocks - 1) *
                                                   static_cast<std::size_t>(max_block) +
                                               static_cast<std::size_t>(last_block)
                                         : 0;
    if (total > ceiling)
        throw ReadError("VTU compressed-block header declares an implausible size");
    check_expansion(total, blockdata.size(), "a VTK compressed array");
    const std::size_t isz = dtype_size(dt);
    const std::size_t n = isz ? total / isz : 0;
    // A payload that is not a whole number of elements (a malformed file) keeps
    // the buffered path, whose last element is simply dropped.
    if (isz == 0 || total % isz != 0) {
        const std::vector<unsigned char> bytes = vtu_decode_blocks(pText, len, hsz, codec);
        NDArray a(dt, {n});
        if (n)
            std::memcpy(a.Data(), bytes.data(), n * isz);
        return a;
    }
    NDArray a = NDArray::Uninit(dt, {n});
    unsigned char* dst = reinterpret_cast<unsigned char*>(a.Data());
    parallel_for(
        static_cast<std::size_t>(num_blocks),
        [&](std::size_t k) {
            const std::size_t expected = (k + 1 == num_blocks)
                                             ? static_cast<std::size_t>(last_block)
                                             : static_cast<std::size_t>(max_block);
            unsigned char* out = dst + k * static_cast<std::size_t>(max_block);
            const std::size_t written =
                vtub_decompress_into(codec, blockdata.data() + in_off[k],
                                     static_cast<std::size_t>(comp_sizes[k]), out, expected);
            // A short block leaves the rest zero, as the zero-filled buffer did.
            if (written < expected)
                std::memset(out + written, 0, expected - written);
        },
        /*grain=*/1);
    return a;
#else
    throw ReadError(vtk_codec_missing_message(codec, /*for_write=*/false));
#endif
}

}  // namespace meshioplusplus::detail
