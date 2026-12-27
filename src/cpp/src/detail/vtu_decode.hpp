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
 * @file detail/vtu_decode.hpp
 * @brief A VTK XML "binary" DataArray decoded straight into its array.
 *
 * A **core-private** header (the `slot_runs.hpp` precedent): no installed
 * header names it, and it adds nothing to the API or the ABI; the exported
 * `vtu_decode_uncompressed`/`vtu_decode_blocks`/`vtu_parse_binary` keep their
 * signatures and results.
 *
 * The readers stripped the element text into a copy, decoded its base64 into
 * one buffer (and, uncompressed, copied the payload out of it), or
 * decompressed every block into a buffer of its own and copied it on, and
 * then zero-filled an array and copied the bytes in once more. Here the text
 * is a view of the document's own characters, the base64 stream decodes any
 * byte window straight to a destination (`VtubB64`), and every compressed
 * block decompresses into its place in an uninitialised array. Roadmap §3,
 * "The VTU binary read copies each payload five or six times".
 */

// System includes
#include <cctype>
#include <cstddef>
#include <cstring>
#include <functional>
#include <ostream>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/ndarray.hpp"

namespace meshioplusplus {
namespace detail {

/**
 * @brief A base64 text, its valid characters counted once per fixed chunk:
 * `Decode` then writes any byte window of the decoded stream straight to a
 * destination, the chunks that overlap it in parallel. Characters outside the
 * alphabet (padding, whitespace, line breaks) are skipped, as `b64decode`
 * skips them.
 */
class VtubB64 {
public:
    VtubB64(const char* pS, std::size_t len);

    /// Decoded bytes in the whole stream.
    std::size_t Size() const { return mSize; }

    /// Writes the decoded bytes [Lo, Hi) (clamped to `Size()`) to pOut[0 ..).
    void Decode(std::size_t Lo, std::size_t Hi, unsigned char* pOut) const;

private:
    const char* mpS;
    std::size_t mLen;
    std::vector<std::size_t> mValid;  ///< valid characters before each chunk
    std::size_t mSize = 0;
};

/**
 * @brief `vtu_parse_binary`'s result -- the DataArray's payload as `dt`
 * elements, a trailing partial element dropped -- decoded in place, with the
 * checks and messages of `vtu_decode_uncompressed`/`vtu_decode_blocks`.
 */
NDArray vtu_decode_ndarray(const char* pText, std::size_t len, std::size_t hsz, VtkCodec codec,
                           DType dt);

/**
 * @brief Appends to @p rOut what `vtu_encode_binary` base64-encodes, as raw
 * bytes: the `hsz`-byte size header and the payload, or with @p codec the
 * block header and the compressed blocks -- one array of a raw
 * `<AppendedData>` section.
 */
void vtu_encode_raw(const unsigned char* pData, std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                    std::vector<unsigned char>& rOut);

/**
 * @brief Writes the bytes [Offset, Offset + N) of an array's raw payload to
 * pDst[0 .. N). The streaming encoders below call it in fixed batches, so a
 * writer can generate an array (a padded point array, a VTK connectivity
 * stream) a window at a time instead of materialising it.
 */
using VtuFill = std::function<void(std::size_t Offset, std::size_t N, unsigned char* pDst)>;

/**
 * @brief Writes to @p rOs the text `vtu_encode_binary` returns for the
 * @p nbytes bytes that @p rFill produces, without holding them, their blocks
 * or their base64 text: the payload is generated and encoded a fixed batch at
 * a time, and with @p codec only the compressed blocks are kept (the block
 * header, which comes first, needs every compressed size). Byte-identical to
 * `os << vtu_encode_binary(...)`. Roadmap §6.1 (doc/spikes.md).
 */
void vtu_write_binary_stream(std::ostream& rOs, std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                             const VtuFill& rFill);

/// `vtu_write_binary_stream` over bytes already in memory: what
/// `os << vtu_encode_binary(pData, ...)` writes, without the compressed
/// blocks' copies or the whole base64 string.
inline void vtu_write_binary_bytes(std::ostream& rOs, const unsigned char* pData,
                                   std::size_t nbytes, VtkCodec codec, std::size_t hsz) {
    vtu_write_binary_stream(rOs, nbytes, codec, hsz,
                            [pData](std::size_t Off, std::size_t N, unsigned char* pDst) {
                                std::memcpy(pDst, pData + Off, N);
                            });
}

/// `vtu_encode_raw` over the bytes @p rFill produces, generated a batch at a
/// time straight into @p rOut (or, with @p codec, compressed from the batch).
void vtu_encode_raw_stream(std::size_t nbytes, VtkCodec codec, std::size_t hsz,
                           const VtuFill& rFill, std::vector<unsigned char>& rOut);

/// Uncompressed bytes per block of a compressed VTK XML array.
inline constexpr std::size_t kVtuBlockBytes = 32768;

/// The @p N bytes at @p pData cut into blocks (the last one may be short), each
/// compressed (in parallel) and appended to @p rOut, its size to @p rSizes.
void vtu_compress_blocks(const unsigned char* pData, std::size_t N, VtkCodec Codec,
                         std::vector<std::size_t>& rSizes, std::vector<unsigned char>& rOut);

/// The header in front of the compressed blocks of an array of @p nbytes:
/// block count, block size, last block size, each compressed size.
void vtu_put_blocks_header(std::size_t nbytes, const std::vector<std::size_t>& rSizes,
                           std::size_t hsz, std::vector<unsigned char>& rOut);

/// The header in front of an uncompressed array: its size in bytes.
void vtu_put_size_header(std::size_t nbytes, std::size_t hsz, std::vector<unsigned char>& rOut);

/// `vtu_parse_binary(vtu_strip(...), ...)` over a view of the element's text.
inline NDArray vtu_decode_bin_view(std::string_view Text, DType dt, VtkCodec codec,
                                   std::size_t hsz) {
    return vtu_decode_ndarray(Text.data(), Text.size(), hsz, codec, dt);
}

/// `vtu_strip` as a view of @p pS itself, with no copy.
inline std::string_view vtu_strip_view(const char* pS) {
    std::string_view t = pS ? std::string_view(pS) : std::string_view();
    std::size_t b = 0, e = t.size();
    while (b < e && std::isspace(static_cast<unsigned char>(t[b])))
        ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(t[e - 1])))
        --e;
    return t.substr(b, e - b);
}

}  // namespace detail
}  // namespace meshioplusplus
