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
#include <iterator>
#include <array>
#include <atomic>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <unordered_set>
#include <ostream>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/types.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/types.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/append_series.hpp"
#include "../detail/chunked_parse.hpp"
#include "../detail/flat_id_map.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/integration_points.hpp"
#include "../detail/mesh_clone_block.hpp"
#include "../detail/text_utils.hpp"

namespace meshioplusplus {

namespace {

// ---- type maps (subset; ported from gmsh/common.py) --------------------------
const std::unordered_map<int, std::string>& gmsh_to_meshio_type() {
    static const std::unordered_map<int, std::string> m = {
        {1, "line"},          {2, "triangle"},      {3, "quad"},           {4, "tetra"},
        {5, "hexahedron"},    {6, "wedge"},         {7, "pyramid"},        {8, "line3"},
        {9, "triangle6"},     {10, "quad9"},        {11, "tetra10"},       {12, "hexahedron27"},
        {13, "wedge18"},      {14, "pyramid14"},    {15, "vertex"},        {16, "quad8"},
        {17, "hexahedron20"}, {18, "wedge15"},      {19, "pyramid13"},     {21, "triangle10"},
        {23, "triangle15"},   {25, "triangle21"},   {26, "line4"},         {27, "line5"},
        {28, "line6"},        {29, "tetra20"},      {30, "tetra35"},       {31, "tetra56"},
        {36, "quad16"},       {37, "quad25"},       {38, "quad36"},        {62, "line7"},
        {63, "line8"},        {64, "line9"},        {65, "line10"},        {66, "line11"},
        {71, "tetra84"},      {72, "tetra120"},     {73, "tetra165"},      {74, "tetra220"},
        {75, "tetra286"},     {92, "hexahedron64"}, {93, "hexahedron125"},
    };
    return m;
}

const std::unordered_map<std::string, int>& meshio_to_gmsh_type() {
    static const std::unordered_map<std::string, int> m = [] {
        std::unordered_map<std::string, int> r;
        for (const auto& kv : gmsh_to_meshio_type())
            r[kv.second] = kv.first;
        return r;
    }();
    return m;
}

// gmsh's node permutations live in the node-ordering registry
// (detail/node_order.cpp): meshio_row[j] = gmsh_row[P[j]]; empty = identity.
const std::vector<int>& gmsh_to_meshio_perm(const std::string& rT) {
    static const std::vector<int> empty;
    const detail::NodeOrder* order = detail::node_order("gmsh", rT);
    return order ? order->mToMeshio : empty;
}

const std::vector<int>& meshio_to_gmsh_perm(const std::string& rT) {
    static const std::vector<int> empty;
    const detail::NodeOrder* order = detail::node_order("gmsh", rT);
    return order ? order->mFromMeshio : empty;
}

std::string gmsh_trim(const std::string& rS) {
    return meshioplusplus::detail::TextUtils::Trim(rS, meshioplusplus::detail::TextUtils::kClassicSpace);
}

/// A 1-based tag as a row, without overflow on the one a corrupt file can hold.
std::int64_t gmsh_row_of_tag(std::int64_t Tag) {
    return static_cast<std::int64_t>(static_cast<std::uint64_t>(Tag) - 1u);
}

struct GmshCursor : detail::TextCursor {
    explicit GmshCursor(std::string_view b) : detail::TextCursor(b) {}
    bool eof() const { return AtEnd(); }

    std::string read_line() { return std::string(Line(true)); }
    // Trimmed: some writers (FEconv's samples) indent every line.
    std::string next_nonblank() {
        while (!eof()) {
            std::string l = gmsh_trim(read_line());
            if (!l.empty())
                return l;
        }
        return "";
    }
    void skip_to_end(const std::string& rEnv) {
        std::string target = "$End" + rEnv;
        while (!eof()) {
            if (gmsh_trim(read_line()) == target)
                return;
        }
    }
    double next_double() {
        double v = 0.0;
        if (!DoublePrefix(v))
            throw ReadError("Gmsh: expected a number");
        return v;
    }
    std::int64_t next_int() { return detail::checked_integer<std::int64_t>(next_double(), "Gmsh"); }
    // The next `N` numbers, parsed in parallel chunks when there are enough
    // (roadmap 5.7.2): `rStore(i, x)` takes number i, or refuses it by
    // returning false (it must not throw). False, the cursor unmoved, when
    // the caller's serial loop must run instead -- too few numbers, or a
    // token `next_double` would not take whole -- which then gives the same
    // values and the same error.
    template <class Store>
    bool parallel_numbers(std::size_t N, Store&& rStore) {
        if (!detail::chunked_parse_worthwhile(N))
            return false;
        const std::size_t end =
            detail::parse_tokens(mBuf, mPos, N, [&](std::string_view Token, std::size_t i) {
                detail::TextCursor tc(Token);
                double x = 0.0;
                return tc.DoublePrefix(x) && tc.Pos() == Token.size() && rStore(i, x);
            });
        if (end == std::string_view::npos)
            return false;
        mPos = end;
        return true;
    }
    // `next_int`'s integer of `x` (`checked_integer<T>`), or false where it
    // would throw.
    template <class T = std::int64_t>
    static bool IntegerOf(double x, T& rOut) {
        try {
            rOut = detail::checked_integer<T>(x, "Gmsh");
            return true;
        } catch (...) {
            return false;
        }
    }

    // Every binary read and skip stays inside the buffer.
    void need(std::size_t N) const {
        if (N > mBuf.size() - std::min(mPos, mBuf.size()))
            throw ReadError("Gmsh: the file ends inside a binary section");
    }
    void skip(std::size_t N) {
        need(N);
        mPos += N;
    }
    // A count from the file: each entry it counts takes at least a byte of
    // what is left, so a larger one is corruption, not an allocation size.
    std::int64_t count(std::int64_t V) const {
        return static_cast<std::int64_t>(
            detail::checked_count(V, mBuf.size() - std::min(mPos, mBuf.size()), "Gmsh", "section"));
    }

    /// Whether the file was written on a machine of the other byte order.
    bool mSwap = false;

    /// Read the integer 1 that `$MeshFormat` holds in a binary file, and take the
    /// file's byte order from it.
    void ReadByteOrder() {
        const std::int32_t marker = read_i32();
        if (marker == 1)
            return;
        if (detail::bswap32(static_cast<std::uint32_t>(marker)) != 1u)
            throw ReadError("Gmsh: unsupported binary endianness marker");
        mSwap = true;
    }

    /// The number at @p pAt (of any alignment), in the file's byte order.
    template <class T>
    T Load(const char* pAt) const {
        T v;
        std::memcpy(&v, pAt, sizeof(T));
        if (mSwap) [[unlikely]]
            detail::bswap_inplace(reinterpret_cast<char*>(&v), sizeof(T));
        return v;
    }

    std::int32_t read_i32() {
        need(4);
        const auto v = Load<std::int32_t>(mBuf.data() + mPos);
        mPos += 4;
        return v;
    }
    double read_f64() {
        need(8);
        const auto v = Load<double>(mBuf.data() + mPos);
        mPos += 8;
        return v;
    }
    // Read an unsigned integer of `sz` bytes.
    std::uint64_t read_uint(int sz) {
        // `sz` is the header's data size: Gmsh writes its `size_t`.
        if (sz != 4 && sz != 8)
            throw ReadError("Gmsh: unsupported binary integer size " + std::to_string(sz));
        need(static_cast<std::size_t>(sz));
        const char* at = mBuf.data() + mPos;
        mPos += static_cast<std::size_t>(sz);
        return sz == 4 ? Load<std::uint32_t>(at) : Load<std::uint64_t>(at);
    }
};

/// Reverse the bytes of @p Count 8-byte numbers.
void gmsh_swap_all(char* pValues, std::size_t Count) {
    parallel_for_bw(Count, [&](std::size_t i) { detail::bswap_inplace(pValues + i * 8, 8); });
}

/// The minor versions the 4.x reader knows: 4.2 is 4.1 with the embedded entities of each
/// entity after its bounding ones, a `$Polytopes` section, and data and ghost sections in blocks.
enum class GmshMinor : std::uint8_t { V40, V41, V42 };

struct EBlock {
    std::string mType;
    std::vector<std::int64_t> mTags;  // the file's element tag per element
    std::size_t mN = 0;
    std::size_t mCount = 0;
    std::size_t mMinTags = SIZE_MAX;
    bool mHasPart = false;
    bool mHasGhost = false;
    std::vector<std::int64_t> mConn;         // count*n, 0-based gmsh ids
    std::vector<std::int32_t> mPhysical;     // count (0 when num_tags < 1)
    std::vector<std::int32_t> mGeometrical;  // count (0 when num_tags < 2)
    std::vector<std::int64_t> mPart;         // count (owner partition id, or 0)
    std::vector<std::int64_t> mGhost;        // count (1 if any negative partition id, else 0)
};

// Periodic records use text in 2.2 even in binary files. 4.0 binary uses
// int32 entity/node tags and a signed producer-long count (-1 announces a
// 16-double affine). 4.1 uses size_t counts/node tags in both modes.
std::vector<GmshPeriodicLink> gmsh_read_periodic(GmshCursor& rCur, bool is_ascii, int version,
                                                 int width) {
    const bool text = is_ascii || version == 22;
    auto text_token = [&]() -> std::string_view {
        while (!rCur.eof() && std::isspace(static_cast<unsigned char>(rCur.mBuf[rCur.mPos])))
            ++rCur.mPos;
        const auto start = rCur.mPos;
        while (!rCur.eof() && !std::isspace(static_cast<unsigned char>(rCur.mBuf[rCur.mPos])))
            ++rCur.mPos;
        return rCur.mBuf.substr(start, rCur.mPos - start);
    };
    auto text_integer = [&]() -> std::int64_t {
        std::int64_t value = 0;
        const auto token = text_token();
        const auto parsed = std::from_chars(token.data(), token.data() + token.size(), value);
        if (token.empty() || parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size())
            throw ReadError("Gmsh $Periodic: invalid integer token");
        return value;
    };
    auto integer = [&]() -> std::int32_t {
        if (!text)
            return rCur.read_i32();
        const auto value = text_integer();
        if (value < INT32_MIN || value > INT32_MAX)
            throw ReadError("Gmsh $Periodic: entity/node tag exceeds Int32");
        return static_cast<std::int32_t>(value);
    };
    auto size = [&]() -> std::int64_t {
        if (text)
            return text_integer();
        const auto n = rCur.read_uint(width);
        if (n > static_cast<std::uint64_t>(INT64_MAX))
            throw ReadError("Gmsh $Periodic: count/tag exceeds Int64");
        return static_cast<std::int64_t>(n);
    };
    const auto links = rCur.count(version == 41 ? size() : integer());
    std::vector<GmshPeriodicLink> out;
    for (std::int64_t i = 0; i < links; ++i) {
        GmshPeriodicLink link;
        for (auto& tag : link.mEntityTags)
            tag = integer();
        if (link.mEntityTags[0] < 0 || link.mEntityTags[0] > 3 || link.mEntityTags[1] < 1 ||
            link.mEntityTags[2] < 1)
            throw ReadError("Gmsh $Periodic: invalid entity dimension/tag");
        std::int64_t pairs = 0, affine = 0;
        if (version == 41) {
            affine = size();
            if (affine != 0 && affine != 16)
                throw ReadError("Gmsh $Periodic: affine must have 0 or 16 coefficients");
        } else if (text) {
            while (!rCur.eof() && std::isspace(static_cast<unsigned char>(rCur.mBuf[rCur.mPos])))
                ++rCur.mPos;
            if (rCur.mBuf.substr(rCur.mPos, 6) == "Affine") {
                rCur.mPos += 6;
                affine = 16;
            }
        } else {
            const auto n = rCur.read_uint(width);
            if (n == (width == 4 ? UINT32_MAX : UINT64_MAX))
                affine = 16;
            else {
                if (n > (width == 4 ? static_cast<std::uint64_t>(INT32_MAX)
                                    : static_cast<std::uint64_t>(INT64_MAX)))
                    throw ReadError("Gmsh $Periodic: invalid signed node count");
                pairs = rCur.count(static_cast<std::int64_t>(n));
            }
        }
        for (std::int64_t c = 0; c < affine; ++c) {
            double value = NAN;
            if (text) {
                // Affine values are few: an owning bounded token avoids relying
                // on a terminator beyond the end of a memory-mapped view.
                const std::string token(text_token());
                const char* end = nullptr;
                value = detail::parse_double(token.c_str(), end);
                if (token.empty() || end != token.c_str() + token.size())
                    throw ReadError("Gmsh $Periodic: invalid affine coefficient");
            } else
                value = rCur.read_f64();
            if (!std::isfinite(value))
                throw ReadError("Gmsh $Periodic: non-finite affine coefficient");
            link.mAffine.push_back(value);
        }
        if (version == 41 || text || affine)
            pairs = rCur.count(size());
        const std::size_t n = static_cast<std::size_t>(pairs);
        const std::size_t stride =
            text ? 2 : static_cast<std::size_t>(2 * (version == 41 ? width : 4));
        detail::checked_count(n, (rCur.mBuf.size() - rCur.mPos) / stride, "Gmsh $Periodic", "pair");
        link.mNodePairs = NDArray(DType::Int64, {n, 2});
        auto* dst = link.mNodePairs.As<std::int64_t>();
        for (std::size_t j = 0; j < n * 2; ++j) {
            dst[j] = version == 41 ? size() : integer();
            if (dst[j] < 1)
                throw ReadError("Gmsh $Periodic: node tag below 1");
        }
        out.push_back(std::move(link));
    }
    if (rCur.next_nonblank() != "$EndPeriodic")
        throw ReadError("Gmsh: expected $EndPeriodic");
    return out;
}

void gmsh_remap_periodic(std::vector<GmshPeriodicLink>& rLinks,
                         const std::vector<std::int64_t>& rTags, int offset) {
    if (rLinks.empty())
        return;
    std::unordered_map<std::int64_t, std::int64_t> rows;
    rows.reserve(rTags.size());
    for (std::size_t i = 0; i < rTags.size(); ++i)
        if (!rows.emplace(rTags[i] + offset, static_cast<std::int64_t>(i)).second)
            throw ReadError("Gmsh $Periodic: duplicate node tag");
    for (auto& link : rLinks) {
        auto* dst = link.mNodePairs.As<std::int64_t>();
        for (std::size_t i = 0; i < link.mNodePairs.Size(); ++i) {
            const auto row = rows.find(dst[i]);
            if (row == rows.end())
                throw ReadError("Gmsh $Periodic: node tag outside $Nodes");
            dst[i] = row->second;
        }
    }
}

void read_physical_names(GmshCursor& rCur, std::unordered_map<std::string, NDArray>& rFieldData) {
    std::int64_t num = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    for (std::int64_t i = 0; i < num; ++i) {
        // A count larger than the file would otherwise spin on empty lines at EOF.
        if (rCur.eof())
            throw ReadError("Gmsh: $PhysicalNames holds fewer names than it announces");
        std::string line = rCur.read_line();
        detail::TextStream iss(line);
        long long dim = 0, tag = 0;
        iss >> dim >> tag;
        std::size_t q1 = line.find('"');
        std::size_t q2 = line.rfind('"');
        std::string name =
            (q1 != std::string::npos && q2 > q1) ? line.substr(q1 + 1, q2 - q1 - 1) : "";
        NDArray v(DType::Int64, {2});
        v.As<std::int64_t>()[0] = tag;  // physical number
        v.As<std::int64_t>()[1] = dim;
        rFieldData.emplace(name, std::move(v));
    }
    rCur.skip_to_end("PhysicalNames");
}

/// The sections the readers keep verbatim as `field_data["gmsh:section:<Name>"]` (their text body,
/// as `uint8`) and the writers put back: ghost elements, interpolation schemes, partitioned
/// entities and parametrizations. ASCII files only.
constexpr const char* kGmshSectionPrefix = "gmsh:section:";
constexpr const char* kGmshKeptSections[] = {"GhostElements", "InterpolationScheme",
                                             "PartitionedEntities", "Parametrizations"};

bool gmsh_is_kept_section(const std::string& rName) {
    for (const char* kept : kGmshKeptSections)
        if (rName == kept)
            return true;
    return false;
}

/// `field_data` entries that are not physical groups (their payload is not a `(tag, dim)` pair).
bool gmsh_is_private_field(const std::string& rName) {
    constexpr std::string_view kSecPrefix = kGmshSectionPrefix;
    constexpr std::string_view kElemNodeCompPrefix = "gmsh:element_node_components:";
    constexpr std::string_view ip_prefix = detail::kIpLayoutPrefix;
    return rName.starts_with(kSecPrefix) || rName.starts_with(kElemNodeCompPrefix) ||
           rName.starts_with(ip_prefix);
}

/// A section's body, line by line to its `$End` line, as the bytes a writer puts back.
std::string gmsh_capture_section(GmshCursor& rCur, const std::string& rName) {
    const std::string target = "$End" + rName;
    std::string body;
    while (!rCur.eof()) {
        const std::string line = rCur.read_line();
        if (gmsh_trim(line) == target)
            break;
        body += line;
        body += '\n';
    }
    return body;
}

/// A 4.2 file's `$GhostElements` text as 4.1 has it: 4.2 lists the elements per pair of owner and
/// ghost partition, 4.1 a row per element with its owner and the partitions it is a ghost in.
std::string gmsh_ghosts_by_element(const std::string& rBody) {
    auto in = detail::make_classic_istringstream(rBody);
    std::int64_t blocks = 0, total = 0;
    if (!(in >> blocks >> total))
        return rBody;
    std::map<std::int64_t, std::pair<std::int64_t, std::vector<std::int64_t>>> ghosts;
    for (std::int64_t b = 0; b < blocks; ++b) {
        std::int64_t owner = 0, ghost = 0, count = 0;
        if (!(in >> owner >> ghost >> count))
            return rBody;
        for (std::int64_t k = 0; k < count; ++k) {
            std::int64_t tag = 0;
            if (!(in >> tag))
                return rBody;
            auto& entry = ghosts[tag];
            entry.first = owner;
            entry.second.push_back(ghost);
        }
    }
    std::string out = std::to_string(ghosts.size()) + "\n";
    for (const auto& [tag, entry] : ghosts) {
        out += std::to_string(tag) + " " + std::to_string(entry.first) + " " +
               std::to_string(entry.second.size());
        for (const std::int64_t g : entry.second)
            out += " " + std::to_string(g);
        out += "\n";
    }
    return out;
}

/// A 4.2 file's `$PartitionedEntities` text as 4.1 has it: without the embedded entities at the
/// end of every curve, surface and volume line. A body of another form is returned as it is.
std::string gmsh_drop_embedded_text(const std::string& rBody) {
    const auto lines = detail::split_lines(rBody);
    const auto number = [](std::string_view Token) {
        std::int64_t v = -1;
        (void)std::from_chars(Token.data(), Token.data() + Token.size(), v);
        return v;
    };
    // numPartitions, numGhostEntities, a line per ghost entity, the four counts, then the points.
    if (lines.size() < 3)
        return rBody;
    const std::int64_t ghosts = number(gmsh_trim(std::string(lines[1])));
    if (ghosts < 0 || static_cast<std::uint64_t>(ghosts) > lines.size() - 3)
        return rBody;
    const std::size_t at = 2 + static_cast<std::size_t>(ghosts);
    const auto counts = detail::split_blanks(lines[at]);
    if (counts.size() != 4)
        return rBody;
    const std::int64_t points = number(counts[0]);
    if (points < 0 || static_cast<std::uint64_t>(points) > lines.size())
        return rBody;
    std::string out;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (i <= at + static_cast<std::size_t>(points)) {
            out.append(lines[i]).push_back('\n');
            continue;
        }
        // tag parentDim parentTag numPartitions ... 6 doubles numPhysical ... numBounding ...
        const auto w = detail::split_blanks(lines[i]);
        std::size_t p = 3;
        bool good = true;
        const auto skip_list = [&]() {
            const std::int64_t n = p < w.size() ? number(w[p]) : -1;
            good = good && n >= 0 && static_cast<std::uint64_t>(n) < w.size() - p;
            p += good ? static_cast<std::size_t>(n) + 1 : 0;
        };
        skip_list();
        p += 6;
        skip_list();
        skip_list();
        if (!good)
            return rBody;
        for (std::size_t k = 0; k < p; ++k)
            out.append(w[k]).push_back(' ');
        out.push_back('\n');
    }
    return out;
}

/// Exact binary byte-span walker for MSH 4.1 `$PartitionedEntities` so raw
/// payload bytes containing `\n$EndPartitionedEntities` never truncate the section.
/// A 4.2 file's embedded entities are left out (@p Embedded): the section is kept as 4.1's.
std::string gmsh_capture_partitioned_entities_binary(GmshCursor& rCur, int data_size,
                                                     bool Embedded) {
    const std::size_t sz_bytes = static_cast<std::size_t>(data_size);
    std::size_t start = rCur.mPos;
    std::string body;
    const auto read_size_t = [&]() -> std::uint64_t {
        if (rCur.mBuf.size() - rCur.mPos < sz_bytes)
            throw ReadError("Gmsh: truncated binary $PartitionedEntities");
        const char* at = rCur.mBuf.data() + rCur.mPos;
        const std::uint64_t v =
            sz_bytes == 4 ? rCur.Load<std::uint32_t>(at) : rCur.Load<std::uint64_t>(at);
        rCur.mPos += sz_bytes;
        return v;
    };
    const auto skip_bytes = [&](std::uint64_t n) {
        if (n > rCur.mBuf.size() - rCur.mPos)
            throw ReadError("Gmsh: truncated binary $PartitionedEntities");
        rCur.mPos += static_cast<std::size_t>(n);
    };
    const auto skip_mul = [&](std::uint64_t count, std::uint64_t stride) {
        if (stride != 0 && count > (rCur.mBuf.size() - rCur.mPos) / stride)
            throw ReadError("Gmsh: implausible count in binary $PartitionedEntities");
        rCur.mPos += static_cast<std::size_t>(count * stride);
    };

    (void)read_size_t();  // numPartitions
    const std::uint64_t num_ghost = read_size_t();
    skip_mul(num_ghost, 8);  // (int32 ghostEntityTag, int32 partition)

    const std::uint64_t n_pts = read_size_t();
    const std::uint64_t n_crv = read_size_t();
    const std::uint64_t n_srf = read_size_t();
    const std::uint64_t n_vol = read_size_t();

    for (std::uint64_t i = 0; i < n_pts; ++i) {
        skip_bytes(12);  // int32 tag, parentDim, parentTag
        const std::uint64_t n_part = read_size_t();
        skip_mul(n_part, 4);
        skip_bytes(24);  // 3 doubles (x, y, z)
        const std::uint64_t n_phys = read_size_t();
        skip_mul(n_phys, 4);
    }
    const std::uint64_t total_higher = n_crv + n_srf + n_vol;
    for (std::uint64_t i = 0; i < total_higher; ++i) {
        skip_bytes(12);  // int32 tag, parentDim, parentTag
        const std::uint64_t n_part = read_size_t();
        skip_mul(n_part, 4);
        skip_bytes(48);  // 6 doubles (bbox)
        const std::uint64_t n_phys = read_size_t();
        skip_mul(n_phys, 4);
        const std::uint64_t n_bnd = read_size_t();
        skip_mul(n_bnd, 4);
        if (Embedded) {
            body.append(rCur.mBuf.data() + start, rCur.mPos - start);
            skip_mul(read_size_t(), 8);  // (int32 dim, int32 tag)
            start = rCur.mPos;
        }
    }
    body.append(rCur.mBuf.data() + start, rCur.mPos - start);
    // Consume optional newline and the $EndPartitionedEntities marker line.
    if (rCur.mPos < rCur.mBuf.size() && rCur.mBuf[rCur.mPos] == '\r')
        ++rCur.mPos;
    if (rCur.mPos < rCur.mBuf.size() && rCur.mBuf[rCur.mPos] == '\n')
        ++rCur.mPos;
    const std::string end_line = gmsh_trim(rCur.read_line());
    if (end_line != "$EndPartitionedEntities")
        throw ReadError("Gmsh: expected $EndPartitionedEntities, got '" + end_line + "'");
    return body;
}

void gmsh_keep_section(std::unordered_map<std::string, NDArray>& rFieldData,
                       const std::string& rName, const std::string& rBody) {
    NDArray bytes(DType::UInt8, {rBody.size()});
    if (!rBody.empty())
        std::memcpy(bytes.Data(), rBody.data(), rBody.size());
    rFieldData.insert_or_assign(std::string(kGmshSectionPrefix) + rName, std::move(bytes));
}

/// `cell_data["partition:ghost"]` (1 = a ghost element, 0 = owned) from a kept `$GhostElements`
/// section: `numGhostElements`, then `elementTag partitionTag numGhostPartitions ghostTag...` per
/// line, matched to the cells through the element tags the blocks recorded. Twin of
/// `_ghost_cell_data` in `gmsh/common.py`.
template <typename Blocks>
void gmsh_add_ghost_cells(Mesh& rMesh, const Blocks& rBlocks, const ReadOptions& rOpts) {
    const std::string key = std::string(kGmshSectionPrefix) + "GhostElements";
    if (!rMesh.HasFieldData(key) || !rOpts.WantsAnyData() ||
        !rOpts.WantsArray(detail::kPartitionGhost))
        return;
    const NDArray& section = rMesh.FieldData(key);
    const std::string body(reinterpret_cast<const char*>(section.Data()), section.Size());
    auto in = detail::make_classic_istringstream(body);
    std::int64_t count = 0;
    if (!(in >> count) || count < 0)
        return;
    std::unordered_set<std::int64_t> ghosts;
    for (std::int64_t i = 0; i < count; ++i) {
        std::int64_t tag = 0, part = 0, num = 0;
        if (!(in >> tag >> part >> num) || num < 0)
            return;
        for (std::int64_t k = 0; k < num; ++k) {
            std::int64_t g = 0;
            if (!(in >> g))
                return;
        }
        ghosts.insert(tag);
    }
    std::vector<NDArray> per_block;
    for (const auto& b : rBlocks) {
        NDArray flags(DType::Int64, {b.mCount});
        for (std::size_t r = 0; r < b.mCount; ++r)
            flags.As<std::int64_t>()[r] = ghosts.count(b.mTags[r]) ? 1 : 0;
        per_block.push_back(std::move(flags));
    }
    rMesh.AddCellData(detail::kPartitionGhost, std::move(per_block));
}

// --- physical groups <-> named regions ---------------------------------------
//
// Gmsh describes a physical group twice over: `$PhysicalNames` gives it a name,
// a dimension and an integer tag (which meshio++ stores as `field_data[name] =
// [tag, dim]`), and the per-element tag column says which cells belong to it
// (stored as the `gmsh:physical` cell_data). Both of those stay exactly as they
// were — every existing consumer is unaffected, and a mesh that carries them
// writes byte-identical bytes. A `Region` is *derived* from the pair on read,
// and consulted only to fill gaps on write. See doc/regions.md for the
// precedence rule this implements.

/// `$PhysicalNames` as `(tag, dim) -> name`, read back out of `field_data`.
std::map<std::pair<std::int64_t, int>, std::string> gmsh_physical_names(const Mesh& rMesh) {
    std::map<std::pair<std::int64_t, int>, std::string> out;
    for (const auto& name : rMesh.FieldDataNames()) {
        const NDArray& d = rMesh.FieldData(name);
        if (d.Size() < 2 || gmsh_is_private_field(name))
            continue;
        const std::int64_t tag = detail::read_int(d, 0);
        const int dim = static_cast<int>(detail::read_int(d, 1));
        out.emplace(std::make_pair(tag, dim), name);
    }
    return out;
}

/**
 * @brief Derive one `Cell` region per named physical group.
 *
 * The region's `mTag` is the gmsh physical tag and its `mDim` the group's
 * dimension, so a round-trip back to gmsh can restore both. Groups the file
 * never named in `$PhysicalNames` get no region — their tag still lives in the
 * `gmsh:physical` cell_data, which is untouched.
 *
 * Note that a dimension-0 physical group tags `vertex` *cells* in gmsh, not
 * points, so it too becomes a `Cell` region (with `mDim == 0`) rather than a
 * `Point` one.
 */
void gmsh_attach_regions(Mesh& rMesh) {
    if (!rMesh.HasCellData("gmsh:physical"))
        return;
    const std::map<std::pair<std::int64_t, int>, std::string> names = gmsh_physical_names(rMesh);
    if (names.empty())
        return;
    if (rMesh.CellDataNumBlocks("gmsh:physical") != rMesh.NumCellBlocks())
        return;  // partial tag data cannot be aligned with the blocks

    // Group cells by (tag, block dimension); the dimension disambiguates two
    // physical groups that legitimately share a tag across dimensions.
    std::map<std::pair<std::int64_t, int>, std::vector<std::int64_t>> members;
    std::size_t b = 0;
    std::int64_t base = 0;
    for (const auto cb : rMesh.CellRange()) {
        const NDArray& tags = rMesh.CellData("gmsh:physical", b);
        const std::size_t ncells = cb.NumCells();
        int dim = cell_type_dimension(cell_type_from_name(std::string(cb.Type())));
        if (dim < 0) {
            auto it = topological_dimension().find(std::string(cb.Type()));
            dim = it != topological_dimension().end() ? it->second : -1;
        }
        if (tags.Size() >= ncells) {
            const detail::Int64View tag_values(tags);
            for (std::size_t c = 0; c < ncells; ++c)
                members[{tag_values[c], dim}].push_back(base + static_cast<std::int64_t>(c));
        }
        base += static_cast<std::int64_t>(ncells);
        ++b;
    }

    for (const auto& [key, name] : names) {
        auto it = members.find(key);
        if (it == members.end())
            continue;
        NDArray entries = NDArray::Uninit(DType::Int64, {it->second.size()});
        for (std::size_t i = 0; i < it->second.size(); ++i)
            entries.As<std::int64_t>()[i] = it->second[i];
        rMesh.AddRegion(Region(name, RegionKind::Cell, key.second, key.first, std::move(entries)));
    }
}

/**
 * @brief The `$PhysicalNames` rows to write: `field_data` first, then any
 * region that describes a group `field_data` does not.
 *
 * `field_data` winning is what keeps output byte-identical for every mesh that
 * already carried gmsh's own metadata; regions only add groups that came from
 * another format.
 * @return `(dim, tag, name)` rows, sorted — the order the writer emits.
 */
/**
 * @brief A `Cell` region's topological dimension, inferred from its member
 * cells when the region itself does not say (`mDim == -1` -- true of every
 * `Cell` region Abaqus/MED/MDPA produce, none of which have a gmsh-style
 * per-dimension physical-group concept). Looks at the region's first entry
 * only: a region is overwhelmingly homogeneous in practice (one element
 * family per named group), and gmsh itself has no mixed-dimension group.
 * @return the inferred dimension, or -1 if it cannot be determined.
 */
int gmsh_infer_region_dim(const Mesh& rMesh, const Region& r) {
    if (r.mDim >= 0)
        return r.mDim;
    if (r.mKind != RegionKind::Cell || r.NumEntries() == 0)
        return -1;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const auto [block, row] = detail::global_to_block_row(bases, r.Entries()[0]);
    (void)row;
    if (block == static_cast<std::size_t>(-1))
        return -1;
    const std::string type(rMesh.Cells(block).Type());
    int dim = cell_type_dimension(cell_type_from_name(type));
    if (dim < 0) {
        auto it = topological_dimension().find(type);
        dim = it != topological_dimension().end() ? it->second : -1;
    }
    return dim;
}

/// One `Cell` region's resolved (dim, tag) pair for gmsh output -- its own
/// when it has one, else a freshly allocated tag. `mDim`/`mTag` are -1 for a
/// non-`Cell` region or one gmsh cannot place (dimension unresolvable).
struct GmshRegionTag {
    int mDim = -1;
    std::int64_t mTag = -1;
};

/**
 * @brief Resolve every region's gmsh (dim, tag) pair, allocating fresh tags
 * for `Cell` regions that have none (v11.5.0, roadmap §1 tier B3).
 *
 * A tag already on the region (from gmsh itself, `mTag >= 0`) or already
 * claimed by `field_data` is kept; every *other* `Cell` region is assigned
 * `max(existing tags of that dimension) + 1`, counting upward, one counter
 * per dimension so a surface group and a volume group can both start small
 * — gmsh disambiguates by the `(dim, tag)` pair, never `tag` alone.
 * Allocation is deterministic in region order, so two engines (this one and
 * the pure-Python writer) applying the same rule to the same mesh agree.
 * @return one entry per `rMesh.NumRegions()`, `{-1, -1}` for anything not a
 *         `Cell` region or with no resolvable dimension.
 */
std::vector<GmshRegionTag> gmsh_resolve_region_tags(const Mesh& rMesh) {
    std::vector<GmshRegionTag> out(rMesh.NumRegions());
    std::map<int, std::int64_t> max_tag_by_dim;
    for (const auto& name : rMesh.FieldDataNames()) {
        const NDArray& d = rMesh.FieldData(name);
        if (d.Size() < 2 || gmsh_is_private_field(name))
            continue;
        const std::int64_t tag = detail::read_int(d, 0);
        const int dim = static_cast<int>(detail::read_int(d, 1));
        auto& m = max_tag_by_dim[dim];
        m = std::max(m, tag);
    }
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell || r.mTag < 0)
            continue;
        const int dim = gmsh_infer_region_dim(rMesh, r);
        out[i] = {dim, r.mTag};
        auto& m = max_tag_by_dim[dim];
        m = std::max(m, r.mTag);
    }
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell || r.mTag >= 0)
            continue;
        const int dim = gmsh_infer_region_dim(rMesh, r);
        if (dim < 0)
            continue;
        std::int64_t& counter = max_tag_by_dim[dim];
        ++counter;
        out[i] = {dim, counter};
    }
    return out;
}

/**
 * @brief The `$PhysicalNames` rows to write: `field_data` first, then any
 * region that describes a group `field_data` does not.
 *
 * `field_data` winning is what keeps output byte-identical for every mesh that
 * already carried gmsh's own metadata; regions only add groups that came from
 * another format. A `Cell` region with no gmsh tag of its own gets one from
 * @p rTags (v11.5.0, roadmap §1 tier B3) instead of being dropped.
 * @return `(dim, tag, name)` rows, sorted — the order the writer emits.
 */
std::vector<std::tuple<long long, long long, std::string>> gmsh_physical_rows(
    const Mesh& rMesh, const std::vector<GmshRegionTag>& rTags) {
    std::vector<std::tuple<long long, long long, std::string>> rows;
    std::set<std::string> seen;
    for (const auto& name : rMesh.FieldDataNames()) {
        const NDArray& d = rMesh.FieldData(name);
        if (d.Size() < 2 || gmsh_is_private_field(name))
            continue;
        rows.emplace_back(detail::read_int(d, 1), detail::read_int(d, 0), name);
        seen.insert(name);
    }
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell || rTags[i].mTag < 0 || seen.count(r.mName))
            continue;
        rows.emplace_back(rTags[i].mDim, rTags[i].mTag, r.mName);
        seen.insert(r.mName);
    }
    std::sort(rows.begin(), rows.end());
    return rows;
}

/**
 * @brief Per-cell gmsh physical tag, block-major, synthesized from `Cell`
 * regions and their resolved (dim, tag) pairs (see #gmsh_resolve_region_tags).
 *
 * Only used when the mesh carries no `gmsh:physical` cell_data of its own — a
 * mesh read from another format. Cells in no tagged region get tag 0, which is
 * gmsh's "no physical group". A cell claimed by two regions keeps the first
 * (region order) and warns naming both, since gmsh allows only one physical
 * tag per element.
 * @return one flat Int64 entry per cell, block-major (`detail::block_bases`
 *         order), or empty when there is nothing to synthesize.
 */
std::vector<std::int64_t> gmsh_flat_tags_from_regions(const Mesh& rMesh,
                                                      const std::vector<GmshRegionTag>& rTags) {
    bool any = false;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        if (rMesh.Region(i).mKind == RegionKind::Cell && rTags[i].mTag >= 0 &&
            rMesh.Region(i).NumEntries() > 0)
            any = true;
    if (!any)
        return {};

    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    std::vector<std::int64_t> flat(static_cast<std::size_t>(detail::total_cells(bases)), 0);
    std::vector<std::int64_t> claimed_by(flat.size(), -1);
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind != RegionKind::Cell || rTags[i].mTag < 0)
            continue;
        const std::int64_t* e = r.Entries();
        for (std::size_t k = 0; k < r.NumEntries(); ++k) {
            if (e[k] < 0 || e[k] >= static_cast<std::int64_t>(flat.size()))
                continue;
            const std::size_t c = static_cast<std::size_t>(e[k]);
            if (claimed_by[c] >= 0) {
                log::warn("Gmsh writer: cell {} is in both region '{}' and '{}'; keeping '{}'", c,
                          rMesh.Region(static_cast<std::size_t>(claimed_by[c])).mName, r.mName,
                          rMesh.Region(static_cast<std::size_t>(claimed_by[c])).mName);
                continue;
            }
            claimed_by[c] = static_cast<std::int64_t>(i);
            flat[c] = rTags[i].mTag;
        }
    }
    return flat;
}

/**
 * @brief Split a flat, block-major tag array (see #gmsh_flat_tags_from_regions)
 * back into one `NDArray` per cell block, the shape `gmsh:physical` cell_data
 * needs.
 */
std::vector<NDArray> gmsh_tags_from_regions(const Mesh& rMesh,
                                            const std::vector<GmshRegionTag>& rTags) {
    std::vector<NDArray> blocks;
    const std::vector<std::int64_t> flat = gmsh_flat_tags_from_regions(rMesh, rTags);
    if (flat.empty())
        return blocks;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    blocks.reserve(rMesh.NumCellBlocks());
    for (std::size_t b = 0; b + 1 < bases.size(); ++b) {
        const std::size_t n = static_cast<std::size_t>(bases[b + 1] - bases[b]);
        NDArray a = NDArray::Uninit(DType::Int64, {n});
        for (std::size_t c = 0; c < n; ++c)
            a.As<std::int64_t>()[c] = flat[static_cast<std::size_t>(bases[b]) + c];
        blocks.push_back(std::move(a));
    }
    return blocks;
}

void read_nodes(GmshCursor& rCur, bool is_ascii, NDArray& rPoints,
                std::vector<std::int64_t>& rPointTags) {
    std::int64_t num = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    rPoints = NDArray(DType::Float64, {static_cast<std::size_t>(num), 3});
    rPointTags.resize(static_cast<std::size_t>(num));
    double* pp = rPoints.As<double>();
    bool parsed = false;
    if (is_ascii)
        parsed =
            rCur.parallel_numbers(static_cast<std::size_t>(num) * 4, [&](std::size_t k, double x) {
                const std::size_t i = k / 4;
                if (k % 4 != 0) {
                    pp[i * 3 + k % 4 - 1] = x;
                    return true;
                }
                return GmshCursor::IntegerOf(x, rPointTags[i]);
            });
    if (parsed) {
        // parsed in parallel
    } else if (is_ascii) {
        for (std::int64_t i = 0; i < num; ++i) {
            rPointTags[static_cast<std::size_t>(i)] = rCur.next_int();
            pp[i * 3 + 0] = rCur.next_double();
            pp[i * 3 + 1] = rCur.next_double();
            pp[i * 3 + 2] = rCur.next_double();
        }
    } else {
        for (std::int64_t i = 0; i < num; ++i) {
            rPointTags[static_cast<std::size_t>(i)] = rCur.read_i32();
            pp[i * 3 + 0] = rCur.read_f64();
            pp[i * 3 + 1] = rCur.read_f64();
            pp[i * 3 + 2] = rCur.read_f64();
        }
    }
    rCur.skip_to_end("Nodes");
}

/// Decode an MSH 2.2 element's tag list into physical, geometrical, owner partition and ghost flag.
void gmsh22_decode_tags(std::size_t NumTags, const std::int64_t* pTags, std::int32_t& rPhys,
                        std::int32_t& rGeom, std::int64_t& rPart, std::int64_t& rGhost,
                        bool& rHasPart, bool& rHasGhost) {
    rPhys = NumTags >= 1 ? static_cast<std::int32_t>(pTags[0]) : 0;
    rGeom = NumTags >= 2 ? static_cast<std::int32_t>(pTags[1]) : 0;
    rPart = 0;
    rGhost = 0;
    if (NumTags >= 3) {
        const std::int64_t npart = pTags[2];
        if (npart > 0 && 3 + static_cast<std::size_t>(npart) <= NumTags) {
            rHasPart = true;
            rPart = pTags[3];
            for (std::int64_t k = 0; k < npart; ++k) {
                if (pTags[3 + static_cast<std::size_t>(k)] < 0) {
                    rGhost = 1;
                    rHasGhost = true;
                }
            }
        }
    }
}

void append_element(std::vector<EBlock>& rBlocks, const std::string& rType, std::size_t n,
                    std::int64_t tag, std::size_t num_tags, const std::int64_t* pTags,
                    const std::int64_t* pNodes) {
    if (rBlocks.empty() || rBlocks.back().mType != rType) {
        EBlock b;
        b.mType = rType;
        b.mN = n;
        rBlocks.push_back(std::move(b));
    }
    EBlock& cur = rBlocks.back();
    cur.mMinTags = std::min(cur.mMinTags, num_tags);
    std::int32_t phys = 0, geom = 0;
    std::int64_t part = 0, ghost = 0;
    gmsh22_decode_tags(num_tags, pTags, phys, geom, part, ghost, cur.mHasPart, cur.mHasGhost);
    cur.mTags.push_back(tag);
    cur.mPhysical.push_back(phys);
    cur.mGeometrical.push_back(geom);
    cur.mPart.push_back(part);
    cur.mGhost.push_back(ghost);
    const std::size_t at = cur.mConn.size();
    cur.mConn.resize(at + n);
    for (std::size_t j = 0; j < n; ++j)
        cur.mConn[at + j] = pNodes[j] - 1;
    ++cur.mCount;
}

// A whole token of Gmsh 2.2's `$Elements` as the serial loop's `TextStream`
// extraction reads it: a sign and up to 18 digits, nothing after them (a
// longer run, or anything else, is left to the serial loop).
bool gmsh22_int_token(std::string_view Token, std::int64_t& rOut) {
    std::size_t i = 0;
    bool neg = false;
    if (i < Token.size() && (Token[i] == '+' || Token[i] == '-')) {
        neg = Token[i] == '-';
        ++i;
    }
    if (i == Token.size() || Token.size() - i > 18)
        return false;
    std::int64_t v = 0;
    for (; i < Token.size(); ++i) {
        if (Token[i] < '0' || Token[i] > '9')
            return false;
        v = v * 10 + (Token[i] - '0');
    }
    rOut = neg ? -v : v;
    return true;
}

/**
 * Gmsh 2.2's ASCII `$Elements` rows, parsed in parallel (roadmap 5.7.2): one
 * line per element, `id type ntags tags... nodes...`. The lines are indexed
 * (a serial `memchr` walk), then parsed in parallel and checked; a serial
 * pass over their type gives the blocks `append_element` would open and each
 * row's place in its block; a last parallel pass fills them.
 * False, with the cursor and the blocks untouched, when the serial loop must
 * run instead: fewer lines than elements, or any line it would read
 * otherwise or reject -- a token that is not a whole integer, an unknown
 * type, a bad tag count or a short row -- so its values and its errors stand.
 */
bool gmsh22_parallel_elements(GmshCursor& rCur, std::size_t Total, std::vector<EBlock>& rBlocks) {
    if (!detail::chunked_parse_worthwhile(4 * Total))
        return false;
    const std::string_view text = rCur.Data();
    std::vector<std::size_t> starts(Total + 1);
    std::size_t pos = rCur.Pos();
    for (std::size_t e = 0; e < Total; ++e) {
        if (pos >= text.size())
            return false;
        starts[e] = pos;
        const std::size_t eol = text.find('\n', pos);
        pos = eol == std::string_view::npos ? text.size() : eol + 1;
    }
    starts[Total] = pos;
    // Line e as `read_line` returns it: no newline, one trailing '\r' dropped.
    const auto line = [&](std::size_t e) {
        std::string_view l = text.substr(starts[e], starts[e + 1] - starts[e]);
        if (!l.empty() && l.back() == '\n')
            l.remove_suffix(1);
        if (!l.empty() && l.back() == '\r')
            l.remove_suffix(1);
        return l;
    };
    // Calls rFn(index, value) for each token of `l`; false on a token that
    // is not a whole integer.
    const auto for_each_int = [](std::string_view l, auto&& rFn) {
        std::size_t p = 0, k = 0;
        for (;;) {
            while (p < l.size() && detail::text_is_blank(l[p]))
                ++p;
            if (p == l.size())
                return true;
            const std::size_t b = p;
            while (p < l.size() && !detail::text_is_blank(l[p]))
                ++p;
            std::int64_t v = 0;
            if (!gmsh22_int_token(l.substr(b, p - b), v))
                return false;
            if (!rFn(k++, v))
                return false;
        }
    };
    struct Head {
        const std::string* mType = nullptr;
        std::uint32_t mN = 0;
        std::uint32_t mNumTags = 0;
    };
    const auto& g2m = gmsh_to_meshio_type();
    const auto& nnpc = num_nodes_per_cell();
    std::vector<Head> heads(Total);
    std::atomic<bool> refused{false};
    parallel_for(
        Total,
        [&](std::size_t e) {
            if (refused.load())
                return;
            std::int64_t v[3] = {0, 0, 0};
            std::size_t count = 0;
            if (!for_each_int(line(e),
                              [&](std::size_t k, std::int64_t x) {
                                  if (k < 3)
                                      v[k] = x;
                                  count = k + 1;
                                  return true;
                              }) ||
                count < 3) {
                refused.store(true);
                return;
            }
            const auto it = g2m.find(static_cast<int>(v[1]));
            if (it == g2m.end() || v[2] < 0 || static_cast<std::uint64_t>(v[2]) > count) {
                refused.store(true);
                return;
            }
            const std::size_t n = static_cast<std::size_t>(nnpc.at(it->second));
            if (count < 3 + static_cast<std::size_t>(v[2]) + n) {
                refused.store(true);
                return;
            }
            heads[e] = {&it->second, static_cast<std::uint32_t>(n),
                        static_cast<std::uint32_t>(v[2])};
        },
        1024);
    if (refused.load())
        return false;
    // The blocks `append_element` would open, in order, and each row's.
    std::vector<std::uint32_t> block_of(Total);
    std::vector<std::size_t> row_of(Total);
    for (std::size_t e = 0; e < Total; ++e) {
        const Head& h = heads[e];
        if (rBlocks.empty() || rBlocks.back().mType != *h.mType) {
            EBlock b;
            b.mType = *h.mType;
            b.mN = h.mN;
            rBlocks.push_back(std::move(b));
        }
        rBlocks.back().mMinTags =
            std::min(rBlocks.back().mMinTags, static_cast<std::size_t>(h.mNumTags));
        block_of[e] = static_cast<std::uint32_t>(rBlocks.size() - 1);
        row_of[e] = rBlocks.back().mCount++;
    }
    for (EBlock& b : rBlocks) {
        b.mTags.resize(b.mCount, 0);
        b.mPhysical.resize(b.mCount, 0);
        b.mGeometrical.resize(b.mCount, 0);
        b.mPart.resize(b.mCount, 0);
        b.mGhost.resize(b.mCount, 0);
        b.mConn.resize(b.mCount * b.mN);
    }
    std::vector<std::uint8_t> row_has_part(Total, 0);
    std::vector<std::uint8_t> row_has_ghost(Total, 0);
    parallel_for(
        Total,
        [&](std::size_t e) {
            EBlock& b = rBlocks[block_of[e]];
            const std::size_t r = row_of[e];
            std::int64_t* conn = b.mConn.data() + r * b.mN;
            const std::size_t nt = heads[e].mNumTags, n = b.mN;
            std::vector<std::int64_t> tags(nt);
            for_each_int(line(e), [&](std::size_t k, std::int64_t x) {
                if (k < 3) {
                    if (k == 0)
                        b.mTags[r] = x;
                    return true;
                }
                if (k < 3 + nt)
                    tags[k - 3] = x;
                else if (k < 3 + nt + n)
                    conn[k - 3 - nt] = x - 1;
                else
                    return false;  // the rest is never read
                return true;
            });
            bool has_part = false, has_ghost = false;
            gmsh22_decode_tags(nt, tags.data(), b.mPhysical[r], b.mGeometrical[r], b.mPart[r],
                               b.mGhost[r], has_part, has_ghost);
            row_has_part[e] = has_part ? 1 : 0;
            row_has_ghost[e] = has_ghost ? 1 : 0;
        },
        1024);
    for (std::size_t e = 0; e < Total; ++e) {
        if (row_has_part[e])
            rBlocks[block_of[e]].mHasPart = true;
        if (row_has_ghost[e])
            rBlocks[block_of[e]].mHasGhost = true;
    }
    rCur.Seek(starts[Total]);
    return true;
}

void read_elements(GmshCursor& rCur, bool is_ascii, std::vector<EBlock>& rBlocks) {
    std::int64_t total = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    const auto& g2m = gmsh_to_meshio_type();
    const auto& nnpc = num_nodes_per_cell();

    if (is_ascii && gmsh22_parallel_elements(rCur, static_cast<std::size_t>(total), rBlocks)) {
        // parsed in parallel
    } else if (is_ascii) {
        std::vector<std::int64_t> v;
        // The type of the element before, which most share.
        auto it = g2m.end();
        std::size_t n = 0;
        for (std::int64_t e = 0; e < total; ++e) {
            const std::string_view line = rCur.Line(true);
            v.clear();
            bool ok = true;
            std::size_t p = 0;
            while (p < line.size()) {
                while (p < line.size() &&
                       (line[p] == ' ' || line[p] == '\t' || line[p] == '\r' || line[p] == '\n'))
                    ++p;
                if (p == line.size())
                    break;
                const std::size_t s = p;
                while (p < line.size() && line[p] != ' ' && line[p] != '\t' && line[p] != '\r' &&
                       line[p] != '\n')
                    ++p;
                std::int64_t x = 0;
                if (!gmsh22_int_token(line.substr(s, p - s), x)) {
                    ok = false;
                    break;
                }
                v.push_back(x);
            }
            if (!ok) {
                v.clear();
                detail::TextStream iss{std::string(line)};
                long long x = 0;
                while (iss >> x)
                    v.push_back(x);
            }
            detail::need_tokens(v, 3, "Gmsh");
            const int gtype = static_cast<int>(v[1]);
            if (it == g2m.end() || it->first != gtype) {
                it = g2m.find(gtype);
                if (it == g2m.end())
                    throw ReadError("Gmsh element type " + std::to_string(gtype) +
                                    " not supported by the C++ reader");
                n = static_cast<std::size_t>(nnpc.at(it->second));
            }
            if (v[2] < 0 || static_cast<std::uint64_t>(v[2]) > v.size())
                throw ReadError("Gmsh: bad tag count in $Elements");
            std::size_t num_tags = static_cast<std::size_t>(v[2]);
            detail::need_tokens(v, 3 + num_tags + n, "Gmsh");
            append_element(rBlocks, it->second, n, v[0], num_tags, v.data() + 3,
                           v.data() + 3 + num_tags);
        }
    } else {
        std::int64_t done = 0;
        while (done < total) {
            int gtype = rCur.read_i32();
            std::int32_t nelem = rCur.read_i32();
            std::int32_t num_tags = rCur.read_i32();
            auto it = g2m.find(gtype);
            if (it == g2m.end())
                throw ReadError("Gmsh element type " + std::to_string(gtype) +
                                " not supported by the C++ reader");
            std::size_t n = static_cast<std::size_t>(nnpc.at(it->second));
            // The counts come from the file: bound them by what is left of it.
            const std::size_t left = rCur.mBuf.size() - std::min(rCur.mPos, rCur.mBuf.size());
            const std::size_t nt = detail::checked_count(num_tags, left / 4, "Gmsh", "tag");
            detail::checked_count(nelem, left / ((1 + nt + n) * 4), "Gmsh", "element");
            std::vector<std::int64_t> tags(nt), nodes(n);
            for (std::int32_t k = 0; k < nelem; ++k) {
                const std::int32_t id = rCur.read_i32();
                for (std::int32_t j = 0; j < num_tags; ++j)
                    tags[static_cast<std::size_t>(j)] = rCur.read_i32();
                for (std::size_t j = 0; j < n; ++j)
                    nodes[j] = rCur.read_i32();
                append_element(rBlocks, it->second, n, id, static_cast<std::size_t>(num_tags),
                               tags.data(), nodes.data());
            }
            done += nelem;
        }
    }
    rCur.skip_to_end("Elements");
}

/// A `$NodeData`/`$ElementData` section as read: a row per entry, and the node or element tag
/// each row names.
struct GmshDataRaw {
    NDArray mData;
    std::vector<std::int64_t> mTags;
};

/**
 * @brief The data row of every entry of @p rTags (the file's node or element tags, in the order
 *        the mesh holds them): a view may cover part of the mesh, and Gmsh writes its rows in tag
 *        order, which is not the order of the elements of a file with several types per entity.
 *
 * Empty when the rows are in that order already, and when their tags are not the entries' (none
 * is, or there are as many rows as entries and yet an entry without one: a writer that numbers
 * the rows its own way): they are then taken by position. An entry without a row
 * gets `SIZE_MAX`, and the first row wins for a tag given twice. @p rWhat names the section in the
 * warning about rows naming nothing.
 */
std::vector<std::size_t> gmsh_rows_by_tag(const std::vector<std::int64_t>& rRowTags,
                                          const std::vector<std::int64_t>& rTags,
                                          const std::string& rWhat) {
    if (rRowTags.size() >= rTags.size() && std::equal(rTags.begin(), rTags.end(), rRowTags.begin()))
        return {};
    detail::FlatIdMap<std::size_t> row_of;
    row_of.Reserve(rRowTags.size());
    for (std::size_t i = 0; i < rRowTags.size(); ++i)
        row_of.Push(rRowTags[i], i);
    row_of.Finalize();
    std::vector<std::size_t> rows(rTags.size(), SIZE_MAX);
    std::vector<std::uint8_t> used(rRowTags.size(), 0);
    for (std::size_t i = 0; i < rTags.size(); ++i)
        if (const std::size_t* p_row = row_of.Find(rTags[i])) {
            rows[i] = *p_row;
            used[*p_row] = 1;
        }
    const auto named = static_cast<std::size_t>(std::count(used.begin(), used.end(), 1));
    if (named == 0 || (named < rTags.size() && rRowTags.size() >= rTags.size()))
        return {};
    if (named < row_of.Size())
        log::warn("Gmsh: {} row(s) of {} name no node or element of the file; dropped",
                  row_of.Size() - named, rWhat);
    return rows;
}

/// @p rRaw's values in the order of @p rTags (`gmsh_rows_by_tag`), NaN where it has none.
NDArray gmsh_data_by_tag(GmshDataRaw& rRaw, const std::vector<std::int64_t>& rTags,
                         const std::string& rName) {
    const auto rows = gmsh_rows_by_tag(rRaw.mTags, rTags, "'" + rName + "'");
    if (rows.empty())
        return std::move(rRaw.mData);
    const std::size_t nc = detail::cols(rRaw.mData);
    std::vector<std::size_t> shape = rRaw.mData.Shape();
    shape[0] = rows.size();
    NDArray out(DType::Float64, shape);
    const double* src = rRaw.mData.As<double>();
    double* dst = out.As<double>();
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (std::size_t c = 0; c < nc; ++c)
            dst[i * nc + c] = rows[i] == SIZE_MAX ? std::numeric_limits<double>::quiet_NaN()
                                                  : src[rows[i] * nc + c];
    return out;
}

/// The element tags of all blocks, in order.
template <class TBlocks>
std::vector<std::int64_t> gmsh_element_tags(const TBlocks& rBlocks) {
    std::vector<std::int64_t> tags;
    for (const auto& b : rBlocks)
        tags.insert(tags.end(), b.mTags.begin(), b.mTags.end());
    return tags;
}

/**
 * @brief Walk the blocks of a 4.2 data section: four counts (blocks, entries, smallest and largest
 * tag), then per block `numEntries(size_t)`, preceded in `$ElementNodeData` by `elementType(int)
 * nodesPerElement(int)`, all the block's tags and all its values.
 *
 * @p rTags and @p rValues get a block's entries appended; @p rBlock is called after each with the
 * node count (0 outside `$ElementNodeData`) and the number of entries.
 */
template <class TBlock>
void gmsh_read_data_blocks_42(GmshCursor& rCur, bool is_ascii, int data_size, bool PerNode,
                              std::size_t Components, std::vector<std::int64_t>& rTags,
                              std::vector<double>& rValues, TBlock&& rBlock) {
    const auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    const auto rd_int = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : rCur.read_i32();
    };
    if (Components > rCur.mBuf.size())
        throw ReadError("Gmsh: a data section has more components than the file bytes");
    const std::int64_t num_blocks = rCur.count(rd_size());
    rd_size();  // entries
    rd_size();  // min tag
    rd_size();  // max tag
    for (std::int64_t b = 0; b < num_blocks; ++b) {
        std::int64_t nodes = 0;
        if (PerNode) {
            rd_int();  // element type
            nodes = rCur.count(rd_int());
        }
        const std::int64_t entries = rCur.count(rd_size());
        for (std::int64_t k = 0; k < entries; ++k)
            rTags.push_back(rd_size());
        const std::size_t width = Components * (PerNode ? static_cast<std::size_t>(nodes) : 1u);
        // Every value takes at least a byte, so a larger product is a corrupt count.
        const std::size_t left = rCur.mBuf.size() - std::min(rCur.mPos, rCur.mBuf.size());
        if (entries > 0 && width > left / static_cast<std::size_t>(entries))
            throw ReadError("Gmsh: a data block holds more values than the file");
        const std::size_t values = width * static_cast<std::size_t>(entries);
        for (std::size_t k = 0; k < values; ++k)
            rValues.push_back(is_ascii ? rCur.next_double() : rCur.read_f64());
        rBlock(static_cast<std::size_t>(nodes), static_cast<std::size_t>(entries));
    }
}

// NodeData / ElementData
/**
 * @param rOpts when the section's name is not wanted, the value block is
 *        skipped wholesale via `skip_to_end` -- no allocation and no parsing of
 *        the `nitems * ncomp` values. The name sits at the top of the section,
 *        before the values, so this costs nothing to decide.
 */
/**
 * @param pTargetTime when non-null, a section whose first real tag (time
 *        value) does not exactly equal `*pTargetTime` is skipped wholesale
 *        (like an unwanted name) instead of the legacy "first section per
 *        name wins" rule -- how `read_gmsh`/`read_gmsh41_body` select one
 *        step of a transient file. `nullptr` reproduces the pre-v11.3.0
 *        default: every field's first section, in file order, wins.
 */
void read_data(GmshCursor& rCur, const std::string& rTag, bool is_ascii,
               std::unordered_map<std::string, GmshDataRaw>& rOut, const ReadOptions& rOpts,
               const double* pTargetTime, GmshMinor minor, int data_size) {
    std::int64_t num_str = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    std::string name;
    for (std::int64_t i = 0; i < num_str; ++i) {
        std::string s = gmsh_trim(rCur.read_line());
        if (i == 0) {
            // strip quotes
            std::size_t q1 = s.find('"'), q2 = s.rfind('"');
            name = (q1 != std::string::npos && q2 > q1) ? s.substr(q1 + 1, q2 - q1 - 1) : s;
        }
    }
    std::int64_t num_real = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    double time = 0.0;
    for (std::int64_t i = 0; i < num_real; ++i) {
        std::string s = gmsh_trim(rCur.read_line());
        if (i == 0) {
            const char* end = nullptr;
            time = detail::parse_double(s.c_str(), end);
            if (end == s.c_str())
                throw ReadError("Gmsh: expected a number for the data step's time value, got '" +
                                s + "'");
        }
    }
    const std::int64_t num_int = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    // The step index, component count and entity count below need at least
    // three; a file that gives fewer is corrupt, not merely light on tags.
    if (num_int < 3)
        throw ReadError("Gmsh: " + rTag + " needs at least 3 integer tags (step, components, " +
                        "entities), got " + std::to_string(num_int));
    std::vector<std::int64_t> itags(static_cast<std::size_t>(num_int));
    for (std::int64_t i = 0; i < num_int; ++i)
        itags[static_cast<std::size_t>(i)] = std::stoll(gmsh_trim(rCur.read_line()));
    if (itags[1] < 0 || itags[2] < 0)
        throw ReadError("Gmsh: " + rTag + " holds a negative component or entity count");
    if (itags[1] != 0 && itags[2] > std::numeric_limits<std::int64_t>::max() / itags[1])
        throw ReadError("Gmsh: " + rTag + "'s entity count overflows");
    // Every value below takes at least a byte of what is left of the file
    // (ascii) or of the section (binary); a bigger product is corruption, not
    // an allocation size -- the same rule `count()` applies to the counts
    // above it in this same section.
    rCur.count(itags[1] * itags[2]);
    std::size_t ncomp = static_cast<std::size_t>(itags[1]);
    std::size_t nitems = static_cast<std::size_t>(itags[2]);

    if (!rOpts.WantsAnyData() || !rOpts.WantsArray(name) ||
        (pTargetTime != nullptr && time != *pTargetTime)) {
        rCur.skip_to_end(rTag);  // never touch the nitems * ncomp values
        return;
    }

    GmshDataRaw raw;
    std::vector<double> blocks_42;
    if (minor == GmshMinor::V42) {
        gmsh_read_data_blocks_42(rCur, is_ascii, data_size, false, ncomp, raw.mTags, blocks_42,
                                 [](std::size_t, std::size_t) {});
        nitems = raw.mTags.size();
    }
    raw.mData = NDArray(DType::Float64, {nitems, ncomp});
    raw.mTags.resize(nitems);
    double* dp = raw.mData.As<double>();
    if (minor == GmshMinor::V42) {
        std::copy(blocks_42.begin(), blocks_42.end(), dp);
    } else if (is_ascii) {
        for (std::size_t i = 0; i < nitems; ++i) {
            raw.mTags[i] = rCur.next_int();
            for (std::size_t c = 0; c < ncomp; ++c)
                dp[i * ncomp + c] = rCur.next_double();
        }
    } else {
        for (std::size_t i = 0; i < nitems; ++i) {
            raw.mTags[i] = rCur.read_i32();
            for (std::size_t c = 0; c < ncomp; ++c)
                dp[i * ncomp + c] = rCur.read_f64();
        }
    }
    rCur.skip_to_end(rTag);
    if (ncomp == 1)
        raw.mData.Reshape({nitems});
    if (pTargetTime != nullptr)
        rOut.insert_or_assign(name, std::move(raw));  // exactly one section per name matches
    else
        rOut.emplace(name, std::move(raw));  // legacy: first section per name wins
}

/// The `cell_data` name prefix of a `$ElementNodeData` section (a value per element per node),
/// and of the `field_data` entry holding its component count; twins of `ELEMENT_NODE_PREFIX` and
/// `ELEMENT_NODE_COMPONENTS` in `gmsh/common.py`.
constexpr const char* kGmshElementNodePrefix = "gmsh:element_node:";
constexpr const char* kGmshElementNodeComponents = "gmsh:element_node_components:";

/// One `$ElementNodeData` section as read: a row per element, padded with NaN to the widest.
struct GmshElementNodeRaw {
    NDArray mData;
    std::vector<std::size_t> mLens;   ///< each row's real width (nodes * components)
    std::vector<std::int64_t> mTags;  ///< the element tag each row names
    std::int64_t mComponents = 1;
};

/// A `$ElementNodeData` section, the way `read_data` reads `$ElementData` (name filter, time
/// step selection) but with a node count in front of every element's values.
void read_element_node_data(GmshCursor& rCur, bool is_ascii,
                            std::unordered_map<std::string, GmshElementNodeRaw>& rOut,
                            const ReadOptions& rOpts, const double* pTargetTime, GmshMinor minor,
                            int data_size) {
    const std::string tag = "ElementNodeData";
    std::int64_t num_str = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    std::string name;
    for (std::int64_t i = 0; i < num_str; ++i) {
        std::string s = gmsh_trim(rCur.read_line());
        if (i == 0) {
            std::size_t q1 = s.find('"'), q2 = s.rfind('"');
            name = (q1 != std::string::npos && q2 > q1) ? s.substr(q1 + 1, q2 - q1 - 1) : s;
        }
    }
    std::int64_t num_real = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    double time = 0.0;
    for (std::int64_t i = 0; i < num_real; ++i) {
        std::string s = gmsh_trim(rCur.read_line());
        if (i == 0) {
            const char* end = nullptr;
            time = detail::parse_double(s.c_str(), end);
            if (end == s.c_str())
                throw ReadError("Gmsh: expected a number for the data step's time value, got '" +
                                s + "'");
        }
    }
    const std::int64_t num_int = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    if (num_int < 3)
        throw ReadError("Gmsh: ElementNodeData needs at least 3 integer tags");
    std::vector<std::int64_t> itags(static_cast<std::size_t>(num_int));
    for (std::int64_t i = 0; i < num_int; ++i)
        itags[static_cast<std::size_t>(i)] = std::stoll(gmsh_trim(rCur.read_line()));
    if (itags[1] < 1 || itags[2] < 0)
        throw ReadError("Gmsh: ElementNodeData holds a bad component or entity count");
    rCur.count(itags[2]);
    const std::size_t ncomp = static_cast<std::size_t>(itags[1]);
    std::size_t nitems = static_cast<std::size_t>(itags[2]);
    if (!rOpts.WantsAnyData() || !rOpts.WantsArray(std::string(kGmshElementNodePrefix) + name) ||
        (pTargetTime != nullptr && time != *pTargetTime) ||
        (pTargetTime == nullptr && rOut.count(name))) {
        rCur.skip_to_end(tag);
        return;
    }
    std::vector<std::vector<double>> rows(nitems);
    std::vector<std::int64_t> row_tags(nitems);
    std::size_t widest = 0;
    if (minor == GmshMinor::V42) {
        rows.clear();
        row_tags.clear();
        std::vector<double> values;
        gmsh_read_data_blocks_42(rCur, is_ascii, data_size, true, ncomp, row_tags, values,
                                 [&](std::size_t Nodes, std::size_t Entries) {
                                     const auto width = static_cast<std::ptrdiff_t>(Nodes * ncomp);
                                     for (std::size_t e = 0; e < Entries; ++e) {
                                         const auto at = values.begin() +
                                                         static_cast<std::ptrdiff_t>(e) * width;
                                         rows.emplace_back(at, at + width);
                                     }
                                     if (Entries > 0)
                                         widest = std::max(widest, Nodes * ncomp);
                                     values.clear();
                                 });
        nitems = 0;
    }
    for (std::size_t i = 0; i < nitems; ++i) {
        std::int64_t nodes = 0;
        if (is_ascii) {
            row_tags[i] = rCur.next_int();
            nodes = rCur.next_int();
        } else {
            row_tags[i] = rCur.read_i32();
            nodes = rCur.read_i32();
        }
        if (nodes < 0)
            throw ReadError("Gmsh: ElementNodeData has a negative node count");
        rCur.count(nodes);
        rows[i].resize(static_cast<std::size_t>(nodes) * ncomp);
        for (double& v : rows[i])
            v = is_ascii ? rCur.next_double() : rCur.read_f64();
        widest = std::max(widest, rows[i].size());
    }
    rCur.skip_to_end(tag);
    nitems = rows.size();
    GmshElementNodeRaw raw;
    raw.mComponents = static_cast<std::int64_t>(ncomp);
    raw.mTags = std::move(row_tags);
    raw.mData = NDArray(DType::Float64, {nitems, widest});
    double* dp = raw.mData.As<double>();
    std::fill(dp, dp + nitems * widest, std::nan(""));
    for (std::size_t i = 0; i < nitems; ++i) {
        raw.mLens.push_back(rows[i].size());
        std::copy(rows[i].begin(), rows[i].end(), dp + i * widest);
    }
    rOut.insert_or_assign(name, std::move(raw));
}

/// The `$ElementNodeData` arrays of a read as per-block cell data (each block trimmed to the width
/// its own rows have) plus their component counts as `field_data`.
template <class TBlocks>
void gmsh_add_element_node_data(Mesh& rMesh,
                                std::unordered_map<std::string, GmshElementNodeRaw>& rRaw,
                                const TBlocks& rBlocks) {
    if (rRaw.empty())
        return;
    const std::vector<std::int64_t> tags = gmsh_element_tags(rBlocks);
    const std::size_t total = tags.size();
    for (auto& [name, raw] : rRaw) {
        const auto rows = gmsh_rows_by_tag(raw.mTags, tags, "'" + name + "'");
        // The row of element r, and its width: 0 for one the section does not hold.
        const auto row_of = [&rows](std::size_t r) { return rows.empty() ? r : rows[r]; };
        const auto& lens = raw.mLens;
        const auto len_of = [&](std::size_t r) {
            const std::size_t row = row_of(r);
            return row == SIZE_MAX ? 0 : lens[row];
        };
        if (rows.empty() && raw.mLens.size() < total)
            throw ReadError(
                "Gmsh: element-node data has fewer rows than the elements it "
                "annotates");
        const std::size_t width = raw.mData.Shape().size() >= 2 ? raw.mData.Shape()[1] : 0;
        std::vector<NDArray> per_block;
        std::size_t offset = 0;
        std::size_t max_nodes = 0;
        for (const auto& b : rBlocks) {
            std::size_t block_width = 0;
            for (std::size_t r = 0; r < b.mCount; ++r) {
                const std::size_t len = len_of(offset + r);
                if (len == 0)
                    continue;
                if (block_width != 0 && len != block_width)
                    throw ReadError("Gmsh: element-node rows of one block differ in length");
                block_width = len;
            }
            if (raw.mComponents > 0 && block_width > 0 &&
                block_width % static_cast<std::size_t>(raw.mComponents) == 0)
                max_nodes =
                    std::max(max_nodes, block_width / static_cast<std::size_t>(raw.mComponents));
            NDArray blk(DType::Float64, {b.mCount, block_width});
            double* bp = blk.As<double>();
            // Through a plain reference: GCC 11 reads `raw.mData.As<double>()` on a
            // captured structured binding as a comparison (roadmap 3.15.4).
            const NDArray& raw_data = raw.mData;
            const double* src = raw_data.As<double>();
            for (std::size_t r = 0; r < b.mCount; ++r) {
                if (len_of(offset + r) == 0) {
                    std::fill(bp + r * block_width, bp + (r + 1) * block_width, std::nan(""));
                    continue;
                }
                const double* row = src + row_of(offset + r) * width;
                std::copy(row, row + block_width, bp + r * block_width);
            }
            per_block.push_back(std::move(blk));
            offset += b.mCount;
        }
        const std::string cd_key = std::string(kGmshElementNodePrefix) + name;
        rMesh.AddCellData(cd_key, std::move(per_block));
        NDArray comp(DType::Int64, {1});
        *comp.As<std::int64_t>() = raw.mComponents;
        rMesh.AddFieldData(std::string(kGmshElementNodeComponents) + name, std::move(comp));
        if (max_nodes > 0 && raw.mComponents > 0)
            detail::set_ip_layout(rMesh, cd_key, static_cast<std::int64_t>(max_nodes),
                                  raw.mComponents, 0);
    }
}

NDArray slice_rows(const NDArray& rA, std::size_t r0, std::size_t r1) {
    // Cell data shorter than the elements it annotates is corrupt input: the
    // range must lie inside the array. Checked before anything is allocated
    // or copied (fuzz shard 3 read 192 bytes past a 96-byte array).
    const std::size_t nrows = rA.Shape().empty() ? 0 : rA.Shape()[0];
    if (r0 > r1 || r1 > nrows)
        throw ReadError("Gmsh: cell data has fewer values than the elements it annotates");
    std::size_t nc = detail::cols(rA);
    std::size_t isz = dtype_size(rA.Dtype());
    std::vector<std::size_t> shape = rA.Shape();
    shape[0] = r1 - r0;
    NDArray out(rA.Dtype(), shape);
    // A zero-width array has null buffers: copy only a non-empty range, since
    // memcpy with a null pointer is undefined even for zero bytes (UBSan's nonnull).
    const std::size_t bytes = r1 > r0 ? (r1 - r0) * nc * isz : 0;
    if (bytes > 0)
        std::memcpy(out.Data(), rA.Data() + r0 * nc * isz, bytes);
    return out;
}

/// The `$NodeData` arrays of a read as point data. @p rTags are the nodes' tags less @p Shift.
void gmsh_add_point_data(Mesh& rMesh, std::unordered_map<std::string, GmshDataRaw>& rRaw,
                         const std::vector<std::int64_t>& rTags, std::int64_t Shift) {
    if (rRaw.empty())
        return;
    std::vector<std::int64_t> tags(rTags);
    for (std::int64_t& t : tags)
        t += Shift;
    for (auto& [name, raw] : rRaw)
        rMesh.AddPointData(name, gmsh_data_by_tag(raw, tags, name));
}

/// The `$ElementData` arrays of a read as per-block cell data.
template <class TBlocks>
void gmsh_add_cell_data(Mesh& rMesh, std::unordered_map<std::string, GmshDataRaw>& rRaw,
                        const TBlocks& rBlocks) {
    if (rRaw.empty())
        return;
    const std::vector<std::int64_t> tags = gmsh_element_tags(rBlocks);
    for (auto& [name, raw] : rRaw) {
        const NDArray data = gmsh_data_by_tag(raw, tags, name);
        std::vector<NDArray> per_block;
        std::size_t offset = 0;
        for (const auto& b : rBlocks) {
            per_block.push_back(slice_rows(data, offset, offset + b.mCount));
            offset += b.mCount;
        }
        rMesh.AddCellData(name, std::move(per_block));
    }
}

// ---- versions 4.0 / 4.1 -------------------------------------------------------

// 4.0's binary counts are unsigned long (4 or 8 bytes on the producer),
// while its tags are int32 and its header reports sizeof(double), not the
// count width. 4.1 reports the size_t width and uses it for tags too.
void gmsh_finish_section_4(GmshCursor& rCur, const std::string& rName, bool version40) {
    if (version40) {
        if (rCur.next_nonblank() != "$End" + rName)
            throw ReadError("Gmsh: expected $End" + rName);
    } else {
        rCur.skip_to_end(rName);
    }
}

struct E41 {
    std::string mType;
    std::size_t mN = 0;
    std::size_t mCount = 0;
    int mEntityDim = 0;
    int mEntityTag = 0;
    std::int32_t mPhysicalTag = 0;  // 0 == gmsh's "no physical group"
    std::vector<std::int32_t> mBounding;
    std::vector<std::int64_t> mTags;  // the file's element tag per element (for $GhostElements)
    NDArray mConn;                    // (count, n) Int64, 0-based gmsh node ids; moved into the
                                      // cell block directly when the tag remap is the identity.
    // $Polytopes blocks instead of mConn: every row's nodes, where each row (a polygon, or a
    // face) starts, and for polyhedra where each cell's faces start.
    std::vector<std::int64_t> mFlat, mRowOffsets, mFaceOffsets;
};

/**
 * @brief `$Entities` physical tags and bounding entities.
 *
 * Both arrays are indexed `[0..3]` by entity **dimension** -- which the section
 * never states, being implicit in its ordering (points, curves, surfaces,
 * volumes) -- and then keyed by entity tag.
 *
 * `$Entities` is the only place format 4.1 records physical-group membership:
 * an `$Elements` block names an `(entityDim, entityTag)` pair and the physical
 * tag lives on the entity, so without this section a 4.1 file has no
 * `gmsh:physical` and therefore no named regions.
 */
struct GmshEntities41 {
    std::array<std::unordered_map<std::int32_t, std::vector<std::int32_t>>, 4> mPhysical;
    std::array<std::unordered_map<std::int32_t, std::vector<std::int32_t>>, 4> mBounding;
    /// Whether any entity in the file carries a physical tag at all.
    bool mAnyPhysical = false;
};

/// The entity's first physical tag and its bounding entities, for a block on it.
void gmsh_block_entity_41(E41& rBlock, const GmshEntities41* pEntities) {
    if (!pEntities || rBlock.mEntityDim < 0 || rBlock.mEntityDim > 3)
        return;
    const std::size_t dz = static_cast<std::size_t>(rBlock.mEntityDim);
    // Only the first physical tag: a gmsh entity may carry several, but one
    // cell_data column can hold one. The Python reference makes the same choice.
    const auto pit = pEntities->mPhysical[dz].find(rBlock.mEntityTag);
    if (pit != pEntities->mPhysical[dz].end() && !pit->second.empty())
        rBlock.mPhysicalTag = pit->second[0];
    const auto bit = pEntities->mBounding[dz].find(rBlock.mEntityTag);
    if (dz > 0 && bit != pEntities->mBounding[dz].end())
        rBlock.mBounding = bit->second;
}

/**
 * @brief Parse `$Entities` (format 4.1).
 *
 * Layout, per dimension `d`, after the four `size_t` per-dimension counts:
 * `tag(int32)`, a bounding box of **3** doubles for `d == 0` and **6**
 * otherwise (discarded -- the reader has nowhere to put it and gmsh recomputes
 * it), `numPhysicalTags(size_t)` then that many `int32`, and for `d > 0`
 * `numBounding(size_t)` then that many `int32`. Bounding-entity tags are
 * **signed**: the sign carries the boundary's orientation. Version 4.2 adds
 * `numEmbedded(size_t)` and that many `(dim, tag)` pairs of `int32`, which are
 * skipped like the bounding box.
 *
 * Deliberately serial -- the section is tiny next to `$Nodes`/`$Elements` and
 * the work is hash-map inserts.
 */
GmshEntities41 read_entities_41(GmshCursor& rCur, bool is_ascii, int data_size, GmshMinor minor) {
    const bool version40 = minor == GmshMinor::V40;
    auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    auto rd_int = [&]() -> std::int32_t {
        if (!is_ascii)
            return rCur.read_i32();
        return version40 ? detail::checked_integer<std::int32_t>(rCur.next_double(), "Gmsh")
                         : static_cast<std::int32_t>(rCur.next_int());
    };
    auto skip_dbl = [&](int n) {
        if (is_ascii) {
            // The ascii body is a whitespace token stream, so the coordinates
            // still have to be consumed even though they are thrown away.
            for (int i = 0; i < n; ++i)
                rCur.next_double();
        } else {
            rCur.skip(static_cast<std::size_t>(n) * 8);
        }
    };

    GmshEntities41 out;
    std::array<std::int64_t, 4> counts{};
    for (int d = 0; d < 4; ++d)
        counts[static_cast<std::size_t>(d)] = rCur.count(rd_size());

    for (int d = 0; d < 4; ++d) {
        const std::size_t dz = static_cast<std::size_t>(d);
        for (std::int64_t i = 0; i < counts[dz]; ++i) {
            const std::int32_t tag = rd_int();
            skip_dbl(d == 0 && !version40 ? 3 : 6);  // 4.0 has six doubles even for points
            const std::int64_t num_phys = rCur.count(rd_size());
            if (num_phys > 0) {
                std::vector<std::int32_t> phys(static_cast<std::size_t>(num_phys));
                for (std::int64_t k = 0; k < num_phys; ++k)
                    phys[static_cast<std::size_t>(k)] = rd_int();
                out.mAnyPhysical = true;
                out.mPhysical[dz].emplace(tag, std::move(phys));
            }
            if (d > 0) {
                const std::int64_t num_bnd = rCur.count(rd_size());
                std::vector<std::int32_t> bnd(static_cast<std::size_t>(num_bnd));
                for (std::int64_t k = 0; k < num_bnd; ++k)
                    bnd[static_cast<std::size_t>(k)] = rd_int();
                out.mBounding[dz].emplace(tag, std::move(bnd));
                if (minor == GmshMinor::V42)
                    for (std::int64_t k = rCur.count(rd_size()) * 2; k > 0; --k)
                        rd_int();
            }
        }
    }
    gmsh_finish_section_4(rCur, "Entities", version40);
    return out;
}

/// `rParams` gets the parametric coordinates of the nodes of parametric blocks (`u`
/// on a curve, `u v` on a surface, `u v w` in a volume: as many as the entity's
/// dimension), three per node in file order, NaN where a node has fewer; it stays
/// empty when no block is parametric.
void read_nodes_41(GmshCursor& rCur, bool is_ascii, int data_size, NDArray& rPoints,
                   std::vector<std::int64_t>& rTags,
                   std::vector<std::array<std::int64_t, 2>>& rDimTags, bool version40,
                   std::vector<double>& rParams) {
    auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    auto rd_int = [&]() -> int {
        if (!is_ascii)
            return rCur.read_i32();
        return version40 ? detail::checked_integer<std::int32_t>(rCur.next_double(), "Gmsh")
                         : static_cast<int>(rCur.next_int());
    };
    auto rd_dbl = [&]() -> double { return is_ascii ? rCur.next_double() : rCur.read_f64(); };

    std::int64_t num_blocks = rCur.count(rd_size());
    std::int64_t num_nodes = rCur.count(rd_size());
    if (version40 && !is_ascii)
        detail::checked_count(num_nodes, (rCur.mBuf.size() - rCur.mPos) / 28, "Gmsh", "node");
    if (!version40) {
        rd_size();  // min tag
        rd_size();  // max tag
    }
    rPoints = NDArray(DType::Float64, {static_cast<std::size_t>(num_nodes), 3});
    rTags.resize(static_cast<std::size_t>(num_nodes));
    if (!version40)
        rDimTags.resize(static_cast<std::size_t>(num_nodes));
    double* pp = rPoints.As<double>();

    std::size_t idx = 0;
    for (std::int64_t b = 0; b < num_blocks; ++b) {
        int dim = rd_int();
        int entity_tag = rd_int();
        if (version40) {
            std::swap(dim, entity_tag);  // 4.0: tagEntity, dimEntity
            if (dim < 0 || dim > 3)
                throw ReadError("Gmsh: node entity dimension outside 0..3");
        }
        const int parametric = rd_int();
        if (parametric != 0 && parametric != 1)
            throw ReadError("Gmsh: a node block's parametric flag is not 0 or 1");
        if (parametric && version40)
            throw ReadError("Gmsh: parametric nodes are read in MSH 4.1 files, not 4.0");
        // A parametric node carries as many parameters as its entity's dimension.
        const std::size_t nparam = parametric ? static_cast<std::size_t>(dim) : 0;
        if (nparam > 3)
            throw ReadError("Gmsh: node entity dimension outside 0..3");
        std::int64_t nb = rCur.count(rd_size());
        const std::size_t nbz = static_cast<std::size_t>(nb);
        if (idx + nbz > static_cast<std::size_t>(num_nodes))
            throw ReadError("Gmsh: $Nodes blocks hold more nodes than declared");
        const auto rd_params = [&](std::size_t Node) {
            if (rParams.empty())
                rParams.assign(static_cast<std::size_t>(num_nodes) * 3,
                               std::numeric_limits<double>::quiet_NaN());
            for (std::size_t c = 0; c < nparam; ++c)
                rParams[(Node * 3) + c] = rd_dbl();
        };
        if (nparam > 0) {
            // Parametric blocks go through the serial reads: each node's record is
            // longer than the bulk paths below assume.
            if (!is_ascii)
                rCur.need(nbz * ((version40 ? 4 : static_cast<std::size_t>(data_size)) +
                                 ((3 + nparam) * 8)));
            if (!version40)
                for (std::size_t i = 0; i < nbz; ++i)
                    rTags[idx + i] = gmsh_row_of_tag(rd_size());
            for (std::size_t i = 0; i < nbz; ++i) {
                if (version40) {
                    const std::int64_t tag = rd_int();
                    if (tag < 1)
                        throw ReadError("Gmsh: a node tag below 1");
                    rTags[idx + i] = gmsh_row_of_tag(tag);
                }
                for (std::size_t c = 0; c < 3; ++c)
                    pp[(idx + i) * 3 + c] = rd_dbl();
                rd_params(idx + i);
            }
        } else if (version40) {
            // 4.0 interleaves int32 tags with coordinates, rather than
            // storing the two separate lists introduced by 4.1.
            if (!is_ascii)
                rCur.need(nbz * 28);
            for (std::size_t i = 0; i < nbz; ++i) {
                const std::int64_t tag = rd_int();
                if (tag < 1)
                    throw ReadError("Gmsh: a node tag below 1");
                rTags[idx + i] = gmsh_row_of_tag(tag);
                for (std::size_t c = 0; c < 3; ++c)
                    pp[(idx + i) * 3 + c] = rd_dbl();
            }
        } else if (!is_ascii && data_size == 8 && nbz > 0) {
            rCur.need(nbz * 4 * 8);
            // Contiguous: bulk-copy tags (u64) and coords (3*f64).
            std::memcpy(&rTags[idx], rCur.mBuf.data() + rCur.mPos, nbz * 8);
            rCur.mPos += nbz * 8;
            if (rCur.mSwap)
                gmsh_swap_all(reinterpret_cast<char*>(&rTags[idx]), nbz);
            for (std::size_t i = 0; i < nbz; ++i)
                rTags[idx + i] = gmsh_row_of_tag(rTags[idx + i]);
            std::memcpy(pp + idx * 3, rCur.mBuf.data() + rCur.mPos, nbz * 3 * 8);
            if (rCur.mSwap)
                gmsh_swap_all(reinterpret_cast<char*>(pp + idx * 3), nbz * 3);
            rCur.mPos += nbz * 3 * 8;
        } else {
            // The chunked parse runs on ascii input only; the serial loop takes
            // what it leaves (binary input, or a chunk it refused).
            bool tags_parsed = false;
            if (is_ascii)
                tags_parsed = rCur.parallel_numbers(nbz, [&](std::size_t i, double x) {
                    std::int64_t tag = 0;
                    if (!GmshCursor::IntegerOf(x, tag))
                        return false;
                    rTags[idx + i] = gmsh_row_of_tag(tag);
                    return true;
                });
            if (!tags_parsed) {
                for (std::int64_t i = 0; i < nb; ++i)
                    rTags[idx + static_cast<std::size_t>(i)] = gmsh_row_of_tag(rd_size());
            }
            bool coords_parsed = false;
            if (is_ascii)
                coords_parsed = rCur.parallel_numbers(nbz * 3, [&](std::size_t i, double x) {
                    pp[idx * 3 + i] = x;
                    return true;
                });
            if (!coords_parsed) {
                for (std::int64_t i = 0; i < nb; ++i) {
                    pp[(idx + static_cast<std::size_t>(i)) * 3 + 0] = rd_dbl();
                    pp[(idx + static_cast<std::size_t>(i)) * 3 + 1] = rd_dbl();
                    pp[(idx + static_cast<std::size_t>(i)) * 3 + 2] = rd_dbl();
                }
            }
        }
        if (!version40)
            for (std::int64_t i = 0; i < nb; ++i)
                rDimTags[idx + static_cast<std::size_t>(i)] = {dim, entity_tag};
        idx += static_cast<std::size_t>(nb);
    }
    if (version40 && idx != static_cast<std::size_t>(num_nodes))
        throw ReadError("Gmsh: $Nodes blocks hold fewer nodes than declared");
    gmsh_finish_section_4(rCur, "Nodes", version40);
}

/**
 * @brief Parse `$Elements` (format 4.1).
 *
 * @param pEntities the file's `$Entities`, or `nullptr` when it had none. Real
 *        gmsh files always emit `$Entities` first, so resolving each block's
 *        physical tag inline is safe -- the same section ordering the Python
 *        reference assumes.
 */
void read_elements_41(GmshCursor& rCur, bool is_ascii, int data_size, std::vector<E41>& rBlocks,
                      const GmshEntities41* pEntities, bool version40) {
    auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    auto rd_int = [&]() -> int {
        if (!is_ascii)
            return rCur.read_i32();
        return version40 ? detail::checked_integer<std::int32_t>(rCur.next_double(), "Gmsh")
                         : static_cast<int>(rCur.next_int());
    };

    std::int64_t num_blocks = rCur.count(rd_size());
    const std::int64_t total = rd_size();
    if (version40)
        rCur.count(total);
    else {
        rd_size();  // min tag
        rd_size();  // max tag
    }
    std::int64_t done = 0;
    const auto& g2m = gmsh_to_meshio_type();
    const auto& nnpc = num_nodes_per_cell();

    for (std::int64_t b = 0; b < num_blocks; ++b) {
        int entity_dim = rd_int();
        int entity_tag = rd_int();
        if (version40) {
            std::swap(entity_dim, entity_tag);
            if (entity_dim < 0 || entity_dim > 3)
                throw ReadError("Gmsh: element entity dimension outside 0..3");
        }
        int etype = rd_int();
        std::int64_t num_ele = rCur.count(rd_size());
        if (version40 && num_ele > total - done)
            throw ReadError("Gmsh: $Elements blocks hold more elements than declared");
        if (version40)
            done += num_ele;
        auto it = g2m.find(etype);
        if (it == g2m.end())
            throw ReadError("Gmsh element type " + std::to_string(etype) +
                            " not supported by the C++ reader");
        std::size_t n = static_cast<std::size_t>(nnpc.at(it->second));
        E41 blk;
        blk.mType = it->second;
        blk.mN = n;
        blk.mCount = static_cast<std::size_t>(num_ele);
        blk.mEntityDim = entity_dim;
        blk.mEntityTag = entity_tag;
        gmsh_block_entity_41(blk, pEntities);
        const std::size_t nez = static_cast<std::size_t>(num_ele);
        if (version40 && !is_ascii)
            detail::checked_count(nez, (rCur.mBuf.size() - rCur.mPos) / ((n + 1) * 4), "Gmsh",
                                  "element");
        blk.mConn = NDArray(DType::Int64, {nez, n});
        std::int64_t* dst = blk.mConn.As<std::int64_t>();
        blk.mTags.assign(nez, 0);
        std::int64_t* tag_dst = blk.mTags.data();
        bool parsed = false;
        if (!is_ascii && data_size == 8 && !version40) {
            // Each element is [tag, node0..node(n-1)] u64,
            // contiguous. Decode the nodes straight from the slurped buffer into
            // the owning connectivity array (drop the tag), one parallel pass.
            const std::size_t stride = n + 1;
            rCur.need(nez * stride * 8);
            const char* base = rCur.mBuf.data() + rCur.mPos;
            parallel_for_bw(nez, [&](std::size_t e) {
                const char* row = base + (e * stride + 1) * 8;  // skip element tag
                tag_dst[e] = rCur.Load<std::int64_t>(base + e * stride * 8);
                for (std::size_t j = 0; j < n; ++j)
                    dst[e * n + j] = gmsh_row_of_tag(rCur.Load<std::int64_t>(row + j * 8));
            });
            rCur.mPos += nez * stride * 8;
            parsed = true;
        } else if (is_ascii) {
            parsed = rCur.parallel_numbers(nez * (n + 1), [&](std::size_t k, double x) {
                // [tag, node0..node(n-1)] per element: the tag is read as the
                // serial loop reads it and dropped; a node tag the serial loop
                // would reject refuses the chunked parse.
                const std::size_t e = k / (n + 1), j = k % (n + 1);
                std::int64_t tag = 0;
                if (version40) {
                    std::int32_t t32 = 0;
                    if (!GmshCursor::IntegerOf(x, t32) || (j != 0 && t32 < 1))
                        return false;
                    tag = t32;
                } else if (!GmshCursor::IntegerOf(x, tag)) {
                    return false;
                }
                if (j == 0)
                    tag_dst[e] = tag;
                else
                    dst[e * n + j - 1] = gmsh_row_of_tag(tag);
                return true;
            });
        }
        if (!parsed) {
            if (version40 && !is_ascii)
                rCur.need(nez * (n + 1) * 4);
            std::size_t p = 0;
            for (std::int64_t e = 0; e < num_ele; ++e) {
                tag_dst[e] = version40 ? rd_int() : rd_size();
                for (std::size_t j = 0; j < n; ++j) {
                    const std::int64_t tag = version40 ? rd_int() : rd_size();
                    if (version40 && tag < 1)
                        throw ReadError("Gmsh: an element node tag below 1");
                    dst[p++] = gmsh_row_of_tag(tag);
                }
            }
        }
        rBlocks.push_back(std::move(blk));
    }
    if (version40 && done != total)
        throw ReadError("Gmsh: $Elements blocks hold fewer elements than declared");
    gmsh_finish_section_4(rCur, "Elements", version40);
}

/**
 * @brief The blocks of `$Elements` and `$Polytopes` in one order, as positions in the file's: each
 * section keeps its own, and a polytope block precedes the element blocks whose first tag is
 * larger. The writer tags the cells in the mesh's order, so its block order comes back.
 */
std::vector<std::size_t> gmsh_block_order_42(const std::vector<std::int64_t>& rFirstTags,
                                             const std::vector<std::uint8_t>& rPolytope) {
    std::vector<std::size_t> elements, polytopes, out;
    for (std::size_t b = 0; b < rPolytope.size(); ++b)
        (rPolytope[b] ? polytopes : elements).push_back(b);
    std::size_t p = 0;
    for (const std::size_t e : elements) {
        while (p < polytopes.size() && rFirstTags[polytopes[p]] < rFirstTags[e])
            out.push_back(polytopes[p++]);
        out.push_back(e);
    }
    out.insert(out.end(), polytopes.begin() + static_cast<std::ptrdiff_t>(p), polytopes.end());
    return out;
}

/// @p rBlocks, parallel to the arguments of @ref gmsh_block_order_42, in that order.
template <class TBlock>
void gmsh_reorder_blocks(std::vector<TBlock>& rBlocks, const std::vector<std::size_t>& rOrder) {
    std::vector<TBlock> out;
    out.reserve(rBlocks.size());
    for (const std::size_t b : rOrder)
        out.push_back(std::move(rBlocks[b]));
    rBlocks = std::move(out);
}

constexpr int kGmshPolygon = 34;
constexpr int kGmshPolyhedron = 35;

/// A `$Polytopes` block's header (format 4.2): its entity, how many cells it holds, and how many
/// integers their records take together.
struct GmshPolytopeBlock {
    int mEntityDim = 0;
    std::int32_t mEntityTag = 0;
    bool mPolyhedra = false;
    std::size_t mCount = 0;
    std::size_t mLength = 0;
};

/**
 * @brief Walk `$Polytopes` (format 4.2): the section's four counts, then per block
 * `entityDim(int) entityTag(int) elementType(int) numCells(size_t)`, the `numCells + 1` offsets
 * of the cells' records and the records, all `size_t`.
 *
 * @p rRecord is called once per cell with the block's header and a reader of its next integer.
 */
template <class TBlock, class TRecord>
void gmsh_walk_polytopes(GmshCursor& rCur, bool is_ascii, int data_size, TBlock&& rBlock,
                         TRecord&& rRecord) {
    const auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    const auto rd_int = [&]() -> std::int32_t {
        return is_ascii ? static_cast<std::int32_t>(rCur.next_int()) : rCur.read_i32();
    };
    const std::int64_t num_blocks = rCur.count(rd_size());
    rd_size();  // number of polytopes
    rd_size();  // min tag
    rd_size();  // max tag
    for (std::int64_t b = 0; b < num_blocks; ++b) {
        GmshPolytopeBlock head;
        head.mEntityDim = rd_int();
        head.mEntityTag = rd_int();
        const std::int32_t type = rd_int();
        if (type != kGmshPolygon && type != kGmshPolyhedron)
            throw ReadError("Gmsh: $Polytopes holds elements of type " + std::to_string(type));
        head.mPolyhedra = type == kGmshPolyhedron;
        head.mCount = static_cast<std::size_t>(rCur.count(rd_size()));
        for (std::size_t c = 0; c <= head.mCount; ++c)
            head.mLength = static_cast<std::size_t>(rCur.count(rd_size()));
        rBlock(head);
        std::size_t used = 0;
        const auto next = [&]() {
            if (used++ == head.mLength)
                throw ReadError("Gmsh: $Polytopes records run past their last offset");
            return rd_size();
        };
        for (std::size_t c = 0; c < head.mCount; ++c)
            rRecord(head, next);
        if (used != head.mLength)
            throw ReadError("Gmsh: $Polytopes records end before their last offset");
    }
    rCur.skip_to_end("Polytopes");
}

/// `$Polytopes` into ragged blocks. The simplices a polytope may carry are its subdivision, which
/// nothing here keeps.
void read_polytopes_42(GmshCursor& rCur, bool is_ascii, int data_size, std::vector<E41>& rBlocks,
                       const GmshEntities41* pEntities) {
    gmsh_walk_polytopes(
        rCur, is_ascii, data_size,
        [&](const GmshPolytopeBlock& rHead) {
            E41 blk;
            blk.mType = rHead.mPolyhedra ? "polyhedron" : "polygon";
            blk.mCount = rHead.mCount;
            blk.mEntityDim = rHead.mEntityDim;
            blk.mEntityTag = rHead.mEntityTag;
            blk.mConn = NDArray(DType::Int64, {rHead.mCount, 0});
            blk.mRowOffsets = {0};
            if (rHead.mPolyhedra)
                blk.mFaceOffsets = {0};
            gmsh_block_entity_41(blk, pEntities);
            rBlocks.push_back(std::move(blk));
        },
        [&](const GmshPolytopeBlock& rHead, auto&& rNext) {
            E41& r_blk = rBlocks.back();
            r_blk.mTags.push_back(rNext());
            const auto row = [&]() {
                for (std::int64_t k = rCur.count(rNext()); k > 0; --k)
                    r_blk.mFlat.push_back(gmsh_row_of_tag(rNext()));
                r_blk.mRowOffsets.push_back(static_cast<std::int64_t>(r_blk.mFlat.size()));
            };
            if (rHead.mPolyhedra) {
                for (std::int64_t f = rCur.count(rNext()); f > 0; --f)
                    row();
                r_blk.mFaceOffsets.push_back(
                    static_cast<std::int64_t>(r_blk.mRowOffsets.size() - 1));
            } else {
                row();
            }
            const int corners = rHead.mPolyhedra ? 4 : 3;
            for (std::int64_t k = rCur.count(rNext()) * corners; k > 0; --k)
                rNext();
        });
}

Mesh read_gmsh41_body(GmshCursor& rCur, bool is_ascii, int data_size, const ReadOptions& rOpts,
                      GmshInfo* pInfo, const double* pTargetTime, GmshMinor minor) {
    const bool version40 = minor == GmshMinor::V40;
    NDArray points(DType::Float64, {0, 3});
    std::vector<std::int64_t> point_tags;
    std::vector<std::array<std::int64_t, 2>> dim_tags;
    std::vector<double> params;  // gmsh:parametric, when a node block is parametric
    std::vector<E41> eblocks;
    GmshEntities41 entities;
    bool have_entities = false;
    std::vector<GmshPeriodicLink> periodic;
    bool have_periodic = false;
    std::unordered_map<std::string, NDArray> field_data;
    std::unordered_map<std::string, GmshDataRaw> point_data_raw, cell_data_raw;
    std::unordered_map<std::string, GmshElementNodeRaw> element_node_raw;

    while (!rCur.eof()) {
        std::string line = rCur.next_nonblank();
        if (line.empty())
            break;
        if (line[0] != '$')
            throw ReadError("Gmsh: unexpected line " + line);
        std::string env = gmsh_trim(line.substr(1));
        if (env == "PhysicalNames")
            read_physical_names(rCur, field_data);
        else if (env == "Entities") {
            entities = read_entities_41(rCur, is_ascii, data_size, minor);
            have_entities = true;
        } else if (env == "Nodes")
            read_nodes_41(rCur, is_ascii, data_size, points, point_tags, dim_tags, version40,
                          params);
        else if (env == "Elements")
            read_elements_41(rCur, is_ascii, data_size, eblocks,
                             have_entities ? &entities : nullptr, version40);
        else if (env == "Polytopes" && minor == GmshMinor::V42)
            read_polytopes_42(rCur, is_ascii, data_size, eblocks,
                              have_entities ? &entities : nullptr);
        else if (env == "Periodic") {
            if (have_periodic)
                throw ReadError("Gmsh: duplicate $Periodic section");
            have_periodic = true;
            periodic = gmsh_read_periodic(rCur, is_ascii, version40 ? 40 : 41, data_size);
        } else if (env == "NodeData")
            read_data(rCur, "NodeData", is_ascii, point_data_raw, rOpts, pTargetTime, minor,
                      data_size);
        else if (env == "ElementData")
            read_data(rCur, "ElementData", is_ascii, cell_data_raw, rOpts, pTargetTime, minor,
                      data_size);
        else if (env == "ElementNodeData")
            read_element_node_data(rCur, is_ascii, element_node_raw, rOpts, pTargetTime, minor,
                                   data_size);
        else if (is_ascii && gmsh_is_kept_section(env)) {
            std::string body = gmsh_capture_section(rCur, env);
            if (minor == GmshMinor::V42 && env == "PartitionedEntities")
                body = gmsh_drop_embedded_text(body);
            else if (minor == GmshMinor::V42 && env == "GhostElements")
                body = gmsh_ghosts_by_element(body);
            gmsh_keep_section(field_data, env, body);
        } else if (!is_ascii && env == "PartitionedEntities") {
            const std::string body =
                gmsh_capture_partitioned_entities_binary(rCur, data_size, minor == GmshMinor::V42);
            if (rCur.mSwap)  // kept as it is, it would be written back in the wrong order
                log::warn("Gmsh: dropping $PartitionedEntities of a file of the other byte order");
            else
                gmsh_keep_section(field_data, env, body);
        } else
            rCur.skip_to_end(env);
    }

    gmsh_remap_periodic(periodic, point_tags, 1);
    if (minor == GmshMinor::V42) {
        std::vector<std::int64_t> first;
        std::vector<std::uint8_t> polytope;
        for (const E41& b : eblocks) {
            first.push_back(b.mTags.empty() ? -1 : b.mTags.front());
            polytope.push_back(!b.mRowOffsets.empty());
        }
        gmsh_reorder_blocks(eblocks, gmsh_block_order_42(first, polytope));
    }

    // When node tags are contiguous 0..N-1 (the common case) the tag->row remap
    // is the identity, so we can skip building it *and* skip the random-access
    // gather below (the connectivity is already the final mesh indexing).
    bool remap_identity = true;
    for (std::size_t i = 0; i < point_tags.size(); ++i)
        if (point_tags[i] != static_cast<std::int64_t>(i)) {
            remap_identity = false;
            break;
        }
    std::vector<std::int64_t> remap;
    if (!remap_identity) {
        std::int64_t max_tag = 0;
        for (auto t : point_tags) {
            if (t < 0)
                throw ReadError("Gmsh: a node tag below 1");
            max_tag = std::max(max_tag, t);
        }
        // The remap is a dense table over the tags: refuse tags so sparse it
        // would be gigabytes for a small mesh (a corrupt tag, in practice).
        const std::uint64_t limit = std::max<std::uint64_t>(
            std::uint64_t{1} << 24, 8 * static_cast<std::uint64_t>(point_tags.size()));
        if (static_cast<std::uint64_t>(max_tag) >= limit)
            throw ReadError("Gmsh: node tags too sparse for the node count");
        remap.assign(static_cast<std::size_t>(max_tag) + 1, -1);
        if (version40) {
            for (std::size_t i = 0; i < point_tags.size(); ++i) {
                auto& slot = remap[static_cast<std::size_t>(point_tags[i])];
                if (slot != -1)
                    throw ReadError("Gmsh: duplicate node tag");
                slot = static_cast<std::int64_t>(i);
            }
        }
        // Scatter: node tags are unique, so writes never alias -> parallel.
        if (!version40)
            parallel_for_bw(point_tags.size(), [&](std::size_t i) {
                remap[static_cast<std::size_t>(point_tags[i])] = static_cast<std::int64_t>(i);
            });
    }

    Mesh mesh;
    mesh.AssignPoints(std::move(points));
    gmsh_add_point_data(mesh, point_data_raw, point_tags, 1);
    for (auto& kv : field_data)
        mesh.AddFieldData(kv.first, std::move(kv.second));

    // Node entity (dim, tag) -> gmsh:dim_tags point data. Structural rather
    // than user data, but it lands in mesh.point_data all the same, so it obeys
    // the same filter: "points_only" must mean no point_data, with no
    // exceptions the caller has to know about. (A points_only mesh is an
    // explicitly lossy request; preserving this for round-tripping would make
    // the contract inconsistent instead of useful.)
    if (!version40 && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:dim_tags")) {
        NDArray dt(DType::Int64, {dim_tags.size(), 2});
        parallel_for_bw(dim_tags.size(), [&](std::size_t i) {
            dt.As<std::int64_t>()[i * 2 + 0] = dim_tags[i][0];
            dt.As<std::int64_t>()[i * 2 + 1] = dim_tags[i][1];
        });
        mesh.AddPointData("gmsh:dim_tags", std::move(dt));
    }
    // The parametric coordinates of the nodes of parametric blocks (Mesh.SaveParametric).
    if (!params.empty() && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:parametric")) {
        NDArray pa(DType::Float64, {params.size() / 3, 3});
        std::memcpy(pa.Data(), params.data(), params.size() * sizeof(double));
        mesh.AddPointData("gmsh:parametric", std::move(pa));
    }

    // Every element node must name a node the file defined.
    const std::size_t known = remap_identity ? point_tags.size() : remap.size();
    for (const auto& b : eblocks) {
        const std::int64_t* cn = b.mConn.As<std::int64_t>();
        for (std::size_t k = 0; k < b.mCount * b.mN; ++k)
            if (cn[k] < 0 || static_cast<std::size_t>(cn[k]) >= known ||
                (!remap_identity && remap[static_cast<std::size_t>(cn[k])] < 0))
                throw ReadError("Gmsh: an element names a node outside $Nodes");
    }
    for (auto& b : eblocks)
        for (std::int64_t& node : b.mFlat) {
            if (node >= 0 && static_cast<std::size_t>(node) < known && !remap_identity)
                node = remap[static_cast<std::size_t>(node)];
            if (node < 0 || static_cast<std::size_t>(node) >= known)
                throw ReadError("Gmsh: an element names a node outside $Nodes");
        }

    std::vector<NDArray> geom_blocks, physical_blocks;
    for (auto& b : eblocks) {
        const std::vector<int>& perm = gmsh_to_meshio_perm(b.mType);
        const int* prm = perm.empty() ? nullptr : perm.data();
        if (!b.mFaceOffsets.empty()) {
            mesh.AddPolyhedronBlock(b.mType, std::move(b.mFlat), std::move(b.mRowOffsets),
                                    std::move(b.mFaceOffsets));
        } else if (!b.mRowOffsets.empty()) {
            mesh.AddPolygonBlock(b.mType, std::move(b.mFlat), std::move(b.mRowOffsets));
        } else if (remap_identity && !prm) {
            // Identity remap, no reorder -> the connectivity is already final:
            // move the owning (count, n) array straight into the cell block.
            mesh.AddCellBlock(b.mType, std::move(b.mConn));
        } else {
            NDArray data(DType::Int64, {b.mCount, b.mN});
            std::int64_t* dp = data.As<std::int64_t>();
            const std::int64_t* cn = b.mConn.As<std::int64_t>();
            if (remap_identity) {
                parallel_for_bw(b.mCount, [&](std::size_t r) {
                    for (std::size_t j = 0; j < b.mN; ++j)
                        dp[r * b.mN + j] = cn[r * b.mN + static_cast<std::size_t>(prm[j])];
                });
            } else {
                // Gather through the prebuilt read-only remap -> parallel by row.
                parallel_for_bw(b.mCount, [&](std::size_t r) {
                    for (std::size_t j = 0; j < b.mN; ++j) {
                        std::size_t src = prm ? static_cast<std::size_t>(prm[j]) : j;
                        dp[r * b.mN + j] = remap[static_cast<std::size_t>(cn[r * b.mN + src])];
                    }
                });
            }
            mesh.AddCellBlock(b.mType, std::move(data));
        }

        NDArray ge(DType::Int32, {b.mCount});
        std::int32_t* gep = ge.As<std::int32_t>();
        const std::int32_t etag = b.mEntityTag;
        parallel_for_bw(b.mCount, [&](std::size_t r) { gep[r] = etag; });
        geom_blocks.push_back(std::move(ge));

        // One array per block whenever the file tags anything at all, with 0
        // (gmsh's "no physical group") for the untagged blocks. Emitting only
        // the tagged ones -- what the Python reference does -- would leave
        // gmsh:physical shorter than mesh.cells, which the uniform mesh API
        // cannot express and gmsh_attach_regions rejects.
        if (entities.mAnyPhysical) {
            NDArray ph(DType::Int32, {b.mCount});
            std::int32_t* php = ph.As<std::int32_t>();
            const std::int32_t ptag = b.mPhysicalTag;
            parallel_for_bw(b.mCount, [&](std::size_t r) { php[r] = ptag; });
            physical_blocks.push_back(std::move(ph));
        }
    }

    gmsh_add_cell_data(mesh, cell_data_raw, eblocks);
    gmsh_add_element_node_data(mesh, element_node_raw, eblocks);
    gmsh_add_ghost_cells(mesh, eblocks, rOpts);
    if (!physical_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:physical"))
        mesh.AddCellData("gmsh:physical", std::move(physical_blocks));
    if (!geom_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:geometrical"))
        mesh.AddCellData("gmsh:geometrical", std::move(geom_blocks));

    // Bounding entities are signed (the sign carries orientation), so they
    // cannot be a Region -- they ride the side channel instead, like MedInfo.
    if (pInfo)
        for (auto& link : periodic)
            pInfo->mPeriodic.push_back(std::move(link));
    if (pInfo && have_entities && !version40) {
        pInfo->mBoundingEntities.reserve(eblocks.size());
        for (const auto& b : eblocks)
            pInfo->mBoundingEntities.push_back(b.mBounding);
    }

    gmsh_attach_regions(mesh);

    return mesh;
}

/**
 * @brief Walk a 4.1 `$Nodes`/`$Elements` section far enough to describe it,
 *        skipping the bulk payload.
 *
 * Scoped to format 4.1 deliberately. 4.1 groups elements into typed blocks
 * whose headers carry the type and count, so a summary is nearly free. Format
 * 2.2's `$Elements` is a flat list where **every element carries its own type**,
 * so summarizing it would cost essentially a full parse -- there is no cheap
 * path to have, and pretending otherwise would just move the work around.
 * 2.2 therefore keeps the honest full-read fallback.
 */
struct GmshMeta41 {
    std::size_t mNumPoints = 0;
    std::vector<CellBlockInfo> mBlocks;
    /// Per block, its `$Elements` `(entityDim, entityTag)` -- what resolves the
    /// block's physical group against `$Entities`.
    std::vector<std::pair<int, std::int32_t>> mBlockEntities;
    /// Per block, its first element tag (-1 for an empty one): see `gmsh_block_order_42`.
    std::vector<std::int64_t> mFirstTags;
    std::vector<std::string> mPointDataNames;
    std::vector<std::string> mCellDataNames;
    bool mHasDimTags = false;
};

/// Consume the remainder of the current line.
void gmsh_finish_line(GmshCursor& rCur) {
    while (!rCur.eof() && rCur.mBuf[rCur.mPos] != '\n')
        ++rCur.mPos;
    if (!rCur.eof())
        ++rCur.mPos;
}

void gmsh_scan_nodes_41(GmshCursor& rCur, bool is_ascii, int data_size, GmshMeta41& rMeta) {
    auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    const std::int64_t num_blocks = rCur.count(rd_size());
    const std::int64_t num_nodes = rCur.count(rd_size());
    rd_size();  // min tag
    rd_size();  // max tag
    rMeta.mNumPoints = static_cast<std::size_t>(num_nodes < 0 ? 0 : num_nodes);
    // Every 4.1 file yields gmsh:dim_tags, built from the per-node entity.
    rMeta.mHasDimTags = num_nodes > 0;

    if (is_ascii) {
        // Coordinates are the bulk here and are never needed for a summary, so
        // skip to the terminator rather than tokenizing them.
        gmsh_finish_line(rCur);
        rCur.skip_to_end("Nodes");
        return;
    }
    // Binary: advance by the exact payload size instead of scanning, since raw
    // bytes could otherwise contain anything that looks like a terminator.
    for (std::int64_t b = 0; b < num_blocks; ++b) {
        const int dim = rCur.read_i32();
        rCur.read_i32();  // entity tag
        const int parametric = rCur.read_i32();
        const std::size_t nparam =
            parametric == 1 && dim >= 0 && dim <= 3 ? static_cast<std::size_t>(dim) : 0;
        const auto in_block = static_cast<std::size_t>(
            rCur.count(static_cast<std::int64_t>(rCur.read_uint(data_size))));
        rCur.skip(in_block * static_cast<std::size_t>(data_size));
        rCur.skip(in_block * (3u + nparam) * 8u);
    }
    rCur.skip_to_end("Nodes");
}

void gmsh_scan_elements_41(GmshCursor& rCur, bool is_ascii, int data_size, GmshMeta41& rMeta) {
    auto rd_size = [&]() -> std::int64_t {
        return is_ascii ? rCur.next_int() : static_cast<std::int64_t>(rCur.read_uint(data_size));
    };
    const std::int64_t num_blocks = rCur.count(rd_size());
    rd_size();  // num elements
    rd_size();  // min tag
    rd_size();  // max tag
    const auto& g2m = gmsh_to_meshio_type();
    const auto& nnpc = num_nodes_per_cell();
    if (is_ascii)
        gmsh_finish_line(rCur);

    for (std::int64_t b = 0; b < num_blocks; ++b) {
        int etype = 0, entity_dim = 0;
        std::int32_t entity_tag = 0;
        std::int64_t num_ele = 0;
        if (is_ascii) {
            entity_dim = static_cast<int>(rCur.next_int());
            entity_tag = static_cast<std::int32_t>(rCur.next_int());
            etype = static_cast<int>(rCur.next_int());
            num_ele = rCur.count(rCur.next_int());
            gmsh_finish_line(rCur);
        } else {
            entity_dim = rCur.read_i32();
            entity_tag = rCur.read_i32();
            etype = rCur.read_i32();
            num_ele = static_cast<std::int64_t>(rCur.read_uint(data_size));
        }

        auto it = g2m.find(etype);
        if (it == g2m.end())
            throw ReadError("Gmsh element type " + std::to_string(etype) +
                            " not supported by the C++ reader");
        const std::size_t n = static_cast<std::size_t>(nnpc.at(it->second));

        CellBlockInfo info;
        info.mType = it->second;
        info.mNumCells = static_cast<std::size_t>(num_ele < 0 ? 0 : num_ele);
        info.mNodesPerCell = n;
        rMeta.mBlocks.push_back(std::move(info));
        rMeta.mBlockEntities.emplace_back(entity_dim, entity_tag);

        // Skip the block's connectivity: one line per element (ascii) or
        // num_ele * (tag + n nodes) fixed-width integers (binary).
        rMeta.mFirstTags.push_back(-1);
        if (is_ascii) {
            for (std::int64_t e = 0; e < num_ele; ++e) {
                if (e == 0)
                    rMeta.mFirstTags.back() = rCur.next_int();
                gmsh_finish_line(rCur);
            }
        } else if (const auto count = static_cast<std::size_t>(rCur.count(num_ele)); count > 0) {
            rMeta.mFirstTags.back() = static_cast<std::int64_t>(rCur.read_uint(data_size));
            rCur.skip((count * (n + 1u) - 1u) * static_cast<std::size_t>(data_size));
        }
    }
    rCur.skip_to_end("Elements");
}

/// The blocks of `$Polytopes`, described as a read's would be.
void gmsh_scan_polytopes_42(GmshCursor& rCur, bool is_ascii, int data_size, GmshMeta41& rMeta) {
    gmsh_walk_polytopes(
        rCur, is_ascii, data_size,
        [&](const GmshPolytopeBlock& rHead) {
            CellBlockInfo info;
            info.mType = rHead.mPolyhedra ? "polyhedron" : "polygon";
            info.mNumCells = rHead.mCount;
            info.mRagged = rHead.mCount > 0;
            rMeta.mBlocks.push_back(std::move(info));
            rMeta.mBlockEntities.emplace_back(rHead.mEntityDim, rHead.mEntityTag);
            rMeta.mFirstTags.push_back(-1);
        },
        [&](const GmshPolytopeBlock& rHead, auto&& rNext) {
            const std::int64_t tag = rNext();
            if (rMeta.mFirstTags.back() < 0)
                rMeta.mFirstTags.back() = tag;
            for (std::int64_t f = rHead.mPolyhedra ? rCur.count(rNext()) : 1; f > 0; --f)
                for (std::int64_t k = rCur.count(rNext()); k > 0; --k)
                    rNext();
            for (std::int64_t k = rCur.count(rNext()) * (rHead.mPolyhedra ? 4 : 3); k > 0; --k)
                rNext();
        });
}

/// A `$NodeData`/`$ElementData` section's name and its first real tag (the
/// SOLUTIONTIME-equivalent time value gmsh calls `time-value`).
struct GmshDataHeader {
    std::string mName;
    double mTime = 0.0;
};

/// Read a `$NodeData`/`$ElementData` section's name and time, then skip its
/// values -- shared by read_gmsh_metadata (which reports both) and the
/// pre-scan `gmsh_scan_time_values` (which reports only the time, across
/// every section in the file, for `read_data`'s step selection).
GmshDataHeader gmsh_scan_data_header(GmshCursor& rCur, const std::string& rTag) {
    GmshDataHeader out;
    const std::int64_t num_str = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    for (std::int64_t i = 0; i < num_str; ++i) {
        const std::string line = gmsh_trim(rCur.read_line());
        if (i == 0) {
            const std::size_t q1 = line.find('"'), q2 = line.rfind('"');
            out.mName =
                (q1 != std::string::npos && q2 > q1) ? line.substr(q1 + 1, q2 - q1 - 1) : line;
        }
    }
    const std::int64_t num_real = rCur.count(std::stoll(gmsh_trim(rCur.read_line())));
    for (std::int64_t i = 0; i < num_real; ++i) {
        const std::string line = gmsh_trim(rCur.read_line());
        if (i == 0) {
            const char* end = nullptr;
            out.mTime = detail::parse_double(line.c_str(), end);
            if (end == line.c_str())
                throw ReadError("Gmsh: expected a number for the data step's time value, got '" +
                                line + "'");
        }
    }
    rCur.skip_to_end(rTag);
    return out;
}

/// Every distinct time value across every `$NodeData`/`$ElementData` section
/// in the file, sorted -- the timeline `ReadOptions::mTimeStep` indexes into.
/// A cheap second pass over the same in-memory buffer `read_gmsh` already
/// mapped/loaded (see `FileSource`): $MeshFormat is re-parsed for `is_ascii`,
/// then every top-level section is skipped except $NodeData/$ElementData,
/// whose values are never touched either (`gmsh_scan_data_header` stops at
/// the header). Empty when the file carries no time-tagged data at all.
std::vector<double> gmsh_scan_time_values(std::string_view rBuf) {
    GmshCursor cur(rBuf);
    if (gmsh_trim(cur.read_line()) != "$MeshFormat")
        return {};
    detail::TextStream fss(cur.Line(true));
    std::string version;
    int file_type = 0, data_size = 8;
    fss >> version >> file_type >> data_size;
    if (version == "4.0" && (!fss || (file_type != 0 && file_type != 1)))
        throw ReadError("Gmsh 4.0: invalid $MeshFormat header");
    const bool is_ascii = (file_type == 0);
    if (!is_ascii) {
        cur.ReadByteOrder();
        if (cur.mPos < rBuf.size() && rBuf[cur.mPos] == '\n')
            ++cur.mPos;
    }
    gmsh_finish_section_4(cur, "MeshFormat", version == "4.0");

    std::set<double> times;
    while (!cur.eof()) {
        const std::string line = cur.next_nonblank();
        if (line.empty())
            break;
        if (line[0] != '$')
            break;  // malformed; let the real read report the real error
        const std::string env = gmsh_trim(line.substr(1));
        if (env == "NodeData" || env == "ElementData")
            times.insert(gmsh_scan_data_header(cur, env).mTime);
        else
            cur.skip_to_end(env);
    }
    return std::vector<double>(times.begin(), times.end());
}

/// Whether an ASCII file whose header says "4" is laid out as 4.0: its `$Nodes` opens with two
/// numbers where 4.1 has four.
bool gmsh_plain_4_is_40(std::string_view rBuf) {
    const std::size_t at = rBuf.find("\n$Nodes");
    const std::size_t line = at == std::string_view::npos ? at : rBuf.find('\n', at + 1);
    if (line == std::string_view::npos)
        return false;
    detail::TextStream in(std::string(rBuf.substr(line + 1, rBuf.find('\n', line + 1) - line - 1)));
    int words = 0;
    for (std::string word; in >> word;)
        ++words;
    return words == 2;
}

/// Whether the file has a `$Periodic` section: the header on a line of its own,
/// found by one search of the buffer before `$Nodes` and `$Elements` are
/// parsed only to be refused on info-less reads. `$` is rare in mesh data, so
/// the search runs at memchr speed. Match the section parser's indentation
/// tolerance too, so an indented header cannot silently lose its metadata.
bool gmsh_has_periodic(std::string_view rBuf) {
    constexpr std::string_view kTag = "$Periodic";
    std::size_t at = 0;
    while ((at = rBuf.find(kTag, at)) != std::string_view::npos) {
        std::size_t before = at;
        while (before > 0 && (rBuf[before - 1] == ' ' || rBuf[before - 1] == '\t'))
            --before;
        const bool line_start = before == 0 || rBuf[before - 1] == '\n';
        std::size_t after = at + kTag.size();
        const std::size_t next = after;
        while (after < rBuf.size() && (rBuf[after] == ' ' || rBuf[after] == '\t'))
            ++after;  // the section parser trims the header line
        const bool line_end = after == rBuf.size() || rBuf[after] == '\n' || rBuf[after] == '\r';
        if (line_start && line_end)
            return true;
        at = next;
    }
    return false;
}

Mesh gmsh_read_impl(const std::string& rPath, GmshInfo& rInfo, const ReadOptions& rOpts,
                    bool keep_periodic) {
    // Memory-mapped where that pays (see detail/file_source.hpp), copied
    // otherwise. The source is function-local: every parsed value is copied
    // into owning mesh storage below, so nothing in the returned Mesh points
    // back into this buffer.
    const detail::FileSource source(rPath, rOpts.mMmap);
    const std::string_view buf = source.View();
    GmshCursor cur(buf);

    if (gmsh_trim(cur.read_line()) != "$MeshFormat")
        throw ReadError("Expected $MeshFormat");
    std::string fmt = cur.read_line();
    detail::TextStream fss(fmt);
    std::string version;
    int file_type = 0, data_size = 8;
    fss >> version >> file_type >> data_size;
    bool is_ascii = (file_type == 0);
    if (version == "4.0" && (!fss || (file_type != 0 && file_type != 1)))
        throw ReadError("Gmsh 4.0: invalid $MeshFormat header");
    if (!is_ascii) {
        cur.ReadByteOrder();
        // consume trailing newline before $EndMeshFormat
        if (cur.mPos < buf.size() && buf[cur.mPos] == '\n')
            ++cur.mPos;
    }
    gmsh_finish_section_4(cur, "MeshFormat", version == "4.0");
    if (!keep_periodic && gmsh_has_periodic(buf))
        throw ReadError("Gmsh $Periodic requires read_gmsh(path, GmshInfo, options)");

    // ReadOptions::mTimeStep (since v11.3.0): a non-default step resolves
    // against the sorted union of every $NodeData/$ElementData section's time
    // value (a cheap second pass over the buffer already mapped/loaded
    // above), and read_data below then keeps exactly the sections matching
    // that one time instead of the legacy "first section per name wins"
    // rule. The default step (0) is untouched: no pre-scan, no behaviour
    // change, `pTargetTime` stays null.
    double target_time = 0.0;
    const double* target_time_ptr = nullptr;
    if (rOpts.mTimeStep != 0) {
        const std::vector<double> times = gmsh_scan_time_values(buf);
        if (!times.empty()) {
            target_time = times[rOpts.ResolveTimeStep(times.size())];
            target_time_ptr = &target_time;
        }
    }

    if (version == "4") {
        // Gmsh writes its 4.0 files as "4", and other programs their 4.1 ones.
        if (is_ascii) {
            version = gmsh_plain_4_is_40(buf) ? "4.0" : "4.1";
        } else {
            GmshCursor candidate = cur;
            GmshInfo info;
            try {
                Mesh mesh = read_gmsh41_body(candidate, false, data_size, rOpts, &info,
                                             target_time_ptr, GmshMinor::V41);
                rInfo = std::move(info);
                return mesh;
            } catch (const ReadError&) {
                version = "4.0";
            }
        }
    }
    if (version == "4.1" || version == "4.2")
        return read_gmsh41_body(cur, is_ascii, data_size, rOpts, &rInfo, target_time_ptr,
                                version == "4.2" ? GmshMinor::V42 : GmshMinor::V41);
    if (version == "4.0") {
        if (is_ascii)
            return read_gmsh41_body(cur, true, 8, rOpts, &rInfo, target_time_ptr, GmshMinor::V40);
        if (data_size != 8)
            throw ReadError("Gmsh 4.0: binary coordinates must be 8-byte doubles");
        // 4.0 stores unsigned-long counts without announcing their width.
        // Try the 64-bit producer layout, then the 32-bit one. Exact count
        // checks and section terminators prevent a wrong-width parse from
        // succeeding; neither attempt mutates the caller's info channel.
        GmshCursor candidate = cur;
        GmshInfo info;
        try {
            Mesh mesh = read_gmsh41_body(candidate, false, 8, rOpts, &info, target_time_ptr,
                                         GmshMinor::V40);
            for (auto& link : info.mPeriodic)
                rInfo.mPeriodic.push_back(std::move(link));
            return mesh;
        } catch (const ReadError&) {
            return read_gmsh41_body(cur, false, 4, rOpts, &rInfo, target_time_ptr, GmshMinor::V40);
        }
    }
    if (!version.starts_with("2"))
        throw ReadError("C++ Gmsh reader handles versions 2.2, 4.0, 4.1 and 4.2 only");

    NDArray points(DType::Float64, {0, 3});
    std::vector<std::int64_t> point_tags;
    std::vector<EBlock> eblocks;
    std::vector<GmshPeriodicLink> periodic;
    bool have_periodic = false;
    std::unordered_map<std::string, NDArray> field_data;
    std::unordered_map<std::string, GmshDataRaw> point_data_raw, cell_data_raw;
    std::unordered_map<std::string, GmshElementNodeRaw> element_node_raw;

    while (!cur.eof()) {
        std::string line = cur.next_nonblank();
        if (line.empty())
            break;
        if (line[0] != '$')
            throw ReadError("Gmsh: unexpected line " + line);
        std::string env = gmsh_trim(line.substr(1));
        if (env == "PhysicalNames")
            read_physical_names(cur, field_data);
        else if (env == "Nodes")
            read_nodes(cur, is_ascii, points, point_tags);
        else if (env == "Elements")
            read_elements(cur, is_ascii, eblocks);
        else if (env == "Periodic") {
            if (have_periodic)
                throw ReadError("Gmsh: duplicate $Periodic section");
            have_periodic = true;
            periodic = gmsh_read_periodic(cur, is_ascii, 22, 8);
        } else if (env == "NodeData")
            read_data(cur, "NodeData", is_ascii, point_data_raw, rOpts, target_time_ptr,
                      GmshMinor::V41, 8);
        else if (env == "ElementData")
            read_data(cur, "ElementData", is_ascii, cell_data_raw, rOpts, target_time_ptr,
                      GmshMinor::V41, 8);
        else if (env == "ElementNodeData")
            read_element_node_data(cur, is_ascii, element_node_raw, rOpts, target_time_ptr,
                                   GmshMinor::V41, 8);
        else if (is_ascii && gmsh_is_kept_section(env))
            gmsh_keep_section(field_data, env, gmsh_capture_section(cur, env));
        else
            cur.skip_to_end(env);
    }

    gmsh_remap_periodic(periodic, point_tags, 0);
    // Build node-tag remap (gmsh ids are 1-based, possibly non-contiguous).
    // Tags are 1-based; a tag below 1, or one so large for the node count
    // that the dense table would be gigabytes, is a corrupt $Nodes (the 4.1
    // reader applies the same rule).
    std::int64_t max_tag = 0;
    for (auto t : point_tags) {
        if (t < 1)
            throw ReadError("Gmsh: a node tag below 1");
        max_tag = std::max(max_tag, t - 1);
    }
    if (static_cast<std::uint64_t>(max_tag) >=
        std::max<std::uint64_t>(std::uint64_t{1} << 24,
                                8 * static_cast<std::uint64_t>(point_tags.size())))
        throw ReadError("Gmsh: node tags too sparse for the node count");
    std::vector<std::int64_t> remap(static_cast<std::size_t>(max_tag) + 1, -1);
    // Scatter: node tags are unique, so writes never alias -> parallel.
    parallel_for_bw(point_tags.size(), [&](std::size_t i) {
        remap[static_cast<std::size_t>(point_tags[i] - 1)] = static_cast<std::int64_t>(i);
    });

    Mesh mesh;
    mesh.AssignPoints(std::move(points));
    gmsh_add_point_data(mesh, point_data_raw, point_tags, 0);
    for (auto& kv : field_data)
        mesh.AddFieldData(kv.first, std::move(kv.second));

    // Determine which tag columns are present across all blocks.
    std::size_t min_tags = eblocks.empty() ? 0 : SIZE_MAX;
    bool any_part = false;
    bool any_ghost = false;
    for (const auto& b : eblocks) {
        min_tags = std::min(min_tags, b.mMinTags);
        any_part = any_part || b.mHasPart;
        any_ghost = any_ghost || b.mHasGhost;
    }

    std::vector<NDArray> physical_blocks, geometrical_blocks, part_blocks, ghost_blocks;
    for (const auto& b : eblocks)
        for (const std::int64_t gid : b.mConn)
            if (gid < 0 || static_cast<std::size_t>(gid) >= remap.size() ||
                remap[static_cast<std::size_t>(gid)] < 0)
                throw ReadError("Gmsh: an element names a node outside $Nodes");
    for (const auto& b : eblocks) {
        const std::vector<int>& perm = gmsh_to_meshio_perm(b.mType);
        NDArray data(DType::Int64, {b.mCount, b.mN});
        std::int64_t* dp = data.As<std::int64_t>();
        // Gather through the prebuilt read-only remap -> parallel over rows.
        parallel_for_bw(b.mCount, [&](std::size_t r) {
            for (std::size_t j = 0; j < b.mN; ++j) {
                std::size_t src = perm.empty() ? j : static_cast<std::size_t>(perm[j]);
                std::int64_t gid = b.mConn[r * b.mN + src];
                dp[r * b.mN + j] = remap[static_cast<std::size_t>(gid)];
            }
        });
        mesh.AddCellBlock(b.mType, std::move(data));

        if (min_tags >= 1) {
            NDArray ph(DType::Int32, {b.mCount});
            if (b.mCount > 0)
                std::memcpy(ph.As<std::int32_t>(), b.mPhysical.data(),
                            b.mCount * sizeof(std::int32_t));
            physical_blocks.push_back(std::move(ph));
        }
        if (min_tags >= 2) {
            NDArray ge(DType::Int32, {b.mCount});
            if (b.mCount > 0)
                std::memcpy(ge.As<std::int32_t>(), b.mGeometrical.data(),
                            b.mCount * sizeof(std::int32_t));
            geometrical_blocks.push_back(std::move(ge));
        }
        if (any_part) {
            NDArray pt(DType::Int64, {b.mCount});
            if (b.mCount > 0)
                std::memcpy(pt.As<std::int64_t>(), b.mPart.data(), b.mCount * sizeof(std::int64_t));
            part_blocks.push_back(std::move(pt));
        }
        if (any_ghost) {
            NDArray gh(DType::Int64, {b.mCount});
            if (b.mCount > 0)
                std::memcpy(gh.As<std::int64_t>(), b.mGhost.data(),
                            b.mCount * sizeof(std::int64_t));
            ghost_blocks.push_back(std::move(gh));
        }
    }

    // Split ElementData (concatenated over blocks) back per block.
    gmsh_add_cell_data(mesh, cell_data_raw, eblocks);
    gmsh_add_element_node_data(mesh, element_node_raw, eblocks);
    if (!physical_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:physical"))
        mesh.AddCellData("gmsh:physical", std::move(physical_blocks));
    if (!geometrical_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray("gmsh:geometrical"))
        mesh.AddCellData("gmsh:geometrical", std::move(geometrical_blocks));
    if (!part_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray(detail::kPartitionPart))
        mesh.AddCellData(detail::kPartitionPart, std::move(part_blocks));
    if (!ghost_blocks.empty() && rOpts.WantsAnyData() && rOpts.WantsArray(detail::kPartitionGhost))
        mesh.AddCellData(detail::kPartitionGhost, std::move(ghost_blocks));

    gmsh_attach_regions(mesh);

    for (auto& link : periodic)
        rInfo.mPeriodic.push_back(std::move(link));
    return mesh;
}

}  // namespace

Mesh read_gmsh(const std::string& rPath, const ReadOptions& rOpts) {
    GmshInfo unused;
    return gmsh_read_impl(rPath, unused, rOpts, false);
}

Mesh read_gmsh(const std::string& rPath, GmshInfo& rInfo, const ReadOptions& rOpts) {
    GmshInfo info;
    Mesh mesh = gmsh_read_impl(rPath, info, rOpts, true);
    rInfo = std::move(info);
    return mesh;
}

// ---- writer ------------------------------------------------------------------

namespace {

void gmsh_validate_periodic(const GmshInfo& rInfo, std::size_t points, int version) {
    for (const auto& link : rInfo.mPeriodic) {
        if (link.mEntityTags[0] < 0 || link.mEntityTags[0] > 3 || link.mEntityTags[1] < 1 ||
            link.mEntityTags[2] < 1)
            throw WriteError("Gmsh $Periodic: invalid entity dimension/tag");
        if (!link.mAffine.empty() && link.mAffine.size() != 16)
            throw WriteError("Gmsh $Periodic: affine must have 0 or 16 coefficients");
        for (const double value : link.mAffine)
            if (!std::isfinite(value))
                throw WriteError("Gmsh $Periodic: non-finite affine coefficient");
        const auto& pairs = link.mNodePairs;
        if (pairs.Dtype() != DType::Int64 || pairs.Shape().size() != 2 || pairs.Shape()[1] != 2)
            throw WriteError("Gmsh $Periodic: pairs must be Int64 (N,2)");
        const std::int64_t* pair_values = pairs.As<std::int64_t>();  // dtype checked above
        for (std::size_t i = 0; i < pairs.Size(); ++i) {
            const auto index = pair_values[i];
            if (index < 0 || static_cast<std::uint64_t>(index) >= points ||
                (version == 22 && index >= INT32_MAX))
                throw WriteError("Gmsh $Periodic: point index outside mesh/tag range");
        }
    }
}

void gmsh_write_periodic(std::ostream& rOs, const GmshInfo& rInfo, bool binary, int version) {
    if (rInfo.mPeriodic.empty())
        return;
    const bool text = !binary || version == 22;
    auto size = [&](std::uint64_t value) {
        if (text)
            rOs << value << '\n';
        else
            rOs.write(reinterpret_cast<const char*>(&value), 8);
    };
    auto real = [&](double value) {
        if (text) {
            char buffer[64];
            detail::snprintf_c(buffer, sizeof(buffer), "%.16e", value);
            rOs << buffer << ' ';
        } else
            rOs.write(reinterpret_cast<const char*>(&value), 8);
    };
    rOs << "$Periodic\n";
    size(rInfo.mPeriodic.size());
    for (const auto& link : rInfo.mPeriodic) {
        for (const auto tag : link.mEntityTags)
            if (text)
                rOs << tag << ' ';
            else
                rOs.write(reinterpret_cast<const char*>(&tag), 4);
        if (text)
            rOs << '\n';
        if (version == 41)
            size(link.mAffine.size());
        else if (!link.mAffine.empty())
            rOs << "Affine ";
        for (double value : link.mAffine)
            real(value);
        if (text && !link.mAffine.empty())
            rOs << '\n';
        size(link.mNodePairs.Size() / 2);
        const auto* pairs = link.mNodePairs.As<std::int64_t>();
        for (std::size_t i = 0; i < link.mNodePairs.Size(); ++i) {
            const std::uint64_t tag = static_cast<std::uint64_t>(pairs[i]) + 1;
            if (text)
                rOs << tag << (i % 2 ? '\n' : ' ');
            else
                rOs.write(reinterpret_cast<const char*>(&tag), 8);
        }
    }
    if (!text)
        rOs << '\n';
    rOs << "$EndPeriodic\n";
}

void write_physical_names(std::ostream& rOs, const Mesh& rMesh,
                          const std::vector<GmshRegionTag>& rTags) {
    // field_data first, then any named region describing a group field_data
    // does not — so a mesh carrying gmsh's own metadata writes byte-identical
    // bytes, and one whose groups came from another format still gets them.
    std::vector<std::tuple<long long, long long, std::string>> sortable =
        gmsh_physical_rows(rMesh, rTags);  // dim, num, name
    if (sortable.empty())
        return;
    rOs << "$PhysicalNames\n" << sortable.size() << "\n";
    for (auto& e : sortable)
        rOs << std::get<0>(e) << ' ' << std::get<1>(e) << " \"" << std::get<2>(e) << "\"\n";
    rOs << "$EndPhysicalNames\n";
}

// Writes the cell-data array named `rName` as one $ElementData-style section,
// concatenated across cell blocks.
/// The element type of a `$Polytopes` block holding cells of type @p rType (`polygon`,
/// `polygon5`, `polyhedron`, `polyhedron8`, ...), or 0 for a type of `$Elements`.
int gmsh_polytope_type(const std::string& rType) {
    if (rType.starts_with("polygon"))
        return kGmshPolygon;
    return rType.starts_with("polyhedron") ? kGmshPolyhedron : 0;
}

/// `$Polytopes` (format 4.2), see `gmsh_walk_polytopes`: a block per cell block of polygons or
/// polyhedra, without the subdivision into simplices Gmsh lets each of them carry.
void gmsh_write_polytopes(std::ostream& rOs, const Mesh& rMesh, bool binary) {
    const auto put = [&](std::uint64_t V, char End) {
        if (binary)
            rOs.write(reinterpret_cast<const char*>(&V), 8);
        else
            rOs << V << End;
    };
    std::size_t blocks = 0, total = 0, first = 0, last = 0, tag = 1;
    for (const auto cb : rMesh.CellRange()) {
        if (gmsh_polytope_type(cb.Type()) != 0 && cb.NumCells() > 0) {
            ++blocks;
            total += cb.NumCells();
            first = first == 0 ? tag : first;
            last = tag + cb.NumCells() - 1;
        }
        tag += cb.NumCells();
    }
    rOs << "$Polytopes\n";
    put(blocks, ' ');
    put(total, ' ');
    put(first, ' ');
    put(last, '\n');
    tag = 1;
    std::vector<std::uint64_t> record;
    for (std::size_t ci = 0; ci < rMesh.NumCellBlocks(); ++ci) {
        const auto cb = rMesh.Cells(ci);
        const std::size_t count = cb.NumCells();
        const int type = gmsh_polytope_type(cb.Type());
        if (type == 0 || count == 0) {
            tag += count;
            continue;
        }
        const bool polyhedra = type == kGmshPolyhedron;
        if (polyhedra != cb.IsPolyhedron())
            throw WriteError("Gmsh writer: a '" + cb.Type() + "' block needs cells made of " +
                             (polyhedra ? "faces" : "nodes"));
        std::optional<detail::Int64View> conn;
        if (!cb.IsRagged())
            conn.emplace(cb.Conn());
        const std::size_t npc = cb.NodesPerCell();
        const auto fill = [&](std::size_t Cell) {
            record.clear();
            const auto nodes = [&](const std::int64_t* pNodes, std::size_t Count) {
                record.push_back(Count);
                for (std::size_t k = 0; k < Count; ++k)
                    record.push_back(static_cast<std::uint64_t>(pNodes[k]) + 1);
            };
            if (polyhedra) {
                record.push_back(cb.NumFaces(Cell));
                for (std::size_t f = 0; f < cb.NumFaces(Cell); ++f) {
                    const auto [p_nodes, size] = cb.Face(Cell, f);
                    nodes(p_nodes, size);
                }
            } else if (cb.IsRagged()) {
                nodes(cb.Row(Cell), cb.RowSize(Cell));
            } else {
                record.push_back(npc);
                for (std::size_t k = 0; k < npc; ++k)
                    record.push_back(static_cast<std::uint64_t>((*conn)[Cell * npc + k]) + 1);
            }
            record.push_back(0);  // simplices
        };
        const std::int32_t entity = rMesh.HasCellData("gmsh:geometrical") &&
                                            ci < rMesh.CellDataNumBlocks("gmsh:geometrical") &&
                                            rMesh.CellData("gmsh:geometrical", ci).Size() > 0
                                        ? static_cast<std::int32_t>(detail::read_int(
                                              rMesh.CellData("gmsh:geometrical", ci), 0))
                                        : 0;
        if (binary) {
            const std::int32_t head[3] = {polyhedra ? 3 : 2, entity, type};
            rOs.write(reinterpret_cast<const char*>(head), 12);
        } else {
            rOs << (polyhedra ? 3 : 2) << ' ' << entity << ' ' << type << ' ';
        }
        put(count, '\n');
        std::uint64_t offset = 0;
        put(0, ' ');
        for (std::size_t c = 0; c < count; ++c) {
            fill(c);
            offset += record.size() + 1;
            put(offset, c + 1 == count ? '\n' : ' ');
        }
        for (std::size_t c = 0; c < count; ++c) {
            fill(c);
            put(tag++, ' ');
            for (std::size_t k = 0; k < record.size(); ++k)
                put(record[k], k + 1 == record.size() ? '\n' : ' ');
        }
    }
    if (binary)
        rOs << '\n';
    rOs << "$EndPolytopes\n";
}

/// The Gmsh element type of a meshio cell type, or a WriteError naming it.
int gmsh_block_type(const std::unordered_map<std::string, int>& rM2g, const std::string& rType) {
    const auto it = rM2g.find(rType);
    if (it == rM2g.end())
        throw WriteError("Gmsh writer: unsupported cell type " + rType);
    return it->second;
}

/// The meshio corner written as a Gmsh element's node @p J (@p rPerm empty:
/// the two orders agree).
inline std::size_t gmsh_perm_src(const std::vector<int>& rPerm, std::size_t J) {
    return rPerm.empty() ? J : static_cast<std::size_t>(rPerm[J]);
}

/// The kept sections (`field_data["gmsh:section:<Name>"]`) back as `$Name ... $EndName`.
void gmsh_write_kept_sections(std::ostream& rOs, const Mesh& rMesh, bool binary,
                              bool Format42 = false) {
    for (const char* kept : kGmshKeptSections) {
        if (binary && std::strcmp(kept, "PartitionedEntities") != 0)
            continue;
        const std::string key = std::string(kGmshSectionPrefix) + kept;
        if (!rMesh.HasFieldData(key))
            continue;
        if (Format42 && std::strcmp(kept, "PartitionedEntities") == 0) {
            log::warn(
                "Gmsh: $PartitionedEntities dropped; Gmsh does not partition meshes with "
                "polygons or polyhedra");
            continue;
        }
        const NDArray& bytes = rMesh.FieldData(key);
        rOs << "$" << kept << "\n";
        if (bytes.Size() > 0)
            rOs.write(reinterpret_cast<const char*>(bytes.Data()),
                      static_cast<std::streamsize>(bytes.Size()));
        if (binary)
            rOs << "\n";
        rOs << "$End" << kept << "\n";
    }
}

/// The time and step index a data section carries, set around a write by the series writer
/// (`GmshSeriesWriter`); a plain write leaves it null and writes 0 and 0.
struct GmshSeriesLabel {
    double mTime = 0.0;
    std::int64_t mStep = 0;
};
thread_local const GmshSeriesLabel* gmsh_series_label = nullptr;

/// The "1 real tag, the time, 3 integer tags, the step" lines of a data section header.
std::string gmsh_data_time_lines() {
    char buf[40];
    const double time = gmsh_series_label ? gmsh_series_label->mTime : 0.0;
    detail::snprintf_c(buf, sizeof(buf), "%.17g", time);
    return std::string("1\n") + buf + "\n3\n" +
           std::to_string(gmsh_series_label ? gmsh_series_label->mStep : 0) + "\n";
}

/// One block of a 4.2 data section: the arrays whose rows it holds, and in `$ElementNodeData` the
/// Gmsh type of its elements and their node count.
struct GmshDataBlock42 {
    std::vector<const NDArray*> mArrays;
    int mType = 0;
    std::size_t mNodes = 0;
};

/// A 4.2 data section (`gmsh_read_data_blocks_42`); its entries are tagged 1 to N in order.
void gmsh_write_data_42(std::ostream& rOs, const char* pTag, const std::string& rName,
                        std::size_t Components, const std::vector<GmshDataBlock42>& rBlocks,
                        bool binary) {
    const auto rows_of = [](const NDArray& rA) { return rA.Shape().empty() ? 0 : rA.Shape()[0]; };
    std::uint64_t total = 0;
    for (const auto& block : rBlocks)
        for (const NDArray* array : block.mArrays)
            total += rows_of(*array);
    rOs << "$" << pTag << "\n1\n\"" << rName << "\"\n"
        << gmsh_data_time_lines() << Components << "\n"
        << total << "\n";
    const auto put = [&](std::uint64_t V, char End) {
        if (binary)
            rOs.write(reinterpret_cast<const char*>(&V), 8);
        else
            rOs << V << End;
    };
    put(rBlocks.size(), ' ');
    put(total, ' ');
    put(total > 0 ? 1 : 0, ' ');
    put(total, '\n');
    std::uint64_t tag = 1;
    char buf[32];
    for (const auto& block : rBlocks) {
        std::uint64_t rows = 0;
        for (const NDArray* array : block.mArrays)
            rows += rows_of(*array);
        if (block.mType != 0) {
            const std::int32_t head[2] = {block.mType, static_cast<std::int32_t>(block.mNodes)};
            if (binary)
                rOs.write(reinterpret_cast<const char*>(head), 8);
            else
                rOs << head[0] << ' ' << head[1] << ' ';
        }
        put(rows, '\n');
        for (std::uint64_t r = 0; r < rows; ++r)
            put(tag++, '\n');
        for (const NDArray* array : block.mArrays) {
            const detail::DoubleView values(*array);
            const std::size_t width = detail::cols(*array);
            for (std::size_t r = 0; r < rows_of(*array); ++r)
                for (std::size_t c = 0; c < width; ++c) {
                    const double v = values[r * width + c];
                    if (binary) {
                        rOs.write(reinterpret_cast<const char*>(&v), 8);
                        continue;
                    }
                    detail::snprintf_c(buf, sizeof(buf), "%.17g", v);
                    rOs << buf << (c + 1 == width ? '\n' : ' ');
                }
        }
    }
    if (binary)
        rOs << '\n';
    rOs << "$End" << pTag << "\n";
}

/// Every point_data array but `gmsh:dim_tags` as a `$NodeData` section, alike
/// in the 2.2 and 4.1 writers: one-based node tags, `%.17g` values in ASCII,
/// native int32 tags and float64 values in binary.
void gmsh_write_node_data(std::ostream& os, const Mesh& rMesh, bool binary, bool Format42 = false) {
    for (const auto& name : rMesh.PointDataNames()) {
        if (name == "gmsh:dim_tags")
            continue;
        const NDArray& d = rMesh.PointData(name);
        if (Format42) {
            gmsh_write_data_42(os, "NodeData", name, detail::cols(d), {{{&d}, 0, 0}}, binary);
            continue;
        }
        std::size_t ncomp = detail::cols(d);
        std::size_t rows = d.Shape().empty() ? 0 : d.Shape()[0];
        os << "$NodeData\n1\n\"" << name << "\"\n"
           << gmsh_data_time_lines() << ncomp << "\n"
           << rows << "\n";
        const detail::DoubleView values(d);
        char buf[32];
        for (std::size_t r = 0; r < rows; ++r) {
            if (binary) {
                std::int32_t id = static_cast<std::int32_t>(r + 1);
                os.write(reinterpret_cast<const char*>(&id), 4);
                for (std::size_t c = 0; c < ncomp; ++c) {
                    double v = values[r * ncomp + c];
                    os.write(reinterpret_cast<const char*>(&v), 8);
                }
            } else {
                os << (r + 1);
                for (std::size_t c = 0; c < ncomp; ++c) {
                    detail::snprintf_c(buf, sizeof(buf), " %.17g", values[r * ncomp + c]);
                    os << buf;
                }
                os << '\n';
            }
        }
        if (binary)
            os << '\n';
        os << "$EndNodeData\n";
    }
}

/// Every `gmsh:element_node:<name>` cell-data array as a `$ElementNodeData` section: elements are
/// tagged 1 to N in block order, each row is `tag, nodes, values`; the component count is
/// `field_data["gmsh:element_node_components:<name>"]`.
void gmsh_write_element_node_data(std::ostream& rOs, const Mesh& rMesh, bool binary,
                                  bool Format42 = false) {
    const std::string prefix = kGmshElementNodePrefix;
    for (const auto& key : rMesh.CellDataNames()) {
        if (key.compare(0, prefix.size(), prefix) != 0)
            continue;
        const std::string name = key.substr(prefix.size());
        const std::string comp_key = std::string(kGmshElementNodeComponents) + name;
        if (!rMesh.HasFieldData(comp_key))
            throw WriteError("Gmsh: '" + key + "' needs field_data['" + comp_key +
                             "'] holding its component count");
        const std::size_t ncomp =
            static_cast<std::size_t>(detail::read_int(rMesh.FieldData(comp_key), 0));
        if (ncomp == 0)
            throw WriteError("Gmsh: '" + comp_key + "' must be positive");
        const std::size_t nblocks = rMesh.CellDataNumBlocks(key);
        if (Format42) {
            std::vector<GmshDataBlock42> blocks;
            for (std::size_t k = 0; k < nblocks; ++k) {
                const std::string& type = rMesh.Cells(k).Type();
                const int polytope = gmsh_polytope_type(type);
                const NDArray& b = rMesh.CellData(key, k);
                blocks.push_back(
                    {{&b},
                     polytope ? polytope : gmsh_block_type(meshio_to_gmsh_type(), type),
                     detail::cols(b) / ncomp});
            }
            gmsh_write_data_42(rOs, "ElementNodeData", name, ncomp, blocks, binary);
            continue;
        }
        std::size_t total = 0;
        for (std::size_t k = 0; k < nblocks; ++k)
            total += rMesh.CellData(key, k).Shape().empty() ? 0 : rMesh.CellData(key, k).Shape()[0];
        char buf[40];
        rOs << "$ElementNodeData\n1\n\"" << name << "\"\n"
            << gmsh_data_time_lines() << ncomp << "\n"
            << total << "\n";
        std::int64_t tag = 1;
        for (std::size_t k = 0; k < nblocks; ++k) {
            const NDArray& b = rMesh.CellData(key, k);
            const std::size_t rows = b.Shape().empty() ? 0 : b.Shape()[0];
            const std::size_t width = detail::cols(b);
            const std::size_t nodes = width / ncomp;
            const detail::DoubleView values(b);
            for (std::size_t r = 0; r < rows; ++r, ++tag) {
                if (binary) {
                    const std::int32_t head[2] = {static_cast<std::int32_t>(tag),
                                                  static_cast<std::int32_t>(nodes)};
                    rOs.write(reinterpret_cast<const char*>(head), 8);
                    for (std::size_t c = 0; c < width; ++c) {
                        const double v = values[r * width + c];
                        rOs.write(reinterpret_cast<const char*>(&v), 8);
                    }
                } else {
                    rOs << tag << ' ' << nodes;
                    for (std::size_t c = 0; c < width; ++c) {
                        detail::snprintf_c(buf, sizeof(buf), " %.17g", values[r * width + c]);
                        rOs << buf;
                    }
                    rOs << '\n';
                }
            }
        }
        if (binary)
            rOs << '\n';
        rOs << "$EndElementNodeData\n";
    }
}

void write_data(std::ostream& rOs, const char* pTag, const std::string& rName, const Mesh& rMesh,
                bool binary) {
    // Concatenate blocks.
    const std::size_t nblocks = rMesh.CellDataNumBlocks(rName);
    std::size_t total = 0, ncomp = 1;
    for (std::size_t k = 0; k < nblocks; ++k) {
        const NDArray& b = rMesh.CellData(rName, k);
        total += b.Shape().empty() ? 0 : b.Shape()[0];
        ncomp = detail::cols(b);
    }
    rOs << "$" << pTag << "\n1\n\"" << rName << "\"\n"
        << gmsh_data_time_lines() << ncomp << "\n"
        << total << "\n";
    std::int64_t idx = 1;
    for (std::size_t k = 0; k < nblocks; ++k) {
        const NDArray& b = rMesh.CellData(rName, k);
        std::size_t rows = b.Shape().empty() ? 0 : b.Shape()[0];
        const detail::DoubleView values(b);
        for (std::size_t r = 0; r < rows; ++r) {
            if (binary) {
                std::int32_t id = static_cast<std::int32_t>(idx);
                rOs.write(reinterpret_cast<const char*>(&id), 4);
                for (std::size_t c = 0; c < ncomp; ++c) {
                    double v = values[r * ncomp + c];
                    rOs.write(reinterpret_cast<const char*>(&v), 8);
                }
            } else {
                rOs << idx;
                char buf[32];
                for (std::size_t c = 0; c < ncomp; ++c) {
                    detail::snprintf_c(buf, sizeof(buf), " %.17g", values[r * ncomp + c]);
                    rOs << buf;
                }
                rOs << '\n';
            }
            ++idx;
        }
    }
    if (binary)
        rOs << '\n';
    rOs << "$End" << pTag << "\n";
}

/// One geometric entity on the 4.1 write path: the nodes it owns and, when one
/// exists, the cell block that supplies its physical tag and bounding entities.
struct GmshWriteEntity41 {
    int mDim = 0;
    std::int32_t mTag = 0;
    std::vector<std::int64_t> mNodes;  // ascending point indices
    std::size_t mCellBlock = static_cast<std::size_t>(-1);
};

/**
 * @brief Partition the points into 4.1 entity blocks and pair each with its
 *        cell block.
 *
 * The entity set is the **union** of the node entities (from
 * `point_data["gmsh:dim_tags"]`) and the cell-block entities (from
 * `cell_data["gmsh:geometrical"]`). Node entities are nearly a superset — gmsh
 * assigns one to every object needed to describe the geometry — but not quite:
 * a straight curve whose only nodes are its two endpoints has its nodes on the
 * *points*, so it owns none of its own while still carrying line elements
 * (`example/data/example.msh` has six such curves). Taking the union is what keeps
 * their physical tags and bounding entities from being dropped; gmsh is happy
 * with an entity that has no `$Nodes` block.
 *
 * Sorting the unique `(dim, tag)` pairs lexicographically is what makes the
 * per-dimension counts and the points/curves/surfaces/volumes emission order
 * agree by construction, so `$Entities` and `$Nodes` cannot disagree.
 *
 * @return one entry per entity, or an empty vector when the mesh carries no
 *         `gmsh:dim_tags` (the caller then writes its single legacy block and
 *         no `$Entities` at all).
 * @throws WriteError on an entity dimension above 3, or on two cell blocks
 *         claiming the same `(dim, entity tag)` — the entity would then have
 *         no single physical tag to write.
 */
std::vector<GmshWriteEntity41> gmsh_entity_blocks_41(
    const Mesh& rMesh, const std::function<int(const std::string&)>& rCellDim) {
    std::vector<GmshWriteEntity41> out;
    if (!rMesh.HasPointData("gmsh:dim_tags"))
        return out;
    const NDArray& dt = rMesh.PointData("gmsh:dim_tags");
    const std::size_t n = rMesh.NumPoints();
    if (n == 0)
        return out;
    // Normally an (N, 2) array, but the flat bindings (WASM, C API) carry data
    // arrays without a shape, so the same values arrive as a bare 2N-long row.
    // Both describe one (dim, tag) pair per point; refusing the flat one would
    // silently drop $Entities on exactly the surfaces this exists to serve.
    const std::size_t stride = dt.Shape().size() >= 2 ? dt.Shape()[1] : dt.Size() / n;
    if (stride < 2 || dt.Size() < n * stride)
        return out;

    // Per-block entity keys, needed both for the union below and for the
    // pairing pass afterwards.
    const bool has_geometrical = rMesh.HasCellData("gmsh:geometrical");
    std::vector<std::pair<int, std::int32_t>> cell_keys(rMesh.NumCellBlocks());
    for (std::size_t ci = 0; ci < rMesh.NumCellBlocks(); ++ci) {
        std::int32_t etag = 0;
        if (has_geometrical && ci < rMesh.CellDataNumBlocks("gmsh:geometrical") &&
            rMesh.CellData("gmsh:geometrical", ci).Size() > 0)
            etag = static_cast<std::int32_t>(
                detail::read_int(rMesh.CellData("gmsh:geometrical", ci), 0));
        cell_keys[ci] = {rCellDim(std::string(rMesh.Cells(ci).Type())), etag};
    }

    // Unique (dim, tag) pairs, sorted. Serial: the entity count is tiny next to
    // the node count, and a deterministic order is the whole point.
    std::vector<std::pair<int, std::int32_t>> keys(n);
    const detail::Int64View dim_tags(dt);
    for (std::size_t i = 0; i < n; ++i)
        keys[i] = {static_cast<int>(dim_tags[i * stride + 0]),
                   static_cast<std::int32_t>(dim_tags[i * stride + 1])};
    std::vector<std::pair<int, std::int32_t>> uniq = keys;
    uniq.insert(uniq.end(), cell_keys.begin(), cell_keys.end());
    std::sort(uniq.begin(), uniq.end());
    uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
    for (const auto& k : uniq) {
        if (k.first < 0 || k.first > 3)
            throw WriteError("Gmsh 4.1 writer: entity dimension " + std::to_string(k.first) +
                             " is outside 0..3");
    }

    std::map<std::pair<int, std::int32_t>, std::size_t> index;
    out.reserve(uniq.size());
    for (const auto& k : uniq) {
        index.emplace(k, out.size());
        GmshWriteEntity41 e;
        e.mDim = k.first;
        e.mTag = k.second;
        out.push_back(std::move(e));
    }
    // Ascending node ids per entity, which is what the reader's tag->row remap
    // expects to see and what keeps the output stable.
    for (std::size_t i = 0; i < n; ++i)
        out[index.at(keys[i])].mNodes.push_back(static_cast<std::int64_t>(i));

    // Pair each entity with the cell block living on it.
    for (std::size_t ci = 0; ci < cell_keys.size(); ++ci) {
        const std::size_t ei = index.at(cell_keys[ci]);
        if (out[ei].mCellBlock != static_cast<std::size_t>(-1))
            throw WriteError("Gmsh 4.1 writer: two cell blocks share entity (dim " +
                             std::to_string(out[ei].mDim) + ", tag " +
                             std::to_string(out[ei].mTag) + ")");
        out[ei].mCellBlock = ci;
    }
    return out;
}

/// `gmsh:dim_tags`/`gmsh:geometrical`/`gmsh:physical`, synthesized so they
/// can be spliced onto a mesh clone (see #gmsh_synthesize_tags_41).
/// `mGeometrical` is the entity tag of each block and `mPhysical` its physical
/// group; the two agree whenever a block's region tag is unique within its
/// dimension. `mPhysical` is empty when the mesh has no regions at all, so no
/// physical group is invented for it.
struct GmshSynthesizedTags {
    NDArray mDimTags;
    std::vector<NDArray> mGeometrical;
    std::vector<NDArray> mPhysical;
};

/**
 * @brief Split every cell block whose cells carry more than one resolved
 * physical tag into one block per tag, for format 4.1 (roadmap 6.1.2).
 *
 * A 4.1 element block lives on one entity and an entity has one physical
 * group, so a block that several regions share (every face of a
 * `mesh_cad_surface` result is in one triangle block, a `face:<k>` region
 * each) has to become several blocks before any entity can be synthesized.
 * The sub-blocks of a block follow the order in which their tags first appear,
 * and each keeps its cells in their original order; every cell data array is
 * split the same way, and the points and their data are untouched. A mesh
 * whose blocks are all uniform is left alone, so its bytes do not change.
 * @param rFlatTags per-cell resolved tag, block-major (#gmsh_flat_tags_from_regions).
 * @param rOut receives the split mesh (geometry and data, no regions: the
 *        writer takes the group names from the input mesh).
 * @param rOutTags receives @p rFlatTags in the split mesh's block order.
 * @return true when some block was split; false leaves @p rOut untouched. A
 *         ragged block or a cell data array whose length is not the block's
 *         disables the split, and the caller warns as before.
 */
bool gmsh_split_blocks_by_tag_41(const Mesh& rMesh, const std::vector<std::int64_t>& rFlatTags,
                                 Mesh& rOut, std::vector<std::int64_t>& rOutTags) {
    if (rFlatTags.empty())
        return false;
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::size_t nblocks = rMesh.NumCellBlocks();
    std::vector<std::vector<std::vector<std::int64_t>>> groups(nblocks);
    bool any = false;
    for (std::size_t b = 0; b < nblocks; ++b) {
        const std::size_t start = static_cast<std::size_t>(bases[b]);
        const std::size_t end = static_cast<std::size_t>(bases[b + 1]);
        std::unordered_map<std::int64_t, std::size_t> slot;
        for (std::size_t c = start; c < end; ++c) {
            const auto [it, fresh] = slot.emplace(rFlatTags[c], groups[b].size());
            if (fresh)
                groups[b].emplace_back();
            groups[b][it->second].push_back(static_cast<std::int64_t>(c - start));
        }
        any = any || groups[b].size() > 1;
    }
    if (!any)
        return false;
    const std::vector<std::string> cell_names = rMesh.CellDataNames();
    for (const std::string& name : cell_names) {
        if (rMesh.CellDataNumBlocks(name) != nblocks)
            return false;
        for (std::size_t b = 0; b < nblocks; ++b) {
            const NDArray& d = rMesh.CellData(name, b);
            if (groups[b].size() > 1 &&
                (d.Shape().empty() || d.Shape()[0] != rMesh.Cells(b).NumCells()))
                return false;
        }
    }

    Mesh out;
    out.AssignPoints(detail::data_owned_copy(rMesh.Points()));
    for (const std::string& name : rMesh.PointDataNames())
        out.AddPointData(name, detail::data_owned_copy(rMesh.PointData(name)));
    for (const std::string& name : rMesh.FieldDataNames())
        out.AddFieldData(name, detail::data_owned_copy(rMesh.FieldData(name)));
    rOutTags.clear();
    rOutTags.reserve(rFlatTags.size());
    for (std::size_t b = 0; b < nblocks; ++b) {
        const auto cb = rMesh.Cells(b);
        if (groups[b].size() <= 1) {
            detail::append_cell_block_copy(out, cb);
        } else {
            for (const auto& r_idx : groups[b])
                detail::append_cell_block_rows(out, cb, r_idx);
        }
        for (const auto& r_idx : groups[b])
            for (const std::int64_t c : r_idx)
                rOutTags.push_back(rFlatTags[static_cast<std::size_t>(bases[b] + c)]);
    }
    for (const std::string& name : cell_names) {
        std::vector<NDArray> blocks;
        for (std::size_t b = 0; b < nblocks; ++b) {
            const NDArray& d = rMesh.CellData(name, b);
            if (groups[b].size() <= 1) {
                blocks.push_back(detail::data_owned_copy(d));
                continue;
            }
            for (const auto& r_idx : groups[b])
                blocks.push_back(detail::subset_gather_rows(d, r_idx));
        }
        out.AddCellData(name, std::move(blocks));
    }
    rOut = std::move(out);
    return true;
}

/**
 * @brief Synthesize 4.1 entity tag data for a mesh that carries no
 * `gmsh:dim_tags` of its own: from its `Cell` regions (v11.5.0, roadmap §1 tier
 * B3), or, with none, from the cell blocks alone.
 *
 * Format 4.1 records physical-group membership only through `$Entities`, so
 * a tag alone (as 2.2's per-element column carries) is not enough here. One
 * entity per cell block: this writer's `$Elements` model is one gmsh element
 * block per meshio++ cell block, so a block whose cells do not all agree on
 * the same resolved tag is split first (#gmsh_split_blocks_by_tag_41); one
 * that cannot be (a cell array of the wrong length) keeps
 * physical group 0 (none), and a warning names it.
 *
 * An entity is the pair (dimension, tag), so two blocks of one dimension need
 * two tags. A block keeps its region tag as its entity tag while that tag is
 * positive and no earlier block of the same dimension has taken it, which
 * leaves a block-aligned mesh with the bytes it always had. Every other block
 * (no region, or a region tag another block already holds, as a triangle and a
 * quad block of one region do) is given the smallest positive tag still free in
 * its dimension, in block order, so a mixed mesh gets an entity per block
 * instead of a collision.
 *
 * A point's entity is the highest-dimension block touching it, ties broken by
 * block order -- gmsh's own convention (a lower-dimension region's nodes inside
 * a volume belong to the volume).
 * @param rFlatTags per-cell resolved physical tag, block-major, from
 *        #gmsh_flat_tags_from_regions; empty when the mesh has no regions
 *        (every block is then untagged and no physical group is synthesized).
 */
GmshSynthesizedTags gmsh_synthesize_tags_41(
    const Mesh& rMesh, const std::vector<std::int64_t>& rFlatTags,
    const std::function<int(const std::string&)>& rCellDim) {
    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    const std::size_t nblocks = rMesh.NumCellBlocks();
    std::vector<std::int64_t> block_tag(nblocks, 0);
    std::vector<int> block_dim(nblocks, 0);
    for (std::size_t b = 0; b < nblocks; ++b) {
        const auto cb = rMesh.Cells(b);
        block_dim[b] = rCellDim(std::string(cb.Type()));
        if (rFlatTags.empty())
            continue;
        const std::size_t start = static_cast<std::size_t>(bases[b]);
        const std::size_t end = static_cast<std::size_t>(bases[b + 1]);
        std::int64_t tag = end > start ? rFlatTags[start] : 0;
        bool uniform = true;
        for (std::size_t c = start; c < end; ++c) {
            if (rFlatTags[c] != tag) {
                uniform = false;
                break;
            }
        }
        if (!uniform) {
            log::warn(
                "Gmsh writer: cell block {} ('{}') spans more than one region; no single "
                "physical tag can be written for it in format 4.1",
                b, cb.Type());
            tag = 0;
        }
        block_tag[b] = tag;
    }

    // Entity tag per block, unique within each dimension (see above).
    std::vector<std::int64_t> entity_tag(nblocks, 0);
    std::set<std::pair<int, std::int64_t>> taken;
    std::vector<std::uint8_t> placed(nblocks, 0);
    for (std::size_t b = 0; b < nblocks; ++b) {
        if (block_tag[b] > 0 && taken.emplace(block_dim[b], block_tag[b]).second) {
            entity_tag[b] = block_tag[b];
            placed[b] = true;
        }
    }
    std::map<int, std::int64_t> next_free;
    for (std::size_t b = 0; b < nblocks; ++b) {
        if (placed[b])
            continue;
        std::int64_t& candidate = next_free.try_emplace(block_dim[b], 1).first->second;
        while (taken.count({block_dim[b], candidate}) != 0)
            ++candidate;
        taken.emplace(block_dim[b], candidate);
        entity_tag[b] = candidate;
    }

    const std::size_t npts = rMesh.NumPoints();
    std::vector<int> point_dim(npts, -1);
    std::vector<std::int64_t> point_tag(npts, 0);
    const auto claim = [&](std::int64_t Point, int Dim, std::int64_t Tag) {
        if (Point < 0 || static_cast<std::size_t>(Point) >= npts)
            return;
        const auto p = static_cast<std::size_t>(Point);
        if (Dim > point_dim[p]) {
            point_dim[p] = Dim;
            point_tag[p] = Tag;
        }
    };
    for (std::size_t b = 0; b < nblocks; ++b) {
        const auto cb = rMesh.Cells(b);
        const int dim = block_dim[b];
        const std::size_t nc = cb.NumCells();
        if (cb.IsPolyhedron()) {
            for (std::size_t c = 0; c < cb.NumCells(); ++c)
                for (std::size_t f = 0; f < cb.NumFaces(c); ++f) {
                    const auto [p_nodes, size] = cb.Face(c, f);
                    for (std::size_t k = 0; k < size; ++k)
                        claim(p_nodes[k], dim, entity_tag[b]);
                }
            continue;
        }
        const std::size_t npc = cb.IsRagged() ? 0 : cb.NodesPerCell();
        std::optional<detail::Int64View> indices;
        if (!cb.IsRagged())
            indices.emplace(cb.Conn());
        for (std::size_t i = 0; i < nc; ++i) {
            const std::size_t rowsize = cb.IsRagged() ? cb.RowSize(i) : npc;
            const std::int64_t* row = cb.IsRagged() ? cb.Row(i) : nullptr;
            for (std::size_t k = 0; k < rowsize; ++k) {
                claim(row ? row[k] : (*indices)[i * npc + k], dim, entity_tag[b]);
            }
        }
    }

    GmshSynthesizedTags out;
    out.mDimTags = NDArray::Uninit(DType::Int64, {npts, std::size_t{2}});
    std::int64_t* dt = out.mDimTags.As<std::int64_t>();
    for (std::size_t p = 0; p < npts; ++p) {
        dt[p * 2 + 0] = point_dim[p] < 0 ? 0 : point_dim[p];
        dt[p * 2 + 1] = point_tag[p];
    }
    out.mGeometrical.reserve(nblocks);
    for (std::size_t b = 0; b < nblocks; ++b) {
        const std::size_t n = static_cast<std::size_t>(bases[b + 1] - bases[b]);
        NDArray g = NDArray::Uninit(DType::Int64, {n});
        std::fill(g.As<std::int64_t>(), g.As<std::int64_t>() + n, entity_tag[b]);
        out.mGeometrical.push_back(std::move(g));
        if (rFlatTags.empty())
            continue;
        NDArray p = NDArray::Uninit(DType::Int64, {n});
        std::fill(p.As<std::int64_t>(), p.As<std::int64_t>() + n, block_tag[b]);
        out.mPhysical.push_back(std::move(p));
    }
    return out;
}

}  // namespace

void write_gmsh22(const std::string& rPath, const Mesh& rMesh, bool binary) {
    write_gmsh22(rPath, rMesh, binary, GmshInfo{});
}

void write_gmsh22(const std::string& rPath, const Mesh& rMesh, bool binary, const GmshInfo& rInfo) {
    gmsh_validate_periodic(rInfo, rMesh.NumPoints(), 22);
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const std::size_t num_points = rMesh.NumPoints();
    const NDArray& points = rMesh.Points();
    const std::size_t dim = points.Shape().size() >= 2 ? points.Shape()[1] : 0;
    const std::size_t nblocks = rMesh.NumCellBlocks();

    // Tag cell data ("gmsh:physical"/"gmsh:geometrical") is written inline with
    // the elements; per-block zeros stand in when a tag column is absent.
    // Region tags are resolved once and shared with $PhysicalNames below, so a
    // freshly allocated tag (v11.5.0, roadmap §1 tier B3) agrees everywhere.
    const std::vector<GmshRegionTag> region_tags = gmsh_resolve_region_tags(rMesh);
    const bool has_physical = rMesh.HasCellData("gmsh:physical");
    const bool has_geometrical = rMesh.HasCellData("gmsh:geometrical");
    std::vector<NDArray> zeros_phys, zeros_geom;
    if (!has_physical) {
        // No gmsh:physical column of its own: synthesize one from any tagged
        // Cell regions (native tag or freshly allocated), so a mesh whose
        // groups came from another format still writes real physical groups.
        // With no such regions this yields the per-block zeros it always
        // did, and the output is byte-identical.
        zeros_phys = gmsh_tags_from_regions(rMesh, region_tags);
        if (zeros_phys.empty())
            for (const auto cb : rMesh.CellRange())
                zeros_phys.emplace_back(DType::Int32, std::vector<std::size_t>{cb.NumCells()});
    }
    if (!has_geometrical)
        for (const auto cb : rMesh.CellRange())
            zeros_geom.emplace_back(DType::Int32, std::vector<std::size_t>{cb.NumCells()});

    os << "$MeshFormat\n2.2 " << (binary ? 1 : 0) << " 8\n";
    if (binary) {
        std::int32_t one = 1;
        os.write(reinterpret_cast<const char*>(&one), 4);
        os << '\n';
    }
    os << "$EndMeshFormat\n";

    write_physical_names(os, rMesh, region_tags);

    // Nodes.
    os << "$Nodes\n" << num_points << "\n";
    const detail::DoubleView point_values(points);
    if (binary) {
        for (std::size_t i = 0; i < num_points; ++i) {
            std::int32_t id = static_cast<std::int32_t>(i + 1);
            os.write(reinterpret_cast<const char*>(&id), 4);
            for (std::size_t c = 0; c < 3; ++c) {
                double v = (c < dim) ? point_values[i * dim + c] : 0.0;
                os.write(reinterpret_cast<const char*>(&v), 8);
            }
        }
        os << '\n';
    } else {
        // "<id> x y z" per node, formatted in parallel chunks, one number at
        // a time (`CNumber`: `to_chars` for `%.16e`, roadmap 5.7.1).
        const detail::CNumber number;
        detail::write_row_chunks(
            os, num_points, [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                for (std::size_t i = First; i < Last; ++i) {
                    detail::append_int(rBuf, static_cast<std::int64_t>(i + 1));
                    for (std::size_t c = 0; c < 3; ++c) {
                        rBuf.push_back(' ');
                        number.Append(rBuf, "%.16e", c < dim ? point_values[i * dim + c] : 0.0);
                    }
                    rBuf.push_back('\n');
                }
            });
    }
    os << "$EndNodes\n";

    // Elements.
    std::size_t total_cells = 0;
    for (const auto cb : rMesh.CellRange())
        total_cells += cb.NumCells();
    os << "$Elements\n" << total_cells << "\n";
    const auto& m2g = meshio_to_gmsh_type();
    std::size_t consecutive = 0;
    for (std::size_t k = 0; k < nblocks; ++k) {
        const auto cb = rMesh.Cells(k);
        const int gtype = gmsh_block_type(m2g, cb.Type());
        const NDArray& conn = cb.Conn();
        std::size_t n = detail::cols(conn);
        const std::vector<int>& perm = meshio_to_gmsh_perm(cb.Type());
        std::size_t count = cb.NumCells();
        const NDArray& ph = has_physical ? rMesh.CellData("gmsh:physical", k) : zeros_phys[k];
        const NDArray& ge = has_geometrical ? rMesh.CellData("gmsh:geometrical", k) : zeros_geom[k];
        const detail::Int64View physical(ph);
        const detail::Int64View geometrical(ge);
        const detail::Int64View indices(conn);

        if (binary) {
            std::int32_t hdr[3] = {gtype, static_cast<std::int32_t>(count), 2};
            os.write(reinterpret_cast<const char*>(hdr), 12);
            for (std::size_t r = 0; r < count; ++r) {
                std::int32_t id = static_cast<std::int32_t>(consecutive + r + 1);
                std::int32_t t0 = static_cast<std::int32_t>(physical[r]);
                std::int32_t t1 = static_cast<std::int32_t>(geometrical[r]);
                os.write(reinterpret_cast<const char*>(&id), 4);
                os.write(reinterpret_cast<const char*>(&t0), 4);
                os.write(reinterpret_cast<const char*>(&t1), 4);
                for (std::size_t j = 0; j < n; ++j) {
                    const std::size_t src = gmsh_perm_src(perm, j);
                    std::int32_t node = static_cast<std::int32_t>(indices[r * n + src] + 1);
                    os.write(reinterpret_cast<const char*>(&node), 4);
                }
            }
        } else {
            for (std::size_t r = 0; r < count; ++r) {
                os << (consecutive + r + 1) << ' ' << gtype << " 2 " << physical[r] << ' '
                   << geometrical[r];
                for (std::size_t j = 0; j < n; ++j) {
                    const std::size_t src = gmsh_perm_src(perm, j);
                    os << ' ' << (indices[r * n + src] + 1);
                }
                os << '\n';
            }
        }
        consecutive += count;
    }
    if (binary)
        os << '\n';
    os << "$EndElements\n";
    gmsh_write_periodic(os, rInfo, binary, 22);

    gmsh_write_kept_sections(os, rMesh, binary);
    gmsh_write_node_data(os, rMesh, binary);

    for (const auto& name : rMesh.CellDataNames()) {
        if (name == "gmsh:physical" || name == "gmsh:geometrical" || name == "cell_tags" ||
            name.starts_with(std::string_view(kGmshElementNodePrefix)))
            continue;
        write_data(os, "ElementData", name, rMesh, binary);
    }
    gmsh_write_element_node_data(os, rMesh, binary);
}

void write_gmsh41(const std::string& rPath, const Mesh& rMesh, bool binary) {
    write_gmsh41(rPath, rMesh, binary, GmshInfo{});
}

void write_gmsh41(const std::string& rPath, const Mesh& rMeshIn, bool binary,
                  const GmshInfo& rInfo) {
    gmsh_validate_periodic(rInfo, rMeshIn.NumPoints(), 41);
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const int data_size = 8;

    auto put_u64 = [&](std::uint64_t v) { os.write(reinterpret_cast<const char*>(&v), 8); };
    auto put_i32 = [&](std::int32_t v) { os.write(reinterpret_cast<const char*>(&v), 4); };
    auto put_f64 = [&](double v) { os.write(reinterpret_cast<const char*>(&v), 8); };

    const auto& topo = topological_dimension();
    auto cell_dim = [&](const std::string& t) -> int {
        if (const int polytope = gmsh_polytope_type(t); polytope != 0)
            return polytope == kGmshPolyhedron ? 3 : 2;
        auto it = topo.find(t);
        return it == topo.end() ? 0 : it->second;
    };
    // Polygons and polyhedra exist from format 4.2 on; any other mesh is written as 4.1,
    // which every Gmsh since 4.2.2 reads.
    bool format42 = false;
    for (const auto cb : rMeshIn.CellRange())
        format42 = format42 || gmsh_polytope_type(cb.Type()) != 0;

    // Region tags, resolved once and shared with $PhysicalNames below, so a
    // freshly allocated tag agrees everywhere (v11.5.0, roadmap §1 tier B3).
    // Format 4.1 records physical-group membership only through $Entities --
    // unlike 2.2's per-element tag column, a mesh with no gmsh:dim_tags of
    // its own needs synthesized point/cell tag data before anything below
    // can see it. Working on a clone carrying that data reuses every
    // existing gmsh:dim_tags-aware code path (entity building, $Entities,
    // $Elements) rather than three parallel fallback branches.
    const std::vector<GmshRegionTag> region_tags = gmsh_resolve_region_tags(rMeshIn);
    Mesh gmsh41_synth;
    bool synthesized = false;
    Mesh gmsh41_split;
    const Mesh* p_source = &rMeshIn;
    if (!rMeshIn.HasPointData("gmsh:dim_tags")) {
        std::vector<std::int64_t> flat = gmsh_flat_tags_from_regions(rMeshIn, region_tags);
        // A block several regions share becomes one block per region first
        // (roadmap 6.1.2), so each can be its own entity with its own group.
        std::vector<std::int64_t> split_flat;
        if (gmsh_split_blocks_by_tag_41(rMeshIn, flat, gmsh41_split, split_flat)) {
            p_source = &gmsh41_split;
            flat = std::move(split_flat);
        }
        const Mesh& r_source = *p_source;
        // Without regions a mesh of several cell blocks (a mixed mesh) still
        // needs one entity per block, or its blocks would share an entity; a
        // single block keeps the legacy one-block output, and so does a mesh
        // that brings its own entity tags.
        const bool blocks_only = flat.empty() && r_source.NumCellBlocks() > 1 &&
                                 r_source.NumPoints() > 0 &&
                                 !r_source.HasCellData("gmsh:geometrical");
        if (!flat.empty() || blocks_only) {
            const GmshSynthesizedTags synth = gmsh_synthesize_tags_41(r_source, flat, cell_dim);
            // The split mesh is already a private copy; anything else is cloned.
            gmsh41_synth =
                p_source == &gmsh41_split ? std::move(gmsh41_split) : detail::clone_mesh(rMeshIn);
            gmsh41_synth.AddPointData("gmsh:dim_tags", synth.mDimTags);
            gmsh41_synth.AddCellData("gmsh:geometrical", synth.mGeometrical);
            if (!synth.mPhysical.empty())
                gmsh41_synth.AddCellData("gmsh:physical", synth.mPhysical);
            synthesized = true;
        }
    }
    const Mesh& r_mesh = synthesized ? gmsh41_synth : rMeshIn;

    const std::size_t num_points = r_mesh.NumPoints();
    const NDArray& points = r_mesh.Points();
    const std::size_t dim = points.Shape().size() >= 2 ? points.Shape()[1] : 0;

    // "gmsh:geometrical" supplies the per-block entity tag below; the other
    // tag names are excluded from the $NodeData/$ElementData sections.
    const bool has_geometrical = r_mesh.HasCellData("gmsh:geometrical");

    os << "$MeshFormat\n"
       << (format42 ? "4.2 " : "4.1 ") << (binary ? 1 : 0) << " " << data_size << "\n";
    if (binary) {
        put_i32(1);
        os << '\n';
    }
    os << "$EndMeshFormat\n";

    write_physical_names(os, rMeshIn, region_tags);

    // The 3-padded coordinates of the points `rIndexOf(0 .. Count-1)`, one
    // line each, formatted the one way both the single-block and per-entity
    // paths use: in parallel chunks, one number at a time (`CNumber`:
    // `to_chars` for `%.16e`, roadmap 5.7.1).
    const detail::DoubleView point_values(points);
    const detail::CNumber number;
    auto put_coords_ascii = [&](std::size_t Count, auto&& rIndexOf) {
        detail::write_row_chunks(
            os, Count, [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                for (std::size_t r = First; r < Last; ++r) {
                    const std::size_t i = rIndexOf(r);
                    for (std::size_t c = 0; c < 3; ++c) {
                        if (c)
                            rBuf.push_back(' ');
                        number.Append(rBuf, "%.16e", c < dim ? point_values[i * dim + c] : 0.0);
                    }
                    rBuf.push_back('\n');
                }
            });
    };

    const std::vector<GmshWriteEntity41> entities = gmsh_entity_blocks_41(r_mesh, cell_dim);

    // $Entities, and with it the per-entity $Nodes blocks, only when the mesh
    // says which entity each node belongs to. Without that the legacy
    // single-block output below is emitted byte for byte as before.
    if (!entities.empty()) {
        const bool has_physical = r_mesh.HasCellData("gmsh:physical");
        std::array<std::size_t, 4> per_dim{};
        for (const auto& e : entities)
            ++per_dim[static_cast<std::size_t>(e.mDim)];

        os << "$Entities\n";
        if (binary) {
            for (int d = 0; d < 4; ++d)
                put_u64(per_dim[static_cast<std::size_t>(d)]);
        } else {
            os << per_dim[0] << " " << per_dim[1] << " " << per_dim[2] << " " << per_dim[3] << "\n";
        }
        for (const auto& e : entities) {
            const bool paired = e.mCellBlock != static_cast<std::size_t>(-1);
            // The bounding box is written as zeros, matching the Python
            // reference writer: recovering a real one would mean a min/max pass
            // over each entity's points, and gmsh recomputes it on load anyway.
            std::int32_t ptag = 0;
            bool has_ptag = false;
            if (paired && has_physical &&
                e.mCellBlock < r_mesh.CellDataNumBlocks("gmsh:physical") &&
                r_mesh.CellData("gmsh:physical", e.mCellBlock).Size() > 0) {
                ptag = static_cast<std::int32_t>(
                    detail::read_int(r_mesh.CellData("gmsh:physical", e.mCellBlock), 0));
                has_ptag = true;
            }
            const std::vector<std::int32_t>* bounds = nullptr;
            if (paired && e.mDim > 0 && e.mCellBlock < rInfo.mBoundingEntities.size() &&
                !rInfo.mBoundingEntities[e.mCellBlock].empty())
                bounds = &rInfo.mBoundingEntities[e.mCellBlock];

            if (binary) {
                put_i32(e.mTag);
                for (int k = 0; k < (e.mDim == 0 ? 3 : 6); ++k)
                    put_f64(0.0);
                put_u64(has_ptag ? 1u : 0u);
                if (has_ptag)
                    put_i32(ptag);
                if (e.mDim > 0) {
                    put_u64(bounds ? bounds->size() : 0u);
                    if (bounds)
                        for (std::int32_t b : *bounds)
                            put_i32(b);
                    if (format42)
                        put_u64(0);  // embedded entities
                }
            } else {
                os << e.mTag << " ";
                os << (e.mDim == 0 ? "0 0 0 " : "0 0 0 0 0 0 ");
                if (has_ptag)
                    os << "1 " << ptag << " ";
                else
                    os << "0 ";
                if (e.mDim > 0) {
                    if (bounds) {
                        os << bounds->size() << " ";
                        for (std::int32_t b : *bounds)
                            os << b << " ";
                    } else {
                        os << "0" << (format42 ? " " : "");
                    }
                    os << (format42 ? "0\n" : "\n");
                } else {
                    os << "\n";
                }
            }
        }
        if (binary)
            os << '\n';
        os << "$EndEntities\n";
    }

    os << "$Nodes\n";
    if (entities.empty()) {
        // Legacy path: one entity block covering every node.
        int node_dim = r_mesh.NumCellBlocks() == 0 ? 0 : cell_dim(r_mesh.Cells(0).Type());
        if (binary) {
            put_u64(1);
            put_u64(num_points);
            put_u64(1);
            put_u64(num_points);
            put_i32(node_dim);
            put_i32(0);
            put_i32(0);
            put_u64(num_points);
            // Node tags 1..num_points and the (3-padded) coords, each as one write
            // instead of a stream call per scalar (native endianness).
            std::vector<std::uint64_t> ntags(num_points);
            for (std::size_t i = 0; i < num_points; ++i)
                ntags[i] = i + 1;
            os.write(reinterpret_cast<const char*>(ntags.data()),
                     static_cast<std::streamsize>(num_points * 8));
            std::vector<double> cbuf(num_points * 3, 0.0);
            detail::dispatch_dtype(points.Dtype(), [&]<class T>() {
                const T* src = points.As<T>();
                parallel_for_bw(num_points, [&](std::size_t i) {
                    for (std::size_t c = 0; c < dim && c < 3; ++c)
                        cbuf[i * 3 + c] = static_cast<double>(src[i * dim + c]);
                });
            });
            os.write(reinterpret_cast<const char*>(cbuf.data()),
                     static_cast<std::streamsize>(num_points * 3 * 8));
            os << '\n';
        } else {
            os << "1 " << num_points << " 1 " << num_points << "\n";
            os << node_dim << " 0 0 " << num_points << "\n";
            for (std::size_t i = 0; i < num_points; ++i)
                os << (i + 1) << "\n";
            put_coords_ascii(num_points, [](std::size_t r) { return r; });
        }
    } else {
        // One block per entity that owns nodes -- an entity may own none (see
        // gmsh_entity_blocks_41), and an empty block would be legal but is not
        // what the reference writer emits. Node tags stay the global 1-based
        // point ids, so each block's list is sparse: exactly the case the
        // reader's tag->row remap exists for.
        std::size_t num_node_blocks = 0;
        for (const auto& e : entities)
            if (!e.mNodes.empty())
                ++num_node_blocks;
        if (binary) {
            put_u64(num_node_blocks);
            put_u64(num_points);
            put_u64(1);
            put_u64(num_points);
        } else {
            os << num_node_blocks << " " << num_points << " 1 " << num_points << "\n";
        }
        for (const auto& e : entities) {
            if (e.mNodes.empty())
                continue;
            const std::size_t nb = e.mNodes.size();
            if (binary) {
                put_i32(e.mDim);
                put_i32(e.mTag);
                put_i32(0);  // parametric
                put_u64(nb);
                std::vector<std::uint64_t> ntags(nb);
                for (std::size_t i = 0; i < nb; ++i)
                    ntags[i] = static_cast<std::uint64_t>(e.mNodes[i]) + 1;
                os.write(reinterpret_cast<const char*>(ntags.data()),
                         static_cast<std::streamsize>(nb * 8));
                std::vector<double> cbuf(nb * 3, 0.0);
                detail::dispatch_dtype(points.Dtype(), [&]<class T>() {
                    const T* src = points.As<T>();
                    parallel_for_bw(nb, [&](std::size_t i) {
                        const std::size_t p = static_cast<std::size_t>(e.mNodes[i]);
                        for (std::size_t c = 0; c < dim && c < 3; ++c)
                            cbuf[i * 3 + c] = static_cast<double>(src[p * dim + c]);
                    });
                });
                os.write(reinterpret_cast<const char*>(cbuf.data()),
                         static_cast<std::streamsize>(nb * 3 * 8));
            } else {
                os << e.mDim << " " << e.mTag << " 0 " << nb << "\n";
                for (std::size_t i = 0; i < nb; ++i)
                    os << (e.mNodes[i] + 1) << "\n";
                put_coords_ascii(
                    nb, [&](std::size_t r) { return static_cast<std::size_t>(e.mNodes[r]); });
            }
        }
        if (binary)
            os << '\n';
    }
    os << "$EndNodes\n";

    // Elements: one block per cell block, polygons and polyhedra in a section of
    // their own. Tags follow the mesh's block order across both, and so do the rows of
    // the data sections.
    std::size_t total_cells = 0, num_blocks = 0;
    for (const auto cb : r_mesh.CellRange())
        if (gmsh_polytope_type(cb.Type()) == 0) {
            total_cells += cb.NumCells();
            ++num_blocks;
        }
    const auto& m2g = meshio_to_gmsh_type();
    os << "$Elements\n";
    if (binary) {
        put_u64(num_blocks);
        put_u64(total_cells);
        put_u64(1);
        put_u64(total_cells);
    } else {
        os << num_blocks << " " << total_cells << " 1 " << total_cells << "\n";
    }
    std::size_t tag0 = 1;
    for (std::size_t ci = 0; ci < r_mesh.NumCellBlocks(); ++ci) {
        const auto cb = r_mesh.Cells(ci);
        if (gmsh_polytope_type(cb.Type()) != 0) {
            tag0 += cb.NumCells();
            continue;
        }
        const int gtype = gmsh_block_type(m2g, cb.Type());
        int bdim = cell_dim(cb.Type());
        int entity_tag =
            (has_geometrical && ci < r_mesh.CellDataNumBlocks("gmsh:geometrical") &&
             r_mesh.CellData("gmsh:geometrical", ci).Size() > 0)
                ? static_cast<int>(detail::read_int(r_mesh.CellData("gmsh:geometrical", ci), 0))
                : 0;
        const NDArray& conn = cb.Conn();
        std::size_t n = detail::cols(conn);
        const std::vector<int>& perm = meshio_to_gmsh_perm(cb.Type());
        std::size_t count = cb.NumCells();
        if (binary) {
            put_i32(bdim);
            put_i32(entity_tag);
            put_i32(gtype);
            put_u64(count);
            // One buffer per block: [tag, node0..node(n-1)] u64, native, one write.
            const int* prm = perm.empty() ? nullptr : perm.data();
            const std::size_t stride = n + 1;
            std::vector<std::uint64_t> ebuf(count * stride);
            const std::uint64_t base = tag0;
            detail::dispatch_dtype(conn.Dtype(), [&]<class T>() {
                const T* src = conn.As<T>();
                parallel_for_bw(count, [&](std::size_t r) {
                    std::uint64_t* o = ebuf.data() + r * stride;
                    o[0] = base + r;
                    for (std::size_t j = 0; j < n; ++j) {
                        std::size_t sc = prm ? static_cast<std::size_t>(prm[j]) : j;
                        o[j + 1] = static_cast<std::uint64_t>(src[r * n + sc]) + 1;
                    }
                });
            });
            os.write(reinterpret_cast<const char*>(ebuf.data()),
                     static_cast<std::streamsize>(ebuf.size() * 8));
        } else {
            os << bdim << " " << entity_tag << " " << gtype << " " << count << "\n";
            const detail::Int64View indices(conn);
            for (std::size_t r = 0; r < count; ++r) {
                os << (tag0 + r);
                for (std::size_t j = 0; j < n; ++j) {
                    const std::size_t src = gmsh_perm_src(perm, j);
                    os << " " << (indices[r * n + src] + 1);
                }
                os << "\n";
            }
        }
        tag0 += count;
    }
    if (binary)
        os << '\n';
    os << "$EndElements\n";
    if (format42)
        gmsh_write_polytopes(os, r_mesh, binary);
    gmsh_write_periodic(os, rInfo, binary, 41);

    gmsh_write_kept_sections(os, r_mesh, binary, format42);
    gmsh_write_node_data(os, r_mesh, binary, format42);

    for (const auto& name : r_mesh.CellDataNames()) {
        if (name == "gmsh:physical" || name == "gmsh:geometrical" || name == "cell_tags" ||
            name.starts_with(std::string_view(kGmshElementNodePrefix)))
            continue;
        if (format42) {
            GmshDataBlock42 block;
            for (std::size_t k = 0; k < r_mesh.CellDataNumBlocks(name); ++k)
                block.mArrays.push_back(&r_mesh.CellData(name, k));
            const std::size_t width = block.mArrays.empty() ? 1 : detail::cols(*block.mArrays[0]);
            gmsh_write_data_42(os, "ElementData", name, width, {block}, binary);
            continue;
        }
        write_data(os, "ElementData", name, r_mesh, binary);
    }
    gmsh_write_element_node_data(os, r_mesh, binary, format42);
}

MeshMetadata read_gmsh_metadata(const std::string& rPath, const ReadOptions& rOpts) {
    const detail::FileSource source(rPath, rOpts.mMmap);
    if (gmsh_has_periodic(source.View())) {
        // A summary returns no mesh to lose the side channel from. Validate
        // it through the info-bearing reader, including the node-tag remap.
        GmshInfo info;
        ReadOptions options;
        options.mMmap = rOpts.mMmap;
        const auto mesh = read_gmsh(rPath, info, options);
        auto metadata = metadata_from_mesh(mesh);
        metadata.mTimeValues = gmsh_scan_time_values(source.View());
        metadata.mFellBackToFullRead = true;
        return metadata;
    }
    GmshCursor cur(source.View());

    if (gmsh_trim(cur.read_line()) != "$MeshFormat")
        throw ReadError("Expected $MeshFormat");
    detail::TextStream fss(cur.Line(true));
    std::string version;
    int file_type = 0, data_size = 8;
    fss >> version >> file_type >> data_size;
    const bool is_ascii = (file_type == 0);
    if (!is_ascii) {
        cur.ReadByteOrder();
        if (cur.mPos < source.Size() && source.View()[cur.mPos] == '\n')
            ++cur.mPos;
    }
    cur.skip_to_end("MeshFormat");

    // Only 4.1 has typed element blocks whose headers make a summary cheap;
    // 2.2 stores a per-element type, so declining here costs a full read but
    // never a wrong answer (registry_read_metadata falls back).
    if (version != "4.1" && version != "4.2" &&
        (version != "4" || !is_ascii || gmsh_plain_4_is_40(source.View())))
        throw ReadError("Gmsh: only formats 4.1 and 4.2 have a header-only metadata path");

    GmshMeta41 meta;
    GmshEntities41 entities;
    // $PhysicalNames and $Entities are both small and both precede $Elements,
    // so a summary can report gmsh:physical and the named regions without ever
    // touching a coordinate or a connectivity row.
    std::unordered_map<std::string, NDArray> field_data;
    // The sorted union of every $NodeData/$ElementData section's time value --
    // the same timeline ReadOptions::mTimeStep indexes into on a real read.
    std::set<double> time_values;
    while (!cur.eof()) {
        const std::string line = cur.next_nonblank();
        if (line.empty())
            break;
        if (line[0] != '$')
            throw ReadError("Gmsh: unexpected line " + line);
        const std::string env = gmsh_trim(line.substr(1));
        if (env == "Nodes")
            gmsh_scan_nodes_41(cur, is_ascii, data_size, meta);
        else if (env == "Elements")
            gmsh_scan_elements_41(cur, is_ascii, data_size, meta);
        else if (env == "PhysicalNames")
            read_physical_names(cur, field_data);
        else if (env == "Entities")
            entities = read_entities_41(cur, is_ascii, data_size,
                                        version == "4.2" ? GmshMinor::V42 : GmshMinor::V41);
        else if (env == "Polytopes" && version == "4.2")
            gmsh_scan_polytopes_42(cur, is_ascii, data_size, meta);
        else if (env == "NodeData") {
            const GmshDataHeader h = gmsh_scan_data_header(cur, "NodeData");
            meta.mPointDataNames.push_back(h.mName);
            time_values.insert(h.mTime);
        } else if (env == "ElementData") {
            const GmshDataHeader h = gmsh_scan_data_header(cur, "ElementData");
            meta.mCellDataNames.push_back(h.mName);
            time_values.insert(h.mTime);
        } else if (env == "Periodic")
            throw ReadError("Gmsh $" + env + " not supported by the C++ reader");
        else
            cur.skip_to_end(env);
    }

    if (version == "4.2") {
        std::vector<std::uint8_t> polytope;
        for (const CellBlockInfo& info : meta.mBlocks)
            polytope.push_back(gmsh_polytope_type(info.mType) != 0);
        const auto order = gmsh_block_order_42(meta.mFirstTags, polytope);
        gmsh_reorder_blocks(meta.mBlocks, order);
        gmsh_reorder_blocks(meta.mBlockEntities, order);
    }

    MeshMetadata out;
    out.mNumPoints = meta.mNumPoints;
    out.mPointDim = 3;  // gmsh coordinates are always 3-D
    out.mCellBlocks = std::move(meta.mBlocks);
    out.mPointDataNames = std::move(meta.mPointDataNames);
    out.mCellDataNames = std::move(meta.mCellDataNames);
    // The reader synthesizes these from the entity structure, so a summary must
    // list them too or it would disagree with a real read.
    if (meta.mHasDimTags)
        out.mPointDataNames.emplace_back("gmsh:dim_tags");
    if (!out.mCellBlocks.empty()) {
        out.mCellDataNames.emplace_back("gmsh:geometrical");
        if (entities.mAnyPhysical)
            out.mCellDataNames.emplace_back("gmsh:physical");
    }
    // A multi-step field's name is pushed once per $NodeData/$ElementData
    // section (one per step), so dedup after sorting -- a summary listing
    // "u" three times for a three-step field would be a wrong answer, not
    // merely a noisy one.
    std::sort(out.mPointDataNames.begin(), out.mPointDataNames.end());
    out.mPointDataNames.erase(std::unique(out.mPointDataNames.begin(), out.mPointDataNames.end()),
                              out.mPointDataNames.end());
    std::sort(out.mCellDataNames.begin(), out.mCellDataNames.end());
    out.mCellDataNames.erase(std::unique(out.mCellDataNames.begin(), out.mCellDataNames.end()),
                             out.mCellDataNames.end());
    out.mTimeValues.assign(time_values.begin(), time_values.end());

    // Named regions, counted from the block headers alone. gmsh_attach_regions
    // groups by (physical tag, block topological dimension), so this does too --
    // a summary that disagreed with a real read would be worse than none.
    if (entities.mAnyPhysical && !field_data.empty()) {
        std::map<std::pair<std::int64_t, int>, std::string> names;
        for (const auto& kv : field_data) {
            if (kv.second.Size() < 2)
                continue;
            names.emplace(std::make_pair(detail::read_int(kv.second, 0),
                                         static_cast<int>(detail::read_int(kv.second, 1))),
                          kv.first);
        }
        std::map<std::pair<std::int64_t, int>, std::size_t> counts;
        for (std::size_t b = 0; b < out.mCellBlocks.size() && b < meta.mBlockEntities.size(); ++b) {
            const auto& [edim, etag] = meta.mBlockEntities[b];
            if (edim < 0 || edim >= 4)
                continue;
            const auto pit = entities.mPhysical[static_cast<std::size_t>(edim)].find(etag);
            if (pit == entities.mPhysical[static_cast<std::size_t>(edim)].end() ||
                pit->second.empty())
                continue;
            int dim = cell_type_dimension(cell_type_from_name(out.mCellBlocks[b].mType));
            if (dim < 0) {
                const auto tit = topological_dimension().find(out.mCellBlocks[b].mType);
                dim = tit != topological_dimension().end() ? tit->second : -1;
            }
            counts[{pit->second[0], dim}] += out.mCellBlocks[b].mNumCells;
        }
        for (const auto& [key, name] : names) {
            const auto cit = counts.find(key);
            if (cit == counts.end())
                continue;
            RegionSummary rs;
            rs.mName = name;
            rs.mKind = RegionKind::Cell;
            rs.mDim = key.second;
            rs.mTag = key.first;
            rs.mNumEntries = cit->second;
            out.mRegions.push_back(std::move(rs));
        }
    }

    out.mHasBBox = false;  // would require decoding the coordinates
    return out;
}

namespace {

/// The data sections (`$NodeData`, `$ElementData`) of a Gmsh file's bytes, each with its
/// `$End` line: what a later step adds to the file.
std::string gmsh_data_sections(const std::string& rBytes) {
    std::string out;
    for (const char* tag : {"NodeData", "ElementData"}) {
        const std::string begin = std::string("$") + tag + "\n";
        const std::string end = std::string("$End") + tag + "\n";
        std::size_t pos = 0;
        while ((pos = rBytes.find(begin, pos)) != std::string::npos) {
            std::size_t stop = rBytes.find(end, pos);
            if (stop == std::string::npos)
                break;
            stop += end.size();
            out.append(rBytes, pos, stop - pos);
            pos = stop;
        }
    }
    return out;
}

}  // namespace

struct GmshSeriesWriter::Impl {
    std::string mPath;
    bool mV41 = true;
    bool mBinary = false;
    std::size_t mSteps = 0;
    std::size_t mPoints = 0;
    std::vector<std::size_t> mBlockCells;
    bool mClosed = false;
};

GmshSeriesWriter::GmshSeriesWriter(const std::string& rPath, bool Version41, bool Binary)
    : mpImpl(std::make_unique<Impl>()) {
    mpImpl->mPath = rPath;
    mpImpl->mV41 = Version41;
    mpImpl->mBinary = Binary;
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);
}

GmshSeriesWriter::~GmshSeriesWriter() = default;
GmshSeriesWriter::GmshSeriesWriter(GmshSeriesWriter&&) noexcept = default;
GmshSeriesWriter& GmshSeriesWriter::operator=(GmshSeriesWriter&&) noexcept = default;

void GmshSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        throw WriteError("Gmsh series: the writer was moved from");
    Impl& s = *mpImpl;
    if (s.mClosed)
        throw WriteError("Gmsh series: the writer is finalized");
    const GmshSeriesLabel label{Time, static_cast<std::int64_t>(s.mSteps)};
    struct Scope {
        explicit Scope(const GmshSeriesLabel* pLabel) { gmsh_series_label = pLabel; }
        ~Scope() { gmsh_series_label = nullptr; }
    } scope(&label);
    const auto write = [&](const std::string& rPath) {
        if (s.mV41)
            write_gmsh41(rPath, rMesh, s.mBinary);
        else
            write_gmsh22(rPath, rMesh, s.mBinary);
    };
    detail::append_series_write_step(s.mPath, rMesh, s.mSteps, s.mPoints, s.mBlockCells,
                                     "Gmsh series", write, gmsh_data_sections);
}

std::size_t GmshSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mSteps : 0;
}

void GmshSeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mClosed)
        return;
    if (mpImpl->mSteps == 0)
        throw WriteError("Gmsh series: no step was written");
    mpImpl->mClosed = true;
}

}  // namespace meshioplusplus
