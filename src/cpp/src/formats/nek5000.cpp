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
// Nek5000 / NekRS binary .re2 mesh and #std .fld spectral-element field format.
// The Python twin is nek5000/_nek5000.py.

// System includes
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/drawing.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

[[noreturn]] void nek_fail(const std::string& rWhat) {
    throw ReadError("meshio++: nek5000: " + detail::drawing_safe(rWhat));
}

// Nek numbers a hexahedron's sides y-, x+, y+, x-, z-, z+; meshio++ x-, x+, y-, y+,
// z-, z+. A quadrilateral's sides agree.
constexpr std::array<std::int64_t, 6> kNekHexSides = {2, 1, 3, 0, 4, 5};
constexpr std::array<std::int64_t, 6> kNekQuadSides = {0, 1, 2, 3, 4, 5};

struct NekPointKey {
    std::uint64_t mX, mY, mZ;
    bool operator==(const NekPointKey& rOther) const noexcept {
        return mX == rOther.mX && mY == rOther.mY && mZ == rOther.mZ;
    }
};

struct NekPointHash {
    std::size_t operator()(const NekPointKey& rK) const noexcept {
        std::size_t h = std::hash<std::uint64_t>{}(rK.mX);
        h ^= std::hash<std::uint64_t>{}(rK.mY) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<std::uint64_t>{}(rK.mZ) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

std::uint64_t nek_double_bits(double V) noexcept {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &V, sizeof(bits));
    return bits;
}

/** @brief A binary file that knows its size and byte order. */
struct NekFile {
    decltype(detail::make_classic_ifstream("")) mIn;  // opened by make_classic_ifstream
    std::size_t mSize = 0;
    bool mSwap = false;

    explicit NekFile(const std::string& rPath)
        : mIn(detail::make_classic_ifstream(rPath, std::ios::binary)),
          mSize(detail::file_bytes(rPath)) {
        if (!mIn)
            nek_fail("cannot open '" + rPath + "'");
    }

    std::size_t Left() {
        const auto at = static_cast<std::size_t>(mIn.tellg());
        return at < mSize ? mSize - at : 0;
    }

    void Read(void* pDst, std::size_t N, const std::string& rWhat) {
        if (N == 0)
            return;
        mIn.read(static_cast<char*>(pDst), static_cast<std::streamsize>(N));
        if (static_cast<std::size_t>(mIn.gcount()) != N)
            nek_fail("unexpected EOF reading " + rWhat);
    }

    std::int32_t I32(const std::string& rWhat) {
        std::uint32_t raw = 0;
        Read(&raw, 4, rWhat);
        return static_cast<std::int32_t>(mSwap ? detail::bswap32(raw) : raw);
    }

    std::int64_t I64(const std::string& rWhat) {
        std::uint64_t raw = 0;
        Read(&raw, 8, rWhat);
        return static_cast<std::int64_t>(mSwap ? detail::bswap64(raw) : raw);
    }

    double F64(const std::string& rWhat) {
        const std::int64_t raw = I64(rWhat);
        double out = 0.0;
        std::memcpy(&out, &raw, 8);
        return out;
    }

    /** @brief @p Count reals of @p Word bytes, as doubles. */
    void Reals(double* pDst, std::size_t Count, int Word, const std::string& rWhat) {
        if (Word == 8) {
            Read(pDst, Count * 8, rWhat);
            if (mSwap)
                for (std::size_t i = 0; i < Count; ++i) {
                    std::uint64_t bits = 0;
                    std::memcpy(&bits, pDst + i, 8);
                    bits = detail::bswap64(bits);
                    std::memcpy(pDst + i, &bits, 8);
                }
            return;
        }
        std::vector<std::uint32_t> raw(Count);
        Read(raw.data(), Count * 4, rWhat);
        for (std::size_t i = 0; i < Count; ++i) {
            const std::uint32_t bits = mSwap ? detail::bswap32(raw[i]) : raw[i];
            float f = 0.0F;
            std::memcpy(&f, &bits, 4);
            pDst[i] = static_cast<double>(f);
        }
    }

    /** @brief Finds the byte order from the tag every file has after its header. */
    void Tag() {
        std::uint32_t raw = 0;
        Read(&raw, 4, "endianness tag");
        for (const bool swap : {false, true}) {
            const std::uint32_t bits = swap ? detail::bswap32(raw) : raw;
            float f = 0.0F;
            std::memcpy(&f, &bits, 4);
            if (std::fabs(static_cast<double>(f) - 6.54321) < 1e-3) {
                mSwap = swap;
                return;
            }
        }
        nek_fail("invalid endianness tag (expected 6.54321)");
    }
};

bool nek_is_space(char C) {
    return C == ' ' || C == '\0' || (C >= '\t' && C <= '\r');
}

std::vector<std::string> nek_split_ws(const std::string& rText) {
    std::vector<std::string> tokens;
    std::size_t i = 0;
    while (i < rText.size()) {
        while (i < rText.size() && nek_is_space(rText[i]))
            ++i;
        const std::size_t j = i;
        while (i < rText.size() && !nek_is_space(rText[i]))
            ++i;
        if (i > j)
            tokens.push_back(rText.substr(j, i - j));
    }
    return tokens;
}

std::int64_t nek_int(const std::string& rToken, const char* pWhat) {
    std::int64_t value = 0;
    const char* end = rToken.data() + rToken.size();
    const auto [last, error] = std::from_chars(rToken.data(), end, value);
    if (error != std::errc() || last != end)
        nek_fail("'" + rToken + "' is not a " + pWhat);
    return value;
}

bool nek_digits(const std::string& rText) {
    return !rText.empty() &&
           std::all_of(rText.begin(), rText.end(), [](char c) { return c >= '0' && c <= '9'; });
}

// --- .re2 meshes -----------------------------------------------------------------------

/** @brief A count of the curved-side or boundary-condition list; false at the end. */
bool nek_count(NekFile& rIn, bool IsV4, const char* pWhat, std::int64_t& rOut) {
    if (rIn.Left() == 0)
        return false;
    const double value = IsV4 ? static_cast<double>(rIn.I64(pWhat)) : rIn.F64(pWhat);
    if (!(value >= 0 && value < 9007199254740992.0))
        nek_fail(std::string("invalid ") + pWhat);
    rOut = static_cast<std::int64_t>(std::llround(value));
    return true;
}

std::string nek_tag(const char* pRaw, std::size_t Length) {
    std::string out;
    for (std::size_t i = 0; i < Length && pRaw[i] != '\0'; ++i)
        if (static_cast<unsigned char>(pRaw[i]) < 128)
            out.push_back(pRaw[i]);
    while (!out.empty() && nek_is_space(out.back()))
        out.pop_back();
    std::size_t first = 0;
    while (first < out.size() && nek_is_space(out[first]))
        ++first;
    return out.substr(first);
}

Mesh nek_read_re2(NekFile& rIn, const std::string& rHeader, bool IsV4) {
    const auto toks = nek_split_ws(rHeader);
    if (toks.size() < 3)
        nek_fail("malformed .re2 header");
    const std::int64_t nelgt = nek_int(toks[0], "number of elements");
    const std::int64_t ndim = nek_int(toks[1], "dimension");
    if (nelgt < 0 || (ndim != 2 && ndim != 3))
        nek_fail("invalid .re2 element count or dimension");
    rIn.Tag();

    const std::size_t nverts = (ndim == 2) ? 4U : 8U;
    const std::size_t dim = static_cast<std::size_t>(ndim);
    const std::size_t group = IsV4 ? 4U : 8U;
    if (static_cast<std::size_t>(nelgt) > rIn.Left() / (group + 8 * dim * nverts))
        nek_fail("unexpected EOF reading elements");
    const std::size_t ne = static_cast<std::size_t>(nelgt);

    // The points in the order the elements name them first.
    std::vector<double> coords;
    std::unordered_map<NekPointKey, std::int64_t, NekPointHash> ids;
    NDArray conn(DType::Int64, {ne, nverts});
    auto* cptr = conn.As<std::int64_t>();
    std::array<double, 24> xyz{};
    std::array<char, 8> skip{};
    for (std::size_t e = 0; e < ne; ++e) {
        rIn.Read(skip.data(), group, "element group");
        rIn.Reals(xyz.data(), dim * nverts, 8, "elements");
        for (std::size_t v = 0; v < nverts; ++v) {
            std::array<double, 3> p{};
            for (std::size_t c = 0; c < dim; ++c)
                p[c] = xyz[c * nverts + v] + 0.0;  // -0.0 is 0.0
            const NekPointKey key{nek_double_bits(p[0]), nek_double_bits(p[1]),
                                  nek_double_bits(p[2])};
            const auto [it, added] =
                ids.try_emplace(key, static_cast<std::int64_t>(coords.size() / 3));
            if (added)
                coords.insert(coords.end(), p.begin(), p.end());
            cptr[e * nverts + v] = it->second;
        }
    }

    const std::size_t record = (IsV4 ? 8U : 16U) + 48U;
    std::int64_t ncurve = 0;
    if (nek_count(rIn, IsV4, "curved-side count", ncurve) && ncurve > 0) {
        if (static_cast<std::size_t>(ncurve) > rIn.Left() / record)
            nek_fail("unexpected EOF reading curved side records");
        rIn.mIn.seekg(static_cast<std::streamoff>(static_cast<std::size_t>(ncurve) * record),
                      std::ios::cur);
        log::warn(
            "nek5000: {} curved side(s) are read as straight ones; the field files hold the curved "
            "geometry",
            ncurve);
    }

    // One list of conditions per solved field: velocity, temperature, scalars.
    const auto& sides = ndim == 3 ? kNekHexSides : kNekQuadSides;
    const double num_sides = ndim == 3 ? 6 : 4;
    std::map<std::string, std::vector<std::int64_t>> regions;
    std::vector<std::int64_t> periodic;
    std::set<std::string> valued;
    std::int64_t nbc = 0;
    for (int field = 1; nek_count(rIn, IsV4, "boundary condition count", nbc); ++field) {
        if (static_cast<std::size_t>(nbc) > rIn.Left() / record)
            nek_fail("unexpected EOF reading boundary conditions");
        const std::string prefix = field == 1 ? "" : "bc" + std::to_string(field) + ":";
        for (std::int64_t i = 0; i < nbc; ++i) {
            const char* what = "boundary conditions";
            const double cell = IsV4 ? rIn.I32(what) : rIn.F64(what);
            const double side = IsV4 ? rIn.I32(what) : rIn.F64(what);
            std::array<double, 5> p{};
            rIn.Reals(p.data(), 5, 8, what);
            std::array<char, 8> raw{};
            rIn.Read(raw.data(), 8, what);
            const std::string tag = nek_tag(raw.data(), raw.size());
            const auto on_mesh = [&](double Cell, double Side) {
                return Cell >= 1 && Cell <= static_cast<double>(ne) && Side >= 1 &&
                       Side <= num_sides;
            };
            const auto put = [&](std::vector<std::int64_t>& rOut, double Cell, double Side) {
                rOut.push_back(static_cast<std::int64_t>(std::llround(Cell)) - 1);
                rOut.push_back(sides[static_cast<std::size_t>(std::llround(Side)) - 1]);
            };
            // "E" is a side between two elements.
            if (!on_mesh(cell, side) || tag.empty() || tag == "E")
                continue;
            put(regions[prefix + tag], cell, side);
            if (tag == "P") {
                if (field == 1 && on_mesh(p[0], p[1])) {
                    put(periodic, cell, side);
                    put(periodic, p[0], p[1]);
                }
            } else if (std::any_of(p.begin(), p.end(), [](double v) { return v != 0; })) {
                valued.insert(prefix + tag);
            }
        }
    }
    if (!valued.empty()) {
        std::string names;
        for (const auto& name : valued)
            names += (names.empty() ? "" : ", ") + name;
        log::warn("nek5000: the values of the boundary conditions {} are not read", names);
    }

    Mesh mesh;
    NDArray pts(DType::Float64, {coords.size() / 3, 3});
    std::copy(coords.begin(), coords.end(), pts.As<double>());
    mesh.AssignPoints(std::move(pts));
    mesh.AddCellBlock(ndim == 2 ? "quad" : "hexahedron", std::move(conn));
    const auto table = [](const std::vector<std::int64_t>& rValues, std::size_t Width) {
        NDArray out(DType::Int64, {rValues.size() / Width, Width});
        std::copy(rValues.begin(), rValues.end(), out.As<std::int64_t>());
        return out;
    };
    if (ncurve > 0) {
        NDArray nc(DType::Int64, {1});
        nc.As<std::int64_t>()[0] = ncurve;
        mesh.AddFieldData("nek5000:num_curved", std::move(nc));
    }
    if (!periodic.empty())
        mesh.AddFieldData("nek5000:periodic", table(periodic, 4));
    for (const auto& [name, entries] : regions) {
        Region region;
        region.mName = name;
        region.mKind = RegionKind::Side;
        region.mEntries = table(entries, 2);
        mesh.AddRegion(std::move(region));
    }
    return mesh;
}

// --- #std field files ------------------------------------------------------------------

struct NekArray {
    std::string mName;
    std::size_t mWidth;
    std::size_t mOffset;
};

/** @brief The header of one field file, and where its arrays are. */
struct NekPart {
    std::string mPath;
    int mWord = 0;
    std::array<std::int64_t, 3> mN{};
    std::int64_t mTotal = 0;
    std::int64_t mFiles = 0;
    double mTime = 0.0;
    std::string mCode;
    int mDim = 0;
    std::size_t mPoints = 0;  // per element
    std::vector<std::int64_t> mIds;
    std::vector<NekArray> mArrays;

    explicit NekPart(const std::string& rPath) : mPath(rPath) {
        NekFile in(rPath);
        std::string head(132, ' ');
        in.Read(head.data(), head.size(), ".fld header");
        if (head.compare(0, 5, "#std ") != 0)
            nek_fail("'" + rPath + "' is not a #std field file");
        // wdsizo nx ny nz nel nelgt time istep fid nfileo rdcode
        const auto toks = nek_split_ws(head.substr(5));
        if (toks.size() < 11)
            nek_fail("malformed #std .fld header");
        const std::int64_t word = nek_int(toks[0], "word size");
        for (std::size_t c = 0; c < 3; ++c)
            mN[c] = nek_int(toks[1 + c], "number of points");
        const std::int64_t nel = nek_int(toks[4], "number of elements");
        mTotal = nek_int(toks[5], "number of elements");
        const char* first = toks[6].data();
        const char* last = first + toks[6].size();
        const char* end = first;
        mTime = detail::parse_double(first, end);
        if (end != last)
            nek_fail("'" + toks[6] + "' is not a time");
        mFiles = nek_int(toks[9], "number of files");
        mCode = toks[10];
        if (word != 4 && word != 8)
            nek_fail("unsupported float word size " + std::to_string(word));
        mWord = static_cast<int>(word);
        const std::int64_t n = mN[0];
        if (n < 2 || n > 1024 || mN[1] != n || (mN[2] != 1 && mN[2] != n))
            nek_fail("elements of " + std::to_string(mN[0]) + " x " + std::to_string(mN[1]) +
                     " x " + std::to_string(mN[2]) + " points are not read");
        if (nel < 0 || mTotal < 1)
            nek_fail("invalid element count");
        mDim = mN[2] == 1 ? 2 : 3;
        mPoints = static_cast<std::size_t>(n * n * mN[2]);
        in.Tag();
        if (static_cast<std::size_t>(nel) > in.Left() / 4)
            nek_fail("unexpected EOF reading element map");
        mIds.resize(static_cast<std::size_t>(nel));
        for (auto& id : mIds)
            id = in.I32("element map");

        // The arrays, in file order.
        const std::size_t dim = static_cast<std::size_t>(mDim);
        const auto has = [&](char C) { return mCode.find(C) != std::string::npos; };
        if (has('X'))
            mArrays.push_back({"coordinates", dim, 0});
        if (has('U'))
            mArrays.push_back({"velocity", dim, 0});
        if (has('P'))
            mArrays.push_back({"pressure", 1, 0});
        if (has('T'))
            mArrays.push_back({"temperature", 1, 0});
        for (std::size_t s = mCode.find('S'); s != std::string::npos; s = mCode.find('S', s + 1))
            if (const std::string count = mCode.substr(s + 1, 2);
                count.size() == 2 && nek_digits(count)) {
                for (int k = 0; k < (count[0] - '0') * 10 + (count[1] - '0'); ++k)
                    mArrays.push_back({"scalar_" + std::to_string(k), 1, 0});
                break;
            }
        std::size_t offset = 136 + 4 * mIds.size();
        for (auto& array : mArrays) {
            const std::size_t length =
                mIds.size() * mPoints * array.mWidth * static_cast<std::size_t>(mWord);
            if (length > in.mSize - offset)
                nek_fail("unexpected EOF reading fld " + array.mName);
            array.mOffset = offset;
            offset += length;
        }
        mSwap = in.mSwap;
    }

    const NekArray* Find(const std::string& rName) const {
        for (const auto& array : mArrays)
            if (array.mName == rName)
                return &array;
        return nullptr;
    }

    bool mSwap = false;
};

/** @brief The files of a run: one per step and writing rank. */
class NekSeries {
public:
    explicit NekSeries(const std::string& rPath) {
        std::string start(5, ' ');
        {
            auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
            if (!in)
                nek_fail("cannot open '" + rPath + "'");
            in.read(start.data(), 5);
        }
        if (start == "#std ")
            FromFieldFile(rPath);
        else
            FromMetafile(rPath);
    }

    std::size_t NumSteps() const { return mListed ? mCount : 1; }
    std::int64_t Step(std::size_t Index) const { return mFirst + static_cast<std::int64_t>(Index); }

    /** @brief The name's last number is the step; those before it are the rank. */
    std::string Path(std::int64_t Step, std::int64_t Rank = 0) const {
        if (mWidths.empty())
            return mOne;
        std::string name = mTexts[0];
        for (std::size_t k = 0; k < mWidths.size(); ++k) {
            const std::string value = std::to_string(k + 1 == mWidths.size() ? Step : Rank);
            if (value.size() < mWidths[k])
                name.append(mWidths[k] - value.size(), '0');
            name += value + mTexts[k + 1];
        }
        return (mFolder / name).string();
    }

    NekPart First(std::int64_t Step) const { return NekPart(mOne.empty() ? Path(Step) : mOne); }

    std::vector<NekPart> Parts(std::int64_t Step) const {
        std::vector<NekPart> out;
        out.push_back(First(Step));
        const std::int64_t files = out[0].mFiles;
        if (files <= 1)
            return out;
        if (mWidths.empty())
            nek_fail("'" + out[0].mPath + "' is one of " + std::to_string(files) +
                     " files, and its name does not tell the others'");
        const NekPart first = std::move(out[0]);
        out.clear();
        for (std::int64_t rank = 0; rank < files; ++rank) {
            const std::string path = Path(Step, rank);
            std::error_code ec;
            if (!fs::exists(path, ec))
                nek_fail("the step is in " + std::to_string(files) + " files, and '" + path +
                         "' is missing");
            out.emplace_back(path);
            const NekPart& part = out.back();
            if (part.mN != first.mN || part.mTotal != first.mTotal || part.mFiles != files ||
                part.mCode != first.mCode)
                nek_fail("'" + path + "' is of another step");
        }
        return out;
    }

    /**
     * @brief The parts of the nearest step that has the coordinates.
     *
     * Nek writes them in a run's first file, and again when the mesh moves.
     */
    std::vector<NekPart> WithGeometry(std::int64_t Step) const {
        if (!mWidths.empty()) {
            std::vector<std::int64_t> before, after;
            for (const std::int64_t n : Numbers(Step))
                if (n != Step)
                    (n < Step ? before : after).push_back(n);
            std::sort(before.rbegin(), before.rend());
            std::sort(after.begin(), after.end());
            // The step before, then the run's first, which has them unless they move.
            if (before.size() > 2)
                std::rotate(before.begin() + 1, before.end() - 1, before.end());
            before.insert(before.end(), after.begin(), after.end());
            for (const std::int64_t n : before) {
                bool found = false;
                try {
                    found = NekPart(Path(n)).Find("coordinates") != nullptr;
                } catch (const ReadError&) {
                    continue;
                }
                if (found)
                    return PartsOf(n);
            }
        }
        nek_fail(
            "the file has no coordinates ('X' absent from rdcode), and no other step of the run "
            "beside it has them");
    }

private:
    std::vector<NekPart> PartsOf(std::int64_t Step) const {
        NekSeries other(*this);
        other.mOne.clear();
        return other.Parts(Step);
    }

    std::vector<std::int64_t> Numbers(std::int64_t Step) const {
        std::vector<std::int64_t> out;
        if (mListed) {
            out.resize(mCount);
            std::iota(out.begin(), out.end(), mFirst);
            return out;
        }
        const fs::path path(Path(Step));
        const std::string name = path.filename().string();
        const std::string number = std::to_string(Step);
        const std::size_t tail = std::max(number.size(), mWidths.back()) + mTexts.back().size();
        const std::string stem = name.substr(0, name.size() - tail);
        std::error_code ec;
        const fs::path folder = path.parent_path();
        for (fs::directory_iterator it(folder.empty() ? fs::path(".") : folder, ec), end;
             !ec && it != end; it.increment(ec)) {
            const std::string other = it->path().filename().string();
            if (other.size() <= stem.size() || other.compare(0, stem.size(), stem) != 0)
                continue;
            const std::string digits = other.substr(stem.size());
            if (digits.size() < 10 && nek_digits(digits))
                out.push_back(nek_int(digits, "step"));
        }
        return out;
    }

    void FromFieldFile(const std::string& rPath) {
        const fs::path path(rPath);
        const std::string name = path.filename().string();
        mOne = rPath;
        mFolder = path.parent_path();
        const NekPart part(rPath);
        // <stem><rank>.f<step>
        const std::size_t dot = name.rfind(".f");
        if (dot == std::string::npos)
            return;
        const std::string step = name.substr(dot + 2);
        if (!nek_digits(step) || step.size() > 18)
            return;
        mFirst = nek_int(step, "step");
        const std::size_t digits = std::to_string(std::max<std::int64_t>(part.mFiles, 1)).size();
        const std::string stem = name.substr(0, dot);
        if (stem.size() < digits || !nek_digits(stem.substr(stem.size() - digits)))
            return;
        const std::string rank = stem.substr(stem.size() - digits);
        mTexts = {stem.substr(0, stem.size() - digits), ".f", ""};
        mWidths = {digits, step.size()};
        // Many writers: a folder each, `A0/run0.f00001`, unless they share one that
        // happens to end in the same digits.
        std::error_code ec;
        const bool beside = fs::exists(Path(mFirst, nek_int(rank, "rank") == 0 ? 1 : 0), ec);
        const std::string folder = mFolder.filename().string();
        if (part.mFiles > 1 && !beside && folder.size() > digits &&
            folder.compare(folder.size() - digits, digits, rank) == 0 &&
            !nek_digits(folder.substr(folder.size() - digits - 1, 1))) {
            mTexts[0] = "/" + mTexts[0];
            mTexts.insert(mTexts.begin(), folder.substr(0, folder.size() - digits));
            mWidths.insert(mWidths.begin(), digits);
            mFolder = mFolder.parent_path();
        }
    }

    void FromMetafile(const std::string& rPath) {
        std::string text(std::min<std::size_t>(detail::file_bytes(rPath), 1U << 16U), ' ');
        auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
        in.read(text.data(), static_cast<std::streamsize>(text.size()));
        const auto words = nek_split_ws(text);
        std::map<std::string, std::string> keys;
        for (std::size_t i = 0; i + 1 < words.size(); ++i)
            keys[words[i]] = words[i + 1];
        const auto found = keys.find("filetemplate:");
        if (found == keys.end())
            nek_fail(
                "neither a mesh (#v002, #v004), a field file (#std) nor a .nek5000 file with a "
                "filetemplate");
        const auto number = [&](const char* pKey, const char* pDefault, const char* pWhat) {
            const auto it = keys.find(pKey);
            return nek_int(it == keys.end() ? pDefault : it->second, pWhat);
        };
        mFirst = number("firsttimestep:", "0", "first time step");
        const std::int64_t count = number("numtimesteps:", "1", "number of time steps");
        if (mFirst < 0 || count < 1 || count > 10000000)
            nek_fail("invalid time steps");
        mCount = static_cast<std::size_t>(count);
        mListed = true;
        mFolder = fs::path(rPath).parent_path();
        // `%01d` is the rank, and the last one the step.
        const std::string& form = found->second;
        mTexts.emplace_back();
        for (std::size_t i = 0; i < form.size(); ++i) {
            if (form[i] != '%') {
                mTexts.back().push_back(form[i]);
                continue;
            }
            std::size_t end = i + 1;
            while (end < form.size() && form[end] >= '0' && form[end] <= '9')
                ++end;
            if (end == form.size() || form[end] != 'd' || end - i > 9)
                nek_fail("the filetemplate '" + form + "'");
            const std::string width = form.substr(i + 1, end - i - 1);
            mWidths.push_back(width.empty() ? 0
                                            : static_cast<std::size_t>(std::min<std::int64_t>(
                                                  nek_int(width, "width"), 32)));
            mTexts.emplace_back();
            i = end;
        }
        if (mWidths.empty())
            nek_fail("the filetemplate '" + form + "'");
    }

    fs::path mFolder;
    std::string mOne;  // the field file asked for
    std::vector<std::string> mTexts;
    std::vector<std::size_t> mWidths;
    bool mListed = false;  // by a .nek5000 file
    std::int64_t mFirst = 0;
    std::size_t mCount = 1;
};

/** @brief The elements by their number in the mesh, else in file order. */
struct NekOrder {
    std::vector<std::size_t> mRank;  // of each element, as the files list them
    std::vector<std::int64_t> mIds;  // sorted; empty in file order

    explicit NekOrder(const std::vector<NekPart>& rParts) {
        std::vector<std::int64_t> ids;
        for (const auto& part : rParts)
            ids.insert(ids.end(), part.mIds.begin(), part.mIds.end());
        std::vector<std::size_t> order(ids.size());
        std::iota(order.begin(), order.end(), std::size_t{0});
        mRank = order;
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t A, std::size_t B) { return ids[A] < ids[B]; });
        std::sort(ids.begin(), ids.end());
        if (ids.empty() || ids[0] <= 0 || std::adjacent_find(ids.begin(), ids.end()) != ids.end())
            return;
        for (std::size_t i = 0; i < order.size(); ++i)
            mRank[order[i]] = i;
        mIds = std::move(ids);
    }
};

/** @brief One array of a step, in VTK's Lagrange node order, @p Width values a point. */
NDArray nek_gather(const std::vector<NekPart>& rParts, const std::string& rName,
                   const NekOrder& rOrder, const std::vector<std::size_t>& rLexToVtk,
                   std::size_t Width) {
    const std::size_t npts = rLexToVtk.size();
    std::vector<std::size_t> shape = {rOrder.mRank.size() * npts};
    if (Width > 1)
        shape.push_back(Width);
    NDArray out(DType::Float64, shape);
    double* dst = out.As<double>();
    std::fill(dst, dst + shape[0] * Width, 0.0);
    std::size_t element = 0;
    for (const auto& part : rParts) {
        const NekArray& array = *part.Find(rName);
        NekFile in(part.mPath);
        in.mSwap = part.mSwap;
        in.mIn.seekg(static_cast<std::streamoff>(array.mOffset));
        std::vector<double> values(array.mWidth * npts);
        for (std::size_t e = 0; e < part.mIds.size(); ++e, ++element) {
            in.Reals(values.data(), values.size(), part.mWord, "fld " + rName);
            double* base = dst + rOrder.mRank[element] * npts * Width;
            for (std::size_t c = 0; c < array.mWidth; ++c)
                for (std::size_t k = 0; k < npts; ++k)
                    base[rLexToVtk[k] * Width + c] = values[c * npts + k];
        }
    }
    return out;
}

Mesh nek_read_fields(const NekSeries& rSeries, std::int64_t Step, const ReadOptions& rOptions) {
    const std::vector<NekPart> parts = rSeries.Parts(Step);
    const NekPart& first = parts[0];
    const NekOrder order(parts);
    const std::size_t nel = order.mRank.size();
    if (nel == 0)
        nek_fail("the file has no elements");
    if (first.mFiles > 1 && nel != static_cast<std::size_t>(first.mTotal))
        nek_fail("the step's files have " + std::to_string(nel) + " of the mesh's " +
                 std::to_string(first.mTotal) + " elements");
    const std::size_t npts = first.mPoints;
    std::vector<std::size_t> lex_to_vtk(npts);
    for (std::size_t k = 0; k < npts; ++k)
        lex_to_vtk[k] = static_cast<std::size_t>(lagrange::vtk_tensor_index(
            static_cast<int>(k), static_cast<int>(first.mN[0]) - 1, first.mDim));

    Mesh mesh;
    if (first.Find("coordinates")) {
        mesh.AssignPoints(nek_gather(parts, "coordinates", order, lex_to_vtk, 3));
    } else {
        const std::vector<NekPart> there = rSeries.WithGeometry(Step);
        const NekOrder theirs(there);
        const bool numbered = !order.mIds.empty() && !theirs.mIds.empty();
        if (there[0].mN != first.mN ||
            (numbered ? order.mIds != theirs.mIds : theirs.mRank.size() != nel))
            nek_fail("the coordinates in '" + there[0].mPath + "' are of another mesh");
        mesh.AssignPoints(nek_gather(there, "coordinates", theirs, lex_to_vtk, 3));
    }
    NDArray conn(DType::Int64, {nel, npts});
    std::iota(conn.As<std::int64_t>(), conn.As<std::int64_t>() + nel * npts, std::int64_t{0});
    // `quad16` and the like are in Gmsh's node order.
    const bool flat = first.mDim == 2;
    std::string type = flat ? "VTK_LAGRANGE_QUADRILATERAL" : "VTK_LAGRANGE_HEXAHEDRON";
    if (first.mN[0] == 2)
        type = flat ? "quad" : "hexahedron";
    else if (first.mN[0] == 3)
        type = flat ? "quad9" : "hexahedron27";
    mesh.AddCellBlock(type, std::move(conn));
    NDArray time(DType::Float64, {1});
    time.As<double>()[0] = first.mTime;
    mesh.AddFieldData("meshio:time", std::move(time));
    if (!rOptions.WantsAnyData())
        return mesh;
    for (const auto& array : first.mArrays)
        if (array.mName != "coordinates" && rOptions.WantsArray(array.mName))
            mesh.AddPointData(array.mName, nek_gather(parts, array.mName, order, lex_to_vtk,
                                                      array.mWidth > 1 ? 3 : 1));
    return mesh;
}

/** @brief `#v002` or `#v004` when the file is a mesh, else empty. */
std::string nek_mesh_magic(const std::string& rPath) {
    NekFile in(rPath);
    std::string magic(5, ' ');
    in.mIn.read(magic.data(), 5);
    return magic == "#v002" || magic == "#v004" ? magic : "";
}

// --- writing ---------------------------------------------------------------------------

struct NekCondition {
    std::array<double, 7> mNumbers{};
    std::array<char, 8> mTag{};
};

/** @brief The side regions as records, one list per solved field. */
std::vector<std::vector<NekCondition>> nek_conditions(const Mesh& rMesh, bool Hexahedra) {
    std::array<std::int64_t, 6> number{};
    for (std::size_t k = 0; k < 6; ++k)
        number[static_cast<std::size_t>(Hexahedra ? kNekHexSides[k] : kNekQuadSides[k])] =
            static_cast<std::int64_t>(k) + 1;
    using Side = std::pair<std::int64_t, std::int64_t>;
    std::map<Side, Side> links;
    if (rMesh.HasFieldData("nek5000:periodic")) {
        const NDArray& table = rMesh.FieldData("nek5000:periodic");
        if (table.Shape().size() == 2 && table.Shape()[1] == 4) {
            const detail::Int64View v(table);
            for (std::size_t i = 0; i < table.Shape()[0]; ++i)
                links[{v[4 * i], v[4 * i + 1]}] = {v[4 * i + 2], v[4 * i + 3]};
        }
    }
    std::vector<std::vector<NekCondition>> out(1);
    std::size_t alone = 0;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        if (region.mKind != RegionKind::Side || region.mEntries.Shape().size() != 2 ||
            region.mEntries.Shape()[1] != 2)
            continue;
        // `bc2:t` is a condition of the second field.
        std::size_t field = 1;
        std::string tag = region.mName;
        const std::size_t colon = tag.find(':');
        if (tag.compare(0, 2, "bc") == 0 && (colon == 3 || colon == 4) && tag[2] != '0' &&
            nek_digits(tag.substr(2, colon - 2)) && tag.substr(2, colon - 2) != "1") {
            field = static_cast<std::size_t>(nek_int(tag.substr(2, colon - 2), "field"));
            tag = tag.substr(colon + 1);
        }
        if (field > out.size())
            out.resize(field);
        NekCondition record;
        std::string raw;
        for (const char c : tag)
            if (static_cast<unsigned char>(c) < 128)
                raw.push_back(c);
        raw.resize(8, ' ');
        std::copy(raw.begin(), raw.end(), record.mTag.begin());
        const detail::Int64View v(region.mEntries);
        for (std::size_t i = 0; i < region.mEntries.Shape()[0]; ++i) {
            const Side here{v[2 * i], v[2 * i + 1]};
            const auto side_number = [&](std::int64_t S) {
                if (S < 0 || S > 5)
                    throw WriteError("meshio++: nek5000: the region '" + region.mName +
                                     "' names side " + std::to_string(S));
                return static_cast<double>(number[static_cast<std::size_t>(S)]);
            };
            record.mNumbers = {static_cast<double>(here.first + 1), side_number(here.second)};
            if (tag == "P") {
                // A table the mesh's cells no longer fit does not name sides both ways.
                const auto other = links.find(here);
                const auto back = other == links.end() ? links.end() : links.find(other->second);
                if (back != links.end() && back->second == here) {
                    record.mNumbers[2] = static_cast<double>(other->second.first + 1);
                    record.mNumbers[3] = side_number(other->second.second);
                } else {
                    ++alone;
                }
            }
            out[field - 1].push_back(record);
        }
    }
    if (alone > 0)
        log::warn(
            "nek5000: {} periodic side(s) are written without the side they meet: "
            "field_data[\"nek5000:periodic\"] does not say it",
            alone);
    return out;
}

void nek_put(std::ofstream& rOut, const void* pData, std::size_t N) {
    rOut.write(static_cast<const char*>(pData), static_cast<std::streamsize>(N));
}

}  // namespace

Mesh read_nek5000(const std::string& rPath, const ReadOptions& rOptions) {
    const std::string magic = nek_mesh_magic(rPath);
    if (magic.empty()) {
        const NekSeries series(rPath);
        return nek_read_fields(series, series.Step(rOptions.ResolveTimeStep(series.NumSteps())),
                               rOptions);
    }
    (void)rOptions.ResolveTimeStep(0);
    NekFile in(rPath);
    std::string header(80, ' ');
    in.Read(header.data(), header.size(), ".re2 header");
    return nek_read_re2(in, header.substr(5), magic == "#v004");
}

MeshMetadata read_nek5000_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    MeshMetadata meta = metadata_from_mesh(read_nek5000(rPath, rOptions));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "nek5000";
    meta.mTimeValues = read_nek5000_time_values(rPath);
    return meta;
}

std::vector<double> read_nek5000_time_values(const std::string& rPath) {
    std::vector<double> out;
    if (!nek_mesh_magic(rPath).empty())
        return out;
    const NekSeries series(rPath);
    for (std::size_t k = 0; k < series.NumSteps(); ++k)
        out.push_back(series.First(series.Step(k)).mTime);
    return out;
}

void write_nek5000(const std::string& rPath, const Mesh& rMesh) {
    int ndim = 0;
    std::size_t nel = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string& type(cb.Type());
        if (type != "quad" && type != "hexahedron")
            throw WriteError("meshio++: nek5000: unsupported cell type '" + type +
                             "' (write quad or hexahedron)");
        const int dim = type == "quad" ? 2 : 3;
        if (ndim != 0 && ndim != dim)
            throw WriteError("meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks");
        ndim = dim;
        nel += cb.NumCells();
    }
    if (ndim == 0)
        throw WriteError("meshio++: nek5000: mesh has no quad or hexahedron cells");
    const auto conditions = nek_conditions(rMesh, ndim == 3);

    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!out)
        throw WriteError("meshio++: nek5000: cannot open '" + rPath + "' for writing");

    // Fortran's (a5,i9,i3,i9).
    const auto right = [](std::size_t Value, std::size_t Width) {
        const std::string text = std::to_string(Value);
        return std::string(text.size() < Width ? Width - text.size() : 0, ' ') + text;
    };
    std::string header =
        "#v002" + right(nel, 9) + right(static_cast<std::size_t>(ndim), 3) + right(nel, 9);
    header.resize(80, ' ');
    nek_put(out, header.data(), header.size());
    const float tag = 6.54321F;
    nek_put(out, &tag, 4);

    const detail::DoubleView points(rMesh.Points());
    const std::size_t width = rMesh.PointDim();
    const std::size_t dim = static_cast<std::size_t>(ndim);
    const std::size_t nverts = ndim == 2 ? 4U : 8U;
    std::vector<double> element(1 + dim * nverts, 0.0);  // the group, then x, y, z
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const detail::Int64View conn(cb.Conn());
        for (std::size_t e = 0; e < cb.NumCells(); ++e) {
            for (std::size_t v = 0; v < nverts; ++v)
                for (std::size_t c = 0; c < std::min(dim, width); ++c)
                    element[1 + c * nverts + v] =
                        points[static_cast<std::size_t>(conn[e * nverts + v]) * width + c];
            nek_put(out, element.data(), element.size() * 8);
        }
    }
    const double no_curves = 0.0;
    nek_put(out, &no_curves, 8);
    for (const auto& records : conditions) {
        const double count = static_cast<double>(records.size());
        nek_put(out, &count, 8);
        for (const auto& record : records) {
            nek_put(out, record.mNumbers.data(), sizeof(record.mNumbers));
            nek_put(out, record.mTag.data(), record.mTag.size());
        }
    }
}

}  // namespace meshioplusplus
