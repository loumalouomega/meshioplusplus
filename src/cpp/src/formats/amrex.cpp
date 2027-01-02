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
// AMReX plotfile reader and writer. The layouts follow AMReX's own
// WriteMultiLevelPlotfile and VisMF; see doc/formats/amrex.md.
// Python twin: src/python/meshioplusplus/amrex/_amrex.py.

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <deque>
#include <filesystem>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/amrex.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/parallel.hpp"
#include "../detail/amr_boxes.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/utf8.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

/// What the names of a vector's components begin with (AMR-Wind, and VTK's reader).
constexpr std::string_view kAmrexVector = "amrexvec_";
constexpr const char* kAmrexTime = "meshio:time";

[[noreturn]] void amrex_fail(const std::string& rWhat) {
    throw ReadError("meshio++: amrex: " + detail::utf8_or_latin1(rWhat));
}

detail::FileSource amrex_open(const std::string& rPath) {
    return detail::open_source(
        rPath, "meshio++: amrex: cannot open '" + detail::utf8_or_latin1(rPath) + "'");
}

/// A text file by lines, none past its end.
struct AmrexLines {
    std::string mName;
    std::vector<std::string_view> mLines;
    std::size_t mAt = 0;

    AmrexLines(std::string Name, std::string_view Text)
        : mName(std::move(Name)), mLines(detail::split_lines(Text)) {}

    bool Done() const { return mAt >= mLines.size(); }
    std::size_t Left() const { return Done() ? 0 : mLines.size() - mAt; }

    [[noreturn]] void Fail(const std::string& rWhat) const {
        amrex_fail("'" + mName + "' line " + std::to_string(mAt) + ": " + rWhat);
    }

    std::string_view Next(const char* pWhat) {
        if (Done())
            amrex_fail("'" + mName + "' ends before " + pWhat);
        std::string_view line = mLines[mAt++];
        if (!line.empty() && line.back() == '\r')
            line.remove_suffix(1);
        return line;
    }

    /// The integers of the next line, whatever brackets and commas are between them.
    std::vector<std::int64_t> Ints(const char* pWhat, std::size_t Count) {
        std::vector<std::int64_t> out = AllInts(Next(pWhat));
        if (out.size() < Count)
            Fail(std::string("expected ") + pWhat);
        return out;
    }

    std::vector<double> Doubles(const char* pWhat, std::size_t Count) {
        std::vector<double> out;
        for (const std::string_view token : detail::split_blanks(Next(pWhat))) {
            double value = 0.0;
            if (!detail::parse_double_token(token, value) || !std::isfinite(value))
                Fail(std::string("expected ") + pWhat);
            out.push_back(value);
        }
        if (out.size() < Count)
            Fail(std::string("expected ") + pWhat);
        return out;
    }

    /// A count no larger than @p Max.
    std::size_t Count(const char* pWhat, std::size_t Max) {
        const std::int64_t n = Ints(pWhat, 1)[0];
        if (n < 0 || static_cast<std::uint64_t>(n) > Max)
            Fail(std::to_string(n) + " is no " + pWhat);
        return static_cast<std::size_t>(n);
    }

    std::vector<std::int64_t> AllInts(std::string_view Line) const {
        std::vector<std::int64_t> out;
        std::size_t i = 0;
        while (i < Line.size()) {
            const char c = Line[i];
            if (c == '(' || c == ')' || c == ',' || detail::text_is_blank(c)) {
                ++i;
                continue;
            }
            std::size_t e = i;
            while (e < Line.size() && Line[e] != '(' && Line[e] != ')' && Line[e] != ',' &&
                   !detail::text_is_blank(Line[e]))
                ++e;
            std::int64_t value = 0;
            if (!detail::parse_int_token(Line.substr(i, e - i), value))
                Fail("'" + std::string(Line.substr(i, e - i)) + "' is no whole number");
            out.push_back(value);
            i = e;
        }
        return out;
    }
};

/// A box as `((lo) (hi) (type))` gives it: @p pInts are `3 * Dim` integers. @p rNodal
/// receives whether it is one of nodes; the box is then that of its cells.
detail::AmrBox amrex_box(const AmrexLines& rText, const std::int64_t* pInts, std::size_t Dim,
                         bool& rNodal) {
    detail::AmrBox box;
    box.mHi = {-1, -1, -1};
    std::size_t nodal = 0;
    for (std::size_t a = 0; a < Dim; ++a) {
        const std::int64_t lo = pInts[a], hi = pInts[Dim + a], type = pInts[(2 * Dim) + a];
        constexpr std::int64_t kMax = std::numeric_limits<std::int32_t>::max();
        if (lo < -kMax || hi > kMax || hi - type < lo || (type != 0 && type != 1))
            rText.Fail("a box is empty or damaged");
        nodal += static_cast<std::size_t>(type);
        box.mLo[a] = lo;
        box.mHi[a] = hi - type;
    }
    if (nodal != 0 && nodal != Dim)
        rText.Fail("data on faces or edges are not supported");
    rNodal = nodal != 0;
    return box;
}

/// How a file stores a real.
struct AmrexReal {
    std::size_t mBytes = 8;
    bool mSwap = false;

    /// From `(8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1))`; the integers it takes.
    std::size_t Parse(const AmrexLines& rText, const std::vector<std::int64_t>& rInts) {
        constexpr std::array<std::int64_t, 8> kDouble{64, 11, 52, 0, 1, 12, 0, 1023};
        constexpr std::array<std::int64_t, 8> kFloat{32, 8, 23, 0, 1, 9, 0, 127};
        const auto is = [&](const std::array<std::int64_t, 8>& rFormat) {
            return rInts.size() > 9 && rInts[0] == 8 &&
                   std::equal(rFormat.begin(), rFormat.end(), rInts.begin() + 1);
        };
        const bool wide = is(kDouble);
        mBytes = wide ? 8 : 4;
        bool up = true, down = true;
        const bool sized = (wide || is(kFloat)) && rInts[9] == static_cast<std::int64_t>(mBytes) &&
                           rInts.size() >= 10 + mBytes;
        for (std::size_t b = 0; sized && b < mBytes; ++b) {
            up &= rInts[10 + b] == static_cast<std::int64_t>(b + 1);
            down &= rInts[10 + b] == static_cast<std::int64_t>(mBytes - b);
        }
        if (!sized || (!up && !down))
            rText.Fail("reals that are neither 32- nor 64-bit IEEE ones are not supported");
        mSwap = down != (std::endian::native == std::endian::little);
        return 10 + mBytes;
    }
};

/// The header of a multifab: its boxes and where their values are.
struct AmrexMultiFab {
    fs::path mDir;
    std::string mName;
    int mVersion = 1;
    std::size_t mNumComp = 0;
    std::array<std::int64_t, 3> mGrow{};
    bool mNodal = false;
    std::vector<detail::AmrBox> mBoxes;
    std::vector<std::pair<std::string, std::uint64_t>> mFabs;  ///< File and offset.
    AmrexReal mReal;  ///< Of every FAB, when they have no headers (versions 2 to 4).

    AmrexMultiFab(const fs::path& rPrefix, std::size_t Dim)
        : mDir(rPrefix.parent_path()), mName(rPrefix.string() + "_H") {
        const detail::FileSource source = amrex_open(mName);
        AmrexLines text(mName, source.View());
        const std::size_t version = text.Count("multifab version", 1000);
        if (version < 1 || version > 4)
            text.Fail("multifab version " + std::to_string(version) + " is not supported");
        mVersion = static_cast<int>(version);
        text.Next("how it was written");
        mNumComp = text.Count("number of components", 1U << 20U);
        const std::vector<std::int64_t> grow = text.Ints("number of ghost cells", 1);
        for (std::size_t a = 0; a < Dim; ++a) {
            mGrow[a] = grow.size() >= Dim ? grow[a] : grow[0];
            if (mGrow[a] < 0 || mGrow[a] > 1000)
                text.Fail("damaged number of ghost cells");
        }
        const std::size_t n = text.Count("number of boxes", text.Left());
        for (std::size_t b = 0; b < n; ++b) {
            const std::vector<std::int64_t> ints = text.Ints("box", 3 * Dim);
            bool nodal = false;
            mBoxes.push_back(amrex_box(text, ints.data(), Dim, nodal));
            if (b != 0 && nodal != mNodal)
                text.Fail("mixes cell and node data");
            mNodal = nodal;
        }
        text.Next("end of the boxes");
        if (text.Count("number of FABs", text.Left()) != n)
            text.Fail("there is not one FAB per box");
        for (std::size_t b = 0; b < n; ++b) {
            const auto parts = detail::split_blanks(text.Next("FAB"));
            std::int64_t offset = 0;
            if (parts.size() != 3 || parts[0] != "FabOnDisk:" ||
                !detail::parse_int_token(parts[2], offset) || offset < 0)
                text.Fail("expected 'FabOnDisk: file offset'");
            mFabs.emplace_back(std::string(parts[1]), static_cast<std::uint64_t>(offset));
        }
        if (mVersion == 1)
            return;
        // The least and greatest values, when there, come before the kind of real.
        std::string_view line;
        while (!line.starts_with("(("))
            line = text.Next("the kind of its reals");
        mReal.Parse(text, text.AllInts(line));
    }
};

/// Where the values of one box are.
struct AmrexFab {
    const char* mpData = nullptr;
    AmrexReal mReal;
    detail::AmrBox mBox;  ///< The cells (or nodes) stored.

    std::size_t Extent(std::size_t Axis) const {
        return static_cast<std::size_t>(mBox.mHi[Axis] - mBox.mLo[Axis] + 1);
    }
    std::size_t Values() const { return Extent(0) * Extent(1) * Extent(2); }
};

/// The box of the values wanted of cell box @p rBox: of its cells or its nodes, one
/// along an axis the plotfile does not have.
detail::AmrBox amrex_values(const detail::AmrBox& rBox, bool Nodal) {
    detail::AmrBox out = rBox;
    for (std::size_t a = 0; a < 3; ++a)
        out.mHi[a] = rBox.mHi[a] < rBox.mLo[a] ? rBox.mLo[a] : rBox.mHi[a] + (Nodal ? 1 : 0);
    return out;
}

/// The FABs of @p rMulti, checked against the files, which @p rFiles keeps open.
std::vector<AmrexFab> amrex_fabs(const AmrexMultiFab& rMulti, std::size_t Dim,
                                 std::map<std::string, detail::FileSource>& rFiles) {
    std::vector<AmrexFab> out(rMulti.mBoxes.size());
    for (std::size_t b = 0; b < out.size(); ++b) {
        const auto& [name, offset] = rMulti.mFabs[b];
        const std::string path = (rMulti.mDir / name).string();
        auto it = rFiles.find(path);
        if (it == rFiles.end())
            it = rFiles.emplace(path, amrex_open(path)).first;
        const std::string_view file = it->second.View();
        const std::string where = "box " + std::to_string(b) + " of '" + rMulti.mName + "' ";
        if (offset > file.size())
            amrex_fail(where + "is past the end of '" + path + "'");
        std::string_view rest = file.substr(offset);
        AmrexFab& r_fab = out[b];
        const detail::AmrBox want = amrex_values(rMulti.mBoxes[b], rMulti.mNodal);
        std::size_t num_comp = rMulti.mNumComp;
        if (rMulti.mVersion == 1) {
            const std::size_t eol = rest.substr(0, 4096).find('\n');
            if (!rest.starts_with("FAB ((") || eol == std::string_view::npos)
                amrex_fail(where + "has no FAB header AMReX still writes");
            const AmrexLines line(path, {});
            const std::vector<std::int64_t> ints = line.AllInts(rest.substr(4, eol - 4));
            const std::size_t at = r_fab.mReal.Parse(line, ints);
            if (ints.size() != at + (3 * Dim) + 1)
                amrex_fail(where + "has a damaged FAB header");
            bool nodal = false;
            const detail::AmrBox box = amrex_box(line, ints.data() + at, Dim, nodal);
            if (nodal != rMulti.mNodal || ints.back() < 0 ||
                static_cast<std::uint64_t>(ints.back()) != num_comp)
                amrex_fail(where + "does not agree with its FAB header");
            r_fab.mBox = amrex_values(box, nodal);
            rest.remove_prefix(eol + 1);
        } else {
            r_fab.mReal = rMulti.mReal;
            r_fab.mBox = want;
            for (std::size_t a = 0; a < Dim; ++a) {
                r_fab.mBox.mLo[a] -= rMulti.mGrow[a];
                r_fab.mBox.mHi[a] += rMulti.mGrow[a];
            }
        }
        for (std::size_t a = 0; a < 3; ++a)
            if (r_fab.mBox.mLo[a] > want.mLo[a] || r_fab.mBox.mHi[a] < want.mHi[a])
                amrex_fail(where + "is not covered by its FAB");
        // In doubles first: the product can pass 64 bits in a damaged file.
        const double bytes = static_cast<double>(r_fab.Extent(0)) *
                             static_cast<double>(r_fab.Extent(1)) *
                             static_cast<double>(r_fab.Extent(2)) * static_cast<double>(num_comp) *
                             static_cast<double>(r_fab.mReal.mBytes);
        if (bytes > static_cast<double>(rest.size()))
            amrex_fail("'" + path + "' ends before the values of " + where);
        r_fab.mpData = rest.data();
    }
    return out;
}

/// Copy component @p Comp of the values @p rWant from @p rFab to every @p Stride-th place
/// from @p pOut on.
template <class TFile, class TOut>
void amrex_copy(const AmrexFab& rFab, const detail::AmrBox& rWant, std::size_t Comp, TOut* pOut,
                std::size_t Stride) {
    const std::size_t nx = rFab.Extent(0), nxy = nx * rFab.Extent(1);
    const std::size_t count = static_cast<std::size_t>(rWant.mHi[0] - rWant.mLo[0] + 1);
    const char* p_comp = rFab.mpData + (Comp * rFab.Values() * sizeof(TFile));
    for (std::int64_t k = rWant.mLo[2]; k <= rWant.mHi[2]; ++k)
        for (std::int64_t j = rWant.mLo[1]; j <= rWant.mHi[1]; ++j) {
            const std::size_t at = (static_cast<std::size_t>(k - rFab.mBox.mLo[2]) * nxy) +
                                   (static_cast<std::size_t>(j - rFab.mBox.mLo[1]) * nx) +
                                   static_cast<std::size_t>(rWant.mLo[0] - rFab.mBox.mLo[0]);
            const char* p_row = p_comp + (at * sizeof(TFile));
            for (std::size_t i = 0; i < count; ++i, pOut += Stride) {
                TFile value;
                char raw[sizeof(TFile)];
                std::memcpy(raw, p_row + (i * sizeof(TFile)), sizeof(TFile));
                if (rFab.mReal.mSwap)
                    detail::bswap_inplace(raw, static_cast<int>(sizeof(TFile)));
                std::memcpy(&value, raw, sizeof(TFile));
                *pOut = static_cast<TOut>(value);
            }
        }
}

/// An array of the mesh and the components of a multifab it is made of.
struct AmrexArray {
    std::string mName;
    std::vector<std::size_t> mComps;
};

/// The arrays of the variables @p rNames: vectors where the names say so.
std::vector<AmrexArray> amrex_arrays(const std::vector<std::string>& rNames, std::size_t Dim) {
    std::vector<AmrexArray> out;
    std::set<std::string> seen;
    for (std::size_t c = 0; c < rNames.size();) {
        const std::string& r_first = rNames[c];
        AmrexArray array{r_first, {c}};
        if (r_first.starts_with(kAmrexVector) && r_first.ends_with("_x")) {
            const std::string stem = r_first.substr(0, r_first.size() - 1);
            std::size_t n = 1;
            while (n < 3 && c + n < rNames.size() && rNames[c + n] == stem + "xyz"[n])
                array.mComps.push_back(c + n++);
            if (n >= std::max<std::size_t>(Dim, 2) && stem.size() > kAmrexVector.size() + 1)
                array.mName =
                    stem.substr(kAmrexVector.size(), stem.size() - kAmrexVector.size() - 1);
            else
                array.mComps = {c};
        }
        c += array.mComps.size();
        if (seen.insert(array.mName).second)
            out.push_back(std::move(array));
        else
            log::warn("amrex: the variable '{}' is there twice; the first is read", array.mName);
    }
    return out;
}

/// A set of variables in one multifab per level.
struct AmrexVariables {
    std::vector<std::string> mNames;
    std::vector<fs::path> mPaths;  ///< Per level, without the `_H`.
};

/// A plotfile's `Header`.
struct AmrexHeader {
    fs::path mDir;
    std::size_t mDim = 0;
    double mTime = 0.0;
    std::array<double, 3> mOrigin{};  ///< Where index 0 is.
    std::vector<std::array<double, 3>> mSpacing;
    std::vector<std::size_t> mNumGrids;
    AmrexVariables mCells;
    std::vector<AmrexVariables> mNodes;

    explicit AmrexHeader(const std::string& rPath) {
        std::error_code ec;
        const fs::path path(rPath);
        mDir = fs::is_directory(path, ec) ? path : path.parent_path();
        const std::string name = (fs::is_directory(path, ec) ? path / "Header" : path).string();
        const detail::FileSource source = amrex_open(name);
        AmrexLines text(name, source.View());
        if (text.Next("its version").find("-V1.1") == std::string_view::npos)
            amrex_fail("'" + name + "' is not the header of a plotfile");
        ReadNames(text, mCells);
        mDim = text.Count("dimension", 3);
        if (mDim == 0)
            text.Fail("0 is no dimension");
        mTime = text.Doubles("time", 1)[0];
        const std::size_t levels = text.Count("finest level", 1000) + 1;
        const std::vector<double> prob_lo = text.Doubles("least corner", mDim);
        text.Doubles("greatest corner", mDim);
        text.Next("refinement ratios");
        const std::vector<std::int64_t> domains = text.Ints("domains", 3 * mDim * levels);
        text.Next("steps");
        for (std::size_t lv = 0; lv < levels; ++lv) {
            const std::vector<double> row = text.Doubles("cell sizes", mDim);
            std::array<double, 3> spacing{1.0, 1.0, 1.0};
            for (std::size_t a = 0; a < mDim; ++a) {
                spacing[a] = row[a];
                if (!(row[a] > 0.0))
                    text.Fail("a cell size is not positive");
            }
            mSpacing.push_back(spacing);
        }
        if (text.Count("coordinate system", 2) != 0)
            log::warn(
                "amrex: '{}' is in curvilinear coordinates; they are read as they are, "
                "(r, z) or (r, theta) as x and y",
                name);
        text.Next("boundary width");
        for (std::size_t a = 0; a < mDim; ++a)
            mOrigin[a] = prob_lo[a] - (static_cast<double>(domains[a]) * mSpacing[0][a]);
        for (std::size_t lv = 0; lv < levels; ++lv) {
            const std::vector<std::string_view> line = detail::split_blanks(text.Next("level"));
            std::int64_t number = -1, grids = -1;
            if (line.size() < 2 || !detail::parse_int_token(line[0], number) ||
                !detail::parse_int_token(line[1], grids) ||
                number != static_cast<std::int64_t>(lv) || grids < 0 ||
                static_cast<std::uint64_t>(grids) > text.Left() / mDim)
                text.Fail("expected level " + std::to_string(lv) + " and its number of boxes");
            text.Next("step");
            mNumGrids.push_back(static_cast<std::size_t>(grids));
            for (std::size_t g = 0; g < mNumGrids[lv]; ++g)
                for (std::size_t a = 0; a < mDim; ++a) {
                    const double lo = text.Doubles("extent of a box", 2)[0];
                    if (lv == 0 && g == 0)
                        mFirstLow[a] = lo;
                }
            mCells.mPaths.push_back(mDir / std::string(text.Next("path of a multifab")));
        }
        mProbLow = prob_lo;
        ReadNodal(text, levels);
    }

    /// Codes that do not start at index 0 count from `prob_lo` or from the domain's first
    /// index: the extent the header gives of the first box tells which.
    void Place(const detail::AmrBox& rFirst) {
        for (std::size_t a = 0; a < mDim; ++a) {
            const double dx = mSpacing[0][a];
            const double from_zero = mProbLow[a] + (static_cast<double>(rFirst.mLo[a]) * dx);
            const double from_domain = mOrigin[a] + (static_cast<double>(rFirst.mLo[a]) * dx);
            if (std::abs(mFirstLow[a] - from_zero) < std::abs(mFirstLow[a] - from_domain))
                mOrigin[a] = mProbLow[a];
        }
    }

private:
    std::vector<double> mProbLow;
    std::array<double, 3> mFirstLow{};

    static void ReadNames(AmrexLines& rText, AmrexVariables& rOut) {
        const std::size_t n = rText.Count("number of variables", rText.Left());
        for (std::size_t c = 0; c < n; ++c)
            rOut.mNames.push_back(detail::utf8_or_latin1(rText.Next("name of a variable")));
    }

    /// The nodal multifabs AMR-Wind adds: sets of names, and a path per level.
    void ReadNodal(AmrexLines& rText, std::size_t Levels) {
        while (!rText.Done() && detail::split_blanks(rText.mLines[rText.mAt]).empty())
            ++rText.mAt;
        if (rText.Done())
            return;
        const std::size_t sets = rText.Count("number of nodal multifabs", rText.Left());
        for (std::size_t s = 0; s < sets; ++s) {
            AmrexVariables nodes;
            ReadNames(rText, nodes);
            for (std::size_t lv = 0; lv < Levels; ++lv)
                nodes.mPaths.push_back(mDir / std::string(rText.Next("path of a multifab")));
            mNodes.push_back(std::move(nodes));
        }
    }
};

/// The multifabs of @p rVariables, one per level.
std::vector<AmrexMultiFab> amrex_multifabs(const AmrexHeader& rHeader,
                                           const AmrexVariables& rVariables, bool Nodal) {
    std::vector<AmrexMultiFab> out;
    for (std::size_t lv = 0; lv < rVariables.mPaths.size(); ++lv) {
        out.emplace_back(rVariables.mPaths[lv], rHeader.mDim);
        const AmrexMultiFab& r_fab = out.back();
        if (r_fab.mBoxes.size() != rHeader.mNumGrids[lv] ||
            r_fab.mNumComp != rVariables.mNames.size())
            amrex_fail("'" + r_fab.mName +
                       "' does not have the boxes and variables the Header says");
        if (!r_fab.mBoxes.empty() && r_fab.mNodal != Nodal)
            amrex_fail("'" + r_fab.mName + "' has values of " +
                       (Nodal ? "cells, not nodes" : "nodes, not cells"));
    }
    return out;
}

/// The arrays asked for of a set of variables, as `add(name, per-level arrays)`.
template <class TAdd>
void amrex_read_arrays(const AmrexHeader& rHeader, const std::vector<AmrexMultiFab>& rMulti,
                       const std::vector<std::string>& rNames, const ReadOptions& rOptions,
                       const TAdd& rAdd) {
    std::vector<AmrexArray> arrays = amrex_arrays(rNames, rHeader.mDim);
    std::erase_if(arrays,
                  [&](const AmrexArray& rArray) { return !rOptions.WantsArray(rArray.mName); });
    if (arrays.empty())
        return;
    std::vector<std::vector<NDArray>> values(arrays.size());
    for (const AmrexMultiFab& r_multi : rMulti) {
        std::map<std::string, detail::FileSource> files;
        const std::vector<AmrexFab> fabs = amrex_fabs(r_multi, rHeader.mDim, files);
        std::vector<detail::AmrBox> want;
        std::vector<std::size_t> first{0};
        bool wide = fabs.empty();
        for (std::size_t b = 0; b < fabs.size(); ++b) {
            want.push_back(amrex_values(r_multi.mBoxes[b], r_multi.mNodal));
            first.push_back(first.back() + (r_multi.mNodal ? r_multi.mBoxes[b].NumNodes()
                                                           : r_multi.mBoxes[b].NumCells()));
            wide = wide || fabs[b].mReal.mBytes == 8;
        }
        for (std::size_t v = 0; v < arrays.size(); ++v) {
            const std::vector<std::size_t>& r_comps = arrays[v].mComps;
            std::vector<std::size_t> shape{first.back()};
            if (r_comps.size() > 1)
                shape.push_back(r_comps.size());
            NDArray out(wide ? DType::Float64 : DType::Float32, shape);
            const auto fill = [&]<class TOut>(TOut* pOut) {
                parallel_for_bw(fabs.size(), [&](std::size_t b) {
                    for (std::size_t c = 0; c < r_comps.size(); ++c) {
                        TOut* p = pOut + (first[b] * r_comps.size()) + c;
                        if (fabs[b].mReal.mBytes == 8)
                            amrex_copy<double>(fabs[b], want[b], r_comps[c], p, r_comps.size());
                        else
                            amrex_copy<float>(fabs[b], want[b], r_comps[c], p, r_comps.size());
                    }
                });
            };
            if (wide)
                fill(out.As<double>());
            else
                fill(out.As<float>());
            values[v].push_back(std::move(out));
        }
    }
    for (std::size_t v = 0; v < arrays.size(); ++v)
        rAdd(arrays[v].mName, std::move(values[v]));
}

/// The levels as `amr_build` takes them.
std::vector<detail::AmrLevel> amrex_levels(const AmrexHeader& rHeader,
                                           const std::vector<AmrexMultiFab>& rCells) {
    std::vector<detail::AmrLevel> out(rCells.size());
    for (std::size_t lv = 0; lv < out.size(); ++lv) {
        out[lv].mBoxes = rCells[lv].mBoxes;
        out[lv].mSpacing = rHeader.mSpacing[lv];
        // The files must be as long as the boxes say, whatever is read of them.
        double values = 0.0, bytes = 0.0;
        std::set<std::string> files;
        for (std::size_t b = 0; b < rCells[lv].mBoxes.size(); ++b) {
            values += static_cast<double>(rCells[lv].mBoxes[b].NumCells());
            if (files.insert(rCells[lv].mFabs[b].first).second)
                bytes += static_cast<double>(
                    detail::file_bytes((rCells[lv].mDir / rCells[lv].mFabs[b].first).string()));
        }
        const double most = rCells[lv].mNumComp == 0
                                ? 2147483647.0
                                : bytes / (4.0 * static_cast<double>(rCells[lv].mNumComp));
        if (values > most)
            amrex_fail("the files of '" + rCells[lv].mName + "' are missing or too short");
    }
    return out;
}

const char* amrex_cell_type(std::size_t Dim) {
    return Dim == 3 ? "hexahedron" : (Dim == 2 ? "quad" : "line");
}

// ----------------------------------------------------------------- writing

std::string amrex_text(double Value) {
    char buf[40];
    detail::snprintf_c(buf, sizeof(buf), "%.17g", Value);
    return buf;
}

/// `(a,b,c)` over the plotfile's dimension.
std::string amrex_tuple(const std::array<std::int64_t, 3>& rValues, std::size_t Dim,
                        std::int64_t Add = 0) {
    std::string out = "(";
    for (std::size_t a = 0; a < Dim; ++a)
        out += (a ? "," : "") + std::to_string(rValues[a] + Add);
    return out + ")";
}

/// `((lo) (hi) (type))`.
std::string amrex_box_text(const detail::AmrBox& rBox, std::size_t Dim, bool Nodal) {
    const std::int64_t type = Nodal ? 1 : 0;
    return "(" + amrex_tuple(rBox.mLo, Dim) + " " + amrex_tuple(rBox.mHi, Dim, type) + " " +
           amrex_tuple({type, type, type}, Dim) + ")";
}

void amrex_write_file(const fs::path& rPath, const std::string& rText) {
    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    out.write(rText.data(), static_cast<std::streamsize>(rText.size()));
    out.close();
    if (!out)
        throw WriteError("meshio++: amrex: cannot write '" + rPath.string() + "'");
}

/// An array to write: per level its values, `mNumComp` to a row.
struct AmrexOutput {
    std::string mName;
    std::size_t mNumComp = 1;
    std::vector<const NDArray*> mValues;  ///< Per level, or one for all.
};

/// The variables @p rArrays become. A vector gets the names VTK's reader joins again.
std::vector<std::string> amrex_output_names(const std::vector<AmrexOutput>& rArrays,
                                            std::size_t Dim) {
    std::vector<std::string> out;
    for (const AmrexOutput& r_array : rArrays) {
        if (r_array.mName.empty() || r_array.mName.find_first_of("\r\n") != std::string::npos)
            throw WriteError("meshio++: amrex: a variable needs a name of one line");
        if (r_array.mName.find_first_of(" \t") != std::string::npos)
            log::warn("amrex: VTK and ParaView cannot open a plotfile with a blank in a name: '{}'",
                      r_array.mName);
        const bool vector =
            r_array.mNumComp <= 3 && r_array.mNumComp >= std::max<std::size_t>(Dim, 2);
        for (std::size_t c = 0; c < r_array.mNumComp; ++c)
            out.push_back(r_array.mNumComp == 1 ? r_array.mName
                          : vector ? std::string(kAmrexVector) + r_array.mName + "_" + "xyz"[c]
                                   : r_array.mName + "_" + std::to_string(c));
    }
    return out;
}

/// The multifab `<rDir>/<rName>_{H,D_00000}` of @p rBoxes: row `rFirst[b]` of the values
/// is the first of box `b`.
void amrex_write_multifab(const fs::path& rDir, const std::string& rName,
                          const std::vector<detail::AmrBox>& rBoxes, std::size_t Dim, bool Nodal,
                          const std::vector<AmrexOutput>& rArrays, std::size_t Level,
                          std::size_t FirstRow) {
    std::deque<detail::DoubleView> views;  // it does not move
    std::size_t num_comp = 0;
    for (const AmrexOutput& r_array : rArrays) {
        views.emplace_back(*r_array.mValues[r_array.mValues.size() > 1 ? Level : 0]);
        num_comp += r_array.mNumComp;
    }
    const std::string file = rName + "_D_00000";
    std::string head =
        "1\n1\n" + std::to_string(num_comp) + "\n0\n(" + std::to_string(rBoxes.size()) + " 0\n";
    for (const detail::AmrBox& r_box : rBoxes)
        head += amrex_box_text(r_box, Dim, Nodal) + "\n";
    head += ")\n" + std::to_string(rBoxes.size()) + "\n";

    auto out = detail::make_classic_ofstream(rDir / file, std::ios::binary);
    const std::string real =
        std::string("FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (") +
        (std::endian::native == std::endian::little ? "8 7 6 5 4 3 2 1" : "1 2 3 4 5 6 7 8") +
        ")))";
    std::uint64_t offset = 0;
    std::string least, most;
    std::size_t row = FirstRow;
    std::vector<double> values;
    for (const detail::AmrBox& r_box : rBoxes) {
        head += "FabOnDisk: " + file + " " + std::to_string(offset) + "\n";
        const std::string fab =
            real + amrex_box_text(r_box, Dim, Nodal) + " " + std::to_string(num_comp) + "\n";
        const std::size_t n = Nodal ? r_box.NumNodes() : r_box.NumCells();
        values.resize(n * num_comp);
        std::size_t comp = 0;
        for (std::size_t v = 0; v < rArrays.size(); ++v)
            for (std::size_t c = 0; c < rArrays[v].mNumComp; ++c, ++comp) {
                const double* p_in = views[v].Data() + (row * rArrays[v].mNumComp) + c;
                double* p_out = values.data() + (comp * n);
                double lo = std::numeric_limits<double>::max(), hi = -lo;
                for (std::size_t i = 0; i < n; ++i) {
                    const double value = p_in[i * rArrays[v].mNumComp];
                    p_out[i] = value;
                    if (std::isfinite(value)) {
                        lo = std::min(lo, value);
                        hi = std::max(hi, value);
                    }
                }
                // AMReX reads them back as numbers, which "nan" is not.
                least += (lo <= hi ? amrex_text(lo) : "0") + ",";
                most += (lo <= hi ? amrex_text(hi) : "0") + ",";
            }
        least += "\n";
        most += "\n";
        out.write(fab.data(), static_cast<std::streamsize>(fab.size()));
        out.write(reinterpret_cast<const char*>(values.data()),
                  static_cast<std::streamsize>(values.size() * sizeof(double)));
        offset += fab.size() + (values.size() * sizeof(double));
        row += n;
    }
    out.close();
    if (!out)
        throw WriteError("meshio++: amrex: cannot write '" + (rDir / file).string() + "'");
    const std::string size = std::to_string(rBoxes.size()) + "," + std::to_string(num_comp) + "\n";
    head += "\n" + size + least + "\n" + size + most + "\n";
    amrex_write_file(rDir / (rName + "_H"), head);
}

/// The number of values to a row of @p rArray, whose first extent is @p Rows.
std::size_t amrex_row(const NDArray& rArray, const std::string& rName, std::size_t Rows) {
    const std::vector<std::size_t>& r_shape = rArray.Shape();
    if (r_shape.empty() || r_shape[0] != Rows)
        throw WriteError("meshio++: amrex: '" + rName + "' does not have one row per value");
    std::size_t n = 1;
    for (std::size_t d = 1; d < r_shape.size(); ++d)
        n *= r_shape[d];
    return n;
}

}  // namespace

Mesh read_amrex(const std::string& rPath, const ReadOptions& rOptions) {
    rOptions.ResolveTimeStep(1);  // a plotfile is one step
    AmrexHeader header(rPath);
    const std::vector<AmrexMultiFab> cells = amrex_multifabs(header, header.mCells, false);
    if (!cells[0].mBoxes.empty())
        header.Place(cells[0].mBoxes[0]);
    const std::vector<detail::AmrLevel> levels = amrex_levels(header, cells);
    NDArray points;
    std::vector<detail::AmrBlock> blocks;
    detail::amr_build(header.mOrigin, levels, points, blocks);

    Mesh mesh;
    mesh.AssignPoints(std::move(points));
    std::vector<NDArray> level_of, blanked;
    for (std::size_t lv = 0; lv < blocks.size(); ++lv) {
        detail::AmrBlock& r_block = blocks[lv];
        if (r_block.mNumCells == 0) {
            const std::string type = amrex_cell_type(header.mDim);
            mesh.AddCellBlock(type, NDArray(DType::Int64, {0, std::size_t{1} << header.mDim}));
        } else {
            mesh.AddCellBlock(r_block.mType, std::move(r_block.mConn));
        }
        NDArray number(DType::Int64, {r_block.mNumCells});
        std::fill_n(number.As<std::int64_t>(), r_block.mNumCells, static_cast<std::int64_t>(lv));
        level_of.push_back(std::move(number));
        NDArray flags(DType::UInt8, {r_block.mNumCells});
        std::copy(r_block.mBlanked.begin(), r_block.mBlanked.end(), flags.As<std::uint8_t>());
        blanked.push_back(std::move(flags));
    }
    // The points and the cells alone.
    if (!rOptions.WantsAnyData())
        return mesh;
    amrex_read_arrays(header, cells, header.mCells.mNames, rOptions,
                      [&](const std::string& rName, std::vector<NDArray> Values) {
                          mesh.AddCellData(rName, std::move(Values));
                      });
    if (rOptions.WantsArray(detail::kAmrLevel))
        mesh.AddCellData(detail::kAmrLevel, std::move(level_of));
    if (rOptions.WantsArray(detail::kAmrBlanked))
        mesh.AddCellData(detail::kAmrBlanked, std::move(blanked));
    for (const AmrexVariables& r_nodes : header.mNodes) {
        const std::vector<AmrexMultiFab> nodal = amrex_multifabs(header, r_nodes, true);
        for (std::size_t lv = 0; lv < nodal.size(); ++lv)
            for (std::size_t b = 0; b < nodal[lv].mBoxes.size(); ++b)
                if (nodal[lv].mBoxes[b].mLo != cells[lv].mBoxes[b].mLo ||
                    nodal[lv].mBoxes[b].mHi != cells[lv].mBoxes[b].mHi)
                    amrex_fail("'" + nodal[lv].mName + "' has other boxes than the cells");
        amrex_read_arrays(
            header, nodal, r_nodes.mNames, rOptions,
            [&](const std::string& rName, std::vector<NDArray> Values) {
                const std::size_t width = Values[0].Shape().size() > 1 ? Values[0].Shape()[1] : 1;
                const bool wide = std::any_of(Values.begin(), Values.end(), [](const NDArray& rA) {
                    return rA.Dtype() == DType::Float64;
                });
                std::vector<std::size_t> shape{mesh.NumPoints()};
                if (width > 1)
                    shape.push_back(width);
                NDArray all(wide ? DType::Float64 : DType::Float32, shape);
                std::size_t at = 0;
                for (const NDArray& r_part : Values) {
                    if (!wide)
                        std::copy_n(r_part.As<float>(), r_part.Size(), all.As<float>() + at);
                    else if (r_part.Dtype() == DType::Float64)
                        std::copy_n(r_part.As<double>(), r_part.Size(), all.As<double>() + at);
                    else
                        std::copy_n(r_part.As<float>(), r_part.Size(), all.As<double>() + at);
                    at += r_part.Size();
                }
                mesh.AddPointData(rName, std::move(all));
            });
    }
    if (rOptions.WantsArray(kAmrexTime)) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = header.mTime;
        mesh.AddFieldData(kAmrexTime, std::move(time));
    }
    return mesh;
}

MeshMetadata read_amrex_metadata(const std::string& rPath, const ReadOptions& /*rOptions*/) {
    const AmrexHeader header(rPath);
    const std::vector<AmrexMultiFab> cells = amrex_multifabs(header, header.mCells, false);
    MeshMetadata meta;
    meta.mFormat = "amrex";
    meta.mPointDim = 3;
    for (const AmrexMultiFab& r_level : cells) {
        CellBlockInfo block;
        block.mType = amrex_cell_type(header.mDim);
        block.mNodesPerCell = std::size_t{1} << header.mDim;
        for (const detail::AmrBox& r_box : r_level.mBoxes) {
            meta.mNumPoints += r_box.NumNodes();
            block.mNumCells += r_box.NumCells();
        }
        meta.mCellBlocks.push_back(std::move(block));
    }
    for (const AmrexArray& r_array : amrex_arrays(header.mCells.mNames, header.mDim))
        meta.mCellDataNames.push_back(r_array.mName);
    meta.mCellDataNames.emplace_back(detail::kAmrLevel);
    meta.mCellDataNames.emplace_back(detail::kAmrBlanked);
    for (const AmrexVariables& r_nodes : header.mNodes)
        for (const AmrexArray& r_array : amrex_arrays(r_nodes.mNames, header.mDim))
            meta.mPointDataNames.push_back(r_array.mName);
    std::sort(meta.mCellDataNames.begin(), meta.mCellDataNames.end());
    std::sort(meta.mPointDataNames.begin(), meta.mPointDataNames.end());
    meta.mFieldDataNames = {kAmrexTime};
    meta.mTimeValues = {header.mTime};
    return meta;
}

void write_amrex(const std::string& rPath, const Mesh& rMesh) {
    const detail::AmrHierarchy amr = detail::amr_recover(rMesh, true, "meshio++: amrex", "");
    const std::size_t dim = rMesh.Cells(0).Type() == std::string_view("quad") ? 2 : 3;
    const std::vector<detail::AmrLevel>& r_levels = amr.mLevels;

    // Level 0 starts at index 0 of the corner of its boxes, which are the domain.
    std::array<std::int64_t, 3> size{};
    for (const detail::AmrBox& r_box : r_levels[0].mBoxes)
        for (std::size_t a = 0; a < dim; ++a)
            size[a] = std::max(size[a], r_box.mHi[a] + 1);
    std::vector<std::int64_t> ratios, scale{1};
    for (std::size_t lv = 1; lv < r_levels.size(); ++lv) {
        std::array<std::int64_t, 3> ratio{};
        for (std::size_t a = 0; a < dim; ++a)
            ratio[a] = std::llround(r_levels[lv - 1].mSpacing[a] / r_levels[lv].mSpacing[a]);
        for (std::size_t a = 1; a < dim; ++a)
            if (ratio[a] != ratio[0])
                throw WriteError("meshio++: amrex: level " + std::to_string(lv) +
                                 " does not refine every axis by the same number");
        ratios.push_back(ratio[0]);
        scale.push_back(scale.back() * ratio[0]);
        for (const detail::AmrBox& r_box : r_levels[lv].mBoxes)
            for (std::size_t a = 0; a < dim; ++a)
                if (r_box.mLo[a] < 0 || r_box.mHi[a] >= size[a] * scale[lv])
                    throw WriteError("meshio++: amrex: level " + std::to_string(lv) +
                                     " reaches out of level 0");
    }
    if (dim == 2 && amr.mOrigin[2] != 0.0)
        log::warn("amrex: a 2-D plotfile has no z; the plane's {} is dropped",
                  amrex_text(amr.mOrigin[2]));

    std::vector<AmrexOutput> cell_arrays, point_arrays;
    for (const std::string& r_name : rMesh.CellDataNames()) {
        if (r_name == detail::kAmrLevel || r_name == detail::kAmrBlanked)
            continue;
        AmrexOutput array{r_name, 0, {}};
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const NDArray& r_values = rMesh.CellData(r_name, b);
            const std::size_t n = amrex_row(r_values, r_name, rMesh.Cells(b).NumCells());
            if (b != 0 && n != array.mNumComp)
                throw WriteError("meshio++: amrex: '" + r_name +
                                 "' does not have as many components on every level");
            array.mNumComp = n;
            array.mValues.push_back(&r_values);
        }
        cell_arrays.push_back(std::move(array));
    }
    for (const std::string& r_name : rMesh.PointDataNames()) {
        const NDArray& r_values = rMesh.PointData(r_name);
        point_arrays.push_back(
            {r_name, amrex_row(r_values, r_name, rMesh.NumPoints()), {&r_values}});
    }
    double time = 0.0;
    for (const std::string& r_name : rMesh.FieldDataNames()) {
        if (r_name == kAmrexTime && rMesh.FieldData(r_name).Size() > 0)
            time = detail::read_double(rMesh.FieldData(r_name), 0);
        else
            log::warn("amrex: a plotfile has no field data; '{}' is dropped", r_name);
    }
    if (rMesh.NumRegions() > 0)
        log::warn("amrex: a plotfile has no regions; {} dropped", rMesh.NumRegions());

    const std::vector<std::string> names = amrex_output_names(cell_arrays, dim);
    const std::vector<std::string> node_names = amrex_output_names(point_arrays, dim);
    std::string head = "HyperCLaw-V1.1\n" + std::to_string(names.size()) + "\n";
    for (const std::string& r_name : names)
        head += r_name + "\n";
    const auto row = [&](const auto& rValue) {
        for (std::size_t a = 0; a < dim; ++a)
            head += rValue(a) + " ";
        head += "\n";
    };
    const std::array<double, 3>& r_dx = r_levels[0].mSpacing;
    head += std::to_string(dim) + "\n" + amrex_text(time) + "\n" +
            std::to_string(r_levels.size() - 1) + "\n";
    row([&](std::size_t a) { return amrex_text(amr.mOrigin[a]); });
    row([&](std::size_t a) {
        return amrex_text(amr.mOrigin[a] + (static_cast<double>(size[a]) * r_dx[a]));
    });
    for (const std::int64_t ratio : ratios)
        head += std::to_string(ratio) + " ";
    head += "\n";
    for (const std::int64_t factor : scale) {
        detail::AmrBox domain;
        for (std::size_t a = 0; a < dim; ++a)
            domain.mHi[a] = (size[a] * factor) - 1;
        head += amrex_box_text(domain, dim, false) + " ";
    }
    head += "\n";
    for (std::size_t lv = 0; lv < r_levels.size(); ++lv)
        head += "0 ";
    head += "\n";
    for (const detail::AmrLevel& r_level : r_levels)
        row([&](std::size_t a) { return amrex_text(r_level.mSpacing[a]); });
    head += "0\n0\n";
    for (std::size_t lv = 0; lv < r_levels.size(); ++lv) {
        head += std::to_string(lv) + " " + std::to_string(r_levels[lv].mBoxes.size()) + " " +
                amrex_text(time) + "\n0\n";
        for (const detail::AmrBox& r_box : r_levels[lv].mBoxes)
            for (std::size_t a = 0; a < dim; ++a) {
                const double dx = r_levels[lv].mSpacing[a];
                head += amrex_text(amr.mOrigin[a] + (static_cast<double>(r_box.mLo[a]) * dx)) +
                        " " +
                        amrex_text(amr.mOrigin[a] + (static_cast<double>(r_box.mHi[a] + 1) * dx)) +
                        "\n";
            }
        head += "Level_" + std::to_string(lv) + "/Cell\n";
    }
    if (!point_arrays.empty()) {
        head += "1\n" + std::to_string(node_names.size()) + "\n";
        for (const std::string& r_name : node_names)
            head += r_name + "\n";
        for (std::size_t lv = 0; lv < r_levels.size(); ++lv)
            head += "Level_" + std::to_string(lv) + "/Node\n";
    }

    const fs::path root(rPath);
    std::size_t first_node = 0;
    for (std::size_t lv = 0; lv < r_levels.size(); ++lv) {
        const fs::path dir = root / ("Level_" + std::to_string(lv));
        std::error_code ec;
        fs::create_directories(dir, ec);
        if (ec)
            throw WriteError("meshio++: amrex: cannot create '" + dir.string() +
                             "': " + ec.message());
        amrex_write_multifab(dir, "Cell", r_levels[lv].mBoxes, dim, false, cell_arrays, lv, 0);
        if (!point_arrays.empty())
            amrex_write_multifab(dir, "Node", r_levels[lv].mBoxes, dim, true, point_arrays, 0,
                                 first_node);
        first_node = amr.mFirstNode[lv + 1];
    }
    // Last, so that a plotfile with a Header is a whole one.
    amrex_write_file(root / "Header", head);
}

}  // namespace meshioplusplus
