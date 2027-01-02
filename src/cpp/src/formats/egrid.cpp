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
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <ios>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/eclipse.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fortran_records.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/corner_point.hpp"
#include "../detail/open_source.hpp"
#include "../detail/read_limits.hpp"

namespace meshioplusplus {

namespace {

[[noreturn]] void egr_error(const std::string& rWhat) {
    throw ReadError("meshio++: egrid: " + rWhat);
}

/// One array of an Eclipse output file: a 16-byte header record (the name in eight
/// characters, the count, the type in four), then its values in records of up to 1000.
struct EgrArray {
    std::string mName;
    std::string mType;
    std::size_t mCount = 0;
    std::size_t mRecord = 0;   ///< the first data record in the file's list
    std::size_t mRecords = 0;  ///< how many
};

std::size_t egr_type_size(std::string_view Type) {
    if (Type == "INTE" || Type == "REAL" || Type == "LOGI")
        return 4;
    if (Type == "DOUB" || Type == "CHAR")
        return 8;
    if (Type == "MESS")
        return 0;
    if (Type.size() == 4 && Type[0] == 'C' && Type[1] >= '0' && Type[1] <= '9' && Type[2] >= '0' &&
        Type[2] <= '9' && Type[3] >= '0' && Type[3] <= '9')
        return static_cast<std::size_t>(100 * (Type[1] - '0') + 10 * (Type[2] - '0') + Type[3] -
                                        '0');
    egr_error("an array has the type '" + std::string(Type) + "', which is not one of Eclipse's");
}

std::string egr_trim(std::string_view Text) {
    while (!Text.empty() && (Text.back() == ' ' || Text.back() == '\0'))
        Text.remove_suffix(1);
    return std::string(Text);
}

/// An Eclipse unformatted output file and the list of its arrays.
class EgrFile {
public:
    explicit EgrFile(const std::string& rPath)
        : mSource(detail::open_source(rPath, "meshio++: egrid: could not open file: " + rPath)),
          mPath(rPath) {
        const std::string_view data = mSource.View();
        const auto layout = detail::sniff_fortran_records(data.data(), data.size());
        if (!layout)
            egr_error("'" + rPath + "' is not an unformatted Eclipse file (formatted, `F` files " +
                      "are not read)");
        mBigEndian = layout->mBigEndian;
        // A run stopped in the middle of a write leaves a last array cut short.
        mRecords = detail::fortran_records(data.data(), data.size(), *layout, "egrid", true);
        for (std::size_t r = 0; r < mRecords.size();)
            r = AddArray(r);
    }

    const std::vector<EgrArray>& Arrays() const { return mArrays; }
    const std::string& Path() const { return mPath; }

    /// The first array of this name in [First, Last), or null.
    const EgrArray* Find(std::string_view Name, std::size_t First = 0,
                         std::size_t Last = std::numeric_limits<std::size_t>::max()) const {
        for (std::size_t i = First; i < std::min(Last, mArrays.size()); ++i)
            if (mArrays[i].mName == Name)
                return &mArrays[i];
        return nullptr;
    }

    /// The numbers of an array as T; logicals as 0 and 1.
    template <class T>
    std::vector<T> Values(const EgrArray& rArray) const {
        std::vector<T> out;
        out.reserve(rArray.mCount);
        const std::size_t width = egr_type_size(rArray.mType);
        const bool swap = mBigEndian != (std::endian::native == std::endian::big);
        for (std::size_t r = rArray.mRecord; r < rArray.mRecord + rArray.mRecords; ++r) {
            const char* data = mSource.View().data() + mRecords[r].mOffset;
            for (std::size_t at = 0; at + width <= mRecords[r].mSize; at += width) {
                std::array<char, 8> raw{};
                std::memcpy(raw.data(), data + at, width);
                if (swap)
                    detail::bswap_inplace(raw.data(), static_cast<int>(width));
                out.push_back(Decode<T>(raw.data(), rArray.mType));
            }
        }
        return out;
    }

    /// The entry @p Index of a CHAR array.
    std::string Text(const EgrArray& rArray, std::size_t Index) const {
        const std::size_t at = 8 * Index;
        std::size_t before = 0;
        for (std::size_t r = rArray.mRecord; r < rArray.mRecord + rArray.mRecords; ++r) {
            if (at + 8 <= before + mRecords[r].mSize)
                return egr_trim(
                    mSource.View().substr(mRecords[r].mOffset + at - before, std::size_t{8}));
            before += mRecords[r].mSize;
        }
        return {};
    }

    std::size_t Bytes() const { return mSource.View().size(); }

private:
    template <class T>
    static T Decode(const char* pRaw, std::string_view Type) {
        if (Type == "REAL")
            return static_cast<T>(Load<float>(pRaw));
        if (Type == "DOUB")
            return static_cast<T>(Load<double>(pRaw));
        const std::int32_t v = Load<std::int32_t>(pRaw);
        return static_cast<T>(Type == "LOGI" ? static_cast<std::int32_t>(v != 0) : v);
    }

    template <class T>
    static T Load(const char* pRaw) {
        T v;
        std::memcpy(&v, pRaw, sizeof v);
        return v;
    }

    /// The array whose header is record @p Header; the record after its last.
    std::size_t AddArray(std::size_t Header) {
        const detail::FortranRecord& head = mRecords[Header];
        if (head.mSize != 16)
            egr_error("'" + mPath + "' has a record of " + std::to_string(head.mSize) +
                      " bytes where an array's 16-byte header belongs");
        const char* data = mSource.View().data() + head.mOffset;
        std::array<char, 4> count{};
        std::memcpy(count.data(), data + 8, 4);
        if (mBigEndian != (std::endian::native == std::endian::big))
            detail::bswap_inplace(count.data(), 4);
        EgrArray array;
        array.mName = egr_trim({data, 8});
        array.mType.assign(data + 12, 4);
        array.mRecord = Header + 1;
        const std::int32_t n = Load<std::int32_t>(count.data());
        if (n < 0)
            egr_error("array '" + array.mName + "' has " + std::to_string(n) + " values");
        array.mCount = static_cast<std::size_t>(n);
        const std::size_t need = array.mCount * egr_type_size(array.mType);
        std::size_t have = 0;
        std::size_t next = Header + 1;
        while (have < need) {
            if (next == mRecords.size()) {
                log::warn("egrid: '{}' ends inside its array '{}', which is left out", mPath,
                          array.mName);
                return next;
            }
            have += mRecords[next++].mSize;
        }
        if (have != need)
            egr_error("array '" + array.mName + "' has " + std::to_string(have) +
                      " bytes where its header promises " + std::to_string(need));
        array.mRecords = next - array.mRecord;
        mArrays.push_back(std::move(array));
        return next;
    }

    detail::FileSource mSource;
    std::string mPath;
    bool mBigEndian = true;
    std::vector<detail::FortranRecord> mRecords;
    std::vector<EgrArray> mArrays;
};

bool egr_is_number(const EgrArray& rArray) {
    return rArray.mType == "INTE" || rArray.mType == "REAL" || rArray.mType == "DOUB" ||
           rArray.mType == "LOGI";
}

std::vector<double> egr_doubles(const EgrFile& rFile, std::string_view Name, std::size_t Last) {
    const EgrArray* a = rFile.Find(Name, 0, Last);
    return a != nullptr && egr_is_number(*a) ? rFile.Values<double>(*a) : std::vector<double>{};
}

/// The first LGR's place in the list: what follows belongs to refined grids.
std::size_t egr_global_end(const EgrFile& rFile, std::size_t First = 0) {
    for (std::size_t i = First; i < rFile.Arrays().size(); ++i)
        if (rFile.Arrays()[i].mName == "LGR")
            return i;
    return rFile.Arrays().size();
}

bool egr_map_coordinates(const EgrFile& rFile) {
    const EgrArray* a = rFile.Find("GRIDUNIT");
    return a != nullptr && a->mType == "CHAR" && a->mCount > 1 && rFile.Text(*a, 1) == "MAP";
}

/// The non-neighbour connections of the global grid: `NNCHEAD` says whose the lists
/// that follow it are, 0 for the global grid.
void egr_add_nnc(const EgrFile& rFile, detail::CornerPointGrid& rGrid) {
    const std::vector<EgrArray>& arrays = rFile.Arrays();
    const auto cells = static_cast<std::int64_t>(rGrid.NumCells());
    std::int64_t owner = 0;
    for (std::size_t i = 0; i + 1 < arrays.size(); ++i) {
        if (arrays[i].mName == "NNCHEAD" && egr_is_number(arrays[i])) {
            const auto h = rFile.Values<std::int64_t>(arrays[i]);
            owner = h.size() > 1 ? h[1] : 0;
        }
        if (owner != 0 || arrays[i].mName != "NNC1" || arrays[i + 1].mName != "NNC2" ||
            !egr_is_number(arrays[i]) || !egr_is_number(arrays[i + 1]))
            continue;
        const auto a = rFile.Values<std::int64_t>(arrays[i]);
        const auto b = rFile.Values<std::int64_t>(arrays[i + 1]);
        if (a.size() != b.size())
            egr_error("NNC1 and NNC2 have different lengths");
        for (std::size_t n = 0; n < a.size(); ++n) {
            if (a[n] < 1 || a[n] > cells || b[n] < 1 || b[n] > cells)
                egr_error("a non-neighbour connection names a cell outside the grid");
            rGrid.mNnc.push_back(a[n] - 1);
            rGrid.mNnc.push_back(b[n] - 1);
        }
    }
}

detail::CornerPointGrid egr_read_grid(const EgrFile& rFile) {
    const std::size_t end = egr_global_end(rFile);
    const EgrArray* head = rFile.Find("GRIDHEAD", 0, end);
    if (head == nullptr || head->mType != "INTE" || head->mCount < 4)
        egr_error("'" + rFile.Path() + "' has no GRIDHEAD");
    const auto h = rFile.Values<std::int64_t>(*head);
    if (h[0] != 1)
        egr_error("the grid is not a corner-point one (GRIDHEAD type " + std::to_string(h[0]) +
                  ")");
    if ((h.size() > 24 && h[24] > 1) || (h.size() > 26 && h[26] != 0))
        egr_error(
            "the grid is cylindrical or has several coordinate line sets, which is not "
            "supported");
    detail::CornerPointGrid grid;
    grid.mDims = {h[1], h[2], h[3]};
    detail::corner_point_check_dims(grid.mDims, "egrid");
    const auto need = [&](std::string_view Name, std::size_t Count) {
        std::vector<double> values = egr_doubles(rFile, Name, end);
        if (values.size() != Count)
            egr_error(std::string(Name) + " has " + std::to_string(values.size()) +
                      " values but the grid needs " + std::to_string(Count));
        return values;
    };
    grid.mCoord = need("COORD", 6 * grid.NumPillars());
    grid.mZcorn = need("ZCORN", 8 * grid.NumCells());
    if (const EgrArray* a = rFile.Find("ACTNUM", 0, end)) {
        grid.mActnum = rFile.Values<std::int32_t>(*a);
        if (grid.mActnum.size() != grid.NumCells())
            egr_error("ACTNUM does not have one value per cell");
    }
    if (!egr_map_coordinates(rFile))
        grid.mMapAxes = egr_doubles(rFile, "MAPAXES", end);
    if (grid.mMapAxes.size() != 6)
        grid.mMapAxes.clear();
    if (end != rFile.Arrays().size())
        log::warn("egrid: '{}' has local grid refinements, which are not read", rFile.Path());
    egr_add_nnc(rFile, grid);
    return grid;
}

/// A sibling of the grid: the same name with another extension, in the case of the
/// grid's own first, or an empty path.
std::string egr_sibling(const std::string& rPath, const std::string& rExtension) {
    const std::filesystem::path path(rPath);
    std::string lower = rExtension;
    for (char& r_c : lower)
        r_c = static_cast<char>(std::tolower(static_cast<unsigned char>(r_c)));
    const std::string own = path.extension().string();
    const bool upper = own.size() > 1 && std::isupper(static_cast<unsigned char>(own[1])) != 0;
    std::array<std::string, 2> names = {rExtension, lower};
    if (!upper)
        std::swap(names[0], names[1]);
    for (const std::string& name : names) {
        std::filesystem::path sibling = path;
        sibling.replace_extension(name);
        std::error_code ec;
        if (std::filesystem::is_regular_file(sibling, ec))
            return sibling.string();
    }
    return {};
}

/// One report step: a range of a restart file's arrays.
struct EgrStep {
    std::size_t mFile = 0;
    std::size_t mFirst = 0;
    std::size_t mLast = 0;
    double mTime = 0.0;
};

struct EgrRestart {
    std::vector<EgrFile> mFiles;
    std::vector<EgrStep> mSteps;
};

/// The time of a step: `DOUBHEAD`'s first value (days, or hours in lab units).
double egr_step_time(const EgrFile& rFile, const EgrStep& rStep, double Fallback) {
    const EgrArray* a = rFile.Find("DOUBHEAD", rStep.mFirst, rStep.mLast);
    if (a == nullptr || a->mCount == 0 || !egr_is_number(*a))
        return Fallback;
    return rFile.Values<double>(*a)[0];
}

void egr_add_steps(EgrRestart& rOut, std::size_t File, double Number) {
    const EgrFile& file = rOut.mFiles[File];
    std::vector<EgrStep> steps;
    for (std::size_t i = 0; i < file.Arrays().size(); ++i)
        if (file.Arrays()[i].mName == "SEQNUM") {
            if (!steps.empty())
                steps.back().mLast = i;
            steps.push_back({File, i, file.Arrays().size(), 0.0});
        }
    if (steps.empty())  // one `.X0000` file per step has no SEQNUM
        steps.push_back({File, 0, file.Arrays().size(), 0.0});
    for (EgrStep& r_step : steps) {
        const EgrArray* seq = file.Find("SEQNUM", r_step.mFirst, r_step.mLast);
        if (seq != nullptr && seq->mCount > 0 && egr_is_number(*seq))
            Number = file.Values<double>(*seq)[0];
        r_step.mTime = egr_step_time(file, r_step, Number);
        rOut.mSteps.push_back(r_step);
    }
}

/// The report steps beside a grid: its `.UNRST`, else its `.X0000`, `.X0001`...
EgrRestart egr_open_restart(const std::string& rPath) {
    EgrRestart out;
    if (const std::string unified = egr_sibling(rPath, ".UNRST"); !unified.empty()) {
        out.mFiles.emplace_back(unified);
        egr_add_steps(out, 0, 0.0);
        return out;
    }
    // The steps a run writes need not be consecutive: list the directory.
    const std::filesystem::path path(rPath);
    const std::string stem = path.stem().string() + ".";
    std::vector<std::pair<int, std::string>> found;
    std::error_code ec;
    const std::filesystem::path folder =
        path.has_parent_path() ? path.parent_path() : std::filesystem::path(".");
    for (std::filesystem::directory_iterator it(folder, ec), last; !ec && it != last;
         it.increment(ec)) {
        const std::string name = it->path().filename().string();
        if (name.size() != stem.size() + 5 || !name.starts_with(stem) ||
            (name[stem.size()] != 'X' && name[stem.size()] != 'x'))
            continue;
        const std::string_view digits = std::string_view(name).substr(stem.size() + 1);
        if (!std::all_of(digits.begin(), digits.end(), [](char c) { return c >= '0' && c <= '9'; }))
            continue;
        int number = 0;
        for (const char c : digits)
            number = 10 * number + (c - '0');
        found.emplace_back(number, it->path().string());
    }
    std::sort(found.begin(), found.end());
    for (const auto& [number, name] : found) {
        out.mFiles.emplace_back(name);
        egr_add_steps(out, out.mFiles.size() - 1, number);
    }
    return out;
}

/// The arrays of a results file with one value per cell, or per active cell; those of
/// inactive cells are NaN, or 0 for integers.
void egr_add_properties(const EgrFile& rFile, std::size_t First, std::size_t Last,
                        const ReadOptions& rOptions, detail::CornerPointGrid& rGrid) {
    const std::size_t cells = rGrid.NumCells();
    std::vector<std::size_t> active;
    for (std::size_t c = 0; c < rGrid.mActnum.size(); ++c)
        if (rGrid.mActnum[c] != 0)
            active.push_back(c);
    const std::size_t end = std::min(Last, egr_global_end(rFile, First));
    std::uint64_t expanded = 0;
    for (std::size_t i = First; i < end; ++i) {
        const EgrArray& array = rFile.Arrays()[i];
        const bool full = array.mCount == cells;
        const bool packed = !rGrid.mActnum.empty() && array.mCount == active.size();
        if (!egr_is_number(array) || array.mCount == 0 || (!full && !packed) ||
            !rOptions.WantsArray(array.mName))
            continue;
        expanded += 8 * static_cast<std::uint64_t>(cells);
        detail::check_expansion(expanded, rFile.Bytes(), "'" + rFile.Path() + "'");
        const auto fill = [&]<class T>(DType Type, T Missing) {
            const std::vector<T> values = rFile.Values<T>(array);
            NDArray out(Type, {cells});
            if (full) {
                std::copy(values.begin(), values.end(), out.As<T>());
            } else {
                std::fill_n(out.As<T>(), cells, Missing);
                for (std::size_t c = 0; c < active.size(); ++c)
                    out.As<T>()[active[c]] = values[c];
            }
            return out;
        };
        NDArray data =
            array.mType == "REAL"   ? fill(DType::Float32, std::numeric_limits<float>::quiet_NaN())
            : array.mType == "DOUB" ? fill(DType::Float64, std::numeric_limits<double>::quiet_NaN())
                                    : fill(DType::Int32, std::int32_t{0});
        const auto same =
            std::find_if(rGrid.mProperties.begin(), rGrid.mProperties.end(),
                         [&](const auto& rItem) { return rItem.first == array.mName; });
        if (same == rGrid.mProperties.end())
            rGrid.mProperties.emplace_back(array.mName, std::move(data));
        else
            same->second = std::move(data);
    }
}

/// Appends the arrays of an output file, big-endian as Eclipse writes them.
class EgrWriter {
public:
    void Integers(std::string_view Name, const std::vector<std::int64_t>& rValues,
                  std::string_view Type = "INTE") {
        Array(Name, Type, rValues, 1000, [](std::string& rOut, std::int64_t V) {
            detail::fortran_put_int32(rOut, static_cast<std::int32_t>(V), true);
        });
    }
    /// 0 for false, which is what every compiler writes.
    void Logicals(std::string_view Name, const std::vector<std::int64_t>& rValues) {
        Integers(Name, rValues, "LOGI");
    }
    void Reals(std::string_view Name, const std::vector<double>& rValues) {
        Array(Name, "REAL", rValues, 1000, [](std::string& rOut, double V) {
            detail::fortran_put_float32(rOut, static_cast<float>(V), true);
        });
    }
    void Doubles(std::string_view Name, const std::vector<double>& rValues) {
        Array(Name, "DOUB", rValues, 1000,
              [](std::string& rOut, double V) { detail::fortran_put_float64(rOut, V, true); });
    }
    void Texts(std::string_view Name, const std::vector<std::string>& rValues) {
        Array(Name, "CHAR", rValues, 105, [](std::string& rOut, const std::string& rText) {
            rOut += rText + std::string(8 - rText.size(), ' ');
        });
    }

    void Save(const std::string& rPath) const {
        auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
        if (!os)
            throw WriteError("meshio++: egrid: could not open file for writing: " + rPath);
        os << mOut;
        if (!os)
            throw WriteError("meshio++: egrid: failed writing " + rPath);
    }

private:
    static constexpr detail::FortranRecordLayout kLayout{.mMarkerBytes = 4, .mBigEndian = true};

    template <class T, class TPut>
    void Array(std::string_view Name, std::string_view Type, const std::vector<T>& rValues,
               std::size_t PerRecord, TPut&& rPut) {
        if (rValues.size() > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
            throw WriteError("meshio++: egrid: array '" + std::string(Name) +
                             "' has more values than the format can count");
        std::string record(Name);
        record.resize(8, ' ');
        detail::fortran_put_int32(record, static_cast<std::int32_t>(rValues.size()), true);
        record += Type;
        detail::fortran_append_record(mOut, record.data(), record.size(), kLayout);
        for (std::size_t first = 0; first < rValues.size(); first += PerRecord) {
            record.clear();
            for (std::size_t i = first; i < std::min(first + PerRecord, rValues.size()); ++i)
                rPut(record, rValues[i]);
            detail::fortran_append_record(mOut, record.data(), record.size(), kLayout);
        }
    }

    std::string mOut;
};

/// One property as the `.init` holds it: its active cells, all of them for `PORV`.
void egr_write_property(EgrWriter& rOut, const std::string& rName, const NDArray& rValues,
                        const std::vector<std::int32_t>& rActnum) {
    const auto keep = [&](std::size_t C) {
        return rName == "PORV" || rActnum.empty() || rActnum[C] != 0;
    };
    if (rValues.Dtype() == DType::Int64) {
        std::vector<std::int64_t> v;
        for (std::size_t c = 0; c < rValues.Size(); ++c) {
            const std::int64_t value = rValues.As<std::int64_t>()[c];
            if (value < std::numeric_limits<std::int32_t>::min() ||
                value > std::numeric_limits<std::int32_t>::max())
                throw WriteError("meshio++: egrid: cell data '" + rName +
                                 "' has a value outside the format's 32-bit range");
            if (keep(c))
                v.push_back(value);
        }
        rOut.Integers(rName, v);
        return;
    }
    std::vector<double> v;
    for (std::size_t c = 0; c < rValues.Size(); ++c)
        if (keep(c))
            v.push_back(detail::read_double(rValues, c));
    if (rValues.Dtype() == DType::Float32)
        rOut.Reals(rName, v);
    else
        rOut.Doubles(rName, v);
}

/// The `.init` beside a grid: a header other tools look for, then the properties.
void egr_write_init(const std::string& rPath, const detail::CornerPointGrid& rGrid) {
    const bool trans = !rGrid.mNncTrans.empty();
    if (rGrid.mProperties.empty() && !trans)
        return;
    EgrWriter out;
    std::vector<std::int64_t> head(95, 0);
    head[2] = 1;  // metric
    for (std::size_t d = 0; d < 3; ++d)
        head[8 + d] = rGrid.mDims[d];
    head[11] = rGrid.mActnum.empty() ? static_cast<std::int64_t>(rGrid.NumCells())
                                     : std::count_if(rGrid.mActnum.begin(), rGrid.mActnum.end(),
                                                     [](std::int32_t a) { return a != 0; });
    head[14] = 7;  // oil, water and gas
    head[64] = 1;  // a date, which the format has no way to leave out
    head[65] = 1;
    head[66] = 2000;
    head[94] = 100;  // the program these files belong to
    out.Integers("INTEHEAD", head);
    out.Logicals("LOGIHEAD", std::vector<std::int64_t>(121, 0));
    for (const auto& [r_name, r_values] : rGrid.mProperties)
        egr_write_property(out, r_name, r_values, rGrid.mActnum);
    if (trans)
        out.Doubles("TRANNNC", rGrid.mNncTrans);
    const std::filesystem::path path(rPath);
    const std::string own = path.extension().string();
    const bool upper = own.size() > 1 && std::isupper(static_cast<unsigned char>(own[1])) != 0;
    std::filesystem::path sibling = path;
    sibling.replace_extension(upper ? ".INIT" : ".init");
    out.Save(sibling.string());
}

}  // namespace

Mesh read_egrid(const std::string& rPath, const EclipseReadOptions& rOptions) {
    const EgrFile file(rPath);
    detail::CornerPointGrid grid = egr_read_grid(file);
    std::optional<double> time;
    if (rOptions.mSiblings) {
        if (const std::string name = egr_sibling(rPath, ".INIT"); !name.empty()) {
            const EgrFile init(name);
            if (rOptions.mRead.WantsAnyData())
                egr_add_properties(init, 0, init.Arrays().size(), rOptions.mRead, grid);
            const EgrArray* trans = init.Find("TRANNNC");
            if (trans != nullptr && egr_is_number(*trans) && 2 * trans->mCount == grid.mNnc.size())
                grid.mNncTrans = init.Values<double>(*trans);
        }
        const EgrRestart restart = egr_open_restart(rPath);
        const std::size_t step = rOptions.mRead.ResolveTimeStep(restart.mSteps.size());
        if (!restart.mSteps.empty()) {
            const EgrStep& s = restart.mSteps[step];
            if (rOptions.mRead.WantsAnyData())
                egr_add_properties(restart.mFiles[s.mFile], s.mFirst, s.mLast, rOptions.mRead,
                                   grid);
            time = s.mTime;
        }
    }
    Mesh mesh = detail::corner_point_mesh(std::move(grid), rOptions, "egrid");
    if (time) {
        NDArray t(DType::Float64, {1});
        t.As<double>()[0] = *time;
        mesh.AddFieldData("meshio:time", std::move(t));
    }
    return mesh;
}

Mesh read_egrid(const std::string& rPath, const ReadOptions& rOptions) {
    EclipseReadOptions o;
    o.mRead = rOptions;
    return read_egrid(rPath, o);
}

MeshMetadata read_egrid_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    MeshMetadata meta = metadata_from_mesh(read_egrid(rPath, rOptions));
    meta.mFellBackToFullRead = true;
    for (const EgrStep& r_step : egr_open_restart(rPath).mSteps)
        meta.mTimeValues.push_back(r_step.mTime);
    return meta;
}

void write_egrid(const std::string& rPath, const Mesh& rMesh,
                 const std::optional<std::array<std::int64_t, 3>>& rDims) {
    const detail::CornerPointGrid grid = detail::corner_point_grid(rMesh, rDims, "egrid");
    EgrWriter out;
    std::vector<std::int64_t> head(100, 0);
    head[0] = 3;  // the file's version, and the year of the release that has it
    head[1] = 2007;
    head[6] = 1;  // the grid was given as a corner-point one
    out.Integers("FILEHEAD", head);
    if (!grid.mMapAxes.empty())
        out.Reals("MAPAXES", grid.mMapAxes);
    out.Texts("GRIDUNIT", {"METRES", ""});
    head.assign(100, 0);
    head[0] = 1;
    std::copy(grid.mDims.begin(), grid.mDims.end(), head.begin() + 1);
    head[24] = 1;  // one coordinate line set, of one segment
    head[25] = 1;
    out.Integers("GRIDHEAD", head);
    out.Reals("COORD", grid.mCoord);
    out.Reals("ZCORN", grid.mZcorn);
    if (!grid.mActnum.empty())
        out.Integers("ACTNUM", {grid.mActnum.begin(), grid.mActnum.end()});
    out.Integers("ENDGRID", {});
    if (!grid.mNnc.empty()) {
        std::array<std::vector<std::int64_t>, 2> ends;
        for (std::size_t i = 0; i < grid.mNnc.size(); ++i)
            ends[i % 2].push_back(grid.mNnc[i] + 1);
        std::vector<std::int64_t> nnc(10, 0);
        nnc[0] = static_cast<std::int64_t>(ends[0].size());
        out.Integers("NNCHEAD", nnc);
        out.Integers("NNC1", ends[0]);
        out.Integers("NNC2", ends[1]);
    }
    out.Save(rPath);
    egr_write_init(rPath, grid);
}

}  // namespace meshioplusplus
