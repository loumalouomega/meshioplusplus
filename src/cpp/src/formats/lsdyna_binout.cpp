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
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <system_error>
#include <array>
#include <limits>
#include <optional>
#include <set>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/lsdyna_binout.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

// The LSDA layout follows lasso-python's lsda_py3 (BSD-3), itself LSTC's.
constexpr std::int64_t kLbCd = 2, kLbVariable = 4, kLbBegin = 5, kLbOffset = 7, kLbLink = 11;

[[noreturn]] void lb_fail(const std::string& rMessage) {
    throw ReadError("LS-DYNA binout: " + rMessage);
}

// Whether the N bytes at Pos lie inside a file of Size bytes. Pos and N come from the file,
// so the sum is never formed: it wraps for values near 2^64 and would pass the check.
bool lb_within(std::uint64_t Pos, std::uint64_t N, std::uint64_t Size) {
    return Pos <= Size && N <= Size - Pos;
}

// One LSDA file: its field sizes, byte order and bytes.
struct LbFile {
    detail::FileSource mSource;
    std::size_t mLength = 0, mOffset = 0, mCommand = 0, mType = 0, mStart = 0;
    bool mLittle = true;

    explicit LbFile(const std::string& rPath) : mSource(rPath) {
        const char* d = mSource.Data();
        if (!is_binout_head(d, mSource.Size()))
            lb_fail("'" + rPath + "' is not an LSDA (binout) file");
        const auto byte = [&](std::size_t I) { return static_cast<unsigned char>(d[I]); };
        mStart = byte(0);
        mLength = byte(1);
        mOffset = byte(2);
        mCommand = byte(3);
        mType = byte(4);
        mLittle = byte(5) == 1;
    }

    std::uint64_t UInt(std::size_t Pos, std::size_t N) const {
        if (!lb_within(Pos, N, mSource.Size()))
            lb_fail("a record runs past the end of the file");
        const auto* p = reinterpret_cast<const unsigned char*>(mSource.Data() + Pos);
        std::uint64_t v = 0;
        for (std::size_t i = 0; i < N; ++i)
            v |= static_cast<std::uint64_t>(p[mLittle ? i : N - 1 - i]) << (8 * i);
        return v;
    }
};

struct LbVar {
    std::int64_t mType = 0;
    std::uint64_t mOffset = 0, mLength = 0;
    const LbFile* mpFile = nullptr;
};

struct LbDir {
    std::map<std::string, std::unique_ptr<LbDir>> mDirs;
    std::map<std::string, LbVar> mVars;
};

// The symbol table of a binout and its continuation files (`%001`...).
class LbArchive {
public:
    explicit LbArchive(const std::string& rPath) {
        std::vector<std::string> paths{rPath};
        std::error_code ec;
        const fs::path path(rPath);
        const std::string stem = path.filename().string() + "%";
        std::vector<std::string> more;
        for (const auto& entry : fs::directory_iterator(
                 path.parent_path().empty() ? fs::path(".") : path.parent_path(), ec)) {
            const std::string name = entry.path().filename().string();
            if (name.size() > stem.size() && name.compare(0, stem.size(), stem) == 0 &&
                std::isdigit(static_cast<unsigned char>(name[stem.size()])))
                more.push_back(entry.path().string());
        }
        std::sort(more.begin(), more.end());
        paths.insert(paths.end(), more.begin(), more.end());
        for (const std::string& p : paths)
            mFiles.push_back(std::make_unique<LbFile>(p));
        for (const auto& f : mFiles)
            ReadSymbols(*f);
    }

    const LbDir* Dir(const std::vector<std::string>& rPath) const {
        const LbDir* d = &mRoot;
        for (const std::string& part : rPath) {
            const auto it = d->mDirs.find(part);
            if (it == d->mDirs.end())
                return nullptr;
            d = it->second.get();
        }
        return d;
    }

    const LbVar* Var(const std::vector<std::string>& rPath) const {
        if (rPath.empty())
            return nullptr;
        const LbDir* d = Dir(std::vector<std::string>(rPath.begin(), rPath.end() - 1));
        if (d == nullptr)
            return nullptr;
        const auto it = d->mVars.find(rPath.back());
        return it == d->mVars.end() ? nullptr : &it->second;
    }

    // A variable's values (a link's target's); rInteger says whether they
    // are integers, rNumeric whether they are numbers (1-byte types are text).
    std::vector<double> Values(const LbVar& rVar, bool& rInteger, bool& rNumeric) const {
        const LbVar* v = &rVar;
        for (int seen = 0; v->mType == kLbLink && seen < 16; ++seen) {
            const std::string target = Raw(*v);
            std::vector<std::string> parts;
            std::size_t a = 0;
            while (a <= target.size()) {
                const std::size_t b = target.find('/', a);
                const std::string part =
                    target.substr(a, b == std::string::npos ? std::string::npos : b - a);
                if (!part.empty())
                    parts.push_back(part);
                if (b == std::string::npos)
                    break;
                a = b + 1;
            }
            v = Var(parts);
            if (v == nullptr)
                lb_fail("a link points to '" + target + "', which is not a variable");
        }
        static const std::size_t kSize[] = {0, 1, 2, 4, 8, 1, 2, 4, 8, 4, 8, 1};
        const std::int64_t t = v->mType;
        if (t < 1 || t > 11)
            lb_fail("a variable has unknown type " + std::to_string(t));
        rInteger = t <= 8;
        rNumeric = kSize[t] > 1;
        const std::string raw = Raw(*v);
        const LbFile& f = *v->mpFile;
        const std::size_t n = kSize[t], count = raw.size() / n;
        std::vector<double> out(count);
        for (std::size_t i = 0; i < count; ++i) {
            std::uint64_t u = 0;
            for (std::size_t b = 0; b < n; ++b)
                u |= static_cast<std::uint64_t>(
                         static_cast<unsigned char>(raw[i * n + (f.mLittle ? b : n - 1 - b)]))
                     << (8 * b);
            switch (t) {
                case 1:
                    out[i] = static_cast<double>(static_cast<std::int8_t>(u));
                    break;
                case 2:
                    out[i] = static_cast<double>(static_cast<std::int16_t>(u));
                    break;
                case 3:
                    out[i] = static_cast<double>(static_cast<std::int32_t>(u));
                    break;
                case 4:
                    out[i] = static_cast<double>(static_cast<std::int64_t>(u));
                    break;
                case 9: {
                    float x = NAN;
                    const auto w = static_cast<std::uint32_t>(u);
                    std::memcpy(&x, &w, 4);
                    out[i] = static_cast<double>(x);
                    break;
                }
                case 10: {
                    double x = NAN;
                    std::memcpy(&x, &u, 8);
                    out[i] = x;
                    break;
                }
                default:  // unsigned
                    out[i] = static_cast<double>(u);
            }
        }
        return out;
    }

    /// The path a link variable points to (as stored), or empty when @p rVar is not a link.
    std::string LinkTarget(const LbVar& rVar) const {
        return rVar.mType == kLbLink ? Raw(rVar) : std::string();
    }

    LbDir mRoot;

private:
    std::string Raw(const LbVar& rVar) const {
        const LbFile& f = *rVar.mpFile;
        static const std::size_t kSize[] = {0, 1, 2, 4, 8, 1, 2, 4, 8, 4, 8, 1};
        const std::uint64_t file = f.mSource.Size();
        // Checked before the offset is summed below, which would wrap for a value near 2^64.
        if (rVar.mOffset > file)
            lb_fail("a variable's data runs past the end of the file");
        const std::uint64_t head = f.mLength + f.mCommand + f.mType;
        const auto name_len =
            static_cast<std::size_t>(f.UInt(static_cast<std::size_t>(rVar.mOffset + head), 1));
        const std::uint64_t pos = rVar.mOffset + head + 1 + name_len;
        const std::uint64_t width = kSize[std::clamp<std::int64_t>(rVar.mType, 0, 11)];
        if (pos > file || (width != 0 && rVar.mLength > (file - pos) / width))
            lb_fail("a variable's data runs past the end of the file");
        const std::size_t size = static_cast<std::size_t>(width * rVar.mLength);
        return std::string(f.mSource.Data() + static_cast<std::size_t>(pos), size);
    }

    void ReadSymbols(const LbFile& rF) {
        std::size_t pos = rF.mStart;
        const std::size_t lc = rF.mLength + rF.mCommand;
        if (rF.UInt(pos + rF.mLength, rF.mCommand) != static_cast<std::uint64_t>(kLbOffset))
            return;
        pos += lc;
        LbDir* cwd = &mRoot;
        std::vector<std::string> cwd_path;
        // The tables read so far: a table whose next-table offset names an earlier one (or
        // itself) would otherwise be read again, forever.
        std::unordered_set<std::uint64_t> tables;
        for (;;) {
            const std::uint64_t offset = rF.UInt(pos, rF.mOffset);
            if (offset == 0)
                return;
            // Checked before `pos` is used in sums below, which would wrap near 2^64.
            if (offset > rF.mSource.Size())
                lb_fail("a symbol table runs past the end of the file");
            if (!tables.insert(offset).second)
                lb_fail("the symbol tables loop back to the table at " + std::to_string(offset));
            pos = static_cast<std::size_t>(offset);
            if (rF.UInt(pos + rF.mLength, rF.mCommand) != static_cast<std::uint64_t>(kLbBegin))
                return;
            pos += lc;
            for (;;) {
                const std::uint64_t length = rF.UInt(pos, rF.mLength);
                const std::uint64_t cmd = rF.UInt(pos + rF.mLength, rF.mCommand);
                if (length < lc)
                    lb_fail("a symbol table record is shorter than its header");
                const std::uint64_t body = length - lc;
                pos += lc;
                if (cmd == static_cast<std::uint64_t>(kLbCd)) {
                    if (!lb_within(pos, body, rF.mSource.Size()))
                        lb_fail("a record runs past the end of the file");
                    Cd(cwd, cwd_path,
                       std::string(rF.mSource.Data() + pos, static_cast<std::size_t>(body)));
                    pos += static_cast<std::size_t>(body);
                } else if (cmd == static_cast<std::uint64_t>(kLbVariable)) {
                    const std::size_t tail = rF.mType + rF.mOffset + rF.mLength;
                    if (body < tail || !lb_within(pos, body, rF.mSource.Size()))
                        lb_fail("a variable record is malformed");
                    const std::size_t name_len = static_cast<std::size_t>(body) - tail;
                    const std::string name(rF.mSource.Data() + pos, name_len);
                    const std::size_t p = pos + name_len;
                    LbVar v;
                    v.mType = static_cast<std::int64_t>(rF.UInt(p, rF.mType));
                    v.mOffset = rF.UInt(p + rF.mType, rF.mOffset);
                    v.mLength = rF.UInt(p + rF.mType + rF.mOffset, rF.mLength);
                    v.mpFile = &rF;
                    cwd->mVars[name] = v;
                    pos += static_cast<std::size_t>(body);
                } else {  // the end of this table: the next table's offset follows
                    break;
                }
            }
        }
    }

    void Cd(LbDir*& rpCwd, std::vector<std::string>& rCwdPath, std::string Path) {
        if (!Path.empty() && Path[0] == '/') {
            rpCwd = &mRoot;
            rCwdPath.clear();
            Path.erase(0, 1);
        }
        std::size_t a = 0;
        while (a <= Path.size()) {
            const std::size_t b = Path.find('/', a);
            const std::string part =
                Path.substr(a, b == std::string::npos ? std::string::npos : b - a);
            if (part == "..") {
                if (!rCwdPath.empty())
                    rCwdPath.pop_back();
                rpCwd = &mRoot;
                for (const std::string& p : rCwdPath)
                    rpCwd = rpCwd->mDirs[p].get();
            } else if (!part.empty() && part != ".") {
                auto& child = rpCwd->mDirs[part];
                if (!child)
                    child = std::make_unique<LbDir>();
                rpCwd = child.get();
                rCwdPath.push_back(part);
            }
            if (b == std::string::npos)
                break;
            a = b + 1;
        }
    }

    std::vector<std::unique_ptr<LbFile>> mFiles;
};

// Whether a folder name is an output's: `d` and digits (`d000001`); `deforc`
// is a database.
bool lb_is_step(const std::string& rName) {
    if (rName.size() < 2 || rName[0] != 'd')
        return false;
    return std::all_of(rName.begin() + 1, rName.end(),
                       [](char C) { return std::isdigit(static_cast<unsigned char>(C)) != 0; });
}

std::vector<std::string> lb_steps(const LbArchive& rA, const std::vector<std::string>& rDb) {
    std::vector<std::string> out;
    if (const LbDir* d = rA.Dir(rDb))
        for (const auto& [name, child] : d->mDirs)
            if (lb_is_step(name))
                out.push_back(name);  // std::map: already in order
    return out;
}

// Every database with step folders, as its path: nodout, elout/beam...
void lb_walk(const LbDir& rDir, std::vector<std::string>& rPath,
             std::vector<std::vector<std::string>>& rOut) {
    bool steps = false;
    for (const auto& [name, child] : rDir.mDirs)
        steps = steps || lb_is_step(name);
    if (steps && !rPath.empty())
        rOut.push_back(rPath);
    for (const auto& [name, child] : rDir.mDirs) {
        if (lb_is_step(name) || name == "metadata")
            continue;
        rPath.push_back(name);
        lb_walk(*child, rPath, rOut);
        rPath.pop_back();
    }
}

std::optional<double> lb_time(const LbArchive& rA, std::vector<std::string> Path) {
    Path.emplace_back("time");
    const LbVar* v = rA.Var(Path);
    if (v == nullptr)
        return std::nullopt;
    bool integer = false, numeric = false;
    const auto values = rA.Values(*v, integer, numeric);
    if (values.empty())
        return std::nullopt;
    return values[0];
}

struct LbBinout {
    LbArchive mArchive;
    std::vector<std::vector<std::string>> mDatabases;
    std::vector<std::string> mMain;
    std::vector<std::string> mSteps;
    std::vector<double> mTimes;
    // the other databases' outputs: (times, folders) in time order
    std::vector<std::pair<std::vector<std::string>,
                          std::pair<std::vector<double>, std::vector<std::string>>>>
        mOthers;

    explicit LbBinout(const std::string& rPath) : mArchive((LbExists(rPath), rPath)) {
        std::vector<std::string> path;
        lb_walk(mArchive.mRoot, path, mDatabases);
        if (mDatabases.empty())
            lb_fail("the file holds no database with outputs");
        const std::vector<std::string> nodout{"nodout"};
        mMain = std::find(mDatabases.begin(), mDatabases.end(), nodout) != mDatabases.end()
                    ? nodout
                    : mDatabases.front();
        mSteps = lb_steps(mArchive, mMain);
        for (const std::string& s : mSteps) {
            std::vector<std::string> p = mMain;
            p.push_back(s);
            mTimes.push_back(lb_time(mArchive, p).value_or(0.0));
        }
        for (const auto& db : mDatabases) {
            if (db == mMain)
                continue;
            std::vector<std::pair<double, std::string>> pairs;
            for (const std::string& s : lb_steps(mArchive, db)) {
                std::vector<std::string> p = db;
                p.push_back(s);
                if (const auto t = lb_time(mArchive, p))
                    pairs.emplace_back(*t, s);
            }
            std::sort(pairs.begin(), pairs.end());
            std::vector<double> times;
            std::vector<std::string> folders;
            for (const auto& [t, s] : pairs) {
                times.push_back(t);
                folders.push_back(s);
            }
            mOthers.push_back({db, {std::move(times), std::move(folders)}});
        }
    }

    static bool LbExists(const std::string& rPath) {
        std::error_code ec;
        if (!fs::is_regular_file(rPath, ec))
            lb_fail("'" + rPath + "' does not exist");
        return true;
    }
};

NDArray lb_array(const std::vector<double>& rV, bool Integer) {
    if (Integer) {
        NDArray a(DType::Int64, {rV.size()});
        for (std::size_t i = 0; i < rV.size(); ++i) {
            // The cast is undefined outside [-2^63, 2^63); NaN fails this test too.
            if (!(rV[i] >= -9223372036854775808.0 && rV[i] < 9223372036854775808.0))
                lb_fail("an integer array holds a value outside the 64-bit range");
            a.As<std::int64_t>()[i] = static_cast<std::int64_t>(rV[i]);
        }
        return a;
    }
    NDArray a(DType::Float64, {rV.size()});
    std::copy(rV.begin(), rV.end(), a.As<double>());
    return a;
}

std::string lb_join(const std::vector<std::string>& rPath) {
    std::string out;
    for (const std::string& p : rPath)
        out += (out.empty() ? "" : "/") + p;
    return out;
}

// The index of the last of Times (sorted) not after Time, their float32
// roundings compared (a binout writes times in single precision); npos if none.
std::size_t lb_latest(const std::vector<double>& rTimes, double Time) {
    const float t = static_cast<float>(Time);
    std::size_t k = 0;
    while (k < rTimes.size() && static_cast<float>(rTimes[k]) <= t)
        ++k;
    return k == 0 ? static_cast<std::size_t>(-1) : k - 1;
}

// A database's metadata text (titles, dates: 1-byte integers) as `<prefix>@<name>`, bytes.
void lb_metadata_text(Mesh& rMesh, const LbArchive& rA, const std::vector<std::string>& rDb,
                      const std::string& rPrefix, const ReadOptions& rOpts) {
    std::vector<std::string> meta = rDb;
    meta.emplace_back("metadata");
    const LbDir* d = rA.Dir(meta);
    if (d == nullptr)
        return;
    for (const auto& [name, var] : d->mVars) {
        bool integer = false, numeric = false;
        const std::string key = rPrefix + "@" + name;
        if (name == "ids" || !rOpts.WantsArray(key))
            continue;
        const auto v = rA.Values(var, integer, numeric);
        if (numeric || !integer)
            continue;
        NDArray a(DType::UInt8, {v.size()});
        for (std::size_t i = 0; i < v.size(); ++i)
            a.As<std::uint8_t>()[i] = static_cast<std::uint8_t>(static_cast<std::int64_t>(v[i]));
        rMesh.AddFieldData(key, std::move(a));
    }
}

// A step folder's links as `<prefix>@link=<variable>`, the path each points to (bytes). The
// variable itself reads as its target's values; the marker lets a writer link it again.
void lb_links(Mesh& rMesh, const LbArchive& rA, const LbDir& rFolder, const std::string& rPrefix,
              const ReadOptions& rOpts) {
    for (const auto& [name, var] : rFolder.mVars) {
        const std::string target = rA.LinkTarget(var);
        const std::string key = rPrefix + "@link=" + name;
        if (target.empty() || !rOpts.WantsArray(key))
            continue;
        NDArray a(DType::UInt8, {target.size()});
        for (std::size_t i = 0; i < target.size(); ++i)
            a.As<std::uint8_t>()[i] = static_cast<std::uint8_t>(target[i]);
        rMesh.AddFieldData(key, std::move(a));
    }
}

void lb_field_data(Mesh& rMesh, const LbArchive& rA, const std::vector<std::string>& rDb,
                   const std::string& rStep, const ReadOptions& rOpts, const double* pTime) {
    const std::string prefix = "binout:" + lb_join(rDb) + ":";
    if (pTime != nullptr && rOpts.WantsArray(prefix + "time")) {
        NDArray a(DType::Float64, {1});
        a.As<double>()[0] = *pTime;
        rMesh.AddFieldData(prefix + "time", std::move(a));
    }
    std::vector<std::string> meta = rDb;
    meta.emplace_back("metadata");
    meta.emplace_back("ids");
    if (const LbVar* ids = rA.Var(meta)) {
        bool integer = false, numeric = false;
        const auto v = rA.Values(*ids, integer, numeric);
        if (numeric && rOpts.WantsArray(prefix + "ids"))
            rMesh.AddFieldData(prefix + "ids", lb_array(v, true));
    }
    lb_metadata_text(rMesh, rA, rDb, prefix, rOpts);
    std::vector<std::string> folder = rDb;
    folder.push_back(rStep);
    const LbDir* d = rA.Dir(folder);
    if (d == nullptr)
        return;
    lb_links(rMesh, rA, *d, prefix, rOpts);
    for (const auto& [name, var] : d->mVars) {
        if (name == "time" || !rOpts.WantsArray(prefix + name))
            continue;
        bool integer = false, numeric = false;
        const auto v = rA.Values(var, integer, numeric);
        if (numeric)
            rMesh.AddFieldData(prefix + name, lb_array(v, integer));
    }
}

}  // namespace

bool is_binout_filename(const std::string& rPath) {
    std::string name = fs::path(rPath).filename().string();
    for (char& c : name)
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (name.compare(0, 6, "binout") != 0)
        return false;
    return std::all_of(name.begin() + 6, name.end(),
                       [](char C) { return std::isdigit(static_cast<unsigned char>(C)) != 0; });
}

bool is_binout_head(const char* pHead, std::size_t Size) {
    if (Size < 8)
        return false;
    const auto b = [&](std::size_t I) { return static_cast<unsigned char>(pHead[I]); };
    const std::size_t size = b(0), lsize = b(1), osize = b(2);
    if (size < 8 || (lsize != 4 && lsize != 8) || (osize != 4 && osize != 8))
        return false;
    if (b(3) != 1 || b(4) != 1 || b(5) > 1)
        return false;
    if (Size < size + lsize + 1)
        return true;
    return b(size + lsize) == kLbOffset;
}

Mesh read_lsdyna_binout(const std::string& rPath, const ReadOptions& rOpts) {
    const LbBinout b(rPath);
    const LbArchive& a = b.mArchive;
    const std::size_t index = rOpts.ResolveTimeStep(b.mSteps.size());
    const std::string& step = b.mSteps[index];
    const double time = b.mTimes[index];
    std::vector<std::string> folder = b.mMain;
    folder.push_back(step);
    const LbDir* d = a.Dir(folder);
    const bool nodout = b.mMain == std::vector<std::string>{"nodout"};

    Mesh mesh;
    std::vector<double> ids;
    std::size_t n = 0;
    if (nodout) {
        if (const LbVar* v = a.Var({"nodout", "metadata", "ids"})) {
            bool integer = false, numeric = false;
            ids = a.Values(*v, integer, numeric);
        }
        n = ids.size();
    }
    NDArray points(DType::Float64, {n, 3});
    std::fill(points.As<double>(), points.As<double>() + points.Size(),
              std::numeric_limits<double>::quiet_NaN());
    static const char* kCoords[] = {"x_coordinate", "y_coordinate", "z_coordinate"};
    if (nodout && d != nullptr) {
        bool all = n > 0;
        for (const char* c : kCoords)
            all = all && d->mVars.count(c) != 0;
        if (all)
            for (std::size_t c = 0; c < 3; ++c) {
                bool integer = false, numeric = false;
                const auto v = a.Values(d->mVars.at(kCoords[c]), integer, numeric);
                for (std::size_t i = 0; i < n && i < v.size(); ++i)
                    points.As<double>()[3 * i + c] = v[i];
            }
    }
    mesh.AssignPoints(std::move(points));
    NDArray conn(DType::Int64, {n, 1});
    for (std::size_t i = 0; i < n; ++i)
        conn.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    mesh.AddCellBlock("vertex", std::move(conn));
    {
        NDArray t(DType::Float64, {1});
        t.As<double>()[0] = time;
        mesh.AddFieldData(kSequenceTimeKey, std::move(t));
    }
    if (nodout && !ids.empty())
        mesh.AddPointData("lsdyna:nid", lb_array(ids, true));
    if (rOpts.mPointsOnly)
        return mesh;

    if (nodout && d != nullptr) {
        // nodout's per-node variables: (point data name, its x, y, z variables)
        static const std::pair<const char*, std::array<const char*, 3>> kVectors[] = {
            {"displacement", {"x_displacement", "y_displacement", "z_displacement"}},
            {"rotation", {"rx_displacement", "ry_displacement", "rz_displacement"}},
            {"velocity", {"x_velocity", "y_velocity", "z_velocity"}},
            {"rotational_velocity", {"rx_velocity", "ry_velocity", "rz_velocity"}},
            {"acceleration", {"x_acceleration", "y_acceleration", "z_acceleration"}},
            {"rotational_acceleration", {"rx_acceleration", "ry_acceleration", "rz_acceleration"}},
        };
        std::vector<std::string> used{"x_coordinate", "y_coordinate", "z_coordinate", "time"};
        for (const auto& [name, parts] : kVectors) {
            bool all = true;
            for (const char* p : parts)
                all = all && d->mVars.count(p) != 0;
            if (!all)
                continue;
            used.insert(used.end(), parts.begin(), parts.end());
            if (!rOpts.WantsArray(name))
                continue;
            NDArray arr(DType::Float64, {n, 3});
            std::fill(arr.As<double>(), arr.As<double>() + arr.Size(),
                      std::numeric_limits<double>::quiet_NaN());
            for (std::size_t c = 0; c < 3; ++c) {
                bool integer = false, numeric = false;
                const auto v = a.Values(d->mVars.at(parts[c]), integer, numeric);
                for (std::size_t i = 0; i < n && i < v.size(); ++i)
                    arr.As<double>()[3 * i + c] = v[i];
            }
            mesh.AddPointData(name, std::move(arr));
        }
        for (const auto& [name, var] : d->mVars) {
            if (std::find(used.begin(), used.end(), name) != used.end())
                continue;
            bool integer = false, numeric = false;
            const auto v = a.Values(var, integer, numeric);
            if (!numeric)
                continue;
            if (v.size() == n && n > 1) {
                if (rOpts.WantsArray(name))
                    mesh.AddPointData(name, lb_array(v, false));
            } else if (rOpts.WantsArray("binout:nodout:" + name)) {
                mesh.AddFieldData("binout:nodout:" + name, lb_array(v, integer));
            }
        }
        lb_metadata_text(mesh, a, b.mMain, "binout:nodout:", rOpts);
        lb_links(mesh, a, *d, "binout:nodout:", rOpts);
    } else {
        lb_field_data(mesh, a, b.mMain, step, rOpts, nullptr);
    }
    // every other database's latest output at or before this time
    for (const auto& [db, entry] : b.mOthers) {
        const auto& [times, folders] = entry;
        const std::size_t k = lb_latest(times, time);
        if (k != static_cast<std::size_t>(-1))
            lb_field_data(mesh, a, db, folders[k], rOpts, &times[k]);
    }
    return mesh;
}

std::vector<double> lsdyna_binout_time_values(const std::string& rPath) {
    return LbBinout(rPath).mTimes;
}

MeshMetadata read_lsdyna_binout_metadata(const std::string& rPath, const ReadOptions& rOpts) {
    ReadOptions options = rOpts;
    options.mPointsOnly = true;
    options.mTimeStep = 0;
    MeshMetadata meta = metadata_from_mesh(read_lsdyna_binout(rPath, options));
    meta.mFellBackToFullRead = true;
    meta.mFormat = "lsdyna_binout";
    meta.mTimeValues = lsdyna_binout_time_values(rPath);
    return meta;
}

// ---------------------------------------------------------------------------------------
// The writer: one little-endian LSDA file with 8-byte lengths and offsets. The twin of
// lsdyna_binout/_write.py, which writes the same bytes.
// ---------------------------------------------------------------------------------------

namespace {

constexpr std::int32_t kLbwCd = 2, kLbwData = 3, kLbwVariable = 4, kLbwBegin = 5, kLbwEnd = 6,
                       kLbwOffset = 7;
constexpr std::uint8_t kLbwInt8 = 1, kLbwInt32 = 3, kLbwFloat32 = 9, kLbwLink = 11;

[[noreturn]] void lbw_fail(const std::string& rMessage) {
    throw WriteError("LS-DYNA binout: " + rMessage);
}

/// A double as the file's single precision, rounded like numpy's cast (an overflow is an
/// infinity).
float lbw_float(double V) {
    if (std::isnan(V))
        return std::numeric_limits<float>::quiet_NaN();
    if (std::fabs(V) >= 3.4028235677973366e38)
        return V < 0 ? -std::numeric_limits<float>::infinity()
                     : std::numeric_limits<float>::infinity();
    return static_cast<float>(V);
}

void lbw_put(std::string& rOut, std::uint64_t V, std::size_t N) {
    for (std::size_t i = 0; i < N; ++i)
        rOut.push_back(static_cast<char>((V >> (8 * i)) & 0xffu));
}

/// One variable's values: floats or integers, never both.
struct LbwArray {
    std::string mName;
    bool mFloat = false;
    std::vector<double> mReals;
    std::vector<std::int64_t> mInts;
    bool mText = false;  // mInts are bytes: 1-byte integers, as LS-DYNA writes titles and dates
    std::string mLink;   // non-empty: a link to this path instead of values
};

/// A `binout:<database>:@<name>` item as a metadata text variable.
LbwArray lbw_text(const std::string& rName, const NDArray& rData) {
    LbwArray a;
    a.mName = rName;
    a.mText = true;
    const detail::Int64View v(rData);
    a.mInts.assign(v.Data(), v.Data() + rData.Size());
    for (const std::int64_t b : a.mInts)
        if (b < -128 || b > 255)
            lbw_fail("the text '" + rName + "' holds a value that is not a byte");
    return a;
}

LbwArray lbw_array(const std::string& rName, const NDArray& rData) {
    LbwArray a;
    a.mName = rName;
    a.mFloat = detail::is_float_dtype(rData.Dtype());
    if (a.mFloat) {
        const detail::DoubleView v(rData);
        a.mReals.assign(v.Data(), v.Data() + rData.Size());
    } else {
        const detail::Int64View v(rData);
        a.mInts.assign(v.Data(), v.Data() + rData.Size());
    }
    return a;
}

LbwArray lbw_column(const std::string& rName, const double* pValues, std::size_t N,
                    std::size_t Stride) {
    LbwArray a;
    a.mName = rName;
    a.mFloat = true;
    a.mReals.resize(N);
    for (std::size_t i = 0; i < N; ++i)
        a.mReals[i] = pValues[i * Stride];
    return a;
}

void lbw_check_name(const std::string& rName, const char* pWhat) {
    bool ascii = true;
    for (const char c : rName)
        ascii = ascii && static_cast<unsigned char>(c) < 0x80;
    if (rName.empty() || rName.size() > 255 || rName.find('/') != std::string::npos || !ascii)
        lbw_fail(std::string(pWhat) + " '" + rName + "' is not a name a binout can hold");
}

/// The bytes of one DATA record of a variable.
std::size_t lbw_record_size(const LbwArray& rArray) {
    if (!rArray.mLink.empty())
        return 8 + 1 + 1 + 1 + rArray.mName.size() + rArray.mLink.size();
    const std::size_t count = rArray.mFloat ? rArray.mReals.size() : rArray.mInts.size();
    return 8 + 1 + 1 + 1 + rArray.mName.size() + count * (rArray.mText ? 1 : 4);
}

/// DATA records as they are added, and the entries of the symbol table.
class LbwLsda {
public:
    /// @p WordSize: the bytes of every length and offset (4 or 8); @p BigEndian the byte order.
    LbwLsda(int WordSize = 8, bool BigEndian = false)
        : mWord(static_cast<std::size_t>(WordSize)), mBig(BigEndian) {
        const unsigned char header[8] = {8,
                                         static_cast<unsigned char>(WordSize),
                                         static_cast<unsigned char>(WordSize),
                                         1,
                                         1,
                                         static_cast<unsigned char>(BigEndian ? 0 : 1),
                                         0,
                                         0};
        mData.assign(reinterpret_cast<const char*>(header), 8);
        Put(mData, mWord + 1 + mWord, mWord);
        Put(mData, static_cast<std::uint64_t>(kLbwOffset), 1);
        Put(mData, 0, mWord);
    }

    void Var(const std::string& rDir, const LbwArray& rArray) {
        const std::string what = "'" + rDir + "/" + rArray.mName + "'";
        std::string raw;
        std::size_t count = 0;
        std::uint8_t code = 0;
        if (!rArray.mLink.empty()) {
            code = kLbwLink;
            count = rArray.mLink.size();
            raw = rArray.mLink;
        } else if (rArray.mText) {
            code = kLbwInt8;
            count = rArray.mInts.size();
            for (const std::int64_t v : rArray.mInts)
                Put(raw, static_cast<std::uint8_t>(v & 0xff), 1);
        } else if (rArray.mFloat) {
            code = kLbwFloat32;
            count = rArray.mReals.size();
            for (const double v : rArray.mReals) {
                const float f = lbw_float(v);
                std::uint32_t bits = 0;
                std::memcpy(&bits, &f, 4);
                Put(raw, bits, 4);
            }
        } else {
            code = kLbwInt32;
            count = rArray.mInts.size();
            for (const std::int64_t v : rArray.mInts) {
                if (v < -2147483648LL || v > 2147483647LL)
                    lbw_fail(what + " holds an integer outside the 32-bit range");
                Put(raw, static_cast<std::uint32_t>(static_cast<std::int32_t>(v)), 4);
            }
        }
        const std::size_t offset = mData.size();
        Put(mData, mWord + 1 + 1 + 1 + rArray.mName.size() + raw.size(), mWord);
        Put(mData, kLbwData, 1);
        Put(mData, code, 1);
        Put(mData, rArray.mName.size(), 1);
        mData += rArray.mName;
        mData += raw;
        mEntries.push_back({rDir, rArray.mName, code, offset, count});
    }

    std::size_t DataSize() const { return mData.size(); }

    /// Whether the variable @p rName was written into the folder @p rDir.
    bool Has(const std::string& rDir, const std::string& rName) const {
        return std::any_of(mEntries.begin(), mEntries.end(),
                           [&](const Entry& E) { return E.mDir == rDir && E.mName == rName; });
    }

    std::string Finish() const {
        std::string out = mData;
        const std::uint64_t table = out.size();
        if (mWord == 4 && table > 0xffffffffull)
            lbw_fail("the file is too large for 4-byte offsets");
        std::string at;
        Put(at, table, mWord);
        out.replace(8 + mWord + 1, mWord, at);
        Put(out, mWord + 1, mWord);
        Put(out, kLbwBegin, 1);
        std::string cwd;
        for (const Entry& e : mEntries) {
            if (e.mDir != cwd) {
                Put(out, mWord + 1 + e.mDir.size(), mWord);
                Put(out, kLbwCd, 1);
                out += e.mDir;
                cwd = e.mDir;
            }
            Put(out, mWord + 1 + e.mName.size() + 1 + mWord + mWord, mWord);
            Put(out, kLbwVariable, 1);
            out += e.mName;
            Put(out, e.mCode, 1);
            Put(out, e.mOffset, mWord);
            Put(out, e.mCount, mWord);
        }
        Put(out, mWord + 1 + mWord, mWord);
        Put(out, kLbwEnd, 1);
        Put(out, 0, mWord);
        return out;
    }

private:
    struct Entry {
        std::string mDir, mName;
        std::uint8_t mCode;
        std::size_t mOffset, mCount;
    };

    void Put(std::string& rOut, std::uint64_t V, std::size_t N) const {
        if (!mBig) {
            lbw_put(rOut, V, N);
            return;
        }
        for (std::size_t i = N; i-- > 0;)
            rOut.push_back(static_cast<char>((V >> (8 * i)) & 0xffu));
    }

    std::size_t mWord;
    bool mBig;
    std::string mData;
    std::vector<Entry> mEntries;
};

/// One database's variables of one step.
struct LbwOutput {
    double mTime = 0.0;
    std::vector<LbwArray> mVars;
    std::vector<LbwArray> mText;                // the database's metadata text (title, date ...)
    std::map<std::string, std::string> mLinks;  // variable -> the path it is a link to
    std::optional<std::vector<std::int64_t>> mIds;

    std::vector<std::pair<std::string, bool>> Layout() const {
        std::vector<std::pair<std::string, bool>> out;
        out.reserve(mVars.size());
        for (const LbwArray& a : mVars)
            out.emplace_back(a.mName, a.mFloat);
        return out;
    }
};

using LbwSignature = std::size_t;

const std::pair<const char*, std::array<const char*, 3>> kLbwVectors[] = {
    {"displacement", {"x_displacement", "y_displacement", "z_displacement"}},
    {"rotation", {"rx_displacement", "ry_displacement", "rz_displacement"}},
    {"velocity", {"x_velocity", "y_velocity", "z_velocity"}},
    {"rotational_velocity", {"rx_velocity", "ry_velocity", "rz_velocity"}},
    {"acceleration", {"x_acceleration", "y_acceleration", "z_acceleration"}},
    {"rotational_acceleration", {"rx_acceleration", "ry_acceleration", "rz_acceleration"}},
};
const char* const kLbwCoordinates[3] = {"x_coordinate", "y_coordinate", "z_coordinate"};

bool lbw_is_step_name(const std::string& rName) {
    return rName.size() > 1 && rName[0] == 'd' &&
           std::all_of(rName.begin() + 1, rName.end(), [](char C) { return C >= '0' && C <= '9'; });
}

std::vector<std::string> lbw_split(const std::string& rText, char Sep) {
    std::vector<std::string> parts;
    std::size_t start = 0;
    for (;;) {
        const std::size_t at = rText.find(Sep, start);
        parts.push_back(rText.substr(start, at == std::string::npos ? at : at - start));
        if (at == std::string::npos)
            return parts;
        start = at + 1;
    }
}

/// One step of the mesh, as the file holds it.
class LbwStep {
public:
    LbwStep(const Mesh& rMesh, double Time) : mTime(static_cast<double>(lbw_float(Time))) {
        mNpoints = rMesh.NumPoints();
        std::map<std::string, std::map<std::string, std::pair<std::string, const NDArray*>>> fields;
        for (const std::string& name : rMesh.FieldDataNames()) {
            if (name == kSequenceTimeKey)
                continue;
            const std::vector<std::string> parts = lbw_split(name, ':');
            if (parts[0] != "binout" || parts.size() < 3) {
                mDropped.insert(name);
                continue;
            }
            std::string database = parts[1];
            for (std::size_t i = 2; i + 1 < parts.size(); ++i)
                database += ":" + parts[i];
            fields[database][parts.back()] = {name, &rMesh.FieldData(name)};
        }
        std::set<std::string> used;
        if (mNpoints > 0)
            mNodout = Nodout(rMesh, used, fields["nodout"]);
        for (const auto& [database, items] : fields)
            Database(database, items);
        for (const std::string& name : rMesh.PointDataNames())
            if (used.count(name) == 0)
                mDropped.insert(name);
        for (const std::string& name : rMesh.CellDataNames())
            mDropped.insert(name);
    }

    double mTime = 0.0;
    std::size_t mNpoints = 0;
    std::optional<LbwOutput> mNodout;
    std::map<std::string, LbwOutput> mDatabases;
    std::set<std::string> mDropped;

private:
    /// `@<name>`: a metadata text variable; false when it was dropped.
    bool Text(LbwOutput& rOut, const std::string& rVariable,
              const std::pair<std::string, const NDArray*>& rItem) {
        const std::string name = rVariable.substr(1);
        if (name.starts_with("link=")) {  // `@link=<variable>`: the path the variable links to
            lbw_check_name(name.substr(5), "linked variable");
            if (detail::is_float_dtype(rItem.second->Dtype())) {
                mDropped.insert(rItem.first);
                return false;
            }
            const detail::Int64View v(*rItem.second);
            std::string target;
            for (std::size_t i = 0; i < rItem.second->Size(); ++i)
                target.push_back(static_cast<char>(v.Data()[i]));
            if (target.empty() || target[0] != '/')
                lbw_fail("the link '" + rItem.first + "' must hold an absolute path");
            rOut.mLinks[name.substr(5)] = target;
            return true;
        }
        lbw_check_name(name, "text variable");
        if (name == "ids" || detail::is_float_dtype(rItem.second->Dtype())) {
            mDropped.insert(rItem.first);
            return false;
        }
        rOut.mText.push_back(lbw_text(name, *rItem.second));
        return true;
    }

    LbwOutput Nodout(const Mesh& rMesh, std::set<std::string>& rUsed,
                     const std::map<std::string, std::pair<std::string, const NDArray*>>& rItems) {
        const std::size_t n = mNpoints;
        const std::size_t dim = rMesh.PointDim();
        const detail::DoubleView pts(rMesh.Points());
        std::vector<double> points(n * 3, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = 0; k < 3 && k < dim; ++k)
                points[3 * i + k] = pts.Data()[i * dim + k];
        LbwOutput out;
        out.mTime = mTime;
        for (std::size_t k = 0; k < 3; ++k)
            out.mVars.push_back(lbw_column(kLbwCoordinates[k], points.data() + k, n, 3));
        for (const auto& [name, parts] : kLbwVectors) {
            if (!rMesh.HasPointData(name))
                continue;
            rUsed.insert(name);
            const NDArray& a = rMesh.PointData(name);
            if (a.Size() != 3 * n) {
                mDropped.insert(name);
                continue;
            }
            const detail::DoubleView v(a);
            for (std::size_t k = 0; k < 3; ++k)
                out.mVars.push_back(lbw_column(parts[k], v.Data() + k, n, 3));
        }
        std::vector<std::int64_t> ids(n);
        rUsed.insert("lsdyna:nid");
        if (rMesh.HasPointData("lsdyna:nid")) {
            const NDArray& a = rMesh.PointData("lsdyna:nid");
            if (a.Size() != n || detail::is_float_dtype(a.Dtype()))
                lbw_fail("'lsdyna:nid' must hold one integer per point");
            const detail::Int64View v(a);
            ids.assign(v.Data(), v.Data() + n);
        } else {
            for (std::size_t i = 0; i < n; ++i)
                ids[i] = static_cast<std::int64_t>(i + 1);
        }
        const auto has_variable = [&](const std::string& rName) {
            return std::any_of(out.mVars.begin(), out.mVars.end(),
                               [&](const LbwArray& A) { return A.mName == rName; });
        };
        for (const std::string& name : rMesh.PointDataNames()) {
            const NDArray& a = rMesh.PointData(name);
            if (rUsed.count(name) != 0)
                continue;
            bool vector_name = false;
            for (const auto& [vname, parts] : kLbwVectors)
                vector_name = vector_name || name == vname;
            if (vector_name)
                continue;
            if (a.Size() != n || a.Shape().size() != 1 || n < 2)
                continue;
            lbw_check_name(name, "point data");
            if (name == "time" || has_variable(name))
                lbw_fail("point data '" + name + "' is a variable of nodout of its own");
            rUsed.insert(name);
            out.mVars.push_back(lbw_array(name, a));
        }
        for (const auto& [variable, item] : rItems) {
            if (variable[0] == '@') {
                Text(out, variable, item);
                continue;
            }
            lbw_check_name(variable, "variable");
            if (variable == "time" || variable == "ids") {
                mDropped.insert(item.first);
                continue;
            }
            if (has_variable(variable))
                lbw_fail("'" + item.first + "' repeats a variable of nodout");
            out.mVars.push_back(lbw_array(variable, *item.second));
        }
        out.mIds = std::move(ids);
        return out;
    }

    void Database(const std::string& rDatabase,
                  const std::map<std::string, std::pair<std::string, const NDArray*>>& rItems) {
        if (rDatabase == "nodout") {
            if (!mNodout)  // no points: nodout is not a database of its own
                for (const auto& [variable, item] : rItems)
                    mDropped.insert(item.first);
            return;
        }
        for (const std::string& part : lbw_split(rDatabase, '/')) {
            lbw_check_name(part, "database");
            if (lbw_is_step_name(part) || part == "metadata")
                lbw_fail("'" + rDatabase + "' is not a name a database can have");
        }
        LbwOutput out;
        out.mTime = mTime;
        for (const auto& [variable, item] : rItems) {
            if (variable[0] == '@') {
                Text(out, variable, item);
                continue;
            }
            lbw_check_name(variable, "variable");
            const NDArray& a = *item.second;
            if (variable == "time") {
                if (a.Size() > 0)
                    out.mTime = static_cast<double>(lbw_float(detail::DoubleView(a).Data()[0]));
                continue;
            }
            if (variable == "ids") {
                if (detail::is_float_dtype(a.Dtype())) {
                    mDropped.insert(item.first);
                } else {
                    const detail::Int64View v(a);
                    out.mIds = std::vector<std::int64_t>(v.Data(), v.Data() + a.Size());
                }
                continue;
            }
            out.mVars.push_back(lbw_array(variable, a));
        }
        mDatabases[rDatabase] = std::move(out);
    }
};

/// The whole file: every step added so far.
class LbwArchive {
public:
    /// @p SplitSize: the data bytes after which a new continuation file starts (0: one file).
    explicit LbwArchive(const LsdynaBinoutWriteOptions& rOptions = {})
        : mSplit(rOptions.mSplitSize), mWord(rOptions.mWordSize), mBig(rOptions.mBigEndian) {
        if (mWord != 4 && mWord != 8)
            lbw_fail("the word size must be 4 or 8");
        mFiles.emplace_back(mWord, mBig);
    }

    void Add(const LbwStep& rStep) {
        const std::size_t index = mSteps;
        if (mSteps == 0) {
            mNpoints = rStep.mNpoints;
            if (rStep.mNodout)
                mNodoutLayout = rStep.mNodout->Layout();
        } else if (rStep.mNpoints != mNpoints) {
            lbw_fail("series: step " + std::to_string(index) + " has " +
                     std::to_string(rStep.mNpoints) + " points, the first " +
                     std::to_string(mNpoints) +
                     "; a binout holds one set of nodes -- write one file per step with "
                     "'{step}'");
        }
        if (rStep.mNodout)
            Nodout(*rStep.mNodout, index);
        for (const auto& [database, out] : rStep.mDatabases)
            Output(database, out, index);
        ++mSteps;
    }

    std::size_t Steps() const { return mSteps; }

    /// The files: the binout, then its `%001`... continuations.
    std::vector<std::string> Finish() const {
        if (mCounts.empty())
            lbw_fail("the mesh holds no database: no points and no binout:* field data");
        // A link whose target is not in the file could not be read back.
        for (const std::string& target : mLinkTargets) {
            const std::size_t slash = target.rfind('/');
            const std::string dir = target.substr(0, slash == 0 ? 1 : slash);
            const std::string name = target.substr(slash + 1);
            const bool found = std::any_of(mFiles.begin(), mFiles.end(),
                                           [&](const LbwLsda& F) { return F.Has(dir, name); });
            if (!found)
                lbw_fail("a link points to '" + target + "', which is not a variable of the file");
        }
        std::vector<std::string> files;
        files.reserve(mFiles.size());
        for (const LbwLsda& f : mFiles)
            files.push_back(f.Finish());
        return files;
    }

private:
    void Nodout(const LbwOutput& rOut, std::size_t Index) {
        if (mSteps == 0) {
            // NOLINTNEXTLINE(bugprone-unchecked-optional-access): an output of nodes has them
            mIds = *rOut.mIds;
            LbwArray ids;
            ids.mName = "ids";
            ids.mInts = mIds;
            mFiles.back().Var("/nodout/metadata", ids);
            for (const LbwArray& t : rOut.mText)
                mFiles.back().Var("/nodout/metadata", t);
            // NOLINTNEXTLINE(bugprone-unchecked-optional-access): an output of nodes has them
        } else if (rOut.Layout() != mNodoutLayout || *rOut.mIds != mIds) {
            lbw_fail("series: step " + std::to_string(Index) +
                     "'s nodes or variables differ from the first step's; a binout holds one "
                     "set of them");
        }
        Folder("nodout", rOut);
    }

    void Output(const std::string& rDatabase, const LbwOutput& rOut, std::size_t Index) {
        const auto layout = rOut.Layout();
        const auto it = mDbLayout.find(rDatabase);
        if (it == mDbLayout.end()) {
            mDbLayout[rDatabase] = layout;
            if (rOut.mIds) {
                LbwArray ids;
                ids.mName = "ids";
                ids.mInts = *rOut.mIds;
                mFiles.back().Var("/" + rDatabase + "/metadata", ids);
            }
            for (const LbwArray& t : rOut.mText)
                mFiles.back().Var("/" + rDatabase + "/metadata", t);
        } else if (layout != it->second) {
            lbw_fail("series: step " + std::to_string(Index) + "'s variables of '" + rDatabase +
                     "' differ from its first output's");
        }
        // An output is new when its time moved: the reader carries the latest.
        const auto last = mLast.find(rDatabase);
        if (last != mLast.end() && last->second == rOut.mTime)
            return;
        Folder(rDatabase, rOut);
    }

    void Folder(const std::string& rDatabase, const LbwOutput& rOut) {
        const std::size_t count = ++mCounts[rDatabase];
        mLast[rDatabase] = rOut.mTime;
        std::string number = std::to_string(count);
        number.insert(0, number.size() < 6 ? 6 - number.size() : 0, '0');
        const std::string dir = "/" + rDatabase + "/d" + number;
        LbwArray time;
        time.mName = "time";
        time.mFloat = true;
        time.mReals = {rOut.mTime};
        // A folder stays whole in one file: a new file starts when it would pass the split.
        if (mSplit > 0 && mFolders > 0) {
            std::size_t bytes = lbw_record_size(time);
            for (const LbwArray& a : rOut.mVars)
                bytes += lbw_record_size(a);
            if (mFiles.back().DataSize() + bytes > mSplit) {
                mFiles.emplace_back(mWord, mBig);
                mFolders = 0;
            }
        }
        ++mFolders;
        mFiles.back().Var(dir, time);
        for (const LbwArray& a : rOut.mVars) {
            const auto link = rOut.mLinks.find(a.mName);
            if (link == rOut.mLinks.end()) {
                mFiles.back().Var(dir, a);
                continue;
            }
            LbwArray linked = a;
            linked.mLink = link->second;
            mFiles.back().Var(dir, linked);
            mLinkTargets.push_back(link->second);
        }
    }

    std::vector<LbwLsda> mFiles;
    std::vector<std::string> mLinkTargets;  // every link written, to check it resolves
    std::size_t mSplit = 0;
    int mWord = 8;
    bool mBig = false;
    std::size_t mFolders = 0;  // folders in the current file
    std::vector<std::pair<std::string, bool>> mNodoutLayout;
    std::map<std::string, std::vector<std::pair<std::string, bool>>> mDbLayout;
    std::map<std::string, std::size_t> mCounts;
    std::map<std::string, double> mLast;
    std::vector<std::int64_t> mIds;
    std::size_t mNpoints = 0;
    std::size_t mSteps = 0;
};

void lbw_warn_dropped(const LbwStep& rStep) {
    if (rStep.mDropped.empty())
        return;
    std::string list;
    for (const std::string& n : rStep.mDropped)
        list += (list.empty() ? "" : ", ") + n;
    log::warn("LS-DYNA binout: arrays without a place in the file are not written: {}", list);
}

double lbw_time_of(const Mesh& rMesh) {
    if (!rMesh.HasFieldData(kSequenceTimeKey))
        return 0.0;
    const NDArray& a = rMesh.FieldData(kSequenceTimeKey);
    return a.Size() == 0 ? 0.0 : detail::DoubleView(a).Data()[0];
}

void lbw_save_one(const std::string& rPath, const std::string& rBytes) {
    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!out)
        throw WriteError("Could not open file for writing: " + rPath);
    out.write(rBytes.data(), static_cast<std::streamsize>(rBytes.size()));
    out.close();
    if (!out)
        lbw_fail("failed writing " + rPath);
}

/// The binout, then `<path>%001`, `%002`... for the continuation files.
void lbw_save(const std::string& rPath, const std::vector<std::string>& rFiles) {
    for (std::size_t i = 0; i < rFiles.size(); ++i) {
        std::string path = rPath;
        if (i > 0) {
            std::string n = std::to_string(i);
            path += "%" + std::string(n.size() < 3 ? 3 - n.size() : 0, '0') + n;
        }
        lbw_save_one(path, rFiles[i]);
    }
}

}  // namespace

void write_lsdyna_binout(const std::string& rPath, const Mesh& rMesh) {
    write_lsdyna_binout(rPath, rMesh, LsdynaBinoutWriteOptions{});
}

void write_lsdyna_binout(const std::string& rPath, const Mesh& rMesh, std::size_t SplitSize) {
    LsdynaBinoutWriteOptions options;
    options.mSplitSize = SplitSize;
    write_lsdyna_binout(rPath, rMesh, options);
}

void write_lsdyna_binout(const std::string& rPath, const Mesh& rMesh,
                         const LsdynaBinoutWriteOptions& rOptions) {
    const detail::ProvenanceSlotlessWrite slotless;
    const LbwStep step(rMesh, lbw_time_of(rMesh));
    lbw_warn_dropped(step);
    LbwArchive archive(rOptions);
    archive.Add(step);
    lbw_save(rPath, archive.Finish());
}

struct LsdynaBinoutSeriesWriter::Impl {
    std::string mPath;
    LbwArchive mArchive;
    bool mDone = false;
    explicit Impl(const LsdynaBinoutWriteOptions& rOptions) : mArchive(rOptions) {}
};

LsdynaBinoutSeriesWriter::LsdynaBinoutSeriesWriter(const std::string& rPath)
    : LsdynaBinoutSeriesWriter(rPath, LsdynaBinoutWriteOptions{}) {}

LsdynaBinoutSeriesWriter::LsdynaBinoutSeriesWriter(const std::string& rPath, std::size_t SplitSize)
    : LsdynaBinoutSeriesWriter(rPath, [&] {
          LsdynaBinoutWriteOptions options;
          options.mSplitSize = SplitSize;
          return options;
      }()) {}

LsdynaBinoutSeriesWriter::LsdynaBinoutSeriesWriter(const std::string& rPath,
                                                   const LsdynaBinoutWriteOptions& rOptions)
    : mpImpl(std::make_unique<Impl>(rOptions)) {
    mpImpl->mPath = rPath;
    // Fail now, not when the last step is written, if the path cannot be written.
    auto probe = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!probe)
        throw WriteError("Could not open file for writing: " + rPath);
}

LsdynaBinoutSeriesWriter::~LsdynaBinoutSeriesWriter() = default;
LsdynaBinoutSeriesWriter::LsdynaBinoutSeriesWriter(LsdynaBinoutSeriesWriter&&) noexcept = default;
LsdynaBinoutSeriesWriter& LsdynaBinoutSeriesWriter::operator=(LsdynaBinoutSeriesWriter&&) noexcept =
    default;

void LsdynaBinoutSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (!mpImpl)
        lbw_fail("series: the writer was moved from");
    const LbwStep step(rMesh, Time);
    if (mpImpl->mArchive.Steps() == 0)
        lbw_warn_dropped(step);
    mpImpl->mArchive.Add(step);
}

std::size_t LsdynaBinoutSeriesWriter::NumSteps() const noexcept {
    return mpImpl ? mpImpl->mArchive.Steps() : 0;
}

void LsdynaBinoutSeriesWriter::Finalize() {
    if (!mpImpl || mpImpl->mDone)
        return;
    if (mpImpl->mArchive.Steps() == 0)
        lbw_fail("series: no step was written to " + mpImpl->mPath);
    mpImpl->mDone = true;
    lbw_save(mpImpl->mPath, mpImpl->mArchive.Finish());
}

}  // namespace meshioplusplus
