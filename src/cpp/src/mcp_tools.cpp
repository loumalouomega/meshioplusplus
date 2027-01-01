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
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <iterator>
#include <list>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#if !defined(_WIN32)
#include <sys/stat.h>
#endif

// Project includes
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/detect.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/sniff.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/registry.hpp"
#include "detail/json_value.hpp"
#include "detail/mcp_internal.hpp"
#include "detail/mcp_tools_table.hpp"
#include "operations/pipeline_internal.hpp"
#include "operations/pipeline_table.hpp"

namespace meshioplusplus::detail {

namespace {

namespace mcp_fs = std::filesystem;

/// Arrays of more values than this are cut to their first ones.
constexpr std::size_t kMcpMaxArray = 1000;
constexpr std::size_t kMcpPreview = 50;
/// The most symbolic links one path may go through.
constexpr int kMcpMaxLinks = 64;

[[noreturn]] void mcp_refuse(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: mcp: " + rWhat);
}

const char* mcp_env(const char* pName) {
    const char* value = std::getenv(pName);  // NOLINT(concurrency-mt-unsafe): read only
    return value && *value ? value : nullptr;
}

// ---- the sandbox ----------------------------------------------------------

/// @p rPath absolute, with every symbolic link followed and every `..` taken, as
/// the system would open it. The part that does not exist yet is kept as it is.
mcp_fs::path mcp_real_path(const mcp_fs::path& rPath) {
    const mcp_fs::path absolute = mcp_fs::absolute(rPath);
    const mcp_fs::path parts = absolute.relative_path();
    std::list<mcp_fs::path> pending(parts.begin(), parts.end());
    mcp_fs::path out = absolute.root_path();
    int links = 0;
    while (!pending.empty()) {
        const mcp_fs::path part = pending.front();
        pending.pop_front();
        if (part.empty() || part == ".")
            continue;
        if (part == "..") {
            out = out.parent_path();
            continue;
        }
        std::error_code error;
        const mcp_fs::path next = out / part;
        if (!mcp_fs::is_symlink(mcp_fs::symlink_status(next, error))) {
            out = next;
            continue;
        }
        if (++links > kMcpMaxLinks)
            mcp_refuse("too many symbolic links in '" + rPath.string() + "'");
        const mcp_fs::path target = mcp_fs::read_symlink(next);
        if (target.is_absolute())
            out = target.root_path();
        const mcp_fs::path rest = target.relative_path();
        pending.insert(pending.begin(), rest.begin(), rest.end());
    }
    return out;
}

/// Whether @p rPath is @p rRoot or lies under it; both are real paths.
bool mcp_inside(const mcp_fs::path& rRoot, const mcp_fs::path& rPath) {
    const auto [root_end, path_end] =
        std::mismatch(rRoot.begin(), rRoot.end(), rPath.begin(), rPath.end());
    return root_end == rRoot.end() || (root_end->empty() && std::next(root_end) == rRoot.end());
}

// ---- the read cache -------------------------------------------------------

/// What tells one version of a file from the next; empty for anything but a
/// plain file, which is never cached.
std::string mcp_file_identity(const std::string& rPath) {
#if defined(_WIN32)
    std::error_code error;
    if (!mcp_fs::is_regular_file(rPath, error))
        return "";
    const auto size = mcp_fs::file_size(rPath, error);
    const auto time = mcp_fs::last_write_time(rPath, error).time_since_epoch().count();
    return error ? "" : std::to_string(size) + ":" + std::to_string(time);
#else
    struct stat info {};
    if (::stat(rPath.c_str(), &info) != 0 || !S_ISREG(info.st_mode))
        return "";
#if defined(__APPLE__)
    const timespec& r_modified = info.st_mtimespec;
    const timespec& r_changed = info.st_ctimespec;
#else
    const timespec& r_modified = info.st_mtim;
    const timespec& r_changed = info.st_ctim;
#endif
    // The change time, inode and size show a rewrite within the clock's tick and a
    // rename over the file, which the modification time alone can miss.
    std::string out;
    for (const auto part :
         {static_cast<std::int64_t>(info.st_dev), static_cast<std::int64_t>(info.st_ino),
          static_cast<std::int64_t>(info.st_size), static_cast<std::int64_t>(r_modified.tv_sec),
          static_cast<std::int64_t>(r_modified.tv_nsec),
          static_cast<std::int64_t>(r_changed.tv_sec),
          static_cast<std::int64_t>(r_changed.tv_nsec)})
        out += std::to_string(part) + ":";
    return out;
#endif
}

std::size_t mcp_mesh_bytes(const Mesh& rMesh) {
    std::size_t total = rMesh.Points().Nbytes();
    for (const auto cb : rMesh.CellRange()) {
        if (!cb.IsRagged())
            total += cb.Conn().Nbytes();
        else
            total += sizeof(std::int64_t) * (cb.Flat().size() + cb.RowOffsets().size() +
                                             (cb.IsPolyhedron() ? cb.FaceOffsets().size() : 0));
    }
    for (const std::string& r_name : rMesh.PointDataNames())
        total += rMesh.PointData(r_name).Nbytes();
    for (const std::string& r_name : rMesh.FieldDataNames())
        total += rMesh.FieldData(r_name).Nbytes();
    for (const std::string& r_name : rMesh.CellDataNames())
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks(r_name); ++b)
            total += rMesh.CellData(r_name, b).Nbytes();
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        total += rMesh.Region(r).mEntries.Nbytes();
    return total;
}

/// The format a path reads as, the one the pipeline would pick.
std::string mcp_read_format(const std::string& rPath, const std::string& rFormat) {
    std::string format;
    try {
        format = resolve_format(rPath, rFormat);
    } catch (const ReadError&) {
        format = sniff_format(rPath);
        if (format.empty())
            throw;
    }
    if (!registry_readers().count(format) && !registry_reader_supports_options(format))
        throw ReadError(registry_unknown_format_message(format, /*ForWrite=*/false));
    return format;
}

/// The options that change what a read returns, as part of a cache key.
std::string mcp_options_key(const ReadOptions& rOptions) {
    return std::to_string(rOptions.mTimeStep) + "|" +
           (rOptions.mPieceSet ? std::to_string(rOptions.mPiece) : "") + "|" +
           (rOptions.mGhosts == GhostPolicy::Drop ? "drop" : "keep");
}

}  // namespace

McpFiles::McpFiles(const std::string& rRoot, std::int64_t CacheBytes) {
    if (!rRoot.empty()) {
        mRoot = mcp_real_path(rRoot).string();
        std::error_code error;
        if (!mcp_fs::is_directory(mRoot, error))
            mcp_refuse("the root '" + rRoot + "' is not a directory");
    }
    constexpr std::int64_t default_mib = 512;
    if (CacheBytes < 0) {
        std::int64_t mib = default_mib;
        if (const char* p_text = mcp_env("MESHIOPLUSPLUS_MCP_CACHE_MB")) {
            char* p_end = nullptr;
            const long long value = std::strtoll(p_text, &p_end, 10);
            if (p_end != p_text && *p_end == '\0')
                mib = std::clamp<std::int64_t>(value, 0, std::int64_t{1} << 30);
        }
        CacheBytes = mib << 20;
    }
    mLimit = static_cast<std::size_t>(CacheBytes);
}

std::string McpFiles::Resolve(const std::string& rPath, bool MustExist, bool ForWrite) const {
    if (rPath.empty())
        mcp_refuse("a path is empty");
    // The system stops at a zero byte, so what is checked would not be what opens.
    if (rPath.find('\0') != std::string::npos)
        mcp_refuse("a path holds a zero byte");
    mcp_fs::path path(rPath);
    if (rPath[0] == '~' && (rPath.size() == 1 || rPath[1] == '/' || rPath[1] == '\\')) {
#if defined(_WIN32)
        const char* p_home = mcp_env("USERPROFILE");
#else
        const char* p_home = mcp_env("HOME");
#endif
        if (p_home)
            path = mcp_fs::path(p_home) / mcp_fs::path(rPath.size() > 2 ? rPath.substr(2) : "");
    }
    if (!mRoot.empty())
        path = mcp_fs::path(mRoot) / path;  // an absolute path replaces the root
    const mcp_fs::path real = mcp_real_path(path);
    if (!mRoot.empty() && !mcp_inside(mRoot, real))
        mcp_refuse("path '" + rPath + "' resolves outside the configured root '" + mRoot + "'");
    std::error_code error;
    if (MustExist && !mcp_fs::is_regular_file(real, error) && !mcp_fs::is_directory(real, error))
        mcp_refuse("input file not found: '" + real.string() + "'");
    if (ForWrite && real.has_parent_path())
        mcp_fs::create_directories(real.parent_path());
    return real.string();
}

McpFiles::Loaded McpFiles::Load(const std::string& rPath, const std::string& rFormat,
                                const ReadOptions& rOptions) {
    const std::string format = mcp_read_format(rPath, rFormat);
    const std::vector<const char*>& r_unsafe = mcp_cache_unsafe_formats();
    const bool plain = !rOptions.mPointsOnly && !rOptions.mMetadataOnly &&
                       !rOptions.mDataArrays.has_value() && !rOptions.mLenient;
    std::string key;
    if (mLimit > 0 && plain &&
        std::none_of(r_unsafe.begin(), r_unsafe.end(),
                     [&](const char* pName) { return format == pName; }))
        key = mcp_file_identity(rPath);
    if (!key.empty()) {
        key += format + "|" + mcp_options_key(rOptions) + "|" + rPath;
        const auto hit = std::find_if(mEntries.begin(), mEntries.end(),
                                      [&](const Entry& rEntry) { return rEntry.mKey == key; });
        if (hit != mEntries.end()) {
            mEntries.splice(mEntries.begin(), mEntries, hit);
            return {hit->mpMesh, true};
        }
    }
    auto p_mesh = std::make_shared<Mesh>(registry_read(rPath, format, rOptions));
    const std::size_t bytes = key.empty() ? 0 : mcp_mesh_bytes(*p_mesh);
    if (key.empty() || bytes > mLimit)
        return {std::move(p_mesh), false};
    Forget(rPath);  // an older version of the file
    mEntries.push_front({std::move(key), rPath, p_mesh, bytes});
    mBytes += bytes;
    while (mBytes > mLimit) {
        mBytes -= mEntries.back().mBytes;
        mEntries.pop_back();
    }
    return {std::move(p_mesh), true};
}

Mesh McpFiles::LoadOwned(const std::string& rPath, const std::string& rFormat,
                         const ReadOptions& rOptions) {
    Loaded loaded = Load(rPath, rFormat, rOptions);
    return loaded.mShared ? clone_mesh(*loaded.mpMesh) : std::move(*loaded.mpMesh);
}

void McpFiles::Forget(const std::string& rPath) {
    for (auto it = mEntries.begin(); it != mEntries.end();) {
        if (it->mPath == rPath) {
            mBytes -= it->mBytes;
            it = mEntries.erase(it);
        } else {
            ++it;
        }
    }
}

// ---- arguments and reports ------------------------------------------------

namespace {

/// Whether @p rValue is of the schema type @p rType; a whole number becomes an
/// integer where one is asked for.
bool mcp_is_type(const std::string& rType, JsonValue& rValue) {
    if (rType == "integer") {
        constexpr double exact = 9007199254740992.0;  // 2^53
        if (rValue.IsNumber() && !rValue.mIsInteger && std::abs(rValue.mNumber) <= exact &&
            std::floor(rValue.mNumber) == rValue.mNumber)
            rValue = JsonValue::Integer(static_cast<std::int64_t>(rValue.mNumber));
        return rValue.IsNumber() && rValue.mIsInteger;
    }
    return (rType == "number" && rValue.IsNumber()) || (rType == "string" && rValue.IsString()) ||
           (rType == "boolean" && rValue.IsBool()) || (rType == "null" && rValue.IsNull()) ||
           (rType == "array" && rValue.IsArray()) || (rType == "object" && rValue.IsObject());
}

bool mcp_matches(const JsonValue& rSchema, JsonValue& rValue) {
    if (const JsonValue* p_any = rSchema.Find("anyOf"); p_any && p_any->IsArray())
        return std::any_of(p_any->mItems.begin(), p_any->mItems.end(),
                           [&](const JsonValue& rOption) { return mcp_matches(rOption, rValue); });
    if (const JsonValue* p_type = rSchema.Find("type"); p_type && p_type->IsString()) {
        if (!mcp_is_type(p_type->mString, rValue))
            return false;
    }
    if (const JsonValue* p_items = rSchema.Find("items"); p_items && rValue.IsArray())
        return std::all_of(rValue.mItems.begin(), rValue.mItems.end(),
                           [&](JsonValue& rItem) { return mcp_matches(*p_items, rItem); });
    return true;
}

/// A schema's type in words.
std::string mcp_type_words(const JsonValue& rSchema) {
    if (const JsonValue* p_any = rSchema.Find("anyOf"); p_any && p_any->IsArray()) {
        std::string out;
        for (const JsonValue& r_option : p_any->mItems)
            out += (out.empty() ? "" : " or ") + mcp_type_words(r_option);
        return out;
    }
    const JsonValue* p_type = rSchema.Find("type");
    if (!p_type || !p_type->IsString())
        return "a value";
    const JsonValue* p_items = rSchema.Find("items");
    if (p_type->mString == "array" && p_items && !p_items->mMembers.empty())
        return "array of " + mcp_type_words(*p_items);
    return p_type->mString;
}

/// The member @p pName of a call, or null when it is absent or null.
const JsonValue* mcp_arg(const JsonValue& rArguments, const char* pName) {
    const JsonValue* p_value = rArguments.Find(pName);
    return p_value && !p_value->IsNull() ? p_value : nullptr;
}

std::string mcp_text(const JsonValue& rArguments, const char* pName, const char* pDefault = "") {
    const JsonValue* p_value = mcp_arg(rArguments, pName);
    return p_value ? p_value->mString : pDefault;
}

double mcp_number(const JsonValue& rArguments, const char* pName, double Default) {
    const JsonValue* p_value = mcp_arg(rArguments, pName);
    return p_value ? p_value->mNumber : Default;
}

std::int64_t mcp_integer(const JsonValue& rArguments, const char* pName, std::int64_t Default) {
    const JsonValue* p_value = mcp_arg(rArguments, pName);
    return p_value ? p_value->mInteger : Default;
}

bool mcp_flag(const JsonValue& rArguments, const char* pName, bool Default) {
    const JsonValue* p_value = mcp_arg(rArguments, pName);
    return p_value ? p_value->mBool : Default;
}

template <class TCount>
JsonValue mcp_count(TCount Value) {
    return JsonValue::Integer(static_cast<std::int64_t>(Value));
}

JsonValue mcp_strings(const std::vector<std::string>& rValues) {
    JsonValue out = JsonValue::Array();
    for (const std::string& r_value : rValues)
        out.Push(JsonValue::String(r_value));
    return out;
}

template <class TIterator>
JsonValue mcp_numbers(TIterator first, TIterator last) {
    JsonValue out = JsonValue::Array();
    for (; first != last; ++first)
        out.Push(JsonValue::Number(static_cast<double>(*first)));
    return out;
}

/// `NumPoints` -> `num_points`, as the Python server spells its reports.
std::string mcp_snake(const std::string& rName) {
    const auto upper = [](char c) { return c >= 'A' && c <= 'Z'; };
    const auto lower = [](char c) { return c >= 'a' && c <= 'z'; };
    std::string out;
    for (std::size_t i = 0; i < rName.size(); ++i) {
        const char c = rName[i];
        if (!upper(c)) {
            out += c;
            continue;
        }
        const bool starts = i > 0 && !upper(rName[i - 1]) && rName[i - 1] != '_';
        const bool ends_run =
            i > 0 && upper(rName[i - 1]) && i + 1 < rName.size() && lower(rName[i + 1]);
        if (starts || ends_run)
            out += '_';
        out += static_cast<char>(c - 'A' + 'a');
    }
    return out;
}

/// A dtype as NumPy's code for it.
const char* mcp_dtype_name(DType dt) {
    switch (dt) {
        case DType::Float32:
            return "f4";
        case DType::Float64:
            return "f8";
        case DType::Int8:
            return "i1";
        case DType::Int16:
            return "i2";
        case DType::Int32:
            return "i4";
        case DType::Int64:
            return "i8";
        case DType::UInt8:
            return "u1";
        case DType::UInt16:
            return "u2";
        case DType::UInt32:
            return "u4";
        case DType::UInt64:
            return "u8";
    }
    return "";
}

JsonValue mcp_shape(const std::vector<std::size_t>& rShape) {
    JsonValue out = JsonValue::Array();
    for (const std::size_t n : rShape)
        out.Push(mcp_count(n));
    return out;
}

/// Add to @p rOut what a written mesh holds.
void mcp_add_summary(JsonValue& rOut, const Mesh& rMesh) {
    rOut.Add("num_points", mcp_count(rMesh.NumPoints()));
    std::size_t cells = 0;
    JsonValue blocks = JsonValue::Array();
    for (const auto cb : rMesh.CellRange()) {
        cells += cb.NumCells();
        JsonValue& r_block = blocks.Push(JsonValue::Object());
        r_block.Add("type", JsonValue::String(std::string(cb.Type())));
        r_block.Add("num_cells", mcp_count(cb.NumCells()));
    }
    rOut.Add("num_cells", mcp_count(cells));
    rOut.Add("cell_blocks", std::move(blocks));
    rOut.Add("point_data", mcp_strings(rMesh.PointDataNames()));
    rOut.Add("cell_data", mcp_strings(rMesh.CellDataNames()));
    rOut.Add("field_data", mcp_strings(rMesh.FieldDataNames()));
    rOut.Add("num_regions", mcp_count(rMesh.NumRegions()));
}

// ---- pipeline steps -------------------------------------------------------

/// A measurement's spec (JSON text or the path of a JSON file) as JSON text, the
/// file it is in and the model its `pmi` member names held to the root.
std::string mcp_measure_spec(const std::string& rSpec, const McpFiles& rFiles) {
    std::string text = rSpec;
    const std::size_t first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return text;  // the step asks for a spec
    if (text[first] != '{') {
        auto in = make_classic_ifstream(rFiles.Resolve(rSpec, /*MustExist=*/true));
        text.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    }
    JsonValue spec = parse_json(text, "measure");
    for (JsonMember& r_member : spec.mMembers) {
        if (r_member.mKey != "pmi")
            continue;
        if (r_member.mValue.IsString() && !r_member.mValue.mString.empty())
            r_member.mValue.mString = rFiles.Resolve(r_member.mValue.mString, /*MustExist=*/true);
        for (JsonMember& r_option : r_member.mValue.mMembers)
            if (r_option.mKey == "reference" && r_option.mValue.IsString() &&
                !r_option.mValue.mString.empty())
                r_option.mValue.mString =
                    rFiles.Resolve(r_option.mValue.mString, /*MustExist=*/true);
    }
    return write_json(spec, 0);
}

/// Hold every file a step names to the root, and make it absolute.
void mcp_resolve_step(PipelineStep& rStep, const McpFiles& rFiles) {
    for (const PipePathKey& r_key : pipe_path_keys()) {
        const auto found = rStep.mParams.find(r_key.mKey);
        if (rStep.mOp != r_key.mOp || found == rStep.mParams.end())
            continue;
        const auto resolve = [&](std::string& rPath) {
            if (rPath.empty())
                return;
            if (r_key.mKind == PipePathKind::MeasureSpec)
                rPath = mcp_measure_spec(rPath, rFiles);
            else
                rPath = rFiles.Resolve(rPath, r_key.mKind == PipePathKind::Read,
                                       r_key.mKind == PipePathKind::Write);
        };
        if (auto* p_path = std::get_if<std::string>(&found->second))
            resolve(*p_path);
        else if (auto* p_paths = std::get_if<std::vector<std::string>>(&found->second))
            std::for_each(p_paths->begin(), p_paths->end(), resolve);
    }
}

/// Nested lists of numbers (rows, points) as the flat list a step takes.
JsonValue mcp_flatten(const JsonValue& rValue) {
    if (!rValue.IsArray())
        return rValue;
    JsonValue out = JsonValue::Array();
    for (const JsonValue& r_item : rValue.mItems) {
        if (!r_item.IsArray()) {
            out.Push(r_item);
            continue;
        }
        for (JsonValue& r_inner : mcp_flatten(r_item).mItems)
            out.Push(std::move(r_inner));
    }
    return out;
}

void mcp_set_keys(PipelineStep& rStep, const char* pJson, bool Overwrite) {
    for (const JsonMember& r_member : parse_json(pJson, "mcp").mMembers)
        if (Overwrite || !rStep.mParams.count(r_member.mKey))
            rStep.mParams[r_member.mKey] = pipe_value_from_json(r_member.mValue, r_member.mKey);
}

/// Counters a pipeline gives as 0 or 1 that say yes or no.
constexpr const char* kMcpFlags[] = {
    "boundary_preserved", "boundary_subdivided", "closed",          "converged",  "deviation_met",
    "estimated_normals",  "fully_repaired",      "surface_changed", "target_met", "valid"};

/// A counter as a report's value: a flag, the name of a code, or the number.
JsonValue mcp_counter(const std::string& rOp, const std::string& rKey, double Value) {
    if (std::any_of(std::begin(kMcpFlags), std::end(kMcpFlags),
                    [&](const char* pFlag) { return rKey == pFlag; }))
        return JsonValue::Boolean(Value != 0);
    if (rOp == "Diagnose" && rKey == "verdict")
        return JsonValue::String(
            diagnose_verdict_name(static_cast<DiagnoseVerdict>(static_cast<int>(Value))));
    if (rOp == "RefinePatches" && rKey == "stop") {
        constexpr const char* names[] = {"unchanged", "small_gain", "iteration_cap", "energy_rose"};
        return JsonValue::String(names[std::clamp(static_cast<int>(Value), 0, 3)]);
    }
    return JsonValue::Number(Value);
}

/// Set @p rKey of a report, in place of the value it has.
void mcp_put(JsonValue& rOut, const std::string& rKey, JsonValue Value) {
    for (JsonMember& r_member : rOut.mMembers)
        if (r_member.mKey == rKey) {
            r_member.mValue = std::move(Value);
            return;
        }
    rOut.Add(rKey, std::move(Value));
}

/// The counters and warnings of @p rTool's run, in the Python spelling. A counter
/// replaces the count of the written mesh that has its name, as in Python.
void mcp_add_counters(JsonValue& rOut, const PipelineReport& rReport, const McpToolRow& rTool) {
    for (const PipelineStepReport& r_step : rReport.mSteps) {
        for (const auto& [name, value] : r_step.mCounters) {
            const std::string key = mcp_snake(name);
            mcp_put(rOut, key, mcp_counter(r_step.mOp, key, value));
        }
    }
    if (rReport.mWarnings.empty())
        return;
    // A single step need not say whose warning it is.
    JsonValue& r_warnings = rOut.Add("warnings", JsonValue::Array());
    for (std::string warning : rReport.mWarnings) {
        for (const std::string& r_prefix :
             {std::string(rTool.mOp) + ": ", std::string(rTool.mName) + ": "})
            if (warning.starts_with(r_prefix))
                warning.erase(0, r_prefix.size());
        r_warnings.Push(JsonValue::String(std::move(warning)));
    }
}

/// One call of a tool a pipeline step runs: a pipeline of that step alone.
class McpStepCall {
public:
    McpStepCall(const McpToolRow& rTool, const JsonValue& rArguments, McpFiles& rFiles)
        : mrTool(rTool), mrArguments(rArguments), mrFiles(rFiles) {
        mStep.mOp = rTool.mOp;
        for (const McpToolArg& r_arg : rTool.mArgs)
            if (const JsonValue* p_value = mcp_arg(rArguments, r_arg.mName))
                Take(r_arg, *p_value);
        mcp_set_keys(mStep, rTool.mDefaults, /*Overwrite=*/false);
        mcp_set_keys(mStep, rTool.mSet, /*Overwrite=*/true);
        if (!mPipeline.mOutput.mPath.empty())
            mcp_set_keys(mStep, rTool.mWithOutput, /*Overwrite=*/true);
        mcp_resolve_step(mStep, rFiles);
    }

    JsonValue Run() {
        mPipeline.mVersion = 2;
        PipeHooks hooks;
        hooks.mRead = [this](const std::string& rPath, const std::string& rFormat,
                             const ReadOptions& rOptions) {
            return mrFiles.LoadOwned(rPath, rFormat, rOptions);
        };
        const bool fanout = Takes("@name_template");
        if (fanout)
            SetPattern();
        hooks.mLiteralOutput = !fanout;
        hooks.mWriteOutput = !mPipeline.mOutput.mPath.empty();
        hooks.mOutputPath = [this](const std::string& rPath) {
            return mrFiles.Resolve(rPath, /*MustExist=*/false, /*ForWrite=*/true);
        };
        JsonValue pieces = mStep.mOp == "Split" ? JsonValue::Object() : JsonValue::Array();
        JsonValue summaries = pieces;
        JsonValue out = JsonValue::Object();
        hooks.mWritten = [&](const std::string& rKey, const std::string& rPath, const Mesh& rMesh) {
            mrFiles.Forget(rPath);
            if (!fanout) {
                out.Add("output_path", JsonValue::String(rPath));
                mcp_add_summary(out, rMesh);
                return;
            }
            JsonValue summary = JsonValue::Object();
            mcp_add_summary(summary, rMesh);
            if (pieces.IsObject()) {
                pieces.Add(rKey, JsonValue::String(rPath));
                summaries.Add(rKey, std::move(summary));
            } else {
                pieces.Push(JsonValue::String(rPath));
                summaries.Push(std::move(summary));
            }
        };
        mPipeline.mSteps = {mStep};
        const PipelineReport report = pipe_run(mPipeline, hooks);
        if (fanout) {
            out.Add(pieces.IsObject() ? "pieces" : "parts", std::move(pieces));
            out.Add("summaries", std::move(summaries));
        }
        mcp_add_counters(out, report, mrTool);
        return out;
    }

private:
    bool Takes(const std::string& rKey) const {
        return std::any_of(mrTool.mArgs.begin(), mrTool.mArgs.end(),
                           [&](const McpToolArg& rArg) { return rKey == rArg.mKey; });
    }

    /// Put one argument where it belongs: a step key, the input or the output.
    void Take(const McpToolArg& rArg, const JsonValue& rValue) {
        const std::string key = rArg.mKey;
        if (key == "@input") {
            mPipeline.mInput.mPath = mrFiles.Resolve(rValue.mString, /*MustExist=*/true);
        } else if (key == "@inputs") {
            if (rValue.mItems.size() < 2)
                mcp_refuse(std::string(mrTool.mName) + " needs at least two " + rArg.mName);
            mPipeline.mInput.mPath =
                mrFiles.Resolve(rValue.mItems.front().mString, /*MustExist=*/true);
            std::vector<std::string> rest;
            for (std::size_t i = 1; i < rValue.mItems.size(); ++i)
                rest.push_back(rValue.mItems[i].mString);
            mStep.mParams["Inputs"] = std::move(rest);
        } else if (key == "@input_format") {
            mPipeline.mInput.mFormat = rValue.mString;
        } else if (key == "@output") {
            mPipeline.mOutput.mPath =
                mrFiles.Resolve(rValue.mString, /*MustExist=*/false, /*ForWrite=*/true);
        } else if (key == "@output_format") {
            mPipeline.mOutput.mFormat = rValue.mString;
        } else if (key[0] != '@') {
            if (key == "Inputs" && rValue.IsString())
                mStep.mParams[key] = std::vector<std::string>{rValue.mString};
            else
                mStep.mParams[key] = pipe_value_from_json(
                    mcp_flatten(rValue), std::string(mrTool.mName) + "." + rArg.mName);
        }
    }

    /// The output pattern of a tool that writes one file per piece.
    void SetPattern() {
        std::string name;
        std::string directory;
        for (const McpToolArg& r_arg : mrTool.mArgs) {
            if (std::string(r_arg.mKey) == "@name_template")
                name = mcp_text(mrArguments, r_arg.mName);
            if (std::string(r_arg.mKey) == "@output_dir")
                directory = mcp_text(mrArguments, r_arg.mName);
        }
        const mcp_fs::path input(mPipeline.mInput.mPath);
        const std::string token = mStep.mOp == "Split" ? "{key}" : "{part}";
        if (name.empty())
            name = mStep.mOp == "Split" ? "{stem}_{key}.vtu" : "{stem}_part{part}.vtu";
        if (name.find(token) == std::string::npos)
            mcp_refuse(std::string(mrTool.mName) + ": name_template must contain '" + token + "'");
        const std::string stem = "{stem}";
        for (std::size_t at = name.find(stem); at != std::string::npos; at = name.find(stem, at)) {
            const std::string value = input.stem().string();
            name.replace(at, stem.size(), value);
            at += value.size();
        }
        mPipeline.mOutput.mPath =
            ((directory.empty() ? input.parent_path() : mcp_fs::path(directory)) / name).string();
    }

    const McpToolRow& mrTool;
    const JsonValue& mrArguments;
    McpFiles& mrFiles;
    Pipeline mPipeline;
    PipelineStep mStep;
};

// ---- tools written by hand ------------------------------------------------

JsonValue mcp_tool_formats(const JsonValue&, McpFiles&) {
    JsonValue out = JsonValue::Object();
    JsonValue& r_readable = out.Add("readable", JsonValue::Array());
    for (const auto& [name, reader] : registry_readers())
        r_readable.Push(JsonValue::String(name));
    JsonValue& r_writable = out.Add("writable", JsonValue::Array());
    for (const auto& [name, writer] : registry_writers())
        r_writable.Push(JsonValue::String(name));
    JsonValue& r_extensions = out.Add("extensions", JsonValue::Object());
    for (const auto& [extension, format] : registry_extension_defaults())
        r_extensions.Add(extension, mcp_strings({format}));
    return out;
}

JsonValue mcp_tool_sniff(const JsonValue& rArguments, McpFiles& rFiles) {
    const std::string path = rFiles.Resolve(mcp_text(rArguments, "input_path"), true);
    const std::string sniffed = sniff_format(path);
    std::vector<std::string> named;
    try {
        named.push_back(resolve_format(path, ""));
    } catch (const ReadError&) {
        named.clear();  // the extension names no format
    }
    JsonValue out = JsonValue::Object();
    out.Add("format", sniffed.empty() ? JsonValue::Null() : JsonValue::String(sniffed));
    out.Add("from_extension", mcp_strings(named));
    return out;
}

JsonValue mcp_tool_detect(const JsonValue& rArguments, McpFiles& rFiles) {
    JsonValue out = JsonValue::Object();
    JsonValue& r_list = out.Add("candidates", JsonValue::Array());
    for (const DetectCandidate& r_found :
         detect_format(rFiles.Resolve(mcp_text(rArguments, "input_path"), true))) {
        JsonValue& r_item = r_list.Push(JsonValue::Object());
        r_item.Add("format", JsonValue::String(r_found.mFormat));
        r_item.Add("confidence", JsonValue::String(r_found.mConfidence));
        r_item.Add("reason", JsonValue::String(r_found.mReason));
    }
    return out;
}

JsonValue mcp_tool_info(const JsonValue& rArguments, McpFiles& rFiles) {
    const std::string path = rFiles.Resolve(mcp_text(rArguments, "input_path"), true);
    const MeshMetadata meta = registry_read_metadata(
        path, mcp_read_format(path, mcp_text(rArguments, "file_format")), ReadOptions{});
    std::size_t cells = 0;
    JsonValue blocks = JsonValue::Array();
    for (const CellBlockInfo& r_info : meta.mCellBlocks) {
        cells += r_info.mNumCells;
        JsonValue& r_block = blocks.Push(JsonValue::Object());
        r_block.Add("type", JsonValue::String(r_info.mType));
        r_block.Add("num_cells", mcp_count(r_info.mNumCells));
        r_block.Add("nodes_per_cell", mcp_count(r_info.mNodesPerCell));
        r_block.Add("ragged", JsonValue::Boolean(r_info.mRagged));
    }
    JsonValue out = JsonValue::Object();
    out.Add("num_points", mcp_count(meta.mNumPoints));
    out.Add("point_dim", mcp_count(meta.mPointDim));
    out.Add("num_cells", mcp_count(cells));
    out.Add("cell_blocks", std::move(blocks));
    out.Add("point_data_names", mcp_strings(meta.mPointDataNames));
    out.Add("cell_data_names", mcp_strings(meta.mCellDataNames));
    out.Add("field_data_names", mcp_strings(meta.mFieldDataNames));
    out.Add("fell_back_to_full_read", JsonValue::Boolean(meta.mFellBackToFullRead));
    out.Add("format", JsonValue::String(meta.mFormat));
    out.Add("time_values", mcp_numbers(meta.mTimeValues.begin(), meta.mTimeValues.end()));
    JsonValue& r_regions = out.Add("regions", JsonValue::Array());
    for (const RegionSummary& r_region : meta.mRegions) {
        JsonValue& r_item = r_regions.Push(JsonValue::Object());
        r_item.Add("name", JsonValue::String(r_region.mName));
        r_item.Add("kind", JsonValue::String(region_kind_name(r_region.mKind)));
        r_item.Add("dim", mcp_count(r_region.mDim));
        r_item.Add("tag", mcp_count(r_region.mTag));
        r_item.Add("num_entries", mcp_count(r_region.mNumEntries));
    }
    const ProvenanceReadResult provenance = read_provenance_lines(path);
    out.Add("provenance", mcp_strings(provenance.mLines));
    out.Add("provenance_recognised", JsonValue::Boolean(provenance.mRecognised));
    if (meta.mHasBBox) {
        const std::size_t dim = std::min<std::size_t>(meta.mPointDim, 3);
        out.Add("bbox_min", mcp_numbers(meta.mBBoxMin, meta.mBBoxMin + dim));
        out.Add("bbox_max", mcp_numbers(meta.mBBoxMax, meta.mBBoxMax + dim));
    }
    return out;
}

/// The read options a call gives: the time step, piece, ghosts and arrays.
ReadOptions mcp_read_options(const JsonValue& rArguments) {
    ReadOptions options;
    options.mTimeStep = static_cast<int>(mcp_integer(rArguments, "time_step", 0));
    options.mPieceSet = mcp_arg(rArguments, "piece") != nullptr;
    options.mPiece = mcp_integer(rArguments, "piece", 0);
    const std::string ghosts = mcp_text(rArguments, "ghosts", "keep");
    if (ghosts != "keep" && ghosts != "drop")
        mcp_refuse("ghosts must be 'keep' or 'drop', not '" + ghosts + "'");
    options.mGhosts = ghosts == "drop" ? GhostPolicy::Drop : GhostPolicy::Keep;
    options.mPointsOnly = mcp_flag(rArguments, "points_only", false);
    if (const JsonValue* p_arrays = mcp_arg(rArguments, "arrays")) {
        options.mDataArrays.emplace();
        for (const JsonValue& r_name : p_arrays->mItems)
            options.mDataArrays->push_back(r_name.mString);
    }
    return options;
}

McpFiles::Loaded mcp_load(const JsonValue& rArguments, McpFiles& rFiles, const char* pPath,
                          const char* pFormat, const ReadOptions& rOptions = {}) {
    return rFiles.Load(rFiles.Resolve(mcp_text(rArguments, pPath), true),
                       mcp_text(rArguments, pFormat), rOptions);
}

JsonValue mcp_tool_stats(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded loaded =
        mcp_load(rArguments, rFiles, "input_path", "file_format", mcp_read_options(rArguments));
    const StatsReport stats = compute_stats(*loaded.mpMesh);
    JsonValue out = JsonValue::Object();
    out.Add("num_points", mcp_count(stats.mNumPoints));
    out.Add("num_cells", mcp_count(stats.mNumCells));
    out.Add("bbox_min", mcp_numbers(std::begin(stats.mBBoxMin), std::end(stats.mBBoxMin)));
    out.Add("bbox_max", mcp_numbers(std::begin(stats.mBBoxMax), std::end(stats.mBBoxMax)));
    out.Add("extent", mcp_numbers(std::begin(stats.mExtent), std::end(stats.mExtent)));
    out.Add("centroid", mcp_numbers(std::begin(stats.mCentroid), std::end(stats.mCentroid)));
    JsonValue& r_counts = out.Add("cell_type_counts", JsonValue::Object());
    for (const auto& [type, count] : stats.mCellTypeCounts)
        r_counts.Add(type, mcp_count(count));
    out.Add("total_area", JsonValue::Number(stats.mTotalArea));
    out.Add("signed_volume", JsonValue::Number(stats.mSignedVolume));
    out.Add("unsigned_volume", JsonValue::Number(stats.mUnsignedVolume));
    out.Add("num_inverted", mcp_count(stats.mNumInverted));
    return out;
}

JsonValue mcp_tool_quality(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded loaded = mcp_load(rArguments, rFiles, "input_path", "file_format");
    const QualityReport quality = compute_quality(*loaded.mpMesh);
    JsonValue out = JsonValue::Object();
    out.Add("num_cells", mcp_count(quality.mNumCells));
    out.Add("num_inverted", mcp_count(quality.mNumInverted));
    out.Add("num_degenerate", mcp_count(quality.mNumDegenerate));
    JsonValue& r_metrics = out.Add("metrics", JsonValue::Object());
    for (const auto& [name, summary] : quality.mMetrics) {
        JsonValue& r_metric = r_metrics.Add(name, JsonValue::Object());
        r_metric.Add("min", JsonValue::Number(summary.mMin));
        r_metric.Add("max", JsonValue::Number(summary.mMax));
        r_metric.Add("mean", JsonValue::Number(summary.mMean));
        r_metric.Add("count", mcp_count(summary.mCount));
        r_metric.Add("histogram",
                     mcp_numbers(summary.mHistogram.begin(), summary.mHistogram.end()));
    }
    if (mcp_arg(rArguments, "output_path")) {
        const std::string path = rFiles.Resolve(mcp_text(rArguments, "output_path"), false, true);
        registry_write_ex(path, attach_quality(*loaded.mpMesh),
                          mcp_text(rArguments, "output_format"), WriteOptions{});
        rFiles.Forget(path);
        out.Add("output_path", JsonValue::String(path));
    } else {
        out.Add("cell_arrays",
                JsonValue::String(
                    "omitted; pass output_path to write a mesh with quality:<metric> cell_data"));
    }
    return out;
}

JsonValue mcp_tool_regions(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded loaded = mcp_load(rArguments, rFiles, "input_path", "file_format");
    const Mesh& r_mesh = *loaded.mpMesh;
    JsonValue out = JsonValue::Object();
    JsonValue& r_list = out.Add("regions", JsonValue::Array());
    for (std::size_t r = 0; r < r_mesh.NumRegions(); ++r) {
        const Region& r_region = r_mesh.Region(r);
        JsonValue& r_item = r_list.Push(JsonValue::Object());
        r_item.Add("name", JsonValue::String(r_region.mName));
        r_item.Add("kind", JsonValue::String(region_kind_name(r_region.mKind)));
        r_item.Add("dim", mcp_count(r_region.mDim));
        r_item.Add("tag", mcp_count(r_region.mTag));
        r_item.Add("num_entries", mcp_count(r_region.NumEntries()));
        // One row per entry: a cell or point, or a cell and its facet.
        JsonValue& r_rows = r_item.Add("entries_preview", JsonValue::Array());
        for (std::size_t e = 0; e < std::min(r_region.NumEntries(), kMcpPreview); ++e) {
            const std::int64_t* p_row = r_region.Entries() + e * r_region.Stride();
            JsonValue& r_row = r_rows.Push(JsonValue::Array());
            for (std::size_t k = 0; k < r_region.Stride(); ++k)
                r_row.Push(JsonValue::Integer(p_row[k]));
        }
    }
    return out;
}

JsonValue mcp_tool_bandwidth(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded loaded = mcp_load(rArguments, rFiles, "input_path", "file_format");
    JsonValue out = JsonValue::Object();
    out.Add("bandwidth", mcp_count(compute_bandwidth(*loaded.mpMesh)));
    return out;
}

JsonValue mcp_tool_data_info(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded loaded = mcp_load(rArguments, rFiles, "input_path", "file_format");
    JsonValue out = JsonValue::Object();
    JsonValue& r_list = out.Add("arrays", JsonValue::Array());
    for (const DataArrayInfo& r_info : data_info(*loaded.mpMesh).mArrays) {
        JsonValue& r_item = r_list.Push(JsonValue::Object());
        r_item.Add("location", JsonValue::String(data_location_name(r_info.mLocation)));
        r_item.Add("name", JsonValue::String(r_info.mName));
        r_item.Add("dtype", JsonValue::String(mcp_dtype_name(r_info.mDtype)));
        r_item.Add("shape", mcp_shape(r_info.mShape));
        r_item.Add("num_blocks", mcp_count(r_info.mNumBlocks));
        r_item.Add("num_entries", mcp_count(r_info.mNumEntries));
        r_item.Add("num_components", mcp_count(r_info.mNumComponents));
        r_item.Add("num_values", mcp_count(r_info.mNumValues));
        r_item.Add("min", JsonValue::Number(r_info.mMin));
        r_item.Add("max", JsonValue::Number(r_info.mMax));
        r_item.Add("mean", JsonValue::Number(r_info.mMean));
        for (const auto& [name, p_values] :
             std::initializer_list<std::pair<const char*, const std::vector<double>*>>{
                 {"min_per_component", &r_info.mMinPerComponent},
                 {"max_per_component", &r_info.mMaxPerComponent},
                 {"mean_per_component", &r_info.mMeanPerComponent}})
            r_item.Add(name, mcp_numbers(p_values->begin(), p_values->end()));
        r_item.Add("num_nan", mcp_count(r_info.mNumNan));
        r_item.Add("num_inf", mcp_count(r_info.mNumInf));
        r_item.Add("num_finite", mcp_count(r_info.mNumFinite));
        r_item.Add("inconsistent_blocks", JsonValue::Boolean(r_info.mInconsistentBlocks));
    }
    return out;
}

JsonValue mcp_array_diff(const ArrayDiff& rDiff) {
    JsonValue out = JsonValue::Object();
    out.Add("name", JsonValue::String(rDiff.mName));
    out.Add("shape_mismatch", JsonValue::Boolean(rDiff.mShapeMismatch));
    out.Add("size_a", mcp_count(rDiff.mSizeA));
    out.Add("size_b", mcp_count(rDiff.mSizeB));
    out.Add("max_abs_error", JsonValue::Number(rDiff.mMaxAbsError));
    out.Add("max_rel_error", JsonValue::Number(rDiff.mMaxRelError));
    out.Add("worst_index", mcp_count(rDiff.mWorstIndex));
    out.Add("num_exceeding", mcp_count(rDiff.mNumExceeding));
    out.Add("exact", JsonValue::Boolean(rDiff.mExact));
    return out;
}

JsonValue mcp_data_diff(const DataDiff& rDiff) {
    JsonValue out = JsonValue::Object();
    out.Add("only_in_a", mcp_strings(rDiff.mOnlyInA));
    out.Add("only_in_b", mcp_strings(rDiff.mOnlyInB));
    JsonValue& r_shared = out.Add("shared", JsonValue::Array());
    for (const ArrayDiff& r_diff : rDiff.mShared)
        r_shared.Push(mcp_array_diff(r_diff));
    return out;
}

JsonValue mcp_tool_diff(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded a = mcp_load(rArguments, rFiles, "path_a", "format_a");
    const McpFiles::Loaded b = mcp_load(rArguments, rFiles, "path_b", "format_b");
    DiffOptions options;
    options.atol = mcp_number(rArguments, "atol", options.atol);
    options.rtol = mcp_number(rArguments, "rtol", options.rtol);
    options.unordered = mcp_flag(rArguments, "unordered", options.unordered);
    options.max_reported = mcp_integer(rArguments, "max_reported", options.max_reported);
    const DiffReport report = diff(*a.mpMesh, *b.mpMesh, options);
    JsonValue out = JsonValue::Object();
    out.Add("verdict", JsonValue::String(diff_verdict_name(report.mVerdict)));
    out.Add("unordered", JsonValue::Boolean(report.mUnordered));
    out.Add("correspondence_failed", JsonValue::Boolean(report.mCorrespondenceFailed));
    out.Add("point_count_mismatch", JsonValue::Boolean(report.mPointCountMismatch));
    out.Add("num_points_a", mcp_count(report.mNumPointsA));
    out.Add("num_points_b", mcp_count(report.mNumPointsB));
    out.Add("points", mcp_array_diff(report.mPoints));
    out.Add("block_count_mismatch", JsonValue::Boolean(report.mBlockCountMismatch));
    out.Add("num_blocks_a", mcp_count(report.mNumBlocksA));
    out.Add("num_blocks_b", mcp_count(report.mNumBlocksB));
    JsonValue& r_blocks = out.Add("blocks", JsonValue::Array());
    for (const BlockDiff& r_diff : report.mBlocks) {
        JsonValue& r_block = r_blocks.Push(JsonValue::Object());
        r_block.Add("block", mcp_count(r_diff.mBlock));
        r_block.Add("type_a", JsonValue::String(r_diff.mTypeA));
        r_block.Add("type_b", JsonValue::String(r_diff.mTypeB));
        r_block.Add("count_a", mcp_count(r_diff.mCountA));
        r_block.Add("count_b", mcp_count(r_diff.mCountB));
        r_block.Add("type_mismatch", JsonValue::Boolean(r_diff.mTypeMismatch));
        r_block.Add("count_mismatch", JsonValue::Boolean(r_diff.mCountMismatch));
        r_block.Add("conn_mismatch_count", mcp_count(r_diff.mConnMismatchCount));
        r_block.Add("first_mismatches",
                    mcp_numbers(r_diff.mFirstMismatches.begin(), r_diff.mFirstMismatches.end()));
    }
    out.Add("point_data", mcp_data_diff(report.mPointData));
    out.Add("cell_data", mcp_data_diff(report.mCellData));
    out.Add("field_data", mcp_data_diff(report.mFieldData));
    JsonValue& r_regions = out.Add("regions", JsonValue::Object());
    r_regions.Add("only_in_a", mcp_strings(report.mRegions.mOnlyInA));
    r_regions.Add("only_in_b", mcp_strings(report.mRegions.mOnlyInB));
    r_regions.Add("changed", mcp_strings(report.mRegions.mChanged));
    out.Add("messages", mcp_strings(report.mMessages));
    out.Add("equal", JsonValue::Boolean(report.mVerdict != DiffVerdict::Different));
    return out;
}

JsonValue mcp_tool_hausdorff(const JsonValue& rArguments, McpFiles& rFiles) {
    const McpFiles::Loaded a = mcp_load(rArguments, rFiles, "path_a", "format_a");
    const McpFiles::Loaded b = mcp_load(rArguments, rFiles, "path_b", "format_b");
    HausdorffOptions options;
    options.mFaceSamples = mcp_integer(rArguments, "face_samples", 0);
    options.mRegionA = mcp_text(rArguments, "region_a");
    options.mRegionB = mcp_text(rArguments, "region_b");
    const HausdorffResult result = hausdorff_distance(*a.mpMesh, *b.mpMesh, options);
    JsonValue out = JsonValue::Object();
    for (const auto& [name, value] :
         std::initializer_list<std::pair<const char*, double>>{{"distance", result.mDistance},
                                                               {"a_to_b", result.mAtoB},
                                                               {"b_to_a", result.mBtoA},
                                                               {"mean_a_to_b", result.mMeanAtoB},
                                                               {"rms_a_to_b", result.mRmsAtoB},
                                                               {"mean_b_to_a", result.mMeanBtoA},
                                                               {"rms_b_to_a", result.mRmsBtoA}})
        out.Add(name, JsonValue::Number(value));
    out.Add("num_samples_a", mcp_count(result.mNumSamplesA));
    out.Add("num_samples_b", mcp_count(result.mNumSamplesB));
    out.Add("worst_point_a", mcp_numbers(result.mWorstPointA.begin(), result.mWorstPointA.end()));
    out.Add("worst_point_b", mcp_numbers(result.mWorstPointB.begin(), result.mWorstPointB.end()));
    if (mcp_arg(rArguments, "max_distance")) {
        const double limit = mcp_number(rArguments, "max_distance", 0.0);
        out.Add("max", JsonValue::Number(limit));
        out.Add("passed", JsonValue::Boolean(result.mDistance <= limit));
    }
    return out;
}

/// How `convert` writes: its `mode` and `compression`.
WriteOptions mcp_write_options(const JsonValue& rArguments) {
    WriteOptions options;
    const std::string mode = mcp_text(rArguments, "mode", "auto");
    options.mEncoding = pipeline_encoding_from_name(mode == "auto" ? "" : mode);
    const std::string codec = mcp_text(rArguments, "compression");
    if (codec == "gzip" || codec == "lzma")
        mcp_refuse("compression '" + codec + "' is not offered by the native server");
    if (!codec.empty()) {
        options.mCodec = pipeline_codec_from_name(codec);
        options.mCodecSet = true;
    }
    return options;
}

JsonValue mcp_tool_convert(const JsonValue& rArguments, McpFiles& rFiles) {
    const WriteOptions options = mcp_write_options(rArguments);
    const McpFiles::Loaded loaded =
        mcp_load(rArguments, rFiles, "input_path", "input_format", mcp_read_options(rArguments));
    const std::string path = rFiles.Resolve(mcp_text(rArguments, "output_path"), false, true);
    const std::string format = resolve_write_format(path, mcp_text(rArguments, "output_format"));
    registry_write_ex(path, *loaded.mpMesh, format, options);
    rFiles.Forget(path);
    JsonValue out = JsonValue::Object();
    out.Add("output_path", JsonValue::String(path));
    mcp_add_summary(out, *loaded.mpMesh);
    out.Add("output_format", JsonValue::String(format));
    return out;
}

/// Set @p pKey of the settings document's @p pSection, replacing any other way
/// the section names its file.
void mcp_set_path(JsonValue& rDocument, const char* pSection, const char* pKey,
                  const std::string& rPath) {
    const auto section =
        std::find_if(rDocument.mMembers.begin(), rDocument.mMembers.end(),
                     [&](const JsonMember& rMember) { return rMember.mKey == pSection; });
    JsonValue& r_section = section != rDocument.mMembers.end()
                               ? section->mValue
                               : rDocument.Add(pSection, JsonValue::Object());
    std::erase_if(r_section.mMembers, [](const JsonMember& rMember) {
        return rMember.mKey == "Path" || rMember.mKey == "Pattern";
    });
    r_section.Add(pKey, JsonValue::String(rPath));
}

JsonValue mcp_tool_pipeline(const JsonValue& rArguments, McpFiles& rFiles) {
    auto in = make_classic_ifstream(rFiles.Resolve(mcp_text(rArguments, "settings_path"), true));
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    JsonValue document = parse_json(text, "pipeline", /*Comments=*/false);
    if (!document.IsObject())
        mcp_refuse("the settings document must be an object");
    if (mcp_arg(rArguments, "input_path"))
        mcp_set_path(document, "Input", "Path", mcp_text(rArguments, "input_path"));
    if (mcp_arg(rArguments, "output_path")) {
        const std::string output = mcp_text(rArguments, "output_path");
        const bool pattern =
            output.find("{key}") != std::string::npos || output.find("{part}") != std::string::npos;
        mcp_set_path(document, "Output", pattern ? "Pattern" : "Path", output);
    }
    Pipeline pipeline = parse_pipeline_json(write_json(document, 0));
    const std::string& r_output = pipeline.mOutput.mPath;
    const bool fanout =
        r_output.find("{key}") != std::string::npos || r_output.find("{part}") != std::string::npos;
    if (!pipeline.mInput.mPath.empty())
        pipeline.mInput.mPath = rFiles.Resolve(pipeline.mInput.mPath, /*MustExist=*/true);
    pipeline.mOutput.mPath = rFiles.Resolve(r_output, /*MustExist=*/false, /*ForWrite=*/!fanout);
    for (PipelineStep& r_step : pipeline.mSteps)
        mcp_resolve_step(r_step, rFiles);
    PipeHooks hooks;
    hooks.mRead = [&](const std::string& rPath, const std::string& rFormat,
                      const ReadOptions& rOptions) {
        return rFiles.LoadOwned(rPath, rFormat, rOptions);
    };
    hooks.mOutputPath = [&](const std::string& rPath) {
        return rFiles.Resolve(rPath, /*MustExist=*/false, /*ForWrite=*/true);
    };
    JsonValue outputs = JsonValue::Array();
    hooks.mWritten = [&](const std::string&, const std::string& rPath, const Mesh&) {
        rFiles.Forget(rPath);
        outputs.Push(JsonValue::String(rPath));
    };
    JsonValue out = parse_json(pipeline_report_json(pipe_run(pipeline, hooks)), "pipeline");
    out.Add("output_path", JsonValue::String(pipeline.mOutput.mPath));
    if (fanout)
        out.Add("output_paths", std::move(outputs));
    return out;
}

struct McpHandTool {
    const char* mName;
    JsonValue (*mpRun)(const JsonValue&, McpFiles&);
};

constexpr McpHandTool kMcpHandTools[] = {
    {"formats", mcp_tool_formats},     {"sniff", mcp_tool_sniff},
    {"detect", mcp_tool_detect},       {"info", mcp_tool_info},
    {"stats", mcp_tool_stats},         {"quality", mcp_tool_quality},
    {"regions", mcp_tool_regions},     {"bandwidth", mcp_tool_bandwidth},
    {"data_info", mcp_tool_data_info}, {"diff", mcp_tool_diff},
    {"hausdorff", mcp_tool_hausdorff}, {"convert", mcp_tool_convert},
    {"pipeline", mcp_tool_pipeline},
};

}  // namespace

const std::vector<McpToolRow>& mcp_builtin_tools() {
    return mcp_tool_table();
}

JsonValue mcp_run_builtin(const McpToolRow& rTool, const JsonValue& rArguments, McpFiles& rFiles) {
    if (*rTool.mOp)
        return McpStepCall(rTool, rArguments, rFiles).Run();
    for (const McpHandTool& r_tool : kMcpHandTools)
        if (std::string(r_tool.mName) == rTool.mName)
            return r_tool.mpRun(rArguments, rFiles);
    throw std::logic_error(std::string("meshio++: mcp: tool '") + rTool.mName + "' has no body");
}

void mcp_check_arguments(const JsonValue& rSchema, JsonValue& rArguments) {
    const JsonValue* p_properties = rSchema.Find("properties");
    for (JsonMember& r_member : rArguments.mMembers) {
        const JsonValue* p_schema = p_properties ? p_properties->Find(r_member.mKey) : nullptr;
        if (!p_schema) {
            const JsonValue* p_more = rSchema.Find("additionalProperties");
            if (p_more && !(p_more->IsBool() && !p_more->mBool))
                continue;
            std::string known;
            if (p_properties)
                for (const JsonMember& r_known : p_properties->mMembers)
                    known += (known.empty() ? "" : ", ") + r_known.mKey;
            mcp_refuse("unknown argument '" + r_member.mKey + "' (known: " + known + ")");
        }
        if (!mcp_matches(*p_schema, r_member.mValue))
            mcp_refuse("argument '" + r_member.mKey + "' must be " + mcp_type_words(*p_schema));
    }
    if (const JsonValue* p_required = rSchema.Find("required"))
        for (const JsonValue& r_name : p_required->mItems)
            if (!rArguments.Find(r_name.mString))
                mcp_refuse("argument '" + r_name.mString + "' is required");
}

std::size_t mcp_make_strict(JsonValue& rValue) {
    if (rValue.IsNumber() && !rValue.mIsInteger && !std::isfinite(rValue.mNumber)) {
        rValue = JsonValue::Null();
        return 1;
    }
    if (rValue.mItems.size() > kMcpMaxArray &&
        std::none_of(rValue.mItems.begin(), rValue.mItems.end(),
                     [](const JsonValue& rItem) { return rItem.IsObject() || rItem.IsArray(); })) {
        JsonValue cut = JsonValue::Object();
        cut.Add("truncated", JsonValue::Boolean(true));
        cut.Add("size", mcp_count(rValue.mItems.size()));
        rValue.mItems.resize(kMcpPreview);
        cut.Add("preview", std::move(rValue));
        rValue = std::move(cut);
    }
    std::size_t count = 0;
    for (JsonValue& r_item : rValue.mItems)
        count += mcp_make_strict(r_item);
    for (JsonMember& r_member : rValue.mMembers)
        count += mcp_make_strict(r_member.mValue);
    return count;
}

}  // namespace meshioplusplus::detail
