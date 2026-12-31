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
 * @file formats/openfoam_internal.hpp
 * @brief Internal types and helpers shared across the OpenFOAM format units.
 *
 * Format-private (not installed).
 */

// System includes
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/file_source.hpp"
#include "face_cells_common.hpp"

namespace meshioplusplus::detail::openfoam_detail {

using Face = std::vector<std::int64_t>;
using face_cells::P3;

struct FoamFormat {
    bool mBinary = false;
    int mLabelBytes = 8;
    int mScalarBytes = 8;
};

class FoamText {
public:
    explicit FoamText(detail::FileSource Source) : mSource(std::move(Source)) {}
    explicit FoamText(std::string Inflated) : mInflated(std::move(Inflated)) {}
    std::string_view View() const {
        return mSource ? mSource->View() : std::string_view(mInflated);
    }

private:
    std::optional<detail::FileSource> mSource;
    std::string mInflated;
};

struct Patch {
    std::string mName;
    std::string mType;
    std::int64_t mNFaces = 0;
    std::int64_t mStartFace = 0;
};

struct Zone {
    std::string mName;
    std::vector<std::int64_t> mIds;
    std::vector<std::uint8_t> mFlip = {};  ///< a face zone's `flipMap`, or empty
};

/// A list whose bracket follows its count (`4(1 2 3 4)`, `4{0}`); see `foam_short_list`.
struct FoamShortList {
    std::int64_t mCount = 0;
    bool mUniform = false;
    std::string_view mInside;  ///< between the brackets
};

struct FlatFaces {
    std::vector<std::size_t> mOffsets{0};
    std::vector<std::int64_t> mNodes;
    std::size_t NumFaces() const { return mOffsets.size() - 1; }
    std::span<const std::int64_t> Face(std::size_t i) const {
        return {mNodes.data() + mOffsets[i], mOffsets[i + 1] - mOffsets[i]};
    }
    void Push(std::span<const std::int64_t> rIds) {
        mNodes.insert(mNodes.end(), rIds.begin(), rIds.end());
        mOffsets.push_back(mNodes.size());
    }
    void Reserve(std::size_t NumFacesHint, std::size_t AvgNodes = 4) {
        mOffsets.reserve(NumFacesHint + 1);
        mNodes.reserve(NumFacesHint * AvgNodes);
    }
};

struct RawPolyMesh {
    P3 mPoints;
    FlatFaces mFaces;
    std::vector<std::int64_t> mOwner;
    std::vector<std::int64_t> mNeighbour;
    std::vector<Patch> mBoundary;
    std::vector<std::vector<std::pair<std::size_t, std::int64_t>>> mBoundarySource;
    std::vector<std::int64_t> mFaceOfGlobal;
};

struct FoamFieldClass {
    int mComponents = 0;
    bool mIsPoint = false;
    bool mSupported = true;
};

struct FoamField {
    bool mUniform = false;
    std::int64_t mCount = 0;
    std::vector<double> mFlat;
};

struct FoamPatchField {
    std::string mName;
    FoamField mValue;
};

struct FoamTimeDir {
    double mValue = 0.0;
    std::string mName;
};

template <typename T>
T read_le(const char* pP) {
    T v;
    std::memcpy(&v, pP, sizeof(T));
    if constexpr (std::endian::native == std::endian::big) {
        auto* b = reinterpret_cast<std::uint8_t*>(&v);
        for (std::size_t i = 0; i < sizeof(T) / 2; ++i)
            std::swap(b[i], b[sizeof(T) - 1 - i]);
    }
    return v;
}

bool foam_file_exists(const std::filesystem::path& rPath);
FoamText read_whole(const std::string& rPath);
FoamFormat detect_format(std::string_view rRaw);
std::string foam_header_class(std::string_view Raw);
std::size_t foam_body_start(std::string_view Raw);
std::optional<FoamShortList> foam_short_list(std::string_view Body);
std::vector<double> foam_list_numbers(std::string_view Inside);
std::string strip_comments_and_header(std::string_view rText);
std::pair<std::int64_t, std::size_t> data_start(std::string_view rRaw);
int foam_number_width(std::string_view Raw, std::size_t Start, std::int64_t Count,
                      std::size_t PerEntry, int Declared, int First);
void foam_check_binary_extent(std::string_view rRaw, std::size_t Start, std::int64_t Count,
                              std::size_t EntryBytes, const char* pWhat);
std::vector<std::array<double, 3>> read_points(const std::filesystem::path& rPath);
std::vector<std::int64_t> read_int_list(const std::filesystem::path& rPath);
void foam_check_polymesh(const RawPolyMesh& rRaw);
RawPolyMesh read_raw_polymesh(const std::filesystem::path& rPoly);
std::vector<std::size_t> foam_processor_ids(const std::filesystem::path& rCaseRoot);
bool foam_collated_dir(const std::filesystem::path& rCaseRoot, std::filesystem::path& rOutDir,
                       std::size_t& rNProcs);
std::vector<std::string_view> foam_parse_collated_blocks(std::string_view rBuf,
                                                         std::size_t ExpectedN = 0);

/// RAII uncollated view of an OpenFOAM `processors<N>/` (`decomposedBlockData`) case.
struct CollatedCase {
    std::filesystem::path mRoot;
    CollatedCase() = default;
    CollatedCase(const std::filesystem::path& rCollatedDir, std::size_t NProcs);
    ~CollatedCase();
    CollatedCase(const CollatedCase&) = delete;
    CollatedCase& operator=(const CollatedCase&) = delete;
    CollatedCase(CollatedCase&& rOther) noexcept : mRoot(std::move(rOther.mRoot)) {
        rOther.mRoot.clear();
    }
    CollatedCase& operator=(CollatedCase&& rOther) noexcept {
        if (this != &rOther) {
            Reset();
            mRoot = std::move(rOther.mRoot);
            rOther.mRoot.clear();
        }
        return *this;
    }
    void Reset();
};

RawPolyMesh reconstruct_decomposed(const std::filesystem::path& rCaseRoot,
                                   const std::vector<std::size_t>& rProcIds);
std::vector<Zone> foam_read_zones(const std::filesystem::path& rPoly, const char* pFile,
                                  const char* pKey);
std::vector<Zone> foam_read_decomposed_zones(const std::filesystem::path& rCaseRoot,
                                             const std::vector<std::size_t>& rProcIds,
                                             const char* pFile, const char* pKey,
                                             const char* pAddressing,
                                             const std::vector<std::int64_t>* pFaceOfGlobal);
FoamFieldClass foam_field_class(const std::string& rClass);
FoamField foam_read_internal_field(const std::filesystem::path& rPath, int components);
std::vector<FoamPatchField> foam_read_boundary_field(const std::filesystem::path& rPath,
                                                     int Components);
bool foam_parse_time_dir_name(const std::string& rName, double& rValue);
std::vector<FoamTimeDir> foam_time_dirs(const std::filesystem::path& rCaseRoot,
                                        const std::string& rRegion = {});
std::vector<std::string> foam_field_files(const std::filesystem::path& rTimeDir);
FoamField foam_read_decomposed_field(const std::filesystem::path& rCaseRoot,
                                     const std::vector<std::size_t>& rProcs,
                                     const std::string& rTime, const std::string& rName,
                                     int Components, bool IsPoint, std::int64_t NumGlobal);
std::string foam_field_file_class(const std::filesystem::path& rPath);

}  // namespace meshioplusplus::detail::openfoam_detail
