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
#include <array>
#include <filesystem>
#include <string>
#include <string_view>
#include <system_error>

// Project includes
#include "cgns_adf.hpp"
#include "subprocess.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/format_compat.hpp"
#include "meshioplusplus/exceptions.hpp"

#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB
// External includes
#include <cgns_io.h>
#endif

namespace meshioplusplus::detail {

bool cgns_is_adf(const std::string& rPath) {
    // The first record is "@(#)ADF Database Version ...", its first four characters with the
    // high bit set in the files of later versions.
    constexpr std::string_view what = "ADF Database";
    std::array<char, 4 + what.size()> head{};
    auto in = make_classic_ifstream(rPath, std::ios::binary);
    in.read(head.data(), head.size());
    return in && std::string_view(head.data() + 4, what.size()) == what;
}

#ifdef MESHIOPLUSPLUS_HAS_CGNSLIB

namespace {

[[noreturn]] void cgns_adf_fail(const std::string& rPath) {
    std::array<char, CGIO_MAX_ERROR_LENGTH + 1> text{};
    cgio_error_message(text.data());
    throw ReadError(
        format_compat("CGNS: cgnslib cannot read the ADF file '{}': {}", rPath, text.data()));
}

/// One of cgnslib's low-level file handles.
class CgioFile {
public:
    CgioFile(const std::string& rPath, int Mode, int Type) {
        mOpen = cgio_open_file(rPath.c_str(), Mode, Type, &mId) == 0;
    }
    ~CgioFile() { Close(); }
    CgioFile(const CgioFile&) = delete;
    CgioFile& operator=(const CgioFile&) = delete;

    bool IsOpen() const { return mOpen; }
    int Id() const { return mId; }
    bool Close() {
        const bool closed = !mOpen || cgio_close_file(mId) == 0;
        mOpen = false;
        return closed;
    }

private:
    int mId = 0;
    bool mOpen = false;
};

}  // namespace

CgnsHdf5Copy::CgnsHdf5Copy(const std::string& rPath) : mDirectory(make_temp_dir("cgns")) {
    mPath = (std::filesystem::path(mDirectory) / "copy.cgns").string();
    try {
        CgioFile from(rPath, CGIO_MODE_READ, CGIO_FILE_NONE);
        if (!from.IsOpen())
            cgns_adf_fail(rPath);
        CgioFile to(mPath, CGIO_MODE_WRITE, CGIO_FILE_HDF5);
        // A link's target is copied in its place: the copy lies in another directory.
        if (!to.IsOpen() || cgio_copy_file(from.Id(), to.Id(), 1) != 0 || !to.Close())
            cgns_adf_fail(rPath);
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove_all(mDirectory, ignored);
        throw;
    }
}

#else

CgnsHdf5Copy::CgnsHdf5Copy(const std::string& rPath) {
    throw ReadError(format_compat(
        "CGNS: '{}' is an ADF container, which this build cannot read: it has no cgnslib (rebuild "
        "with -DMESHIOPLUSPLUS_WITH_CGNSLIB=ON and CGNS_ROOT pointing at an install, or convert "
        "the file with cgnslib's `cgnsconvert -h`)",
        rPath));
}

#endif

CgnsHdf5Copy::~CgnsHdf5Copy() {
    std::error_code ignored;
    std::filesystem::remove_all(mDirectory, ignored);
}

}  // namespace meshioplusplus::detail
