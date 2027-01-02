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
// What a file may expand to and which files it may name (roadmap 12.4): the limits
// of detail/read_limits.hpp, zlib and zip bombs, and HDF5 datasets and links.

#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
#include <zlib.h>
#endif

#include "meshioplusplus/detail/compressed_input.hpp"
#include "meshioplusplus/detail/zlib_inflate.hpp"
#include "meshioplusplus/exceptions.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/detail/hdf5_util.hpp"
#endif
#include "../../src/cpp/src/detail/read_limits.hpp"

using namespace meshioplusplus;
namespace fs = std::filesystem;

namespace {

/// Sets an environment variable for a scope.
class RrlEnv {
public:
    RrlEnv(const char* pName, const char* pValue) : mName(pName) { Set(pValue); }
    ~RrlEnv() { Set(nullptr); }
    RrlEnv(const RrlEnv&) = delete;
    RrlEnv& operator=(const RrlEnv&) = delete;

private:
    void Set(const char* pValue) {
#ifdef _WIN32
        _putenv_s(mName.c_str(), pValue ? pValue : "");
#else
        if (pValue)
            setenv(mName.c_str(), pValue, 1);
        else
            unsetenv(mName.c_str());
#endif
    }
    std::string mName;
};

std::string rrl_message(const auto& rRun) {
    try {
        rRun();
    } catch (const ReadError& r_error) {
        return r_error.what();
    }
    return "";
}

bool rrl_has(const std::string& rText, const char* pPart) {
    return rText.find(pPart) != std::string::npos;
}

fs::path rrl_dir(const char* pName) {
    const fs::path dir = fs::temp_directory_path() / (std::string("mio_rrl_") + pName);
    fs::remove_all(dir);
    fs::create_directories(dir / "in");
    return dir;
}

}  // namespace

TEST(ReaderResourceLimits, LimitIsTheFloorTheRatioOrTheVariable) {
    constexpr std::uint64_t most = std::numeric_limits<std::uint64_t>::max();
    EXPECT_EQ(detail::expansion_limit(0), detail::kReadLimitFloor);
    EXPECT_EQ(detail::expansion_limit(1U << 30), std::uint64_t{1100} << 30);
    EXPECT_EQ(detail::expansion_limit(most), most);
    {
        const RrlEnv env("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "3");
        EXPECT_EQ(detail::expansion_limit(most), std::uint64_t{3} << 20);
        EXPECT_NO_THROW(detail::check_expansion(3U << 20, 1, "x"));
        EXPECT_THROW(detail::check_expansion((3U << 20) + 1, 1, "x"), ReadError);
    }
    {
        const RrlEnv env("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "0");
        EXPECT_EQ(detail::expansion_limit(0), most);
    }
    const RrlEnv env("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "12 apples");
    EXPECT_EQ(detail::expansion_limit(0), detail::kReadLimitFloor);
}

TEST(ReaderResourceLimits, ExternalFilesStayInTheDirectory) {
    const fs::path dir = rrl_dir("names");
    std::ofstream(dir / "out.h5") << "x";
    const std::string file = (dir / "in" / "a.h5").string();
    EXPECT_TRUE(detail::external_file_allowed(file, "b.h5"));
    EXPECT_TRUE(detail::external_file_allowed(file, "sub/b.h5"));
    EXPECT_TRUE(detail::external_file_allowed(file, "sub/../b.h5"));
    EXPECT_FALSE(detail::external_file_allowed(file, "../out.h5"));
    EXPECT_FALSE(detail::external_file_allowed(file, "sub/../../out.h5"));
    EXPECT_FALSE(detail::external_file_allowed(file, (dir / "out.h5").string()));
    // HDF5 looks for the last component of an absolute name that is gone.
    EXPECT_TRUE(detail::external_file_allowed(file, (dir / "gone.h5").string()));
    {
        const RrlEnv env("MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS", "1");
        EXPECT_TRUE(detail::external_file_allowed(file, "../out.h5"));
    }
    fs::remove_all(dir);
}

#ifdef MESHIOPLUSPLUS_HAS_ZLIB
TEST(ReaderResourceLimits, ZlibAndGzipBombsStopAtTheLimit) {
    const std::vector<unsigned char> zeros(std::size_t{8} << 20, 0);
    for (const int window : {15, 31}) {
        z_stream z{};
        ASSERT_EQ(deflateInit2(&z, 9, Z_DEFLATED, window, 8, Z_DEFAULT_STRATEGY), Z_OK);
        std::string packed(1U << 16, '\0');
        z.next_in = const_cast<Bytef*>(zeros.data());
        z.avail_in = static_cast<uInt>(zeros.size());
        z.next_out = reinterpret_cast<Bytef*>(packed.data());
        z.avail_out = static_cast<uInt>(packed.size());
        ASSERT_EQ(deflate(&z, Z_FINISH), Z_STREAM_END);
        packed.resize(z.total_out);
        deflateEnd(&z);
        const auto run = [&]() -> std::size_t {
            if (window == 31)
                return detail::decompress_bytes(detail::Compression::Gzip, packed).size();
            return detail::zlib_inflate(packed, 15, nullptr, "test").size();
        };
        EXPECT_EQ(run(), zeros.size());
        const RrlEnv env("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "4");
        EXPECT_TRUE(rrl_has(rrl_message(run), "4 MiB allowed"));
    }
}
#endif

#ifdef MESHIOPLUSPLUS_HAS_HDF5
TEST(ReaderResourceLimits, Hdf5ReadsOnlyWhatIsStoredInItsDirectory) {
    const fs::path dir = rrl_dir("h5");
    const std::string path = (dir / "in" / "a.h5").string();
    for (const fs::path& r_where : {dir / "out.h5", dir / "in" / "beside.h5"}) {
        const h5::Hid file = h5::create_file(r_where.string());
        const h5::Hid group = h5::create_group(file, "g");
        NDArray values(DType::Float64, {4});
        for (std::size_t i = 0; i < 4; ++i)
            values.As<double>()[i] = static_cast<double>(i);
        h5::write_dataset(group, "d", values);
    }
    {
        const h5::Hid file = h5::create_file(path);
        H5Lcreate_external("beside.h5", "/g", file, "near", H5P_DEFAULT, H5P_DEFAULT);
        H5Lcreate_external("../out.h5", "/g", file, "far", H5P_DEFAULT, H5P_DEFAULT);
        // Chunks that were never written.
        const hsize_t dims = hsize_t{1} << 40;
        const hsize_t chunk = 1024;
        const h5::Hid space(H5Screate_simple(1, &dims, nullptr), H5Sclose);
        const h5::Hid plist(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
        H5Pset_chunk(plist, 1, &chunk);
        const h5::Hid empty(
            H5Dcreate2(file, "empty", H5T_IEEE_F64LE, space, H5P_DEFAULT, plist, H5P_DEFAULT),
            H5Dclose);
        ASSERT_TRUE(empty.Valid());
    }
    const h5::Hid file = h5::open_file_read(path);
    EXPECT_TRUE(h5::exists(file, "near/d"));
    EXPECT_EQ(h5::read_dataset(file, "near/d").Size(), 4U);
    for (const char* p_name : {"far/d", "far"}) {
        EXPECT_TRUE(rrl_has(rrl_message([&] { (void)h5::open_object(file, p_name); }),
                            "outside its own directory"));
    }
    EXPECT_TRUE(
        rrl_has(rrl_message([&] { (void)h5::read_dataset(file, "far/d"); }), "'../out.h5'"));
    EXPECT_TRUE(rrl_has(rrl_message([&] { (void)h5::find_group(file, "far"); }), "'../out.h5'"));
    EXPECT_TRUE(rrl_has(rrl_message([&] { h5::check_external_links(path); }), "'../out.h5'"));
    // A refusal does not outlive the call that met it.
    EXPECT_FALSE(h5::exists(file, "nowhere"));

    EXPECT_TRUE(
        rrl_has(rrl_message([&] { (void)h5::read_dataset(file, "empty"); }), "256 MiB allowed"));
    EXPECT_EQ(h5::read_dataset_rows(file, "empty", 5, 3).Size(), 3U);
    {
        const RrlEnv env("MESHIOPLUSPLUS_ALLOW_EXTERNAL_LINKS", "1");
        EXPECT_EQ(h5::read_dataset(file, "far/d").Size(), 4U);
    }
    fs::remove_all(dir);
}
#endif
