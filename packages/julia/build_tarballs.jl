# Kept in meshio++'s repository and written out for Yggdrasil by
# tools/gen_registry_manifests.py, which fills the version and the checksum in.

# The C library of meshio++ for Julia: `meshioplusplus_jll`, which the package
# MeshioPlusPlus loads. Built by BinaryBuilder in a checkout of JuliaPackaging/Yggdrasil:
#     julia --project=.ci M/meshioplusplus/build_tarballs.jl --verbose --debug x86_64-linux-gnu-cxx11
using BinaryBuilder, Pkg

name = "meshioplusplus"
version = v"@VERSION@"

sources = [
    ArchiveSource(
        "https://files.pythonhosted.org/packages/source/m/meshioplusplus/meshioplusplus-@VERSION@.tar.gz",
        "@SHA256@",
    ),
]

script = raw"""
cd ${WORKSPACE}/srcdir/meshioplusplus-*
cmake -S . -B build -G Ninja \
    -DCMAKE_INSTALL_PREFIX=${prefix} \
    -DCMAKE_TOOLCHAIN_FILE=${CMAKE_TARGET_TOOLCHAIN} \
    -DCMAKE_BUILD_TYPE=Release \
    -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF \
    -DMESHIOPLUSPLUS_BUILD_C_API=ON \
    -DMESHIOPLUSPLUS_PARALLEL_BACKEND=THREADS \
    -DMESHIOPLUSPLUS_PREFER_STATIC_DEPS=OFF \
    -DMESHIOPLUSPLUS_WITH_EIGEN=OFF \
    -DMESHIOPLUSPLUS_WITH_OCCT=OFF \
    -DMESHIOPLUSPLUS_WITH_HDF5=ON \
    -DMESHIOPLUSPLUS_WITH_NETCDF=ON \
    -DMESHIOPLUSPLUS_WITH_ZLIB=ON \
    -DMESHIOPLUSPLUS_WITH_ZSTD=ON \
    -DMESHIOPLUSPLUS_WITH_LZ4=ON \
    -DMESHIOPLUSPLUS_WITH_LZMA=ON \
    -DMESHIOPLUSPLUS_WITH_BZIP2=ON
cmake --build build --parallel ${nproc}
cmake --install build
install_license LICENSE THIRD_PARTY_NOTICES.md
"""

# The library is not tested on 32-bit systems and FreeBSD, which BinaryBuilder offers too.
platforms = filter(supported_platforms()) do platform
    return nbits(platform) == 64 && !Sys.isfreebsd(platform)
end
platforms = expand_cxxstring_abis(platforms)

products = [
    LibraryProduct("libmeshioplusplus", :libmeshioplusplus),
]

# HDF5_jll changes its library's major version between minor releases: pin it to the one
# that NetCDF_jll was built with.
dependencies = [
    Dependency("Bzip2_jll"),
    Dependency("CompilerSupportLibraries_jll"),
    Dependency("HDF5_jll"),
    Dependency("Lz4_jll"),
    Dependency("NetCDF_jll"),
    Dependency("XZ_jll"),
    Dependency("Zlib_jll"),
    Dependency("Zstd_jll"),
]

# The core is C++20; GCC 11 is the oldest compiler it is tested with.
build_tarballs(
    ARGS, name, version, sources, script, platforms, products, dependencies;
    julia_compat="1.9", preferred_gcc_version=v"12",
)
