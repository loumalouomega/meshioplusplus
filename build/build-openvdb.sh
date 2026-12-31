#!/bin/sh
# build-openvdb.sh -- build the pinned OpenVDB (Apache-2.0) as a static library
# for the .vdb provider (-DMESHIOPLUSPLUS_WITH_OPENVDB=ON, doc/formats/openvdb.md)
# and the meshioplusplus-openvdb add-on wheel.
#
#   build/build-openvdb.sh PREFIX [--jobs N] [--work DIR] [--force]
#
# Everything OpenVDB needs is built with it, static and position independent, so
# the add-on carries no library beside its extension: oneTBB (Apache-2.0),
# Blosc (BSD-3-Clause, with its own copies of LZ4, zstd and zlib) and zlib.
# Delayed loading is off, which is what would need Boost. Then configure
# meshio++ with -DMESHIOPLUSPLUS_WITH_OPENVDB=ON -DOPENVDB_ROOT=PREFIX.
#
# Like build-manifold.sh, a shell script and not CMake: meshio++'s CMake never
# downloads anything, it only finds an already-built dependency.

set -eu

. "$(dirname "$0")/deps-pins.sh"

PREFIX=""
FORCE="no"
JOBS=""
WORK=""

usage() {
    cat <<USAGE
Usage: build/build-openvdb.sh PREFIX [options]
  --work DIR       download and build directory (default: PREFIX/_work)
  --jobs N         parallel build jobs (default: all cores)
  --force          rebuild even when PREFIX already holds the library
Builds OpenVDB $OPENVDB_VERSION with oneTBB $ONETBB_VERSION, Blosc $BLOSC_VERSION and zlib $ZLIB_VERSION.
USAGE
}

while [ $# -gt 0 ]; do
    case "$1" in
        --work) WORK="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --force) FORCE="yes"; shift ;;
        -h|--help) usage; exit 0 ;;
        -*) echo "unknown option: $1" >&2; usage >&2; exit 2 ;;
        *) [ -z "$PREFIX" ] || { echo "one PREFIX only" >&2; exit 2; }; PREFIX="$1"; shift ;;
    esac
done
[ -n "$PREFIX" ] || { usage >&2; exit 2; }
mkdir -p "$PREFIX"
PREFIX=$(CDPATH= cd -- "$PREFIX" && (pwd -W 2>/dev/null || pwd))
[ -n "$WORK" ] || WORK="$PREFIX/_work"
mkdir -p "$WORK"
[ -n "$JOBS" ] || JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo "${NUMBER_OF_PROCESSORS:-2}")

if [ "$FORCE" = "no" ] && [ -f "$PREFIX/lib/cmake/OpenVDB/FindOpenVDB.cmake" ]; then
    echo "OpenVDB already installed in $PREFIX (use --force to rebuild)"
    exit 0
fi

sha256_of() {
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
    else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

# unpack NAME URL SHA256: a verified archive, unpacked in $WORK/NAME.
unpack() {
    if [ ! -f "$WORK/$1.tar.gz" ] || [ "$(sha256_of "$WORK/$1.tar.gz")" != "$3" ]; then
        curl -fsSL --retry 3 -o "$WORK/$1.tar.gz" "$2"
    fi
    got=$(sha256_of "$WORK/$1.tar.gz")
    if [ "$got" != "$3" ]; then
        echo "error: $2 is $got, expected $3" >&2
        exit 1
    fi
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$WORK/$1.tar.gz" -C "$WORK/$1" --strip-components=1
}

# Both architectures on macOS: the wheels are universal. Windows' static
# libraries use the dynamic runtime, the default, as the extension does.
OSX_ARGS=""
case "$(uname -s)" in
    Darwin) OSX_ARGS="-DCMAKE_OSX_ARCHITECTURES=x86_64;arm64 -DCMAKE_OSX_DEPLOYMENT_TARGET=${MACOSX_DEPLOYMENT_TARGET:-13.3}" ;;
esac

# cmake_build NAME [args]: configure, build and install $WORK/NAME.
cmake_build() {
    name="$1"; shift
    # shellcheck disable=SC2086 # OSX_ARGS is a deliberate word list
    cmake -S "$WORK/$name" -B "$WORK/build-$name" $OSX_ARGS \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="$PREFIX" \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DCMAKE_PREFIX_PATH="$PREFIX" \
        -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
        -DCMAKE_C_VISIBILITY_PRESET=hidden \
        -DCMAKE_CXX_VISIBILITY_PRESET=hidden \
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
        -DBUILD_SHARED_LIBS=OFF "$@"
    cmake --build "$WORK/build-$name" --config Release --parallel "$JOBS"
    cmake --install "$WORK/build-$name" --config Release
}

unpack zlib "https://github.com/madler/zlib/releases/download/v$ZLIB_VERSION/zlib-$ZLIB_VERSION.tar.gz" "$ZLIB_SHA256"
cmake_build zlib -DZLIB_BUILD_EXAMPLES=OFF
# zlib's CMake always builds the shared library too: keep the static one, under
# the name each platform's FindZLIB looks for first.
rm -f "$PREFIX"/lib/libz.so* "$PREFIX"/lib/libz*.dylib "$PREFIX"/bin/zlib*.dll "$PREFIX"/lib/zlib.lib
if [ -f "$PREFIX/lib/zlibstatic.lib" ]; then mv "$PREFIX/lib/zlibstatic.lib" "$PREFIX/lib/zlib.lib"; fi

unpack blosc "https://github.com/Blosc/c-blosc/archive/refs/tags/v$BLOSC_VERSION.tar.gz" "$BLOSC_SHA256"
cmake_build blosc -DBUILD_SHARED=OFF -DBUILD_STATIC=ON \
    -DBUILD_TESTS=OFF -DBUILD_FUZZERS=OFF -DBUILD_BENCHMARKS=OFF

unpack onetbb "https://github.com/uxlfoundation/oneTBB/archive/refs/tags/v$ONETBB_VERSION.tar.gz" "$ONETBB_SHA256"
# A universal build gives oneTBB's x86-only flags to the arm64 half as well.
TBB_APPLE="$WORK/onetbb/cmake/compilers/AppleClang.cmake"
sed 's/ -mrtm .*-mwaitpkg>)$/ "SHELL:-Xarch_x86_64 -mrtm" "SHELL:-Xarch_x86_64 -mwaitpkg")/' \
    "$TBB_APPLE" > "$TBB_APPLE.new"
mv "$TBB_APPLE.new" "$TBB_APPLE"
grep -q 'Xarch_x86_64 -mwaitpkg' "$TBB_APPLE" ||
    { echo "error: oneTBB's AppleClang.cmake is not as expected" >&2; exit 1; }
cmake_build onetbb -DTBB_TEST=OFF -DTBB_EXAMPLES=OFF -DTBB_STRICT=OFF \
    -DTBBMALLOC_BUILD=OFF -DTBB_DISABLE_HWLOC_AUTOMATIC_SEARCH=ON

# On Windows both install under names OpenVDB's find modules do not look for, and
# oneTBB's headers ask the linker for tbb12.lib by themselves unless told not to.
if [ -f "$PREFIX/lib/tbb12.lib" ]; then mv "$PREFIX/lib/tbb12.lib" "$PREFIX/lib/tbb.lib"; fi
if [ -f "$PREFIX/lib/libblosc.lib" ]; then mv "$PREFIX/lib/libblosc.lib" "$PREFIX/lib/blosc.lib"; fi
CXXFLAGS="${CXXFLAGS:-} -D__TBB_NO_IMPLICIT_LINKAGE=1"
export CXXFLAGS

unpack openvdb "https://github.com/AcademySoftwareFoundation/openvdb/archive/refs/tags/v$OPENVDB_VERSION.tar.gz" "$OPENVDB_SHA256"
cmake_build openvdb \
    -DOPENVDB_BUILD_CORE=ON -DOPENVDB_CORE_SHARED=OFF -DOPENVDB_CORE_STATIC=ON \
    -DOPENVDB_BUILD_BINARIES=OFF -DOPENVDB_BUILD_PYTHON_MODULE=OFF \
    -DOPENVDB_BUILD_UNITTESTS=OFF -DOPENVDB_BUILD_DOCS=OFF \
    -DOPENVDB_USE_DELAYED_LOADING=OFF -DUSE_EXPLICIT_INSTANTIATION=OFF \
    -DUSE_BLOSC=ON -DUSE_ZLIB=ON -DBLOSC_USE_STATIC_LIBS=ON -DZLIB_USE_STATIC_LIBS=ON \
    -DUSE_STATIC_DEPENDENCIES=ON -DTBB_ROOT="$PREFIX" -DBLOSC_ROOT="$PREFIX" -DZLIB_ROOT="$PREFIX"
echo "OpenVDB $OPENVDB_VERSION installed in $PREFIX"
