#!/bin/sh
# build-manifold.sh -- build the pinned Manifold (Apache-2.0) as a static
# library for the optional surface boolean provider
# (-DMESHIOPLUSPLUS_WITH_MANIFOLD=ON, roadmap 9.1; doc/mesh_boolean.md).
#
#   build/build-manifold.sh PREFIX [--jobs N] [--work DIR] [--force] [--shared]
#
# Manifold is built without TBB (its sequential backend), without Clipper2's
# cross-section support, Python or JS bindings, so the only dependency is a
# C++17 compiler. --shared builds the shared library the meshioplusplus-manifold
# add-on wheel ships. Then configure meshio++ with
# -DMESHIOPLUSPLUS_WITH_MANIFOLD=ON -DMANIFOLD_ROOT=PREFIX
# (or CMAKE_PREFIX_PATH=PREFIX).
#
# Like build-occt.sh, a shell script and not CMake: meshio++'s CMake never
# downloads anything, it only finds an already-built dependency.

set -eu

. "$(dirname "$0")/deps-pins.sh"

PREFIX=""
FORCE="no"
SHARED="OFF"
JOBS=""
WORK=""

usage() {
    cat <<USAGE
Usage: build/build-manifold.sh PREFIX [options]
  --work DIR       download and build directory (default: PREFIX/_work)
  --jobs N         parallel build jobs (default: all cores)
  --shared         build a shared library (default: static, position independent)
  --force          rebuild even when PREFIX already holds the library
Builds Manifold $MANIFOLD_VERSION without TBB, cross sections or bindings.
USAGE
}

while [ $# -gt 0 ]; do
    case "$1" in
        --work) WORK="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --shared) SHARED="ON"; shift ;;
        --force) FORCE="yes"; shift ;;
        -h|--help) usage; exit 0 ;;
        -*) echo "unknown option: $1" >&2; usage >&2; exit 2 ;;
        *) [ -z "$PREFIX" ] || { echo "one PREFIX only" >&2; exit 2; }; PREFIX="$1"; shift ;;
    esac
done
[ -n "$PREFIX" ] || { usage >&2; exit 2; }
mkdir -p "$PREFIX"
PREFIX=$(CDPATH= cd -- "$PREFIX" && pwd)
[ -n "$WORK" ] || WORK="$PREFIX/_work"
mkdir -p "$WORK"
[ -n "$JOBS" ] || JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo "${NUMBER_OF_PROCESSORS:-2}")

if [ "$FORCE" = "no" ] && [ -f "$PREFIX/lib/cmake/manifold/manifoldConfig.cmake" ]; then
    echo "Manifold already installed in $PREFIX (use --force to rebuild)"
    exit 0
fi

SRC="$WORK/manifold-$MANIFOLD_VERSION"
if [ ! -d "$SRC/.git" ]; then
    rm -rf "$SRC"
    git clone --depth 1 --branch "v$MANIFOLD_VERSION" https://github.com/elalish/manifold.git "$SRC"
fi
got=$(git -C "$SRC" rev-parse HEAD)
if [ "$got" != "$MANIFOLD_COMMIT" ]; then
    echo "Manifold v$MANIFOLD_VERSION resolved to $got, expected $MANIFOLD_COMMIT" >&2
    exit 1
fi

# macOS: both architectures. The wheels are universal and the extension links
# with dynamic lookup, so a one-architecture libmanifold only fails at import
# ("symbol not found in flat namespace" under the x86_64 slice).
OSX_ARGS=""
case "$(uname -s)" in
    Darwin) OSX_ARGS="-DCMAKE_OSX_ARCHITECTURES=x86_64;arm64 -DCMAKE_OSX_DEPLOYMENT_TARGET=${MACOSX_DEPLOYMENT_TARGET:-13.3}" ;;
esac

# shellcheck disable=SC2086 # OSX_ARGS is a deliberate word list
cmake -S "$SRC" -B "$WORK/build-manifold" $OSX_ARGS \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DBUILD_SHARED_LIBS="$SHARED" \
    -DMANIFOLD_PAR=OFF \
    -DMANIFOLD_CROSS_SECTION=OFF \
    -DMANIFOLD_TEST=OFF \
    -DMANIFOLD_PYBIND=OFF \
    -DMANIFOLD_JSBIND=OFF \
    -DMANIFOLD_CBIND=OFF \
    -DMANIFOLD_EXPORT=OFF \
    -DMANIFOLD_DEBUG=OFF
cmake --build "$WORK/build-manifold" --config Release --parallel "$JOBS"
cmake --install "$WORK/build-manifold" --config Release
echo "Manifold $MANIFOLD_VERSION installed in $PREFIX"
