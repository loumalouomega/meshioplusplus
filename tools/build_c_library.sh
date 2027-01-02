#!/bin/sh
# build_c_library.sh -- the C library of a release, as one folder that works wherever it
# is unpacked: what the R, Julia, Octave, Rust and Fortran bindings link or load.
#
#   tools/build_c_library.sh BUILD OUT
#
# BUILD is the configured and built tree of the release CLI, whose core the library
# reuses, with its static zlib, OpenCASCADE and C++ runtime; OUT receives the install
# tree (include, lib, and bin on Windows), the licences and a README. Ends by building
# a C99 program against OUT, moved elsewhere, and running it.
#
# Windows runs it in Git Bash.
set -eu

[ $# -eq 2 ] || { sed -n '2,13p' "$0" >&2; exit 2; }
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
BUILD=$1
mkdir -p "$2"
OUT=$(CDPATH= cd -- "$2" && pwd)
JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo "${NUMBER_OF_PROCESSORS:-2}")
# CMake on Windows wants C:/..., not Git Bash's /c/...
native() { (cd "$1" && { pwd -W 2>/dev/null || pwd; }); }

cmake "$BUILD" -DMESHIOPLUSPLUS_BUILD_C_API=ON -DCMAKE_INSTALL_LIBDIR=lib
cmake --build "$BUILD" --config Release -j "$JOBS" --target meshioplusplus_c_library
rm -rf "${OUT:?}"/*
cmake --install "$BUILD" --config Release --prefix "$(native "$OUT")" --component c

case "$(uname -s)" in
    Linux)
        lib=$(readlink -f "$OUT/lib/libmeshioplusplus.so")
        strip --strip-unneeded "$lib"
        if ldd "$lib" | grep -E 'libstdc\+\+|libgcc_s|libz\.so|libTK'; then
            echo "build_c_library: the library needs more than the C library" >&2
            exit 1
        fi
        extra=$(nm -D --defined-only "$lib" | awk '$2 != "A" && $NF !~ /^mio_/ {print $NF}')
        if [ -n "$extra" ]; then
            echo "build_c_library: the library exports more than its C interface:" >&2
            echo "$extra" | head >&2
            exit 1
        fi
        ;;
    Darwin)
        lib="$OUT/lib/libmeshioplusplus.dylib"
        strip -x "$lib"
        codesign --force --sign - "$(cd "$OUT/lib" && readlink libmeshioplusplus.dylib | sed "s|^|$OUT/lib/|")"
        if otool -L "$lib" | grep -iE 'libz\.|libTK'; then
            echo "build_c_library: the library needs more than the system's libraries" >&2
            exit 1
        fi
        ;;
esac

mkdir -p "$OUT/include/meshioplusplus/fortran" "$OUT/share/licenses/meshioplusplus"
cp "$ROOT/bindings/fortran/meshioplusplus.f90" "$OUT/include/meshioplusplus/fortran/"
cp "$ROOT/LICENSE" "$ROOT/LICENSE-BINARIES.md" "$ROOT/THIRD_PARTY_NOTICES.md" \
    "$OUT/share/licenses/meshioplusplus/"
for file in "${OCCT_PREFIX:-$ROOT/build/occt}"/share/licenses/opencascade/*; do
    [ -f "$file" ] && cp "$file" "$OUT/share/licenses/meshioplusplus/"
done
cat > "$OUT/README.md" <<'EOF'
# The meshio++ C library

Unpack this folder anywhere. It needs nothing but the system's C library (and on macOS its C++ one): OpenCASCADE, zlib and elsewhere the C++ runtime are inside. Formats that need HDF5 or netCDF are not in it, and it runs on one thread; a build from source has both.

| Language | How it finds the folder |
| --- | --- |
| C, C++ | `pkg-config --cflags --libs meshioplusplus` with `lib/pkgconfig` in `PKG_CONFIG_PATH`, or `find_package(meshioplusplus CONFIG COMPONENTS C)` with the folder in `CMAKE_PREFIX_PATH` |
| Fortran | compile `include/meshioplusplus/fortran/meshioplusplus.f90` with your program |
| R | `MESHIOPLUSPLUS_HOME=<folder> R CMD INSTALL ...` |
| Julia | `MESHIOPLUSPLUS_LIB=<folder>/lib/libmeshioplusplus.so` |
| Rust | `MESHIOPLUSPLUS_DIR=<folder>` |
| Octave, MATLAB | `MESHIOPLUSPLUS_HOME=<folder>` when building the package |

A program finds the library at run time through `LD_LIBRARY_PATH` (Linux), `DYLD_LIBRARY_PATH` (macOS) or `PATH` (Windows, `bin`), or an rpath of its own.

meshio++ is under the MIT licence; what is linked into the library is under the licences of `share/licenses/meshioplusplus`.
EOF

# Away from where it was installed, with CMake and, where it is, pkg-config.
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cp -R "$OUT" "$WORK/moved"
mkdir "$WORK/src"
cp "$ROOT/doc/examples/c_api_example.c" "$WORK/src/main.c"
cat > "$WORK/src/CMakeLists.txt" <<'EOF'
cmake_minimum_required(VERSION 3.18)
project(consumer C)
find_package(meshioplusplus CONFIG REQUIRED COMPONENTS C)
add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE meshioplusplus::meshioplusplus)
set_target_properties(consumer PROPERTIES C_STANDARD 99)
EOF
cmake -S "$(native "$WORK/src")" -B "$(native "$WORK")/b" \
    -DCMAKE_PREFIX_PATH="$(native "$WORK/moved")" > "$WORK/log"
cmake --build "$(native "$WORK")/b" --config Release >> "$WORK/log"
case "$(uname -s)" in
    Linux | Darwin) "$WORK/b/consumer" ;;
    *) PATH="$WORK/moved/bin:$PATH" "$WORK/b/Release/consumer.exe" ;;
esac
# Not on Windows, which has no rpath and where cc is not the compiler of the library.
case "$(uname -s)" in Linux | Darwin) unix=yes ;; *) unix= ;; esac
if [ -n "$unix" ] && command -v pkg-config > /dev/null 2>&1 && command -v cc > /dev/null 2>&1; then
    export PKG_CONFIG_PATH="$WORK/moved/lib/pkgconfig"
    # shellcheck disable=SC2046  # the flags are meant to word-split
    cc -std=c99 "$WORK/src/main.c" -o "$WORK/main" $(pkg-config --cflags --libs meshioplusplus) \
        -Wl,-rpath,"$WORK/moved/lib"
    "$WORK/main"
fi
echo "build_c_library: $OUT"
