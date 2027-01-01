#!/bin/sh
# build_cli_plugins.sh -- the Netgen and MMG plugins of the release CLI, as one
# folder that works wherever it is unpacked (roadmap 4.8.1).
#
#   tools/build_cli_plugins.sh BUILD OUT
#
# BUILD is the configured and built tree of the CLI, whose core the plugins reuse;
# OUT receives the plugins, the libraries they load, the licences and a README. The
# libraries come from build/build-netgen.sh and build/build-mmg.sh (without ELAS),
# in NETGEN_PREFIX and MMG_PREFIX (default: build/netgen-prefix, build/mmg-prefix).
# Ends by meshing and remeshing a cube with BUILD's CLI and OUT's plugins.
#
# Linux needs patchelf (the manylinux images have it); Windows runs it in Git Bash.
set -eu

[ $# -eq 2 ] || { sed -n '2,14p' "$0" >&2; exit 2; }
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
BUILD=$1
mkdir -p "$2"
OUT=$(CDPATH= cd -- "$2" && pwd)
NETGEN_PREFIX=${NETGEN_PREFIX:-$ROOT/build/netgen-prefix}
MMG_PREFIX=${MMG_PREFIX:-$ROOT/build/mmg-prefix}
JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo "${NUMBER_OF_PROCESSORS:-2}")
. "$ROOT/build/deps-pins.sh"

sh "$ROOT/build/build-netgen.sh" "$NETGEN_PREFIX" --jobs "$JOBS"
sh "$ROOT/build/build-mmg.sh" "$MMG_PREFIX" --jobs "$JOBS"

# CMake on Windows wants C:/..., not Git Bash's /c/...
native() { (cd "$1" && { pwd -W 2>/dev/null || pwd; }); }
cmake "$BUILD" -DMESHIOPLUSPLUS_BUILD_PLUGINS=ON \
    -DNETGEN_ROOT="$(native "$NETGEN_PREFIX")" -DMESHIOPLUSPLUS_NETGEN_VERSION="$NETGEN_VERSION" \
    -Dmmg_DIR="$(native "$MMG_PREFIX")/lib/cmake/mmg" \
    -DMESHIOPLUSPLUS_PLUGIN_DIR="$(native "$BUILD")/plugins"
cmake --build "$BUILD" --config Release -j "$JOBS" \
    --target meshioplusplus_plugin_netgen meshioplusplus_plugin_mmg

# The plugins, then the libraries beside them, under the names they are loaded by.
rm -f "$OUT"/*
copy() { for f in "$@"; do [ -f "$f" ] && cp -L "$f" "$OUT/"; done; return 0; }
for name in meshioplusplus_plugin_netgen meshioplusplus_plugin_mmg; do
    copy "$BUILD/plugins/$name.so" "$BUILD/plugins/$name.dylib" "$BUILD/plugins/Release/$name.dll"
done
CLI="$BUILD/meshioplusplus"
case "$(uname -s)" in
    Linux)
        needed() { patchelf --print-needed "$1"; }
        for plugin in "$OUT"/meshioplusplus_plugin_*.so; do
            patchelf --set-rpath '$ORIGIN' "$plugin"
        done
        # A library brings its own: nglib needs ngcore.
        found=1
        while [ $found = 1 ]; do
            found=0
            for file in "$OUT"/*.so*; do
                for name in $(needed "$file"); do
                    [ -f "$OUT/$name" ] && continue
                    for dir in "$NETGEN_PREFIX/lib" "$NETGEN_PREFIX/lib64" "$MMG_PREFIX/lib"; do
                        [ -f "$dir/$name" ] || continue
                        cp -L "$dir/$name" "$OUT/$name"
                        chmod u+w "$OUT/$name"
                        patchelf --set-rpath '$ORIGIN' "$OUT/$name"
                        found=1
                        break
                    done
                done
            done
        done
        strip --strip-unneeded "$OUT"/*.so*
        ;;
    Darwin)
        found=1
        while [ $found = 1 ]; do
            found=0
            for file in "$OUT"/*.dylib; do
                for ref in $(otool -L "$file" | awk 'NR > 1 {print $1}' | sort -u); do
                    name=$(basename "$ref")
                    for dir in "$NETGEN_PREFIX/lib" "$MMG_PREFIX/lib"; do
                        [ -f "$dir/$name" ] || continue
                        if [ ! -f "$OUT/$name" ]; then
                            cp -L "$dir/$name" "$OUT/$name"
                            chmod u+w "$OUT/$name"
                            install_name_tool -id "@loader_path/$name" "$OUT/$name"
                            found=1
                        fi
                        install_name_tool -change "$ref" "@loader_path/$name" "$file"
                        break
                    done
                done
            done
        done
        # Editing a load command invalidates the signature that arm64 requires.
        codesign --force --sign - "$OUT"/*.dylib
        ;;
    *)
        # The loader looks for a DLL's own DLLs in its folder (detail/dynlib.cpp).
        copy "$NETGEN_PREFIX"/bin/*.dll "$MMG_PREFIX"/bin/*mmg*.dll
        CLI="$BUILD/Release/meshioplusplus.exe"
        ;;
esac

cp "$ROOT/LICENSE" "$ROOT/LICENSE-BINARIES.md" "$ROOT/THIRD_PARTY_NOTICES.md" "$OUT/"
cp "$ROOT/packages/python/meshioplusplus-netgen/COPYING.LESSER" "$OUT/COPYING.LESSER-netgen"
cp "$ROOT/packages/python/meshioplusplus-mmg/COPYING.LESSER" "$OUT/COPYING.LESSER-mmg"
cp "$ROOT/packages/python/meshioplusplus-mmg/COPYING" "$OUT/COPYING-mmg"
cat > "$OUT/README.md" <<EOF
# Netgen and MMG for the meshio++ command line

Unpack this folder anywhere and name it in \`MESHIOPLUSPLUS_PLUGIN_PATH\`:

    MESHIOPLUSPLUS_PLUGIN_PATH=/path/to/this/folder meshioplusplus --version

The \`providers:\` line then says \`Netgen yes, MMG yes\`; \`tetrahedralize\` has the \`netgen\` backend, and \`adapt\`, \`discretize-levelset\` and \`mesh-domain\` work. The same folder serves the C API library and Python. See https://github.com/loumalouomega/meshioplusplus/blob/main/doc/cli.md#provider-plugins.

## Licences and relinking

- \`meshioplusplus_plugin_netgen\` and \`meshioplusplus_plugin_mmg\` are part of meshio++, under the MIT licence (\`LICENSE\`).
- nglib and ngcore are Netgen $NETGEN_VERSION, commit $NETGEN_COMMIT, unmodified, under the LGPL-2.1 (\`COPYING.LESSER-netgen\`): https://github.com/NGSolve/netgen
- libmmg is MMG $MMG_VERSION, unmodified and built without ELAS, under the LGPL-3.0 (\`COPYING.LESSER-mmg\` and \`COPYING-mmg\`): https://github.com/MmgTools/mmg

The plugins load these libraries dynamically from this folder: replace a library with your own build of a compatible version and the plugin uses it. \`build/build-netgen.sh\`, \`build/build-mmg.sh\` and \`tools/build_cli_plugins.sh\` in the meshio++ repository, at the tag of this release, rebuild all of it.
EOF

# From another folder and by a relative path: nothing may depend on the build's.
SMOKE=$(mktemp -d)
CLI=$(CDPATH= cd -- "$(dirname -- "$CLI")" && pwd)/$(basename "$CLI")
printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\nf 1 4 3\nf 1 3 2\nf 5 6 7\nf 5 7 8\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\nf 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\n' > "$SMOKE/cube.obj"
cp -R "$OUT" "$SMOKE/plugins"
(
    cd "$SMOKE"
    export MESHIOPLUSPLUS_PLUGIN_PATH=plugins
    "$CLI" --version | tee version.txt
    grep -qE 'Netgen yes, MMG yes' version.txt
    "$CLI" tetrahedralize cube.obj tets.vtu --backend netgen
    "$CLI" adapt tets.vtu fine.vtu --hsiz 0.2
    if "$CLI" move tets.vtu moved.vtu --displacement d --moving m 2> error.txt; then
        echo "error: the MMG of a release must not have ELAS (GPL-3.0)" >&2
        exit 1
    fi
    grep -q ELAS error.txt || { cat error.txt >&2; exit 1; }
)
rm -rf "$SMOKE"
ls -l "$OUT"
echo "build_cli_plugins: $OUT works"
