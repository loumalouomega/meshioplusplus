#!/bin/sh
# cli_c_plugin_smoke.sh -- a pure C99 plugin (tests/cpp/plugin/fake_c_plugin.c), built
# on its own, loads into the given native CLI: it meshes, its errors are the CLI's, a
# result that makes no sense is refused, and none of it ends the process.
#
#   sh tests/cli_c_plugin_smoke.sh path/to/meshioplusplus
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
CLI=$(CDPATH= cd -- "$(dirname -- "$1")" && pwd)/$(basename "$1")
WORK=$(mktemp -d)
native() { (cd "$1" && { pwd -W 2>/dev/null || pwd; }); }
cmake -S "$(native "$ROOT")/tests/cpp/plugin" -B "$(native "$WORK")/build" > "$WORK/configure.log"
cmake --build "$(native "$WORK")/build" --config Release > "$WORK/build.log"

cd "$WORK"
export MESHIOPLUSPLUS_PLUGIN_PATH=build/plugins
printf 'v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 3 2\nf 1 2 4\nf 1 4 3\nf 2 3 4\n' > tet.obj

refuses() {  # refuses MESSAGE ARGUMENTS...: exit status 1 and that message, not a crash
    message=$1
    shift
    status=0
    "$CLI" "$@" 2> error.txt || status=$?
    [ "$status" = 1 ] && grep -q "$message" error.txt && return 0
    echo "error: '$*' ended with $status:" >&2
    cat error.txt >&2
    exit 1
}

"$CLI" --version | grep 'c-tet'
"$CLI" tetrahedralize tet.obj tets.vtu --backend c-tet
refuses 'c-tet: no grading of 0.95' tetrahedralize tet.obj no.vtu --backend c-tet --grading 0.95
"$CLI" adapt tets.vtu twice.vtu --hsiz 2
refuses '13 is unlucky' adapt tets.vtu no.vtu --hsiz 13
refuses 'names what it does not have' adapt tets.vtu no.vtu --hsiz 14
"$CLI" view tets.vtu --backend c-viewer --name box | grep 'box: 5 points, kind auto'
"$CLI" screenshot tets.vtu shot.txt --size 64x48 && grep '64x48' shot.txt
refuses 'c-viewer: nothing to show' view tets.vtu --backend c-viewer --color-by missing
refuses 'c-vdb: no such file' convert missing.vdb no.vtu
rm -rf "$WORK"
echo "cli_c_plugin_smoke: OK"
