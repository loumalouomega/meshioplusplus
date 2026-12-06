#!/bin/sh
# tidy-diff.sh -- run the clang-tidy checks of .clang-tidy on the lines a change touches
# (roadmap 3.5.5); the pull-request gate behind the `tidy-diff` CI job.
#
#   ./tools/tidy-diff.sh [--base <rev>] [--build-dir <dir>] [-- <extra clang-tidy-diff args>]
#
# --base       diff against `git merge-base <rev> HEAD` (default: origin/master)
# --build-dir  reuse a configured tree with compile_commands.json (default: configure
#              build/tidy-diff with Clang, the SEQ backend and the C API, as
#              tools/include-cleanup.sh does)
#
# Findings on unchanged lines are ignored, so the existing debt recorded in tools/tidy/
# never blocks a change; a finding on a changed line fails (exit 1). Silence a false
# positive with `// NOLINT(<check>): <reason>` or `// NOLINTNEXTLINE(<check>): <reason>`.
# Only src/cpp/{src,include,cli} and bindings/ are analysed, never third_party.

set -eu

SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
SOURCE_DIR=$(dirname -- "$SCRIPT_DIR")
BASE=origin/master
BUILD_DIR=""

while [ $# -gt 0 ]; do
    case "$1" in
        --base) BASE="$2"; shift 2 ;;
        --build-dir) BUILD_DIR="$2"; shift 2 ;;
        --) shift; break ;;
        -h|--help) sed -n '2,15p' "$0"; exit 0 ;;
        *) echo "unknown option: $1" >&2; exit 1 ;;
    esac
done

TIDY_DIFF="${CLANG_TIDY_DIFF:-$(command -v clang-tidy-diff || command -v clang-tidy-diff.py || true)}"
if [ -z "$TIDY_DIFF" ]; then
    echo "error: clang-tidy-diff not found (install clang-tidy; set CLANG_TIDY_DIFF)" >&2
    exit 1
fi

if [ -z "$BUILD_DIR" ]; then
    BUILD_DIR="$SOURCE_DIR/build/tidy-diff"
    echo "tidy-diff: configuring compile database in $BUILD_DIR ..."
    cmake -S "$SOURCE_DIR" -B "$BUILD_DIR" -G Ninja \
        -DCMAKE_C_COMPILER="${CC:-clang}" -DCMAKE_CXX_COMPILER="${CXX:-clang++}" \
        -DCMAKE_CXX_SCAN_FOR_MODULES=OFF \
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
        -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF \
        -DMESHIOPLUSPLUS_BUILD_C_API=ON \
        -DMESHIOPLUSPLUS_BUILD_CLI=ON \
        -DMESHIOPLUSPLUS_PARALLEL_BACKEND=SEQ >/dev/null
fi
[ -f "$BUILD_DIR/compile_commands.json" ] || { echo "error: no compile_commands.json in $BUILD_DIR" >&2; exit 1; }

MERGE_BASE=$(git -C "$SOURCE_DIR" merge-base "$BASE" HEAD)
LOG=$(mktemp)
trap 'rm -f "$LOG"' EXIT

cd "$SOURCE_DIR"
git diff -U0 "$MERGE_BASE" -- 'src/cpp/src' 'src/cpp/include' 'src/cpp/cli' 'bindings' \
        ':(exclude)*third_party*' ':(exclude)src/single_include' ':(exclude)bindings/python' |
    "$TIDY_DIFF" -p1 -path "$BUILD_DIR" -quiet \
        -regex '.*\.(c|cc|cpp|cxx|h|hpp)$' "$@" >"$LOG" 2>&1 || true

# The R, Octave/MATLAB and WASM bindings include a toolchain header (R.h, mex.h,
# emscripten/*) that the job has no include path for: that is the environment, not a
# finding on a changed line, so it is not counted.
FINDINGS=$(grep -E '^[^ ]+:[0-9]+:[0-9]+: (warning|error):' "$LOG" |
    grep -Ev "error: '(R|Rinternals|mex|emscripten/[a-z_]+)\.h' file not found" || true)
if [ -n "$FINDINGS" ]; then
    echo "$FINDINGS"
    echo "tidy-diff: findings on changed lines (see above); fix them or NOLINT with a reason." >&2
    exit 1
fi
echo "tidy-diff: no findings on changed lines."
