#!/usr/bin/env bash
# Generate or check src/python/meshioplusplus/_core.pyi from the built
# meshioplusplus._core extension using pybind11-stubgen (roadmap 3.7.1).
#
# Usage:
#   tools/gen_core_stubs.sh           # regenerate src/python/meshioplusplus/_core.pyi
#   tools/gen_core_stubs.sh --check   # exit non-zero if committed _core.pyi is stale
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON="${PYTHON:-python3}"
CHECK=0
if [ "${1:-}" = "--check" ]; then
    CHECK=1
fi

TMPDIR_STUB="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_STUB"' EXIT

"$PYTHON" -m pybind11_stubgen meshioplusplus._core \
    --output-dir "$TMPDIR_STUB" \
    --ignore-all-errors

GENERATED="$TMPDIR_STUB/meshioplusplus/_core.pyi"
if [ ! -f "$GENERATED" ]; then
    GENERATED="$TMPDIR_STUB/meshioplusplus/_core/__init__.pyi"
fi
if [ ! -f "$GENERATED" ]; then
    echo "gen_core_stubs.sh: pybind11-stubgen did not produce _core.pyi" >&2
    exit 1
fi

if "$PYTHON" -m isort --version >/dev/null 2>&1; then
    "$PYTHON" -m isort --profile black --quiet "$GENERATED"
fi
if "$PYTHON" -m black --version >/dev/null 2>&1; then
    "$PYTHON" -m black --quiet "$GENERATED"
fi

TARGET="$REPO_ROOT/src/python/meshioplusplus/_core.pyi"

if [ "$CHECK" -eq 1 ]; then
    if [ ! -f "$TARGET" ]; then
        echo "gen_core_stubs.sh: $TARGET is missing; run tools/gen_core_stubs.sh" >&2
        exit 1
    fi
    if ! diff -u "$TARGET" "$GENERATED"; then
        echo "gen_core_stubs.sh: $TARGET is stale; run tools/gen_core_stubs.sh" >&2
        exit 1
    fi
    echo "gen_core_stubs.sh: $TARGET is up to date."
else
    cp "$GENERATED" "$TARGET"
    echo "gen_core_stubs.sh: wrote $TARGET ($(wc -l < "$TARGET") lines)."
fi
