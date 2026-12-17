#!/usr/bin/env bash
# Runs a command with a private TMPDIR, removed afterwards.
#
# CTest runs one process per GoogleTest case. Some test helpers reuse scratch
# names across processes, and formats such as EnSight emit fixed-name sidecars.
# CMAKE_TEST_LAUNCHER gives each native test its own temporary directory.
set -u
d=$(mktemp -d) || exit 1
TMPDIR="$d" "$@"
rc=$?
rm -rf "$d"
exit "$rc"
