#!/bin/bash
# Run the reader fuzz target over every registry format (doc/fuzzing.md).
#
#   tools/fuzz/run_campaign.sh BUILD_DIR SEEDS_DIR OUT_DIR [SECONDS_PER_FORMAT]
#
# BUILD_DIR holds meshioplusplus_fuzz_read and meshioplusplus_fuzz_replay (a
# --fuzzers tree); SEEDS_DIR is tools/fuzz/seed_corpus.py's output. Each format
# runs for SECONDS_PER_FORMAT (default 60) with its dictionary when one exists;
# findings land in OUT_DIR/<format>/ (crash-*, leak-*, timeout-*, oom-*) and a
# one-line verdict per format in OUT_DIR/summary.txt. FORMATS (space-separated)
# narrows the list; SHARD/NSHARDS (0-based) split it for a CI matrix. A finding's
# sanitizer report and its minimized input (base64) also go to stdout: artifacts
# cannot always be downloaded, the job log always can.
# MIO_FUZZ_LIBRARY_READERS=1 admits library_formats.txt (instrumented deps only);
# FUZZ_BINARY selects the structure-aware meshioplusplus_fuzz_hdf5 target.
# CORPUS_DIR and KEEP_DIR carry the corpus between campaigns: each format starts
# from CORPUS_DIR/<format>/ beside its seeds, and KEEP_DIR/<format>/ gets the
# smallest set of inputs with the coverage reached (libFuzzer's -merge=1), for the
# next campaign's CORPUS_DIR. An input that made the reader fail is a finding, not
# a part of the corpus.
# Exit status: 1 when any format produced a finding.
set -u
BUILD=$1
SEEDS=$2
OUT=$3
SECS=${4:-60}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
SKIP=$(grep -v '^#' "$HERE/not_fuzzed.txt" | grep -v '^$')
ALL=${FORMATS:-$("$BUILD/meshioplusplus_fuzz_replay" -list-formats)}
SHARD=${SHARD:-0}
NSHARDS=${NSHARDS:-1}
: > "$OUT/summary.txt"
status=0
i=0

# Prints a finding's sanitizer report, then its input: minimized by libFuzzer and
# base64-encoded, so the job log alone reproduces it.
show_finding() {
    local fmt=$1 dir=$2 found=$3 input
    grep -m1 -A40 -E 'ERROR: (AddressSanitizer|libFuzzer)|runtime error:' \
        "$dir/fuzz.log" | head -60
    [ -n "$found" ] || return 0
    input="$dir/$found"
    MIO_FUZZ_FORMAT=$fmt "$BUILD/${FUZZ_BINARY:-meshioplusplus_fuzz_read}" \
        -minimize_crash=1 -runs=10000 -timeout=10 -rss_limit_mb=2048 \
        -malloc_limit_mb=2048 -exact_artifact_path="$dir/minimized-input" \
        "$input" > "$dir/minimize.log" 2>&1
    [ -f "$dir/minimized-input" ] && input="$dir/minimized-input"
    echo "$fmt: input $(basename "$input"), $(wc -c < "$input" | tr -d ' ') bytes, base64:"
    base64 < "$input" | tr -d '\n'
    echo
}

# Writes the inputs of a corpus that add coverage to KEEP_DIR/<format>. When the
# merge fails or keeps nothing, that is the corpus the campaign started from.
# KEEP_DIR may be CORPUS_DIR.
keep_corpus() {
    local fmt=$1 dir=$2 merged
    merged="$dir/merged"
    mkdir -p "$merged" "$KEEP_DIR"
    MIO_FUZZ_FORMAT=$fmt "$BUILD/${FUZZ_BINARY:-meshioplusplus_fuzz_read}" \
        -merge=1 -rss_limit_mb=2048 -malloc_limit_mb=2048 -timeout=10 \
        -max_len="${MAX_LEN:-65536}" -artifact_prefix="$dir/merge-" \
        "$merged" "$dir/corpus" > "$dir/merge.log" 2>&1
    if [ $? -ne 0 ] || [ -z "$(ls -A "$merged")" ]; then
        echo "$fmt: the corpus could not be merged (see merge.log)"
        [ -d "${CORPUS_DIR:-}/$fmt" ] && [ ! -d "$KEEP_DIR/$fmt" ] &&
            cp -R "$CORPUS_DIR/$fmt" "$KEEP_DIR/$fmt"
        rm -rf "$merged"
        return 0
    fi
    rm -rf "${KEEP_DIR:?}/$fmt"
    mv "$merged" "$KEEP_DIR/$fmt"
    echo "$fmt: corpus of $(ls "$KEEP_DIR/$fmt" | wc -l | tr -d ' ') inputs kept"
}

for fmt in $ALL; do
    idx=$i
    i=$((i + 1))
    [ $((idx % NSHARDS)) -eq "$SHARD" ] || continue
    if echo "$SKIP" | grep -qx "$fmt"; then
        if [ "${MIO_FUZZ_LIBRARY_READERS:-0}" != 1 ] ||
           ! grep -qx "$fmt" "$HERE/library_formats.txt"; then
            continue
        fi
    fi
    dir="$OUT/$fmt"
    mkdir -p "$dir/corpus"
    [ -d "$SEEDS/$fmt" ] && cp -n "$SEEDS/$fmt"/* "$dir/corpus/" 2>/dev/null
    # cp by directory: a kept corpus can hold more files than fit on a command line.
    [ -n "${CORPUS_DIR:-}" ] && [ -d "$CORPUS_DIR/$fmt" ] &&
        cp -R "$CORPUS_DIR/$fmt/." "$dir/corpus/"
    # Bash 3.2 (macOS) treats an empty array as unset under `set -u`.
    set --
    [ -f "$HERE/dicts/$fmt.dict" ] && set -- "-dict=$HERE/dicts/$fmt.dict"
    MIO_FUZZ_FORMAT=$fmt "$BUILD/${FUZZ_BINARY:-meshioplusplus_fuzz_read}" "$@" \
        -max_total_time="$SECS" -rss_limit_mb=2048 -malloc_limit_mb=2048 -timeout=10 \
        -max_len="${MAX_LEN:-65536}" -print_final_stats=1 -artifact_prefix="$dir/" \
        "$dir/corpus" > "$dir/fuzz.log" 2>&1
    rc=$?
    found=$(ls "$dir" | grep -E '^(crash|leak|timeout|oom|slow-unit)-' | head -1)
    if [ -n "$found" ] || [ $rc -ne 0 ]; then
        echo "$fmt: FINDING ${found:-exit $rc}" | tee -a "$OUT/summary.txt"
        show_finding "$fmt" "$dir" "$found"
        status=1
    else
        execs=$(grep -ao 'stat::number_of_executed_units: *[0-9]*' "$dir/fuzz.log" | grep -o '[0-9]*$')
        echo "$fmt: ok (${execs:-?} execs)" | tee -a "$OUT/summary.txt"
    fi
    [ -n "${KEEP_DIR:-}" ] && keep_corpus "$fmt" "$dir"
done
exit $status
