#!/bin/sh
# Build meshioplusplus_bench_ops once per parallel backend and sweep thread
# counts (OMP_NUM_THREADS, which bench_ops also applies to TBB and the THREADS pool reads), collating one CSV (doc/benchmarks.md, roadmap §3).
#
#   tools/bench_ops.sh [OUT.csv] [BACKENDS] [THREADS] [-- bench_ops args]
#
# BACKENDS defaults to "SEQ OPENMP THREADS TBB" (a backend whose configure fails, e.g.
# TBB not installed, is skipped with a note); THREADS to "1 2 4 8". The SEQ
# backend runs once. Trees go to build/bench-ops-<backend>; set
# CMAKE_BUILD_PARALLEL_LEVEL to cap the build.
#
# With `--hash` among the bench_ops args, every row carries a digest of its
# result, and the script fails unless each (op, cells) row has the same digest
# on every backend and thread count (roadmap §3: the determinism check). With
# BASELINE=<earlier.csv> set, the digests must also equal that file's, which is
# how a change that must not alter output proves it.
# With `MESH_BACKENDS="MESHIO NATIVE KRATOS"` set, builds one tree per
# (mesh_backend, parallel_backend) at build/bench-ops-<mesh>-<parallel>,
# prepends a `mesh_backend` column to the CSV, and checks digests across every
# mesh backend as well as parallel backend and thread count. The digests are then
# canonical (bench_ops --canonical): NATIVE and KRATOS store only float64 and int64.
# The rows of WIDTH_ROWS make new values from float32 input, which MESHIO rounds to
# float32 and the others do not: a difference there between MESHIO and another mesh
# backend is reported and is not a failure (doc/cpp_backends.md).
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
ROOT=$(dirname -- "$HERE")
OUT=${1:-benchmark/results_ops.csv}
BACKENDS=${2:-"SEQ OPENMP THREADS TBB"}
THREADS=${3:-"1 2 4 8"}
MESH_BACKENDS=${MESH_BACKENDS:-""}
WIDTH_ROWS="refine_narrow elevate_narrow"
shift $(( $# > 3 ? 3 : $# ))
[ "${1:-}" = "--" ] && shift
[ -n "$MESH_BACKENDS" ] && set -- "$@" --canonical
: > "$OUT.tmp"
header=""
if [ -n "$MESH_BACKENDS" ]; then
    mesh_list=$MESH_BACKENDS
    with_mesh_col=1
else
    mesh_list="DEFAULT"
    with_mesh_col=0
fi
for m in $mesh_list; do
    ml=$(echo "$m" | tr '[:upper:]' '[:lower:]')
    for b in $BACKENDS; do
        bl=$(echo "$b" | tr '[:upper:]' '[:lower:]')
        if [ "$with_mesh_col" -eq 1 ]; then
            tree="$ROOT/build/bench-ops-$ml-$bl"
            mesh_flag="-DMESHIOPLUSPLUS_MESH_BACKEND=$m"
        else
            tree="$ROOT/build/bench-ops-$bl"
            mesh_flag=""
        fi
        # shellcheck disable=SC2086
        if ! cmake -S "$ROOT" -B "$tree" -G Ninja -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
            -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF -DMESHIOPLUSPLUS_BUILD_BENCHMARKS=ON \
            -DMESHIOPLUSPLUS_PARALLEL_BACKEND="$b" $mesh_flag \
            -DMESHIOPLUSPLUS_WITH_HDF5=OFF \
            -DMESHIOPLUSPLUS_WITH_NETCDF=OFF > "$tree.configure.log" 2>&1; then
            echo "skip $m/$b: configure failed (see $tree.configure.log)" >&2
            continue
        fi
        cmake --build "$tree" --target meshioplusplus_bench_ops
        sweep=$THREADS
        [ "$b" = SEQ ] && sweep=1
        for t in $sweep; do
            echo "== $m/$b, $t thread(s)" >&2
            OMP_NUM_THREADS=$t MESHIOPLUSPLUS_NUM_THREADS=$t "$tree/meshioplusplus_bench_ops" "$@" > "$OUT.run"
            if [ -z "$header" ]; then
                header=$(head -1 "$OUT.run")
                if [ "$with_mesh_col" -eq 1 ]; then
                    echo "mesh_backend,$header" >> "$OUT.tmp"
                else
                    echo "$header" >> "$OUT.tmp"
                fi
            fi
            if [ "$with_mesh_col" -eq 1 ]; then
                tail -n +2 "$OUT.run" | sed "s/^/$m,/" >> "$OUT.tmp"
            else
                tail -n +2 "$OUT.run" >> "$OUT.tmp"
            fi
        done
    done
done
rm -f "$OUT.run"
mv "$OUT.tmp" "$OUT"
echo "wrote $OUT" >&2

# The determinism check: one digest per (op, cells) across the whole sweep,
# and, with BASELINE, the same digest as the earlier run. Rows without a
# digest (no --hash) are not checked.
status=0
awk -F, -v base="${BASELINE:-}" -v off="$with_mesh_col" -v rows="$WIDTH_ROWS" '
    BEGIN { n = split(rows, r, " "); for (i = 1; i <= n; ++i) width[r[i]] = 1 }
    FNR == 1 { next }
    {
        dc = 7 + off; oc = 3 + off; cc = 4 + off
        who_s = off ? ($1 "/" $2 "/" $3) : ($1 "/" $2)
    }
    FILENAME == base { if ($dc != "") ref[$oc "," $cc] = $dc; next }
    $dc == "" { next }
    {
        key = $oc "," $cc
        # One reference per storage width for the rows whose values depend on it.
        if (off && ($oc in width)) key = key (($1 == "MESHIO") ? "" : " (float64)")
        if (!(key in seen)) { seen[key] = $dc; who[key] = who_s }
        else if (seen[key] != $dc) {
            printf "DIGEST MISMATCH %s: %s at %s, %s at %s\n", key, seen[key], who[key], $dc, who_s
            bad = 1
        }
        if (base != "" && (key in ref) && ref[key] != $dc) {
            printf "BASELINE MISMATCH %s: %s now at %s, %s in %s\n", key, $dc, who_s, ref[key], base
            bad = 1
        }
    }
    END {
        for (key in seen) {
            wide = key " (float64)"
            if ((wide in seen) && seen[wide] != seen[key])
                printf "expected difference %s: %s at %s, %s at %s\n", key, seen[key], who[key], seen[wide], who[wide]
        }
        exit bad
    }
' ${BASELINE:+"$BASELINE"} "$OUT" >&2 || status=1
[ $status -eq 0 ] && grep -q ',[0-9a-f]\{16\}$' "$OUT" && echo "digests agree" >&2
exit $status
