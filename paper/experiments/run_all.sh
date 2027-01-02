#!/bin/sh
# Every measurement of the paper, from a release and the lock file of the tools it is
# compared with (README.md here is the protocol).
#
#   paper/experiments/run_all.sh [--tier S|M|L] [--version X.Y.Z] [--out DIR] [--repeats N]
#
# --tier S (the default) takes minutes; M, one million cells, about an hour; L, ten
# million, needs some 32 GB of memory. --version is the meshio++ release installed from
# PyPI; the default is the one the manuscript describes (VERSION here). Results go to
# paper/experiments/results/<tier>/ unless --out names another directory. PYTHON is the
# interpreter the environment is made with (default python3).
set -eu
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
ROOT=$(dirname -- "$(dirname -- "$HERE")")
TIER=S
VERSION=$(cat "$HERE/VERSION")
OUT=""
REPEATS=7
while [ $# -gt 0 ]; do
    case $1 in
        --tier) TIER=$2 ;;
        --version) VERSION=$2 ;;
        --out) OUT=$2 ;;
        --repeats) REPEATS=$2 ;;
        *) echo "unknown argument: $1" >&2; exit 2 ;;
    esac
    shift 2
done
OUT=${OUT:-$HERE/results/$TIER}
mkdir -p "$OUT"

# An environment of its own, so that nothing installed elsewhere is measured.
VENV=$(mktemp -d)
trap 'rm -rf "$VENV"' EXIT INT TERM
"${PYTHON:-python3}" -m venv "$VENV"
PIP="$VENV/bin/python -m pip --quiet --disable-pip-version-check"
$PIP install --require-hashes -r "$ROOT/requirements/paper.txt"
$PIP install --no-deps "meshioplusplus==$VERSION"

COMPARE="$VENV/bin/python $ROOT/benchmark/compare.py"
unset PYTHONPATH MESHIOPLUSPLUS_STRICT_CORE OMP_NUM_THREADS || true
CPUS=$(getconf _NPROCESSORS_ONLN)
THREADS=1
count=2
while [ "$count" -le "$CPUS" ]; do
    THREADS=$THREADS,$count
    count=$((count * 2))
done

$COMPARE machine --out "$OUT/machine.json"
$COMPARE io --sizes "$TIER" --repeats "$REPEATS" --out "$OUT/io.csv"
$COMPARE ops --sizes "$TIER" --repeats "$REPEATS" --out "$OUT/ops.csv"
$COMPARE scaling --sizes "$TIER" --threads "$THREADS" --repeats "$REPEATS" \
    --out "$OUT/scaling.csv"
echo "results in $OUT"
