#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export MODE=${MODE:-fresh}
: "${OUT:?Set OUT to a fresh directory on the experiment host}"
if [[ "$MODE" == "archive" ]]; then
    : "${ARTIFACTS:?Set ARTIFACTS to the directory containing OpenDP plan archives}"
    : "${SQL:?Set SQL to the fixed-plan non-join epsilon study root}"
    export ARTIFACTS=$(realpath "$ARTIFACTS") SQL=$(realpath "$SQL")
elif [[ "$MODE" == "fresh" ]]; then
    : "${CATALOGUES:?Set CATALOGUES to the public catalogues directory}"
    export CATALOGUES=$(realpath "$CATALOGUES")
else
    echo "Expected MODE=archive or MODE=fresh" >&2
    exit 2
fi
umask 077
mkdir -p "$OUT"
cd "$OUT"
mkdir timing
mkdir -p tmp
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$HERE/../controlled${PYTHONPATH:+:$PYTHONPATH}"
PY=${PYTHON:-python3}
# Preserve the paired-plan and categorical kernels' original target flags.
"${CXX:-g++}" -std=c++17 -O3 -shared -fPIC -I"$HERE/../controlled" "$HERE/invert.cpp" -o paired.so
"${CXX:-g++}" -std=c++17 -O3 -march=native -shared -fPIC -I"$HERE/../controlled" "$HERE/invert.cpp" -o invert.so
"$PY" "$HERE/prepare.py"
xargs -P "${WORKERS:-2}" -n 2 "$PY" -u "$HERE/bench.py" < jobs
"$PY" "$HERE/summary.py"
