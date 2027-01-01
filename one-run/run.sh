#!/usr/bin/env bash
set -euo pipefail
umask 077
: "${OUT:?Use a fresh output directory}" "${CATALOGUES:?Build nonjoin-catalogues first}"
: "${JOBS:=2}"
[[ "$JOBS" =~ ^([1-9]|1[0-2])$ ]] || { echo 'Choose 1 to 12 workers.' >&2; exit 2; }
export JOBS
src=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$src/.." && pwd -P)
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
export CATALOGUES=$(cd "$CATALOGUES" && pwd -P)
for f in retail_ids.json click_ids.json retail_sum.json; do test -r "$CATALOGUES/$f"; done
if [[ -n "${AUTHOR_DIR:-}" ]]; then AUTHOR_DIR=$(cd "$AUTHOR_DIR" && pwd -P); fi
mkdir -p "$OUT"
cd "$OUT"
test -z "$(ls -A)" || { echo 'OUT must be empty.' >&2; exit 2; }
mkdir tmp kernel hold matched long
export PG_RUN_ID="${PG_RUN_ID-original}"
"$py" -B "$src/streams.py" > streams.json
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$src:$PWD/kernel:$root/nonjoin-endpoints:$root/reservations${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 POLARS_MAX_THREADS=1 SMOKE=0
cp "$root/controlled/scores.py" "$root/controlled/weighted.py" kernel/
sed 's/assert(k>0 \&\& k<=6);/assert(k>0 \&\& k<=12);/' "$root/controlled/general.cpp" >kernel/general.cpp
grep -Fq 'assert(k>0 && k<=12);' kernel/general.cpp
"${CXX:-g++}" -O3 -pipe -std=c++17 -shared -fopenmp -fPIC -I"$root/controlled" kernel/general.cpp -o kernel/general.so
if [[ -n "${AUTHOR_DIR:-}" ]]; then
    "$py" -B "$src/prepare_refs.py" "$AUTHOR_DIR" "$PWD/reference"
    export PG_AUTHORS="$PWD/reference"
fi
if [[ -n "${PG_AUTHORS:-}" ]]; then
    export PYTHONPATH="$PG_AUTHORS:$PYTHONPATH"
    "$py" -B -c 'import onerun, metacheck, paabt'
fi
stage() {
    local output=$1 script=$2
    shift 2
    "$py" -Bu "$src/$script.py" "$@" 2>&1 | tee "$output.log"
}
stage private-pilot pilot_pg
stage input-search lock
test "$(ls lock-*.json | wc -l)" -eq 7
sha256sum lock-*.json >plans.sha
stage test held
stage long-pilot more pilot
sha256sum long-lock.json >long.sha
stage long-test more test
stage fixed-inputs sameplan
stage fixed-summary sameplan analysis
if [[ -n "${PG_AUTHORS:-}" ]]; then
    stage author-check authorcheck
    grep -q 'THRESHOLDS VERIFIED' author-check.log
fi
stage summary aggregate
stage uncertainty inference
sha256sum --quiet -c plans.sha long.sha
test "$(wc -l < summary.csv)" -eq 36
test "$(wc -l < curve.csv)" -eq 849
test "$(wc -l < matched.csv)" -gt 1
test "$(wc -l < repeats.csv)" -eq 5
find . -maxdepth 1 -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum >SHA256SUMS
sha256sum --quiet -c SHA256SUMS
echo 'Completed all evaluations.'

