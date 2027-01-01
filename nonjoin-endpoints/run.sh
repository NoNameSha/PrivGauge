#!/usr/bin/env bash
set -euo pipefail
umask 077
: "${OUT:?Set OUT to an empty experiment directory}"
: "${CATALOGUES:?First run nonjoin-catalogues/build.py}"
: "${JOBS:=1}" "${SMOKE:=0}"
[[ "$JOBS" =~ ^[1-9][0-9]*$ && "$SMOKE" =~ ^[01]$ ]] || exit 2
src=$(cd "$(dirname "$0")" && pwd -P)
common="$src/../controlled"
export CATALOGUES=$(cd "$CATALOGUES" && pwd -P)
for f in retail_ids.json click_ids.json retail_sum.json; do
    test -f "$CATALOGUES/$f"
done
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
mkdir -p "$OUT"
cd "$OUT"
if [[ -n "$(ls -A .)" ]]; then
    echo 'Use a new, empty OUT directory.' >&2
    exit 2
fi
mkdir tmp kernel
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/kernel${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS=1 RAYON_NUM_THREADS=1
export SMOKE
cp "$common/scores.py" "$common/weighted.py" kernel/
# This study uses up to twelve candidates for censored counts. The kernel
# sizes its internal vectors by k, so only the exercise-specific guard changes.
sed 's/assert(k>0 \&\& k<=6);/assert(k>0 \&\& k<=12);/' "$common/general.cpp" >kernel/general.cpp
grep -Fq 'assert(k>0 && k<=12);' kernel/general.cpp
"${CXX:-g++}" -O3 -pipe -std=c++17 -shared -fopenmp -fPIC -I"$common" kernel/general.cpp -o kernel/general.so
if [[ "$SMOKE" == 1 ]]; then
    "$py" -u "$src/smoke.py" | tee smoke.log
    exit 0
fi

run_task() {
    set -euo pipefail
    local task=$1
    "$py" -u "$src/dpa.py" "$task" 8192 544 main >"run-dpa-$task.log"
    "$py" -u "$src/multi.py" "$task" >"run-multi-$task.log"
    "$py" -u "$src/estimate.py" "$task" >"run-est-$task.log"
    "$py" -u "$src/confirm_bounds.py" "$task" >"check-lower-$task.log"
    if [[ "$task" == *_distinct ]]; then
        for paired in 0 1; do
            "$py" -u "$src/confirm.py" "$task" "$paired" >"confirm-$task-$paired.log"
        done
    fi
}
export src py
export -f run_task
printf '%s\n' retail_count retail_sum retail_distinct click_count click_distinct retail_having click_having \
    | xargs -n 1 -P "$JOBS" bash -c 'run_task "$1"' _
"$py" -u "$src/summary.py" final | tee summary.log
"$py" -u "$src/validate.py" | tee validate.log
sha256sum *.csv *.log > SHA256SUMS
sha256sum --quiet -c SHA256SUMS
