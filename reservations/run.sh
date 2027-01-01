#!/usr/bin/env bash
set -euo pipefail
umask 077
: "${OUT:?Choose an empty experiment directory}"
: "${CATALOGUES:?Run nonjoin-catalogues/build.py first}"
: "${JOBS:=1}" "${MODE:=full}"
[[ "$JOBS" =~ ^[1-7]$ ]] || { echo 'Set JOBS between 1 and 7.' >&2; exit 2; }
case "$MODE" in full|locked|stability) ;; *) echo 'Use MODE=full, locked or stability.' >&2; exit 2 ;; esac
src=$(cd "$(dirname "$0")" && pwd -P)
common="$src/../controlled"
plans="$src/../nonjoin-endpoints"
export CATALOGUES=$(cd "$CATALOGUES" && pwd -P)
for f in retail_ids.json click_ids.json retail_sum.json; do test -f "$CATALOGUES/$f"; done
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
mkdir -p "$OUT"
cd "$OUT"
if [[ -n "$(ls -A .)" ]]; then
    echo 'Use an empty output directory.' >&2
    exit 2
fi
mkdir tmp kernel
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/kernel:$plans${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS=1 RAYON_NUM_THREADS=1 SMOKE=0
cp "$common/scores.py" "$common/weighted.py" kernel/
# The same categorical kernel as the endpoint study, with its width guard at 12.
sed 's/assert(k>0 \&\& k<=6);/assert(k>0 \&\& k<=12);/' "$common/general.cpp" >kernel/general.cpp
grep -Fq 'assert(k>0 && k<=12);' kernel/general.cpp
"${CXX:-g++}" -O3 -pipe -std=c++17 -shared -fopenmp -fPIC -I"$common" kernel/general.cpp -o kernel/general.so
run_stage() {
    printf '%s\n' retail_count retail_sum retail_distinct click_count click_distinct retail_having click_having \
        | xargs -P "$JOBS" -n1 "$py" -Bu "$src/$1.py" | tee "$1.log"
}
if [[ "$MODE" != stability ]]; then
    run_stage pilot
    test "$(ls lock-*.json | wc -l)" -eq 7
    sha256sum lock-*.json >locks.sha
    sha256sum -c locks.sha
    run_stage holdout
    "$py" -Bu "$src/verify.py" | tee check.txt
    sha256sum --quiet -c locks.sha
fi
if [[ "$MODE" != locked ]]; then
    run_stage stability
    "$py" -Bu "$src/frequencies.py" | tee frequencies.log
fi
find . -maxdepth 1 -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum >SHA256SUMS
sha256sum --quiet -c SHA256SUMS
