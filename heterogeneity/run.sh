#!/usr/bin/env bash
set -euo pipefail
umask 077
: "${OUT:?Use a new directory outside the source tree}"
: "${CATALOGUES:?First run nonjoin-catalogues/build.py}"
: "${DATA:?Use the directory containing the original UCI archives}"
: "${SMOKE:=0}" "${JOBS:=1}"
[[ "$SMOKE" =~ ^[01]$ && "$JOBS" =~ ^[1-9][0-9]*$ ]] || exit 2
src=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$src/.." && pwd -P)
common="$root/controlled"
DATA=$(cd "$DATA" && pwd -P)
CATALOGUES=$(cd "$CATALOGUES" && pwd -P)
export CATALOGUES DATA SMOKE
for f in retail_ids.json click_ids.json retail_sum.json; do
    test -f "$CATALOGUES/$f"
done
test -r "$DATA/352.zip"
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
dest=$(realpath -m -- "$OUT")
if [[ "$dest/" == "$root/"* ]]; then
    echo "OUT must be outside the reproduction package." >&2
    exit 2
fi
mkdir -p -- "$dest"
cd "$dest"
if [[ -n "$(ls -A .)" ]]; then
    echo "Use an empty OUT directory." >&2
    exit 2
fi
mkdir tmp kernel
export TMPDIR="$PWD/tmp" TMP="$PWD/tmp" TEMP="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPYCACHEPREFIX="$PWD/tmp"
export PYTHONPATH="$PWD/kernel:$root/nonjoin-endpoints:$root/nonjoin-catalogues${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 POLARS_MAX_THREADS=1
cp "$common/scores.py" "$common/weighted.py" kernel/
"${CXX:-g++}" -O3 -pipe -std=c++17 -shared -fopenmp -fPIC "$common/general.cpp" -o kernel/general.so
"$py" -u "$src/catalogue.py" | tee catalogue.log
if [[ "$SMOKE" == 1 ]]; then
    "$py" -u "$src/smoke.py" | tee smoke.log
    exit 0
fi

run_one() {
    set -euo pipefail
    local stage=$1 arg=$2
    case "$stage" in
        paired) "$py" -u "$src/compare.py" "$arg" ;;
        supply) "$py" -u "$src/supply.py" "${arg%-*}" "${arg#*-}" ;;
        control) "$py" -u "$src/checkctrl.py" "$arg" ;;
        pilot|eval) "$py" -u "$src/sales.py" "$arg" "$stage" ;;
        *) exit 2 ;;
    esac >"$stage-$arg.log"
}
batch() {
    local stage=$1
    shift
    printf '%s\n' "$@" | xargs -n 1 -P "$JOBS" bash -c 'run_one "$1" "$2"' _ "$stage"
}
export src py
export -f run_one
menus=(001 002 012 022 122 222 006)
batch pilot "${menus[@]}"
"$py" -u "$src/sales.py" select | tee selection.log
batch eval "${menus[@]}"
batch paired retail click
batch supply {retail,click}-{1,2,3,4,5,6,12}
batch control {retail,click}-{2,3,6}
"$py" -u "$src/supply.py" report | tee supply.txt
"$py" -u "$src/summarize.py" | tee summary.md
sha256sum *.csv *.log *.json summary.md supply.txt > SHA256SUMS
sha256sum --quiet -c SHA256SUMS
