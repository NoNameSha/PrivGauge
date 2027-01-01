#!/usr/bin/env bash
# Input-free square-count study, with separate selection and holdout programs.
set -euo pipefail
ulimit -c 0
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
: "${OUT:?Choose a fresh absolute output directory}"
[[ $OUT == /* && $OUT != / ]] || { echo "Use an absolute output path outside the source tree." >&2; exit 2; }
OUT=$(realpath -m -- "$OUT")
root=$(cd "$here/../.." && pwd -P)
case "$OUT/" in "$root/"*|//) echo "Keep output outside the source tree." >&2; exit 2;; esac
[[ -z "${PYTHONOPTIMIZE:-}" ]] || { echo "Enable Python assertions." >&2; exit 2; }
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=false
export OMP_NUM_THREADS="${JOBS:-8}"
[[ $OMP_NUM_THREADS =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir -p "$OUT"
mkdir "$OUT/allocation"
cd "$OUT/allocation"
mkdir tmp out logs
export TMPDIR="$PWD/tmp"
flags=(-std=c++17 -O3 -march=native -fopenmp)
"${CXX:-g++}" "${flags[@]}" "$here/choose.cpp" -o select
"${CXX:-g++}" "${flags[@]}" "$here/holdout.cpp" -o holdout
./select 64 > out/selection.csv 2>logs/selection.log
sha256sum out/selection.csv out/independent_pilot_scan.csv > out/frozen.sha256
./holdout 65536 700000 out/test >logs/evaluation.log
sha256sum -c out/frozen.sha256
"${PY:-python3}" -B "$here/summary.py"
"${PY:-python3}" -B "$here/precision.py" > PRECISION.md
sha256sum out/*.csv out/test.* INDEX.md PRECISION.md > SHA256SUMS
printf 'Verified allocation study in %s\n' "$PWD"
