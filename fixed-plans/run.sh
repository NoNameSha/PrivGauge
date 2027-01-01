#!/usr/bin/env bash
# Run these stages in order on a Linux CPU host. Keep all outputs outside the package.
set -euo pipefail
umask 077
ulimit -c 0
: "${FIXED:?Set FIXED to a new absolute directory}"
[[ "$FIXED" = /* && -z "${PYTHONOPTIMIZE:-}" ]] || exit 2
code=$(cd "$(dirname "$0")" && pwd -P)
root=$(dirname "$code")
FIXED=$(realpath -m -- "$FIXED")
case "$FIXED/" in "$root/"*|//) echo "Use an external path for FIXED." >&2; exit 2;; esac
export SRC="$root/src"
export CATS="${CATS:-$FIXED/input}" R3="$FIXED" BUILD="$FIXED/code"
export TMPDIR="$FIXED/tmp" NUMBA_CACHE_DIR="$FIXED/tmp/numba" XDG_CACHE_HOME="$FIXED/tmp"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$code/code:$SRC/validation:$SRC/studies:$SRC/noise:$SRC:$root/shortfall:$root/general-replay${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export RAYON_NUM_THREADS=1 POLARS_MAX_THREADS=1
export PY="${PY:-python3}"
stage=${1:?Expected build, public, smart, joins, invert, smoke, report, rates, refit, timing or archive}
if [[ $stage == build ]]; then
  mkdir -p "$FIXED"
  [[ -z "$(ls -A "$FIXED")" ]] || { echo 'Build requires an empty directory.' >&2; exit 2; }
  mkdir "$FIXED"/{code,inputs,plans,artifacts,tmp,tables,outputs,grids,timing,logs}
fi
cd "$FIXED"
if [[ "$stage" != build && ! -f code/ready ]]; then echo 'Run build first.' >&2; exit 2; fi
case "$stage" in
build)
  opts=(-O3 -ffp-contract=off -std=c++17 -fopenmp -fPIC -shared -I"$SRC")
  "${CXX:-g++}" "${opts[@]}" "$SRC/general.cpp" -o code/general.so
  "${CXX:-g++}" "${opts[@]}" "$code/code/cat.cpp" -o code/cat.so
  "${CXX:-g++}" "${opts[@]}" "$code/code/invert.cpp" -o code/invert.so
  "$PY" -B -c 'import bound, plansjoin, analyze, scipy, opendp, pandas, numpy'
  touch code/ready
  ;;
public)
  : "${CATALOGUES:?Use nonjoin-catalogues/build.py first}"
  mkdir public.started
  for f in click_ids retail_ids retail_sum; do
    cp "$CATALOGUES/$f.json" artifacts/
  done
  for ds in retail click; do
    "$PY" "$code/native/native.py" "$ds" many
    "$PY" "$code/native/repeat.py" "$ds" paired
  done
  (cd artifacts; "$PY" "$code/native/sum.py")
  ;;
smart)
  : "${SMART_PY:?Set SMART_PY to the SmartNoise interpreter}"
  test -s artifacts/retail_ids.json
  mkdir artifacts/more
  for ds in retail click; do
    "$SMART_PY" "$code/native/smartcount.py" "$ds" having
    for arm in fault control; do
      for shard in {0..7};do "$SMART_PY" "$code/native/snext.py" "$ds" "$shard" "$arm";done
    done
  done
  "$PY" "$code/native/merge2.py"
  ;;
joins)
  "$PY" "$code/code/plansjoin.py"
  ;;
invert)
  # One worker owns each plan. Reuse the same reports in all 55 tests.
  : "${JOBS:=1}"
  [[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || exit 2
  "$PY" -Bc 'import plansjoin,bound;print(*plansjoin.TASKS,*bound.primary,sep="\n")' |
    xargs -P "$JOBS" -n1 bash -c '"$PY" -Bu "$1/code/bound.py" "$2" 2 110 1024 16 2 first >"logs/$2.log" 2>&1' _ "$code"
  ;;
smoke)
  # Checks passed plans at a single epsilon on a prefix. No full trial is counted.
  shift
  for name in "$@"; do
    "$PY" -Bu "$code/code/bound.py" "$name" 50 50 2 2 2 check
  done
  ;;
report)
  "$PY" "$code/code/analyze.py"
  "$PY" "$code/code/report.py"
  ;;
rates)
  "$PY" "$code/code/rates.py"
  ;;
refit)
  mkdir refit
  cd refit
  mkdir tmp outputs logs timing
  export TMPDIR=$PWD/tmp SRCREF="$root/refit"
  for t in retail_many click_many retail_having click_having retail_sum retail_repeat_paired click_repeat_paired Click_date Beijing_station Retail_product;do
    for h in {2..110..10};do echo "$t" "$h" "$((h+8))";done
  done | xargs -P "${JOBS:-1}" -n3 bash -c '"$PY" -Bu "$SRCREF/archived.py" "$@" >"logs/refit-$1-$2" 2>&1' _
  "$PY" "$SRCREF/archived.py"
  ;;
timing)
  "$PY" -Bc 'import plansjoin
for t in plansjoin.TASKS:
 for m in ["Nested","Adaptive"] + ([] if "_" in t else ["WN"]):print(t,m)' >logs/timing-jobs
  echo plan,method,startKiB,endKiB,rss_delta_MiB,ready_cpu_s,ready_wall_s >tables/rss.csv
  while read -r task method;do
    "$PY" "$code/code/bench.py" "$task" "$method"
    "$PY" "$code/code/memory.py" "$task" "$method" >> tables/rss.csv
  done <logs/timing-jobs
  "$PY" "$code/code/export.py"
  "$PY" "$code/code/memory.py"
  ;;
archive)
  : "${ARCHIVE:?Set ARCHIVE to the original archive root}"
  mkdir replay
  cd replay
  j="$ARCHIVE/selfjoin-epsilon/round-2"
  o="$ARCHIVE/nonjoin-epsilon/round-1"
  p="$ARCHIVE/nonjoin-public.xmEHs2kE"
  "$PY" "$root/shortfall/shortfall.py" "$j" "$o"
  "$PY" "$root/shortfall/raw_aggregates.py" "$o"
  "$PY" "$root/shortfall/replay.py" "$j" "$o" "$p"
  "$PY" "$root/general-replay/risk.py" "$o" "$p/round-3"
  ;;
*) echo "Unknown stage $stage" >&2;exit 2;;
esac
