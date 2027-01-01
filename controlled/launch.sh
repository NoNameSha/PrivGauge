#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${CXX:=g++}" "${PY:=python3}" "${JOBS:=2}"
export PY OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD/tmp"
mkdir -p tmp outputs logs
"$CXX" -O3 -std=c++17 -fopenmp -shared -fPIC general.cpp -o general.so
if [ "$#" -gt 0 ]; then
    "$PY" -u study.py "$@"
    exit
fi
{
  for op in ct sm hv di; do for k in 2 4 6; do echo "$op $k 8"; done; done
  printf 'new 6 8\nsq 6 8\ntiny 2 8\nct 6 4\n'
} | while read -r op k groups; do
    for start in {2..110..10}; do
        echo "$op $k $start $((start+8)) $groups"
    done
done | xargs -P "$JOBS" -n 5 bash -c '
  nice -n 12 "$PY" -u study.py "$@" >"logs/$1-$2-$3-$5.log" 2>&1
' _
"$PY" summarize.py | tee logs/summary.txt
grep -qx complete logs/summary.txt
"$PY" verify.py | tee logs/verification.txt
