#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD/tmp" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p outputs tmp logs
export PY=${PY:-python3}
"${CXX:-g++}" -std=c++17 -O3 -fopenmp -shared -fPIC ../controlled/general.cpp -o ../controlled/general.so
"$PY" trial.py | xargs -n4 -P "${JOBS:-4}" bash -c '
   nice -n 15 "$PY" trial.py "$@" > "logs/$1-$2$3-$4.log" 2>&1
' _
"$PY" report.py | tee summary.txt
