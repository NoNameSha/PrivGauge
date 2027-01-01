#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD/tmp" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PY=${PY:-python3}
mkdir -p tmp logs retail
"$PY" retail.py freeze "$1"
printf '%s\n' count sum distinct having case union bonus | xargs -n1 -P "${JOBS:-2}" bash -c '
  nice -n 15 "$PY" retail.py "$1" >"logs/$1.retail" 2>&1
' _
"$PY" retail_report.py | tee retail/summary.txt
"$PY" costs.py | tee retail/cpu.txt
