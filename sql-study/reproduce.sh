#!/usr/bin/env bash
# WORK is an empty experiment directory on the computation server.
set -euo pipefail
cd "$(dirname "$0")"
export PRIVGAUGE_SRC="$PWD"
: "${WORK:?Set WORK to an empty absolute path}" "${RETAIL_ZIP:?Set RETAIL_ZIP to the UCI Online Retail ZIP}" "${D:?Set D to the directory containing UCI 553.zip}"
export WORK RETAIL_ZIP D
[[ "$WORK" = /* && "$RETAIL_ZIP" = /* && "$D" = /* ]]
test -e "$RETAIL_ZIP"
test -e "$D/553.zip"
test ! -e "$WORK/sql-suppression"
test ! -e "$WORK/sql-mixed-estimate"
test ! -e "$WORK/sql-choice"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$WORK/tmp"
export PYTHONPATH="$PRIVGAUGE_SRC/controlled:$PRIVGAUGE_SRC/planning${PYTHONPATH:+:$PYTHONPATH}"
mkdir -p "$TMPDIR"
g++ -std=c++17 -fopenmp -O3 -shared -fPIC controlled/general.cpp -o controlled/general.so
export RETAIL_POOLS="$WORK/sql-choice/round-2/planning/retail/pools.json"
mkdir -p "$(dirname "$RETAIL_POOLS")"
cd "$WORK/sql-choice/round-2/planning"
python3 -B -c 'from retail import publicdata, Path, os; publicdata(Path(os.environ["RETAIL_ZIP"]))'
for r in 1 2; do
  mkdir -p "$WORK/sql-suppression/round-$r/tmp"
  cd "$WORK/sql-suppression/round-$r"
  export TMPDIR="$PWD/tmp"
  cp "$PRIVGAUGE_SRC/having.py" .
  if [[ "$r" = 1 ]]; then
    cp "$PRIVGAUGE_SRC"/{summary.py,having.sh} .
    bash having.sh
    python3 -B summary.py | tee results.log
  else
    cp "$PRIVGAUGE_SRC"/{endpoint.py,endpoint.sh} .
    bash endpoint.sh
    cat results.log
  fi
done
for r in 1 2 3; do
  mkdir -p "$WORK/sql-mixed-estimate/round-$r/tmp"
  cd "$WORK/sql-mixed-estimate/round-$r"
  export TMPDIR="$PWD/tmp" BASE_WEIGHT="$r" JOBS="${JOBS:-8}"
  cp "$PRIVGAUGE_SRC/mixed.py" .
  python3 -u -B mixed.py run >run.log
  python3 -B mixed.py report | tee summary.txt
done
