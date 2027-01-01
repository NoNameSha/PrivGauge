#!/usr/bin/env bash
set -euo pipefail
: "${CATALOGUES:?Use nonjoin-catalogues/build.py to create the Retail catalogues}"
: "${OUT:?Set OUT to a fresh experiment directory}"
: "${TOOLS:?Set TOOLS to the directory of the three pinned tool checkouts}"
src=$(cd "$(dirname "$0")" && pwd -P)
export CATALOGUES=$(cd "$CATALOGUES" && pwd -P)
export TOOLS=$(cd "$TOOLS" && pwd -P)
test -f "$CATALOGUES/retail_ids.json"
test -f "$CATALOGUES/retail_sum.json"
test -f "$TOOLS/statdp/statdp/hypotest.py"
test -f "$TOOLS/dp-sniper/dpsniper/attack/dpsniper.py"
test -f "$TOOLS/gdp/python/dp_auditorium/dp_auditorium/testers/histogram_tester.py"
py=$(command -v "${PY:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
mkdir -p "$OUT"
cd "$OUT"
if [[ -n "$(ls -A .)" ]]; then
    echo 'Use a new, empty OUT directory.' >&2
    exit 2
fi
mkdir tmp
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" NUMBA_CACHE_DIR="$PWD/tmp"
export PYTHONPATH="$TOOLS/statdp:$TOOLS/dp-sniper"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 NUMBA_DISABLE_JIT=1
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export JOBS="${JOBS:-8}" SMOKE="${SMOKE:-0}"
sed 's/const vector<long long>\& c,long long y/const vector<double>\& c,double y/' \
    "$src/legacy.hpp" >real_legacy.hpp
grep -q 'vector<double>\& c,double y' real_legacy.hpp
"${CXX:-g++}" -std=c++17 -O3 -fopenmp -shared -fPIC -I. "$src/score.cpp" -o score.so
"$py" -u "$src/study.py" | tee run.log
sha256sum *.csv *.log > SHA256SUMS
sha256sum --quiet -c SHA256SUMS
