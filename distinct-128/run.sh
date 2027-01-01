#!/usr/bin/env bash
# Start in a fresh output directory on a Linux CPU host.
set -euo pipefail
umask 077
: "${RETAIL_ZIP:?Set RETAIL_ZIP to the original 352.zip archive}"
: "${OUT:?Set OUT to a new or empty directory}"
export JOBS=${JOBS:-4}
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be positive." >&2; exit 2; }
src=$(cd "$(dirname "$0")" && pwd -P)
root=$(dirname "$src")
export RETAIL_ZIP=$(realpath "$RETAIL_ZIP")
test -f "$RETAIL_ZIP"
mkdir -p "$OUT"
cd "$OUT"
[[ -z "$(ls -A)" ]] || { echo "Choose an empty output directory." >&2; exit 2; }
mkdir tmp kernel
export CATALOGUES="$PWD" TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp"
export PYTHONPATH="$PWD/kernel:$root/sql-study:$root/sql-study/planning:$root/nonjoin-endpoints:$root/nonjoin-catalogues:$root/free-choice${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS=1 RAYON_NUM_THREADS=1
export CTRL="$root/sql-study/controlled"
ulimit -c 0
cp "$CTRL"/{scores,weighted,study}.py kernel/
"${CXX:-g++}" -O3 -std=c++17 -fopenmp -fPIC -shared "$CTRL/general.cpp" -o kernel/general.so
"${CXX:-g++}" -O3 -std=c++17 -fopenmp -fPIC -shared -I"$CTRL" "$src/score.cpp" -o score.so
"${CXX:-g++}" -O2 -std=c++17 -I"$CTRL" "$root/free-choice/fig4.cpp" -o kernel/fig4
kernel/fig4 | tee fig4.txt
py=${PYTHON:-python3}
"$py" -Bu "$src/pool.py" | tee pool.log
"$py" -Bu "$src/onecall.py" | tee onecall.txt
sha256sum "$src"/*.py "$src"/*.cpp "$src"/run.sh "$CTRL"/*.{cpp,hpp,py} "$root"/free-choice/{exp.py,fig4.cpp} "$root"/nonjoin-catalogues/build.py "$root"/nonjoin-endpoints/native_service.py pool.json score.so kernel/* > prereg.sha
"$py" -Bu "$src/plans.py" | tee planning.log
sha256sum --quiet -c prereg.sha
sha256sum planning.log pilot.tsv locked.json prereg.sha > frozen.sha
"$py" -Bu "$src/validate.py" | tee check.log
"$py" -Bu "$src/reference.py" | tee reference.log
"$py" -Bu "$src/hold.py" | tee hold.log
"$py" -Bu "$src/stability.py" | tee stable.log
sha256sum --quiet -c frozen.sha
sha256sum --quiet -c prereg.sha
"$py" -Bu "$src/summary.py" | tee summary.txt
sha256sum prereg.sha frozen.sha *.json *.tsv *.log *.txt held-*.npz > outputs.sha
sha256sum --quiet -c outputs.sha

