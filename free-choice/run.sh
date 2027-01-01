#!/usr/bin/env bash
# Launch from the unpacked reproduction package on the experiment host.
set -euo pipefail
umask 077
: "${OUT:?Choose a fresh output directory}" "${RETAIL_ZIP:?Set the path to UCI 352.zip}"
: "${JOBS:=2}"
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]]
src=$(cd "$(dirname "$0")" && pwd -P)
shared="$src/../sql-study"
export RETAIL_ZIP=$(realpath "$RETAIL_ZIP")
test -f "$RETAIL_ZIP"
py=$(command -v "${PYTHON:-python3}")
py=$(realpath -s "$py")
mkdir -p "$OUT"
cd "$OUT"
[[ -z "$(ls -A)" ]] || { echo "Use an empty OUT directory." >&2; exit 2; }
mkdir tmp kernel retail pilot held sensitivity
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" CATALOGUES="$PWD/retail"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD/kernel:$shared:$shared/planning:$src/../nonjoin-endpoints:$src/../nonjoin-catalogues${PYTHONPATH:+:$PYTHONPATH}"
cp "$shared"/controlled/{scores,weighted,study}.py kernel/
cp "$shared"/planning/{trial,retail,report}.py kernel/
"${CXX:-g++}" -O3 -std=c++17 -fopenmp -fPIC -shared "$shared/controlled/general.cpp" -o kernel/general.so
"${CXX:-g++}" -O2 -std=c++17 -I"$shared/controlled" "$src/fig4.cpp" -o kernel/fig4
kernel/fig4 | tee fig4.txt
"$py" -Bu "$src/inputs.py"
"$py" -Bu "$src/exp.py" menu
"$py" -Bc 'import json;print(*sorted(json.load(open("menu.json"))),sep="\n")' > keys
xargs -n1 -P "$JOBS" "$py" -Bu "$src/exp.py" pilot < keys | tee pilot.log
"$py" -Bu "$src/exp.py" freeze | tee locked.log
sha256sum meta.json menu.json pilot/*.json frozen.json targets.json > locked.sha
"$py" -Bc 'import json;[print(k,a) for k in json.load(open("targets.json")) for a in (1,2)]' |
  xargs -n2 -P "$JOBS" "$py" -Bu "$src/holdout.py" | tee held.log
sha256sum --quiet -c locked.sha
"$py" -Bu "$src/analyze.py" | tee summary.txt
xargs -n1 -P "$JOBS" "$py" -Bu "$src/sensitivity.py" < keys | tee repeat.log
"$py" -Bu "$src/sensitivity.py" summarize | tee stability.txt
"$py" -Bu "$src/review.py" | tee review.log
sha256sum --quiet -c locked.sha
sha256sum locked.sha held/*.npz held/*.json sensitivity/*.json sensitivity.json results.json summary.txt stability.txt review.log fig4.txt > outputs.sha
sha256sum --quiet -c outputs.sha

