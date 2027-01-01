#!/usr/bin/env bash
set -euo pipefail
source environment.sh
unset WEIGHTED_EVAL
dest=${1:?Directory containing frozen SUM pilots}
build="$dest/build"
"$PY" expand.py "$build"
g++ -std=c++17 -O3 -fPIC -shared "$build/variable.cpp" -o "$build/variable.so"
export PYTHONPATH="$build:$PYTHONPATH"
export dest PY
"$PY" budgets.py "$dest" check
"$PY" budgets.py "$dest" list | xargs -P "${JOBS:-4}" -n3 bash -c '"$PY" budgets.py "$dest" "$1" "$2" "$3" > "$dest/logs/cost-$1-$2-$3.log" 2>&1' _
"$PY" budgets.py "$dest" summary
"$PY" cost_contrasts.py "$dest"
