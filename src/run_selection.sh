#!/usr/bin/env bash
set -euo pipefail
source environment.sh
dest=$1
export dest PY
mkdir -p "$dest/logs"
"$PY" cutoffs.py "$dest/caps.txt"
g++ -std=c++17 -O3 -fPIC -shared weighted_eval.cpp -o "$dest/weighted_eval.so"
export WEIGHTED_EVAL="$dest/weighted_eval.so"
"$PY" weighted.py "$dest"
menu() {
  for file in "$dest"/*.cfg; do
    basename "$file" .cfg | tr '-' ' '
  done
}
menu | xargs -n2 -P "$JOBS" bash -c '"$PY" weighted.py "$dest" "$1" "$2" > "$dest/logs/grid-$1-$2.log" 2>&1' _
for stage in 0 1 2; do
  export stage
  menu | xargs -n2 -P "$JOBS" bash -c '"$PY" selection.py "$stage" "$dest" "$1" "$2" > "$dest/logs/select-$stage-$1-$2.log" 2>&1' _
  if [[ "$stage" == 0 ]];then "$PY" selection.py freeze "$dest"; fi
done
"$PY" selection.py time "$dest"
"$PY" summarize.py "$dest" weighted
