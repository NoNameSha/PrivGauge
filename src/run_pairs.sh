#!/usr/bin/env bash
set -euo pipefail
source environment.sh
dest=${1:?Output directory containing the three public catalogues}
jobs=${JOBS:-4}
mkdir -p "$dest/logs"
export dest PY
for ds in Beijing Retail Click; do
  for shape in sum count; do
    for ((i=0;i<2048;i+=256)); do
      printf '%s %s %s\n' "$ds-$shape" "$i" "$((i+256))"
    done
  done
done | xargs -P "$jobs" -n3 bash -c '"$PY" -B pair.py "$1" "$dest" "$2" "$3" > "$dest/logs/$1-$2.log" 2>&1' _
for ds in Beijing Retail Click; do
  for shape in sum count; do
     "$PY" -B pair.py "$ds-$shape" "$dest" --time
  done
done
