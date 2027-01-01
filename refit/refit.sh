#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")"
source env.sh
mkdir -p tmp logs outputs
for task in retail_many click_many retail_having click_having retail_sum retail_repeat_paired click_repeat_paired Click_date Beijing_station Retail_product; do
  for h in {2..110..10}; do echo "$task" "$h" "$((h+8))"; done
done | xargs -P "${JOBS:-4}" -n 3 bash -c 'nice -n 12 "$PY" -u archived.py "$@" >"logs/refit-$1-$2" 2>&1' _
"$PY" archived.py
