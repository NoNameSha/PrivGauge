#!/usr/bin/env bash
set -euo pipefail
: "${TABLES:?Path to dpaudit-comparison/round-2/tables}" "${OUT:?Absolute path to a new directory}"
src=$(cd "$(dirname "$0")" && pwd -P)
tables=$(cd "$TABLES" && pwd -P)
py=$(command -v "${PY:-python3}")
[[ "$OUT" = /* && "$py" = /* && -z "${PYTHONOPTIMIZE:-}" ]] || exit 2
out=$(realpath -m "$OUT")
case "$out/" in "$src/"*|"$tables/"*|//) exit 2;; esac
mkdir -p "$out"
cd "$out"
test -z "$(ls -A)"
mkdir tables logs tmp
export TMPDIR="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in "$tables"/{design.json,dp-*.npz,ja-*.npz,level-*.npy,extended-*.npz}; do
    test -s "$f"
    ln -s "$(realpath "$f")" "tables/$(basename "$f")"
done
"$py" "$src/paircalc.py" short >logs/short
"$py" "$src/paircalc.py" curve >logs/curve
"$py" "$src/report.py" >logs/report
"$py" "$src/main109.py" >logs/main
"$py" "$src/check109.py" >logs/verify
grep -qx OK logs/main
grep -qx OK logs/verify
sha256sum tables/*.csv logs/* > SHA256SUMS
sha256sum -c SHA256SUMS
