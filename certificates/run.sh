#!/usr/bin/env bash
set -euo pipefail
umask 077
: "${OUT:?Set OUT to a fresh directory outside the package}"
src=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$src/.." && pwd -P)
test -f "$root/nonjoin-endpoints/paircalc.py"
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
mkdir -p "$OUT"
cd "$OUT"
if [[ "$PWD" == "$root" || "$PWD" == "$root/"* || -n "$(ls -A .)" ]]; then
    echo 'Use an empty OUT directory outside the source package.' >&2
    exit 2
fi
mkdir tmp
export TMPDIR="$PWD/tmp" XDG_CACHE_HOME="$PWD/tmp" PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
unset PYTHONOPTIMIZE
"$py" -B -u "$src/envelope.py" | tee envelope.log
"$py" -B -u "$src/calibrate.py" | tee sensitivity.log
"$py" -B -u "$src/jloss.py" channels.csv
"$py" -B -u "$src/verify.py" channels.csv --check-bytes | tee verification.log
"$py" -B -S "$src/finite.py" | tee finite.log
sha256sum *.csv *.log > SHA256SUMS
sha256sum -c SHA256SUMS
