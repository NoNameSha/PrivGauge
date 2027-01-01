#!/usr/bin/env bash
# Rebuild the finite mathematical witnesses without external packages.
set -euo pipefail
umask 077
: "${OUT:?Set OUT to a new directory outside the package}"
src=$(cd "$(dirname "$0")" && pwd -P)
root=$(cd "$src/.." && pwd -P)
py=$(command -v "${PYTHON:-python3}")
if [[ "$py" != /* ]]; then py="$PWD/$py"; fi
mkdir -p "$OUT"
cd "$OUT"
if [[ "$PWD" == "$root" || "$PWD" == "$root/"* || -n "$(ls -A .)" ]]; then
    echo 'Use an empty OUT directory outside the source package.' >&2
    exit 2
fi
unset PYTHONOPTIMIZE
"$py" -B -S "$src/jloss.py" channels.csv
"$py" -B -S "$src/verify.py" channels.csv --check-bytes | tee verification.log
"$py" -B -S "$src/finite.py" | tee finite.log
sha256sum *.csv *.log > SHA256SUMS
sha256sum -c SHA256SUMS
