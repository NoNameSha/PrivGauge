#!/usr/bin/env bash
# Shared environment for the selection, cost and fixed-pair batches.
: "${OUT:?Use bash run.sh}" "${SRC:?Use bash run.sh}" "${PY:?}" "${JOBS:?}"
[[ "$PWD" == "$SRC" ]] || { echo "Use bash run.sh from the package root." >&2; exit 2; }
export PYTHONPATH="$SRC/validation:$SRC/studies:$SRC:${PYTHONPATH:-}"
