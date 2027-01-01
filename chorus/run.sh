#!/usr/bin/env bash
set -euo pipefail
mode=${1:-help}
case "$mode" in
    smoke|tlc|employee|multirow) ;;
    *) echo 'OUT=/new/path CHORUS_CP=... bash chorus/run.sh smoke|tlc|employee|multirow'; exit 2;;
esac
ROOT=$(cd "$(dirname "$0")/.." && pwd)
: "${OUT:?Provide an absolute output path}" "${CHORUS_CP:?Supply pinned Chorus, Scala and H2 classes}"
[[ "$OUT" = /* && -z "${PYTHONOPTIMIZE:-}" ]] || exit 2
OUT=$(realpath -m "$OUT")
case "$OUT/" in "$ROOT/"*|//) echo "Choose OUT outside the source tree" >&2; exit 2;; esac
PY=$(command -v "${PY:-python3}")
JAVA=$(command -v "${JAVA:-java}")
if [[ "$mode" == smoke || "$mode" == tlc ]]; then
    test -r "${TRIPS:?Set TRIPS to the January 2024 TLC parquet}"
    TRIPS=$(realpath "$TRIPS")
fi
mkdir -p "$OUT"
mkdir "$OUT/table9-$mode"
cd "$OUT/table9-$mode"
export TMPDIR=$PWD/tmp SRC=$ROOT/src PYTHONPATH="$ROOT/src/studies:$ROOT/src/validation:$ROOT/tlc"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS="${JOBS:-2}" OPENBLAS_NUM_THREADS=1
mkdir tmp classes
cp "$ROOT/chorus/"{public-domain,wide}.yaml .
JAVAFLAGS=(-Djava.io.tmpdir="$TMPDIR" -XX:ActiveProcessorCount="$OMP_NUM_THREADS" -Xmx1g)
"$JAVA" "${JAVAFLAGS[@]}" -cp "$CHORUS_CP" scala.tools.nsc.Main -usejavacp -d classes \
    "$ROOT"/chorus/{EqualRows,GroupedRows}.scala "$ROOT/tlc/TlcRows.scala"
bash "$SRC/studies/build.sh"
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -shared -fPIC "$ROOT/chorus/blocks95.cpp" -o blocks.so
export CHORUS_RUN_CP="$PWD/classes:$CHORUS_CP" JAVA
if [[ "$mode" == smoke || "$mode" == tlc ]]; then
    opt=()
    if [[ "$mode" == smoke ]]; then opt=(--smoke); touch SMOKE; fi
    "$PY" "$ROOT/tlc/prepare.py" "$TRIPS" "$PWD" "${opt[@]}"
    for t in sample structured; do
        for task in pair one many; do
            for arm in study:1 control:0.5; do
                name="${t}_${task}-${arm%%:*}"
                "$JAVA" "${JAVAFLAGS[@]}" -Dschema.config.path="$ROOT/tlc/schema.yaml" -cp "$CHORUS_RUN_CP" \
                   TlcRows "$t" "$name.bin" "$name.out" "${arm#*:}" 0 prepared
            done
        done
    done
    if [[ "$mode" == tlc ]]; then
        "$PY" "$ROOT/tlc/score.py" . summary --build "$PWD"
        exit 0
    fi
fi
"$PY" "$ROOT/chorus/employee.py" "$mode"
