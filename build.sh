#!/usr/bin/env bash
# Compile native programs and shared libraries under $BUILD.
set -euo pipefail
: "${SRC:?}" "${BUILD:?}" "${PY:?}"
mkdir -p "$BUILD"
cd "$BUILD"
opts=(-std=c++17 -O3 -ffp-contract=off -fopenmp)
bash "$SRC/studies/build.sh"
native() { g++ "${opts[@]}" "$SRC/$1.cpp" -o "$BUILD/$2" ; }
shared() { g++ "${opts[@]}" -fPIC -shared -I"$SRC/noise" "$SRC/$1.cpp" -o "$BUILD/$2.so" ; }
for n in planning gaussian calibration; do native "$n" "$n";done
native scaling scaling
native depth/design design
native depth/depth depth
for n in price_simulation confirmation pooled_subset scarce; do native "prices/$n" "$n";done
shared weighted_eval weighted_eval
shared general general
for n in poly91 chain91;do shared "inclusion/$n" "$n";done
for n in score93 cached93 dual93;do shared "noise/$n" "$n";done
for n in fit95 choose95 pair95;do shared "fit/$n" "lib$n";done
shared model/conservative conservative
"$PY" -B "$SRC/expand.py" "$BUILD"
g++ "${opts[@]}" -fPIC -shared "$BUILD/variable.cpp" -o "$BUILD/variable.so"
printf '%s\n' "Built the offline numerical kernels."
