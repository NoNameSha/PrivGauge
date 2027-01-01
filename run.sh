#!/usr/bin/env bash
# PrivGauge experiment launcher for Linux CPU hosts.
set -euo pipefail
ulimit -c 0
export CUDA_VISIBLE_DEVICES=""
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
export SRC="$root/src" PY="${PY:-python3}" JOBS="${JOBS:-1}"
action=${1:-help}
if [[ "$action" == "help" || "$action" == "-h" || "$action" == "--help" ]]; then
    cat <<'HELP'
Choose one stage with bash run.sh STAGE. See README.md for input dependencies.
Build and check      build  check  prepare  profile-check
Count designs        width  width-time  inclusion  placement  retail-bounds
Count tests          allocation  planner  counts  ablation  gaussian  numeric  groups  cap  peaks
SQL shapes           structures  capped  dimension
Robustness           noise  fit
Class plans          fixed  repeat  epsilon-one  transfer  access  prices  scarce  selection  cost  precision
Bounds and timing    screen  payments  model-lower  model-upper  scaling
Local pair fixtures  pairs  pairs-time  pairs-extended
Set OUT to a new, absolute run directory outside this repository.
Set DATA to a separate public input directory for preparation and SQL checks.
HELP
    exit 0
fi
die() { printf '%s\n' "$*" >&2; exit 2; }
[[ "$#" == 1 ]] || die "Pass exactly one stage."
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || die "JOBS must be a positive integer."
[[ "${OUT:-}" == /* ]] || die "Set OUT to an absolute path outside the source tree."
OUT=$(realpath -m -- "$OUT")
case "$OUT/" in "$root/"*|//) die "Use an external run directory.";; esac
if [[ -n "${DATA:-}" ]]; then
    export DATA=$(realpath -m -- "$DATA")
    case "$OUT/" in "$DATA/"*) die "Keep OUT separate from DATA.";; esac
    case "$DATA/" in "$OUT/"*) die "Keep DATA separate from OUT.";; esac
fi
export OUT BUILD="$OUT/build"
export OMP_NUM_THREADS="$JOBS" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONHASHSEED=0
export TMPDIR="$OUT/tmp" MPLCONFIGDIR="$OUT/tmp/mpl" XDG_CACHE_HOME="$OUT/tmp/cache" NUMBA_CACHE_DIR="$OUT/tmp/numba"
[[ -z "${PYTHONOPTIMIZE:-}" ]] || die "Unset PYTHONOPTIMIZE to keep validation checks enabled."
export PYTHONPATH="$SRC/validation:$SRC/studies:$SRC/noise:$SRC${PYTHONPATH:+:$PYTHONPATH}"
unset WIDTH_INPUTS WEIGHTED_EVAL
mkdir -p "$TMPDIR" "$OUT/status"
cd "$OUT"
need() { local p; for p in "$@"; do [[ -s "$p" ]] || die "Missing $p. Check the prerequisite stages in README.md."; done; }
done_stage() { local s; for s in "$@"; do need "$OUT/status/$s.ok"; done; }
fresh() { mkdir -- "$OUT/$1" || die "Stage $1 requires an unused directory. Choose a fresh OUT for a repeat."; cd "$OUT/$1"; }
py() { local file=$1; shift; "$PY" -B "$SRC/$file.py" "$@"; }
kernel() { local f; for f in "$@"; do need "$BUILD/$f"; cp -- "$BUILD/$f" .; done; }
profiles() { cp "$OUT/input/profiles.cfg" .; }
catalog() { cp "$OUT/input/catalog.json" .; }
all_profiles() { [[ $(wc -l < "$OUT/input/profiles.cfg") == 8 ]] || die "The full matrix needs trips.parquet and a Chicago payment CSV during prepare."; }
case "$action" in
    allocation|build|check|prepare|profile-check|width|width-time|inclusion|placement|peaks|retail-bounds|planner|counts|ablation|gaussian|numeric|groups|cap|structures|capped|dimension|noise|fit|fixed|repeat|epsilon-one|transfer|access|prices|scarce|selection|cost|precision|screen|payments|model-lower|model-upper|scaling|pairs|pairs-time|pairs-extended) ;;
    *) die "Unknown stage $action. See bash run.sh help." ;;
esac
[[ ! -e "$OUT/status/$action.ok" ]] || die "Stage $action already completed in this run."
case "$action" in
    allocation|build|prepare|placement|peaks|model-lower) ;;
    check|model-upper|scaling|capped|prices) done_stage build ;;
    *) done_stage build prepare ;;
esac
case "$action" in
    planner|counts|ablation) all_profiles ;;
    width-time) done_stage width ;;
    cost|precision) done_stage selection ;;
esac
if [[ "$action" == counts || "$action" == ablation ]]; then done_stage planner; fi
mkdir "$OUT/status/$action.lock" || die "Stage $action is already running or interrupted."
trap 'rmdir "$OUT/status/$action.lock"' EXIT
case "$action" in
allocation)
    JOBS="$JOBS" bash "$SRC/allocation/run.sh"
    ;;
build)
    fresh build
    bash "$root/build.sh"
    ;;
check)
    fresh check
    kernel score.so score93.so cached93.so dual93.so libfit95.so libpair95.so libchoose95.so
    PYTHONPATH="$SRC/fit:$PYTHONPATH" py selfcheck
    py validation/gridcheck
    ;;
prepare)
    : "${DATA:?Set DATA to a directory of original public inputs}"
    need "$DATA/352.zip" "$DATA/501.zip" "$DATA/553.zip"
    fresh input
    mkdir "$OUT/weighted"
    py depth/catalogues
    for ds in Beijing Retail Click; do py catalogue "$ds" "$DATA" "$OUT/weighted"; done
    py weighted "$OUT/weighted"
    py validation/profiles "$SRC" "$DATA" "$OUT/weighted"
    ;;
profile-check)
    : "${DATA:?Set DATA}"
    fresh profile-check
    SRC="$OUT/input" "$PY" -B "$SRC/inclusion/profile91.py"
    ;;
width)
    fresh width
    kernel score score.so
    for s in public_draw public_run date_extend public_summary width_figure one_bit_limit; do py "studies/$s"; done
    ;;
width-time)
    : "${DATA:?Set DATA}"
    export UCIDIR="$DATA"
    cd "$OUT/width"
    py studies/profile_check
    py studies/observed_cost timing 16
    ;;
inclusion)
    fresh inclusion
    kernel score.so
    catalog
    py inclusion/select91
    for k in Retail_product Click_date Beijing_station; do
        py inclusion/draw91 "$k"
        py inclusion/score91 "$k"
    done
    for s in scale group_scale lr summarize quota; do py "inclusion/${s}91"; done
    ;;
placement)
    fresh placement
    cp "$SRC"/placement/*.py .
    for f in placement_threshold placement_check placement_one; do "$PY" -B "$f.py" > "$f.log"; done
    py check_bounds > rational.log
    py fit/finite95 > finite.log
    py studies/square_certificate > equal.log
    py validation/predictions > checks.log
    py validation/limits > guesses.log
    ;;
peaks)
    fresh peaks
    py validation/peaks
    ;;
retail-bounds)
    fresh retail-bounds
    kernel poly91.so chain91.so
    catalog
    for s in exact many replicate; do py "inclusion/${s}91" > "$s.log"; done
    ;;
planner)
    fresh planner
    profiles
    "$BUILD/planning" > planning.csv
    "$BUILD/planning" check > prunecheck.csv
    py depth/planner_summary
    ;;
counts)
    fresh counts
    kernel score.so
    py count_study evaluate
    ;;
ablation)
    fresh ablation
    py count_study tasks
    "$BUILD/depth" < tasks.txt
    py depth/summary
    ;;
numeric|groups|cap)
    fresh "$action"
    profiles
    py interval_caps "$PWD"
    if [[ "$action" == groups ]]; then
        "$BUILD/calibration" "$PWD" groups 512 1000000 > group-pilot.csv
        py group_check "$PWD" select
    fi
    "$BUILD/calibration" "$PWD" "$action" 1024 > "$action.csv"
    if [[ "$action" == groups ]]; then py group_check "$PWD" report; fi
    ;;
gaussian)
    fresh gaussian
    profiles
    py gaussian "$OUT" 256
    mv "$OUT/gaussian.csv" .
    ;;
structures|dimension|capped)
    if [[ "$action" != capped ]]; then need "${DATA:?Set DATA}/553.zip"; fi
    if [[ "$action" == dimension ]]; then need "$DATA/dimension_map.csv"; fi
    fresh "$action"
    export OMP_NUM_THREADS=1
    py structures "$action"
    ;;
noise)
    fresh noise
    catalog
    kernel score93.so cached93.so dual93.so
    mkdir draws cached analysis scores confirm_draws confirm_scores grid
    py noise/proof93 > proof.log
    py noise/grid93
    py noise/generate93
    py noise/fast93 "$JOBS"
    py noise/sum93 grid scores strict
    py noise/fig93
    py noise/holdout_gen
    py noise/confirm93 "$JOBS"
    py noise/confirm_sum strict
    ;;
fit)
    fresh fit
    catalog
    kernel libfit95.so libchoose95.so libpair95.so
    py fit/gen95
    py fit/fit95
    py fit/choose95 "$JOBS"
    py fit/stats95 strict
    py fit/pair95
    py fit/holdout95
    ;;
screen)
    fresh screen
    cp "$OUT/input/catalogues.json" .
    py validation/screen
    py validation/directed
    ;;
access)
    fresh access
    cp "$OUT/input/Beijing.json" "$OUT/input/Retail.json" .
    py depth/regions
    "$BUILD/design" > timing.csv
    PYTHONPATH="$SRC/depth:$PYTHONPATH" "$PY" -B -c 'import summary; summary.run(False)'
    ;;
prices)
    fresh prices
    py prices/price_grid
    "$BUILD/price_simulation" > timing.log
    py prices/price_summary
    py validation/statistics_check --prices "$PWD"
    py validation/price_search "$PWD" "$OUT/price-search" "$BUILD/pooled_subset"
    py validation/price_confirm "$OUT/price-search" "$OUT/price-confirm" "$BUILD/confirmation"
    ;;
scarce)
    need "${DATA:?Set DATA}/chicago.csv"
    py validation/scarce "$OUT/scarce" "$BUILD/scarce" --snapshot "$DATA/chicago.csv"
    ;;
selection|cost)
    mkdir -p "$OUT/weighted/build"
    cd "$SRC"
    bash "run_$action.sh" "$OUT/weighted"
    ;;
precision)
    cd "$OUT/weighted"
    py precision "$PWD"
    ;;
model-lower)
    fresh model-lower
    py model/certify > certificate.log
    py model/cross > cross.log
    ;;
model-upper)
    fresh model-upper
    kernel conservative.so
    py model/conservative > sufficiency.log
    ;;
fixed|repeat|epsilon-one|transfer)
    fresh "$action"
    kernel score.so
    export OMP_NUM_THREADS=1
    py class_study "$action"
    ;;
scaling)
    fresh scaling
    export OMP_NUM_THREADS=1
    py scaling
    ;;
payments)
    need "${DATA:?Set DATA}/payments_original.csv"
    fresh payments
    py payment_screen "$DATA/payments_original.csv"
    ;;
pairs|pairs-time|pairs-extended)
    : "${TOOLS:?See README.md for the optional third-party dependencies}"
    export TOOLS=$(realpath -e -- "$TOOLS")
    export PYTHONPATH="$TOOLS/statdp:$TOOLS/dp-sniper:$TOOLS/gdp/python/dp_auditorium:$PYTHONPATH"
    export CATALOGUE="$OUT/weighted"
    if [[ "$action" == pairs ]]; then
        fresh pairs
        kernel score.so
        mkdir analysis
        for ds in Beijing Retail Click; do
            for shape in sum count; do py studies/fair common "$ds-$shape" 0 2048 full; done
        done
        py noise/threshold93
        py studies/check_fair > analysis/comparison.txt
        py studies/time_pairs
    elif [[ "$action" == pairs-extended ]]; then
        done_stage pairs
        cd "$OUT/pairs"
        py studies/extended grid Retail-count 0 256 batch
        for part in {0..7}; do py studies/pair_control "$part"; done
        py studies/pair_control final > analysis/control.txt
        py studies/check_fair > analysis/extended.txt
    else
        cd "$SRC"
        bash run_pairs.sh "$CATALOGUE"
        py summarize "$CATALOGUE" pair
        py validation/statistics_check --pairs "$CATALOGUE"
    fi
    ;;
esac
printf '%s\n' "$action" > "$OUT/status/$action.ok"
printf 'Completed %s under %s\n' "$action" "$OUT"
