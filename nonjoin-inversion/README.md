# Full-grid inversion time and cache use

Appendix D.8, Table 49 extends the timing protocol of Table 48 to the seven
OpenDP plans without joins in Table 27. The timed operation starts with
the reports and the hidden audit inputs already available. It evaluates
all 55 claims from 0.02 to 1.10 in increments of 0.02, takes the prefix
minimum of the conditional rejection probabilities, and integrates the
shared uniform tie draw. It excludes query execution, data preparation,
model fitting, input search, compilation and process startup.

## Environment

Run the commands from the repository root on a Linux computation
host with Python 3.11, GNU g++ with C++17 support, GNU xargs and a readable
procfs smaps_rollup. Keep the sibling `controlled/` directory. The code
uses its interval, integer convolution, forecasting and LP routines.
Use one thread per process. The default is two workers. Set `WORKERS=1`
to serialize the jobs. Choose a new output directory for each run.

```bash
python3 -m pip install numpy==2.4.6 scipy==1.17.1
export PYTHON="$(command -v python3)"
export OUT="$PWD/runs/inversion-public"
```

## Public input reconstruction

Follow [the catalogue guide](../nonjoin-catalogues/README.md) first and
keep `CATALOGUES` set. The runner reads the two identifier catalogues
and the Retail price catalogue. It requires no trial archives.

```bash
MODE=fresh bash nonjoin-inversion/run.sh
```

The public route generates fresh controlled reports. It uses the difference
of two independent geometric draws for integer Laplace noise. Counts use unit
scale, ten anchors and twelve candidates. HAVING suppresses the same noisy
counts below 16. The distinct count uses three pairs of candidate purchases
with new buyer or session IDs. The clipped Retail sum uses 20 anchors, twelve
candidates at 1,000 pence, noise scale 1,000, and 49 bins at 250-pence
intervals. Its likelihoods use 16,384 fresh samples per group and count with
a half-count added to each bin. All plans have eight groups. This route
reconstructs the score workload. It does not run an OpenDP query or reproduce
the random reports of the archived study.

For a small run, set `PLANS="retail_many retail_repeat_paired"` before
the command. The other names are `click_many`, `click_repeat_paired`,
`retail_having`, `click_having` and `retail_sum`. Unset `PLANS` for the
complete comparison.

## Archived OpenDP reports

The reported timing experiment uses the previously collected OpenDP outputs.
Only this route checks the decisions against the original trial records.
Set `SQL` to the non-join epsilon study directory containing `outputs/` and
`grids/`. Set `ARTIFACTS` to the public SQL study's third-round
`artifacts/` directory. These inputs are external to this repository.

```bash
export SQL="$ARCHIVES/nonjoin-epsilon/round-1"
export ARTIFACTS="$PUBLIC_SQL/round-3/artifacts"
export OUT="$PWD/runs/inversion-archive"
MODE=archive bash nonjoin-inversion/run.sh
```

The required NPZ files under `ARTIFACTS` use the plan names above. HAVING
reuses the corresponding `*_many.npz`. The arrays are `fault`, `fault_j`,
`fault_mask` for repeated IDs and `train` for sums. Keep the full original
call axis to reconstruct the mask permutations. For each plan and claim
level the runner reads `outputs/first_PLAN_LEVEL.npz`, where LEVEL runs
from 002 to 110 in steps of two. It checks the WN layers against
`grids/PLAN_LEVEL.grid` for both distinct-count plans. Every score and
budget is checked at two trial indices and all 55 levels to tolerance
1e-9. The validation code advances Adaptive's randomized choices through
shorter prefixes to match the multi-budget record. The timed call computes
only the requested endpoint.

## Interpreting the files

- `timing/costs.csv` gives one row for each plan and method. B2, B6 and B16
  are median elapsed milliseconds over 21 warm runs after setup. Use WN
  for the two repeated-ID plans and Nested for the other five. Nested
  also runs on the two repeated-ID plans as a check. Adaptive reuses its
  forecasts across the claim grid.
- The other summary columns refer to six calls. First-use CPU milliseconds
  combine WN build CPU time, initialization and median scoring CPU time.
  The `cached_ms` field adds wall time for setup to median elapsed scoring
  time. Setup reads the prepared likelihoods or score table, builds Nested
  caps, or computes Adaptive binomial cutoffs as appropriate. It does not
  assume a process with these arrays already loaded.
- `MiB` counts the serialized score table or plan and any initialized numeric
  cap or cutoff arrays. `init6_rss_delta_MiB` measures the change in resident
  memory after setup and release of temporary buffers in a fresh process.
  It excludes construction peaks. WN solves once per distinct group structure
  within a plan. Each dataset is charged for a separate build.
- `timing/measurements.csv` and the per-method JSON files contain the detailed
  records and timing traces. Compare elapsed times on the same hardware with
  the same compiler settings. The original host used AMD EPYC 9555 processors.
  The paired and categorical libraries use separate target flags, matching
  the benchmark builds. Timing and RSS vary across runs and machines.

