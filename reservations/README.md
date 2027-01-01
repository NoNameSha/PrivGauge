# Budget reservation and independent evaluation

This study runs Algorithm 1 on seven SQL plans without joins. It selects
a detection budget before requesting any reports, checks that decision on
a fresh sample, and repeats the planning step to measure its variability.
Estimation has its own input selection rule and a fixed six-call budget.

## Run from the repository root

Build the [public catalogues](../nonjoin-catalogues/README.md) first.
Use Linux, Bash, GNU coreutils and xargs, g++ with C++17 and OpenMP, and
Python 3.11. Keep the sibling `controlled/` and `nonjoin-endpoints/`
directories in place. You can reuse the environment from the
[separate-input comparison](../nonjoin-endpoints/README.md).

```bash
export WORK=/absolute/path/to/experiment
export CATALOGUES=/absolute/path/to/public/catalogues
python3.11 -m venv "$WORK/endpoint-env"
export PYTHON="$WORK/endpoint-env/bin/python"
"$PYTHON" -m pip install -r nonjoin-endpoints/requirements.txt
JOBS=2 OUT="$WORK/reservations" bash reservations/run.sh
(cd "$WORK/reservations" && sha256sum -c SHA256SUMS)
```

Choose a new or empty `OUT` outside the repository. The launcher builds
the scoring library and stores all intermediate files there. It adjusts
the categorical kernel's maximum width to twelve for HAVING. The default
`MODE=full` runs all stages. Set `MODE=locked` for selection and evaluation
or `MODE=stability` for the repeated pilots alone. Use a fresh directory
for each run. `JOBS` controls concurrent queries, from one (default) to
seven. Each query uses up to four scoring workers.

## Protocol

Retail and Clickstream supply grouped counts, distinct counts and counts
with HAVING. Retail also supplies a grouped sum clipped at 1,000 pence
per line. Each service call releases a vector for eight public groups.
DuckDB supplies the exact answers. OpenDP adds integer Laplace noise at
a scale equal to the maximum row contribution for the alternative and
twice that contribution for the control. The corresponding privacy
parameters are 1 and 0.5. HAVING suppresses noisy counts below 16.
A suppressed report consumes a call.

Both methods search the same input menu. Counts and sums vary 1, 2, 4,
6, 8 or 12 rows per group. Distinct counts vary one purchase for each
of one to three new buyers, or both purchases for each of three buyers.
PrivGauge uses Weighted Nested on the repeated-buyer input and Nested
elsewhere. Adaptive scores the same simulated reports at each width.

1. **Reserve a budget.** `pilot.py` uses 1,024 simulated trials per
   input with independent inclusion bits and a difference of geometric
   draws for the noise. Detection tests the claim 0.5 at level 0.05.
   The pilot checks every integer budget from 1 through 16. For each
   query the one-sided KL bounds allocate error 0.05 across both
   methods, all widths and all budgets. A plan qualifies when its lower
   bound reaches 0.80. Choose the smallest qualifying budget, breaking
   ties by the fewest randomized rows and then the smallest width.
   The number of groups is fixed. The `global_kl` field repeats the
   selection with one joint error allocation across all seven queries.
2. **Select an estimation input.** A separate set of 1,024 simulations
   per width ranks inputs by the mean six-call lower endpoint, with
   ties going to the smaller width. Both decisions are written to
   `lock-*.json` and hashed in `locks.sha` before evaluation.
3. **Evaluate the locked choices.** `holdout.py` draws 8,192 independent
   trials per arm at each selected width. When both methods choose the
   same width, they share reports. The test uses the reserved budget.
   The empirical first crossing of 80% power over the sixteen prefixes
   is a separate descriptive statistic. No held-out crossing changes
   a reservation. Fresh OpenDP draws introduce sampling variation.
4. **Repeat planning.** `stability.py` runs 24 independent detection
   pilots per query using the same menu and per-query KL threshold.
   These repetitions cost no service calls. They measure the stability
   of budget selection and do not supply further held-out evidence.

## Output and checks

- `held-*.json` stores per-query estimates and prefix curves.
  `verify.py` checks the locked decisions against the simulated menus,
  the reported crossings against the curves and the endpoint identities.
  The checks assume the supplied menus yield a reservation and a
  held-out crossing for each method. Paired comparisons require that
  the two methods choose the same estimation width.
- `summary.csv` records rates as fractions. `B` is the reserved budget
  and `B80` the observed first crossing. `power` and `fpr` use the
  reservation. `power6` and `fpr6` use six calls on the detection input.
  `power_LCB` and `coverage_LCB` each cover a family of fourteen
  estimates. Columns ending in `42` use one 95% simultaneous allocation
  across power, control rejection and coverage for all query-method pairs.
- `est_k`, `bound`, `shortfall` and `coverage` refer to the estimation
  input. Inversion uses 55 levels from 0.02 through 1.10. At each level
  take the running minimum of conditional rejection probabilities to
  integrate out one shared uniform draw. Multiply their sum by 0.02 for
  the expected endpoint. Subtract the corresponding sum through 1.00
  from one for expected positive shortfall at 1. Coverage at 1 equals
  one minus the running minimum at 1.02.
- `change.csv` gives paired differences in mean bounds (PrivGauge minus
  Adaptive) and shortfall (Adaptive minus PrivGauge), with approximate
  Bonferroni-adjusted 95% Student intervals for the fourteen contrasts.
- `reps-*.txt` lists the reserved budget and width for PrivGauge, then
  Adaptive, with `100 100` denoting no reservation. `stability.csv`
  counts each combination. `frequencies.log` summarizes comparisons
  of the two reserved budgets.

## Reading pilot decisions

Run python3 reservations/eligibility.py from the repository root for the boundary checks. The verifier writes eligibility.csv before aggregation. A missing qualifying reservation suppresses full-panel comparisons. A missing observed crossing leaves the total crossing count undefined.
