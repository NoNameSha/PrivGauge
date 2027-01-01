# Non-join input selection, detection and lower endpoints

Use the paired BayE rows here for Table 1(b). Its PrivGauge rows use the
[budget reservations and fresh evaluation](../reservations/README.md).
The initial comparison here uses point estimates for multirow planning.
For the five-score repeated-identifier study in Table 3(a) use the separate
[heterogeneity guide](../heterogeneity/README.md).

Table 39 in Appendix D.4 extends the separate-input
comparison in Table 38 to seven public plans. The table lists endpoints at 2, 6 and 16 calls. The text summarizes the initial detection run and the within-plan test on repeated identifiers. Use the
[fixed-pair study](../nonjoin-pair-tools/README.md) for the separate
comparison with StatDP and DP-Sniper. The [timing study](../nonjoin-inversion/README.md)
measures the cost of inverting the grid.

## Running the comparison

Use a Linux CPU host, Bash, GNU xargs, g++ with C++17 and OpenMP, and
Python 3.11. Run these commands from the repository root.
First build the [public catalogues](../nonjoin-catalogues/README.md).
Set `WORK` to a writable directory outside the repository. Use a
separate environment for this study and keep the sibling `controlled/`
sources in place.

```bash
export WORK=/absolute/path/to/experiment
export CATALOGUES=/absolute/path/to/public/catalogues
python3.11 -m venv "$WORK/endpoint-env"
export PYTHON="$WORK/endpoint-env/bin/python"
"$PYTHON" -m pip install -r nonjoin-endpoints/requirements.txt
SMOKE=1 OUT="$WORK/endpoints-smoke" bash nonjoin-endpoints/run.sh
JOBS=2 OUT="$WORK/endpoints" bash nonjoin-endpoints/run.sh
(cd "$WORK/endpoints" && sha256sum -c SHA256SUMS)
```

Each run needs a new or empty `OUT`. The launcher builds the shared
scoring kernel there, allowing up to twelve candidates for censored
counts. The default is one process. Set `JOBS` to schedule several
queries concurrently, with one numerical thread per process. The smoke
test exercises all seven plans, both noise settings, pair inversion and
multirow scoring without estimating the published metrics.

## Protocol

Retail and Clickstream each supply a grouped count, a count with HAVING
and a distinct count. Retail also supplies a sum clipped at 1,000 pence
per line. The sum uses raw integer reports in pence for all estimators
here. Table 27 uses a different, discretized report for that plan.

Each call returns eight public groups. DuckDB checks all input masks and
processes independent batches of queries. OpenDP releases integer Laplace
measurements with scales equal to the largest row contribution or twice
that contribution. The corresponding configured privacy parameters are
1 and 0.5. Detection tests 0.5 at level 0.05. HAVING suppresses noisy counts
below 16. A suppressed result still consumes a call.

- **Paired estimators.** Supply a pair attaining the largest change.
  For distinct counts, keep the second purchase of the affected buyer
  absent from both inputs. For HAVING, the two centers are 16 and 17.
  Split calls equally between inputs and classify at the public midpoint
  with independent fair ties for SUM. After the first 16 vector releases,
  the code draws fresh OpenDP noise on the changing coordinate using its
  verified SQL centers. The other seven groups have identical laws on the
  two inputs. The search tests even budgets through 310 for BayE and 544
  for LR and Pair.
- **Interpretation.** The code adapts the continuous Laplace formulas in
  [Xu et al., Figure 4 and Equations 12–14](https://doi.org/10.1109/TIFS.2026.3661818)
  to integer observations. It supplies the neighboring pair without
  charging for selection. BayE reports a posterior endpoint, LR an
  asymptotic endpoint and Pair a randomized one-sided confidence bound
  specific to the integer Laplace model. Report the measured control
  rejection for each.
- **Multirow estimators.** PrivGauge and Adaptive each choose among
  1, 2, 4, 6, 8 and 12 candidates per group for counts and sums. A distinct
  count has three new buyers. The choices vary one purchase from each of
  one to three buyers, or both purchases of all three. On the latter
  input, Weighted Nested, Nested and Adaptive use identical reports.
  The script reconstructs the three-class score table at each privacy
  level. Each pilot uses 1,024 simulations per design and no service
  calls. Detection ranks by the first observed crossing, then power at
  six and sixteen calls. Estimation independently ranks the mean
  six-call bound. Both pilots are independent of the held-out releases.

Fresh OpenDP noise makes individual estimates vary. Power and controls
use 8,192 trials per arm. Endpoint estimates at two, six and sixteen calls
use 8,192 paired trials or the first 1,024 multirow trials. Inversion
takes the prefix minimum over 55 levels from 0.02 through 1.10. The code
integrates out a shared uniform tie draw. Independent rechecks use 2,048
fresh trials and adjust approximate intervals over 22 paired contrasts.
Both distinct-count inputs have a further control check with 32,768 trials.

## Reading the files

- `pilot-*.csv` and `estpilot-*.csv` give simulated rankings. The direct
  detection pilot uses 17 as the sentinel for no crossing through 16.
- `results.csv` contains the separate-input comparison. Columns
  `p6`, `fp6`, `p16`, `exact6`, `exactFP` and `over6` give percentages.
  The two six-call standard errors are in percentage points. `FP16`,
  `prev` and `current` are fractions. `L2`, `L6` and `L16` are unscaled
  mean endpoints. A blank budget means the target was not observed.
  `B80_even` limits all methods to even calls, and `B80_any` uses each
  method's own tested grid. Both describe estimated crossings.
- `validation-selected.csv` summarizes the selected designs.
  `validation.csv` gives paired rechecks in fractions and unscaled
  endpoint units. `confirm3-*.csv` and `confirm6-*.csv` contain the
  additional control estimates and intervals as fractions.

## Reading pilot decisions

Inspect selected-plans.csv and results.csv before using validation-selected.csv. The last file is a regression comparison specific to the common designs of the paper. The validator stops if a matched design or crossing is unavailable.
