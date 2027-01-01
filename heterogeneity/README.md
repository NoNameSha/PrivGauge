# Heterogeneous SQL contributions

Use this driver for Table 3(a,b) and Tables 31–33. Table 3(c) uses the
[price-band query](../sql-study/mixed.md) with a separate fitted scale.

This directory reproduces the repeated-identifier comparison, the supply
of distinct identifiers, the independent false-positive checks and the
Retail price study. Use the same catalogues as the non-join endpoint
experiments. All row numbers and releases stay on the computation host.

## Run

Use Linux, Bash, GNU coreutils, Python 3.11 and a C++17 compiler with
OpenMP. Run the commands from the repository root. Use the unmodified
`352.zip` and `553.zip` archives listed in
[the catalogue instructions](../nonjoin-catalogues/README.md). Skip the
build command if those catalogues already exist. Keep the Retail archive
available for selecting the three price classes.

```bash
python3 -m pip install -r nonjoin-endpoints/requirements.txt openpyxl==3.1.5
export DATA=/absolute/path/to/uci-archives
export CATALOGUES=/absolute/path/to/catalogues
python3 nonjoin-catalogues/build.py --data "$DATA" --output "$CATALOGUES"

OUT=/absolute/path/to/new-smoke SMOKE=1 bash heterogeneity/run.sh
OUT=/absolute/path/to/new-study JOBS=4 bash heterogeneity/run.sh
```

Use separate empty directories outside the repository. Set `PYTHON` or `CXX`
to select a different interpreter or compiler. The launcher builds the
scoring library in `OUT/kernel` from [the shared sources](../controlled/).
It imports the DuckDB service, the paired LP builder and the control
scorer from [nonjoin-endpoints](../nonjoin-endpoints/). No previous scores,
fitted parameters or cached grids are needed. The smoke run checks the
three prices, both service arms, score alignment, prefix reuse and the
inversion loop on a small sample. Only the full run produces study summaries.

## Comparisons

Each call returns eight group coordinates. A fresh fair bit determines
whether to include each candidate. DuckDB computes the query on the selected
records. OpenDP adds integer Laplace noise with scale equal to the sensitivity
for the power arm and twice the sensitivity for the compliant arm. The test
checks a claim of 0.5 at level 0.05. All methods within an input arm use
the same masks and reports. Different input arms receive fresh releases.
OpenDP draws fresh randomness, so repeated runs can differ.

* **Repeated identifiers.** Use the first two purchases per selected Retail
  buyer or the first two events per selected Clickstream session, in the
  catalogue's hash order. Each group contains ten fixed identifiers and
  three candidate identifiers represented twice each. WN keeps the three
  inclusion counts. Totals fits an LP on the total number of included rows.
  Nested also uses that total, with interval scores. Adaptive predicts
  individual bits. U-LP forces equal scores whenever the number of distinct
  included identifiers agrees, while retaining the original DP edges.
  Both LP runs check equality of the three unaffected scores. Each arm has
  8,192 trials. The first 2,048 power trials also enter inversion.
* **Identifier supply.** Vary one row per identifier at each of
  `k = 1, 2, 3, 4, 5, 6, 12`. The first three identifiers come from
  `paired[::2]`. Extend this list with `new` for four through six. Twelve
  uses `many` as a separate catalogue. Compare Nested and Adaptive with
  the same trial counts as above. Only the three-identifier arm uses exactly
  the same candidate identities as the paired design.
* **Independent controls.** Draw 65,536 additional compliant trials per
  dataset and input. Test Nested on two or three distinct identifiers and
  WN on three repeated identifiers. Use six reports per trial. The two-sided
  KL intervals cover the six arms jointly at 95%.
* **Retail prices.** Reuse the eight Retail hours and twenty anchors per
  hour. Exclude anchors, then select the three most frequent original prices
  represented at least six times in every hour. Break ties by price and
  select rows by DuckDB hash and row ID. The query sums prices clipped
  at 165 pence. The digits in a menu count candidates at 85, 125 and
  165 pence respectively. The restricted menu admits `001`, `002`, `012`,
  `022`, `122` and `222`. The expanded menu adds `006`. This is a finite
  menu comparison. It does not exhaust all possible choices of price counts.

For prices, each public pilot uses 1,024 simulated trials of the query's
exact answer plus the difference of two geometric draws. For each of the
four scores and seven designs, reserve the first call budget whose one-sided
KL lower limit reaches 80% power, correcting for all 448 comparisons.
Select by budget, then by the number of candidates, breaking remaining
ties in menu order. The combined policy uses Nested on one-price inputs and
WN on mixtures. A null reservation means that no design qualified. Freeze
the choices before drawing 4,096 new OpenDP trials per arm and menu.
Invert the first 2,048 power trials. The LP report grid has
`1 + ceil(16 * maximum_candidate_sum / 165)` equally spaced points.
All class and pooled LP grids use depth six.

## Read the outputs

* `summary.md` reports reservations, common-report comparisons, one-sided
  lower limits for selected repeat-buyer metrics and independent controls.
  The planned budget comes from the pilot. Observed B80 is the first
  integer from 1 through 16 with empirical power at least 0.8. That crossing
  is descriptive and does not determine the reserved budget.
* `pairs-*.csv` and `sum-eval-*.csv` contain the full power curves,
  six-call false-positive rates and inversion metrics. In these files,
  `99` denotes no crossing by 16. The summary gives paired t intervals
  adjusted for 24 or 63 contrasts and simultaneous KL crossing limits
  within each block. Power differences are in percentage points.
  `sum-pilot-*.csv` records each pilot and its selected lower limit.
  `reserve.json` contains the choices made before evaluation.
* `supply.txt` reports Nested followed by Adaptive. The sentinel `17` means
  no crossing by 16. The fourteen `retail_*.json` and `click_*.json`
  files retain both arms at every budget. The four paired differences
  are power, false-positive rate, mean bound and negative shortfall.
  `control-*.csv` contains the separate compliant checks.
* For inversion, test the same six reports on the grid 0.02 through 1.10
  in increments of 0.02. Integrate a shared tie uniform using the minimum
  rejection probability so far. Sum the surviving grid widths for the
  mean lower bound. Stop that sum at 1 and subtract from 1 for expected
  shortfall. Coverage at 1 equals one minus the surviving probability
  at 1.02. The launcher checks each six-call rejection vector at 0.50
  against its counterpart in the power run.
* Verify a completed run with `sha256sum -c SHA256SUMS` in its output
  directory. The checksums verify that run's files. They do not require
  identical OpenDP noise across runs.
