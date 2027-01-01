# Reanalysis of the fixed-plan SQL comparisons

For new trials from public inputs, use the [fixed-plan driver](../fixed-plans/README.md). The instructions below check the original archived trials.

This directory contains a statistical replay of the fixed-report experiments, the independent power curves and the inversion timing summaries. It covers the Retail comparison in Appendix D.2, Tables 2 and 26–27, the additional plans in Table 25 (Appendix D.1), the timings in Table 48 (Appendix D.8), and the shortfall and coverage study in Table 28. Table 26 also includes the six-call comparisons with other scores. Table 30 belongs to the separate controlled simulation. The [additional replay](../general-replay/README.md) gives the first crossing intervals and seven OpenDP risk comparisons in Table 27. The programs work offline from the original trial archives. They neither issue database calls nor recreate the SQL plans, score tables, noisy reports, or timing traces. An exact replay requires access to the archived trial files on the experiment server. The source distribution omits inputs, trial data and results.

## Run

Use Python 3.11 with NumPy and SciPy. The checked environment used NumPy 2.4.6 and SciPy 1.17.1. Keep Python assertions enabled. The analysis reads the original directories without sourcing their environment scripts. The self-join extension uses relative links into the preceding round, which must remain accessible. Give the program paths to the extension, the fixed-budget SQL archive and the parent of the three public SQL rounds.

Set CODE to the directory containing these files and ARCHIVE to the project archive root. The following example uses the original archive directory names. Choose a new empty output directory on the analysis server for each run.

```sh
set -eu
: "${CODE:?Set CODE to the absolute path of this directory}"
: "${ARCHIVE:?Set ARCHIVE to the archive root}"
: "${OUT:?Choose a fresh output directory}"
PY="${PY:-python3.11}"
J="$ARCHIVE/selfjoin-epsilon/round-2"
O="$ARCHIVE/nonjoin-epsilon/round-1"
P="$ARCHIVE/nonjoin-public.xmEHs2kE"
mkdir "$OUT"
cd "$OUT"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" "$CODE/shortfall.py" "$J" "$O"
"$PY" "$CODE/raw_aggregates.py" "$O"
"$PY" "$CODE/replay.py" "$J" "$O" "$P"
```

## Figure 2

The second row of panel (a) compares two layouts for 128 candidate purchases per product. Panel (b) illustrates the distinct-count score for one purchase per new buyer. Each candidate has an independent fair inclusion bit. With ten additional buyers fixed, the posterior mass at j given a report of 76 is proportional to binom(128, j) exp(-abs(66-j)) under unit-scale integer Laplace noise. Normalize over j = 0 through 128 and sum the masses at 65, 66 and 67. The mask is illustrative.

Use the [three-query guide](../REPRODUCE.md#figure-2) to locate the COUNT, COUNT DISTINCT and HAVING rows in panel (c). The [128-purchase study](../distinct-128/README.md) supplies row 2, the separate comparison on shared reports and Table 43. The archived comparisons below use different trials.

### Earlier fixed-input comparisons

- **Distinct buyers.** Each Retail product has ten fixed buyers and six candidate purchases. For the fixed-input replay, filter `power_and_calls.csv` by `method=Nested`. Compare `retail_repeat_paired` (three buyers with two purchases each) with `retail_new` (six buyers with one purchase each). Use `B80` for the call comparison and `power6` for power at six calls. Keep this fixed-input comparison separate from the [independent input search](../planning/README.md) for Table 1(a).
- **First-crossing intervals.** In the original round-3 `tables/rates.csv`, select the same two tasks and `method=Nested`. Restrict both to calls 1 through 16. Within each task the first budget where `power` reaches 80 gives the point estimate. The first budgets where `phi` and `plo` reach 80 give the lower and upper endpoints, respectively. Keep the original simultaneous bands. If a curve never reaches the target in this range, label its crossing `>16`. Report an exact difference in calls only when both crossings are observed.
- **COUNT and HAVING.** Use [grouped counts and suppression](../sql-study/README.md#grouped-counts-and-suppression), the same study as Tables 6 and 41. In `sql-suppression/round-1/results.log`, select the eight Retail hourly groups. For `retail0` compare `B1` with `B6`. These are the two fixed endpoints of the menu. The Nested pilot independently chose the larger width. For `retail15` compare `B6` with the held-out crossing at the Nested pilot width of two. Use the observed crossing and its interval. Read the reservation separately from the frozen pilot plan. The pilot selects a width from one through six for a fixed row ordering. It does not search over buyer layouts. In both comparisons the remaining rows stay fixed.

## Repeated buyers

Appendix D.2 compares scores on Retail distinct counts with three pairs of purchases. In `power_and_calls.csv`, keep `plan=retail_repeat_paired` and compare `power6` for `method=Nested` and `method=WN`. Both use the same candidate rows, masks and reports. To check the control arm, compare `control6` at that budget. Do not switch to `retail_new` for this comparison. For Table 3(a), which uses fresh reports on the same design, follow the [heterogeneity study](../heterogeneity/README.md).

## Inputs and checks

Each experiment round has a SHA256SUMS manifest. For both endpoint studies the input files are outputs/first_NAME_LEVEL.npz, one per plan and level. LEVEL runs from 002 to 110 in steps of two. Each archive provides its task, level, method labels, seed, budget vector and conditional rejection array r. Its axes are block, budget and scoring rule. Blocks are paired across methods. A block's prefixes at 1, 2, 4, 6, 8, 12 and 16 calls are dependent. Reference tables are read only to check the recalculated statistics and identify the plans. The programs stop on inconsistent archive checksums, plan labels, grids, array dimensions or recomputed summaries.

- The self-join round additionally needs plans/NAME.json, tables/summary.csv, tables/bounds.csv, tables/contrasts.csv, timing/*.json, timing/*.tsv, tables/costs.csv and tables/rss.csv.
- The SQL extension needs tables/catalogue.csv, tables/bounds.csv and tables/contrasts.csv. Its 41 plans include 11 primary queries without joins and 30 additional queries, some involving joins.
- The public rounds need round-1/artifacts/primary, round-2/artifacts/latest, round-3/artifacts/scores, round-3/coverage/artifacts/subset and the associated rate tables. Six of the third round's subset files lack original per-file hashes. Their measured rates are checked against the archived digest-protected rates and the discovered hashes are recorded separately.
- The nine previously sampled additional plans use archived blocks for their own operators. The two top-three plans reuse the corresponding grouped count draws before selecting the top three. The other 21 additional plans use fresh blocks for inversion. Power and control experiments have separate sample sizes and should not be inferred from the endpoint study.

## Statistics and files

**shortfall.py** reads 55 conditional rejection probabilities per block and scoring rule. A single uniform draw shared along the grid means that the probability of rejecting through level j equals the prefix minimum of those probabilities. Differences between successive prefix minima give the exact conditional mass at each endpoint, including zero and the final endpoint. Average the positive part of the plan parameter minus each endpoint under these masses. This differs from truncating the difference after computing a mean endpoint. A survival-integral calculation checks the result independently.

For a nonnegative self-join product the largest increment is attained with the other rows present. The code obtains this increment directly from the group totals and candidate weights, then divides by the recorded scale. Noncoverage uses strict exceedance at the plan parameter, computed with integer comparisons. The two plans with a non-grid parameter use the corresponding partial interval. The paired difference is Adaptive shortfall minus PrivGauge shortfall. The family for the approximate simultaneous 95% paired t intervals comprises 17 plans and seven budgets. Separate one-sided coverage limits invert the Bernoulli relative-entropy bound for independent bounded observations over both methods, all plans and all seven budgets. These empirical checks do not certify untested services or floating-point implementations.

The files shortfall.csv and other.csv contain per-plan statistics. Preserve the original archive labels `Table 9` and `Table9` when selecting the 11 primary queries now summarized in Table 2. The latter gives six-call increases in mean lower endpoints for the 11 primary SQL plans, using the original 1,107-comparison Bonferroni correction. In `shortfall.csv`, column names beginning with `PrivGauge_` refer to PrivGauge and those beginning with `A_` refer to Adaptive. The suffixes `R`, `excess` and `coverage_lo` indicate expected positive shortfall, mean positive overshoot and the simultaneous lower limit on coverage, respectively.

**raw_aggregates.py** checks shortfall and coverage on the seven OpenDP plans for which the reference model has a sharp pure parameter of one. Counts, repeated identifiers and thresholded counts have a one-unit increment at unit integer Laplace scale, with an observable outcome in the common upper tail. For the capped sum a candidate contributes 1,000 pence at scale 1,000. The interior output code centered at 2,500 pence after subtraction of the anchor subtotal lies entirely above the centers zero and 1,000. Every integer mapped to that code therefore has the same likelihood ratio. These arguments apply to the stated mechanisms and reporting rules. The script omits the four SmartNoise SQL plans. It writes raw_aggregates.csv with paired intervals adjusted over a separate family of seven plans and seven budgets.

**replay.py** independently assigns each endpoint its probability mass as soon as the prefix probability decreases. It reconstructs the means, medians, probabilities above one, paired gains, and equal-plan means from the 58 plans on the common seven-budget grid. It checks the original 336-contrast and 1,107-contrast adjustments. The latter includes an allowance for additional horizons outside the displayed grid.

The script rebuilds the six-call power and control estimates from the separate performance studies. It reports the first tested power crossing through 16 calls. It also reconstructs timing summaries from 21 per-setting traces and 48 pairs of resident memory measurements. The cost definition adds construction and initialization CPU time to median inversion CPU time for first use. Cached cost adds elapsed initialization time to median elapsed inversion time. Neither cost includes planning, SQL execution or networking.

The resulting tables are selfjoin_endpoints.csv, selfjoin_paired.csv, other_sql_endpoints.csv, other_sql_paired.csv, averages.csv, power_and_calls.csv, costs.csv and cost_ranges.csv. The optional subset.sha256 lists the six subset input hashes. Keep all generated files on the analysis server.
