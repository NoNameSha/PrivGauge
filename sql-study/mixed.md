# Price-band sums on Retail

Section 6.3, *Effect of Heterogeneous Row Contributions on Tightness*, and Appendix D.3, *Scoring Heterogeneous Contributions*, use real Retail invoices and a controlled price-band aggregate. Proposition 4.4 in Section 4.3 shows that pooling counts can erase evidence. This study measures how pooling affects the mean 95% lower bound on ε at six calls. All methods know the integer Laplace family and share the scale fitted to a given set of reports. Section 6.8 studies scale misspecification separately.

## Table 3(c) from six-call audits

Read the `L` fields in each round’s `summary.txt`. The four entries follow the order WN, Totals (`PooledLP`), Nested and Adaptive. Match by score name and retain the WN, Totals and Adaptive entries for Table 3(c). Each value averages the 95% lower endpoint over fresh trials. The target for this study is 0.8.

| Input rule | Weights | Round and output | Full comparison |
|---|---|---|---|
| Fixed, four low and two high per group | (1, 2) | Round 1, `test (4, 2) L` | Table 34, fixed inputs |
| Separate selection | (1, 2) | Round 1, `selected` | Table 34, independent selection |
| Separate selection, exploratory | (2, 3) | Round 2, `selected` | Table 34, independent selection |
| Separate selection, exploratory | (3, 4) | Round 3, `selected` | Table 34, independent selection |

The weight pair defines the query. The row pair in `selected` gives the numbers of low- and high-price candidates per group. Check each choice against `out/frozen.json`. Scores sharing a plan use the same six reports, masks and fitted scale. Scores choosing different inputs use independent evaluations matched by trial index. Those contrasts include both input choice and scoring.

## Reading the comparisons

1. **Fixed mixture (Table 34).** Read `cross (4, 2) WN PooledLP` for four low-price and two high-price candidates per hour. Weighted Nested (WN) and Totals (`PooledLP`) use the same fractional scoring procedure. WN keeps one count per contribution class. Totals pools the counts. With the same masks, reports and fitted scale, this comparison isolates the effect of the class information. The sum in Proposition 4.4 has different weights, so the proposition does not predict the size of the gain here.
2. **Adaptive on the same reports.** Read `cross (4, 2) WN Adaptive` for the comparison against a different scoring rule. Use the reported paired intervals for both the endpoint gain and the reduction in positive shortfall.
3. **Independent selection (Table 34).** Check `selected` for the number of rows in each class before comparing `free` entries. When both methods choose the same single class, its count equals the total. If the adjusted interval for the gain over Adaptive includes zero, the comparison does not establish a positive gain.

For the unbinned Retail study in Table 3(b), use the `heterogeneity/` driver in this repository. Use the paired contrasts in the output, since subtracting rounded table entries can change the final digit.

## Inputs and software

The [integrated driver](README.md#reproduction) runs all three studies. Use the separate commands below for the sum study alone. Use the bundled `controlled/` and `planning/` directories alongside `mixed.py`, Python 3.11, Linux, g++ with C++17 and OpenMP and the packages in `planning/requirements.txt`. The checked run used DuckDB 2.0.1 and OpenDP 0.14.2. The [UCI Online Retail archive](https://archive.ics.uci.edu/dataset/352/online+retail) supplies the rows. Use a clean copy of the sources and an empty project-specific experiment directory on the computation server.

Set `PRIVGAUGE_SRC` to the absolute directory containing `mixed.py`, `controlled/` and `planning/`. Set `RETAIL_ZIP` to the original UCI 352.zip archive. Set `WORK` to the experiment root and `MIXED` to the absolute path of `mixed.py`. Use unique empty directories for repeated runs. If the same Retail pool is already available, export `RETAIL_POOLS` with the absolute path to its `retail/pools.json` and omit the block labeled public pools. These standalone commands put the three rounds directly under `WORK`. The integrated driver places them under `$WORK/sql-mixed-estimate/`.

~~~bash
set -eu
export PRIVGAUGE_SRC RETAIL_ZIP WORK MIXED
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK/tmp"
export TMPDIR="$WORK/tmp"
g++ -std=c++17 -O3 -fopenmp -shared -fPIC "$PRIVGAUGE_SRC/controlled/general.cpp" -o "$PRIVGAUGE_SRC/controlled/general.so"

# Public pools
cd "$WORK"
mkdir -p retail
PYTHONPATH="$PRIVGAUGE_SRC/planning" python3 -B -c 'from retail import publicdata, Path, os; publicdata(Path(os.environ["RETAIL_ZIP"]))'
export RETAIL_POOLS="$WORK/retail/pools.json"

for a in 1 2 3; do
  mkdir -p "$WORK/round-$a/tmp"
  cd "$WORK/round-$a"
  export BASE_WEIGHT="$a" TMPDIR="$PWD/tmp" JOBS=8
  cp "$MIXED" mixed.py
  python3 -B -u mixed.py run >run.log
  python3 -B mixed.py report >summary.txt
  find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
  sha256sum --quiet -c SHA256SUMS
done
~~~

Adjust JOBS to the available CPU slots. The empirical means are subject to Monte Carlo error because OpenDP draws fresh noise. Recomputing the report in an existing completed directory does not request new releases. Export the same BASE_WEIGHT and PRIVGAUGE_SRC as at generation time.

## Statistical design

* Eight hourly groups each have ten fixed rows plus a common finite inventory. In each eligible group, expose at most the first four low-price and first two high-price rows in file order. The threshold is five pounds. This inventory is an experimental access restriction, not an empirical claim about the proportion of expensive purchases. A plan picks a common number of low-price and high-price rows across groups. Every nonempty combination is offered, covering 14 distinct choices. Randomization is independent by row, group and release.
* DuckDB sums integer weights a for lower prices and a+1 for higher prices. The primary specification uses a=1. The two closer-weight variants a=2 and a=3 are exploratory checks added after seeing the first planning outcome. Mask and simulated-noise random streams are shared across weight settings for each plan. OpenDP uses fresh mechanism entropy in every run. The variants are neither independent replications nor estimates of a pooled population effect.
* Let Delta=a+1 be the largest change on the allowed service domain, including when a plan happens to omit every high-price row. The estimator may use only two working scales, Delta and 1.5 times Delta. It fits one scale using all 48 observed cells before disclosing any mask. The likelihood integrates over the full public prior on inclusion counts. The evaluator sets the actual scale to 1.25 times Delta. The common service target for every choice is 0.8. Plans restricted to low-price rows have a smaller local parameter.
* Each score independently maximizes its mean pilot endpoint using 512 simulations per working scale and plan. Ties favor fewer rows, then lexicographic order. The input is frozen before drawing fresh OpenDP noise. A single trial uses six logical calls to the grouped query. SQL and native integer Laplace releases are batched for throughput. After checking the computed SQL centers against the public masks, every plan receives 4,096 fresh trials. The four scores share reports and masks conditional on the plan. The bundled numerical kernels apply integer score rounding. The bit predictor uses low-price rows first and may condition on earlier disclosed bits.
* The one-sided confidence level is 95%. The endpoint grid runs from 0.05 through 1.10 by 0.05. The first acceptance ends the rejected prefix. Survival probabilities integrate one shared tie draw, and the script independently checks mean endpoints, positive shortfall and coverage by integration over the discrete endpoint masses. The column order is Weighted Nested, Totals, Nested and Adaptive. Totals appears as `PooledLP` and applies the fractional score after pooling all candidate counts.
* For the selected comparison, each score uses its own pilot choice. Comparisons at the same design are paired on fresh reports. Where the choices differ, independent draws are paired by trial index. Reported intervals use approximate two-sided paired t limits with a Bonferroni allowance of 600 contrasts across all settings, comprising 504 within-plan contrasts, 36 selected-plan contrasts and 48 comparisons with the two simple input rules for endpoint means and positive shortfall. The separate one-sided coverage limits use a binary relative-entropy bound with a family of 168 rates. These limits describe repeated audits conditional on the realized pilots. A different pilot can select other rows.
* In summary.txt, `test` gives the common-input results by plan, `cross` compares scores on the same input, `selected` and `free` use independently selected plans, and `selection-vs` compares each score on its own selection with taking only the two high-price rows or varying all six. The held-out maximum over all designs is a diagnostic and never selects an audit input.
